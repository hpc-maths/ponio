// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

// NOLINTBEGIN(misc-include-cleaner)

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <string_view>
#include <utility>

#include "../../iteration_info.hpp"
#include "../../ponio_config.hpp"
#include "../../stage.hpp"
#include "controller.hpp"
#include "error_norm.hpp"
#include "finish.hpp"
#include "multirate.hpp"
#include "pirock.hpp"
#include "polynomial.hpp"
#include "problem.hpp"
#include "spectral_radius.hpp"
#include "stage_policy.hpp"
#include "sweep.hpp"
#include "workspace.hpp"

// NOLINTEND(misc-include-cleaner)

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief number of slots of the work array used by the sweep and the finishing procedure of a step of a stabilized method
     *
     * | phase              | slots                                                                             |
     * |--------------------|-----------------------------------------------------------------------------------|
     * | 2. Chebyshev sweep | `sweep_storage`, \f$u^{(n)}\f$ and the kept stages first (`sweep_result_storage`) |
     * | 3a. closing        | the results of the sweep, then `finish_t::close_storage`                          |
     * | 3c. coupling       | the results of the sweep (\f$K\f$, \f$u_D\f$), then `finish_t::couple_storage`    |
     *
     * @tparam poly_t      family of polynomials
     * @tparam finish_t    finishing procedure
     * @tparam is_embedded true for an embedded method
     * @tparam has_R       true if the problem has a reaction
     * @tparam has_A       true if the problem has an advection
     */
    template <typename poly_t, typename finish_t, bool is_embedded, bool has_R, bool has_A>
    constexpr std::size_t
    step_workspace_size()
    {
        constexpr bool coupled       = finish_t::can_couple && ( has_R || has_A );
        constexpr std::size_t n_kept = finish_t::template keep<coupled>::size;

        std::size_t size = std::max( sweep_storage<poly_t::uses_u0, n_kept>,
            sweep_result_storage<n_kept> + finish_t::template close_storage<is_embedded> );

        if constexpr ( coupled )
        {
            size = std::max( size, sweep_result_storage<n_kept> + finish_t::template couple_storage<has_R, has_A> );
        }

        return size;
    }

    /**
     * @brief number of slots of the work array used by the bricks of a step of a stabilized method, without \f$F(t^n, u^n)\f$ kept
     * after a rejection
     *
     * The bricks take their slots from the start of the work array, phase after phase:
     *
     * | phase              | slots                                                                             |
     * |--------------------|-----------------------------------------------------------------------------------|
     * | 1. dimensioning    | spectral radius estimator: `eig_storage<eig_computer_t>`                          |
     * | 2. Chebyshev sweep | `sweep_storage`, \f$u^{(n)}\f$ and the kept stages first (`sweep_result_storage`) |
     * | 3a. closing        | the results of the sweep, then `finish_t::close_storage`                          |
     * | 3c. coupling       | the results of the sweep (\f$K\f$, \f$u_D\f$), then `finish_t::couple_storage`    |
     *
     * The phases 2 and 3 take `step_workspace_size` slots. A decorated operator (the averaged force of a multirate method) is called
     * during the phases 2 and 3: its `decorator_t::storage` slots follow them. \f$F(t^n, u^n)\f$ kept after a rejection is in the
     * last slot, after all of them.
     *
     * @tparam poly_t         family of polynomials
     * @tparam finish_t       finishing procedure
     * @tparam eig_computer_t type of computer of spectral radius
     * @tparam is_embedded    true for an embedded method
     * @tparam has_R          true if the problem has a reaction
     * @tparam has_A          true if the problem has an advection
     * @tparam decorator_t    decorator of the diffusion (`no_decorator`, `averaged_force<k>`)
     */
    template <typename poly_t, typename finish_t, typename eig_computer_t, bool is_embedded, bool has_R, bool has_A, typename decorator_t = no_decorator>
    constexpr std::size_t
    workspace_size()
    {
        return std::max( eig_storage<eig_computer_t>,
            step_workspace_size<poly_t, finish_t, is_embedded, has_R, has_A>() + decorator_t::storage );
    }

    /**
     * @class stabilized_rk
     * @brief stabilized explicit Runge-Kutta method: a polynomial family, a finishing procedure, a controller
     *
     * The problem given to the method is first seen as a `stabilized_problem` by `as_stabilized_problem`, with the roles given by the
     * factory of the method. A step is made of
     * 1. the dimensioning: plan of the step (number of stages \f$s\f$...) from the spectral radius of \f$F_D\f$, or from the fixed
     *    number of stages;
     * 2. the Chebyshev sweep: stages \f$u^{(1)}, \dots, u^{(d)}\f$, with \f$d\f$ the degree of the plan;
     * 3. the finishing procedure, in two phases: `close_diffusion` gives \f$u_D\f$ and, for an embedded method, the error estimate
     *    \f$err_D\f$; with a reaction or an advection (PIROCK), `couple` gives \f$u^{n+1}\f$ and the errors \f$E_R\f$, \f$E_A\f$;
     * 4. for an embedded method, the norm of the error estimates, the acceptance or rejection of the step and the new time step, given
     *    by the controller.
     *
     * An embedded method with a coupling may reject the step between the two phases, from \f$E_D\f$ alone, if its controller asks for
     * it (early rejection, PR #107): no implicit stage nor evaluation of the advection is spent on a step that is already lost.
     *
     * A decorator replaces \f$F_D\f$ by another operator in the phases 2 and 3: the multirate methods mRKC and mROCK2 apply RKC1 and
     * ROCK2 to the averaged force \f$\bar{f}_{\eta,k}\f$ of a split diffusion \f$F_D = F_F + F_S\f$ (`averaged_force<k>`). The
     * dimensioning then gives the plan of the micro method too, from the spectral radii of \f$F_F\f$ and \f$F_S\f$
     * (`multirate_radii`).
     *
     * @tparam poly_t         family of polynomials (`rock2_poly`, `rock4_poly`, `rkc1_poly`, `rkc2_poly`, `rkl1_poly`, `rkl2_poly`)
     * @tparam finish_t       finishing procedure (`no_finish`, `rock2_finish`, `rock4_finish`, `pirock_finish<ell, alpha_beta_t,
     * shampine_t>`)
     * @tparam controller_t   controller of the time step (`fixed_step_controller`, or a `step_controller`: `rock_standard<p>`,
     *                        `watts_gustafsson<p>`, `pirock_controller`)
     * @tparam _is_embedded   define if method is used as adaptive or constant time step method
     * @tparam stage_policy_t policy of the number of stages (`adaptive_stages`, `fixed_stages`, or `fixed_multirate` with a decorator)
     * @tparam eig_computer_t type of computer of spectral radius (unused with `fixed_stages`; `multirate_radii` with a decorator)
     * @tparam norm_t         norm of the error estimate (`scaled_rms_max`, `scaled_rms_unp1`, `scaled_max_norm`, or an `error_norm`)
     * @tparam roles_t        roles of the operators of the problem (`roles::single`, `roles::imex`, `roles::rda`, `roles::multirate`...)
     * @tparam decorator_t    decorator of the diffusion (`no_decorator`, or `averaged_force<k>` for a multirate method)
     */
    template <stabilized_polynomial poly_t,
        typename finish_t,
        typename controller_t,
        bool _is_embedded       = false,
        typename stage_policy_t = adaptive_stages,
        typename eig_computer_t = power_method,
        typename norm_t         = scaled_rms_max,
        typename roles_t        = roles::single,
        typename decorator_t    = no_decorator>
    struct stabilized_rk
    {
        using value_t = typename poly_t::value_t;
        using plan_t  = typename poly_t::plan_t;

        static constexpr bool is_stabilized_method = true;
        static constexpr bool is_embedded          = _is_embedded;
        static constexpr bool is_fixed_stages      = is_fixed_stages_v<stage_policy_t>;
        static constexpr std::size_t N_stages      = stages::dynamic;
        static constexpr bool is_decorated         = is_decorated_v<decorator_t>;
        // operators that the problem can hold besides the diffusion
        static constexpr bool may_have_reaction  = roles_capacity<roles_t>::reaction;
        static constexpr bool may_have_advection = roles_capacity<roles_t>::advection;
        static constexpr bool may_couple         = finish_t::can_couple && ( may_have_reaction || may_have_advection );
        static constexpr std::size_t order       = poly_t::order;
        // F(t^n, u^n) kept after a rejection, in the last slot of the work array
        static constexpr bool keeps_f_un = finish_t::template keeps_f_un<is_embedded>;
        // slots of the sweep and the finishing procedure, then of the decorated operator (see workspace_size)
        static constexpr std::size_t N_step = step_workspace_size<poly_t, finish_t, is_embedded, may_have_reaction, may_have_advection>();
        // slots of the bricks of a step (see workspace_size), then F(t^n, u^n) kept after a rejection
        static constexpr std::size_t
            N_bricks = workspace_size<poly_t, finish_t, eig_computer_t, is_embedded, may_have_reaction, may_have_advection, decorator_t>();
        static constexpr std::size_t N_storage = N_bricks + ( keeps_f_un ? 1 : 0 );
        // a decorator names a multirate method, a finishing procedure may name the method (PIROCK), otherwise the family does
        static constexpr std::string_view id = []()
        {
            if constexpr ( is_decorated )
            {
                return std::string_view( decorator_t::template id<poly_t> );
            }
            else if constexpr ( requires { finish_t::id; } )
            {
                return std::string_view( finish_t::id );
            }
            else // ! requires { finish_t::id; }
            {
                return std::string_view( poly_t::id );
            }
        }();

        static_assert( !is_embedded || step_controller<controller_t, value_t>, "An embedded method needs a step controller" );
        static_assert( !is_fixed_multirate_v<stage_policy_t> || is_decorated, "fixed_multirate fixes the parameters of a multirate method" );
        static_assert( !is_decorated || !keeps_f_un,
            "The decorated operator depends on the plan of the attempt: F(t^n, u^n) cannot be kept after a rejection" );

        /**
         * @brief type of the view on \f$F(t^n, u^n)\f$ kept after a rejection: the last slot of the work array (no slot if it is not
         * kept)
         */
        template <typename array_t>
        using f_un_view_t = work_view<N_storage - 1, ( keeps_f_un ? 1 : 0 ), array_t>;

        /**
         * @brief type of the view of the decorated operator: the `decorator_t::storage` slots after the sweep and the finishing procedure
         */
        template <typename array_t>
        using decorator_view_t = work_view<N_step, decorator_t::storage, array_t>;

        iteration_info<stabilized_rk> _info;

        poly_t poly;
        finish_t finish;
        controller_t dt_controller;
        stage_policy_t stage_policy;
        eig_computer_t eig_computer;
        norm_t norm_computer;
        decorator_t decorator;              // decorator of the diffusion, with its state (last spectral radii, micro plan)
        plan_t fixed_plan;                  // plan of a fixed number of stages, computed once
        step_history<value_t> history = {}; // history of the attempts, read by the controller

        /**
         * @brief Construct a method with adaptive number of stages and power method
         */
        stabilized_rk()
            requires( !is_fixed_stages && std::default_initializable<eig_computer_t> )
            : _info( default_config::tol, default_config::tol )
            , poly( finish_t::template polynomial<poly_t>() )
            , finish()
            , dt_controller()
            , stage_policy()
            , eig_computer()
            , norm_computer()
            , decorator()
            , fixed_plan()
        {
        }

        /**
         * @brief Construct a new stabilized Runge-Kutta method
         *
         * @param poly_         family of polynomials
         * @param stage_policy_ policy of the number of stages
         * @param eig_computer_ estimator of spectral radius
         * @param controller_   controller of the time step
         * @param norm_         norm of the error estimate
         * @param finish_       finishing procedure
         * @param decorator_    decorator of the diffusion
         * @throw std::invalid_argument if a fixed number of stages is not valid for the family
         */
        template <typename eig_t>
        stabilized_rk( poly_t const& poly_,
            stage_policy_t const& stage_policy_,
            eig_t&& eig_computer_,
            controller_t const& controller_ = {},
            norm_t const& norm_             = {},
            finish_t const& finish_         = {},
            decorator_t const& decorator_   = {} )
            : _info( default_config::tol, default_config::tol )
            , poly( poly_ )
            , finish( finish_ )
            , dt_controller( controller_ )
            , stage_policy( stage_policy_ )
            , eig_computer( std::forward<eig_t>( eig_computer_ ) )
            , norm_computer( norm_ )
            , decorator( decorator_ )
            , fixed_plan()
        {
            if constexpr ( is_fixed_stages )
            {
                fixed_plan = poly.plan( stage_policy.s );
            }
        }

        /**
         * @brief iteration of the method
         *
         * @tparam problem_t  type of problem, seen as a `stabilized_problem` with the roles `roles_t`
         * @tparam state_t    type of current state
         * @tparam array_ki_t type of the work array
         * @param pb   problem
         * @param tn   current time
         * @param un   current state
         * @param U    work array
         * @param dt   current time step
         * @param unp1 returns solution at time \f$t^{n+1} = t^n + \Delta t\f$
         */
        template <typename problem_t, typename state_t, typename array_ki_t>
        void
        operator()( problem_t& pb, value_t& tn, state_t& un, array_ki_t& U, value_t& dt, state_t& unp1 )
        {
            auto spb = as_stabilized_problem( pb, roles_t() );

            constexpr bool has_R   = decltype( spb )::has_reaction;
            constexpr bool has_A   = decltype( spb )::has_advection;
            constexpr bool coupled = has_R || has_A;

            static_assert( !coupled || finish_t::can_couple,
                "This finishing procedure has no coupling: the problem must be made of a diffusion only" );
            static_assert( ( !has_R || may_have_reaction ) && ( !has_A || may_have_advection ),
                "The roles of this method give no room to this operator: build the method with a factory whose roles include it" );
            static_assert( !is_decorated || !coupled, "A multirate method of this engine has a diffusion only (mRKC, mROCK2)" );

            using keep_t                   = typename finish_t::template keep<coupled>;
            constexpr std::size_t n_kept   = keep_t::size;
            constexpr std::size_t n_result = sweep_result_storage<n_kept>;

            static_assert( workspace_size<poly_t, finish_t, eig_computer_t, is_embedded, has_R, has_A>() + ( keeps_f_un ? 1 : 0 ) <= N_storage,
                "The work array is too small" );

            // views of the bricks on the work array (see workspace_size), built where they are used
            using f_un_t   = f_un_view_t<array_ki_t>;
            using sweep_t  = work_view<0, sweep_storage<poly_t::uses_u0, n_kept>, array_ki_t>;
            using result_t = typename sweep_t::template sub_view<0, n_result>; // u^{(n)} and the kept stages, that outlive the sweep
            using close_t  = work_view<n_result, finish_t::template close_storage<is_embedded>, array_ki_t>;
            using deco_t   = decorator_view_t<array_ki_t>;

            _info.reset_eval();

            // 1. dimensioning: plan of the step, may reduce dt
            auto const [plan, n_eval_rho] = dimension( spb.diffusion, tn, un, dt, U );
            auto const coeffs             = finish.coefficients( poly, plan );

            // F_D, or the operator that decorates it with the plan of the step (averaged force of a multirate method)
            auto&& f_D = decorated( spb.diffusion, U );

            _info.number_of_stages = finish_t::template number_of_stages<has_R, has_A>( plan );
            _info.evals.diffusion  = n_eval_rho;

            // 2. Chebyshev sweep: u^{(1)}, ..., u^{(d)}, up to K = u^{(d+\ell)} with a coupling, with the step \alpha \Delta t
            std::size_t const n_stages = plan.degree + ( coupled ? finish_t::n_grafted_stages : 0 );
            value_t const h            = coeffs.alpha * dt;

            check_disjoint<sweep_t, deco_t, f_un_t>();

            auto sweep = [&]()
            {
                if constexpr ( keeps_f_un )
                {
                    // a rejected attempt leaves (t^n, u^n) unchanged: F_D( t^n, u^n ) of the previous attempt is still in its slot
                    auto& f_D_un = slot<0>( f_un_t{ U } );
                    if ( !history.previous_rejected )
                    {
                        ++_info.evals.diffusion;
                        f_D( tn, un, f_D_un );
                    }

                    return chebyshev_sweep_from( f_D, poly, plan, n_stages, tn, h, un, f_D_un, sweep_t{ U }, keep_t() );
                }
                else // ! keeps_f_un
                {
                    return chebyshev_sweep( f_D, poly, plan, n_stages, tn, h, un, sweep_t{ U }, keep_t() );
                }
            }();

            check_disjoint<result_t, close_t, deco_t, f_un_t>();

            // 3a. closing of the diffusion: u_D and err_D
            auto diffusion = finish.template close_diffusion<is_embedded, coupled>( f_D, poly, plan, coeffs, sweep, tn, dt, un, close_t{ U } );

            if constexpr ( !is_decorated )
            {
                _info.evals.diffusion += sweep.n_eval + diffusion.n_eval;
            }
            // a decorated operator counts the evaluations of the operators that it calls
            _info.number_of_eval = _info.evals.total();

            if constexpr ( is_embedded )
            {
                static_assert( error_norm<norm_t, state_t, value_t>, "The norm must be callable as n( e, un, unp1, atol, rtol )" );

                auto norm_of = [&]( state_t const& e, state_t const& u ) -> value_t
                {
                    return norm_computer( e, un, u, _info.absolute_tolerance, _info.relative_tolerance );
                };

                history.time = tn;

                // E_D, normalized with u_D
                value_t const err_D = norm_of( diffusion.err_D, diffusion.u_D );

                // 3b. early rejection: the coupling is not computed
                if constexpr ( coupled && finish_t::early_rejection )
                {
                    errors<value_t, has_R, has_A, false> early{};
                    early.diffusion = err_D;

                    if ( dt_controller.early_reject( early ) )
                    {
                        _info.error   = dt_controller.combine( early );
                        _info.success = false;

                        dt_controller.reject( early, dt, history );
                        history.rejected();

                        std::swap( un, unp1 );
                        return;
                    }
                }

                errors<value_t, has_R, has_A> err{};
                err.diffusion = err_D;

                // 3c. coupling with the reaction and the advection: u^{n+1}, E_R and E_A
                if constexpr ( coupled )
                {
                    using couple_t = work_view<n_result, finish_t::template couple_storage<has_R, has_A>, array_ki_t>;
                    check_disjoint<result_t, couple_t, f_un_t>();

                    finish.template couple<is_embedded>( spb, coeffs, sweep, diffusion, tn, dt, couple_t{ U }, unp1, _info.evals, err, norm_of );
                    _info.number_of_eval = _info.evals.total();
                }

                // 4. acceptance or rejection
                _info.error   = dt_controller.combine( err );
                _info.success = _info.error < static_cast<value_t>( 1. );

                value_t const dt_tried = dt;

                if ( _info.success )
                {
                    dt_controller.accept( err, dt, history );
                    history.accepted( _info.error, dt_tried );

                    tn = tn + dt_tried;
                    if constexpr ( !coupled )
                    {
                        std::swap( diffusion.u_D, unp1 );
                    }
                }
                else // ! _info.success
                {
                    dt_controller.reject( err, dt, history );
                    history.rejected();

                    std::swap( un, unp1 );
                }
            }
            else // ! is_embedded
            {
                if constexpr ( coupled )
                {
                    // the errors are not computed
                    errors<value_t, has_R, has_A> err{};
                    auto no_norm = []( state_t const&, state_t const& ) -> value_t
                    {
                        return static_cast<value_t>( 0. );
                    };

                    using couple_t = work_view<n_result, finish_t::template couple_storage<has_R, has_A>, array_ki_t>;
                    check_disjoint<result_t, couple_t, f_un_t>();

                    // 3c. coupling with the reaction and the advection: u^{n+1}
                    finish.template couple<is_embedded>( spb, coeffs, sweep, diffusion, tn, dt, couple_t{ U }, unp1, _info.evals, err, no_norm );
                    _info.number_of_eval = _info.evals.total();
                }
                else // ! coupled
                {
                    std::swap( diffusion.u_D, unp1 );
                }

                tn = tn + dt;
            }
        }

        /**
         * @brief plan of the step and number of evaluations of \f$F\f$ spent by the spectral radius estimator
         *
         * With `fixed_stages`, the estimator is not called and \f$\Delta t\f$ is not reduced. With a decorator, the decorator
         * dimensions the step from its own estimators (`multirate_radii`) and counts their evaluations itself.
         *
         * @param f      operator \f$F\f$
         * @param tn     current time
         * @param un     current state
         * @param dt     current time step, reduced if the family cannot stabilize it
         * @param U      work array: the estimator works in a view of `eig_storage<eig_computer_t>` slots, which does not hold
         *               \f$F(t^n, u^n)\f$ kept after a rejection
         */
        template <typename problem_t, typename state_t, typename array_ki_t>
        std::pair<plan_t, std::size_t>
        dimension( problem_t& f, value_t tn, state_t& un, value_t& dt, array_ki_t& U )
        {
            if constexpr ( is_decorated )
            {
                using eig_t = work_view<0, eig_storage<eig_computer_t>, array_ki_t>;
                check_disjoint<eig_t, f_un_view_t<array_ki_t>>();

                // an estimator takes its work slots by reference
                eig_t U_eig{ U };
                plan_t const plan = decorator.template dimension<
                    is_embedded>( poly, fixed_plan, stage_policy, eig_computer, f, tn, un, dt, U_eig, _info.evals, history.previous_rejected );
                return { plan, 0 };
            }
            else if constexpr ( is_fixed_stages )
            {
                return { fixed_plan, 0 };
            }
            else // ! is_decorated && ! is_fixed_stages
            {
                std::size_t n_eval = 0;
                auto f_counter     = [&n_eval, &f]( value_t t, state_t& u, state_t& du ) -> void
                {
                    ++n_eval;
                    f( t, u, du );
                };

                using eig_t = work_view<0, eig_storage<eig_computer_t>, array_ki_t>;
                check_disjoint<eig_t, f_un_view_t<array_ki_t>>();

                // an estimator takes its work slots by reference
                eig_t U_eig{ U };
                value_t const rho = eig_computer( f_counter, tn, un, dt, U_eig );
                return { poly.plan( rho, dt ), n_eval };
            }
        }

        /**
         * @brief the operator of the phases 2 and 3: \f$F_D\f$ itself, or the operator that decorates it with the plan of the step
         *
         * @param f operator \f$F_D\f$ of the problem
         * @param U work array: a decorated operator works in a view of `decorator_t::storage` slots (`decorator_view_t`)
         */
        template <typename problem_t, typename array_ki_t>
        decltype( auto )
        decorated( problem_t& f, array_ki_t& U )
        {
            if constexpr ( is_decorated )
            {
                return decorator.template decorate<N_step>( f, U, _info.evals );
            }
            else // ! is_decorated
            {
                return ( f );
            }
        }

        /**
         * @brief same method with a fixed number of stages
         *
         * @param s number of stages
         * @throw std::invalid_argument if \f$s\f$ is not valid for the family (for ROCK2 and ROCK4: not tabulated)
         */
        auto
        stages( std::size_t s ) const
            requires( !is_decorated )
        {
            using fixed_method_t = stabilized_rk<poly_t, finish_t, controller_t, is_embedded, fixed_stages, eig_computer_t, norm_t, roles_t>;

            return rebind<fixed_method_t>( fixed_stages{ s }, dt_controller, norm_computer );
        }

        /**
         * @brief same multirate method with fixed numbers of macro stages \f$s\f$ and micro stages \f$m\f$ and a fixed micro step
         * \f$\eta\f$
         *
         * @param p \f$s\f$, \f$m\f$ and \f$\eta\f$
         * @throw std::invalid_argument if \f$s\f$ is not valid for the family (for ROCK2: not tabulated)
         */
        auto
        stages( fixed_multirate<value_t> const& p ) const
            requires is_decorated
        {
            using fixed_method_t = stabilized_rk<poly_t, finish_t, controller_t, is_embedded, fixed_multirate<value_t>, eig_computer_t, norm_t, roles_t, decorator_t>;

            return rebind<fixed_method_t>( p, dt_controller, norm_computer );
        }

        /**
         * @brief same method with another norm of the error estimate
         *
         * @param n norm, a callable `n( e, un, unp1, atol, rtol )` (see `error_norm`)
         */
        template <typename new_norm_t>
        auto
        norm( new_norm_t const& n ) const
        {
            using method_t = stabilized_rk<poly_t, finish_t, controller_t, is_embedded, stage_policy_t, eig_computer_t, new_norm_t, roles_t, decorator_t>;

            return rebind<method_t>( stage_policy, dt_controller, n );
        }

        /**
         * @brief same method with another controller of the time step
         *
         * @param c controller (see `step_controller`)
         */
        template <typename new_controller_t>
        auto
        controller( new_controller_t const& c ) const
        {
            using method_t = stabilized_rk<poly_t, finish_t, new_controller_t, is_embedded, stage_policy_t, eig_computer_t, norm_t, roles_t, decorator_t>;

            return rebind<method_t>( stage_policy, c, norm_computer );
        }

        /**
         * @brief builds a method of another type from the parameters of this one and keeps its tolerances
         *
         * @tparam method_t type of the new method
         * @param stage_policy_ policy of the number of stages of the new method
         * @param controller_   controller of the new method
         * @param norm_         norm of the new method
         */
        template <typename method_t, typename new_stage_policy_t, typename new_controller_t, typename new_norm_t>
        auto
        rebind( new_stage_policy_t const& stage_policy_, new_controller_t const& controller_, new_norm_t const& norm_ ) const
        {
            method_t method( poly, stage_policy_, eig_computer, controller_, norm_, finish, decorator );
            method.info().absolute_tolerance = _info.absolute_tolerance;
            method.info().relative_tolerance = _info.relative_tolerance;
            return method;
        }

        /**
         * @brief gets `iteration_info` object
         */
        auto&
        info()
        {
            return _info;
        }

        /**
         * @brief gets `iteration_info` object (constant version)
         */
        auto const&
        info() const
        {
            return _info;
        }

        /**
         * @brief set absolute tolerance in chained config
         *
         * @param tol_ tolerance
         * @return auto& returns this object
         */
        auto&
        abs_tol( value_t tol_ )
            requires is_embedded
        {
            info().absolute_tolerance = tol_;
            return *this;
        }

        /**
         * @brief set relative tolerance in chained config
         *
         * @param tol_ tolerance
         * @return auto& returns this object
         */
        auto&
        rel_tol( value_t tol_ )
            requires is_embedded
        {
            info().relative_tolerance = tol_;
            return *this;
        }
    };

} // namespace ponio::runge_kutta::stabilized
