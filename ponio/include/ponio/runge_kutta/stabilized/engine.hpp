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
#include "polynomial.hpp"
#include "problem.hpp"
#include "spectral_radius.hpp"
#include "stage_policy.hpp"
#include "sweep.hpp"

// NOLINTEND(misc-include-cleaner)

namespace ponio::runge_kutta::stabilized
{
    /**
     * @class stabilized_rk
     * @brief stabilized explicit Runge-Kutta method: a polynomial family, a finishing procedure, a controller
     *
     * The problem given to the method is first seen as a `stabilized_problem` by `as_stabilized_problem`, with the roles given by the
     * factory of the method. A step is made of
     * 1. the dimensioning: plan of the step (number of stages \f$s\f$...) from the spectral radius of \f$F_D\f$, or from the fixed
     *    number of stages;
     * 2. the Chebyshev sweep: stages \f$u^{(1)}, \dots, u^{(d)}\f$, with \f$d\f$ the degree of the plan;
     * 3. the finishing procedure: \f$u^{n+1}\f$ and, for an embedded method, an error estimate;
     * 4. for an embedded method, the norm of the error estimate, the acceptance or rejection of the step and the new time step, given
     *    by the controller.
     *
     * @tparam poly_t         family of polynomials (`rock2_poly`, `rock4_poly`, `rkc1_poly`, `rkc2_poly`, `rkl1_poly`, `rkl2_poly`)
     * @tparam finish_t       finishing procedure (`no_finish`, `rock2_finish`, `rock4_finish`)
     * @tparam controller_t   controller of the time step (`fixed_step_controller`, or a `step_controller`: `rock_standard<p>`,
     *                        `watts_gustafsson<p>`, `pirock_controller`)
     * @tparam _is_embedded   define if method is used as adaptive or constant time step method
     * @tparam stage_policy_t policy of the number of stages (`adaptive_stages` or `fixed_stages`)
     * @tparam eig_computer_t type of computer of spectral radius (unused with `fixed_stages`)
     * @tparam norm_t         norm of the error estimate (`scaled_rms_max`, `scaled_rms_unp1`, `scaled_max_norm`, or an `error_norm`)
     * @tparam roles_t        roles of the operators of the problem (`roles::single`, `roles::imex`, `roles::rda`...)
     */
    template <stabilized_polynomial poly_t,
        typename finish_t,
        typename controller_t,
        bool _is_embedded       = false,
        typename stage_policy_t = adaptive_stages,
        typename eig_computer_t = power_method,
        typename norm_t         = scaled_rms_max,
        typename roles_t        = roles::single>
    struct stabilized_rk
    {
        using value_t = typename poly_t::value_t;
        using plan_t  = typename poly_t::plan_t;

        static constexpr bool is_stabilized_method = true;
        static constexpr bool is_embedded          = _is_embedded;
        static constexpr bool is_fixed_stages      = is_fixed_stages_v<stage_policy_t>;
        static constexpr std::size_t N_stages      = stages::dynamic;
        // 3 slots at least for the power method
        static constexpr std::size_t N_storage = std::max(
            { sweep_storage<poly_t::uses_u0, finish_t::keep::size>, finish_t::template n_storage<is_embedded>, std::size_t{ 3 } } );
        static constexpr std::size_t order   = poly_t::order;
        static constexpr std::string_view id = poly_t::id;

        static_assert( !is_embedded || step_controller<controller_t, value_t>, "An embedded method needs a step controller" );

        iteration_info<stabilized_rk> _info;

        poly_t poly;
        finish_t finish;
        controller_t dt_controller;
        stage_policy_t stage_policy;
        eig_computer_t eig_computer;
        norm_t norm_computer;
        plan_t fixed_plan;                  // plan of a fixed number of stages, computed once
        step_history<value_t> history = {}; // history of the attempts, read by the controller

        /**
         * @brief Construct a method with adaptive number of stages and power method
         */
        stabilized_rk()
            requires( !is_fixed_stages && std::default_initializable<eig_computer_t> )
            : _info( default_config::tol, default_config::tol )
            , poly()
            , finish()
            , dt_controller()
            , stage_policy()
            , eig_computer()
            , norm_computer()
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
         * @throw std::invalid_argument if a fixed number of stages is not valid for the family
         */
        template <typename eig_t>
        stabilized_rk( poly_t const& poly_,
            stage_policy_t const& stage_policy_,
            eig_t&& eig_computer_,
            controller_t const& controller_ = {},
            norm_t const& norm_             = {} )
            : _info( default_config::tol, default_config::tol )
            , poly( poly_ )
            , finish()
            , dt_controller( controller_ )
            , stage_policy( stage_policy_ )
            , eig_computer( std::forward<eig_t>( eig_computer_ ) )
            , norm_computer( norm_ )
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

            static_assert( !decltype( spb )::has_reaction && !decltype( spb )::has_advection,
                "This finishing procedure has no coupling: the problem must be made of a diffusion only" );

            auto& f_D = spb.diffusion;

            _info.reset_eval();

            // 1. dimensioning: plan of the step, may reduce dt
            auto const [plan, n_eval_rho] = dimension( f_D, tn, un, dt, U );

            // 2. Chebyshev sweep: u^{(1)}, ..., u^{(d+\ell)}
            auto sweep = chebyshev_sweep( f_D, poly, plan, plan.degree + finish_t::ell, tn, dt, un, U, typename finish_t::keep() );

            // 3. finishing procedure: u_D and err_D
            auto diffusion = finish.template close_diffusion<is_embedded>( f_D, poly, plan, sweep, tn, dt, un, U );

            _info.number_of_stages = plan.s;
            _info.evals.diffusion  = n_eval_rho + sweep.n_eval + diffusion.n_eval;
            _info.number_of_eval   = _info.evals.total();

            // 4. acceptance or rejection
            if constexpr ( is_embedded )
            {
                static_assert( error_norm<norm_t, state_t, value_t>, "The norm must be callable as n( e, un, unp1, atol, rtol )" );

                errors<value_t> err{};
                err.diffusion = norm_computer( diffusion.err_D, un, diffusion.u_D, _info.absolute_tolerance, _info.relative_tolerance );

                _info.error   = dt_controller.combine( err );
                _info.success = _info.error < static_cast<value_t>( 1. );

                history.time           = tn;
                value_t const dt_tried = dt;

                if ( _info.success )
                {
                    dt_controller.accept( err, dt, history );
                    history.accepted( _info.error, dt_tried );

                    tn = tn + dt_tried;
                    std::swap( diffusion.u_D, unp1 );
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
                tn = tn + dt;
                std::swap( diffusion.u_D, unp1 );
            }
        }

        /**
         * @brief plan of the step and number of evaluations of \f$F\f$ spent by the spectral radius estimator
         *
         * With `fixed_stages`, the estimator is not called and \f$\Delta t\f$ is not reduced.
         *
         * @param f  operator \f$F\f$
         * @param tn current time
         * @param un current state
         * @param dt current time step, reduced if the family cannot stabilize it
         * @param U  work array
         */
        template <typename problem_t, typename state_t, typename array_ki_t>
        std::pair<plan_t, std::size_t>
        dimension( problem_t& f, value_t tn, state_t& un, value_t& dt, array_ki_t& U )
        {
            if constexpr ( is_fixed_stages )
            {
                return { fixed_plan, 0 };
            }
            else // ! is_fixed_stages
            {
                std::size_t n_eval = 0;
                auto f_counter     = [&n_eval, &f]( value_t t, state_t& u, state_t& du ) -> void
                {
                    ++n_eval;
                    f( t, u, du );
                };

                value_t const rho = eig_computer( f_counter, tn, un, dt, U );
                return { poly.plan( rho, dt ), n_eval };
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
        {
            using fixed_method_t = stabilized_rk<poly_t, finish_t, controller_t, is_embedded, fixed_stages, eig_computer_t, norm_t, roles_t>;

            return rebind<fixed_method_t>( fixed_stages{ s }, dt_controller, norm_computer );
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
            using method_t = stabilized_rk<poly_t, finish_t, controller_t, is_embedded, stage_policy_t, eig_computer_t, new_norm_t, roles_t>;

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
            using method_t = stabilized_rk<poly_t, finish_t, new_controller_t, is_embedded, stage_policy_t, eig_computer_t, norm_t, roles_t>;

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
            method_t method( poly, stage_policy_, eig_computer, controller_, norm_ );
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
