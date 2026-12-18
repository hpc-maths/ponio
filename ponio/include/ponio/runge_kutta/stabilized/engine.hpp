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
#include "finish.hpp"
#include "polynomial.hpp"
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
     * A step is made of
     * 1. the dimensioning: plan of the step (number of stages \f$s\f$...) from the spectral radius of \f$F\f$, or from the fixed number
     *    of stages;
     * 2. the Chebyshev sweep: stages \f$u^{(1)}, \dots, u^{(d)}\f$, with \f$d\f$ the degree of the plan;
     * 3. the finishing procedure: \f$u^{n+1}\f$ and, for an embedded method, an error estimate;
     * 4. the acceptance or rejection of the step and the new time step, for an embedded method.
     *
     * @tparam poly_t         family of polynomials (`rock2_poly`, `rock4_poly`, `rkc1_poly`, `rkc2_poly`, `rkl1_poly`, `rkl2_poly`)
     * @tparam finish_t       finishing procedure (`no_finish`, `rock2_finish`, `rock4_finish`)
     * @tparam controller_t   controller of the time step (`fixed_step_controller`, `rock2_controller`, `rock4_controller`)
     * @tparam _is_embedded   define if method is used as adaptive or constant time step method
     * @tparam stage_policy_t policy of the number of stages (`adaptive_stages` or `fixed_stages`)
     * @tparam eig_computer_t type of computer of spectral radius (unused with `fixed_stages`)
     */
    template <stabilized_polynomial poly_t,
        typename finish_t,
        typename controller_t,
        bool _is_embedded       = false,
        typename stage_policy_t = adaptive_stages,
        typename eig_computer_t = power_method>
    struct stabilized_rk
    {
        using value_t = typename poly_t::value_t;
        using plan_t  = typename poly_t::plan_t;

        static constexpr bool is_embedded      = _is_embedded;
        static constexpr bool is_fixed_stages  = is_fixed_stages_v<stage_policy_t>;
        static constexpr std::size_t N_stages  = stages::dynamic;
        static constexpr std::size_t N_storage = std::max(
            { sweep_storage<poly_t::uses_u0, finish_t::keep::size>, finish_t::template n_storage<is_embedded>, std::size_t{ 3 } } ); // 3
                                                                                                                                     // for
                                                                                                                                     // the
                                                                                                                                     // power
                                                                                                                                     // method
        static constexpr std::size_t order   = poly_t::order;
        static constexpr std::string_view id = poly_t::id;

        static_assert( !is_embedded || !std::same_as<controller_t, fixed_step_controller>, "An embedded method needs a controller" );

        iteration_info<stabilized_rk> _info;

        poly_t poly;
        finish_t finish;
        controller_t controller;
        stage_policy_t stage_policy;
        eig_computer_t eig_computer;
        plan_t fixed_plan; // plan of a fixed number of stages, computed once

        /**
         * @brief Construct a method with adaptive number of stages and power method
         */
        stabilized_rk()
            requires( !is_fixed_stages && std::default_initializable<eig_computer_t> )
            : _info( default_config::tol, default_config::tol )
            , poly()
            , finish()
            , controller()
            , stage_policy()
            , eig_computer()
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
         * @throw std::invalid_argument if a fixed number of stages is not valid for the family
         */
        template <typename eig_t>
        stabilized_rk( poly_t const& poly_, stage_policy_t const& stage_policy_, eig_t&& eig_computer_, controller_t const& controller_ = {} )
            : _info( default_config::tol, default_config::tol )
            , poly( poly_ )
            , finish()
            , controller( controller_ )
            , stage_policy( stage_policy_ )
            , eig_computer( std::forward<eig_t>( eig_computer_ ) )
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
         * @tparam problem_t  type of \f$F\f$
         * @tparam state_t    type of current state
         * @tparam array_ki_t type of the work array
         * @param f    operator \f$F\f$
         * @param tn   current time
         * @param un   current state
         * @param U    work array
         * @param dt   current time step
         * @param unp1 returns solution at time \f$t^{n+1} = t^n + \Delta t\f$
         */
        template <typename problem_t, typename state_t, typename array_ki_t>
        void
        operator()( problem_t& f, value_t& tn, state_t& un, array_ki_t& U, value_t& dt, state_t& unp1 )
        {
            _info.reset_eval();

            // 1. dimensioning: plan of the step, may reduce dt
            auto const [plan, n_eval_rho] = dimension( f, tn, un, dt, U );

            // 2. Chebyshev sweep: u^{(1)}, ..., u^{(d+\ell)}
            auto sweep = chebyshev_sweep( f, poly, plan, plan.degree + finish_t::ell, tn, dt, un, U, typename finish_t::keep() );

            // 3. finishing procedure: u_D and err_D
            auto diffusion = finish.template close_diffusion<is_embedded>( f, poly, plan, sweep, tn, dt, un, U );

            _info.number_of_stages = plan.s;
            _info.number_of_eval   = n_eval_rho + sweep.n_eval + diffusion.n_eval;

            // 4. acceptance or rejection
            if constexpr ( is_embedded )
            {
                _info.error   = controller.error( diffusion.u_D, un, diffusion.err_D, _info.absolute_tolerance, _info.relative_tolerance );
                _info.success = _info.error < static_cast<value_t>( 1. );

                value_t const new_dt = controller.new_time_step( _info.error, dt );

                if ( _info.success )
                {
                    tn = tn + dt;
                    std::swap( diffusion.u_D, unp1 );
                }
                else // ! _info.success
                {
                    std::swap( un, unp1 );
                }

                dt = new_dt;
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
            using fixed_method_t = stabilized_rk<poly_t, finish_t, controller_t, is_embedded, fixed_stages, eig_computer_t>;

            fixed_method_t method( poly, fixed_stages{ s }, eig_computer, controller );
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
