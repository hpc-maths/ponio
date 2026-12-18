// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <array>
#include <cstddef>
#include <stdexcept>

#include "sweep.hpp"
#include "workspace.hpp"

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief result of the closing of the stabilized part of a step
     *
     * @tparam state_t type of state
     */
    template <typename state_t>
    struct diffusion_result
    {
        state_t& u_D;       ///< \f$u_D\f$, estimation of \f$u^{n+1}\f$ by the stabilized part (a slot of the work array)
        state_t& err_D;     ///< \f$err_D\f$, embedded error estimate (meaningful only for an embedded method)
        std::size_t n_eval; ///< number of evaluations of \f$F\f$
    };

    /**
     * @brief coefficients of a step of a finishing procedure whose recurrence runs with the step \f$\Delta t\f$
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t>
    struct unit_step_coefficients
    {
        value_t alpha = static_cast<value_t>( 1. ); ///< the recurrence runs with the step \f$\alpha\Delta t = \Delta t\f$
    };

    /**
     * @brief members common to the finishing procedures without coupling (diffusion only)
     *
     * A finishing procedure gives to the engine
     * - `n_grafted_stages`: the number \f$\ell\f$ of stages of the sweep beyond its degree with a coupling; `can_couple`,
     *   `early_rejection`: whether it couples a reaction or an advection to the diffusion, and whether an embedded method
     *   may reject a step before the coupling;
     * - `keep<coupled>`: the stages kept by the Chebyshev sweep, `keeps_f_un<is_embedded>`: whether \f$F(t^n, u^n)\f$ is kept after a
     *   rejection;
     * - `close_storage<is_embedded>`: the number of slots of the work view of `close_diffusion`, and with a coupling
     *   `couple_storage<has_R, has_A>`: the number of slots of the work view of `couple`;
     * - `polynomial<poly_t>()`, `coefficients( poly, plan )`, `number_of_stages<has_R, has_A>( plan )`;
     * - `close_diffusion` and, with a coupling, `couple`.
     */
    struct uncoupled_finish
    {
        static constexpr std::size_t n_grafted_stages = 0;
        static constexpr bool can_couple              = false;
        static constexpr bool early_rejection         = false;

        template <bool coupled>
        using keep = keep_stages<>;

        template <bool is_embedded>
        static constexpr bool keeps_f_un = false;

        /**
         * @brief default family of polynomials
         */
        template <typename poly_t>
        static poly_t
        polynomial()
        {
            return poly_t();
        }

        /**
         * @brief \f$\alpha = 1\f$
         */
        template <typename poly_t>
        static unit_step_coefficients<typename poly_t::value_t>
        coefficients( poly_t const&, typename poly_t::plan_t const& )
        {
            return {};
        }

        /**
         * @brief number of stages of a step: \f$s\f$
         *
         * @param plan plan of the step
         */
        template <bool has_R, bool has_A, typename plan_t>
        static std::size_t
        number_of_stages( plan_t const& plan )
        {
            return plan.s;
        }
    };

    /**
     * @brief no finishing procedure: \f$u^{n+1} = u^{(s)}\f$ (RKC, RKL)
     *
     * There is no embedded error estimate.
     */
    struct no_finish : uncoupled_finish
    {
        template <bool is_embedded>
        static constexpr std::size_t close_storage = 0;

        /**
         * @brief returns the last stage of the sweep
         *
         * @param sweep result of the Chebyshev sweep
         */
        template <bool is_embedded, bool coupled, typename problem_t, typename poly_t, typename coefficients_t, typename sweep_t, typename value_t, typename state_t, typename view_t>
        diffusion_result<state_t>
        close_diffusion( problem_t&,
            poly_t const&,
            typename poly_t::plan_t const&,
            coefficients_t const&,
            sweep_t& sweep,
            value_t,
            value_t,
            state_t&,
            view_t const& ) const
        {
            static_assert( !is_embedded, "Runge-Kutta-Chebyshev and Runge-Kutta-Legendre methods have no embedded error estimate" );

            return { sweep.u_n, sweep.u_n, 0 };
        }
    };

    /**
     * @brief no finishing procedure, \f$u^{n+1} = u^{(s)}\f$, with the embedded error estimate of a first order family from its last
     * three stages (mRKC of PR #109, after the mRKC of Rosilho de Souza)
     *
     * With \f$c_j = P_j'(0)\f$ and \f$d_j = P_j''(0)\f$ (\f$c_0 = d_0 = 0\f$, \f$c_s = 1\f$), the estimate
     * \f[
     *   err = a_1 u^{(s-2)} + a_2 u^{(s-1)} + a_3 u^{(s)}
     * \f]
     * solves \f$\sum_i a_i = 0\f$, \f$\sum_i a_i c_i = 0\f$ and \f$\sum_i a_i d_i = d_s - 1\f$: on \f$u' = \lambda u\f$ it is the term
     * \f$\frac{d_s - 1}{2}(\lambda\Delta t)^2u^n\f$ of the local error. It needs \f$s \geq 2\f$. The method without error estimate
     * is `no_finish`, which does not keep \f$u^{(s-2)}\f$ and \f$u^{(s-1)}\f$.
     */
    struct rkc1_embedded_finish : uncoupled_finish
    {
        /**
         * @brief stages kept by the Chebyshev sweep: \f$u^{(s-2)}\f$ and \f$u^{(s-1)}\f$
         */
        template <bool coupled>
        using keep = keep_stages<-2, -1>;

        /**
         * @brief number of slots of the work view of `close_diffusion`: the error estimate when embedded
         *
         * @tparam is_embedded true for an embedded method
         */
        template <bool is_embedded>
        static constexpr std::size_t close_storage = is_embedded ? 1 : 0;

        /**
         * @brief weights \f$a_1\f$, \f$a_2\f$, \f$a_3\f$ of the error estimate
         *
         * @param poly family of polynomials
         * @param plan plan of the step, \f$s \geq 2\f$
         * @throw std::invalid_argument if \f$s < 2\f$
         */
        template <typename poly_t>
        static std::array<typename poly_t::value_t, 3>
        weights( poly_t const& poly, typename poly_t::plan_t const& plan )
        {
            using value_t = typename poly_t::value_t;

            if ( plan.s < 2 )
            {
                throw std::invalid_argument( "the embedded error estimate of a first order stabilized method needs at least 2 stages" );
            }

            value_t const one = static_cast<value_t>( 1. );

            value_t const c_sm2 = poly.dP0( plan, plan.s - 2 );
            value_t const c_sm1 = poly.dP0( plan, plan.s - 1 );
            value_t const d_sm2 = poly.ddP0( plan, plan.s - 2 );
            value_t const d_sm1 = poly.ddP0( plan, plan.s - 1 );
            value_t const d_s   = poly.ddP0( plan, plan.s );

            // a_1 = (1 - c_{s-1}) M, a_2 = (c_{s-2} - 1) M, a_3 = (c_{s-1} - c_{s-2}) M
            // with
            // M = (d_s - 1) / ( (c_{s-2} - 1)(d_{s-1} - d_s) - (c_{s-1} - 1)(d_{s-2} - d_s) )
            value_t const M = ( d_s - one ) / ( ( c_sm2 - one ) * ( d_sm1 - d_s ) - ( c_sm1 - one ) * ( d_sm2 - d_s ) );

            return { ( one - c_sm1 ) * M, ( c_sm2 - one ) * M, ( c_sm1 - c_sm2 ) * M };
        }

        /**
         * @brief returns the last stage of the sweep and, for an embedded method, the error estimate
         *
         * @param poly  family of polynomials, of order 1
         * @param plan  plan of the step
         * @param sweep result of the Chebyshev sweep, \f$u^{(s)}\f$ and the kept stages \f$u^{(s-2)}\f$, \f$u^{(s-1)}\f$
         * @param U     work view of `close_storage<is_embedded>` slots
         */
        template <bool is_embedded, bool coupled, typename problem_t, typename poly_t, typename coefficients_t, typename sweep_t, typename value_t, typename state_t, typename view_t>
        diffusion_result<state_t>
        close_diffusion( problem_t&,
            poly_t const& poly,
            typename poly_t::plan_t const& plan,
            coefficients_t const&,
            sweep_t& sweep,
            value_t,
            value_t,
            state_t&,
            view_t const& U ) const
        {
            static_assert( poly_t::order == 1, "The error estimate from the last three stages is the one of a first order method" );

            // work view slots:
            // | slot  | variables | mathematic representation |
            // |-------|-----------|---------------------------|
            // | sweep | u_s       | $u^{(s)}$, last stage     |
            // | sweep | u_sm2     | $u^{(s-2)}$, kept stage   |
            // | sweep | u_sm1     | $u^{(s-1)}$, kept stage   |
            // | 0     | err       | error estimate (embedded) |

            auto& u_s = sweep.u_n;

            if constexpr ( is_embedded )
            {
                auto& u_sm2 = slot<0>( sweep.u_kept );
                auto& u_sm1 = slot<1>( sweep.u_kept );
                auto& err   = slot<0>( U );

                auto const [a_1, a_2, a_3] = weights( poly, plan );

                // err = a_1 u^{(s-2)} + a_2 u^{(s-1)} + a_3 u^{(s)}
                err = a_1 * u_sm2 + a_2 * u_sm1 + a_3 * u_s;

                return { u_s, err, 0 };
            }
            else // ! is_embedded
            {
                return { u_s, u_s, 0 };
            }
        }
    };

    /**
     * @brief four-stage finishing procedure of ROCK4
     *
     * A 4-stage explicit Runge-Kutta method of tableau \f$(a_{ij}, b_i)\f$ (`fpa`, `fpb`) applied from \f$u^{(s-4)}\f$; the embedded
     * error estimate uses the weights `fpbe` and one more evaluation of \f$F\f$ at \f$u^{n+1}\f$.
     */
    struct rock4_finish : uncoupled_finish
    {
        /**
         * @brief number of slots of the work view of `close_diffusion`: four slopes, a stage, and \f$F(u^{n+1})\f$ when embedded
         *
         * @tparam is_embedded true for an embedded method
         */
        template <bool is_embedded>
        static constexpr std::size_t close_storage = is_embedded ? 6 : 5;

        /**
         * @brief computes \f$u^{n+1}\f$ and the embedded error estimate
         *
         * @param f     operator \f$F\f$
         * @param plan  plan of the step
         * @param sweep result of the Chebyshev sweep, \f$u^{(s-4)}\f$
         * @param tn    current time
         * @param dt    time step
         * @param U     work view of `close_storage<is_embedded>` slots
         */
        template <bool is_embedded, bool coupled, typename problem_t, typename poly_t, typename coefficients_t, typename sweep_t, typename value_t, typename state_t, typename view_t>
        diffusion_result<state_t>
        close_diffusion( problem_t& f,
            poly_t const&,
            typename poly_t::plan_t const& plan,
            coefficients_t const&,
            sweep_t& sweep,
            value_t tn,
            value_t dt,
            state_t&,
            view_t const& U ) const
        {
            using rock_coeff = typename poly_t::rock_coeff;

            // work view slots:
            // | slot  | variables | mathematic representation           |
            // |-------|-----------|-------------------------------------|
            // | sweep | u_sm4     | $u^{(s-4)}$ last stage of the sweep |
            // | 0     | k_1       | $F(u^{(s-4)})$                      |
            // | 1     | v         | current stage of the finishing      |
            // | 1     | unp1      | estimation of $u^{n+1}$             |
            // | 2     | k_2       | second slope                        |
            // | 3     | k_3       | third slope                         |
            // | 4     | k_4       | fourth slope                        |
            // | 4     | err       | embedded error estimate             |
            // | 5     | k_5       | $F(u^{n+1})$ (embedded)             |

            auto& u_sm4 = sweep.u_n;
            auto& k_1   = slot<0>( U );
            auto& v     = slot<1>( U );
            auto& k_2   = slot<2>( U );
            auto& k_3   = slot<3>( U );
            auto& k_4   = slot<4>( U );

            auto const& fpa = rock_coeff::fpa[plan.deg_index - 1];
            auto const& fpb = rock_coeff::fpb[plan.deg_index - 1];

            value_t const a_21 = dt * fpa[0];
            value_t const a_31 = dt * fpa[1];
            value_t const a_32 = dt * fpa[2];
            value_t const a_41 = dt * fpa[3];
            value_t const a_42 = dt * fpa[4];
            value_t const a_43 = dt * fpa[5];
            value_t const b_1  = dt * fpb[0];
            value_t const b_2  = dt * fpb[1];
            value_t const b_3  = dt * fpb[2];
            value_t const b_4  = dt * fpb[3];

            value_t const t_sm4 = sweep.t_n;

            // k_1 = F( u^{(s-4)} )
            f( t_sm4, u_sm4, k_1 );

            // k_2 = F( u^{(s-4)} + a_{21} \Delta t k_1 )
            v = u_sm4 + a_21 * k_1;
            f( t_sm4 + a_21, v, k_2 );

            // k_3 = F( u^{(s-4)} + a_{31} \Delta t k_1 + a_{32} \Delta t k_2 )
            v = u_sm4 + a_31 * k_1 + a_32 * k_2;
            f( t_sm4 + a_31 + a_32, v, k_3 );

            // k_4 = F( u^{(s-4)} + a_{41} \Delta t k_1 + a_{42} \Delta t k_2 + a_{43} \Delta t k_3 )
            v = u_sm4 + a_41 * k_1 + a_42 * k_2 + a_43 * k_3;
            f( t_sm4 + a_41 + a_42 + a_43, v, k_4 );

            // u^{n+1} = u^{(s-4)} + \Delta t ( b_1 k_1 + b_2 k_2 + b_3 k_3 + b_4 k_4 )
            auto& unp1 = v;
            unp1       = u_sm4 + b_1 * k_1 + b_2 * k_2 + b_3 * k_3 + b_4 * k_4;

            if constexpr ( is_embedded )
            {
                auto const& fpbe = rock_coeff::fpbe[plan.deg_index - 1];

                value_t const bh_1 = dt * ( fpbe[0] - fpb[0] );
                value_t const bh_2 = dt * ( fpbe[1] - fpb[1] );
                value_t const bh_3 = dt * ( fpbe[2] - fpb[2] );
                value_t const bh_4 = dt * ( fpbe[3] - fpb[3] );
                value_t const bh_5 = dt * fpbe[4];

                // k_5 = F( u^{n+1} )
                auto& k_5 = slot<5>( U );
                f( tn + dt, unp1, k_5 );

                // err goes to the slot of k_4, an output of F (see rock2_finish)
                // err = \Delta t ( \hat{b}_1 k_1 + \hat{b}_2 k_2 + \hat{b}_3 k_3 + \hat{b}_4 k_4 + \hat{b}_5 k_5 )
                // with
                // \hat{b}_i = b^e_i - b_i
                auto& err = k_4;
                err       = bh_1 * k_1 + bh_2 * k_2 + bh_3 * k_3 + bh_4 * k_4 + bh_5 * k_5;

                return { unp1, err, 5 };
            }
            else // ! is_embedded
            {
                return { unp1, unp1, 4 };
            }
        }
    };

} // namespace ponio::runge_kutta::stabilized
