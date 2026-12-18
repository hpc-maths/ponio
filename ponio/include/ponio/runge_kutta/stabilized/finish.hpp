// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <cstddef>

#include "sweep.hpp"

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
     * @brief no finishing procedure: \f$u^{n+1} = u^{(s)}\f$ (RKC, RKL)
     *
     * There is no embedded error estimate.
     */
    struct no_finish
    {
        static constexpr std::size_t ell = 0;
        using keep                       = keep_stages<>;

        template <bool is_embedded>
        static constexpr std::size_t n_storage = 0;

        /**
         * @brief returns the last stage of the sweep
         *
         * @param sweep result of the Chebyshev sweep
         */
        template <bool is_embedded, typename problem_t, typename poly_t, typename plan_t, typename sweep_t, typename value_t, typename state_t, typename array_t>
        diffusion_result<state_t>
        close_diffusion( problem_t&, poly_t const&, plan_t const&, sweep_t& sweep, value_t, value_t, state_t&, array_t& ) const
        {
            static_assert( !is_embedded, "Runge-Kutta-Chebyshev and Runge-Kutta-Legendre methods have no embedded error estimate" );

            return { sweep.u_n, sweep.u_n, 0 };
        }
    };

    /**
     * @brief two-stage finishing procedure of ROCK2
     *
     * With \f$\sigma\f$ and \f$\tau\f$ of the tabulated degree (`fp1`, and `fp2` \f$= -\sigma(1-\tau/\sigma^2)\f$):
     * \f[
     *   u^{\star(s-1)} = u^{(s-2)} + \sigma\Delta t F(u^{(s-2)}),\quad
     *   err_D = \sigma\left(1-\frac{\tau}{\sigma^2}\right)\Delta t\left(F(u^{\star(s-1)}) - F(u^{(s-2)})\right),\quad
     *   u^{\star(s)} = u^{\star(s-1)} + \sigma\Delta t F(u^{\star(s-1)}) - err_D
     * \f]
     */
    struct rock2_finish
    {
        static constexpr std::size_t ell = 0;
        using keep                       = keep_stages<>;

        template <bool is_embedded>
        static constexpr std::size_t n_storage = 4;

        /**
         * @brief computes \f$u^{\star(s)}\f$ and \f$err_D\f$
         *
         * @param f     operator \f$F\f$
         * @param plan  plan of the step
         * @param sweep result of the Chebyshev sweep, \f$u^{(s-2)}\f$ in slot 1
         * @param dt    time step
         * @param U     work array
         */
        template <bool is_embedded, typename problem_t, typename poly_t, typename plan_t, typename sweep_t, typename value_t, typename state_t, typename array_t>
        diffusion_result<state_t>
        close_diffusion( problem_t& f, poly_t const&, plan_t const& plan, sweep_t& sweep, value_t, value_t dt, state_t&, array_t& U ) const
        {
            using rock_coeff = typename poly_t::rock_coeff;

            // U worker references:
            // | index | variables  | mathematic representation              |
            // |-------|------------|----------------------------------------|
            // | 1     | u_sm2      | $u^{(s-2)}$ last stage of the sweep    |
            // | 1     | us_s       | $u^{\star(s)}$ estimation of $u^{n+1}$ |
            // | 3     | fe_tmp     | $F(u^{(s-2)})$                         |
            // | 3     | err_D      | $err_D$ (embedded)                     |
            // | 0     | us_sm1     | $u^{\star(s-1)}$                       |
            // | 2     | fe_tmp_bis | $F(u^{\star(s-1)})$                    |

            auto& u_sm2      = sweep.u_n;
            auto& us_sm1     = U[0];
            auto& fe_tmp_bis = U[2];
            auto& fe_tmp     = U[3];

            value_t const t_sm2     = sweep.t_n;
            value_t const delta_t_1 = dt * rock_coeff::fp1[plan.deg_index - 1]; // \sigma \Delta t
            value_t const delta_t_2 = dt * rock_coeff::fp2[plan.deg_index - 1]; // -\sigma (1 - \tau/\sigma^2) \Delta t

            // u^{\star(s-1)} = u^{(s-2)} + \sigma \Delta t F( u^{(s-2)} )
            f( t_sm2, u_sm2, fe_tmp );
            us_sm1 = u_sm2 + delta_t_1 * fe_tmp;

            f( t_sm2 + delta_t_1, us_sm1, fe_tmp_bis );

            if constexpr ( is_embedded )
            {
                // err_D goes to a slot that holds an output of F: the error norm runs over the whole storage of the state, which
                // includes the ghost cells of a samurai field, and only the outputs of F have the right ones
                // err_D = \sigma (1 - \tau/\sigma^2) \Delta t ( F( u^{\star(s-1)} ) - F( u^{(s-2)} ) )
                auto& err_D = fe_tmp;
                err_D       = -delta_t_2 * ( fe_tmp_bis - fe_tmp );

                // U[1] is free: u^{(s-2)} is no longer needed
                // u^{\star(s)} = u^{\star(s-1)} + \sigma \Delta t F( u^{\star(s-1)} ) - err_D
                auto& us_s = u_sm2;
                us_s       = us_sm1 + delta_t_1 * fe_tmp_bis - err_D;

                return { us_s, err_D, 2 };
            }
            else // ! is_embedded
            {
                // U[1] is free: u^{(s-2)} is no longer needed
                // u^{\star(s)} = u^{\star(s-1)} + \sigma \Delta t F( u^{\star(s-1)} ) - err_D
                // with
                // err_D = \sigma (1 - \tau/\sigma^2) \Delta t ( F( u^{\star(s-1)} ) - F( u^{(s-2)} ) )
                auto& us_s = u_sm2;
                us_s       = us_sm1 + ( delta_t_1 + delta_t_2 ) * fe_tmp_bis - delta_t_2 * fe_tmp;

                return { us_s, us_s, 2 };
            }
        }
    };

    /**
     * @brief four-stage finishing procedure of ROCK4
     *
     * A 4-stage explicit Runge-Kutta method of tableau \f$(a_{ij}, b_i)\f$ (`fpa`, `fpb`) applied from \f$u^{(s-4)}\f$; the embedded
     * error estimate uses the weights `fpbe` and one more evaluation of \f$F\f$ at \f$u^{n+1}\f$.
     */
    struct rock4_finish
    {
        static constexpr std::size_t ell = 0;
        using keep                       = keep_stages<>;

        template <bool is_embedded>
        static constexpr std::size_t n_storage = is_embedded ? 7 : 6;

        /**
         * @brief computes \f$u^{n+1}\f$ and the embedded error estimate
         *
         * @param f     operator \f$F\f$
         * @param plan  plan of the step
         * @param sweep result of the Chebyshev sweep, \f$u^{(s-4)}\f$ in slot 1
         * @param tn    current time
         * @param dt    time step
         * @param U     work array
         */
        template <bool is_embedded, typename problem_t, typename poly_t, typename plan_t, typename sweep_t, typename value_t, typename state_t, typename array_t>
        diffusion_result<state_t>
        close_diffusion( problem_t& f, poly_t const&, plan_t const& plan, sweep_t& sweep, value_t tn, value_t dt, state_t&, array_t& U ) const
        {
            using rock_coeff = typename poly_t::rock_coeff;

            // U worker references:
            // | index | variables | mathematic representation           |
            // |-------|-----------|-------------------------------------|
            // | 1     | u_sm4     | $u^{(s-4)}$ last stage of the sweep |
            // | 0     | k_1       | $F(u^{(s-4)})$                      |
            // | 2     | v         | current stage of the finishing      |
            // | 2     | unp1      | estimation of $u^{n+1}$             |
            // | 3     | k_2       | second slope                        |
            // | 4     | k_3       | third slope                         |
            // | 5     | k_4       | fourth slope                        |
            // | 5     | err       | embedded error estimate             |
            // | 6     | k_5       | $F(u^{n+1})$ (embedded)             |

            auto& u_sm4 = sweep.u_n;
            auto& k_1   = U[0];
            auto& v     = U[2];
            auto& k_2   = U[3];
            auto& k_3   = U[4];
            auto& k_4   = U[5];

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
                auto& k_5 = U[6];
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
