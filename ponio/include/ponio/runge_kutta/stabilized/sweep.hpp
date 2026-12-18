// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <array>
#include <cstddef>
#include <utility>

#include "polynomial.hpp"
#include "workspace.hpp"

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief stages of the Chebyshev sweep to keep, besides the last one
     *
     * An offset \f$o\f$ designates the stage \f$u^{(d+o)}\f$, where \f$d\f$ is the degree of the plan (\f$s-2\f$ for ROCK2): PIROCK
     * keeps \f$u^{(s-2)}\f$ with `keep_stages<0>` and runs the sweep up to \f$u^{(s-2+\ell)}\f$. An offset may be negative: the error
     * estimate of RKC1 keeps \f$u^{(s-2)}\f$ and \f$u^{(s-1)}\f$ with `keep_stages<-2, -1>`, and \f$u^{(0)}\f$ is kept when \f$d+o = 0\f$.
     *
     * @tparam offsets offsets of the kept stages from the degree of the plan
     */
    template <std::ptrdiff_t... offsets>
    struct keep_stages
    {
        static constexpr std::size_t size                             = sizeof...( offsets );
        static constexpr std::array<std::ptrdiff_t, size> offset_list = { offsets... };
    };

    /**
     * @brief number of slots of the work view of `chebyshev_sweep`: \f$u^{(j)}\f$, \f$u^{(j-1)}\f$, \f$u^{(j-2)}\f$, an output of
     * \f$F\f$, the kept stages, and \f$F(u^{(0)})\f$ for a family with \f$u^{(0)}\f$ term
     *
     * @tparam uses_u0 true if the family has terms in \f$u^{(0)}\f$ and \f$F(u^{(0)})\f$
     * @tparam n_kept  number of kept stages
     */
    template <bool uses_u0, std::size_t n_kept = 0>
    inline constexpr std::size_t sweep_storage = ( uses_u0 ? 5 : 4 ) + n_kept;

    /**
     * @brief number of slots of the work view of `chebyshev_sweep` that hold its results after it: \f$u^{(n)}\f$ in the slot 0, then
     * the kept stages
     *
     * They are the first slots of the view, so that the bricks that follow the sweep take the slots after them.
     *
     * @tparam n_kept number of kept stages
     */
    template <std::size_t n_kept = 0>
    inline constexpr std::size_t sweep_result_storage = 1 + n_kept;

    /**
     * @brief result of a Chebyshev sweep
     *
     * @tparam state_t     type of state
     * @tparam value_t     type of time
     * @tparam kept_view_t type of the view on the kept stages
     */
    template <typename state_t, typename value_t, typename kept_view_t>
    struct sweep_result
    {
        static constexpr std::size_t n_kept = kept_view_t::size;

        state_t& u_n;                       ///< last stage \f$u^{(n)}\f$ (slot 0 of the view of the sweep)
        value_t t_n;                        ///< time \f$t^n + c_n h\f$ of the last stage
        kept_view_t u_kept;                 ///< kept stages, the slot \f$i\f$ holds \f$u^{(d+o_i)}\f$
        std::array<value_t, n_kept> t_kept; ///< times of the kept stages
        std::size_t n_eval;                 ///< number of evaluations of \f$F\f$
    };

    /**
     * @brief Chebyshev sweep from a given \f$F(u^{(0)})\f$: computes the stages \f$u^{(1)}, \dots, u^{(n)}\f$ of a stabilized polynomial
     * family
     *
     * The time of each stage is \f$t^n + c_j h\f$, with the abscissa \f$c_j\f$ given by the family: no time is propagated by the
     * recurrence. A family without \f$u^{(0)}\f$ term (ROCK2, ROCK4, RKC1, RKL1, \f$\mu_j+\nu_j = 1\f$) skips the terms in
     * \f$u^{(0)}\f$ and \f$F(u^{(0)})\f$. Each stage is one fused expression of three states: the increment form
     * \f$u^{(j)} = u^{(j-1)} + \kappa_j(u^{(j-1)} - u^{(j-2)}) + \tilde{\mu}_j hF(u^{(j-1)})\f$ of PR #107 takes two passes over
     * memory per stage and is about 25 % slower on large states (`bench_stabilized`).
     *
     * \f$F(u^{(0)})\f$ is given by the caller, which may keep it from a previous attempt of the same step (PIROCK after a rejection,
     * PR #107). It must not be stored in the view of the sweep.
     *
     * @tparam poly_t    family of polynomials
     * @tparam problem_t type of operator \f$F\f$
     * @tparam value_t   type of time
     * @tparam state_t   type of state
     * @tparam view_t    type of the view of the sweep on the work array, of `sweep_storage<poly_t::uses_u0, sizeof...( offsets )>` slots
     * @tparam offsets   offsets of the kept stages
     * @param f        operator \f$F\f$
     * @param poly     family of polynomials
     * @param plan     plan of the step
     * @param n_stages number \f$n \geq 1\f$ of stages to compute (degree of the plan, plus the stages beyond it)
     * @param tn       current time \f$t^n\f$
     * @param h        step of the recurrence (\f$\Delta t\f$, or \f$\alpha\Delta t\f$ in PIROCK)
     * @param u0       current state \f$u^{(0)} = u^n\f$
     * @param f_u0     \f$F(t^n, u^{(0)})\f$
     * @param U        view of the sweep on the work array
     * @return sweep_result reference to \f$u^{(n)}\f$, its time, the kept stages and their times, number of evaluations (\f$n-1\f$)
     */
    template <stabilized_polynomial poly_t, typename problem_t, typename value_t, typename state_t, typename view_t, std::ptrdiff_t... offsets>
    auto
    chebyshev_sweep_from( problem_t& f,
        poly_t const& poly,
        typename poly_t::plan_t const& plan,
        std::size_t n_stages,
        value_t tn,
        value_t h,
        state_t& u0,
        state_t const& f_u0,
        view_t const& U,
        keep_stages<offsets...> = {} )
    {
        using keep_t                 = keep_stages<offsets...>;
        constexpr std::size_t n_kept = keep_t::size;

        static_assert( view_t::size >= sweep_storage<poly_t::uses_u0, n_kept>, "The view of the Chebyshev sweep is too small" );

        // the kept stages follow u^{(n)} in the view
        using kept_view_t = typename view_t::template sub_view<1, n_kept>;
        std::array<value_t, n_kept> t_kept{};

        // copies u^{(j)} if j is a kept stage
        auto capture = [&]( std::size_t j, state_t const& u_j_, value_t t_j_ ) -> void
        {
            if constexpr ( n_kept > 0 )
            {
                for ( std::size_t i = 0; i < n_kept; ++i )
                {
                    if ( static_cast<std::ptrdiff_t>( j ) == static_cast<std::ptrdiff_t>( plan.degree ) + keep_t::offset_list[i] )
                    {
                        kept_view_t{ U.storage }[i] = u_j_;
                        t_kept[i]                   = t_j_;
                    }
                }
            }
        };

        auto recurrence = poly.recurrence( plan );

        // u^{(0)} may be a kept stage
        capture( 0, u0, tn );

        if constexpr ( !poly_t::uses_u0 )
        {
            // work view slots:
            // | slot     | variables   | mathematic representation                     |
            // |----------|-------------|-----------------------------------------------|
            // | 0        | u_jm1       | $u^{(j-1)}$ previous stage; $u^{(n)}$ at last |
            // | 1+i      | kept stages | $u^{(d+o_i)}$, $d$ degree of the plan         |
            // | 1+n_kept | u_j         | $u^{(j)}$ current stage                       |
            // | 2+n_kept | u_jm2       | $u^{(j-2)}$ previous stage                    |
            // | 3+n_kept | fe_tmp      | temporary output of $F$                       |

            auto& u_jm1  = slot<0>( U );
            auto& u_j    = slot<1 + n_kept>( U );
            auto& u_jm2  = slot<2 + n_kept>( U );
            auto& fe_tmp = slot<3 + n_kept>( U );

            // u^{(1)} = u^{(0)} + \tilde{\mu}_1 h F( u^{(0)} )
            auto const coeffs_1 = recurrence.next();

            u_jm2 = u0;
            u_jm1 = u0 + coeffs_1.mu_t * h * f_u0;

            value_t t_jm1 = tn + coeffs_1.c * h;
            capture( 1, u_jm1, t_jm1 );

            // for j=2, ..., n
            for ( std::size_t j = 2; j <= n_stages; ++j )
            {
                auto const coeffs_j = recurrence.next();

                // u^{(j)} = \tilde{\mu}_j h F( u^{(j-1)} ) + \mu_j u^{(j-1)} + \nu_j u^{(j-2)}, with \mu_j + \nu_j = 1
                f( t_jm1, u_jm1, fe_tmp );

                u_j = coeffs_j.mu_t * h * fe_tmp + coeffs_j.mu * u_jm1 + coeffs_j.nu * u_jm2;

                t_jm1 = tn + coeffs_j.c * h;

                std::swap( u_jm2, u_jm1 );
                std::swap( u_jm1, u_j );
                capture( j, u_jm1, t_jm1 );
            }

            // u_jm1 -> u^{(n)}
            return sweep_result<state_t, value_t, kept_view_t>{ u_jm1, t_jm1, kept_view_t{ U.storage }, t_kept, n_stages - 1 };
        }
        else // poly_t::uses_u0
        {
            // work view slots:
            // | slot     | variables   | mathematic representation                     |
            // |----------|-------------|-----------------------------------------------|
            // | 0        | u_jm1       | $u^{(j-1)}$ previous stage; $u^{(n)}$ at last |
            // | 1+i      | kept stages | $u^{(d+o_i)}$, $d$ degree of the plan         |
            // | 1+n_kept | u_j         | $u^{(j)}$ current stage                       |
            // | 2+n_kept | u_jm2       | $u^{(j-2)}$ previous stage                    |
            // | 3+n_kept | fe_tmp      | temporary output of $F$                       |
            //
            // > F(u^{(0)}) is given by the caller (slot 4+n_kept when it is computed by `chebyshev_sweep`)

            auto& u_jm1  = slot<0>( U );
            auto& u_j    = slot<1 + n_kept>( U );
            auto& u_jm2  = slot<2 + n_kept>( U );
            auto& fe_tmp = slot<3 + n_kept>( U );
            auto& fe_0   = f_u0;

            value_t const one = static_cast<value_t>( 1. );

            // u^{(1)} = u^{(0)} + \tilde{\mu}_1 h F( u^{(0)} )
            auto const coeffs_1 = recurrence.next();

            u_jm2 = u0;
            u_jm1 = u0 + coeffs_1.mu_t * h * fe_0;

            value_t t_jm1 = tn + coeffs_1.c * h;
            capture( 1, u_jm1, t_jm1 );

            // for j=2, ..., n
            for ( std::size_t j = 2; j <= n_stages; ++j )
            {
                auto const coeffs_j     = recurrence.next();
                value_t const mu_j      = coeffs_j.mu;
                value_t const nu_j      = coeffs_j.nu;
                value_t const mu_t_j    = coeffs_j.mu_t;
                value_t const gamma_t_j = coeffs_j.gamma_t;

                // u^{(j)} = (1-\mu_j-\nu_j) u^{(0)} + \mu_j u^{(j-1)} + \nu_j u^{(j-2)} + \tilde{\mu}_j h F( u^{(j-1)} ) + \tilde{\gamma}_j
                // h F( u^{(0)} )
                f( t_jm1, u_jm1, fe_tmp );

                u_j = ( one - mu_j - nu_j ) * u0 + mu_j * u_jm1 + nu_j * u_jm2 + mu_t_j * h * fe_tmp + gamma_t_j * h * fe_0;

                t_jm1 = tn + coeffs_j.c * h;

                std::swap( u_jm2, u_jm1 );
                std::swap( u_jm1, u_j );
                capture( j, u_jm1, t_jm1 );
            }

            // u_jm1 -> u^{(n)}
            return sweep_result<state_t, value_t, kept_view_t>{ u_jm1, t_jm1, kept_view_t{ U.storage }, t_kept, n_stages - 1 };
        }
    }

    /**
     * @brief Chebyshev sweep: computes \f$F(u^{(0)})\f$, then the stages \f$u^{(1)}, \dots, u^{(n)}\f$ of a stabilized polynomial
     * family (see `chebyshev_sweep_from`)
     *
     * \f$F(u^{(0)})\f$ is stored in the slot of `fe_tmp` for a family without \f$u^{(0)}\f$ term (it is only needed by the first stage),
     * in the last slot of the view otherwise.
     *
     * @tparam poly_t    family of polynomials
     * @tparam problem_t type of operator \f$F\f$
     * @tparam value_t   type of time
     * @tparam state_t   type of state
     * @tparam view_t    type of the view of the sweep on the work array, of `sweep_storage<poly_t::uses_u0, sizeof...( offsets )>` slots
     * @tparam offsets   offsets of the kept stages
     * @param f        operator \f$F\f$
     * @param poly     family of polynomials
     * @param plan     plan of the step
     * @param n_stages number \f$n \geq 1\f$ of stages to compute (degree of the plan, plus the stages beyond it)
     * @param tn       current time \f$t^n\f$
     * @param h        step of the recurrence (\f$\Delta t\f$, or \f$\alpha\Delta t\f$ in PIROCK)
     * @param u0       current state \f$u^{(0)} = u^n\f$
     * @param U        view of the sweep on the work array
     * @param keep     stages to keep
     * @return sweep_result reference to \f$u^{(n)}\f$, its time, the kept stages and their times, number of evaluations (\f$n\f$)
     */
    template <stabilized_polynomial poly_t, typename problem_t, typename value_t, typename state_t, typename view_t, std::ptrdiff_t... offsets>
    auto
    chebyshev_sweep( problem_t& f,
        poly_t const& poly,
        typename poly_t::plan_t const& plan,
        std::size_t n_stages,
        value_t tn,
        value_t h,
        state_t& u0,
        view_t const& U,
        keep_stages<offsets...> keep = {} )
    {
        constexpr std::size_t n_kept = sizeof...( offsets );

        // F( u^{(0)} ) in fe_tmp, or in fe_0 for a family with u^{(0)} term
        auto& f_u0 = slot < poly_t::uses_u0 ? 4 + n_kept : 3 + n_kept > ( U );
        f( tn, u0, f_u0 );

        auto sweep = chebyshev_sweep_from( f, poly, plan, n_stages, tn, h, u0, f_u0, U, keep );
        sweep.n_eval += 1;

        return sweep;
    }

} // namespace ponio::runge_kutta::stabilized
