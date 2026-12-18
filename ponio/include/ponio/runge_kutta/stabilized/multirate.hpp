// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>

#include "../../iteration_info.hpp"
#include "polynomial.hpp"
#include "problem.hpp"
#include "spectral_radius.hpp"
#include "stage_policy.hpp"
#include "sweep.hpp"
#include "workspace.hpp"

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief choice of the micro step \f$\eta\f$ of a multirate method (Rosilho de Souza, Abdulle, Kicha, arXiv:2510.15475)
     *
     * - `general`, equation (4.5): \f$\eta = \frac{6\Delta t}{\beta s^2}\frac{m^2}{m^2-1}\f$, stable whatever the separation of the
     *   scales;
     * - `relaxed`, equation (4.6): a smaller \f$\eta\f$, for well separated scales.
     */
    enum class multirate_dimensioning
    {
        general,
        relaxed
    };

    /**
     * @brief spectral radius estimators of a multirate method: one for the fast operator, one for the slow operator
     *
     * Each one is a `spectral_radius_estimator`, `power_method` by default, applied to `op.fast` or `op.slow` of the split
     * diffusion. A function of the user \f$(t, u) \mapsto \rho\f$ is first wrapped by `as_spectral_radius_estimator` (the factories
     * do it); a constant spectral radius is a function that returns it.
     *
     * @tparam fast_t estimator of \f$\rho_F\f$
     * @tparam slow_t estimator of \f$\rho_S\f$
     */
    template <typename fast_t = power_method, typename slow_t = power_method>
    struct multirate_radii
    {
        /// slots of the work view: the two estimators run one after the other in the same slots
        static constexpr std::size_t storage = std::max( eig_storage<fast_t>, eig_storage<slow_t> );

        fast_t fast; ///< estimator of \f$\rho_F\f$
        slow_t slow; ///< estimator of \f$\rho_S\f$
    };

    /**
     * @brief builds the estimators of a multirate method from two arguments of a factory (see `as_spectral_radius_estimator`)
     *
     * @param fast `power_method`, function \f$(t, u) \mapsto \rho_F\f$ or estimator of \f$\rho_F\f$
     * @param slow `power_method`, function \f$(t, u) \mapsto \rho_S\f$ or estimator of \f$\rho_S\f$
     */
    template <typename fast_t, typename slow_t>
    auto
    make_multirate_radii( fast_t&& fast, slow_t&& slow )
    {
        using fast_estimator_t = decltype( as_spectral_radius_estimator( std::forward<fast_t>( fast ) ) );
        using slow_estimator_t = decltype( as_spectral_radius_estimator( std::forward<slow_t>( slow ) ) );

        return multirate_radii<fast_estimator_t, slow_estimator_t>{ as_spectral_radius_estimator( std::forward<fast_t>( fast ) ),
            as_spectral_radius_estimator( std::forward<slow_t>( slow ) ) };
    }

    /**
     * @brief true if the type is a `multirate_radii`
     */
    template <typename T>
    inline constexpr bool is_multirate_radii_v = false;

    template <typename fast_t, typename slow_t>
    inline constexpr bool is_multirate_radii_v<multirate_radii<fast_t, slow_t>> = true;

    /**
     * @brief true if two arguments of a factory are estimators: neither constant spectral radii, nor `multirate_radii` and a
     * `multirate_dimensioning`
     */
    template <typename fast_t, typename slow_t>
    inline constexpr bool is_spectral_radius_arguments_v = !std::is_arithmetic_v<fast_t> && !std::is_arithmetic_v<slow_t>
                                                        && !is_multirate_radii_v<fast_t> && !std::is_same_v<slow_t, multirate_dimensioning>;

    /**
     * @brief two arguments of a factory of a multirate method that give the spectral radius estimators of the fast and the slow
     * operators (functions, estimators or `power_method`), and not constant spectral radii nor `multirate_radii`
     *
     * @tparam fast_t type of the first argument
     * @tparam slow_t type of the second argument
     */
    template <typename fast_t, typename slow_t>
    concept spectral_radius_arguments = is_spectral_radius_arguments_v<std::remove_cvref_t<fast_t>, std::remove_cvref_t<slow_t>>;

    /**
     * @brief constant spectral radii, as the multirate methods of PR #109
     *
     * @param rho_fast spectral radius \f$\rho_F\f$ of the fast operator
     * @param rho_slow spectral radius \f$\rho_S\f$ of the slow operator
     * @throw std::invalid_argument if a spectral radius is negative
     */
    template <typename value_t>
    auto
    constant_multirate_radii( value_t rho_fast, value_t rho_slow )
    {
        if ( rho_fast < static_cast<value_t>( 0. ) || rho_slow < static_cast<value_t>( 0. ) )
        {
            throw std::invalid_argument( "multirate method: spectral radii must be non-negative" );
        }

        return make_multirate_radii(
            [rho_fast]( auto&&... ) -> value_t
            {
                return rho_fast;
            },
            [rho_slow]( auto&&... ) -> value_t
            {
                return rho_slow;
            } );
    }

    /**
     * @brief what a family of polynomials gives to the dimensioning of a multirate method whose stabilized part it is: the macro
     * stages from \f$\rho_S\f$ and the constant \f$\beta\f$ of its stability interval \f$\beta s^2\f$
     *
     * Only RKC1 (mRKC) and ROCK2 (mROCK2) have one.
     *
     * @tparam poly_t family of polynomials of the macro method
     */
    template <typename poly_t>
    struct multirate_macro;

    /**
     * @brief mRKC: macro method RKC1 (`get_mrkc_stages` of PR #109)
     */
    template <typename value_t>
    struct multirate_macro<rkc1_poly<value_t>>
    {
        using poly_t = rkc1_poly<value_t>;
        using plan_t = typename poly_t::plan_t;

        static constexpr std::string_view id    = "mRKC";
        static constexpr value_t relaxed_factor = static_cast<value_t>( 2. ); ///< \f$\eta = 2\Delta t/(\beta s^2)\f$ in `relaxed`

        /**
         * @brief \f$\beta = 2 - \frac43\varepsilon\f$
         *
         * @param poly family of polynomials
         */
        static value_t
        beta( poly_t const& poly )
        {
            return static_cast<value_t>( 2. ) - static_cast<value_t>( 4. ) * poly.eps / static_cast<value_t>( 3. );
        }

        /**
         * @brief plan of \f$s = \lfloor\sqrt{\Delta t\rho_S/\beta}\rfloor + 1\f$ stages, at least 2 for the error estimate
         *
         * @tparam is_embedded true for an embedded method
         * @param poly     family of polynomials
         * @param rho_slow spectral radius \f$\rho_S\f$
         * @param dt       time step (unchanged)
         */
        template <bool is_embedded>
        static plan_t
        plan( poly_t const& poly, value_t rho_slow, value_t& dt )
        {
            using std::abs;
            value_t const tau = abs( dt );

            std::size_t const s = static_cast<std::size_t>( std::floor( std::sqrt( tau * rho_slow / beta( poly ) ) ) ) + 1;

            return poly.plan( std::max<std::size_t>( is_embedded ? 2 : 1, s ) );
        }
    };

    /**
     * @brief mROCK2: macro method ROCK2 (`get_mrock2_stages` of PR #109)
     */
    template <typename value_t>
    struct multirate_macro<rock2_poly<value_t>>
    {
        using poly_t = rock2_poly<value_t>;
        using plan_t = typename poly_t::plan_t;

        static constexpr std::string_view id        = "mROCK2";
        static constexpr value_t relaxed_factor     = static_cast<value_t>( 2.8 );  ///< \f$\eta = 2.8\Delta t/(\beta s^2)\f$ in `relaxed`
        static constexpr value_t slow_radius_factor = static_cast<value_t>( 1.35 ); ///< \f$1.35\,\Delta t\rho_S \leq \beta s^2\f$

        /**
         * @brief \f$\beta = 0.811\f$ (stability constant of the family)
         *
         * @param poly family of polynomials
         */
        static value_t
        beta( poly_t const& poly )
        {
            return poly.stability_constant;
        }

        /**
         * @brief plan of the smallest tabulated number of stages with \f$s \geq \lfloor\sqrt{(1.5 + 1.35\,\Delta t\rho_S)/\beta}\rfloor +
         * 1\f$; above `max_stages` stages, \f$\Delta t\f$ is reduced
         *
         * @tparam is_embedded true for an embedded method
         * @param poly     family of polynomials
         * @param rho_slow spectral radius \f$\rho_S\f$
         * @param dt       time step, reduced if needed
         */
        template <bool is_embedded>
        static plan_t
        plan( poly_t const& poly, value_t rho_slow, value_t& dt )
        {
            using std::abs;
            value_t const rho_macro = slow_radius_factor * rho_slow;
            value_t const tau       = abs( dt );

            auto s = static_cast<std::size_t>(
                std::sqrt( ( poly_t::stability_offset + tau * rho_macro ) / beta( poly ) ) + static_cast<value_t>( 1. ) );
            s = std::max( s, poly.s_min );

            if ( s > poly_t::max_stages )
            {
                s = poly_t::max_stages;
                if ( rho_macro > static_cast<value_t>( 0. ) )
                {
                    dt = static_cast<value_t>( 0.8 ) * ( static_cast<value_t>( s * s ) * beta( poly ) - poly_t::stability_offset )
                       / rho_macro;
                }
            }

            return detail::rock_tabulated_plan<typename poly_t::rock_coeff>( s - poly_t::n_finish_stages, poly_t::n_finish_stages );
        }
    };

    /**
     * @brief \f$\beta_m = 2 - \frac43\varepsilon\f$ of the micro method RKC1: its stability interval contains \f$[-\beta_m m^2, 0]\f$
     *
     * @param micro family of polynomials of the micro method
     */
    template <typename value_t>
    value_t
    micro_beta( rkc1_poly<value_t> const& micro )
    {
        return static_cast<value_t>( 2. ) - static_cast<value_t>( 4. ) * micro.eps / static_cast<value_t>( 3. );
    }

    /**
     * @brief micro plan of the averaged force of a step: number of micro stages \f$m\f$, micro step \f$\eta\f$ and
     * \f$\alpha_m = P_m''(0)\f$ of the micro method
     *
     * @tparam micro_plan_t type of plan of the micro method
     * @tparam value_t      type of time
     */
    template <typename micro_plan_t, typename value_t>
    struct averaged_force_plan
    {
        micro_plan_t micro;                           ///< plan of \f$m\f$ stages of the micro method
        std::size_t m   = 0;                          ///< number of micro stages
        value_t eta     = static_cast<value_t>( 0. ); ///< micro step \f$\eta\f$
        value_t alpha_m = static_cast<value_t>( 0. ); ///< \f$\alpha_m = P_m''(0)\f$, shift of the averaged force of order 2
    };

    /**
     * @brief number of micro stages \f$m\f$ and micro step \f$\eta\f$ of a multirate method (equations (4.5) and (4.6) of the article)
     *
     * - `general`: \f$\eta = \frac{6\Delta t}{\beta s^2}\frac{m^2}{m^2-1}\f$, with \f$m \geq 2\f$ the smallest number of stages such
     *   that \f$\eta\rho_F \leq \beta_m m^2\f$, from \f$m = \lfloor\sqrt{1 + 6\Delta t\rho_F/(\beta\beta_m s^2)}\rfloor + 1\f$;
     * - `relaxed`: \f$\eta = c\,\Delta t/(\beta s^2)\f$ (\f$c = 2\f$ for mRKC, \f$2.8\f$ for mROCK2) and
     *   \f$m = \lceil\sqrt{\eta\rho_F/\beta_m}\rceil \geq 1\f$.
     *
     * @param mode           choice of \f$\eta\f$
     * @param s              number of macro stages
     * @param tau            \f$|\Delta t|\f$
     * @param rho_fast       spectral radius \f$\rho_F\f$
     * @param beta_macro     \f$\beta\f$ of the macro method
     * @param beta_micro     \f$\beta_m\f$ of the micro method
     * @param relaxed_factor \f$c\f$ of `relaxed`
     * @return std::pair<std::size_t, value_t> \f$m\f$ and \f$\eta\f$
     */
    template <typename value_t>
    std::pair<std::size_t, value_t>
    micro_dimensioning( multirate_dimensioning mode,
        std::size_t s,
        value_t tau,
        value_t rho_fast,
        value_t beta_macro,
        value_t beta_micro,
        value_t relaxed_factor )
    {
        value_t const one = static_cast<value_t>( 1. );
        value_t const ss  = static_cast<value_t>( s ) * static_cast<value_t>( s );

        if ( mode == multirate_dimensioning::general )
        {
            // \eta(m) = \frac{6 \Delta t}{\beta s^2} \frac{m^2}{m^2 - 1}
            auto eta_of = [&]( std::size_t m_ ) -> value_t
            {
                value_t const mm = static_cast<value_t>( m_ ) * static_cast<value_t>( m_ );
                return static_cast<value_t>( 6. ) * tau / ( beta_macro * ss ) * mm / ( mm - one );
            };

            // m = \lfloor \sqrt{ 1 + 6 \Delta t \rho_F / ( \beta \beta_m s^2 ) } \rfloor + 1, then the smallest m with \eta \rho_F \leq
            // \beta_m m^2
            value_t const lower = one + static_cast<value_t>( 6. ) * tau * rho_fast / ( beta_macro * beta_micro * ss );

            std::size_t m = std::max<std::size_t>( 2, static_cast<std::size_t>( std::floor( std::sqrt( lower ) ) ) + 1 );
            value_t eta   = eta_of( m );
            while ( eta * rho_fast > beta_micro * static_cast<value_t>( m ) * static_cast<value_t>( m ) )
            {
                ++m;
                eta = eta_of( m );
            }

            return { m, eta };
        }
        else // mode == multirate_dimensioning::relaxed
        {
            // \eta = c \Delta t / ( \beta s^2 ), m = \lceil \sqrt{ \eta \rho_F / \beta_m } \rceil
            value_t const eta   = relaxed_factor * tau / ( beta_macro * ss );
            std::size_t const m = std::max<std::size_t>( 1,
                static_cast<std::size_t>( std::ceil( std::sqrt( eta * rho_fast / beta_micro ) ) ) );

            return { m, eta };
        }
    }

    /**
     * @brief averaged force \f$\bar{f}_{\eta,k}\f$ of order \f$k \in \{1, 2\}\f$ of a split operator \f$F = F_F + F_S\f$, evaluated at
     * \f$(t, y)\f$ (equations (2.7), (2.8), (3.2) and (3.4) of the article)
     *
     * \f$F_S\f$ is frozen at \f$(t, y)\f$, \f$q = F_S(t, y)\f$, and the auxiliary problem \f$u' = F_F(u) + q\f$, \f$u(0) = y\f$, is
     * integrated on \f$[t, t+\eta]\f$ by \f$m\f$ stages of the micro method (a Chebyshev sweep):
     * \f[
     *   \bar{f}_{\eta,1}(y) = \frac{u(\eta) - y}{\eta}
     * \f]
     * At order 2, the auxiliary problem is integrated again with a shifted fast operator,
     * \f$v' = F_F(v - \frac12\alpha_m\eta\bar{f}_{\eta,1}(y)) + q\f$, \f$v(0) = y\f$, and \f$\bar{f}_{\eta,2}(y) = (v(\eta) - y)/\eta\f$.
     * An evaluation costs one evaluation of \f$F_S\f$ and \f$km\f$ evaluations of \f$F_F\f$, counted in `evals.slow` and `evals.fast`.
     *
     * The micro sweep runs on the increment \f$w = u - y\f$, from \f$w(0) = 0\f$: \f$w' = F_F(y + w) + q\f$ and
     * \f$\bar{f}_{\eta,1}(y) = w(\eta)/\eta\f$, which is the same function. Written with \f$u(\eta) - y\f$, as PR #109 does, the
     * averaged force loses the digits of \f$y\f$ to the cancellation, an error of about \f$\varepsilon|y|/\eta\f$ that grows as \f$\eta\f$
     * decreases; with \f$w\f$, it reduces to \f$F_S(y)\f$ up to the rounding of \f$F_S(y)\f$ itself when \f$F_F = 0\f$.
     *
     * The operator works in the slots \f$[\mathrm{Offset}, \mathrm{Offset} + \mathrm{storage})\f$ of the work array, which no other
     * brick uses while the averaged force is called.
     *
     * @tparam order        order \f$k\f$ of the averaged force
     * @tparam micro_poly_t family of polynomials of the micro method
     * @tparam split_t      type of the split operator (`split_operator`)
     * @tparam Offset       first slot of the view of the averaged force
     * @tparam array_t      type of the work array
     */
    template <std::size_t order, typename micro_poly_t, typename split_t, std::size_t Offset, typename array_t>
    struct averaged_force_operator
    {
        using value_t = typename micro_poly_t::value_t;
        using plan_t  = averaged_force_plan<typename micro_poly_t::plan_t, value_t>;

        static constexpr std::size_t n_micro = sweep_storage<micro_poly_t::uses_u0>;
        static constexpr std::size_t storage = n_micro + ( order == 2 ? 4 : 3 );

        using view_t       = work_view<Offset, storage, array_t>;
        using micro_view_t = typename view_t::template sub_view<0, n_micro>;

        split_t& op;
        micro_poly_t const& micro;
        plan_t const& plan;
        array_t& U;
        evaluation_counts& evals;

        /**
         * @brief computes \f$\bar{f}_{\eta,k}(t, y)\f$
         *
         * @param t    time \f$t\f$ of the macro stage
         * @param y    state \f$y\f$ of the macro stage
         * @param fbar returns \f$\bar{f}_{\eta,k}(y)\f$
         */
        template <typename state_t>
        void
        operator()( value_t t, state_t& y, state_t& fbar )
        {
            static_assert( order == 1 || order == 2, "The averaged force is of order 1 or 2" );

            // U worker references:
            // | slot      | variables   | mathematic representation                                    |
            // |-----------|-------------|--------------------------------------------------------------|
            // | 0         | w_eta       | $w(\eta) = u(\eta) - y$, last stage of the micro sweep       |
            // | 0         | w_eta       | $w(\eta) = v(\eta) - y$, last stage of the second sweep      |
            // | 1..3      | micro sweep | stages and output of $F_F$ of the micro sweep                |
            // | n_micro   | w_0         | $w(0) = 0$                                                   |
            // | n_micro+1 | q           | $q = F_S(t, y)$, frozen slow operator                        |
            // | n_micro+2 | u_w         | $y + w$ ($z + w$ at order 2), argument of $F_F$              |
            // | n_micro+3 | z           | $z = y - \frac12\alpha_m\eta\bar{f}_{\eta,1}(y)$ (order 2) |
            //
            // > the micro sweep takes the slots [0, n_micro) and returns its last stage in the slot 0

            auto& w_0 = slot<n_micro>( view_t{ U } );
            auto& q   = slot<n_micro + 1>( view_t{ U } );
            auto& u_w = slot<n_micro + 2>( view_t{ U } );

            value_t const eta = plan.eta;

            // q = F_S( t, y )
            ++evals.slow;
            op.slow( t, y, q );

            // the sweep only reads w(0)
            w_0 = static_cast<value_t>( 0. ) * y;

            // w' = F_F( y + w ) + q on [t, t+\eta], w(t) = 0
            auto fe_aux = [&]( value_t r, state_t& w, state_t& dw ) -> void
            {
                ++evals.fast;
                u_w = y + w;
                op.fast( r, u_w, dw );
                dw = dw + q;
            };

            auto sweep_1 = chebyshev_sweep( fe_aux, micro, plan.micro, plan.m, t, eta, w_0, micro_view_t{ U } );

            if constexpr ( order == 1 )
            {
                // \bar{f}_{\eta,1}(y) = ( u(\eta) - y ) / \eta = w(\eta) / \eta
                auto& w_eta = sweep_1.u_n;
                fbar        = w_eta / eta;
            }
            else // order == 2
            {
                auto& z = slot<n_micro + 3>( view_t{ U } );

                // z = y - \frac12 \alpha_m \eta \bar{f}_{\eta,1}(y) = y - \frac12 \alpha_m w(\eta)
                auto& w_eta_1 = sweep_1.u_n;
                z             = y - ( static_cast<value_t>( 0.5 ) * plan.alpha_m ) * w_eta_1;

                // w(\eta) of the first sweep is no longer needed: the second sweep takes the same slots
                // w' = F_F( z + w ) + q on [t, t+\eta], w(t) = 0, that is v' = F_F( v - \frac12 \alpha_m \eta \bar{f}_{\eta,1}(y) ) + q
                // with v = y + w
                auto fe_shifted = [&]( value_t r, state_t& w, state_t& dw ) -> void
                {
                    ++evals.fast;
                    u_w = z + w;
                    op.fast( r, u_w, dw );
                    dw = dw + q;
                };

                auto sweep_2 = chebyshev_sweep( fe_shifted, micro, plan.micro, plan.m, t, eta, w_0, micro_view_t{ U } );

                // \bar{f}_{\eta,2}(y) = ( v(\eta) - y ) / \eta = w(\eta) / \eta
                auto& w_eta_2 = sweep_2.u_n;
                fbar          = w_eta_2 / eta;
            }
        }
    };

    /**
     * @brief no decoration: the stabilized part of the method is applied to \f$F_D\f$ itself
     */
    struct no_decorator
    {
        static constexpr std::size_t storage = 0;
    };

    /**
     * @brief decoration of a split diffusion \f$F_D = F_F + F_S\f$ by the averaged force \f$\bar{f}_{\eta,k}\f$ of order \f$k\f$
     * (mRKC: \f$k = 1\f$, mROCK2: \f$k = 2\f$)
     *
     * The stabilized method (the Chebyshev sweep and its finishing procedure) is applied to \f$\bar{f}_{\eta,k}\f$ instead of
     * \f$F_D\f$. The dimensioning of a step is composed: the macro family gives \f$s\f$ from \f$\rho_S\f$ (`multirate_macro`), then
     * the decoration gives \f$m\f$, \f$\eta\f$ and \f$\alpha_m\f$ from \f$\rho_F\f$ (`micro_dimensioning`). `fixed_multirate` fixes
     * \f$s\f$, \f$m\f$ and \f$\eta\f$.
     *
     * The spectral radii are estimated at each step, and not again after a rejection: \f$u^n\f$ has not changed. The last radii and
     * the last micro plan are kept for the user.
     *
     * @tparam _order       order \f$k\f$ of the averaged force
     * @tparam micro_poly_t family of polynomials of the micro method (RKC1 with damping \f$\varepsilon = 0.05\f$ by default)
     */
    template <std::size_t _order, typename micro_poly_t = rkc1_poly<double>>
    struct averaged_force
    {
        using value_t = typename micro_poly_t::value_t;
        using plan_t  = averaged_force_plan<typename micro_poly_t::plan_t, value_t>;

        static constexpr std::size_t order = _order;

        template <typename split_t, std::size_t Offset, typename array_t>
        using operator_t = averaged_force_operator<order, micro_poly_t, split_t, Offset, array_t>;

        /// slots of the work view of the averaged force: the micro sweep, \f$w(0)\f$, \f$q\f$, the argument of \f$F_F\f$, and \f$z\f$ at
        /// order 2
        static constexpr std::size_t storage = sweep_storage<micro_poly_t::uses_u0> + ( order == 2 ? 4 : 3 );

        /**
         * @brief name of the multirate method whose macro family is `poly_t`
         */
        template <typename poly_t>
        static constexpr std::string_view id = multirate_macro<poly_t>::id;

        micro_poly_t micro;                                            ///< family of polynomials of the micro method
        multirate_dimensioning mode = multirate_dimensioning::general; ///< choice of \f$\eta\f$
        value_t rho_fast            = static_cast<value_t>( 0. );      ///< last estimate of \f$\rho_F\f$
        value_t rho_slow            = static_cast<value_t>( 0. );      ///< last estimate of \f$\rho_S\f$
        plan_t plan                 = {};                              ///< micro plan of the last step

        /**
         * @brief sets the micro plan of \f$m\f$ micro stages and micro step \f$\eta\f$
         *
         * @param m   number of micro stages
         * @param eta micro step
         */
        void
        set_micro_plan( std::size_t m, value_t eta )
        {
            plan.micro   = micro.plan( m );
            plan.m       = m;
            plan.eta     = eta;
            plan.alpha_m = micro.ddP0( plan.micro, m );
        }

        /**
         * @brief plan of the macro method, and micro plan (`plan`) of a step
         *
         * @tparam is_embedded true for an embedded method
         * @param poly              family of polynomials of the macro method
         * @param fixed_plan        plan of a fixed number of stages (`fixed_multirate`)
         * @param stage_policy      policy of the number of stages (`adaptive_stages` or `fixed_multirate`)
         * @param radii             spectral radius estimators (`multirate_radii`)
         * @param op                split diffusion
         * @param tn                current time
         * @param un                current state
         * @param dt                current time step, reduced if the macro family cannot stabilize it
         * @param U_eig             work view of the estimators
         * @param evals             counters of the evaluations of the operators
         * @param previous_rejected true if the previous attempt was rejected: the radii are not estimated again
         */
        template <bool is_embedded, typename poly_t, typename stage_policy_t, typename radii_t, typename split_t, typename state_t, typename view_t>
        typename poly_t::plan_t
        dimension( poly_t const& poly,
            typename poly_t::plan_t const& fixed_plan,
            stage_policy_t const& stage_policy,
            radii_t& radii,
            split_t& op,
            value_t tn,
            state_t& un,
            value_t& dt,
            view_t& U_eig,
            evaluation_counts& evals,
            bool previous_rejected )
        {
            if constexpr ( is_fixed_stages_v<stage_policy_t> )
            {
                static_assert( is_fixed_multirate_v<stage_policy_t>,
                    "A multirate method fixes s, m and eta with fixed_multirate{ s, m, eta }" );

                set_micro_plan( stage_policy.m, stage_policy.eta );
                return fixed_plan;
            }
            else // ! is_fixed_stages_v<stage_policy_t>
            {
                using macro_t = multirate_macro<poly_t>;

                // the radii of a rejected attempt are kept: u^n has not changed
                if ( !previous_rejected )
                {
                    auto f_fast = counted_operator( op.fast, evals.fast );
                    auto f_slow = counted_operator( op.slow, evals.slow );

                    rho_fast = static_cast<value_t>( radii.fast( f_fast, tn, un, dt, U_eig ) );
                    rho_slow = static_cast<value_t>( radii.slow( f_slow, tn, un, dt, U_eig ) );
                }

                // s from \rho_S, may reduce dt
                auto const macro_plan = macro_t::template plan<is_embedded>( poly, rho_slow, dt );

                // m and \eta from \rho_F
                using std::abs;
                auto const [m, eta] = micro_dimensioning( mode,
                    macro_plan.s,
                    static_cast<value_t>( abs( dt ) ),
                    rho_fast,
                    static_cast<value_t>( macro_t::beta( poly ) ),
                    micro_beta( micro ),
                    static_cast<value_t>( macro_t::relaxed_factor ) );

                set_micro_plan( m, eta );
                return macro_plan;
            }
        }

        /**
         * @brief the averaged force of a split diffusion, with the micro plan of the step, in the slots \f$[\mathrm{Offset},
         * \mathrm{Offset} + \mathrm{storage})\f$ of the work array
         *
         * @tparam Offset first slot of the view of the averaged force
         * @param op    split diffusion
         * @param U     work array
         * @param evals counters of the evaluations of the operators
         */
        template <std::size_t Offset, typename split_t, typename array_t>
        operator_t<split_t, Offset, array_t>
        decorate( split_t& op, array_t& U, evaluation_counts& evals ) const
        {
            static_assert( operator_t<split_t, Offset, array_t>::storage == storage, "The averaged force declares the slots that it uses" );

            return { op, micro, plan, U, evals };
        }
    };

    /**
     * @brief true if the stabilized part of a method is applied to a decorated operator
     *
     * @tparam decorator_t type of decorator
     */
    template <typename decorator_t>
    inline constexpr bool is_decorated_v = !std::is_same_v<decorator_t, no_decorator>;

} // namespace ponio::runge_kutta::stabilized
