// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <concepts>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "stabilized/engine.hpp"

namespace ponio::runge_kutta::chebyshev
{
    /**
     * @brief choice of the micro step of a multirate method (`general` or `relaxed`, see `stabilized::multirate_dimensioning`)
     */
    using multirate_dimensioning = stabilized::multirate_dimensioning;

    /**
     * @brief controller of the time step of the embedded mRKC of PR #109: \f$\Delta t \leftarrow 0.8\min(2, \max(0.5, 1/err))\Delta t\f$
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t = double>
    stabilized::rock_standard<1, value_t>
    mrkc_controller()
    {
        return { static_cast<value_t>( 0.8 ), static_cast<value_t>( 0.4 ), static_cast<value_t>( 1.6 ) };
    }

    /**
     * @brief type of the first order multirate Runge-Kutta-Chebyshev method (mRKC): RKC1 applied to the averaged force of order 1 of
     * a split operator \f$F = F_F + F_S\f$, with an RKC1 micro method
     *
     * The embedded method estimates its error from the last three stages (`rkc1_embedded_finish`).
     *
     * @tparam eig_computer_t spectral radius estimators (`multirate_radii`)
     * @tparam is_embedded    define if method is used as adaptive or constant time step method
     * @tparam value_t        type of coefficients
     * @tparam stage_policy_t policy of the number of stages (`adaptive_stages` or `fixed_multirate`)
     */
    template <typename eig_computer_t, bool is_embedded = false, typename value_t = double, typename stage_policy_t = stabilized::adaptive_stages>
    using mrkc_method = stabilized::stabilized_rk<stabilized::rkc1_poly<value_t>,
        std::conditional_t<is_embedded, stabilized::rkc1_embedded_finish, stabilized::no_finish>,
        std::conditional_t<is_embedded, stabilized::rock_standard<1, value_t>, stabilized::fixed_step_controller>,
        is_embedded,
        stage_policy_t,
        eig_computer_t,
        stabilized::scaled_rms_max,
        stabilized::roles::multirate,
        stabilized::averaged_force<1, stabilized::rkc1_poly<value_t>>>;

    /**
     * @brief mRKC with spectral radius estimators
     *
     * The problem is a `ponio::problem( f_fast, f_slow )`, or a `stabilized_problem` whose diffusion is a `split_operator`.
     *
     * @tparam is_embedded define if method is used as adaptive or constant time step method
     * @tparam value_t     type of coefficients
     * @param radii estimators of \f$\rho_F\f$ and \f$\rho_S\f$
     * @param mode  choice of the micro step
     * @param eps   damping \f$\varepsilon\f$ of the macro and micro RKC1
     * @throw std::invalid_argument if \f$\varepsilon\f$ is negative or gives \f$2 - \frac43\varepsilon \leq 0\f$
     */
    template <bool is_embedded = false, typename value_t = double, typename fast_t, typename slow_t>
    auto
    mrkc( stabilized::multirate_radii<fast_t, slow_t> const& radii,
        multirate_dimensioning mode = multirate_dimensioning::general,
        value_t eps                 = stabilized::rkc1_poly<value_t>::default_eps )
    {
        if ( eps < static_cast<value_t>( 0. )
             || static_cast<value_t>( 2. ) - static_cast<value_t>( 4. ) * eps / static_cast<value_t>( 3. ) <= 0 )
        {
            throw std::invalid_argument( "mRKC: invalid damping parameter" );
        }

        using method_t = mrkc_method<stabilized::multirate_radii<fast_t, slow_t>, is_embedded, value_t>;

        stabilized::averaged_force<1, stabilized::rkc1_poly<value_t>> decorator{ stabilized::rkc1_poly<value_t>( eps ), mode };

        auto controller = [&]()
        {
            if constexpr ( is_embedded )
            {
                return mrkc_controller<value_t>();
            }
            else // ! is_embedded
            {
                return stabilized::fixed_step_controller();
            }
        }();

        return method_t( stabilized::rkc1_poly<value_t>( eps ),
            stabilized::adaptive_stages(),
            radii,
            controller,
            stabilized::scaled_rms_max(),
            {},
            decorator );
    }

    /**
     * @brief mRKC with spectral radius estimators of the fast and the slow operators
     *
     * @tparam is_embedded define if method is used as adaptive or constant time step method
     * @tparam value_t     type of coefficients
     * @param rho_fast estimator of \f$\rho_F\f$: a function \f$(t, u) \mapsto \rho_F\f$, an estimator, or `power_method()`
     * @param rho_slow estimator of \f$\rho_S\f$: a function \f$(t, u) \mapsto \rho_S\f$, an estimator, or `power_method()`
     * @param mode     choice of the micro step
     * @param eps      damping \f$\varepsilon\f$ of the macro and micro RKC1
     */
    template <bool is_embedded = false, typename value_t = double, typename fast_t, typename slow_t>
        requires stabilized::spectral_radius_arguments<fast_t, slow_t>
    auto
    mrkc( fast_t&& rho_fast,
        slow_t&& rho_slow,
        multirate_dimensioning mode = multirate_dimensioning::general,
        value_t eps                 = stabilized::rkc1_poly<value_t>::default_eps )
    {
        return mrkc<is_embedded, value_t>(
            stabilized::make_multirate_radii( std::forward<fast_t>( rho_fast ), std::forward<slow_t>( rho_slow ) ),
            mode,
            eps );
    }

    /**
     * @brief mRKC with constant spectral radii (PR #109)
     *
     * @tparam is_embedded define if method is used as adaptive or constant time step method
     * @tparam value_t     type of coefficients
     * @param rho_fast spectral radius \f$\rho_F\f$ of the fast operator
     * @param rho_slow spectral radius \f$\rho_S\f$ of the slow operator
     * @param mode     choice of the micro step
     * @param eps      damping \f$\varepsilon\f$ of the macro and micro RKC1
     * @throw std::invalid_argument if a spectral radius is negative
     */
    template <bool is_embedded = false, typename value_t = double>
        requires std::floating_point<value_t>
    auto
    mrkc( value_t rho_fast,
        value_t rho_slow,
        multirate_dimensioning mode = multirate_dimensioning::general,
        value_t eps                 = stabilized::rkc1_poly<value_t>::default_eps )
    {
        return mrkc<is_embedded, value_t>( stabilized::constant_multirate_radii( rho_fast, rho_slow ), mode, eps );
    }

    /**
     * @brief mRKC with the power method on the fast and on the slow operators
     *
     * @tparam is_embedded define if method is used as adaptive or constant time step method
     * @tparam value_t     type of coefficients
     */
    template <bool is_embedded = false, typename value_t = double>
    auto
    mrkc()
    {
        return mrkc<is_embedded, value_t>( stabilized::multirate_radii<>{} );
    }

} // namespace ponio::runge_kutta::chebyshev
