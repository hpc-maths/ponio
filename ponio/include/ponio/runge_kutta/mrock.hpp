// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <concepts>
#include <utility>

#include "mrkc.hpp"
#include "stabilized/engine.hpp"

namespace ponio::runge_kutta::mrock
{
    /**
     * @brief type of the second order multirate ROCK2 method (mROCK2): ROCK2 applied to the averaged force of order 2 of a split
     * operator \f$F = F_F + F_S\f$, with an RKC1 micro method of damping \f$\varepsilon = 0.05\f$
     *
     * ROCK2 is not rewritten: the stabilized part is `rock2_poly` with `rock2_finish`, as `rock::rock2`. The number of macro stages
     * follows \f$1.35\,\Delta t\rho_S \leq 0.811 s^2\f$.
     *
     * @tparam eig_computer_t spectral radius estimators (`multirate_radii`)
     * @tparam is_embedded    define if method is used as adaptive or constant time step method
     * @tparam value_t        type of coefficients
     * @tparam stage_policy_t policy of the number of stages (`adaptive_stages` or `fixed_multirate`)
     */
    template <typename eig_computer_t, bool is_embedded = false, typename value_t = double, typename stage_policy_t = stabilized::adaptive_stages>
    using mrock2_method = stabilized::stabilized_rk<stabilized::rock2_poly<value_t>,
        stabilized::rock2_finish,
        stabilized::rock_standard<2, value_t>,
        is_embedded,
        stage_policy_t,
        eig_computer_t,
        stabilized::scaled_rms_max,
        stabilized::roles::multirate,
        stabilized::averaged_force<2, stabilized::rkc1_poly<value_t>>>;

    /**
     * @brief mROCK2 with spectral radius estimators
     *
     * The problem is a `ponio::problem( f_fast, f_slow )`, or a `stabilized_problem` whose diffusion is a `split_operator`.
     *
     * @tparam is_embedded define if method is used as adaptive or constant time step method
     * @tparam value_t     type of coefficients
     * @param radii estimators of \f$\rho_F\f$ and \f$\rho_S\f$
     * @param mode  choice of the micro step
     */
    template <bool is_embedded = false, typename value_t = double, typename fast_t, typename slow_t>
    auto
    mrock2( stabilized::multirate_radii<fast_t, slow_t> const& radii,
        ::ponio::runge_kutta::chebyshev::multirate_dimensioning mode = ::ponio::runge_kutta::chebyshev::multirate_dimensioning::general )
    {
        using method_t = mrock2_method<stabilized::multirate_radii<fast_t, slow_t>, is_embedded, value_t>;

        stabilized::averaged_force<2, stabilized::rkc1_poly<value_t>> decorator{ stabilized::rkc1_poly<value_t>(), mode };

        return method_t( stabilized::rock2_poly<value_t>(),
            stabilized::adaptive_stages(),
            radii,
            stabilized::rock_standard<2, value_t>(),
            stabilized::scaled_rms_max(),
            stabilized::rock2_finish(),
            decorator );
    }

    /**
     * @brief mROCK2 with spectral radius estimators of the fast and the slow operators
     *
     * @tparam is_embedded define if method is used as adaptive or constant time step method
     * @tparam value_t     type of coefficients
     * @param rho_fast estimator of \f$\rho_F\f$: a function \f$(t, u) \mapsto \rho_F\f$, an estimator, or `power_method()`
     * @param rho_slow estimator of \f$\rho_S\f$: a function \f$(t, u) \mapsto \rho_S\f$, an estimator, or `power_method()`
     * @param mode     choice of the micro step
     */
    template <bool is_embedded = false, typename value_t = double, typename fast_t, typename slow_t>
        requires stabilized::spectral_radius_arguments<fast_t, slow_t>
    auto
    mrock2( fast_t&& rho_fast,
        slow_t&& rho_slow,
        ::ponio::runge_kutta::chebyshev::multirate_dimensioning mode = ::ponio::runge_kutta::chebyshev::multirate_dimensioning::general )
    {
        return mrock2<is_embedded, value_t>(
            stabilized::make_multirate_radii( std::forward<fast_t>( rho_fast ), std::forward<slow_t>( rho_slow ) ),
            mode );
    }

    /**
     * @brief mROCK2 with constant spectral radii (PR #109)
     *
     * @tparam is_embedded define if method is used as adaptive or constant time step method
     * @tparam value_t     type of coefficients
     * @param rho_fast spectral radius \f$\rho_F\f$ of the fast operator
     * @param rho_slow spectral radius \f$\rho_S\f$ of the slow operator
     * @param mode     choice of the micro step
     * @throw std::invalid_argument if a spectral radius is negative
     */
    template <bool is_embedded = false, typename value_t = double>
        requires std::floating_point<value_t>
    auto
    mrock2( value_t rho_fast,
        value_t rho_slow,
        ::ponio::runge_kutta::chebyshev::multirate_dimensioning mode = ::ponio::runge_kutta::chebyshev::multirate_dimensioning::general )
    {
        return mrock2<is_embedded, value_t>( stabilized::constant_multirate_radii( rho_fast, rho_slow ), mode );
    }

    /**
     * @brief mROCK2 with the power method on the fast and on the slow operators
     *
     * @tparam is_embedded define if method is used as adaptive or constant time step method
     * @tparam value_t     type of coefficients
     */
    template <bool is_embedded = false, typename value_t = double>
    auto
    mrock2()
    {
        return mrock2<is_embedded, value_t>( stabilized::multirate_radii<>{} );
    }

} // namespace ponio::runge_kutta::mrock
