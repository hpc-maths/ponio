// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>

#include "../../detail.hpp"

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief concept of an error norm: a callable that turns an error estimate into a scalar to compare to 1
     *
     * It is called as `n( e, un, unp1, atol, rtol )`, with `e` the error estimate of the step, `un` the solution at \f$t^n\f$ and
     * `unp1` the estimation of \f$u^{n+1}\f$.
     *
     * @tparam norm_t  type to test
     * @tparam state_t type of state
     * @tparam value_t type of tolerances
     */
    template <typename norm_t, typename state_t, typename value_t>
    concept error_norm = requires( norm_t n, state_t const& e, state_t const& un, state_t const& unp1, value_t atol, value_t rtol ) {
                             {
                                 n( e, un, unp1, atol, rtol )
                                 } -> std::convertible_to<value_t>;
                         };

    /**
     * @brief root mean square of the weighted errors, scaled by \f$\max(|u^n_i|, |u^{n+1}_i|)\f$ (default norm, ROCK2)
     *
     * \f[
     *   \|e\| = \sqrt{\frac{1}{N}\sum_{i=1}^N \left(\frac{e_i}{a_{tol} + r_{tol}\max(|u^n_i|, |u^{n+1}_i|)}\right)^2}
     * \f]
     *
     * The degrees of freedom are walked by `ponio::detail::error_algebra`, which skips the ghost cells of a samurai field.
     */
    struct scaled_rms_max
    {
        /**
         * @brief computes the norm of an error estimate
         *
         * @param e    error estimate
         * @param un   solution at \f$t^n\f$
         * @param unp1 estimation of \f$u^{n+1}\f$
         * @param atol absolute tolerance
         * @param rtol relative tolerance
         */
        template <typename state_t, typename value_t>
        value_t
        operator()( state_t const& e, state_t const& un, state_t const& unp1, value_t atol, value_t rtol ) const
        {
            value_t sum     = static_cast<value_t>( 0. );
            std::size_t n_i = 0;

            // for i=1, ..., N
            // sum += ( e_i / ( a_{tol} + r_{tol} \max( |u^n_i|, |u^{n+1}_i| ) ) )^2
            ::ponio::detail::error_algebra<state_t>::for_each_dof(
                [&]( auto const& e_i, auto const& un_i, auto const& unp1_i ) -> void
                {
                    using std::abs;
                    using std::max;

                    value_t const w_i = abs( e_i ) / ( atol + rtol * max( abs( un_i ), abs( unp1_i ) ) );

                    sum += w_i * w_i;
                    ++n_i;
                },
                e,
                un,
                unp1 );

            using std::sqrt;
            return sqrt( sum / static_cast<value_t>( n_i ) );
        }
    };

    /**
     * @brief root mean square of the weighted errors, scaled by \f$|u^{n+1}_i|\f$ only (ROCK4, references in Python and Fortran)
     *
     * \f[
     *   \|e\| = \sqrt{\frac{1}{N}\sum_{i=1}^N \left(\frac{e_i}{a_{tol} + r_{tol}|u^{n+1}_i|}\right)^2}
     * \f]
     */
    struct scaled_rms_unp1
    {
        /**
         * @brief computes the norm of an error estimate
         *
         * @param e    error estimate
         * @param un   solution at \f$t^n\f$ (unused)
         * @param unp1 estimation of \f$u^{n+1}\f$
         * @param atol absolute tolerance
         * @param rtol relative tolerance
         */
        template <typename state_t, typename value_t>
        value_t
        operator()( state_t const& e, state_t const& un, state_t const& unp1, value_t atol, value_t rtol ) const
        {
            value_t sum     = static_cast<value_t>( 0. );
            std::size_t n_i = 0;

            // for i=1, ..., N
            // sum += ( e_i / ( a_{tol} + r_{tol} |u^{n+1}_i| ) )^2
            ::ponio::detail::error_algebra<state_t>::for_each_dof(
                [&]( auto const& e_i, auto const&, auto const& unp1_i ) -> void
                {
                    using std::abs;

                    value_t const w_i = abs( e_i ) / ( atol + rtol * abs( unp1_i ) );

                    sum += w_i * w_i;
                    ++n_i;
                },
                e,
                un,
                unp1 );

            using std::sqrt;
            return sqrt( sum / static_cast<value_t>( n_i ) );
        }
    };

    /**
     * @brief maximum of the weighted errors, scaled by \f$\max(|u^n_i|, |u^{n+1}_i|)\f$
     *
     * \f[
     *   \|e\| = \max_{1\leq i\leq N} \frac{|e_i|}{a_{tol} + r_{tol}\max(|u^n_i|, |u^{n+1}_i|)}
     * \f]
     */
    struct scaled_max_norm
    {
        /**
         * @brief computes the norm of an error estimate
         *
         * @param e    error estimate
         * @param un   solution at \f$t^n\f$
         * @param unp1 estimation of \f$u^{n+1}\f$
         * @param atol absolute tolerance
         * @param rtol relative tolerance
         */
        template <typename state_t, typename value_t>
        value_t
        operator()( state_t const& e, state_t const& un, state_t const& unp1, value_t atol, value_t rtol ) const
        {
            value_t w_max = static_cast<value_t>( 0. );

            // for i=1, ..., N
            // w_max = \max( w_max, |e_i| / ( a_{tol} + r_{tol} \max( |u^n_i|, |u^{n+1}_i| ) ) )
            ::ponio::detail::error_algebra<state_t>::for_each_dof(
                [&]( auto const& e_i, auto const& un_i, auto const& unp1_i ) -> void
                {
                    using std::abs;
                    using std::max;

                    value_t const w_i = abs( e_i ) / ( atol + rtol * max( abs( un_i ), abs( unp1_i ) ) );

                    w_max = max( w_max, w_i );
                },
                e,
                un,
                unp1 );

            return w_max;
        }
    };

} // namespace ponio::runge_kutta::stabilized
