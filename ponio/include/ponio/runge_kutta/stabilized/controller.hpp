// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <numeric>
#include <ranges>

#include "../../detail.hpp"

namespace ponio::runge_kutta::stabilized
{
    namespace detail
    {
        /**
         * @brief weighted error of a scalar: \f$|e|/(a_{tol} + r_{tol}\max(|u^{n+1}|, |u^n|))\f$
         *
         * @param unp1 estimation of \f$u^{n+1}\f$
         * @param un   \f$u^n\f$
         * @param err  error estimate
         * @param atol absolute tolerance
         * @param rtol relative tolerance
         */
        template <typename state_t, typename value_t>
            requires( !std::ranges::range<state_t> && !::ponio::detail::has_array_range<state_t> )
        auto error_max_scale( state_t const& unp1, state_t const& un, state_t const& err, value_t atol, value_t rtol )
        {
            using namespace std;
            return abs( err / ( atol + rtol * max( abs( unp1 ), abs( un ) ) ) );
        }

        /**
         * @brief root mean square of the weighted errors of a range
         */
        template <typename state_t, typename value_t>
            requires( std::ranges::range<state_t> )
        auto error_max_scale( state_t const& unp1, state_t const& un, state_t const& err, value_t atol, value_t rtol )
        {
            auto it_un  = std::ranges::begin( un );
            auto it_err = std::ranges::begin( err );

            using namespace std;
            return sqrt( std::accumulate( std::ranges::begin( unp1 ),
                             std::ranges::end( unp1 ),
                             0.,
                             [&]( auto sum, auto unp1_i )
                             {
                                 return sum + ::ponio::detail::power<2>( error_max_scale( unp1_i, *it_un++, *it_err++, atol, rtol ) );
                             } )
                         / static_cast<value_t>( std::size( unp1 ) ) );
        }

        /**
         * @brief root mean square of the weighted errors of a state that contains a range
         */
        template <typename state_t, typename value_t>
            requires( !std::ranges::range<state_t> && ::ponio::detail::has_array_range<state_t> )
        auto error_max_scale( state_t const& unp1, state_t const& un, state_t const& err, value_t atol, value_t rtol )
        {
            return error_max_scale( unp1.array(), un.array(), err.array(), atol, rtol );
        }

        /**
         * @brief weighted error of a scalar: \f$|e|/(a_{tol} + r_{tol}|u^{n+1}|)\f$
         *
         * @param unp1 estimation of \f$u^{n+1}\f$
         * @param err  error estimate
         * @param atol absolute tolerance
         * @param rtol relative tolerance
         */
        template <typename state_t, typename value_t>
            requires( !std::ranges::range<state_t> && !::ponio::detail::has_array_range<state_t> )
        auto error_new_scale( state_t const& unp1, state_t const& err, value_t atol, value_t rtol )
        {
            using namespace std;
            return abs( err / ( atol + rtol * abs( unp1 ) ) );
        }

        /**
         * @brief root mean square of the weighted errors of a range
         */
        template <typename state_t, typename value_t>
            requires( std::ranges::range<state_t> )
        auto error_new_scale( state_t const& unp1, state_t const& err, value_t atol, value_t rtol )
        {
            auto it_err = std::ranges::begin( err );

            return std::sqrt( std::accumulate( std::ranges::begin( unp1 ),
                                  std::ranges::end( unp1 ),
                                  0.,
                                  [&]( auto sum, auto unp1_i )
                                  {
                                      return sum + ::ponio::detail::power<2>( error_new_scale( unp1_i, *it_err++, atol, rtol ) );
                                  } )
                              / static_cast<value_t>( std::size( unp1 ) ) );
        }

        /**
         * @brief root mean square of the weighted errors of a state that contains a range
         */
        template <typename state_t, typename value_t>
            requires( !std::ranges::range<state_t> && ::ponio::detail::has_array_range<state_t> )
        auto error_new_scale( state_t const& unp1, state_t const& err, value_t atol, value_t rtol )
        {
            return error_new_scale( unp1.array(), err.array(), atol, rtol );
        }
    } // namespace detail

    /**
     * @brief controller of a fixed time step method: no error, no new time step
     */
    struct fixed_step_controller
    {
    };

    /**
     * @brief provisional controller of ROCK2 (formula of `rock.hpp`)
     *
     * The error is the root mean square of \f$e_i/(a_{tol} + r_{tol}\max(|u^n_i|, |u^{n+1}_i|))\f$, and the new time step
     * \f$0.8\min(2, \max(0.5, \sqrt{1/err}))\Delta t\f$.
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t = double>
    struct rock2_controller
    {
        value_t safety     = static_cast<value_t>( 0.8 );
        value_t factor_min = static_cast<value_t>( 0.5 );
        value_t factor_max = static_cast<value_t>( 2. );

        /**
         * @brief error to compare to 1
         *
         * @param unp1 estimation of \f$u^{n+1}\f$
         * @param un   \f$u^n\f$
         * @param err  error estimate
         * @param atol absolute tolerance
         * @param rtol relative tolerance
         */
        template <typename state_t>
        value_t
        error( state_t const& unp1, state_t const& un, state_t const& err, value_t atol, value_t rtol ) const
        {
            return detail::error_max_scale( unp1, un, err, atol, rtol );
        }

        /**
         * @brief time step of the next attempt
         *
         * @param err error of the attempt
         * @param dt  time step of the attempt
         */
        value_t
        new_time_step( value_t err, value_t dt ) const
        {
            value_t const fac = std::min( factor_max, std::max( factor_min, std::sqrt( static_cast<value_t>( 1. ) / err ) ) );
            return safety * fac * dt;
        }
    };

    /**
     * @brief provisional controller of ROCK4 (formula of `rock.hpp`)
     *
     * The error is the root mean square of \f$e_i/(a_{tol} + r_{tol}|u^{n+1}_i|)\f$, and the new time step
     * \f$\min(5, \max(0.1, 0.8\,err^{-1/4}))\Delta t\f$.
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t = double>
    struct rock4_controller
    {
        value_t safety     = static_cast<value_t>( 0.8 );
        value_t factor_min = static_cast<value_t>( 0.1 );
        value_t factor_max = static_cast<value_t>( 5. );

        /**
         * @brief error to compare to 1
         *
         * @param unp1 estimation of \f$u^{n+1}\f$
         * @param err  error estimate
         * @param atol absolute tolerance
         * @param rtol relative tolerance
         */
        template <typename state_t>
        value_t
        error( state_t const& unp1, state_t const&, state_t const& err, value_t atol, value_t rtol ) const
        {
            return detail::error_new_scale( unp1, err, atol, rtol );
        }

        /**
         * @brief time step of the next attempt
         *
         * @param err error of the attempt
         * @param dt  time step of the attempt
         */
        value_t
        new_time_step( value_t err, value_t dt ) const
        {
            value_t const fac = std::pow( ( static_cast<value_t>( 1. ) / err ), static_cast<value_t>( 0.25 ) );
            return std::min( factor_max, std::max( factor_min, safety * fac ) ) * dt;
        }
    };

} // namespace ponio::runge_kutta::stabilized
