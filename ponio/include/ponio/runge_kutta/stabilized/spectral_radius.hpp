// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <numeric>
#include <ranges>
#include <type_traits>
#include <utility>

#include "../../detail.hpp"

namespace ponio::runge_kutta::stabilized
{
    namespace detail
    {
        template <typename state_t>
        auto
        norm_2( state_t const& u )
        {
            using namespace std;
            return abs( u );
        }

        /**
         * @brief compute norm 2 of a range
         *
         * @tparam state_t type of range
         * @param u        range where compute \f$||u||_2 = \left(\sum_j u_j^2\right)^{\frac{1}{2}}\f$
         */
        template <typename state_t>
            requires std::ranges::range<state_t>
        auto
        norm_2( state_t const& u )
        {
            using namespace std;
            return sqrt( std::accumulate( std::ranges::begin( u ),
                std::ranges::end( u ),
                0.,
                []( auto sum, auto x )
                {
                    return sum + ::ponio::detail::power<2>( abs( x ) );
                } ) );
        }

        /**
         * @brief functor of power method to estimate spectral radius of an operator \f$f\f$
         *
         */
        struct power_method
        {
            static constexpr std::size_t storage = 3; ///< slots of the work view: \f$F(u^n)\f$, \f$F(z)\f$ and \f$z\f$

            /**
             * @brief implementation of power method
             *
             * @tparam problem_t type of operator \f$f\f$
             * @tparam value_t   type of coefficients
             * @tparam state_t   type of state
             * @param f          operator \f$f\f$
             * @param tn         current time where estimate spectral radius
             * @param un         current state where estimate spectral radius
             * @param dt         current time step (unused in power method)
             * @param du_work    work view of `storage` slots
             * @return value_t   estimation of spectral radius
             */
            template <typename problem_t, typename value_t, typename state_t, typename array_work_t>
            value_t
            operator()( problem_t&& f, value_t tn, state_t& un, [[maybe_unused]] value_t dt, array_work_t& du_work )
            {
                value_t eigmax  = 0.;
                value_t eigmaxo = 0.;

                // work view slots:
                // | slot | variables | mathematic representation |
                // |------|-----------|---------------------------|
                // | 0    | fn        | $F(u^n)$                  |
                // | 1    | fz        | $F(z)$                    |
                // | 2    | z         | perturbed state $z$       |

                auto& fn = du_work[0];
                auto& fz = du_work[1];
                auto& z  = du_work[2];

                std::forward<problem_t>( f )( tn, un, fn );
                fz = fn;

                std::forward<problem_t>( f )( tn, fz, z );

                value_t ynor = detail::norm_2( un );
                value_t znor = detail::norm_2( z );

                value_t quot  = 0.;
                value_t dzyn  = 0.;
                value_t dfzfn = 0.;

                value_t const sqrt_eps = std::sqrt( std::numeric_limits<value_t>::epsilon() );

                if ( ynor != 0.0 && znor != 0.0 )
                {
                    dzyn = ynor * sqrt_eps;
                    quot = dzyn / znor;
                    z    = un + quot * z;
                }
                else if ( ynor != 0.0 )
                {
                    dzyn = ynor * sqrt_eps;
                    z    = ( 1.0 + sqrt_eps ) * un;
                }
                else if ( znor != 0.0 )
                {
                    dzyn = sqrt_eps;
                    quot = dzyn / znor;
                    z    = quot * z;
                }
                else
                {
                    dzyn = sqrt_eps;
                    z    = dzyn; // TODO: change this line to iterate over z if needed (same trick as norm_2 I think)
                }

                bool necessary   = true;
                std::size_t iter = 0;

                static constexpr std::size_t max_iter  = 50;
                static constexpr value_t safety_factor = 1.2;

                // start power method
                while ( necessary )
                {
                    eigmaxo = eigmax;
                    std::forward<problem_t>( f )( tn, z, fz );
                    dfzfn  = detail::norm_2( static_cast<state_t>( fz - fn ) );
                    eigmax = safety_factor * dfzfn / dzyn;

                    if ( dfzfn != 0.0 )
                    {
                        quot = dzyn / dfzfn;
                        z    = un + quot * ( fz - fn );
                    }
                    else
                    {
                        // TODO: make this only on one index (ind = iter % z.size())
                        z = un - ( z - un );
                    }

                    using namespace std;
                    necessary = ( iter < max_iter ) && !( iter > 2 && abs( eigmax - eigmaxo ) <= 0.05 * eigmax );
                    ++iter;
                }

                return eigmax;
            }
        };
    } // namespace detail

    using detail::power_method; // NOLINT(misc-unused-using-decls): default estimator of every stabilized method

    /**
     * @brief number of slots of the work view given to a spectral radius estimator
     *
     * An estimator is called as `eig_computer( f, tn, un, dt, U )`, where `U` is a view (`work_view`) of `eig_computer_t::storage`
     * slots, or of 3 slots if the estimator does not declare its need, as the power method of ROCK.
     *
     * @tparam eig_computer_t type of computer of spectral radius
     */
    template <typename eig_computer_t>
    inline constexpr std::size_t eig_storage = 3;

    template <typename eig_computer_t>
        requires requires { std::size_t{ std::remove_cvref_t<eig_computer_t>::storage }; }
    inline constexpr std::size_t eig_storage<eig_computer_t> = std::remove_cvref_t<eig_computer_t>::storage;

    /**
     * @brief estimator of the spectral radius of an operator: `e( op, t, u, dt, U )` returns \f$\rho\f$
     *
     * `op` is the operator \f$F\f$, called as `op( t, u, du )`, \f$(t, u)\f$ the current time and state, `dt` the current time step and
     * `U` a view of `eig_storage<E>` slots of the work array (see `work_view`). `power_method` is one.
     *
     * @tparam estimator_t type of estimator
     * @tparam operator_t  type of operator
     * @tparam value_t     type of time
     * @tparam state_t     type of state
     * @tparam view_t      type of the work view
     */
    template <typename estimator_t, typename operator_t, typename value_t, typename state_t, typename view_t>
    concept spectral_radius_estimator = requires( estimator_t e, operator_t& op, value_t t, state_t& u, value_t dt, view_t& U ) {
                                            {
                                                e( op, t, u, dt, U )
                                                } -> std::convertible_to<value_t>;
                                        };

    /**
     * @brief spectral radius given by a function of the user, as a `spectral_radius_estimator`
     *
     * The function is called as `fn( t, u )` if it can be, otherwise as an estimator, `fn( op, t, u, dt, U )` (the constant
     * estimators of PR #107 and PR #109, `[]( auto&&, double, auto&, double, auto& ) { return rho; }`). It never calls the operator
     * by itself.
     *
     * @tparam function_t type of the function of the user
     */
    template <typename function_t>
    struct user_spectral_radius
    {
        static constexpr std::size_t storage = eig_storage<function_t>; ///< slots of the work view, for a function called as an estimator

        function_t function;

        /**
         * @brief spectral radius at \f$(t, u)\f$
         *
         * @param op operator, given to a function called as an estimator only
         * @param t  current time
         * @param u  current state
         * @param dt current time step, given to a function called as an estimator only
         * @param U  work view, given to a function called as an estimator only
         */
        template <typename operator_t, typename value_t, typename state_t, typename view_t>
        value_t
        operator()( operator_t&& op, value_t t, state_t& u, value_t dt, view_t& U )
        {
            if constexpr ( std::invocable<function_t&, value_t, state_t&> )
            {
                return static_cast<value_t>( function( t, u ) );
            }
            else // ! std::invocable<function_t&, value_t, state_t&>
            {
                return static_cast<value_t>( function( std::forward<operator_t>( op ), t, u, dt, U ) );
            }
        }
    };

    /**
     * @brief a spectral radius estimator from an argument of a factory: `power_method` as it is, any other callable as a function of
     * the user (`user_spectral_radius`)
     *
     * @param e power method, or function \f$(t, u) \mapsto \rho\f$, or estimator `e( op, t, u, dt, U )`
     */
    template <typename estimator_t>
    auto
    as_spectral_radius_estimator( estimator_t&& e )
    {
        if constexpr ( std::same_as<std::remove_cvref_t<estimator_t>, power_method> )
        {
            return power_method();
        }
        else // ! std::same_as<std::remove_cvref_t<estimator_t>, power_method>
        {
            return user_spectral_radius<std::remove_cvref_t<estimator_t>>{ std::forward<estimator_t>( e ) };
        }
    }

} // namespace ponio::runge_kutta::stabilized
