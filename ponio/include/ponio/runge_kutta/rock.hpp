// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <tuple>
#include <utility>

#include "rock_coeff.hpp"
#include "stabilized/engine.hpp"

namespace ponio::runge_kutta::rock
{
    /**
     * @brief selectors with types
     *
     */
    namespace rock_order
    {
        struct rock_2
        {
        };

        struct rock_4
        {
        };
    } // namespace rock_order

    namespace detail
    {
        using ::ponio::runge_kutta::stabilized::detail::power_method; // NOLINT(misc-unused-using-decls): default estimator of rock2() and
                                                                      // rock4(), used by pirock.hpp

        /**
         * @brief computes degree of ROCK polynomial
         *
         * @tparam value_t     type of coefficient
         * @tparam rock_coeff_ structure of ROCK coefficients (ROCK2 or ROCK4)
         */
        template <typename value_t, typename rock_coeff_>
        struct degree_computer
        {
            using rock_coeff = rock_coeff_;

            /**
             * @brief computes optimal degree of ROCK polynomial
             *
             * @param mdeg                                 number of stages estimates by spectral radius
             * @return std::pair<std::size_t, std::size_t> shift indexes to read ROCK coefficients
             */
            static std::pair<std::size_t, std::size_t>
            optimal_degree( std::size_t& mdeg )
            {
                std::size_t mz = 1;
                std::size_t mr = 1;

                // TODO : verifier si ce test est utile
                // if ( mdeg < 2 )
                // {
                //     return { mz, mr };
                // }

                std::size_t i = 1;
                for ( auto ms_i : rock_coeff::ms )
                {
                    if ( ms_i / mdeg >= 1 )
                    {
                        mdeg = rock_coeff::ms[i - 1];
                        mz   = i;
                        break;
                    }
                    mr = mr + rock_coeff::ms[i - 1] * 2 - 1;

                    ++i;
                }

                return { mz, mr };
            }

            /**
             * @brief computes number of stages needed to stabilized spectral radius of \f$f\f$ and returns also number of evaluation of
             * function \f$f\f$
             *
             * @tparam rock_method    type selector for ROCK2 or ROCK4 method (with `rock_order::rock_2` or `rock_order::rock_4`)
             * @tparam eig_computer_t type of computer of spectral radius
             * @tparam problem_t      type of operator \f$f\f$
             * @tparam state_t        type of state
             * @param eig_computer computer of spectral radius
             * @param f            operator \f$f\f$
             * @param tn           current time
             * @param un           current state
             * @param dt           current time step
             * @param du_work      temporary array with work values
             * @param s_min        minimal number of stages (3 for ROCK2, 5 for ROCK4)
             */
            template <typename rock_method, typename eig_computer_t, typename problem_t, typename state_t, typename array_work_t>
            static std::tuple<std::size_t, std::size_t>
            compute_n_stages( rock_method,
                eig_computer_t&& eig_computer,
                problem_t& f,
                value_t tn,
                state_t& un,
                value_t& dt,
                array_work_t& du_work,
                std::size_t s_min )
            {
                std::size_t n_eval = 0;
                auto f_counter     = [&n_eval, &f]( value_t t, state_t& u, state_t& du )
                {
                    ++n_eval;
                    f( t, u, du );
                };

                value_t const eigmax = std::forward<eig_computer_t>( eig_computer )( f_counter, tn, un, dt, du_work );
                auto mdeg            = s_min;
                if constexpr ( std::same_as<rock_method, rock_order::rock_2> )
                {
                    mdeg = static_cast<std::size_t>( std::ceil( std::sqrt( ( 1.5 + dt * eigmax ) / 0.811 ) ) );
                    if ( mdeg > 200 )
                    {
                        mdeg = 200;
                        dt   = 0.8 * ( static_cast<double>( mdeg * mdeg ) * 0.811 - 1.5 ) / eigmax;
                    }

                    mdeg = std::max( mdeg, s_min ) - 2;
                }
                else if constexpr ( std::same_as<rock_method, rock_order::rock_4> )
                {
                    mdeg = static_cast<std::size_t>( ( std::sqrt( ( 3.0 + dt * eigmax ) / 0.353 ) ) ) + 1;
                    if ( mdeg > 152 )
                    {
                        mdeg = 152;
                        dt   = 0.8 * ( static_cast<double>( mdeg * mdeg ) * 0.353 - 3.0 ) / eigmax;
                    }

                    mdeg = std::max( mdeg, s_min ) - 4;
                }
                else
                {
                    static_assert( std::same_as<rock_method, rock_order::rock_2>, "Unknow ROCK method" );
                }

                return { mdeg, n_eval };
            }

            /**
             * @brief complete procedure to compute number of stages of ROCK method and shift indexes to read ROCK coefficients
             *
             * @tparam rock_method    type selector for ROCK2 or ROCK4 method (with `rock_order::rock_2` or `rock_order::rock_4`)
             * @tparam eig_computer_t type of computer of spectral radius
             * @tparam problem_t      type of operator \f$f\f$
             * @tparam state_t        type of state
             * @param eig_computer computer of spectral radius
             * @param f            operator \f$f\f$
             * @param tn           current time
             * @param un           current state
             * @param dt           current time step
             * @param du_work      temporary array with work values
             * @param s_min        minimal number of stages (3 for ROCK2, 5 for ROCK4)
             * @return std::tuple<std::size_t, std::size_t, std::size_t> tuple with number of stages of ROCK method, shift index for last
             * stages, shift index of ROCK stages
             */
            template <typename rock_method, typename eig_computer_t, typename problem_t, typename state_t, typename array_work_t>
            static std::tuple<std::size_t, std::size_t, std::size_t, std::size_t>
            compute_n_stages_optimal_degree( rock_method,
                eig_computer_t&& eig_computer,
                problem_t& f,
                value_t tn,
                state_t& un,
                value_t& dt,
                array_work_t& du_work,
                std::size_t s_min = 3 )
            {
                auto [mdeg,
                    n_eval] = compute_n_stages( rock_method(), std::forward<eig_computer_t>( eig_computer ), f, tn, un, dt, du_work, s_min );
                auto [mz, mr] = optimal_degree( mdeg );

                return { mdeg, mz, mr, n_eval };
            }
        };
    } // namespace detail

    /**
     * @brief ROCK2 method on the stabilized engine
     *
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @tparam is_embedded    define if method is used as adaptive or constant time step method
     * @tparam value_t        type of coefficients
     * @tparam stage_policy_t policy of the number of stages
     */
    template <typename eig_computer_t, bool is_embedded = false, typename value_t = double, typename stage_policy_t = stabilized::adaptive_stages>
    using rock2_method = stabilized::stabilized_rk<stabilized::rock2_poly<value_t>,
        stabilized::rock2_finish,
        stabilized::rock_standard<2, value_t>,
        is_embedded,
        stage_policy_t,
        eig_computer_t,
        stabilized::scaled_rms_max>;

    /**
     * @brief ROCK4 method on the stabilized engine
     *
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @tparam is_embedded    define if method is used as adaptive or constant time step method
     * @tparam value_t        type of coefficients
     * @tparam stage_policy_t policy of the number of stages
     */
    template <typename eig_computer_t, bool is_embedded = false, typename value_t = double, typename stage_policy_t = stabilized::adaptive_stages>
    using rock4_method = stabilized::stabilized_rk<stabilized::rock4_poly<value_t>,
        stabilized::rock4_finish,
        stabilized::rock_standard<4, value_t>,
        is_embedded,
        stage_policy_t,
        eig_computer_t,
        stabilized::scaled_rms_unp1>;

    /**
     * @brief helper to build a ROCK2 method
     *
     * @tparam is_embedded    define if method is used as adaptive or constant time step method [default is false]
     * @tparam value_t        type of coefficients
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @param eig_computer    computer of maximal eigenvalues
     */
    template <bool is_embedded = false, typename value_t = double, typename eig_computer_t>
    auto
    rock2( eig_computer_t&& eig_computer )
    {
        return rock2_method<eig_computer_t, is_embedded, value_t>( stabilized::rock2_poly<value_t>(),
            stabilized::adaptive_stages(),
            std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper to build a ROCK2 method with power method to compute maximal eigen value
     *
     * @tparam is_embedded    define if method is used as adaptive or constant time step method [default is false]
     * @tparam value_t        type of coefficients
     */
    template <bool is_embedded = false, typename value_t = double>
    auto
    rock2()
    {
        return rock2<is_embedded, value_t>( detail::power_method() );
    }

    /**
     * @brief helper to build a ROCK4 method
     *
     * @tparam is_embedded    define if method is used as adaptive or constant time step method [default is false]
     * @tparam value_t        type of coefficients
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @param eig_computer    computer of maximal eigenvalues
     */
    template <bool is_embedded = false, typename value_t = double, typename eig_computer_t>
    auto
    rock4( eig_computer_t&& eig_computer )
    {
        return rock4_method<eig_computer_t, is_embedded, value_t>( stabilized::rock4_poly<value_t>(),
            stabilized::adaptive_stages(),
            std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper to build a ROCK4 method with power method to compute maximal eigen value
     *
     * @tparam is_embedded    define if method is used as adaptive or constant time step method [default is false]
     * @tparam value_t        type of coefficients
     */
    template <bool is_embedded = false, typename value_t = double>
    auto
    rock4()
    {
        return rock4<is_embedded, value_t>( detail::power_method() );
    }

} // namespace ponio::runge_kutta::rock
