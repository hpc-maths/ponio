// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <cstddef>
#include <utility>

#include "stabilized/engine.hpp"

namespace ponio::runge_kutta::chebyshev
{
    /**
     * @brief Runge-Kutta-Chebyshev method of order 1 on the stabilized engine
     *
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @tparam value_t        type of coefficients
     * @tparam stage_policy_t policy of the number of stages
     */
    template <typename eig_computer_t, typename value_t = double, typename stage_policy_t = stabilized::adaptive_stages>
    using rkc1_method = stabilized::
        stabilized_rk<stabilized::rkc1_poly<value_t>, stabilized::no_finish, stabilized::fixed_step_controller, false, stage_policy_t, eig_computer_t>;

    /**
     * @brief Runge-Kutta-Chebyshev method of order 2 on the stabilized engine
     *
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @tparam value_t        type of coefficients
     * @tparam stage_policy_t policy of the number of stages
     */
    template <typename eig_computer_t, typename value_t = double, typename stage_policy_t = stabilized::adaptive_stages>
    using rkc2_method = stabilized::
        stabilized_rk<stabilized::rkc2_poly<value_t>, stabilized::no_finish, stabilized::fixed_step_controller, false, stage_policy_t, eig_computer_t>;

    /** @class explicit_rkc2
     *  @brief define RKC2 with user defined number of stages
     *
     *  Same as `rkc2().stages( N_stages_ )`.
     *
     *  @tparam N_stages_ number of stages
     *  @tparam _value_t  type of coefficients
     */
    template <std::size_t N_stages_, typename _value_t = double>
    struct explicit_rkc2 : rkc2_method<stabilized::power_method, _value_t, stabilized::fixed_stages>
    {
        static_assert( N_stages_ > 1, "Number of stages should be at least 2 in eRKC2" );

        using base_t  = rkc2_method<stabilized::power_method, _value_t, stabilized::fixed_stages>;
        using value_t = _value_t;

        /**
         * @brief Construct a new explicit RKC2 algorithm
         *
         * @param eps value of relaxation
         */
        explicit_rkc2( value_t eps = stabilized::rkc2_poly<value_t>::default_eps )
            : base_t( stabilized::rkc2_poly<value_t>( eps ), stabilized::fixed_stages{ N_stages_ }, stabilized::power_method() )
        {
        }
    };

    /**
     * @brief helper to build a RKC1 method with adaptive number of stages
     *
     * @tparam value_t        type of coefficients
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @param eig_computer    computer of maximal eigenvalues
     * @param eps             damping \f$\varepsilon\f$
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    rkc1( eig_computer_t&& eig_computer, value_t eps = stabilized::rkc1_poly<value_t>::default_eps )
    {
        return rkc1_method<eig_computer_t, value_t>( stabilized::rkc1_poly<value_t>( eps ),
            stabilized::adaptive_stages(),
            std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper to build a RKC1 method with adaptive number of stages and power method to compute maximal eigen value
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t = double>
    auto
    rkc1()
    {
        return rkc1<value_t>( stabilized::power_method() );
    }

    /**
     * @brief helper to build a RKC2 method with adaptive number of stages
     *
     * @tparam value_t        type of coefficients
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @param eig_computer    computer of maximal eigenvalues
     * @param eps             damping \f$\varepsilon\f$
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    rkc2( eig_computer_t&& eig_computer, value_t eps = stabilized::rkc2_poly<value_t>::default_eps )
    {
        return rkc2_method<eig_computer_t, value_t>( stabilized::rkc2_poly<value_t>( eps ),
            stabilized::adaptive_stages(),
            std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper to build a RKC2 method with adaptive number of stages and power method to compute maximal eigen value
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t = double>
    auto
    rkc2()
    {
        return rkc2<value_t>( stabilized::power_method() );
    }

} // namespace ponio::runge_kutta::chebyshev
