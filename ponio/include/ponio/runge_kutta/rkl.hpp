// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <cstddef>
#include <utility>

#include "stabilized/engine.hpp"

namespace ponio::runge_kutta::legendre
{
    /**
     * @brief Runge-Kutta-Legendre method of order 1 on the stabilized engine
     *
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @tparam value_t        type of coefficients
     * @tparam stage_policy_t policy of the number of stages
     */
    template <typename eig_computer_t, typename value_t = double, typename stage_policy_t = stabilized::adaptive_stages>
    using rkl1_method = stabilized::
        stabilized_rk<stabilized::rkl1_poly<value_t>, stabilized::no_finish, stabilized::fixed_step_controller, false, stage_policy_t, eig_computer_t>;

    /**
     * @brief Runge-Kutta-Legendre method of order 2 on the stabilized engine
     *
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @tparam value_t        type of coefficients
     * @tparam stage_policy_t policy of the number of stages
     */
    template <typename eig_computer_t, typename value_t = double, typename stage_policy_t = stabilized::adaptive_stages>
    using rkl2_method = stabilized::
        stabilized_rk<stabilized::rkl2_poly<value_t>, stabilized::no_finish, stabilized::fixed_step_controller, false, stage_policy_t, eig_computer_t>;

    /** @class explicit_rkl1
     *  @brief define RKL1 with user defined number of stages
     *
     *  Same as `rkl1().stages( N_stages_ )`.
     *
     *  @tparam N_stages_ number of stages
     *  @tparam _value_t  type of coefficients
     */
    template <std::size_t N_stages_, typename _value_t = double>
    struct explicit_rkl1 : rkl1_method<stabilized::power_method, _value_t, stabilized::fixed_stages>
    {
        static_assert( N_stages_ > 0, "Number of stages should be at least 1 in eRKL1" );

        using base_t  = rkl1_method<stabilized::power_method, _value_t, stabilized::fixed_stages>;
        using value_t = _value_t;

        explicit_rkl1()
            : base_t( stabilized::rkl1_poly<value_t>(), stabilized::fixed_stages{ N_stages_ }, stabilized::power_method() )
        {
        }
    };

    /** @class explicit_rkl2
     *  @brief define RKL2 with user defined number of stages
     *
     *  Same as `rkl2().stages( N_stages_ )`.
     *
     *  @tparam N_stages_ number of stages
     *  @tparam _value_t  type of coefficients
     */
    template <std::size_t N_stages_, typename _value_t = double>
    struct explicit_rkl2 : rkl2_method<stabilized::power_method, _value_t, stabilized::fixed_stages>
    {
        static_assert( N_stages_ > 1, "Number of stages should be at least 2 in eRKL2" );

        using base_t  = rkl2_method<stabilized::power_method, _value_t, stabilized::fixed_stages>;
        using value_t = _value_t;

        explicit_rkl2()
            : base_t( stabilized::rkl2_poly<value_t>(), stabilized::fixed_stages{ N_stages_ }, stabilized::power_method() )
        {
        }
    };

    /**
     * @brief helper to build a RKL1 method with adaptive number of stages
     *
     * @tparam value_t        type of coefficients
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @param eig_computer    computer of maximal eigenvalues
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    rkl1( eig_computer_t&& eig_computer )
    {
        return rkl1_method<eig_computer_t, value_t>( stabilized::rkl1_poly<value_t>(),
            stabilized::adaptive_stages(),
            std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper to build a RKL1 method with adaptive number of stages and power method to compute maximal eigen value
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t = double>
    auto
    rkl1()
    {
        return rkl1<value_t>( stabilized::power_method() );
    }

    /**
     * @brief helper to build a RKL2 method with adaptive number of stages
     *
     * @tparam value_t        type of coefficients
     * @tparam eig_computer_t type of computer of maximal eigenvalue
     * @param eig_computer    computer of maximal eigenvalues
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    rkl2( eig_computer_t&& eig_computer )
    {
        return rkl2_method<eig_computer_t, value_t>( stabilized::rkl2_poly<value_t>(),
            stabilized::adaptive_stages(),
            std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper to build a RKL2 method with adaptive number of stages and power method to compute maximal eigen value
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t = double>
    auto
    rkl2()
    {
        return rkl2<value_t>( stabilized::power_method() );
    }

} // namespace ponio::runge_kutta::legendre
