// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <cstddef>
#include <type_traits>

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief number of stages computed at each step from the spectral radius \f$\rho\f$ and \f$\Delta t\f$ (default)
     */
    struct adaptive_stages
    {
    };

    /**
     * @brief number of stages fixed by the user, whatever the spectral radius
     *
     * The spectral radius estimator is never called and \f$\Delta t\f$ is never reduced. For ROCK2 and ROCK4, \f$s\f$ must be a
     * tabulated number of stages.
     */
    struct fixed_stages
    {
        std::size_t s; ///< number of stages
    };

    /**
     * @brief number of stages \f$s\f$, number of micro stages \f$m\f$ and micro step \f$\eta\f$ of a multirate method fixed by the
     * user
     *
     * @tparam value_t type of \f$\eta\f$
     */
    template <typename value_t = double>
    struct fixed_multirate
    {
        std::size_t s; ///< number of stages
        std::size_t m; ///< number of micro stages
        value_t eta;   ///< micro step \f$\eta\f$
    };

    /**
     * @brief test if a stage policy fixes the number of stages
     *
     * @tparam stage_policy_t policy of the number of stages
     */
    template <typename stage_policy_t>
    inline constexpr bool is_fixed_stages_v = !std::is_same_v<stage_policy_t, adaptive_stages>;

    /**
     * @brief test if a stage policy fixes \f$s\f$, \f$m\f$ and \f$\eta\f$ of a multirate method
     *
     * @tparam stage_policy_t policy of the number of stages
     */
    template <typename stage_policy_t>
    inline constexpr bool is_fixed_multirate_v = false;

    template <typename value_t>
    inline constexpr bool is_fixed_multirate_v<fixed_multirate<value_t>> = true;

} // namespace ponio::runge_kutta::stabilized
