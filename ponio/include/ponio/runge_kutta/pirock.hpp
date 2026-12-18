// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

// NOLINTBEGIN(misc-include-cleaner)

#include <cstddef>
#include <type_traits>
#include <utility>

#include "rock.hpp"
#include "stabilized/engine.hpp"
#include "stabilized/pirock.hpp"

// NOLINTEND(misc-include-cleaner)

/**
 * @brief Factories of PIROCK (Abdulle and Vilmart, 2013) on the stabilized engine
 *
 * The variants RD, DA and RDA of PR #107 are one method, `pirock_method`, on the problem seen as a `stabilized_problem`: they only
 * differ by the roles of the operators of the problem, fixed by the factory.
 *
 * | Factories     | Problem                                                       | Operators                        |
 * |---------------|---------------------------------------------------------------|----------------------------------|
 * | `pirock*`     | `make_imex_*_problem( fD, fR, ... )`                          | diffusion and reaction           |
 * | `pirock_DA*`  | `make_problem( fD, fA )`                                      | diffusion and advection          |
 * | `pirock_RDA*` | `make_problem( fR, fD, fA )`                                  | reaction, diffusion, advection   |
 * | any of them   | `stabilized_problem` with fewer operators than the variant    | diffusion alone, for instance    |
 *
 * A `stabilized_problem` (`make_stabilized_problem( diffusion( fD ), ... )`) can be given to any of them, with the operators of the
 * variant or fewer: `pirock()` on a problem made of a diffusion only is PIROCK "diffusion only".
 */
namespace ponio::runge_kutta::pirock
{
    using ::ponio::runge_kutta::stabilized::alpha_fixed;
    using ::ponio::runge_kutta::stabilized::beta_0;

    /**
     * @brief PIROCK method on the stabilized engine
     *
     * @tparam l              number of stages grafted after \f$u^{(s-2)}\f$ (1 or 2)
     * @tparam alpha_beta_t   computer of \f$\alpha\f$ and \f$\beta\f$
     * @tparam eig_computer_t type of computer of the spectral radius of the diffusion
     * @tparam shampine_t     Shampine's trick (`no_shampine_trick` without it)
     * @tparam is_embedded    define if method is used as adaptive or constant time step method
     * @tparam value_t        type of coefficients
     * @tparam roles_t        roles of the operators of the problem
     */
    template <std::size_t l,
        typename alpha_beta_t,
        typename eig_computer_t,
        typename shampine_t,
        bool is_embedded,
        typename value_t = double,
        typename roles_t = stabilized::roles::imex>
    using pirock_method = stabilized::stabilized_rk<stabilized::rock2_poly<value_t>,
        stabilized::pirock_finish<l, alpha_beta_t, shampine_t>,
        stabilized::pirock_controller<value_t>,
        is_embedded,
        stabilized::adaptive_stages,
        eig_computer_t,
        stabilized::scaled_rms_max,
        roles_t>;

    namespace detail
    {
        /**
         * @brief builds a PIROCK method with the roles of a variant
         *
         * @param alpha_beta_computer computer of \f$\alpha\f$ and \f$\beta\f$
         * @param eig_computer        computer of the spectral radius of the diffusion
         * @param shampine            Shampine's trick, or `no_shampine_trick`
         */
        template <std::size_t l, bool is_embedded, typename value_t, typename roles_t, typename alpha_beta_computer_t, typename eig_computer_t, typename shampine_t>
        auto
        make_pirock( alpha_beta_computer_t&& alpha_beta_computer, eig_computer_t&& eig_computer, shampine_t&& shampine )
        {
            using poly_t   = stabilized::rock2_poly<value_t>;
            using finish_t = stabilized::pirock_finish<l, std::remove_cvref_t<alpha_beta_computer_t>, std::remove_cvref_t<shampine_t>>;
            using method_t = pirock_method<l, std::remove_cvref_t<alpha_beta_computer_t>, eig_computer_t, std::remove_cvref_t<shampine_t>, is_embedded, value_t, roles_t>;

            return method_t( finish_t::template polynomial<poly_t>(),
                stabilized::adaptive_stages(),
                std::forward<eig_computer_t>( eig_computer ),
                stabilized::pirock_controller<value_t>(),
                stabilized::scaled_rms_max(),
                finish_t( std::forward<alpha_beta_computer_t>( alpha_beta_computer ), std::forward<shampine_t>( shampine ) ) );
        }
    } // namespace detail

    // --- PIROCK REACTION-DIFFUSION --------------------------------------------

    /**
     * @brief helper function to build PIROCK algorithm
     *
     * @tparam l                       Number of augmented stages (l = 1, 2)
     * @tparam is_embedded             Set adaptive time step method (default: false)
     * @tparam value_t                 Type of coefficients
     * @tparam alpha_beta_computer_t   Choice of computing of \f$\alpha\f$ and \f$\beta\f$ parameters
     * @tparam eig_computer_t          Computing of eigenvalues of explicit part (diffusion)
     * @tparam shampine_trick_caller_t Computing of Shampine's trick
     * @param alpha_beta_computer      \f$\alpha\f$ and \f$\beta\f$ computer object
     * @param eig_computer             Eigenvalue computer of explicit part of the problem
     * @param shampine_trick_caller    Shampine's trick computer (`stabilized::no_shampine_trick` for an embedded method without it)
     */
    template <std::size_t l = 1, bool is_embedded = false, typename value_t = double, typename alpha_beta_computer_t, typename eig_computer_t, typename shampine_trick_caller_t>
    auto
    pirock( alpha_beta_computer_t&& alpha_beta_computer, eig_computer_t&& eig_computer, shampine_trick_caller_t&& shampine_trick_caller )
    {
        return detail::make_pirock<l, is_embedded, value_t, stabilized::roles::imex>(
            std::forward<alpha_beta_computer_t>( alpha_beta_computer ),
            std::forward<eig_computer_t>( eig_computer ),
            std::forward<shampine_trick_caller_t>( shampine_trick_caller ) );
    }

    /**
     * @brief helper function to build PIROCK algorithm without Shampine's trick (constant time step)
     *
     * @tparam l                     Number of augmented stages (l = 1, 2)
     * @tparam value_t               Type of coefficients
     * @tparam alpha_beta_computer_t Choice of computing of \f$\alpha\f$ and \f$\beta\f$ parameters
     * @tparam eig_computer_t        Computing of eigenvalues of explicit part (diffusion)
     * @param alpha_beta_computer    \f$\alpha\f$ and \f$\beta\f$ computer object
     * @param eig_computer           Eigenvalue computer of explicit part of the problem
     */
    template <std::size_t l = 1, typename value_t = double, typename alpha_beta_computer_t, typename eig_computer_t>
    auto
    pirock( alpha_beta_computer_t&& alpha_beta_computer, eig_computer_t&& eig_computer )
    {
        return detail::make_pirock<l, false, value_t, stabilized::roles::imex>( std::forward<alpha_beta_computer_t>( alpha_beta_computer ),
            std::forward<eig_computer_t>( eig_computer ),
            stabilized::no_shampine_trick() );
    }

    /**
     * @brief helper function to build PIROCK algorithm with \f$\beta = 0\f$
     *
     * @tparam l              Number of augmented stages (l = 1, 2)
     * @tparam value_t        Type of coefficients
     * @tparam eig_computer_t Computing of eigenvalues of explicit part (diffusion)
     * @param eig_computer    Eigenvalue computer of explicit part of the problem
     */
    template <std::size_t l = 1, typename value_t = double, typename eig_computer_t>
    auto
    pirock( eig_computer_t&& eig_computer )
    {
        return pirock<l, value_t>( beta_0<value_t>(), std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper function to build PIROCK algorithm with \f$\beta = 0\f$ and the power method
     *
     * @tparam l       Number of augmented stages (l = 1, 2)
     * @tparam value_t Type of coefficients
     */
    template <std::size_t l = 1, typename value_t = double>
    auto
    pirock()
    {
        return pirock<l, value_t>( stabilized::detail::power_method() );
    }

    /**
     * @brief helper function to build PIROCK algorithm with \f$\ell = 2\f$ and \f$\alpha = 1\f$
     *
     * @tparam value_t        Type of coefficients
     * @tparam eig_computer_t Computing of eigenvalues of explicit part (diffusion)
     * @param eig_computer    Eigenvalue computer of explicit part of the problem
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    pirock_a1( eig_computer_t&& eig_computer )
    {
        return pirock<2, value_t>( alpha_fixed<value_t>( 1.0 ), std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper function to build PIROCK algorithm with \f$\ell = 2\f$, \f$\alpha = 1\f$ and the power method
     *
     * @tparam value_t Type of coefficients
     */
    template <typename value_t = double>
    auto
    pirock_a1()
    {
        return pirock_a1<value_t>( stabilized::detail::power_method() );
    }

    /**
     * @brief helper function to build PIROCK algorithm with \f$\ell = 1\f$ and \f$\beta = 0\f$
     *
     * @tparam value_t        Type of coefficients
     * @tparam eig_computer_t Computing of eigenvalues of explicit part (diffusion)
     * @param eig_computer    Eigenvalue computer of explicit part of the problem
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    pirock_b0( eig_computer_t&& eig_computer )
    {
        return pirock<1, value_t>( beta_0<value_t>(), std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper function to build PIROCK algorithm with \f$\ell = 1\f$, \f$\beta = 0\f$ and the power method
     *
     * @tparam value_t Type of coefficients
     */
    template <typename value_t = double>
    auto
    pirock_b0()
    {
        return pirock_b0<value_t>( stabilized::detail::power_method() );
    }

    // --- PIROCK DIFFUSION-ADVECTION -------------------------------------------

    /**
     * @brief helper function to build PIROCK diffusion-advection algorithm, the problem is `make_problem( fD, fA )`
     *
     * @tparam l                     Number of augmented stages (l = 1, 2)
     * @tparam is_embedded           Set adaptive time step method (default: false)
     * @tparam value_t               Type of coefficients
     * @tparam alpha_beta_computer_t Choice of computing of \f$\alpha\f$ and \f$\beta\f$ parameters
     * @tparam eig_computer_t        Computing of eigenvalues of diffusion part
     * @param alpha_beta_computer    \f$\alpha\f$ and \f$\beta\f$ computer object
     * @param eig_computer           Eigenvalue computer of diffusion part
     */
    template <std::size_t l = 1, bool is_embedded = false, typename value_t = double, typename alpha_beta_computer_t, typename eig_computer_t>
    auto
    pirock_DA( alpha_beta_computer_t&& alpha_beta_computer, eig_computer_t&& eig_computer )
    {
        return detail::make_pirock<l, is_embedded, value_t, stabilized::roles::da>( std::forward<alpha_beta_computer_t>( alpha_beta_computer ),
            std::forward<eig_computer_t>( eig_computer ),
            stabilized::no_shampine_trick() );
    }

    /**
     * @brief helper function to build PIROCK diffusion-advection algorithm with \f$\beta = 0\f$
     *
     * @tparam l              Number of augmented stages (l = 1, 2)
     * @tparam value_t        Type of coefficients
     * @tparam eig_computer_t Computing of eigenvalues of diffusion part
     * @param eig_computer    Eigenvalue computer of diffusion part
     */
    template <std::size_t l = 1, typename value_t = double, typename eig_computer_t>
    auto
    pirock_DA( eig_computer_t&& eig_computer )
    {
        return pirock_DA<l, false, value_t>( beta_0<value_t>(), std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper function to build PIROCK diffusion-advection algorithm with \f$\beta = 0\f$ and the power method
     *
     * @tparam l       Number of augmented stages (l = 1, 2)
     * @tparam value_t Type of coefficients
     */
    template <std::size_t l = 1, typename value_t = double>
    auto
    pirock_DA()
    {
        return pirock_DA<l, value_t>( stabilized::detail::power_method() );
    }

    /**
     * @brief helper function to build PIROCK diffusion-advection algorithm with \f$\ell = 2\f$ and \f$\alpha = 1\f$
     *
     * @tparam value_t        Type of coefficients
     * @tparam eig_computer_t Computing of eigenvalues of diffusion part
     * @param eig_computer    Eigenvalue computer of diffusion part
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    pirock_DA_a1( eig_computer_t&& eig_computer )
    {
        return pirock_DA<2, false, value_t>( alpha_fixed<value_t>( 1.0 ), std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper function to build PIROCK diffusion-advection algorithm with \f$\ell = 2\f$, \f$\alpha = 1\f$ and the power method
     *
     * @tparam value_t Type of coefficients
     */
    template <typename value_t = double>
    auto
    pirock_DA_a1()
    {
        return pirock_DA_a1<value_t>( stabilized::detail::power_method() );
    }

    /**
     * @brief helper function to build PIROCK diffusion-advection algorithm with \f$\ell = 1\f$ and \f$\beta = 0\f$
     *
     * @tparam value_t        Type of coefficients
     * @tparam eig_computer_t Computing of eigenvalues of diffusion part
     * @param eig_computer    Eigenvalue computer of diffusion part
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    pirock_DA_b0( eig_computer_t&& eig_computer )
    {
        return pirock_DA<1, false, value_t>( beta_0<value_t>(), std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper function to build PIROCK diffusion-advection algorithm with \f$\ell = 1\f$, \f$\beta = 0\f$ and the power method
     *
     * @tparam value_t Type of coefficients
     */
    template <typename value_t = double>
    auto
    pirock_DA_b0()
    {
        return pirock_DA_b0<value_t>( stabilized::detail::power_method() );
    }

    // --- PIROCK REACTION-DIFFUSION-ADVECTION ----------------------------------

    /**
     * @brief helper function to build PIROCK reaction-diffusion-advection algorithm, the problem is `make_problem( fR, fD, fA )`
     *
     * @tparam l                       Number of augmented stages (l = 1, 2)
     * @tparam is_embedded             Set adaptive time step method (default: false)
     * @tparam value_t                 Type of coefficients
     * @tparam alpha_beta_computer_t   Choice of computing of \f$\alpha\f$ and \f$\beta\f$ parameters
     * @tparam eig_computer_t          Computing of eigenvalues of diffusion part
     * @tparam shampine_trick_caller_t Computing of Shampine's trick
     * @param alpha_beta_computer      \f$\alpha\f$ and \f$\beta\f$ computer object
     * @param eig_computer             Eigenvalue computer of diffusion part
     * @param shampine_trick_caller    Shampine's trick computer (`stabilized::no_shampine_trick` for an embedded method without it)
     */
    template <std::size_t l = 1, bool is_embedded = false, typename value_t = double, typename alpha_beta_computer_t, typename eig_computer_t, typename shampine_trick_caller_t>
    auto
    pirock_RDA( alpha_beta_computer_t&& alpha_beta_computer, eig_computer_t&& eig_computer, shampine_trick_caller_t&& shampine_trick_caller )
    {
        return detail::make_pirock<l, is_embedded, value_t, stabilized::roles::rda>(
            std::forward<alpha_beta_computer_t>( alpha_beta_computer ),
            std::forward<eig_computer_t>( eig_computer ),
            std::forward<shampine_trick_caller_t>( shampine_trick_caller ) );
    }

    /**
     * @brief helper function to build PIROCK reaction-diffusion-advection algorithm without Shampine's trick (constant time step)
     *
     * @tparam l                     Number of augmented stages (l = 1, 2)
     * @tparam value_t               Type of coefficients
     * @tparam alpha_beta_computer_t Choice of computing of \f$\alpha\f$ and \f$\beta\f$ parameters
     * @tparam eig_computer_t        Computing of eigenvalues of diffusion part
     * @param alpha_beta_computer    \f$\alpha\f$ and \f$\beta\f$ computer object
     * @param eig_computer           Eigenvalue computer of diffusion part
     */
    template <std::size_t l = 1, typename value_t = double, typename alpha_beta_computer_t, typename eig_computer_t>
    auto
    pirock_RDA( alpha_beta_computer_t&& alpha_beta_computer, eig_computer_t&& eig_computer )
    {
        return detail::make_pirock<l, false, value_t, stabilized::roles::rda>( std::forward<alpha_beta_computer_t>( alpha_beta_computer ),
            std::forward<eig_computer_t>( eig_computer ),
            stabilized::no_shampine_trick() );
    }

    /**
     * @brief helper function to build PIROCK reaction-diffusion-advection algorithm with \f$\beta = 0\f$
     *
     * @tparam l              Number of augmented stages (l = 1, 2)
     * @tparam value_t        Type of coefficients
     * @tparam eig_computer_t Computing of eigenvalues of diffusion part
     * @param eig_computer    Eigenvalue computer of diffusion part
     */
    template <std::size_t l = 1, typename value_t = double, typename eig_computer_t>
    auto
    pirock_RDA( eig_computer_t&& eig_computer )
    {
        return pirock_RDA<l, value_t>( beta_0<value_t>(), std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper function to build PIROCK reaction-diffusion-advection algorithm with \f$\beta = 0\f$ and the power method
     *
     * @tparam l       Number of augmented stages (l = 1, 2)
     * @tparam value_t Type of coefficients
     */
    template <std::size_t l = 1, typename value_t = double>
    auto
    pirock_RDA()
    {
        return pirock_RDA<l, value_t>( stabilized::detail::power_method() );
    }

    /**
     * @brief helper function to build PIROCK reaction-diffusion-advection algorithm with \f$\ell = 2\f$ and \f$\alpha = 1\f$
     *
     * @tparam value_t        Type of coefficients
     * @tparam eig_computer_t Computing of eigenvalues of diffusion part
     * @param eig_computer    Eigenvalue computer of diffusion part
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    pirock_RDA_a1( eig_computer_t&& eig_computer )
    {
        return pirock_RDA<2, value_t>( alpha_fixed<value_t>( 1.0 ), std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper function to build PIROCK reaction-diffusion-advection algorithm with \f$\ell = 2\f$, \f$\alpha = 1\f$ and the
     * power method
     *
     * @tparam value_t Type of coefficients
     */
    template <typename value_t = double>
    auto
    pirock_RDA_a1()
    {
        return pirock_RDA_a1<value_t>( stabilized::detail::power_method() );
    }

    /**
     * @brief helper function to build PIROCK reaction-diffusion-advection algorithm with \f$\ell = 1\f$ and \f$\beta = 0\f$
     *
     * @tparam value_t        Type of coefficients
     * @tparam eig_computer_t Computing of eigenvalues of diffusion part
     * @param eig_computer    Eigenvalue computer of diffusion part
     */
    template <typename value_t = double, typename eig_computer_t>
    auto
    pirock_RDA_b0( eig_computer_t&& eig_computer )
    {
        return pirock_RDA<1, value_t>( beta_0<value_t>(), std::forward<eig_computer_t>( eig_computer ) );
    }

    /**
     * @brief helper function to build PIROCK reaction-diffusion-advection algorithm with \f$\ell = 1\f$, \f$\beta = 0\f$ and the power
     * method
     *
     * @tparam value_t Type of coefficients
     */
    template <typename value_t = double>
    auto
    pirock_RDA_b0()
    {
        return pirock_RDA_b0<value_t>( stabilized::detail::power_method() );
    }

} // namespace ponio::runge_kutta::pirock
