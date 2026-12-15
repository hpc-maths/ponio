// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>
#include <string>
#include <valarray>
#include <vector>

#include "reference_driver.hpp"

/**
 * @brief Test cases of the reference data that only need the standard library.
 *
 * Every problem is autonomous. Each case gives its operators as plain functions `op( u, du )`; the generators
 * wrap them into counting callables with the signature ponio expects.
 */
namespace ponio_reference::cases
{
    /**
     * @brief \f$\dot u = -\lambda u\f$, scalar, \f$\lambda = 50\f$, \f$u(0) = 1\f$, \f$t \in [0, 1]\f$
     */
    struct lin
    {
        using state_t = double;

        static constexpr double lambda = 50.;
        static constexpr double t0     = 0.;
        static constexpr double t_end  = 1.;

        static state_t
        initial_state()
        {
            return 1.;
        }

        static void
        diffusion( state_t const& u, state_t& du )
        {
            // F_D(u) = -\lambda u
            du = -lambda * u;
        }

        static reference_case
        description()
        {
            return { "lin",
                "du/dt = -lambda u with lambda = 50, u(0) = 1",
                "double",
                t0,
                t_end,
                14,
                []() -> fine_solution
                {
                    // u(t_{end}) = e^{-\lambda (t_{end} - t_0)}
                    return fine_solution{ { std::exp( -lambda * ( t_end - t0 ) ) }, 0., "exact solution exp(-lambda t)" };
                } };
        }
    };

    /**
     * @brief heat equation on \f$(0, 1)\f$, centered finite differences on \f$N = 64\f$ interior nodes,
     * homogeneous Dirichlet conditions, \f$u_0 = \sin(\pi x)\f$
     *
     * The initial state is an eigenvector of the discrete Laplacian, so the semi-discrete solution is
     * \f$e^{\lambda_1 t}\sin(\pi x_i)\f$ with \f$\lambda_1 = -\frac{4}{\Delta x^2}\sin^2\frac{\pi\Delta x}{2}\f$.
     */
    struct heat1d
    {
        using state_t = std::valarray<double>;

        static constexpr std::size_t N = 64;
        static constexpr double dx     = 1. / static_cast<double>( N + 1 );
        static constexpr double t0     = 0.;
        static constexpr double t_end  = 0.1;

        /**
         * @brief interior node \f$x_i = (i + 1)\Delta x\f$
         */
        static double
        x( std::size_t i )
        {
            return static_cast<double>( i + 1 ) * dx;
        }

        static state_t
        initial_state()
        {
            state_t u( N );

            // for i=0, ..., N-1
            for ( std::size_t i = 0; i < N; ++i )
            {
                // u_0(x_i) = \sin(\pi x_i)
                u[i] = std::sin( std::numbers::pi * x( i ) );
            }

            return u;
        }

        static void
        diffusion( state_t const& u, state_t& du )
        {
            double const one_over_dx2 = 1. / ( dx * dx );

            // F_D(u)_i = ( u_{i-1} - 2 u_i + u_{i+1} ) / \Delta x^2
            // with u_{-1} = u_N = 0 (homogeneous Dirichlet)
            du[0] = one_over_dx2 * ( -2. * u[0] + u[1] );

            // for i=1, ..., N-2
            for ( std::size_t i = 1; i < N - 1; ++i )
            {
                du[i] = one_over_dx2 * ( u[i - 1] - 2. * u[i] + u[i + 1] );
            }

            du[N - 1] = one_over_dx2 * ( u[N - 2] - 2. * u[N - 1] );
        }

        /**
         * @brief Gershgorin bound \f$\rho = 4/\Delta x^2\f$ of the spectral radius of the discrete Laplacian
         */
        static constexpr double
        spectral_radius()
        {
            return 4. / ( dx * dx );
        }

        static reference_case
        description()
        {
            return { "heat1d",
                "heat equation on (0,1), 64 interior nodes, centered finite differences, homogeneous Dirichlet, u0 = sin(pi x)",
                "std::valarray<double>",
                t0,
                t_end,
                6,
                []() -> fine_solution
                {
                    // u(t_{end})_i = e^{\lambda_1 (t_{end} - t_0)} \sin(\pi x_i)
                    // with
                    // \lambda_1 = -\frac{4}{\Delta x^2} \sin^2\frac{\pi \Delta x}{2}
                    double const s        = std::sin( std::numbers::pi * dx / 2. );
                    double const lambda_1 = -4. / ( dx * dx ) * s * s;

                    auto u = to_vector( initial_state() );

                    // for i=0, ..., N-1
                    for ( auto& u_i : u )
                    {
                        u_i *= std::exp( lambda_1 * ( t_end - t0 ) );
                    }

                    return fine_solution{ u, 0., "exact solution of the semi-discrete problem" };
                } };
        }
    };

    /**
     * @brief advection-diffusion on the periodic interval \f$[0, 1)\f$, \f$N = 64\f$ cells
     *
     * \f$\partial_t u + a\partial_x u = \nu\partial_{xx}u\f$ with \f$a = 1\f$, \f$\nu = 0.1\f$, centered diffusion,
     * first order upwind advection, \f$u_0 = 1 + \sin(2\pi x) + \frac12\cos(4\pi x)\f$.
     */
    struct advdiff_da
    {
        using state_t = std::valarray<double>;

        static constexpr std::size_t N = 64;
        static constexpr double dx     = 1. / static_cast<double>( N );
        static constexpr double nu     = 0.1;
        static constexpr double a      = 1.;
        static constexpr double t0     = 0.;
        static constexpr double t_end  = 0.5;

        static state_t
        initial_state()
        {
            state_t u( N );

            // for i=0, ..., N-1
            for ( std::size_t i = 0; i < N; ++i )
            {
                double const x_i = static_cast<double>( i ) * dx;

                // u_0(x_i) = 1 + \sin(2\pi x_i) + \frac{1}{2} \cos(4\pi x_i)
                u[i] = 1. + std::sin( 2. * std::numbers::pi * x_i ) + 0.5 * std::cos( 4. * std::numbers::pi * x_i );
            }

            return u;
        }

        static void
        diffusion( state_t const& u, state_t& du )
        {
            double const nu_over_dx2 = nu / ( dx * dx );

            // for i=0, ..., N-1
            for ( std::size_t i = 0; i < N; ++i )
            {
                std::size_t const im1 = ( i + N - 1 ) % N;
                std::size_t const ip1 = ( i + 1 ) % N;

                // F_D(u)_i = \nu ( u_{i-1} - 2 u_i + u_{i+1} ) / \Delta x^2
                // with u_{-1} = u_{N-1} and u_N = u_0 (periodic)
                du[i] = nu_over_dx2 * ( u[im1] - 2. * u[i] + u[ip1] );
            }
        }

        static void
        advection( state_t const& u, state_t& du )
        {
            static_assert( a > 0., "the upwind scheme below is written for a > 0" );

            double const a_over_dx = a / dx;

            // for i=0, ..., N-1
            for ( std::size_t i = 0; i < N; ++i )
            {
                std::size_t const im1 = ( i + N - 1 ) % N;

                // F_A(u)_i = -a ( u_i - u_{i-1} ) / \Delta x
                // with u_{-1} = u_{N-1} (periodic)
                du[i] = -a_over_dx * ( u[i] - u[im1] );
            }
        }

        static void
        rhs( state_t const& u, state_t& du )
        {
            state_t f_tmp( N );

            // F(u) = F_D(u) + F_A(u)
            diffusion( u, du );
            advection( u, f_tmp );
            du += f_tmp;
        }

        /**
         * @brief Gershgorin bound \f$\rho = 4\nu/\Delta x^2\f$ of the spectral radius of the diffusion
         */
        static constexpr double
        spectral_radius()
        {
            return 4. * nu / ( dx * dx );
        }

        static reference_case
        description()
        {
            return { "advdiff_da",
                "du/dt + a du/dx = nu d2u/dx2 on periodic [0,1), 64 cells, a = 1, nu = 0.1, upwind advection, u0 = 1 + sin(2 pi x) + "
                "cos(4 pi x)/2",
                "std::valarray<double>",
                t0,
                t_end,
                5,
                []() -> fine_solution
                {
                    return rk_44_fine_solution( rhs, initial_state(), t0, t_end, 20000 );
                } };
        }
    };

    /**
     * @brief heat equation of the examples of PR #109 on a locally refined mesh, split into fast and slow parts
     *
     * \f$\partial_t u = \nu\partial_{xx}u\f$ on \f$(-5, 5)\f$ (domain of `heat_single_rate.cpp`), \f$\nu = 1\f$,
     * \f$t \in [10^{-2}, 0.2]\f$ (time window of `heat_multirate.cpp`), initial state the fundamental solution at \f$t = 10^{-2}\f$.
     * With the window \f$[10^{-3}, 0.5]\f$ of `heat_single_rate.cpp`, the initial spike is barely resolved and the weakly damped
     * stiff modes it excites leave an error of order one at the reference step. Finite volumes: 80 coarse cells of width \f$h_c = 0.05\f$
     * on each side of \f$(-1, 1)\f$, which holds 160 fine cells of width \f$h_f = h_c / 4\f$; two-point fluxes \f$\nu(u_L - u_R)/d\f$ with
     * \f$d\f$ the distance between the centers; zero flux at both ends. As in `heat_multirate.cpp`, the fast operator holds the fluxes
     * through the faces that touch a fine cell and the slow operator the fluxes between coarse cells; \f$\rho_F = 4\nu/h_f^2\f$ and
     * \f$\rho_S = 4\nu/h_c^2\f$.
     */
    struct heat_multirate
    {
        using state_t = std::valarray<double>;

        // cells of the mesh:
        // | index i                                    | interval | width $h_i$ |
        // |--------------------------------------------|----------|-------------|
        // | 0, ..., n_coarse_side-1                    | (-5, -1) | $h_c$       |
        // | n_coarse_side, ..., n_coarse_side+n_fine-1 | (-1, 1)  | $h_f$       |
        // | n_coarse_side+n_fine, ..., N-1             | (1, 5)   | $h_c$       |

        static constexpr double nu                   = 1.;
        static constexpr std::size_t n_coarse_side   = 80;
        static constexpr std::size_t n_fine          = 160;
        static constexpr std::size_t N               = 2 * n_coarse_side + n_fine;
        static constexpr double h_c                  = 0.05;
        static constexpr double h_f                  = 0.0125;
        static constexpr double t0                   = 1e-2;
        static constexpr double t_end                = 0.2;
        static constexpr std::size_t n_steps_default = 20;

        static bool
        is_fine( std::size_t i )
        {
            return i >= n_coarse_side && i < n_coarse_side + n_fine;
        }

        /**
         * @brief width \f$h_i\f$ of the cell \f$i\f$
         */
        static double
        h( std::size_t i )
        {
            return is_fine( i ) ? h_f : h_c;
        }

        /**
         * @brief center \f$x_i\f$ of the cell \f$i\f$
         */
        static double
        x( std::size_t i )
        {
            if ( i < n_coarse_side )
            {
                return -5. + ( static_cast<double>( i ) + 0.5 ) * h_c;
            }
            if ( is_fine( i ) )
            {
                return -1. + ( static_cast<double>( i - n_coarse_side ) + 0.5 ) * h_f;
            }
            return 1. + ( static_cast<double>( i - n_coarse_side - n_fine ) + 0.5 ) * h_c;
        }

        static state_t
        initial_state()
        {
            state_t u( N );

            // for i=0, ..., N-1
            for ( std::size_t i = 0; i < N; ++i )
            {
                double const x_i = x( i );

                // u_0(x_i) = \frac{1}{2\sqrt{\pi \nu t_0}} e^{-x_i^2 / (4 \nu t_0)}
                u[i] = 1. / ( 2. * std::sqrt( std::numbers::pi * nu * t0 ) ) * std::exp( -x_i * x_i / ( 4. * nu * t0 ) );
            }

            return u;
        }

        /**
         * @brief fluxes through the faces of one part of the split: the faces that touch a fine cell (fast part) or the other
         * faces (slow part)
         *
         * @tparam is_fast_part true for the fast part, false for the slow part
         */
        template <bool is_fast_part>
        static void
        diffusion_part( state_t const& u, state_t& du )
        {
            du = 0.;

            // for each face x_{i+1/2}, i=0, ..., N-2
            for ( std::size_t i = 0; i + 1 < N; ++i )
            {
                bool const is_fast_face = is_fine( i ) || is_fine( i + 1 );
                if ( is_fast_face != is_fast_part )
                {
                    continue;
                }

                // F_{i+1/2} = \nu ( u_i - u_{i+1} ) / d_{i+1/2}
                // with
                // d_{i+1/2} = ( h_i + h_{i+1} ) / 2
                double const d_iph = 0.5 * ( h( i ) + h( i + 1 ) );
                double const F_iph = nu / d_iph * ( u[i] - u[i + 1] );

                // the flux leaves the cell i and enters the cell i+1
                du[i] -= F_iph / h( i );
                du[i + 1] += F_iph / h( i + 1 );
            }
        }

        static void
        fast( state_t const& u, state_t& du )
        {
            diffusion_part<true>( u, du );
        }

        static void
        slow( state_t const& u, state_t& du )
        {
            diffusion_part<false>( u, du );
        }

        static void
        rhs( state_t const& u, state_t& du )
        {
            state_t f_tmp( N );

            // F(u) = F_F(u) + F_S(u)
            fast( u, du );
            slow( u, f_tmp );
            du += f_tmp;
        }

        /**
         * @brief \f$\rho_F = 4\nu/h_f^2\f$
         */
        static constexpr double
        rho_fast()
        {
            return 4. * nu / ( h_f * h_f );
        }

        /**
         * @brief \f$\rho_S = 4\nu/h_c^2\f$
         */
        static constexpr double
        rho_slow()
        {
            return 4. * nu / ( h_c * h_c );
        }

        static reference_case
        description()
        {
            return { "heat_multirate",
                "heat equation on (-5,5), nu = 1, from the fundamental solution at t = 1e-2 to t = 0.2; finite volumes refined by 4 in "
                "(-1,1) (80 + 160 + 80 cells), zero flux at the ends; fast part = faces touching a fine cell (PR #109 examples)",
                "std::valarray<double>",
                t0,
                t_end,
                5,
                []() -> fine_solution
                {
                    return rk_44_fine_solution( rhs, initial_state(), t0, t_end, 20000 );
                } };
        }
    };

} // namespace ponio_reference::cases
