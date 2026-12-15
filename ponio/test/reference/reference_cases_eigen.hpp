// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

// same lookup as ponio/eigen_linear_algebra.hpp, so that both find the same Eigen
#if __has_include( <eigen3/Eigen/Dense> )
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Sparse>
#else
#include <Eigen/Dense>
#include <Eigen/Sparse>
#endif

#include "reference_driver.hpp"

/**
 * @brief Test cases of the reference data with a reaction: the state is an `Eigen::VectorXd` and the reaction Jacobian an
 * `Eigen::SparseMatrix<double>`, the only types for which PR #107 provides the matrix path of the implicit stages and
 * Shampine's trick.
 */
namespace ponio_reference::cases
{
    /**
     * @brief Nagumo equation \f$\partial_t u = d\,\partial_{xx}u + k u^2(1 - u)\f$ on \f$[-1, 1]\f$
     *
     * \f$N = 64\f$ nodes, centered finite differences, homogeneous Neumann conditions by mirror nodes (as in `nagumo.cpp`),
     * \f$d = 1\f$, \f$k = 50\f$, \f$t \in [0, 0.2]\f$. The initial state is the travelling front of the continuous problem centered at
     * \f$x_0 = -0.5\f$; its speed is \f$\sqrt{kd/2} = 5\f$.
     */
    struct nagumo_rd
    {
        using state_t  = Eigen::VectorXd;
        using matrix_t = Eigen::SparseMatrix<double>;

        static constexpr Eigen::Index N = 64;
        static constexpr double x_min   = -1.;
        static constexpr double x_max   = 1.;
        static constexpr double dx      = ( x_max - x_min ) / static_cast<double>( N - 1 );
        static constexpr double d       = 1.;
        static constexpr double k       = 50.;
        static constexpr double x0      = -0.5;
        static constexpr double t0      = 0.;
        static constexpr double t_end   = 0.2;

        static state_t
        initial_state()
        {
            // u_0(x_i) = e^{c (x_i - x_0)} / ( 1 + e^{c (x_i - x_0)} )
            // with
            // c = -\sqrt{k / (2d)}
            double const c = -std::sqrt( k / ( 2. * d ) );

            state_t u( N );

            // for i=0, ..., N-1
            for ( Eigen::Index i = 0; i < N; ++i )
            {
                double const x_i = x_min + static_cast<double>( i ) * dx;
                double const e   = std::exp( c * ( x_i - x0 ) );

                u[i] = e / ( 1. + e );
            }

            return u;
        }

        static void
        diffusion( state_t const& u, state_t& du )
        {
            double const d_over_dx2 = d / ( dx * dx );

            // F_D(u)_i = d ( u_{i-1} - 2 u_i + u_{i+1} ) / \Delta x^2
            // with the mirror nodes u_{-1} = u_1 and u_N = u_{N-2} (homogeneous Neumann)
            du[0] = d_over_dx2 * ( -2. * u[0] + 2. * u[1] );

            // for i=1, ..., N-2
            for ( Eigen::Index i = 1; i < N - 1; ++i )
            {
                du[i] = d_over_dx2 * ( u[i - 1] - 2. * u[i] + u[i + 1] );
            }

            du[N - 1] = d_over_dx2 * ( 2. * u[N - 2] - 2. * u[N - 1] );
        }

        static void
        reaction( state_t const& u, state_t& du )
        {
            // for i=0, ..., N-1
            for ( Eigen::Index i = 0; i < N; ++i )
            {
                // F_R(u)_i = k u_i^2 ( 1 - u_i )
                du[i] = k * u[i] * u[i] * ( 1. - u[i] );
            }
        }

        /**
         * @brief analytic Jacobian of the reaction, diagonal (every diagonal entry is stored, even when it vanishes)
         */
        static matrix_t
        reaction_jacobian( state_t const& u )
        {
            std::vector<Eigen::Triplet<double>> entries;
            entries.reserve( static_cast<std::size_t>( N ) );

            // for i=0, ..., N-1
            for ( Eigen::Index i = 0; i < N; ++i )
            {
                // ( J_R )_{i,i} = \partial_{u_i} F_R(u)_i = k ( 2 u_i - 3 u_i^2 )
                entries.emplace_back( i, i, k * ( 2. * u[i] - 3. * u[i] * u[i] ) );
            }

            matrix_t J_R( N, N );
            J_R.setFromTriplets( entries.begin(), entries.end() );

            return J_R;
        }

        static void
        rhs( state_t const& u, state_t& du )
        {
            state_t f_tmp( N );

            // F(u) = F_D(u) + F_R(u)
            diffusion( u, du );
            reaction( u, f_tmp );
            du += f_tmp;
        }

        /**
         * @brief Gershgorin bound \f$\rho = 4d/\Delta x^2\f$ of the spectral radius of the diffusion
         */
        static constexpr double
        spectral_radius()
        {
            return 4. * d / ( dx * dx );
        }

        static reference_case
        description()
        {
            return { "nagumo_rd",
                "Nagumo du/dt = d d2u/dx2 + k u^2 (1-u) on [-1,1], 64 nodes, homogeneous Neumann, d = 1, k = 50, travelling front at x0 = "
                "-0.5",
                "Eigen::VectorXd (reaction Jacobian Eigen::SparseMatrix<double>)",
                t0,
                t_end,
                5,
                []() -> fine_solution
                {
                    return rk_44_fine_solution( rhs, initial_state(), t0, t_end, 10000 );
                } };
        }
    };

    /**
     * @brief Brusselator with advection on the periodic interval \f$[0, 1)\f$, \f$N = 32\f$ cells
     *
     * \f{aligned}{
     *   \partial_t u + c_u\partial_x u &= \nu\partial_{xx}u + \mu\left(A - (B + 1)u + u^2 v\right) \\
     *   \partial_t v + c_v\partial_x v &= \nu\partial_{xx}v + \mu\left(Bu - u^2 v\right)
     * \f}
     * with \f$A = 1.3\f$, \f$B = 1\f$, \f$\mu = 20\f$, \f$\nu = 0.2\f$, \f$c_u = 1\f$, \f$c_v = -0.5\f$, first order upwind
     * advection, \f$t \in [0, 0.5]\f$. The state interleaves the components: \f$(u_0, v_0, u_1, v_1, \dots)\f$.
     */
    struct bruss_rda
    {
        using state_t  = Eigen::VectorXd;
        using matrix_t = Eigen::SparseMatrix<double>;

        // layout of the state y:
        // | index  | mathematic representation |
        // |--------|---------------------------|
        // | 2i     | $u_i$                     |
        // | 2i + 1 | $v_i$                     |

        static constexpr Eigen::Index N = 32;
        static constexpr double dx      = 1. / static_cast<double>( N );
        static constexpr double A       = 1.3;
        static constexpr double B       = 1.;
        static constexpr double mu      = 20.;
        static constexpr double nu      = 0.2;
        static constexpr double c_u     = 1.;
        static constexpr double c_v     = -0.5;
        static constexpr double t0      = 0.;
        static constexpr double t_end   = 0.5;

        static state_t
        initial_state()
        {
            state_t y( 2 * N );

            // for i=0, ..., N-1
            for ( Eigen::Index i = 0; i < N; ++i )
            {
                double const x_i = static_cast<double>( i ) * dx;

                // u_0(x_i) = A + \frac{1}{2} \sin(2\pi x_i)
                // v_0(x_i) = B/A + \frac{1}{2} \cos(2\pi x_i)
                y[2 * i]     = A + 0.5 * std::sin( 2. * std::numbers::pi * x_i );
                y[2 * i + 1] = B / A + 0.5 * std::cos( 2. * std::numbers::pi * x_i );
            }

            return y;
        }

        static void
        reaction( state_t const& y, state_t& dy )
        {
            // for i=0, ..., N-1
            for ( Eigen::Index i = 0; i < N; ++i )
            {
                double const u_i = y[2 * i];
                double const v_i = y[2 * i + 1];

                // F_R(y)_{2i}   = \mu ( A - (B + 1) u_i + u_i^2 v_i )
                // F_R(y)_{2i+1} = \mu ( B u_i - u_i^2 v_i )
                dy[2 * i]     = mu * ( A - ( B + 1. ) * u_i + u_i * u_i * v_i );
                dy[2 * i + 1] = mu * ( B * u_i - u_i * u_i * v_i );
            }
        }

        /**
         * @brief analytic Jacobian of the reaction, 2x2 blocks (every entry of the blocks is stored)
         */
        static matrix_t
        reaction_jacobian( state_t const& y )
        {
            std::vector<Eigen::Triplet<double>> entries;
            entries.reserve( static_cast<std::size_t>( 4 * N ) );

            // for i=0, ..., N-1
            for ( Eigen::Index i = 0; i < N; ++i )
            {
                double const u_i = y[2 * i];
                double const v_i = y[2 * i + 1];

                // block of J_R on the rows and columns 2i, 2i+1:
                // | \mu ( -(B + 1) + 2 u_i v_i ) | \mu u_i^2  |
                // | \mu ( B - 2 u_i v_i )        | -\mu u_i^2 |
                entries.emplace_back( 2 * i, 2 * i, mu * ( -( B + 1. ) + 2. * u_i * v_i ) );
                entries.emplace_back( 2 * i, 2 * i + 1, mu * u_i * u_i );
                entries.emplace_back( 2 * i + 1, 2 * i, mu * ( B - 2. * u_i * v_i ) );
                entries.emplace_back( 2 * i + 1, 2 * i + 1, -mu * u_i * u_i );
            }

            matrix_t J_R( 2 * N, 2 * N );
            J_R.setFromTriplets( entries.begin(), entries.end() );

            return J_R;
        }

        static void
        diffusion( state_t const& y, state_t& dy )
        {
            double const nu_over_dx2 = nu / ( dx * dx );

            // for i=0, ..., N-1
            for ( Eigen::Index i = 0; i < N; ++i )
            {
                Eigen::Index const im1 = ( i + N - 1 ) % N;
                Eigen::Index const ip1 = ( i + 1 ) % N;

                // F_D(y)_{2i}   = \nu ( u_{i-1} - 2 u_i + u_{i+1} ) / \Delta x^2
                // F_D(y)_{2i+1} = \nu ( v_{i-1} - 2 v_i + v_{i+1} ) / \Delta x^2
                // with u_{-1} = u_{N-1}, u_N = u_0, and the same for v (periodic)
                dy[2 * i]     = nu_over_dx2 * ( y[2 * im1] - 2. * y[2 * i] + y[2 * ip1] );
                dy[2 * i + 1] = nu_over_dx2 * ( y[2 * im1 + 1] - 2. * y[2 * i + 1] + y[2 * ip1 + 1] );
            }
        }

        static void
        advection( state_t const& y, state_t& dy )
        {
            static_assert( c_u > 0. && c_v < 0., "the upwind scheme below is written for c_u > 0 and c_v < 0" );

            double const c_u_over_dx = c_u / dx;
            double const c_v_over_dx = c_v / dx;

            // for i=0, ..., N-1
            for ( Eigen::Index i = 0; i < N; ++i )
            {
                Eigen::Index const im1 = ( i + N - 1 ) % N;
                Eigen::Index const ip1 = ( i + 1 ) % N;

                // F_A(y)_{2i}   = -c_u ( u_i - u_{i-1} ) / \Delta x
                // F_A(y)_{2i+1} = -c_v ( v_{i+1} - v_i ) / \Delta x
                // with u_{-1} = u_{N-1} and v_N = v_0 (periodic)
                dy[2 * i]     = -c_u_over_dx * ( y[2 * i] - y[2 * im1] );
                dy[2 * i + 1] = -c_v_over_dx * ( y[2 * ip1 + 1] - y[2 * i + 1] );
            }
        }

        static void
        rhs( state_t const& y, state_t& dy )
        {
            state_t f_tmp( 2 * N );

            // F(y) = F_R(y) + F_D(y) + F_A(y)
            reaction( y, dy );
            diffusion( y, f_tmp );
            dy += f_tmp;
            advection( y, f_tmp );
            dy += f_tmp;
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
            return { "bruss_rda",
                "Brusselator with advection on periodic [0,1), 32 cells, A = 1.3, B = 1, mu = 20, nu = 0.2, c_u = 1, c_v = -0.5, upwind "
                "advection, state (u0, v0, u1, v1, ...)",
                "Eigen::VectorXd (reaction Jacobian Eigen::SparseMatrix<double>)",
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
