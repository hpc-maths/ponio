// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <cmath>
#include <concepts>
#include <cstddef>
#include <iterator>
#include <stdexcept>
#include <utility>

#include "../detail.hpp"
#include "../linear_algebra.hpp"
#include "../ponio_config.hpp"

namespace ponio::runge_kutta::nonlinear_solver
{
    /**
     * @brief Solve a nonlinear system with Newton's method.
     *
     * The Jacobian is evaluated at every nonlinear iteration. The supplied
     * linear solver is therefore responsible for factorizing the current
     * Jacobian and solving the associated correction system.
     *
     * Convergence is tested on the \f$L_2\f$ norm of the residual, see ponio::detail::norm.
     *
     * @param f        nonlinear residual
     * @param df       Jacobian of the nonlinear residual
     * @param x0       initial guess
     * @param solver   linear solver, called as `solver( df( x ), -f( x ) )`
     * @param tol      nonlinear tolerance
     * @param max_iter maximum number of nonlinear iterations
     *
     * @return last Newton iterate
     */
    template <typename value_t, typename state_t, typename func_t, typename jacobian_t, typename solver_t>
    state_t
    newton( func_t&& f,
        jacobian_t&& df,
        state_t const& x0,
        solver_t&& solver,
        value_t tol          = ponio::default_config::newton_tolerance,
        std::size_t max_iter = ponio::default_config::newton_max_iterations )
    {
        state_t x_k      = x0;
        value_t f_x_norm = ::ponio::detail::norm( std::forward<func_t>( f )( x_k ) );
        std::size_t k    = 0;

        // for k=0, ..., max_iter-1, until \|f( x_k )\|_2 <= tol
        while ( k < max_iter && f_x_norm > tol )
        {
            // \delta x = -df( x_k )^{-1} f( x_k )
            auto delta_x = std::forward<solver_t>( solver )( std::forward<jacobian_t>( df )( x_k ), -std::forward<func_t>( f )( x_k ) );

            // x_{k+1} = x_k + \delta x
            x_k      = x_k + delta_x;
            f_x_norm = ::ponio::detail::norm( std::forward<func_t>( f )( x_k ) );

            k += 1;
        }

        return x_k;
    }

    /**
     * @brief Solve a PIROCK implicit stage with a simplified Newton iteration.
     *
     * The factorization is prepared by the caller, and @p solve applies it.
     * The first corrections reuse the current factorization; after
     * @p refresh_after corrections, @p refresh_factorization is called at the
     * current iterate before every solve. Convergence is tested on the mean
     * absolute norm of the correction (see ponio::detail::mean_abs_norm).
     *
     * The residual is not evaluated at the returned iterate: the last call to
     * @p f is made at the iterate before the last correction.
     *
     * @param f                     nonlinear residual
     * @param x0                    initial guess
     * @param solve                 function that returns the solution \f$x\f$ of \f$Mx = b\f$ for a right-hand side
     *                              \f$b\f$, where \f$M\f$ is the current factorized matrix
     * @param refresh_factorization function, called with the current iterate, that rebuilds and factorizes the matrix
     *                              used by @p solve
     * @param tol                   nonlinear tolerance
     * @param max_iter              maximum number of nonlinear iterations
     * @param refresh_after         number of corrections performed before refreshing the factorization
     *
     * @return last simplified-Newton iterate
     *
     * @throw std::runtime_error if the residual or a correction is not finite
     */
    template <typename value_t, typename state_t, typename func_t, typename solve_t, typename refresh_t>
        requires std::invocable<solve_t&, state_t const&> && std::invocable<refresh_t&, state_t const&>
    state_t
    pirock_newton( func_t&& f,
        state_t const& x0,
        solve_t&& solve,
        refresh_t&& refresh_factorization,
        value_t tol               = ponio::default_config::newton_tolerance,
        std::size_t max_iter      = ponio::default_config::newton_max_iterations,
        std::size_t refresh_after = 5 )
    {
        state_t x_k = x0;
        state_t f_x = f( x_k );
        state_t rhs;
        state_t delta_x;

        // number of degrees of freedom N of the mean absolute norm \|x\|_1 / N
        value_t const n_dof = [&]() -> value_t
        {
            if constexpr ( requires {
                               std::begin( x0 );
                               std::end( x0 );
                           } )
            {
                return static_cast<value_t>( std::distance( std::begin( x0 ), std::end( x0 ) ) );
            }
            else if constexpr ( requires { x0.size(); } )
            {
                return static_cast<value_t>( x0.size() );
            }
            else
            {
                return static_cast<value_t>( 1. );
            }
        }();

        // the norm of the residual only guards against non-finite values; convergence is tested on \delta x
        value_t f_x_norm = static_cast<value_t>( ::ponio::detail::mean_abs_norm( f_x, n_dof ) );
        if ( !std::isfinite( static_cast<double>( f_x_norm ) ) )
        {
            throw std::runtime_error( "PIROCK Newton initial residual is non-finite." );
        }

        std::size_t k  = 0;
        bool necessary = true;

        // for k=0, ..., max_iter-1, until \|\delta x\|_1 / N <= tol
        while ( necessary )
        {
            // from the correction k = refresh_after on, M is rebuilt and factorized at x_k
            if ( k >= refresh_after )
            {
                refresh_factorization( x_k );
            }

            // \delta x = -M^{-1} f( x_k )
            rhs     = -f_x;
            delta_x = solve( rhs );

            value_t const delta_x_norm = static_cast<value_t>( ::ponio::detail::mean_abs_norm( delta_x, n_dof ) );
            if ( !std::isfinite( static_cast<double>( delta_x_norm ) ) )
            {
                throw std::runtime_error( "PIROCK Newton correction is non-finite." );
            }

            // x_{k+1} = x_k + \delta x
            x_k += delta_x;
            ++k;

            necessary = delta_x_norm > tol && k < max_iter;

            // Reevaluate the residual only when another correction is needed.
            if ( necessary )
            {
                f_x      = f( x_k );
                f_x_norm = static_cast<value_t>( ::ponio::detail::mean_abs_norm( f_x, n_dof ) );

                if ( !std::isfinite( static_cast<double>( f_x_norm ) ) )
                {
                    throw std::runtime_error( "PIROCK Newton residual became non-finite." );
                }
            }
        }

        return x_k;
    }

    /**
     * @brief Solve a PIROCK implicit stage with a simplified Newton iteration, with the factorization held by the
     * linear algebra backend.
     *
     * Same algorithm as the overload taking a `solve` function, where the
     * solve is `ponio::linear_algebra::linear_algebra<matrix_t>::solve_factorized`.
     * The caller factorizes the stage matrix with
     * `ponio::linear_algebra::linear_algebra<matrix_t>::factorize` before the
     * call, and @p refresh_factorization does it again.
     *
     * @tparam matrix_t type of the stage matrix, whose linear algebra backend provides `solve_factorized`
     * @param f                     nonlinear residual
     * @param x0                    initial guess
     * @param refresh_factorization callback that rebuilds and factorizes the stage matrix
     * @param tol                   nonlinear tolerance
     * @param max_iter              maximum number of nonlinear iterations
     * @param refresh_after         number of corrections performed before refreshing the factorization
     *
     * @return last simplified-Newton iterate
     */
    template <typename value_t, typename state_t, typename matrix_t, typename func_t, typename refresh_t>
        requires std::invocable<refresh_t&, state_t const&>
    state_t
    pirock_newton( func_t&& f,
        state_t const& x0,
        refresh_t&& refresh_factorization,
        value_t tol               = ponio::default_config::newton_tolerance,
        std::size_t max_iter      = ponio::default_config::newton_max_iterations,
        std::size_t refresh_after = 5 )
    {
        auto solve = []( state_t const& rhs ) -> state_t
        {
            return ::ponio::linear_algebra::linear_algebra<matrix_t>::solve_factorized( rhs );
        };

        return pirock_newton<value_t, state_t>( std::forward<func_t>( f ),
            x0,
            solve,
            std::forward<refresh_t>( refresh_factorization ),
            tol,
            max_iter,
            refresh_after );
    }

    /**
     * @brief Solve a nonlinear system with the chord method (modified Newton).
     *
     * The Jacobian/factorization is frozen by the caller before entering this
     * routine. Each nonlinear iteration therefore reuses the same factorization
     * through @p solve and only reevaluates the nonlinear residual.
     *
     * Unlike pirock_newton(), convergence is tested on the \f$L_2\f$ norm of
     * the nonlinear residual (see ponio::detail::norm) and no refresh policy is
     * applied.
     *
     * @param f        nonlinear residual
     * @param x0       initial guess
     * @param solve    function that returns the solution \f$x\f$ of \f$Mx = b\f$ for a right-hand side \f$b\f$, where
     *                 \f$M\f$ is the frozen factorized matrix
     * @param tol      nonlinear tolerance
     * @param max_iter maximum number of nonlinear iterations
     *
     * @return last chord-method iterate
     */
    template <typename value_t, typename state_t, typename func_t, typename solve_t>
        requires std::invocable<solve_t&, state_t const&>
    state_t
    chord_method( func_t&& f,
        state_t const& x0,
        solve_t&& solve,
        value_t tol          = ponio::default_config::newton_tolerance,
        std::size_t max_iter = ponio::default_config::newton_max_iterations )
    {
        state_t x_k = x0;
        state_t f_x = f( x_k );
        state_t rhs;
        state_t delta_x;

        value_t f_x_norm = ::ponio::detail::norm( f_x );
        std::size_t k    = 0;

        // for k=0, ..., max_iter-1, until \|f( x_k )\|_2 <= tol
        while ( k < max_iter && f_x_norm > tol )
        {
            // \delta x = -M^{-1} f( x_k ), with M frozen
            rhs     = -f_x;
            delta_x = solve( rhs );

            // x_{k+1} = x_k + \delta x
            x_k += delta_x;

            f_x      = f( x_k );
            f_x_norm = ::ponio::detail::norm( f_x );

            k += 1;
        }

        return x_k;
    }

    /**
     * @brief Solve a nonlinear system with the chord method (modified Newton), with the factorization held by the
     * linear algebra backend.
     *
     * Same algorithm as the overload taking a `solve` function, where the
     * solve is `ponio::linear_algebra::linear_algebra<matrix_t>::solve_factorized`.
     * The caller factorizes the frozen matrix with
     * `ponio::linear_algebra::linear_algebra<matrix_t>::factorize` before the
     * call. This is the generic modified-Newton path used by DIRK methods when
     * factorize() and solve_factorized() are available.
     *
     * @tparam matrix_t type of the frozen matrix, whose linear algebra backend provides `solve_factorized`
     * @param f        nonlinear residual
     * @param x0       initial guess
     * @param tol      nonlinear tolerance
     * @param max_iter maximum number of nonlinear iterations
     *
     * @return last chord-method iterate
     */
    template <typename value_t, typename state_t, typename matrix_t, typename func_t>
    state_t
    chord_method( func_t&& f,
        state_t const& x0,
        value_t tol          = ponio::default_config::newton_tolerance,
        std::size_t max_iter = ponio::default_config::newton_max_iterations )
    {
        auto solve = []( state_t const& rhs ) -> state_t
        {
            return ::ponio::linear_algebra::linear_algebra<matrix_t>::solve_factorized( rhs );
        };

        return chord_method<value_t, state_t>( std::forward<func_t>( f ), x0, solve, tol, max_iter );
    }

} // namespace ponio::runge_kutta::nonlinear_solver
