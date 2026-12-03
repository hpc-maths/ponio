// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <cmath>
#include <cstddef>

#include <doctest/doctest.h>

#include <ponio/linear_algebra.hpp>
#include <ponio/runge_kutta.hpp>

#ifdef PONIO_TESTS_WITH_EIGEN
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <ponio/eigen_linear_algebra.hpp>
#include <ponio/observer.hpp>
#include <ponio/problem.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>
#endif

// Every nonlinear solver must converge in fewer than this number of iterations on the test problems
static constexpr std::size_t newton_test_max_iterations = 10;

TEST_CASE( "nonlinear_solver::scalar" )
{
    namespace nl           = ponio::runge_kutta::nonlinear_solver;
    using linear_algebra_t = ponio::linear_algebra::linear_algebra<double>;

    // f(x) = x^2 - 2, whose positive root is \sqrt{2}
    double const root = std::sqrt( 2. );
    double const tol  = ponio::default_config::newton_tolerance;

    std::size_t n_eval = 0;
    auto f             = [&]( double x ) -> double
    {
        ++n_eval;
        return x * x - 2.;
    };
    auto df = []( double x ) -> double
    {
        return 2. * x;
    };

    std::size_t n_solve = 0;
    double frozen_df    = 0.;
    auto solve          = [&]( double rhs ) -> double
    {
        ++n_solve;
        return linear_algebra_t::solver( frozen_df, rhs );
    };
    std::size_t n_refresh = 0;
    auto refresh          = [&]( double x )
    {
        ++n_refresh;
        frozen_df = df( x );
    };

    double const x0 = 1.5;

    SUBCASE( "newton" )
    {
        auto counted_solver = [&]( double m, double rhs ) -> double
        {
            ++n_solve;
            return linear_algebra_t::solver( m, rhs );
        };

        double const x = nl::newton<double>( f, df, x0, counted_solver );

        INFO( "Newton iterations: ", n_solve );
        CHECK( std::abs( f( x ) ) <= tol );
        CHECK( x == doctest::Approx( root ).epsilon( 1e-10 ) );
        CHECK( n_solve < newton_test_max_iterations );
    }

    SUBCASE( "pirock_newton" )
    {
        frozen_df      = df( x0 );
        double const x = nl::pirock_newton<double>( f, x0, solve, refresh );

        INFO( "simplified Newton corrections: ", n_solve, ", refreshes: ", n_refresh );
        CHECK( x == doctest::Approx( root ).epsilon( 1e-10 ) );
        CHECK( n_solve < newton_test_max_iterations );
        // the factorization is refreshed before every correction after the fifth one
        CHECK( n_refresh == ( n_solve > 5 ? n_solve - 5 : 0 ) );
        // the residual is not evaluated at the returned iterate
        CHECK( n_eval == n_solve );
    }

    SUBCASE( "pirock_newton refreshes a poor factorization" )
    {
        // with the derivative frozen at 1, the chord method would need about 25 corrections
        frozen_df      = df( 1. );
        double const x = nl::pirock_newton<double>( f, 1., solve, refresh );

        INFO( "simplified Newton corrections: ", n_solve, ", refreshes: ", n_refresh );
        CHECK( x == doctest::Approx( root ).epsilon( 1e-10 ) );
        CHECK( n_solve < newton_test_max_iterations );
        CHECK( n_refresh == n_solve - 5 );
    }

    SUBCASE( "chord_method" )
    {
        frozen_df      = df( x0 );
        double const x = nl::chord_method<double>( f, x0, solve );

        INFO( "chord iterations: ", n_solve );
        CHECK( std::abs( f( x ) ) <= tol );
        CHECK( x == doctest::Approx( root ).epsilon( 1e-10 ) );
        CHECK( n_solve < newton_test_max_iterations );
    }
}

#ifdef PONIO_TESTS_WITH_EIGEN

// The factorization of `linear_algebra<Eigen::SparseMatrix<double>>` is shared by the whole process, and the sparsity
// pattern is analyzed only once: every test that factorizes a sparse matrix through this backend uses a full 2x2
// pattern.

namespace newton_test
{
    // F(x) = ( x_0^2 + x_1^2 - 4, x_0 x_1 - 1 ), whose root with x_0 > x_1 > 0 is
    // ( ( \sqrt{6} + \sqrt{2} ) / 2, ( \sqrt{6} - \sqrt{2} ) / 2 )
    template <typename vector_t>
    vector_t
    F( vector_t const& x )
    {
        vector_t y( 2 );
        y[0] = x[0] * x[0] + x[1] * x[1] - 4.;
        y[1] = x[0] * x[1] - 1.;
        return y;
    }

    inline Eigen::Matrix2d
    dense_jacobian( Eigen::Vector2d const& x )
    {
        Eigen::Matrix2d jac;
        jac << 2. * x[0], 2. * x[1], x[1], x[0];
        return jac;
    }

    inline Eigen::SparseMatrix<double>
    sparse_jacobian( Eigen::VectorXd const& x )
    {
        std::vector<Eigen::Triplet<double>> const triplets = {
            {0,  0, 2. * x[0]},
            { 0, 1, 2. * x[1]},
            { 1, 0, x[1]     },
            { 1, 1, x[0]     }
        };
        Eigen::SparseMatrix<double> jac( 2, 2 );
        jac.setFromTriplets( triplets.begin(), triplets.end() );
        jac.makeCompressed();
        return jac;
    }

    template <typename vector_t>
    void
    check_root( vector_t const& x )
    {
        // the solvers stop on a residual or a correction of 1e-10
        CHECK( x[0] == doctest::Approx( 0.5 * ( std::sqrt( 6. ) + std::sqrt( 2. ) ) ).epsilon( 1e-10 ) );
        CHECK( x[1] == doctest::Approx( 0.5 * ( std::sqrt( 6. ) - std::sqrt( 2. ) ) ).epsilon( 1e-10 ) );
    }
} // namespace newton_test

TEST_CASE( "nonlinear_solver::eigen_dense" )
{
    namespace nl   = ponio::runge_kutta::nonlinear_solver;
    using vector_t = Eigen::Vector2d;

    std::size_t n_eval = 0;
    auto f             = [&]( vector_t const& x ) -> vector_t
    {
        ++n_eval;
        return newton_test::F( x );
    };

    std::size_t n_solve = 0;
    Eigen::PartialPivLU<Eigen::Matrix2d> lu;
    auto solve = [&]( vector_t const& rhs ) -> vector_t
    {
        ++n_solve;
        return lu.solve( rhs );
    };
    std::size_t n_refresh = 0;
    auto refresh          = [&]( vector_t const& x )
    {
        ++n_refresh;
        lu.compute( newton_test::dense_jacobian( x ) );
    };

    vector_t const x0 = { 2., 0.5 };

    SUBCASE( "newton" )
    {
        auto counted_solver = [&]( Eigen::Matrix2d const& m, vector_t const& rhs ) -> vector_t
        {
            ++n_solve;
            return ponio::linear_algebra::linear_algebra<Eigen::Matrix2d>::solver( m, rhs );
        };

        vector_t const x = nl::newton<double>( f, newton_test::dense_jacobian, x0, counted_solver );

        INFO( "Newton iterations: ", n_solve );
        newton_test::check_root( x );
        CHECK( n_solve < newton_test_max_iterations );
    }

    SUBCASE( "pirock_newton" )
    {
        lu.compute( newton_test::dense_jacobian( x0 ) );
        vector_t const x = nl::pirock_newton<double>( f, x0, solve, refresh );

        INFO( "simplified Newton corrections: ", n_solve, ", refreshes: ", n_refresh );
        newton_test::check_root( x );
        CHECK( n_solve < newton_test_max_iterations );
        CHECK( n_refresh == ( n_solve > 5 ? n_solve - 5 : 0 ) );
    }

    SUBCASE( "chord_method" )
    {
        lu.compute( newton_test::dense_jacobian( x0 ) );
        vector_t const x = nl::chord_method<double>( f, x0, solve );

        INFO( "chord iterations: ", n_solve );
        newton_test::check_root( x );
        CHECK( n_solve < newton_test_max_iterations );
    }
}

TEST_CASE( "nonlinear_solver::eigen_sparse_backend" )
{
    namespace nl           = ponio::runge_kutta::nonlinear_solver;
    using vector_t         = Eigen::VectorXd;
    using matrix_t         = Eigen::SparseMatrix<double>;
    using linear_algebra_t = ponio::linear_algebra::linear_algebra<matrix_t>;

    std::size_t n_eval = 0;
    auto f             = [&]( vector_t const& x ) -> vector_t
    {
        ++n_eval;
        return newton_test::F( x );
    };
    std::size_t n_refresh = 0;
    auto refresh          = [&]( vector_t const& x )
    {
        ++n_refresh;
        linear_algebra_t::factorize( newton_test::sparse_jacobian( x ) );
    };

    vector_t x0( 2 );
    x0 << 2., 0.5;

    SUBCASE( "newton" )
    {
        vector_t const x = nl::newton<double>( f, newton_test::sparse_jacobian, x0, linear_algebra_t::solver );

        // two evaluations of the residual per iteration, and one for the initial guess
        INFO( "Newton iterations: ", ( n_eval - 1 ) / 2 );
        newton_test::check_root( x );
        CHECK( ( n_eval - 1 ) / 2 < newton_test_max_iterations );
    }

    SUBCASE( "pirock_newton" )
    {
        linear_algebra_t::factorize( newton_test::sparse_jacobian( x0 ) );
        vector_t const x = nl::pirock_newton<double, vector_t, matrix_t>( f, x0, refresh );

        // one evaluation of the residual per correction, the last one excepted, and one for the initial guess
        INFO( "simplified Newton corrections: ", n_eval, ", refreshes: ", n_refresh );
        newton_test::check_root( x );
        CHECK( n_eval < newton_test_max_iterations );
        CHECK( n_refresh == ( n_eval > 5 ? n_eval - 5 : 0 ) );
    }

    SUBCASE( "chord_method" )
    {
        linear_algebra_t::factorize( newton_test::sparse_jacobian( x0 ) );
        vector_t const x = nl::chord_method<double, vector_t, matrix_t>( f, x0 );

        // one evaluation of the residual per iteration, and one for the initial guess
        INFO( "chord iterations: ", n_eval - 1 );
        newton_test::check_root( x );
        CHECK( n_eval - 1 < newton_test_max_iterations );
    }
}

TEST_CASE( "diagonal_implicit_runge_kutta::sparse_jacobian" )
{
    // The stages of a DIRK method are solved by the chord method with a sparse Jacobian and by Newton's method with a
    // dense one: both solve the same stage equations up to the tolerance of the nonlinear solvers.
    using vector_t = Eigen::VectorXd;

    auto f = []( double, vector_t const& u, vector_t& du )
    {
        du.resize( 2 );
        du[0] = -u[0] * u[0] + u[1];
        du[1] = u[0] - 2. * u[1] * u[1];
    };
    auto dense_df = []( double, vector_t const& u ) -> Eigen::MatrixXd
    {
        Eigen::MatrixXd jac( 2, 2 );
        jac << -2. * u[0], 1., 1., -4. * u[1];
        return jac;
    };
    auto sparse_df = []( double, vector_t const& u ) -> Eigen::SparseMatrix<double>
    {
        std::vector<Eigen::Triplet<double>> const triplets = {
            {0,  0, -2. * u[0]},
            { 0, 1, 1.        },
            { 1, 0, 1.        },
            { 1, 1, -4. * u[1]}
        };
        Eigen::SparseMatrix<double> jac( 2, 2 );
        jac.setFromTriplets( triplets.begin(), triplets.end() );
        jac.makeCompressed();
        return jac;
    };

    vector_t u0( 2 );
    u0 << 1., 0.5;
    ponio::time_span<double> const t_span = { 0., 1. };
    double const dt                       = 0.1;

    auto dense_pb  = ponio::make_implicit_problem( f, dense_df );
    auto sparse_pb = ponio::make_implicit_problem( f, sparse_df );

    vector_t const u_dense  = ponio::solve( dense_pb, ponio::runge_kutta::sdirk_34(), u0, t_span, dt, ponio::observer::null_observer() );
    vector_t const u_sparse = ponio::solve( sparse_pb, ponio::runge_kutta::sdirk_34(), u0, t_span, dt, ponio::observer::null_observer() );

    INFO( "dense : ", u_dense[0], " ", u_dense[1] );
    INFO( "sparse: ", u_sparse[0], " ", u_sparse[1] );
    CHECK( ( u_dense - u_sparse ).lpNorm<Eigen::Infinity>() <= 1e-9 );
}

#endif
