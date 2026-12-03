// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <doctest/doctest.h>

#include <ponio/linear_algebra.hpp>

#ifdef PONIO_TESTS_WITH_EIGEN
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <ponio/eigen_linear_algebra.hpp>
#endif

TEST_CASE( "linear_algebra::identity_minus::scalar" )
{
    CHECK( ponio::linear_algebra::linear_algebra<double>::identity_minus( 3., 0.5 ) == doctest::Approx( -0.5 ) );
    CHECK( ponio::linear_algebra::linear_algebra<float>::identity_minus( 3.f, 0.5f ) == doctest::Approx( -0.5f ) );
}

#ifdef PONIO_TESTS_WITH_EIGEN

TEST_CASE( "linear_algebra::identity_minus::eigen" )
{
    // I - 0.5 * [[1, 2], [3, 4]]
    Eigen::Matrix2d expected;
    expected << 0.5, -1., -1.5, -1.;

    SUBCASE( "fixed size dense matrix" )
    {
        Eigen::Matrix2d a;
        a << 1., 2., 3., 4.;

        Eigen::Matrix2d const result = ponio::linear_algebra::linear_algebra<Eigen::Matrix2d>::identity_minus( a, 0.5 );
        CHECK( ( result - expected ).lpNorm<Eigen::Infinity>() == doctest::Approx( 0. ) );
    }

    SUBCASE( "dynamic size dense matrix" )
    {
        Eigen::MatrixXd a( 2, 2 );
        a << 1., 2., 3., 4.;

        Eigen::MatrixXd const result = ponio::linear_algebra::linear_algebra<Eigen::MatrixXd>::identity_minus( a, 0.5 );
        REQUIRE( result.rows() == 2 );
        REQUIRE( result.cols() == 2 );
        CHECK( ( result - expected ).lpNorm<Eigen::Infinity>() == doctest::Approx( 0. ) );
    }

    SUBCASE( "sparse matrix" )
    {
        // the first two diagonal entries are not stored in the matrix
        std::vector<Eigen::Triplet<double>> const triplets = {
            {0,  1, 2.},
            { 1, 0, 3.},
            { 2, 2, 4.}
        };
        Eigen::SparseMatrix<double> a( 3, 3 );
        a.setFromTriplets( triplets.begin(), triplets.end() );

        auto const result = ponio::linear_algebra::linear_algebra<Eigen::SparseMatrix<double>>::identity_minus( a, 0.5 );

        Eigen::Matrix3d expected_3;
        expected_3 << 1., -1., 0., -1.5, 1., 0., 0., 0., -1.;

        CHECK( result.isCompressed() );
        CHECK( result.nonZeros() == 5 );
        CHECK( ( Eigen::MatrixXd( result ) - expected_3 ).lpNorm<Eigen::Infinity>() == doctest::Approx( 0. ) );
    }
}

// The factorization of `linear_algebra<Eigen::SparseMatrix<double>>` is shared by the whole process, and the sparsity
// pattern is analyzed only once: every test that factorizes a sparse matrix through this backend uses a full 2x2
// pattern.

namespace linear_algebra_test
{
    // full 2x2 sparse matrix [[2, 1], [-1, 3]]
    inline Eigen::SparseMatrix<double>
    jacobian( Eigen::VectorXd const& )
    {
        std::vector<Eigen::Triplet<double>> const triplets = {
            {0,  0, 2. },
            { 0, 1, 1. },
            { 1, 0, -1.},
            { 1, 1, 3. }
        };
        Eigen::SparseMatrix<double> jac( 2, 2 );
        jac.setFromTriplets( triplets.begin(), triplets.end() );
        jac.makeCompressed();
        return jac;
    }
} // namespace linear_algebra_test

TEST_CASE( "linear_algebra::eigen_sparse::factorize" )
{
    using linear_algebra_t = ponio::linear_algebra::linear_algebra<Eigen::SparseMatrix<double>>;

    Eigen::VectorXd rhs( 2 );
    rhs << 1., -2.;

    auto const m                   = linear_algebra_t::identity_minus( linear_algebra_test::jacobian( rhs ), 0.5 );
    Eigen::MatrixXd const dense_m  = m;
    Eigen::VectorXd const expected = dense_m.partialPivLu().solve( rhs );

    linear_algebra_t::factorize( m );
    CHECK( ( linear_algebra_t::solve_factorized( rhs ) - expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    // the factorization is kept for another right-hand side
    CHECK( ( linear_algebra_t::solve_factorized( 2. * rhs ) - 2. * expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );

    CHECK( ( linear_algebra_t::solver( m, rhs ) - expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );

    // solver() accepts a matrix of another size, and leaves the factorization of factorize() unchanged
    Eigen::MatrixXd dense_m3( 3, 3 );
    dense_m3 << 4., -1., 0., -1., 4., -1., 0.5, -1., 4.;
    Eigen::SparseMatrix<double> const m3 = dense_m3.sparseView();
    Eigen::VectorXd rhs3( 3 );
    rhs3 << 1., 2., 3.;
    CHECK( ( linear_algebra_t::solver( m3, rhs3 ) - dense_m3.partialPivLu().solve( rhs3 ) ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    CHECK( ( linear_algebra_t::solve_factorized( rhs ) - expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );
}

TEST_CASE( "shampine_trick::eigen" )
{
    using vector_t         = Eigen::VectorXd;
    using linear_algebra_t = ponio::linear_algebra::linear_algebra<Eigen::SparseMatrix<double>>;

    double const alpha = 0.5;
    vector_t u( 2 );
    u << 0.3, 0.7;
    vector_t rhs( 2 );
    rhs << 1., -2.;

    // (I - \alpha J)^{-1} rhs and (I - \alpha J)^{-2} rhs
    Eigen::MatrixXd const dense_m = Eigen::MatrixXd::Identity( 2, 2 ) - alpha * Eigen::MatrixXd( linear_algebra_test::jacobian( u ) );
    vector_t const expected_1     = dense_m.partialPivLu().solve( rhs );
    vector_t const expected_2     = dense_m.partialPivLu().solve( expected_1 );

    ponio::shampine_trick::shampine_trick<vector_t> shampine;
    vector_t u_tmp( 2 );
    vector_t result( 2 );

    SUBCASE( "local factorization" )
    {
        shampine.initialize( alpha, linear_algebra_test::jacobian, u );
        shampine.apply<1>( rhs, u_tmp, result );
        CHECK( ( result - expected_1 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
        shampine.apply<2>( rhs, u_tmp, result );
        CHECK( ( result - expected_2 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
        shampine.finalize();
    }

    SUBCASE( "factorization of the linear algebra backend" )
    {
        linear_algebra_t::factorize( linear_algebra_t::identity_minus( linear_algebra_test::jacobian( u ), alpha ) );

        shampine.initialize();
        shampine.apply<1>( rhs, u_tmp, result );
        CHECK( ( result - expected_1 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
        shampine.apply<2>( rhs, u_tmp, result );
        CHECK( ( result - expected_2 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
        shampine.finalize();
    }

    SUBCASE( "direct call" )
    {
        shampine.operator()<2>( alpha, linear_algebra_test::jacobian, u, rhs, u_tmp, result );
        CHECK( ( result - expected_2 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    }
}

#endif
