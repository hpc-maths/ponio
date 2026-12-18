// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <doctest/doctest.h>

#include <ponio/linear_algebra.hpp>

#ifdef PONIO_TESTS_WITH_EIGEN
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <ponio/eigen_linear_algebra.hpp>
#include <ponio/runge_kutta/pirock.hpp>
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
    using factorization_t  = linear_algebra_t::factorization_type;

    static_assert( ponio::linear_algebra::has_factorization<Eigen::SparseMatrix<double>, Eigen::VectorXd, double> );
    static_assert( !ponio::linear_algebra::has_factorization<Eigen::MatrixXd, Eigen::VectorXd, double> );
    static_assert( std::is_copy_constructible_v<factorization_t> && std::is_copy_assignable_v<factorization_t> );
    static_assert( std::is_move_constructible_v<factorization_t> && std::is_move_assignable_v<factorization_t> );

    Eigen::VectorXd rhs( 2 );
    rhs << 1., -2.;

    auto const m                   = linear_algebra_t::identity_minus( linear_algebra_test::jacobian( rhs ), 0.5 );
    Eigen::MatrixXd const dense_m  = m;
    Eigen::VectorXd const expected = dense_m.partialPivLu().solve( rhs );

    // a 3x3 matrix, with another pattern
    Eigen::MatrixXd dense_m3( 3, 3 );
    dense_m3 << 4., -1., 0., -1., 4., -1., 0.5, -1., 4.;
    Eigen::SparseMatrix<double> m3 = dense_m3.sparseView();
    m3.makeCompressed();
    Eigen::VectorXd rhs3( 3 );
    rhs3 << 1., 2., 3.;
    Eigen::VectorXd const expected3 = dense_m3.partialPivLu().solve( rhs3 );

    factorization_t factorization;
    CHECK_FALSE( factorization.is_factorized() );
    CHECK_THROWS_AS( factorization.solve( rhs ), std::logic_error );

    factorization.factorize( m );
    CHECK( ( factorization.solve( rhs ) - expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    // the factorization is kept for another right-hand side
    CHECK( ( factorization.solve( 2. * rhs ) - 2. * expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );

    CHECK( ( linear_algebra_t::solver( m, rhs ) - expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );

    SUBCASE( "the pattern is analyzed once, and again only when it changes" )
    {
        // same pattern, other values: no new analysis
        factorization.factorize( linear_algebra_t::identity_minus( linear_algebra_test::jacobian( rhs ), 0.25 ) );
        factorization.factorize( m );
        CHECK( factorization.number_of_analyses() == 1 );
        CHECK( factorization.number_of_factorizations() == 3 );
        CHECK( ( factorization.solve( rhs ) - expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );

        // another size and pattern
        factorization.factorize( m3 );
        CHECK( factorization.number_of_analyses() == 2 );
        CHECK( ( factorization.solve( rhs3 ) - expected3 ).lpNorm<Eigen::Infinity>() <= 1e-14 );

        // same size, another pattern: the diagonal matrix 2 I
        Eigen::SparseMatrix<double> diagonal( 3, 3 );
        diagonal.setIdentity();
        diagonal *= 2.;
        diagonal.makeCompressed();
        factorization.factorize( diagonal );
        CHECK( factorization.number_of_analyses() == 3 );
        CHECK( ( factorization.solve( rhs3 ) - 0.5 * rhs3 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    }

    SUBCASE( "two factorizations are independent" )
    {
        factorization_t other;
        other.factorize( m3 );

        CHECK( ( factorization.solve( rhs ) - expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );
        CHECK( ( other.solve( rhs3 ) - expected3 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    }

    SUBCASE( "a copy starts without factorization" )
    {
        factorization_t copy = factorization;
        CHECK_FALSE( copy.is_factorized() );
        CHECK( copy.number_of_analyses() == 0 );
        CHECK_THROWS_AS( copy.solve( rhs ), std::logic_error );

        factorization_t assigned;
        assigned.factorize( m3 );
        assigned = factorization;
        CHECK_FALSE( assigned.is_factorized() );

        // the source keeps its factorization
        CHECK( ( factorization.solve( rhs ) - expected ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    }
}

TEST_CASE( "shampine_trick::eigen" )
{
    using vector_t = Eigen::VectorXd;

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

    SUBCASE( "direct call" )
    {
        shampine.operator()<2>( alpha, linear_algebra_test::jacobian, u, rhs, u_tmp, result );
        CHECK( ( result - expected_2 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    }
}

TEST_CASE( "shampine_trick::eigen::copy" )
{
    using vector_t   = Eigen::VectorXd;
    using shampine_t = ponio::shampine_trick::shampine_trick<vector_t>;

    static_assert( std::is_copy_constructible_v<shampine_t> && std::is_copy_assignable_v<shampine_t> );
    static_assert( std::is_move_constructible_v<shampine_t> && std::is_move_assignable_v<shampine_t> );

    double const alpha = 0.5;
    vector_t u( 2 );
    u << 0.3, 0.7;
    vector_t rhs( 2 );
    rhs << 1., -2.;

    // (I - \alpha J)^{-1} rhs
    Eigen::MatrixXd const dense_m = Eigen::MatrixXd::Identity( 2, 2 ) - alpha * Eigen::MatrixXd( linear_algebra_test::jacobian( u ) );
    vector_t const expected_1     = dense_m.partialPivLu().solve( rhs );

    vector_t u_tmp( 2 );
    vector_t result( 2 );

    shampine_t shampine;
    shampine.initialize( alpha, linear_algebra_test::jacobian, u );

    SUBCASE( "a copy starts without factorization" )
    {
        shampine_t copy = shampine;
        CHECK_THROWS_AS( copy.apply<1>( rhs, u_tmp, result ), std::logic_error );

        copy.initialize( alpha, linear_algebra_test::jacobian, u );
        copy.apply<1>( rhs, u_tmp, result );
        CHECK( ( result - expected_1 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    }

    SUBCASE( "copying leaves the source factorized" )
    {
        shampine_t copy;
        copy = shampine;

        shampine.apply<1>( rhs, u_tmp, result );
        CHECK( ( result - expected_1 ).lpNorm<Eigen::Infinity>() <= 1e-14 );
    }

    SUBCASE( "a PIROCK method holds it" )
    {
        // the factory moves Shampine's trick into the method, and a method is copied by value
        auto eig_computer = []( auto&&, double, vector_t&, double ) -> double
        {
            return 1.;
        };
        auto method = ponio::runge_kutta::pirock::pirock<1>( ponio::runge_kutta::pirock::beta_0<double>(), eig_computer, shampine_t() );
        auto method_copy = method;

        CHECK( decltype( method.finish )::shampine_trick_enable );
        CHECK( decltype( method_copy.finish )::shampine_trick_enable );
    }
}

#endif
