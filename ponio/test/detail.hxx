// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <array>
#include <cmath>
#include <numeric>
#include <valarray>
#include <vector>

#include <ponio/detail.hpp>

#ifdef PONIO_TESTS_WITH_EIGEN
#include <Eigen/Dense>
#endif

TEST_CASE( "detail::power" )
{
    CHECK( ponio::detail::power<2>( 16 ) == 256 );
    CHECK( ponio::detail::power<2>( std::sqrt( 2. ) ) == doctest::Approx( 2.0 ).epsilon( 1e-15 ) );
    CHECK( ponio::detail::power<10>( 2 ) == 1024 );
}

TEST_CASE( "detail::mean_abs_norm" )
{
    CHECK( ponio::detail::mean_abs_norm( -2.0 ) == doctest::Approx( 2.0 ) );

    std::vector<double> const vector_state = { -1.0, 2.0, -3.0 };
    CHECK( ponio::detail::mean_abs_norm( vector_state ) == doctest::Approx( 2.0 ) );
    CHECK( ponio::detail::mean_abs_norm( vector_state, vector_state.size() ) == doctest::Approx( 2.0 ) );

    std::valarray<double> const valarray_state = { -1.0, 2.0, -3.0 };
    CHECK( ponio::detail::mean_abs_norm( valarray_state ) == doctest::Approx( 2.0 ) );
}

TEST_CASE( "detail::norm_l1" )
{
    CHECK( ponio::detail::norm_l1( -2.0 ) == doctest::Approx( 2.0 ) );

    std::vector<double> const vector_state = { -1.0, 2.0, -3.0 };
    CHECK( ponio::detail::norm_l1( vector_state ) == doctest::Approx( 6.0 ) );

    std::valarray<double> const valarray_state = { -1.0, 2.0, -3.0 };
    CHECK( ponio::detail::norm_l1( valarray_state ) == doctest::Approx( 6.0 ) );
}

TEST_CASE( "detail::error_algebra" )
{
    double const a_tol = 0.5;
    double const r_tol = 0.25;

    SUBCASE( "scalar" )
    {
        // scale: 0.5 + 0.25 * max(1, 2) = 1
        double const expected = 0.3 * 0.3;

        CHECK( ponio::detail::error_estimate_squared( 0.3, 1.0, -2.0, a_tol, r_tol ) == doctest::Approx( expected ) );
        CHECK( ponio::detail::error_algebra<double>::estimate_squared( 0.3, 1.0, -2.0, a_tol, r_tol ) == doctest::Approx( expected ) );
    }

    // scales: 0.5 + 0.25 * max(1, 2) = 1, 0.5 + 0.25 * max(0, 2) = 1, 0.5 + 0.25 * max(4, 1) = 1.5
    double const expected = ( 0.3 * 0.3 + 1.0 * 1.0 + ( 0.5 / 1.5 ) * ( 0.5 / 1.5 ) ) / 3.0;

    SUBCASE( "std::vector" )
    {
        using state_t = std::vector<double>;

        state_t const error = { 0.3, -1.0, 0.5 };
        state_t const un    = { 1.0, 0.0, 4.0 };
        state_t const unp1  = { -2.0, 2.0, -1.0 };

        CHECK( ponio::detail::error_algebra<state_t>::estimate_squared( error, un, unp1, a_tol, r_tol ) == doctest::Approx( expected ) );
    }

    SUBCASE( "std::valarray" )
    {
        using state_t = std::valarray<double>;

        state_t const error = { 0.3, -1.0, 0.5 };
        state_t const un    = { 1.0, 0.0, 4.0 };
        state_t const unp1  = { -2.0, 2.0, -1.0 };

        CHECK( ponio::detail::error_algebra<state_t>::estimate_squared( error, un, unp1, a_tol, r_tol ) == doctest::Approx( expected ) );

        // consistent with the error estimate of embedded methods, which takes the second solution instead of the error
        state_t const unp1bis = unp1 - error;
        CHECK( ponio::detail::error_estimate( un, unp1, unp1bis, a_tol, r_tol ) == doctest::Approx( std::sqrt( expected ) ) );
    }

#ifdef PONIO_TESTS_WITH_EIGEN
    SUBCASE( "Eigen::VectorXd" )
    {
        using state_t = Eigen::VectorXd;

        state_t error( 3 );
        error << 0.3, -1.0, 0.5;
        state_t un( 3 );
        un << 1.0, 0.0, 4.0;
        state_t unp1( 3 );
        unp1 << -2.0, 2.0, -1.0;

        CHECK( ponio::detail::error_algebra<state_t>::estimate_squared( error, un, unp1, a_tol, r_tol ) == doctest::Approx( expected ) );
    }
#endif
}

TEST_CASE( "detail::init_fill_array" )
{
    SUBCASE( "with a value" )
    {
        std::array<int, 5> const a1 = { 42, 42, 42, 42, 42 };
        auto const a2               = ponio::detail::init_fill_array<5>( 42 );

        REQUIRE( a1.size() == a2.size() );
        for ( auto i = 0u; i < a1.size(); ++i )
        {
            CHECK( a1[i] == a2[i] );
        }
    }
    SUBCASE( "with a function" )
    {
        std::array<int, 5> const a1 = { 0, 1, 4, 9, 16 };
        auto const a2               = ponio::detail::init_fill_array<5>(
            [count = 0]( int i ) mutable
            {
                auto tmp = i + count * count;
                ++count;
                return tmp;
            },
            0 );

        REQUIRE( a1.size() == a2.size() );
        for ( auto i = 0u; i < a1.size(); ++i )
        {
            CHECK( a1[i] == a2[i] );
        }
    }
}

TEST_CASE( "detail::tpl_inner_product::scalar" )
{
    constexpr std::size_t N          = 10;
    std::array<int, N + 1> const tab = ponio::detail::init_fill_array<N + 1>(
        [count = 0]( int i ) mutable
        {
            return i + count++;
        },
        0 );

    {
        int norm = 0;
        ponio::detail::tpl_inner_product<N + 1>( tab, tab, 0, 1, norm );
        CHECK( norm == ( N * ( N + 1 ) * ( 2 * N + 1 ) / 6 ) );
    }

    {
        constexpr std::size_t M = 5;

        int norm = 0;
        ponio::detail::tpl_inner_product<M + 1>( tab, tab, 0, 1, norm );
        CHECK( norm == ( M * ( M + 1 ) * ( 2 * M + 1 ) / 6 ) );
    }
}

TEST_CASE( "detail::tpl_inner_product::valarray" )
{
    using container_t = std::valarray<int>;

    constexpr std::size_t N          = 10;
    std::array<int, N + 1> const tab = ponio::detail::init_fill_array<N + 1>(
        [count = 0]( int i ) mutable
        {
            return i + count++;
        },
        0 );

    std::array<container_t, N + 1> const arr = ponio::detail::init_fill_array<N + 1>(
        [count = 0]( int i ) mutable
        {
            int j = i + count++;
            return container_t{ j, j, j };
        },
        0 );

    container_t init{ 0, 0, 0 };

    {
        container_t norm{ 0, 0, 0 };
        ponio::detail::tpl_inner_product<N + 1>( tab, arr, init, 1, norm );
        for ( auto xi : norm )
        {
            CHECK( xi == ( N * ( N + 1 ) * ( 2 * N + 1 ) / 6 ) );
        }
    }

    {
        constexpr std::size_t M = 5;

        container_t norm{ 0, 0, 0 };
        ponio::detail::tpl_inner_product<M + 1>( tab, arr, init, 1, norm );
        for ( auto xi : norm )
        {
            CHECK( xi == ( M * ( M + 1 ) * ( 2 * M + 1 ) / 6 ) );
        }
    }
}

TEST_CASE( "detail::tpl_inner_product::vector" )
{
    using container_t = std::vector<int>;

    constexpr std::size_t N          = 10;
    std::array<int, N + 1> const tab = ponio::detail::init_fill_array<N + 1>(
        [count = 0]( int i ) mutable
        {
            return i + count++;
        },
        0 );

    std::array<container_t, N + 1> const arr = ponio::detail::init_fill_array<N + 1>(
        [count = 0]( int i ) mutable
        {
            int j = i + count++;
            return container_t{ j, j, j };
        },
        0 );

    container_t init{ 0, 0, 0 };

    {
        container_t norm{ 0, 0, 0 };
        ponio::detail::tpl_inner_product<N + 1>( tab, arr, init, 1, norm );
        for ( auto xi : norm )
        {
            CHECK( xi == ( N * ( N + 1 ) * ( 2 * N + 1 ) / 6 ) );
        }
    }

    {
        constexpr std::size_t M = 5;

        container_t norm{ 0, 0, 0 };
        ponio::detail::tpl_inner_product<M + 1>( tab, arr, init, 1, norm );
        for ( auto xi : norm )
        {
            CHECK( xi == ( M * ( M + 1 ) * ( 2 * M + 1 ) / 6 ) );
        }
    }
}
