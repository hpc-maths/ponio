// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <vector>

#include <doctest/doctest.h>

#include <ponio/runge_kutta.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>

namespace solver_test
{
    struct run_record
    {
        std::vector<double> times;
        std::size_t n_eval = 0;
    };

    // times seen by the observer of ponio::solve with explicit Euler method on y' = -y
    inline run_record
    solve_times( ponio::time_span<double> const& t_span, double dt )
    {
        run_record record;

        auto pb = [&]( double, double y, double& dy )
        {
            ++record.n_eval;
            dy = -y;
        };
        auto obs = [&]( double t, double, double )
        {
            record.times.push_back( t );
        };

        ponio::solve( pb, ponio::runge_kutta::euler(), 1., t_span, dt, obs );

        return record;
    }

    // times visited by ponio::make_solver_range with explicit Euler method on y' = -y
    inline run_record
    range_times( ponio::time_span<double> const& t_span, double dt )
    {
        run_record record;

        auto pb = [&]( double, double y, double& dy )
        {
            ++record.n_eval;
            dy = -y;
        };

        for ( auto const& ds : ponio::make_solver_range( pb, ponio::runge_kutta::euler(), 1., t_span, dt ) )
        {
            record.times.push_back( ds.time );
        }

        return record;
    }

    inline void
    check_times( run_record const& record, std::vector<double> const& expected )
    {
        REQUIRE( record.times.size() == expected.size() );
        for ( std::size_t i = 0; i < expected.size(); ++i )
        {
            INFO( "time index ", i );
            CHECK( record.times[i] == doctest::Approx( expected[i] ) );
        }
        // the last time is the end of the time span, not an approximation of it
        CHECK( record.times.back() == expected.back() );
        // explicit Euler method evaluates the right hand side once per step
        CHECK( record.n_eval == expected.size() - 1 );
    }

    // largest distance, in units in the last place, between the time after k steps and k dt (correctly rounded product)
    inline double
    max_ulps_from_multiples( std::vector<double> const& times, double dt )
    {
        double max_ulps = 0.;
        for ( std::size_t k = 1; k + 1 < times.size(); ++k )
        {
            double const expected = static_cast<double>( k ) * dt;
            double const ulp      = std::nextafter( expected, std::numeric_limits<double>::infinity() ) - expected;
            max_ulps              = std::max( max_ulps, std::abs( times[k] - expected ) / ulp );
        }
        return max_ulps;
    }
} // namespace solver_test

TEST_CASE( "solver::time_span" )
{
    SUBCASE( "time step divides the time span" )
    {
        std::vector<double> const expected = { 0., 0.25, 0.5, 0.75, 1. };
        solver_test::check_times( solver_test::solve_times( { 0., 1. }, 0.25 ), expected );
        solver_test::check_times( solver_test::range_times( { 0., 1. }, 0.25 ), expected );
    }

    SUBCASE( "last step is shortened to stop on the final time" )
    {
        std::vector<double> const expected = { 0., 0.3, 0.6, 0.9, 1. };
        solver_test::check_times( solver_test::solve_times( { 0., 1. }, 0.3 ), expected );
        solver_test::check_times( solver_test::range_times( { 0., 1. }, 0.3 ), expected );
    }

    SUBCASE( "intermediate time reached by a regular step" )
    {
        std::vector<double> const expected = { 0., 0.25, 0.5, 0.75, 1. };
        solver_test::check_times( solver_test::solve_times( { 0., 0.5, 1. }, 0.25 ), expected );
        solver_test::check_times( solver_test::range_times( { 0., 0.5, 1. }, 0.25 ), expected );
    }

    SUBCASE( "step shortened to stop on an intermediate time" )
    {
        std::vector<double> const expected = { 0., 0.3, 0.5, 0.8, 1. };
        solver_test::check_times( solver_test::solve_times( { 0., 0.5, 1. }, 0.3 ), expected );
        solver_test::check_times( solver_test::range_times( { 0., 0.5, 1. }, 0.3 ), expected );
    }

    SUBCASE( "time step not exactly representable" )
    {
        // ten steps of 0.1 add up to 0.9999999999999999, the solver must not take an eleventh step of 1e-16
        std::vector<double> const expected = { 0., 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1. };
        solver_test::check_times( solver_test::solve_times( { 0., 1. }, 0.1 ), expected );
        solver_test::check_times( solver_test::range_times( { 0., 1. }, 0.1 ), expected );
    }
}

TEST_CASE( "solver::time_sum" )
{
    // a plain sum of 40 000 time steps drifts by about 9 000 units in the last place, and the last step, shortened to stop on
    // the final time, takes this error into the duration covered by the steps
    std::size_t const n_steps = 40000;
    double const t_end        = 0.5;
    double const dt           = t_end / static_cast<double>( n_steps );

    auto const check = [&]( solver_test::run_record const& record )
    {
        REQUIRE( record.times.size() == n_steps + 1 );
        CHECK( solver_test::max_ulps_from_multiples( record.times, dt ) <= 1. );
        CHECK( record.times.back() == t_end );
        CHECK( record.n_eval == n_steps );
    };

    SUBCASE( "solve" )
    {
        check( solver_test::solve_times( { 0., t_end }, dt ) );
    }

    SUBCASE( "solver_range" )
    {
        check( solver_test::range_times( { 0., t_end }, dt ) );
    }
}

namespace solver_test
{
    // times and states of ponio::solve and ponio::make_solver_range with a method on y' = -y
    template <typename algorithm_t>
    void
    check_step_shortened_by_the_method( algorithm_t const& algo )
    {
        auto pb = []( double, double y, double& dy )
        {
            dy = -y;
        };
        ponio::time_span<double> const t_span = { 0., 0.1, 0.2 };
        double const dt                       = 0.1;

        std::vector<double> times;
        std::vector<double> states;
        auto const check = [&]()
        {
            // the method shortened at least one step, otherwise this test checks nothing
            CHECK( times.size() > t_span.size() );
            // every time of t_span is reached, and the state at each time is the solution at this time
            for ( double const t : t_span )
            {
                CHECK( std::ranges::find( times, t ) != std::end( times ) );
            }
            CHECK( times.back() == t_span.back() );
            for ( std::size_t i = 0; i < times.size(); ++i )
            {
                INFO( "time ", times[i] );
                CHECK( states[i] == doctest::Approx( std::exp( -times[i] ) ).epsilon( 1e-3 ) );
            }
        };

        SUBCASE( "solve" )
        {
            auto obs = [&]( double t, double y, double )
            {
                times.push_back( t );
                states.push_back( y );
            };
            ponio::solve( pb, algo, 1., t_span, dt, obs );
            check();
        }

        SUBCASE( "solver_range" )
        {
            for ( auto const& ds : ponio::make_solver_range( pb, algo, 1., t_span, dt ) )
            {
                times.push_back( ds.time );
                states.push_back( ds.state );
            }
            check();
        }
    }
} // namespace solver_test

TEST_CASE( "solver::step_shortened_by_the_method" )
{
    // with a spectral radius of 4e5, ROCK2 (more than 200 stages) and ROCK4 (more than 152 stages) shorten a step of 0.1
    // themselves, so the time stops on a time of t_span only after several steps
    auto eig = []( auto&&, double, auto&, double, auto& )
    {
        return 4e5;
    };

    SUBCASE( "rock2" )
    {
        solver_test::check_step_shortened_by_the_method( ponio::runge_kutta::rock::rock2( eig ) );
    }

    SUBCASE( "rock4" )
    {
        solver_test::check_step_shortened_by_the_method( ponio::runge_kutta::rock::rock4( eig ) );
    }
}

TEST_CASE( "solver::adaptive_time_step" )
{
    auto pb = []( double, double y, double& dy )
    {
        dy = -y;
    };

    std::vector<double> times;
    std::vector<double> time_steps;
    auto obs = [&]( double t, double, double dt )
    {
        times.push_back( t );
        time_steps.push_back( dt );
    };

    double const y = ponio::solve( pb, ponio::runge_kutta::rk54_6m().abs_tol( 1e-8 ).rel_tol( 1e-8 ), 1., { 0., 0.5, 1. }, 0.1, obs );

    CHECK( y == doctest::Approx( std::exp( -1. ) ).epsilon( 1e-6 ) );
    CHECK( times.back() == 1. );

    // the intermediate time is a time of the solution
    auto const it_middle = std::find( times.begin(), times.end(), 0.5 );
    REQUIRE( it_middle != times.end() );

    // the step after the intermediate time uses the time step chosen by the method before the shortened step,
    // not the initial time step 0.1
    auto const i_middle = static_cast<std::size_t>( std::distance( times.begin(), it_middle ) );
    REQUIRE( i_middle + 1 < times.size() );
    CHECK( times[i_middle + 1] - 0.5 == doctest::Approx( time_steps[i_middle - 1] ) );
}
