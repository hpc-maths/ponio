// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <set>
#include <string>
#include <vector>

#include <doctest/doctest.h>

#include "reference/main_runs.hpp"
#include "reference/reference_data.hpp"
#include "reference/reference_driver.hpp"

#ifndef PONIO_REFERENCE_DATA_DIR
#error "PONIO_REFERENCE_DATA_DIR must give the directory of the reference data (ponio/test/reference/data)"
#endif

namespace reference_test
{
    inline std::filesystem::path
    data_dir()
    {
        return std::filesystem::path( PONIO_REFERENCE_DATA_DIR );
    }

    /**
     * @brief every file written by ponio/test/reference/generate.sh
     */
    inline std::set<std::string>
    expected_files()
    {
        std::set<std::string> names;
        auto add = [&]( std::string const& case_id, std::vector<std::string> const& methods )
        {
            for ( auto const& m : methods )
            {
                names.insert( case_id + "_" + m + ".csv" );
            }
        };

        std::vector<std::string> const main_methods =
            { "rock2", "rock4", "rkc2_s10", "rkl1_s10", "rkl1_s5", "rkl2_s10", "rkl2_s5", "rock2_embedded" };
        add( "lin", main_methods );
        add( "lin", { "rock4_embedded" } );
        add( "heat1d", main_methods );
        add( "nagumo_rd",
            { "pirock", "pirock_a1", "pirock_b0", "pirock_b0_shampine", "pirock_a1_shampine", "pirock_b0_embedded", "pirock_a1_embedded" } );
        add( "advdiff_da", { "pirock_DA", "pirock_DA_a1", "pirock_DA_b0", "pirock_DA_b0_embedded", "pirock_DA_a1_embedded" } );
        add( "bruss_rda",
            { "pirock_RDA",
                "pirock_RDA_a1",
                "pirock_RDA_b0",
                "pirock_RDA_b0_shampine",
                "pirock_RDA_a1_shampine",
                "pirock_RDA_b0_embedded",
                "pirock_RDA_a1_embedded" } );
        add( "heat_multirate", { "mrkc", "mrock2", "mrkc_embedded", "mrock2_embedded", "rkc1" } );
        return names;
    }

    inline bool
    close( double a, double b )
    {
        return std::abs( a - b ) <= 1e-12 * std::max( 1., std::abs( b ) );
    }

    /**
     * @brief checks the matrices, the initial state and the exact solution of a linear problem file
     */
    inline void
    check_problem_file( ponio_reference::reference_data const& data )
    {
        auto const n = static_cast<std::size_t>( data.meta_number( "n" ) );
        for ( std::string const name : { "diffusion_slow", "diffusion_fast", "advection_fast", "advection_slow" } )
        {
            INFO( "matrix ", name );
            REQUIRE( data.has_section( name ) );
            auto const& matrix = data.section( name );
            CHECK( matrix.columns.size() == n );
            CHECK( matrix.rows.size() == n );
        }
        for ( std::string const name : { "initial_state", "exact_solution" } )
        {
            INFO( "vector ", name );
            REQUIRE( data.has_section( name ) );
            CHECK( data.section( name ).column( "u" ).size() == n );
        }
    }

    /**
     * @brief checks the steps and the final state of a run file
     */
    inline void
    check_run_file( ponio_reference::reference_data const& data )
    {
        for ( std::string const key : { "factory", "order", "t0", "t_end", "adaptive", "dt0", "n_stages", "err" } )
        {
            INFO( "metadata ", key );
            CHECK( data.has_meta( key ) );
        }

        REQUIRE( data.has_section( "steps" ) );
        REQUIRE( data.has_section( "final_state" ) );

        auto const& steps = data.section( "steps" );
        for ( auto const& column : ponio_reference::step_columns( false ) )
        {
            INFO( "column ", column );
            CHECK( steps.has_column( column ) );
        }
        REQUIRE( !steps.rows.empty() );

        double const t0       = data.meta_number( "t0" );
        double const t_end    = data.meta_number( "t_end" );
        bool const adaptive   = data.meta( "adaptive" ) == "1";
        double t              = t0;
        std::size_t n_wrong_t = 0;
        std::size_t n_bad     = 0;

        auto expect = [&]( bool condition )
        {
            if ( !condition )
            {
                ++n_bad;
            }
        };

        for ( std::size_t i = 0; i < steps.rows.size(); ++i )
        {
            for ( double const x : steps.rows[i] )
            {
                expect( std::isfinite( x ) );
            }
            if ( !close( steps.at( i, "t" ), t ) )
            {
                ++n_wrong_t;
            }

            bool const accepted = steps.at( i, "accepted" ) == 1.;
            expect( accepted || steps.at( i, "accepted" ) == 0. );
            expect( adaptive || accepted );
            expect( steps.at( i, "dt" ) > 0. );
            expect( steps.at( i, "n_stages" ) >= 1. );

            if ( accepted )
            {
                t = steps.at( i, "t" ) + steps.at( i, "dt" );
            }
        }

        CHECK( n_bad == 0 );
        CHECK( n_wrong_t == 0 );
        CHECK( steps.rows.back().at( steps.column_index( "accepted" ) ) == 1. );
        CHECK( close( t, t_end ) );

        auto const state = data.section( "final_state" ).column( "u" );
        CHECK( !state.empty() );
        CHECK( std::all_of( state.begin(),
            state.end(),
            []( double x ) -> bool
            {
                return std::isfinite( x );
            } ) );
    }
} // namespace reference_test

TEST_CASE( "reference::files" )
{
    // read back every file of ponio/test/reference/data and check its structure
    auto const expected = reference_test::expected_files();

    std::set<std::string> found;
    for ( auto const& entry : std::filesystem::directory_iterator( reference_test::data_dir() ) )
    {
        if ( entry.path().extension() == ".csv" )
        {
            found.insert( entry.path().filename().string() );
        }
    }
    CHECK( found == expected );

    for ( auto const& name : found )
    {
        INFO( "reference file ", name );

        auto const data = ponio_reference::read_reference_data( reference_test::data_dir() / name );

        REQUIRE( data.has_meta( "format" ) );
        CHECK( data.meta( "format" ) == "ponio-stabilized-reference 1" );
        CHECK( name.rfind( data.meta( "case" ) + "_", 0 ) == 0 );
        CHECK( data.has_meta( "source" ) );
        CHECK( data.has_meta( "source_commit" ) );

        if ( data.meta( "method" ) == "none (problem data)" )
        {
            reference_test::check_problem_file( data );
        }
        else
        {
            CHECK( name == data.meta( "case" ) + "_" + data.meta( "method" ) + ".csv" );
            reference_test::check_run_file( data );
        }
    }
}

TEST_CASE( "reference::main" )
{
    // run again the methods of main on the cases of gen_main.cpp and compare with the recorded attempts and final states
    for ( auto const& run : ponio_reference::main_runs::runs() )
    {
        std::string const name = run.case_id + "_" + run.method_id + ".csv";
        INFO( "reference file ", name );

        auto const ref    = ponio_reference::read_reference_data( reference_test::data_dir() / name );
        auto const result = run.execute( run.dt0, run.abs_tol, run.rel_tol );
        auto const cmp    = ponio_reference::compare_to_reference( result, ref );

        INFO( "first difference: ", cmp.first_difference );
        CHECK( cmp.first_difference.empty() );

        // relative to the final state itself (not to max(1, |u|)): the solution of `lin` is exp(-50)
        INFO( "final state: distance ", cmp.state_distance, ", norm ", cmp.state_norm );
        CHECK( cmp.state_distance <= 1e-12 * cmp.state_norm );
    }
}
