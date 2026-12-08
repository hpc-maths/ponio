// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <doctest/doctest.h>

#include "reference/json.hpp"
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
                names.insert( case_id + "_" + m + ".json" );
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

        auto const& steps = data.steps;
        for ( auto const& column : ponio_reference::step_columns( false ) )
        {
            INFO( "column ", column );
            CHECK( steps.has_column( column ) );
        }
        REQUIRE( !steps.rows.empty() );

        double const t0       = data.meta_number( "t0" );
        double const t_end    = data.meta_number( "t_end" );
        bool const adaptive   = data.meta_bool( "adaptive" );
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

        auto const& state = data.final_state;
        CHECK( !state.empty() );
        CHECK( std::all_of( state.begin(),
            state.end(),
            []( double x ) -> bool
            {
                return std::isfinite( x );
            } ) );
    }
} // namespace reference_test

TEST_CASE( "reference::json" )
{
    using kind = ponio_reference::json::value::kind;

    SUBCASE( "parser" )
    {
        auto const v = ponio_reference::json::parse(
            R"( { "a": [1, -2.5e-3, 1E2, true, false, null], "b": { "c": "q\"b\\s\/n\nu\u00e9\ud83d\ude00" }, "d": [], "e": {} } )" );
        REQUIRE( v.type == kind::object );
        REQUIRE( v.keys.size() == 4 );
        REQUIRE( v.members.size() == 4 );
        CHECK( v.keys[0] == "a" );
        CHECK( v.keys[3] == "e" );

        auto const& a = v.find( "a" )->array;
        REQUIRE( a.size() == 6 );
        CHECK( a[0].number == 1. );
        CHECK( a[1].number == -2.5e-3 );
        CHECK( a[2].number == 100. );
        CHECK( ( a[3].type == kind::boolean && a[3].boolean ) );
        CHECK( ( a[4].type == kind::boolean && !a[4].boolean ) );
        CHECK( a[5].type == kind::null );

        // e acute and U+1F600 (a surrogate pair) in UTF-8
        CHECK( v.find( "b" )->find( "c" )->string == "q\"b\\s/n\nu\xc3\xa9\xf0\x9f\x98\x80" );
        CHECK( v.find( "d" )->array.empty() );
        CHECK( v.find( "e" )->keys.empty() );
        CHECK( v.find( "f" ) == nullptr );
    }

    SUBCASE( "malformed documents" )
    {
        for ( std::string const text : { "",
                  "{",
                  "[1,]",
                  "[1 2]",
                  "{\"a\": 1,}",
                  "{\"a\": 1, \"a\": 2}",
                  "{'a': 1}",
                  "[01]",
                  "[1.]",
                  "[.5]",
                  "[+1]",
                  "[1e]",
                  "[NaN]",
                  "[Infinity]",
                  "[tru]",
                  "[\"\\x\"]",
                  "[\"\\ud800\"]",
                  "[\"a\nb\"]",
                  "{} {}" } )
        {
            INFO( "document ", text );
            CHECK_THROWS_AS( ponio_reference::json::parse( text ), std::runtime_error );
        }
    }

    SUBCASE( "layout of a reference file" )
    {
        // up to 4 rows of steps, or 4 components of the final state, on a line
        ponio_reference::reference_data data;
        data.add_meta( "case", "x" );
        data.add_meta_number( "t_end", 1.25 );
        data.add_meta_bool( "adaptive", false );
        data.steps.columns = { "t", "dt" };
        data.steps.rows    = {
            {0.,    0.25},
            { 0.25, 0.25},
            { 0.5,  0.25},
            { 0.75, 0.25},
            { 1.,   0.25}
        };
        data.final_state = { 1., 2., 3., 4., 5. };

        std::string const expected = R"({
    "metadata": {
        "case": "x",
        "t_end": 1.25,
        "adaptive": false
    },
    "steps": {
        "columns": ["t", "dt"],
        "rows": [
            [0, 0.25], [0.25, 0.25], [0.5, 0.25], [0.75, 0.25],
            [1, 0.25]
        ]
    },
    "final_state": [
        1, 2, 3, 4,
        5
    ]
}
)";
        CHECK( ponio_reference::to_json( data ) == expected );
    }

    SUBCASE( "round trip of a reference file" )
    {
        ponio_reference::reference_data data;
        data.add_meta( "format", "ponio-stabilized-reference 2" );
        data.add_meta( "text", "quote \" backslash \\ newline \n tab \t bell \a" );
        data.add_meta_number( "t_end", 0.1 );
        data.add_meta_bool( "adaptive", true );
        data.steps.columns = { "t", "dt", "err" };

        std::vector<double> const values = { 0., -0., 0.1, 1. / 3., 1e-300, 1.7976931348623157e308, -2.5e-17, 42., 1e22, 0.1 + 0.2 };
        for ( std::size_t i = 0; i < 9; ++i )
        {
            data.steps.rows.push_back( { values[i], values[i + 1], -values[i] } );
        }
        data.final_state = values;

        std::string const text = ponio_reference::to_json( data );
        auto const back        = ponio_reference::parse_reference_data( text );

        REQUIRE( back.metadata.size() == data.metadata.size() );
        CHECK( back.meta( "format" ) == "ponio-stabilized-reference 2" );
        CHECK( back.meta( "text" ) == data.meta( "text" ) );
        CHECK( back.meta_number( "t_end" ) == 0.1 );
        CHECK( back.meta_bool( "adaptive" ) );
        CHECK_THROWS_AS( back.meta_number( "adaptive" ), std::runtime_error );
        CHECK_THROWS_AS( back.meta( "t_end" ), std::runtime_error );
        CHECK_THROWS_AS( back.meta( "order" ), std::out_of_range );

        CHECK( back.steps.columns == data.steps.columns );
        CHECK( back.steps.rows == data.steps.rows );
        CHECK( back.final_state == data.final_state );
        CHECK( std::signbit( back.final_state[1] ) );
        CHECK( ponio_reference::to_json( back ) == text );
    }

    SUBCASE( "invalid reference files" )
    {
        std::string const metadata = R"("metadata": {"case": "x"})";
        std::string const steps    = R"("steps": {"columns": ["t", "dt"], "rows": [[0, 1]]})";
        std::string const state    = R"("final_state": [1, 2])";

        CHECK_NOTHROW( ponio_reference::parse_reference_data( "{" + metadata + ", " + steps + ", " + state + "}" ) );
        for ( std::string const& text : std::vector<std::string>{ "[]",
                  "{" + steps + ", " + state + "}",
                  "{" + metadata + ", " + state + "}",
                  "{" + metadata + ", " + steps + "}",
                  "{" + metadata + ", " + steps + ", " + state + R"(, "extra": 1})",
                  R"({"metadata": {"case": [1]}, )" + steps + ", " + state + "}",
                  "{" + metadata + R"(, "steps": {"columns": ["t", "dt"], "rows": [[0]]}, )" + state + "}",
                  "{" + metadata + R"(, "steps": {"columns": ["t", "dt"], "rows": [[0, "1"]]}, )" + state + "}",
                  "{" + metadata + R"(, "steps": {"columns": ["t", 1], "rows": []}, )" + state + "}",
                  "{" + metadata + ", " + steps + R"(, "final_state": {}})" } )
        {
            INFO( "document ", text );
            CHECK_THROWS_AS( ponio_reference::parse_reference_data( text ), std::runtime_error );
        }

        ponio_reference::reference_data data;
        data.final_state = { std::nan( "" ) };
        CHECK_THROWS_AS( ponio_reference::to_json( data ), std::runtime_error );
    }
}

TEST_CASE( "reference::files" )
{
    // read back every file of ponio/test/reference/data and check its structure
    auto const expected = reference_test::expected_files();

    std::set<std::string> found;
    for ( auto const& entry : std::filesystem::directory_iterator( reference_test::data_dir() ) )
    {
        if ( entry.path().extension() == ".json" )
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
        CHECK( data.meta( "format" ) == "ponio-stabilized-reference 2" );
        CHECK( name == data.meta( "case" ) + "_" + data.meta( "method" ) + ".json" );
        CHECK( data.has_meta( "source" ) );
        CHECK( data.has_meta( "source_commit" ) );
        reference_test::check_run_file( data );
    }
}

TEST_CASE( "reference::main" )
{
    // run again the methods of main on the cases of gen_main.cpp and compare with the recorded attempts and final states
    for ( auto const& run : ponio_reference::main_runs::runs() )
    {
        std::string const name = run.case_id + "_" + run.method_id + ".json";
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
