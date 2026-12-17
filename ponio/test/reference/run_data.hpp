// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <valarray>
#include <vector>

/**
 * @brief Writer of the run files of the stabilized methods.
 *
 * A run file records one run of a method, for `reference_data.py`, which turns it into a reference file or compares
 * it with one. It is a plain text file made of:
 *
 * - `# key = value` lines, one metadata entry each (the value runs to the end of the line);
 * - `section steps`, then the comma-separated names of the columns, then one row of numbers per attempt;
 * - `section final_state`, then `u`, then one component of the final state per line.
 *
 * Every number is written with `%.17g`, so that it reads back exactly as a `double`.
 */
namespace ponio_reference
{
    /**
     * @brief a table of numbers with named columns
     */
    struct table
    {
        std::vector<std::string> columns;
        std::vector<std::vector<double>> rows;
    };

    /**
     * @brief content of a run file: metadata, attempts and final state
     */
    struct run_data
    {
        std::vector<std::pair<std::string, std::string>> metadata; // kept in file order
        table steps;                                               // one row per attempt
        std::valarray<double> final_state;

        /**
         * @brief adds a metadata entry
         */
        void
        add_meta( std::string key, std::string value )
        {
            metadata.emplace_back( std::move( key ), std::move( value ) );
        }
    };

    namespace detail
    {
        /**
         * @brief formats a number with 17 significant digits, which reads back exactly; nan, inf and -inf on every platform
         */
        inline std::string
        format_number( double value )
        {
            if ( std::isnan( value ) )
            {
                return "nan";
            }
            if ( std::isinf( value ) )
            {
                return value > 0 ? "inf" : "-inf";
            }
            char buffer[32];
            std::snprintf( buffer, sizeof( buffer ), "%.17g", value );
            return std::string( buffer );
        }
    } // namespace detail

    /**
     * @brief writes a run file
     *
     * @param path path of the file (its directory must exist)
     * @param data metadata, attempts and final state to write
     */
    inline void
    write_run_data( std::filesystem::path const& path, run_data const& data )
    {
        std::ofstream file( path );
        if ( !file )
        {
            throw std::runtime_error( "cannot write run file " + path.string() );
        }

        for ( auto const& [key, value] : data.metadata )
        {
            file << "# " << key << " = " << value << '\n';
        }

        file << "section steps\n";
        for ( std::size_t i = 0; i < data.steps.columns.size(); ++i )
        {
            file << ( i == 0 ? "" : "," ) << data.steps.columns[i];
        }
        file << '\n';
        for ( auto const& row : data.steps.rows )
        {
            for ( std::size_t i = 0; i < row.size(); ++i )
            {
                file << ( i == 0 ? "" : "," ) << detail::format_number( row[i] );
            }
            file << '\n';
        }

        file << "section final_state\nu\n";
        for ( double const x : data.final_state )
        {
            file << detail::format_number( x ) << '\n';
        }

        // a full disk or a file size limit would leave a truncated file
        file.close();
        if ( !file )
        {
            throw std::runtime_error( "cannot write run file " + path.string() );
        }
    }

} // namespace ponio_reference
