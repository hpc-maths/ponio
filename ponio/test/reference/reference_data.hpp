// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/**
 * @brief Reader and writer of the numerical reference files of the stabilized methods.
 *
 * A reference file is a plain text file made of three kinds of lines:
 *
 * - `# key = value`: a metadata entry (one per line, the value runs to the end of the line);
 * - `section <name>`: the start of a named table; the next line holds the comma separated
 *   column names, the following lines hold one row of numbers each, up to the next section;
 * - empty lines, which are ignored.
 *
 * Every number is written with `%.17g`, so that it reads back exactly as a `double`.
 * Booleans and counters are written as integers.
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

        /**
         * @brief tells if the table has a column named @p name
         */
        bool
        has_column( std::string const& name ) const
        {
            for ( auto const& column : columns )
            {
                if ( column == name )
                {
                    return true;
                }
            }
            return false;
        }

        /**
         * @brief index of the column named @p name
         *
         * @throws std::out_of_range if there is no such column
         */
        std::size_t
        column_index( std::string const& name ) const
        {
            for ( std::size_t i = 0; i < columns.size(); ++i )
            {
                if ( columns[i] == name )
                {
                    return i;
                }
            }
            throw std::out_of_range( "no column '" + name + "' in reference table" );
        }

        /**
         * @brief copy of the column named @p name
         */
        std::vector<double>
        column( std::string const& name ) const
        {
            std::size_t const index = column_index( name );
            std::vector<double> values;
            values.reserve( rows.size() );
            for ( auto const& row : rows )
            {
                values.push_back( row[index] );
            }
            return values;
        }

        /**
         * @brief value of column @p name in row @p row
         */
        double
        at( std::size_t row, std::string const& name ) const
        {
            return rows.at( row ).at( column_index( name ) );
        }
    };

    /**
     * @brief content of a reference file: metadata and named tables
     */
    struct reference_data
    {
        std::vector<std::pair<std::string, std::string>> metadata; // kept in file order
        std::vector<std::pair<std::string, table>> sections;       // kept in file order

        /**
         * @brief tells if the metadata entry @p key exists
         */
        bool
        has_meta( std::string const& key ) const
        {
            for ( auto const& [k, v] : metadata )
            {
                if ( k == key )
                {
                    return true;
                }
            }
            return false;
        }

        /**
         * @brief value of the metadata entry @p key
         *
         * @throws std::out_of_range if there is no such entry
         */
        std::string const&
        meta( std::string const& key ) const
        {
            for ( auto const& [k, v] : metadata )
            {
                if ( k == key )
                {
                    return v;
                }
            }
            throw std::out_of_range( "no metadata '" + key + "' in reference data" );
        }

        /**
         * @brief value of the metadata entry @p key, converted to a number
         */
        double
        meta_number( std::string const& key ) const
        {
            return std::stod( meta( key ) );
        }

        /**
         * @brief tells if the section @p name exists
         */
        bool
        has_section( std::string const& name ) const
        {
            for ( auto const& [n, t] : sections )
            {
                if ( n == name )
                {
                    return true;
                }
            }
            return false;
        }

        /**
         * @brief table of the section @p name
         *
         * @throws std::out_of_range if there is no such section
         */
        table const&
        section( std::string const& name ) const
        {
            for ( auto const& [n, t] : sections )
            {
                if ( n == name )
                {
                    return t;
                }
            }
            throw std::out_of_range( "no section '" + name + "' in reference data" );
        }

        /**
         * @brief adds a metadata entry
         */
        void
        add_meta( std::string key, std::string value )
        {
            metadata.emplace_back( std::move( key ), std::move( value ) );
        }

        /**
         * @brief adds a section and returns its table
         */
        table&
        add_section( std::string name, std::vector<std::string> columns )
        {
            sections.emplace_back( std::move( name ), table{ std::move( columns ), {} } );
            return sections.back().second;
        }
    };

    namespace detail
    {
        inline std::string
        trim( std::string const& s )
        {
            std::size_t const first = s.find_first_not_of( " \t\r" );
            if ( first == std::string::npos )
            {
                return "";
            }
            std::size_t const last = s.find_last_not_of( " \t\r" );
            return s.substr( first, last - first + 1 );
        }

        inline std::vector<std::string>
        split( std::string const& line )
        {
            std::vector<std::string> fields;
            std::stringstream stream( line );
            std::string field;
            while ( std::getline( stream, field, ',' ) )
            {
                fields.push_back( trim( field ) );
            }
            return fields;
        }

        inline double
        parse_number( std::string const& field, std::string const& context )
        {
            char* end          = nullptr;
            double const value = std::strtod( field.c_str(), &end );
            if ( field.empty() || end != field.c_str() + field.size() )
            {
                throw std::runtime_error( "cannot read number '" + field + "' (" + context + ")" );
            }
            return value;
        }

        /**
         * @brief formats a number with 17 significant digits, which reads back exactly
         */
        inline std::string
        format_number( double value )
        {
            char buffer[32];
            std::snprintf( buffer, sizeof( buffer ), "%.17g", value );
            return std::string( buffer );
        }
    } // namespace detail

    /**
     * @brief reads a reference file
     *
     * @param path path of the file
     * @throws std::runtime_error if the file cannot be opened or is malformed
     */
    inline reference_data
    read_reference_data( std::filesystem::path const& path )
    {
        std::ifstream file( path );
        if ( !file )
        {
            throw std::runtime_error( "cannot open reference file " + path.string() );
        }

        reference_data data;
        table* current        = nullptr;
        bool expecting_header = false;
        std::size_t line_no   = 0;
        std::string line;

        while ( std::getline( file, line ) )
        {
            ++line_no;
            std::string const context = path.filename().string() + ":" + std::to_string( line_no );
            std::string const content = detail::trim( line );

            if ( content.empty() )
            {
                continue;
            }

            if ( content.front() == '#' )
            {
                std::string const entry = detail::trim( content.substr( 1 ) );
                std::size_t const equal = entry.find( " = " );
                if ( equal == std::string::npos )
                {
                    throw std::runtime_error( "metadata line without ' = ' (" + context + ")" );
                }
                data.add_meta( entry.substr( 0, equal ), entry.substr( equal + 3 ) );
                continue;
            }

            if ( content.rfind( "section ", 0 ) == 0 )
            {
                current          = &data.add_section( detail::trim( content.substr( 8 ) ), {} );
                expecting_header = true;
                continue;
            }

            if ( current == nullptr )
            {
                throw std::runtime_error( "data line outside of a section (" + context + ")" );
            }

            if ( expecting_header )
            {
                current->columns = detail::split( content );
                expecting_header = false;
                continue;
            }

            auto const fields = detail::split( content );
            if ( fields.size() != current->columns.size() )
            {
                throw std::runtime_error( "wrong number of fields (" + context + ")" );
            }

            std::vector<double> row;
            row.reserve( fields.size() );
            for ( auto const& field : fields )
            {
                row.push_back( detail::parse_number( field, context ) );
            }
            current->rows.push_back( std::move( row ) );
        }

        return data;
    }

    /**
     * @brief writes a reference file, the exact inverse of `read_reference_data`
     *
     * @param path path of the file (its directory must exist)
     * @param data metadata and tables to write
     */
    inline void
    write_reference_data( std::filesystem::path const& path, reference_data const& data )
    {
        std::ofstream file( path );
        if ( !file )
        {
            throw std::runtime_error( "cannot write reference file " + path.string() );
        }

        for ( auto const& [key, value] : data.metadata )
        {
            file << "# " << key << " = " << value << '\n';
        }

        for ( auto const& [name, tab] : data.sections )
        {
            file << "section " << name << '\n';
            for ( std::size_t i = 0; i < tab.columns.size(); ++i )
            {
                file << ( i == 0 ? "" : "," ) << tab.columns[i];
            }
            file << '\n';
            for ( auto const& row : tab.rows )
            {
                for ( std::size_t i = 0; i < row.size(); ++i )
                {
                    file << ( i == 0 ? "" : "," ) << detail::format_number( row[i] );
                }
                file << '\n';
            }
        }
    }

} // namespace ponio_reference
