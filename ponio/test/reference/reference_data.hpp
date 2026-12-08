// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "json.hpp"

/**
 * @brief Reader and writer of the numerical reference files of the stabilized methods.
 *
 * A reference file is a JSON object with three members:
 *
 * - `metadata`: an object whose values are strings, numbers or booleans;
 * - `steps`: an object with `columns`, the names of the columns, and `rows`, one array of numbers per attempt;
 * - `final_state`: the array of the components of the final state.
 *
 * Every number is written with `%.17g`, so that it reads back exactly as a `double`. Counters, and the acceptance
 * of an attempt (1 or 0), are numbers of the rows. The writer puts up to 4 rows of `steps`, or 4 components of
 * `final_state`, on a line.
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
     * @brief content of a reference file: metadata, attempts and final state
     */
    struct reference_data
    {
        std::vector<std::pair<std::string, json::value>> metadata; // kept in file order
        table steps;                                               // one row per attempt
        std::vector<double> final_state;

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
        json::value const&
        meta_value( std::string const& key ) const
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
         * @brief value of the string metadata entry @p key
         *
         * @throws std::out_of_range if there is no such entry, std::runtime_error if it is not a string
         */
        std::string const&
        meta( std::string const& key ) const
        {
            json::value const& v = meta_value( key );
            if ( v.type != json::value::kind::string )
            {
                throw std::runtime_error( "metadata '" + key + "' is not a string" );
            }
            return v.string;
        }

        /**
         * @brief value of the number metadata entry @p key
         *
         * @throws std::out_of_range if there is no such entry, std::runtime_error if it is not a number
         */
        double
        meta_number( std::string const& key ) const
        {
            json::value const& v = meta_value( key );
            if ( v.type != json::value::kind::number )
            {
                throw std::runtime_error( "metadata '" + key + "' is not a number" );
            }
            return v.number;
        }

        /**
         * @brief value of the boolean metadata entry @p key
         *
         * @throws std::out_of_range if there is no such entry, std::runtime_error if it is not a boolean
         */
        bool
        meta_bool( std::string const& key ) const
        {
            json::value const& v = meta_value( key );
            if ( v.type != json::value::kind::boolean )
            {
                throw std::runtime_error( "metadata '" + key + "' is not a boolean" );
            }
            return v.boolean;
        }

        /**
         * @brief adds a string metadata entry
         */
        void
        add_meta( std::string key, std::string value )
        {
            metadata.emplace_back( std::move( key ), json::value::make_string( std::move( value ) ) );
        }

        /**
         * @brief adds a number metadata entry
         */
        void
        add_meta_number( std::string key, double value )
        {
            metadata.emplace_back( std::move( key ), json::value::make_number( value ) );
        }

        /**
         * @brief adds a boolean metadata entry
         */
        void
        add_meta_bool( std::string key, bool value )
        {
            metadata.emplace_back( std::move( key ), json::value::make_boolean( value ) );
        }
    };

    namespace detail
    {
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

        /**
         * @brief JSON literal of a number
         *
         * @throws std::runtime_error if @p value is infinite or NaN, which JSON cannot represent
         */
        inline std::string
        json_number( double value )
        {
            if ( !std::isfinite( value ) )
            {
                throw std::runtime_error( "cannot write the non-finite number " + format_number( value ) + " in JSON" );
            }
            return format_number( value );
        }

        /**
         * @brief JSON literal of a metadata value
         */
        inline std::string
        json_scalar( json::value const& v )
        {
            switch ( v.type )
            {
                case json::value::kind::string:
                    return json::quote( v.string );
                case json::value::kind::number:
                    return json_number( v.number );
                case json::value::kind::boolean:
                    return v.boolean ? "true" : "false";
                default:
                    throw std::runtime_error( "a metadata value must be a string, a number or a boolean" );
            }
        }

        /**
         * @brief array of numbers of a JSON value
         *
         * @throws std::runtime_error naming @p what if @p v is not an array of numbers
         */
        inline std::vector<double>
        numbers( json::value const& v, std::string const& what )
        {
            if ( v.type != json::value::kind::array )
            {
                throw std::runtime_error( what + " is not an array" );
            }
            std::vector<double> values;
            values.reserve( v.array.size() );
            for ( auto const& x : v.array )
            {
                if ( x.type != json::value::kind::number )
                {
                    throw std::runtime_error( what + " holds a value that is not a number" );
                }
                values.push_back( x.number );
            }
            return values;
        }

        /**
         * @brief member @p key of the object @p v, which must exist and be of type @p type
         */
        inline json::value const&
        member( json::value const& v, char const* key, json::value::kind type, char const* what )
        {
            json::value const* m = v.find( key );
            if ( m == nullptr )
            {
                throw std::runtime_error( std::string( "no member \"" ) + key + "\" in " + what );
            }
            if ( m->type != type )
            {
                throw std::runtime_error( std::string( "member \"" ) + key + "\" of " + what + " has the wrong type" );
            }
            return *m;
        }
    } // namespace detail

    /**
     * @brief reads the content of a reference file from its JSON text
     *
     * @param text   the JSON document
     * @param origin name of the document in error messages (a file name)
     * @throws std::runtime_error if the text is not JSON or does not have the layout of a reference file
     */
    inline reference_data
    parse_reference_data( std::string const& text, std::string const& origin = "<reference data>" )
    {
        using kind = json::value::kind;

        json::value const document = json::parse( text, origin );

        try
        {
            if ( document.type != kind::object )
            {
                throw std::runtime_error( "the document is not a JSON object" );
            }
            for ( auto const& key : document.keys )
            {
                if ( key != "metadata" && key != "steps" && key != "final_state" )
                {
                    throw std::runtime_error( "unexpected member \"" + key + "\"" );
                }
            }

            reference_data data;

            json::value const& metadata = detail::member( document, "metadata", kind::object, "the document" );
            for ( std::size_t i = 0; i < metadata.keys.size(); ++i )
            {
                std::string const& key = metadata.keys[i];
                json::value const& v   = metadata.members[i];
                if ( v.type != kind::string && v.type != kind::number && v.type != kind::boolean )
                {
                    throw std::runtime_error( "metadata \"" + key + "\" is not a string, a number or a boolean" );
                }
                data.metadata.emplace_back( key, v );
            }

            json::value const& steps = detail::member( document, "steps", kind::object, "the document" );
            for ( auto const& column : detail::member( steps, "columns", kind::array, "\"steps\"" ).array )
            {
                if ( column.type != kind::string )
                {
                    throw std::runtime_error( "a column name of \"steps\" is not a string" );
                }
                data.steps.columns.push_back( column.string );
            }
            auto const& rows = detail::member( steps, "rows", kind::array, "\"steps\"" ).array;
            for ( std::size_t i = 0; i < rows.size(); ++i )
            {
                std::string const what = "row " + std::to_string( i ) + " of \"steps\"";
                data.steps.rows.push_back( detail::numbers( rows[i], what ) );
                if ( data.steps.rows.back().size() != data.steps.columns.size() )
                {
                    throw std::runtime_error( what + " has " + std::to_string( data.steps.rows.back().size() ) + " values for "
                                              + std::to_string( data.steps.columns.size() ) + " columns" );
                }
            }

            data.final_state = detail::numbers( detail::member( document, "final_state", kind::array, "the document" ), "\"final_state\"" );

            return data;
        }
        catch ( std::runtime_error const& e )
        {
            throw std::runtime_error( std::string( e.what() ) + " (" + origin + ")" );
        }
    }

    /**
     * @brief JSON text of a reference file, the exact inverse of `parse_reference_data`
     */
    inline std::string
    to_json( reference_data const& data )
    {
        constexpr std::size_t per_line = 4; // rows of steps, or components of the final state, on a line

        auto join = []( auto const& values, auto&& format ) -> std::string
        {
            std::string out;
            for ( std::size_t i = 0; i < values.size(); ++i )
            {
                out += ( i == 0 ? "" : ", " ) + format( values[i] );
            }
            return out;
        };
        auto number = []( double x ) -> std::string
        {
            return detail::json_number( x );
        };
        // separator before the item @p i of an array laid out per_line items a line
        auto separator = [&]( std::size_t i, std::string const& indent ) -> std::string
        {
            if ( i == 0 )
            {
                return "\n" + indent;
            }
            return ( i % per_line == 0 ) ? ",\n" + indent : ", ";
        };

        std::string out = "{\n    \"metadata\": {";
        for ( std::size_t i = 0; i < data.metadata.size(); ++i )
        {
            auto const& [key, v] = data.metadata[i];
            out += ( i == 0 ? "\n" : ",\n" ) + std::string( 8, ' ' ) + json::quote( key ) + ": " + detail::json_scalar( v );
        }
        out += "\n    },\n";

        out += "    \"steps\": {\n";
        out += "        \"columns\": [" + join( data.steps.columns, json::quote ) + "],\n";
        out += "        \"rows\": [";
        for ( std::size_t i = 0; i < data.steps.rows.size(); ++i )
        {
            out += separator( i, std::string( 12, ' ' ) ) + "[" + join( data.steps.rows[i], number ) + "]";
        }
        out += "\n        ]\n    },\n";

        out += "    \"final_state\": [";
        for ( std::size_t i = 0; i < data.final_state.size(); ++i )
        {
            out += separator( i, std::string( 8, ' ' ) ) + number( data.final_state[i] );
        }
        out += "\n    ]\n}\n";

        return out;
    }

    /**
     * @brief reads a reference file
     *
     * @param path path of the file
     * @throws std::runtime_error if the file cannot be opened or is malformed
     */
    inline reference_data
    read_reference_data( std::filesystem::path const& path )
    {
        std::ifstream file( path, std::ios::binary );
        if ( !file )
        {
            throw std::runtime_error( "cannot open reference file " + path.string() );
        }
        std::ostringstream text;
        text << file.rdbuf();
        return parse_reference_data( text.str(), path.filename().string() );
    }

    /**
     * @brief writes a reference file, the exact inverse of `read_reference_data`
     *
     * @param path path of the file (its directory must exist)
     * @param data metadata, attempts and final state to write
     */
    inline void
    write_reference_data( std::filesystem::path const& path, reference_data const& data )
    {
        std::string const text = to_json( data );
        std::ofstream file( path, std::ios::binary );
        if ( !file )
        {
            throw std::runtime_error( "cannot write reference file " + path.string() );
        }
        file << text;
    }

} // namespace ponio_reference
