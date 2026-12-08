// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/**
 * @brief Minimal JSON reader for the numerical reference files of the stabilized methods.
 *
 * It reads any document of RFC 8259 into a tree of `value`, keeps the members of an object in file order, and rejects
 * duplicate keys. An object holds its names and its values in two vectors: a `std::pair<std::string, value>` member
 * would need `value` to be complete, which the constexpr destructor of `std::vector` checks in C++20 (clang with
 * libstdc++). Numbers are read with `std::strtod`, so a number written with `%.17g` reads back exactly as a `double`.
 * The files are written by `reference_data.hpp`, which only needs `quote` from here.
 */
namespace ponio_reference::json
{
    /**
     * @brief a JSON value: null, boolean, number, string, array or object
     */
    struct value
    {
        enum class kind
        {
            null,
            boolean,
            number,
            string,
            array,
            object
        };

        kind type     = kind::null;
        bool boolean  = false;
        double number = 0.;
        std::string string;
        std::vector<value> array;      // elements of an array
        std::vector<std::string> keys; // names of the members of an object, in file order
        std::vector<value> members;    // values of the members of an object, in the order of `keys`

        static value
        make_boolean( bool b )
        {
            value v;
            v.type    = kind::boolean;
            v.boolean = b;
            return v;
        }

        static value
        make_number( double x )
        {
            value v;
            v.type   = kind::number;
            v.number = x;
            return v;
        }

        static value
        make_string( std::string s )
        {
            value v;
            v.type   = kind::string;
            v.string = std::move( s );
            return v;
        }

        /**
         * @brief member @p key of an object, or `nullptr` if there is none
         */
        value const*
        find( std::string const& key ) const
        {
            for ( std::size_t i = 0; i < keys.size(); ++i )
            {
                if ( keys[i] == key )
                {
                    return &members[i];
                }
            }
            return nullptr;
        }
    };

    namespace detail
    {
        /**
         * @brief recursive descent parser over the whole text of a document
         */
        class parser
        {
            std::string const& text;
            std::string const& origin;
            std::size_t pos = 0;

          public:

            parser( std::string const& text_, std::string const& origin_ )
                : text( text_ )
                , origin( origin_ )
            {
            }

            value
            document()
            {
                value v = parse_value();
                skip_whitespace();
                if ( pos != text.size() )
                {
                    fail( "unexpected text after the JSON value" );
                }
                return v;
            }

          private:

            [[noreturn]] void
            fail( std::string const& message ) const
            {
                std::size_t line   = 1;
                std::size_t column = 1;
                for ( std::size_t i = 0; i < pos && i < text.size(); ++i )
                {
                    if ( text[i] == '\n' )
                    {
                        ++line;
                        column = 1;
                    }
                    else // ! newline
                    {
                        ++column;
                    }
                }
                throw std::runtime_error( message + " (" + origin + ":" + std::to_string( line ) + ":" + std::to_string( column ) + ")" );
            }

            void
            skip_whitespace()
            {
                while ( pos < text.size() && ( text[pos] == ' ' || text[pos] == '\t' || text[pos] == '\n' || text[pos] == '\r' ) )
                {
                    ++pos;
                }
            }

            void
            expect( char c )
            {
                skip_whitespace();
                if ( pos >= text.size() || text[pos] != c )
                {
                    fail( std::string( "expected '" ) + c + "'" );
                }
                ++pos;
            }

            // consumes @p c if it is the next character after whitespace
            bool
            accept( char c )
            {
                skip_whitespace();
                if ( pos < text.size() && text[pos] == c )
                {
                    ++pos;
                    return true;
                }
                return false;
            }

            value
            parse_value()
            {
                skip_whitespace();
                if ( pos >= text.size() )
                {
                    fail( "unexpected end of the document" );
                }

                char const c = text[pos];
                if ( c == '{' )
                {
                    return parse_object();
                }
                if ( c == '[' )
                {
                    return parse_array();
                }
                if ( c == '"' )
                {
                    return value::make_string( parse_string() );
                }
                if ( c == '-' || ( c >= '0' && c <= '9' ) )
                {
                    return value::make_number( parse_number() );
                }
                if ( text.compare( pos, 4, "true" ) == 0 )
                {
                    pos += 4;
                    return value::make_boolean( true );
                }
                if ( text.compare( pos, 5, "false" ) == 0 )
                {
                    pos += 5;
                    return value::make_boolean( false );
                }
                if ( text.compare( pos, 4, "null" ) == 0 )
                {
                    pos += 4;
                    return value();
                }
                fail( "unexpected character" );
            }

            value
            parse_object()
            {
                value v;
                v.type = value::kind::object;
                expect( '{' );
                if ( accept( '}' ) )
                {
                    return v;
                }
                do
                {
                    skip_whitespace();
                    if ( pos >= text.size() || text[pos] != '"' )
                    {
                        fail( "expected a member name" );
                    }
                    std::size_t const key_pos = pos;
                    std::string key           = parse_string();
                    if ( v.find( key ) != nullptr )
                    {
                        pos = key_pos;
                        fail( "duplicate member \"" + key + "\"" );
                    }
                    expect( ':' );
                    v.keys.push_back( std::move( key ) );
                    v.members.push_back( parse_value() );
                } while ( accept( ',' ) );
                expect( '}' );
                return v;
            }

            value
            parse_array()
            {
                value v;
                v.type = value::kind::array;
                expect( '[' );
                if ( accept( ']' ) )
                {
                    return v;
                }
                do
                {
                    v.array.push_back( parse_value() );
                } while ( accept( ',' ) );
                expect( ']' );
                return v;
            }

            // reads the 4 hexadecimal digits of a \u escape
            unsigned
            parse_hex4()
            {
                if ( pos + 4 > text.size() )
                {
                    fail( "truncated \\u escape" );
                }
                unsigned code = 0;
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    char const h = text[pos++];
                    code *= 16;
                    if ( h >= '0' && h <= '9' )
                    {
                        code += static_cast<unsigned>( h - '0' );
                    }
                    else if ( h >= 'a' && h <= 'f' )
                    {
                        code += static_cast<unsigned>( h - 'a' + 10 );
                    }
                    else if ( h >= 'A' && h <= 'F' )
                    {
                        code += static_cast<unsigned>( h - 'A' + 10 );
                    }
                    else // ! hexadecimal digit
                    {
                        --pos;
                        fail( "invalid \\u escape" );
                    }
                }
                return code;
            }

            static void
            append_utf8( std::string& s, unsigned code )
            {
                if ( code < 0x80 )
                {
                    s += static_cast<char>( code );
                }
                else if ( code < 0x800 )
                {
                    s += static_cast<char>( 0xC0 | ( code >> 6 ) );
                    s += static_cast<char>( 0x80 | ( code & 0x3F ) );
                }
                else if ( code < 0x10000 )
                {
                    s += static_cast<char>( 0xE0 | ( code >> 12 ) );
                    s += static_cast<char>( 0x80 | ( ( code >> 6 ) & 0x3F ) );
                    s += static_cast<char>( 0x80 | ( code & 0x3F ) );
                }
                else // code < 0x110000
                {
                    s += static_cast<char>( 0xF0 | ( code >> 18 ) );
                    s += static_cast<char>( 0x80 | ( ( code >> 12 ) & 0x3F ) );
                    s += static_cast<char>( 0x80 | ( ( code >> 6 ) & 0x3F ) );
                    s += static_cast<char>( 0x80 | ( code & 0x3F ) );
                }
            }

            std::string
            parse_string()
            {
                ++pos; // opening quote
                std::string s;
                while ( true )
                {
                    if ( pos >= text.size() )
                    {
                        fail( "unterminated string" );
                    }
                    char const c = text[pos];
                    if ( c == '"' )
                    {
                        ++pos;
                        return s;
                    }
                    if ( static_cast<unsigned char>( c ) < 0x20 )
                    {
                        fail( "control character in a string" );
                    }
                    if ( c != '\\' )
                    {
                        s += c;
                        ++pos;
                        continue;
                    }

                    // escape sequence
                    ++pos;
                    if ( pos >= text.size() )
                    {
                        fail( "unterminated string" );
                    }
                    char const e = text[pos++];
                    switch ( e )
                    {
                        case '"':
                            s += '"';
                            break;
                        case '\\':
                            s += '\\';
                            break;
                        case '/':
                            s += '/';
                            break;
                        case 'b':
                            s += '\b';
                            break;
                        case 'f':
                            s += '\f';
                            break;
                        case 'n':
                            s += '\n';
                            break;
                        case 'r':
                            s += '\r';
                            break;
                        case 't':
                            s += '\t';
                            break;
                        case 'u':
                        {
                            unsigned code = parse_hex4();
                            // a character outside the basic multilingual plane is written as a surrogate pair
                            if ( code >= 0xD800 && code < 0xDC00 )
                            {
                                if ( text.compare( pos, 2, "\\u" ) != 0 )
                                {
                                    fail( "unpaired surrogate in \\u escape" );
                                }
                                pos += 2;
                                unsigned const low = parse_hex4();
                                if ( low < 0xDC00 || low >= 0xE000 )
                                {
                                    fail( "unpaired surrogate in \\u escape" );
                                }
                                code = 0x10000 + ( ( code - 0xD800 ) << 10 ) + ( low - 0xDC00 );
                            }
                            else if ( code >= 0xDC00 && code < 0xE000 )
                            {
                                fail( "unpaired surrogate in \\u escape" );
                            }
                            append_utf8( s, code );
                            break;
                        }
                        default:
                            --pos;
                            fail( "invalid escape sequence" );
                    }
                }
            }

            // checks the grammar of RFC 8259, then converts with strtod
            double
            parse_number()
            {
                std::size_t const start = pos;
                auto is_digit           = [&]( std::size_t i ) -> bool
                {
                    return i < text.size() && text[i] >= '0' && text[i] <= '9';
                };
                auto digits = [&]()
                {
                    if ( !is_digit( pos ) )
                    {
                        fail( "invalid number" );
                    }
                    while ( is_digit( pos ) )
                    {
                        ++pos;
                    }
                };

                if ( text[pos] == '-' )
                {
                    ++pos;
                }
                if ( pos < text.size() && text[pos] == '0' )
                {
                    ++pos;
                }
                else // ! leading zero
                {
                    digits();
                }
                if ( pos < text.size() && text[pos] == '.' )
                {
                    ++pos;
                    digits();
                }
                if ( pos < text.size() && ( text[pos] == 'e' || text[pos] == 'E' ) )
                {
                    ++pos;
                    if ( pos < text.size() && ( text[pos] == '+' || text[pos] == '-' ) )
                    {
                        ++pos;
                    }
                    digits();
                }

                std::string const literal = text.substr( start, pos - start );
                char* end                 = nullptr;
                double const x            = std::strtod( literal.c_str(), &end );
                if ( end != literal.c_str() + literal.size() )
                {
                    pos = start;
                    fail( "invalid number" );
                }
                return x;
            }
        };
    } // namespace detail

    /**
     * @brief parses a JSON document
     *
     * @param text   the whole document
     * @param origin name of the document in error messages (a file name)
     * @throws std::runtime_error with the line and column of the first error
     */
    inline value
    parse( std::string const& text, std::string const& origin = "<json>" )
    {
        return detail::parser( text, origin ).document();
    }

    /**
     * @brief JSON string literal of @p s, with its quotes and escapes
     */
    inline std::string
    quote( std::string const& s )
    {
        std::string out = "\"";
        for ( char const c : s )
        {
            switch ( c )
            {
                case '"':
                    out += "\\\"";
                    break;
                case '\\':
                    out += "\\\\";
                    break;
                case '\n':
                    out += "\\n";
                    break;
                case '\t':
                    out += "\\t";
                    break;
                default:
                    if ( static_cast<unsigned char>( c ) < 0x20 )
                    {
                        char buffer[8];
                        std::snprintf( buffer, sizeof( buffer ), "\\u%04x", static_cast<unsigned>( c ) );
                        out += buffer;
                    }
                    else // ! control character
                    {
                        out += c;
                    }
            }
        }
        out += '"';
        return out;
    }

} // namespace ponio_reference::json
