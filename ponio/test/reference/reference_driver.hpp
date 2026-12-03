// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <ponio/method.hpp>

#include "reference_data.hpp"

/**
 * @brief Driver shared by the generators of reference data and by the tests that compare to them.
 *
 * The driver does not use `ponio::solve` nor `ponio::solver_range`: their handling of the last step changed
 * between the sources (PR #109 predates it), and they do not expose rejected attempts. It calls
 * `ponio::make_method` and the call operator of `ponio::method`, which have the same interface in every source,
 * with the following rule:
 *
 * - an attempt starts at \f$t\f$ with step \f$\Delta t\f$; if \f$t + \Delta t(1 + 10^{-6}) \geq t_{end}\f$,
 *   the attempt is shortened to \f$\Delta t = t_{end} - t\f$ (same rule as `ponio::detail::step_reaches`);
 * - after the call, the new current state is the one the method left in its output argument, whether the attempt
 *   was accepted or rejected (all methods swap or copy \f$u^n\f$ there on a rejection);
 * - an accepted attempt moves the time; the last accepted attempt sets it to \f$t_{end}\f$ exactly;
 * - an adaptive method proposes the next step in its time step argument; a fixed step method keeps its step.
 */
namespace ponio_reference
{
    /**
     * @brief number of calls to each user function during one attempt
     *
     * A counter counts calls to the user function itself, not what the method declares in its `iteration_info`:
     * the spectral radius estimation is counted, a cached value is not.
     */
    struct eval_counters
    {
        std::size_t D     = 0; /**< full diffusion operator \f$F_D\f$ */
        std::size_t R     = 0; /**< reaction operator \f$F_R\f$ */
        std::size_t A     = 0; /**< advection operator \f$F_A\f$ */
        std::size_t fast  = 0; /**< fast operator of a multirate split */
        std::size_t slow  = 0; /**< slow operator of a multirate split */
        std::size_t jac_R = 0; /**< Jacobian of the reaction \f$\partial_u F_R\f$ */

        void
        reset()
        {
            *this = eval_counters{};
        }
    };

    /**
     * @brief record of one attempted step
     */
    struct attempt_record
    {
        double t;             /**< time at the beginning of the attempt */
        double dt;            /**< step of the attempt */
        bool accepted;        /**< `info().success` after the attempt */
        std::size_t n_stages; /**< `info().number_of_stages` after the attempt */
        eval_counters n_eval; /**< number of calls to each user function */
        double err;           /**< `info().error` after the attempt (0 for a fixed step method) */
    };

    /**
     * @brief result of one run: all attempts and the final state
     */
    struct run_result
    {
        std::vector<attempt_record> attempts;
        std::vector<double> final_state;
    };

    /**
     * @brief copies a state (scalar or range) into a vector of doubles
     */
    template <typename state_t>
    std::vector<double>
    to_vector( state_t const& u )
    {
        if constexpr ( std::is_arithmetic_v<state_t> )
        {
            return { static_cast<double>( u ) };
        }
        else
        {
            std::vector<double> values;
            for ( auto const& x : u )
            {
                values.push_back( static_cast<double>( x ) );
            }
            return values;
        }
    }

    /**
     * @brief maximum norm of a vector
     */
    inline double
    max_norm( std::vector<double> const& u )
    {
        double norm = 0.;
        for ( double const x : u )
        {
            norm = std::max( norm, std::abs( x ) );
        }
        return norm;
    }

    /**
     * @brief maximum norm of the difference of two vectors of the same size
     */
    inline double
    max_distance( std::vector<double> const& u, std::vector<double> const& v )
    {
        if ( u.size() != v.size() )
        {
            throw std::invalid_argument( "states of different sizes" );
        }
        double norm = 0.;
        for ( std::size_t i = 0; i < u.size(); ++i )
        {
            norm = std::max( norm, std::abs( u[i] - v[i] ) );
        }
        return norm;
    }

    /**
     * @brief runs a ponio algorithm from \f$t_0\f$ to \f$t_{end}\f$ and records every attempt
     *
     * @param algorithm algorithm (as returned by a ponio factory)
     * @param pb        problem, built from functions that increment @p counters
     * @param u0        initial state
     * @param t0        initial time
     * @param t_end     final time
     * @param dt0       first step (the step of every attempt for a fixed step method)
     * @param counters  counters incremented by the functions of @p pb
     */
    template <typename algorithm_t, typename problem_t, typename state_t>
    run_result
    run_method( algorithm_t const& algorithm, problem_t& pb, state_t const& u0, double t0, double t_end, double dt0, eval_counters& counters )
    {
        static constexpr std::size_t max_attempts = 100000;

        auto meth                  = ::ponio::make_method<double>( algorithm, u0 );
        constexpr bool is_adaptive = decltype( meth )::is_embedded;

        run_result result;

        // stepping variables:
        // | variable | mathematic representation                                         |
        // |----------|-------------------------------------------------------------------|
        // | tn       | $t^n$, moved by the method on an accepted attempt                 |
        // | dt       | $\Delta t$ of the next attempt                                    |
        // | un       | $u^n$                                                             |
        // | u_np1    | $u^{n+1}$ left by the method, $u^n$ again on a rejected attempt   |
        // | dt_step  | step given to the method; an adaptive method returns the next one |

        double tn     = t0;
        double dt     = dt0;
        state_t un    = u0;
        state_t u_np1 = u0;

        while ( tn < t_end )
        {
            if ( result.attempts.size() >= max_attempts )
            {
                throw std::runtime_error( "too many attempts" );
            }
            if ( !( dt > 0. ) || dt < 1e-14 * std::max( 1., std::abs( t_end ) ) )
            {
                throw std::runtime_error( "time step too small" );
            }

            // the last attempt is shortened to end on t_end, as in ponio::detail::step_reaches
            bool const last      = tn + dt * ( 1. + 1e-6 ) >= t_end;
            double const t_start = tn;
            double dt_step       = last ? t_end - tn : dt;
            double const dt_try  = dt_step;

            counters.reset();
            meth( pb, tn, un, dt_step, u_np1 );

            auto const& info    = meth.info();
            bool const accepted = info.success;

            if ( accepted && tn != t_start + dt_try )
            {
                // a method may shorten the step internally (more than 200 ROCK2 stages for instance): the recorded step would
                // then be wrong, so a reference configuration must avoid it
                throw std::runtime_error( "the method changed the step of an accepted attempt" );
            }

            result.attempts.push_back(
                attempt_record{ t_start, dt_try, accepted, info.number_of_stages, counters, static_cast<double>( info.error ) } );

            // u_np1 becomes the current state, whether the attempt was accepted or not
            std::swap( un, u_np1 );

            if ( accepted && last )
            {
                tn = t_end;
            }

            if constexpr ( is_adaptive )
            {
                dt = dt_step;
            }
            else // ! is_adaptive
            {
                if ( !accepted )
                {
                    throw std::runtime_error( "a fixed step method rejected a step" );
                }
            }
        }

        result.final_state = to_vector( un );
        return result;
    }

    /**
     * @brief classical RK4 with a constant step, used to compute fine reference solutions
     *
     * @param f       autonomous right hand side, called as `f( u, du )`
     * @param u0      initial state
     * @param t0      initial time
     * @param t_end   final time
     * @param n_steps number of steps
     */
    template <typename rhs_t, typename state_t>
    state_t
    rk4( rhs_t&& f, state_t const& u0, double t0, double t_end, std::size_t n_steps )
    {
        double const h = ( t_end - t0 ) / static_cast<double>( n_steps );

        state_t u     = u0;
        state_t k_1   = u0;
        state_t k_2   = u0;
        state_t k_3   = u0;
        state_t k_4   = u0;
        state_t u_tmp = u0;

        // for n=0, ..., n_steps-1
        for ( std::size_t n = 0; n < n_steps; ++n )
        {
            // k_1 = f( u^n )
            f( u, k_1 );

            // k_2 = f( u^n + h/2 k_1 )
            u_tmp = u + ( 0.5 * h ) * k_1;
            f( u_tmp, k_2 );

            // k_3 = f( u^n + h/2 k_2 )
            u_tmp = u + ( 0.5 * h ) * k_2;
            f( u_tmp, k_3 );

            // k_4 = f( u^n + h k_3 )
            u_tmp = u + h * k_3;
            f( u_tmp, k_4 );

            // u^{n+1} = u^n + h/6 ( k_1 + 2 k_2 + 2 k_3 + k_4 )
            u = u + ( h / 6. ) * ( k_1 + 2. * k_2 + 2. * k_3 + k_4 );
        }

        return u;
    }

    /**
     * @brief fine reference solution at the final time and an estimate of its accuracy
     */
    struct fine_solution
    {
        std::vector<double> state;
        double relative_accuracy; /**< relative distance to the same computation with half the step (or 0 if exact) */
        std::string description;
    };

    /**
     * @brief RK4 solution with @p n_steps and @p 2 n_steps steps; returns the finer one
     */
    template <typename rhs_t, typename state_t>
    fine_solution
    rk4_fine_solution( rhs_t&& f, state_t const& u0, double t0, double t_end, std::size_t n_steps )
    {
        auto const coarse = to_vector( rk4( f, u0, t0, t_end, n_steps ) );
        auto const fine   = to_vector( rk4( f, u0, t0, t_end, 2 * n_steps ) );
        return { fine, max_distance( coarse, fine ) / max_norm( fine ), "RK4 with " + std::to_string( 2 * n_steps ) + " steps" };
    }

    /**
     * @brief description of a test case
     */
    struct reference_case
    {
        std::string id;
        std::string problem;    /**< one line description of the problem */
        std::string state_type; /**< C++ type of the state */
        double t0;
        double t_end;
        std::size_t order_levels; /**< number of step sizes of the order check (each one half of the previous one) */
        std::function<fine_solution()> fine;
    };

    /**
     * @brief description of one run (a method on a case) and the function that performs it
     */
    struct reference_run
    {
        std::string case_id;
        std::string method_id;
        std::string factory; /**< C++ expression that builds the algorithm */
        std::size_t order;
        bool adaptive;
        double dt0;
        double abs_tol; /**< absolute tolerance of an adaptive run */
        double rel_tol; /**< relative tolerance of an adaptive run */
        bool has_reaction;
        std::vector<std::pair<std::string, std::string>> metadata;                       /**< run specific metadata */
        std::function<run_result( double dt0, double abs_tol, double rel_tol )> execute; /**< performs the run */
        std::size_t coarser_levels = 0; /**< the order check of a fixed step run starts from dt0 * 2^coarser_levels */
    };

    /**
     * @brief names of the columns of the steps section
     */
    inline std::vector<std::string>
    step_columns( bool has_reaction )
    {
        std::vector<std::string> columns =
            { "t", "dt", "accepted", "n_stages", "n_eval_D", "n_eval_R", "n_eval_A", "n_eval_fast", "n_eval_slow", "err" };
        if ( has_reaction )
        {
            columns.emplace_back( "n_jac_R" );
        }
        return columns;
    }

    /**
     * @brief builds the content of the reference file of a run
     */
    inline reference_data
    make_reference_data( std::string const& source,
        std::string const& source_commit,
        std::string const& generator,
        reference_case const& c,
        reference_run const& r,
        run_result const& result )
    {
        using detail::format_number;

        reference_data data;
        data.add_meta( "format", "ponio-stabilized-reference 1" );
        data.add_meta( "case", c.id );
        data.add_meta( "method", r.method_id );
        data.add_meta( "source", source );
        data.add_meta( "source_commit", source_commit );
        data.add_meta( "generator", generator );
        data.add_meta( "problem", c.problem );
        data.add_meta( "state_type", c.state_type );
        data.add_meta( "factory", r.factory );
        data.add_meta( "order", std::to_string( r.order ) );
        data.add_meta( "t0", format_number( c.t0 ) );
        data.add_meta( "t_end", format_number( c.t_end ) );
        data.add_meta( "adaptive", r.adaptive ? "1" : "0" );
        data.add_meta( "dt0", format_number( r.dt0 ) );
        if ( r.adaptive )
        {
            data.add_meta( "abs_tol", format_number( r.abs_tol ) );
            data.add_meta( "rel_tol", format_number( r.rel_tol ) );
        }
        for ( auto const& [key, value] : r.metadata )
        {
            data.add_meta( key, value );
        }

        auto& steps = data.add_section( "steps", step_columns( r.has_reaction ) );
        for ( auto const& a : result.attempts )
        {
            std::vector<double> row = { a.t,
                a.dt,
                a.accepted ? 1. : 0.,
                static_cast<double>( a.n_stages ),
                static_cast<double>( a.n_eval.D ),
                static_cast<double>( a.n_eval.R ),
                static_cast<double>( a.n_eval.A ),
                static_cast<double>( a.n_eval.fast ),
                static_cast<double>( a.n_eval.slow ),
                a.err };
            if ( r.has_reaction )
            {
                row.push_back( static_cast<double>( a.n_eval.jac_R ) );
            }
            steps.rows.push_back( std::move( row ) );
        }

        auto& state = data.add_section( "final_state", { "u" } );
        for ( double const x : result.final_state )
        {
            state.rows.push_back( { x } );
        }

        return data;
    }

    /**
     * @brief outcome of the comparison of a run with a reference file
     */
    struct comparison
    {
        std::string first_difference;    /**< empty if the attempts match, otherwise a description of the first mismatch */
        double state_distance      = 0.; /**< \f$\|u - u_{ref}\|_\infty\f$ of the final states */
        double state_norm          = 0.; /**< \f$\|u_{ref}\|_\infty\f$ */
        double max_dt_relative_gap = 0.; /**< largest relative gap between the steps of two matching attempts */
    };

    /**
     * @brief compares a run with a reference file
     *
     * The attempts match when they are as many, with the same acceptance, number of stages and number of calls to each user
     * function, and with steps equal to @p dt_tolerance in relative value (relative to \f$t_{end} - t_0\f$ for the last attempt,
     * shortened to end on \f$t_{end}\f$). The final states are measured, not judged: the caller
     * chooses the tolerance (\f$10^{-12}\f$ relative in the design of the refactoring).
     *
     * @param result       run to check
     * @param ref          content of the reference file
     * @param dt_tolerance relative tolerance on the steps
     */
    inline comparison
    compare_to_reference( run_result const& result, reference_data const& ref, double dt_tolerance = 1e-10 )
    {
        comparison c;
        auto const& steps = ref.section( "steps" );

        if ( result.attempts.size() != steps.rows.size() )
        {
            c.first_difference = std::to_string( result.attempts.size() ) + " attempts instead of " + std::to_string( steps.rows.size() );
        }

        std::size_t const n = std::min( result.attempts.size(), steps.rows.size() );
        for ( std::size_t i = 0; i < n && c.first_difference.empty(); ++i )
        {
            auto const& a = result.attempts[i];

            auto differs = [&]( std::string const& name, double value ) -> bool
            {
                if ( value != steps.at( i, name ) )
                {
                    c.first_difference = "attempt " + std::to_string( i ) + ": " + name + " = " + detail::format_number( value )
                                       + " instead of " + detail::format_number( steps.at( i, name ) );
                    return true;
                }
                return false;
            };

            if ( differs( "accepted", a.accepted ? 1. : 0. ) || differs( "n_stages", static_cast<double>( a.n_stages ) )
                 || differs( "n_eval_D", static_cast<double>( a.n_eval.D ) ) || differs( "n_eval_R", static_cast<double>( a.n_eval.R ) )
                 || differs( "n_eval_A", static_cast<double>( a.n_eval.A ) ) || differs( "n_eval_fast", static_cast<double>( a.n_eval.fast ) )
                 || differs( "n_eval_slow", static_cast<double>( a.n_eval.slow ) ) )
            {
                break;
            }
            if ( steps.has_column( "n_jac_R" ) && differs( "n_jac_R", static_cast<double>( a.n_eval.jac_R ) ) )
            {
                break;
            }

            // the last attempt is shortened to t_end - t: its step inherits the absolute rounding error of t, so its gap is
            // measured relative to the time span
            double const dt_ref   = steps.at( i, "dt" );
            double const scale    = ( i + 1 == steps.rows.size() ) ? std::abs( ref.meta_number( "t_end" ) - ref.meta_number( "t0" ) )
                                                                   : std::abs( dt_ref );
            double const gap      = std::abs( a.dt - dt_ref ) / scale;
            c.max_dt_relative_gap = std::max( c.max_dt_relative_gap, gap );
            if ( gap > dt_tolerance )
            {
                c.first_difference = "attempt " + std::to_string( i ) + ": dt = " + detail::format_number( a.dt ) + " instead of "
                                   + detail::format_number( dt_ref );
            }
        }

        auto const reference_state = ref.section( "final_state" ).column( "u" );
        if ( reference_state.size() != result.final_state.size() )
        {
            if ( c.first_difference.empty() )
            {
                c.first_difference = "final state of size " + std::to_string( result.final_state.size() ) + " instead of "
                                   + std::to_string( reference_state.size() );
            }
            c.state_distance = std::numeric_limits<double>::infinity();
            return c;
        }
        c.state_distance = max_distance( result.final_state, reference_state );
        c.state_norm     = max_norm( reference_state );
        return c;
    }

    /**
     * @brief prints the order check of one run: errors to the fine solution for decreasing steps (or tolerances)
     *
     * @return false if the observed behaviour is not consistent with the announced order
     */
    inline bool
    check_order( reference_case const& c, reference_run const& r, fine_solution const& fine )
    {
        // a fixed step error is relative to the solution, even when it is tiny (case `lin`); an adaptive error is driven by the
        // absolute tolerance once the solution falls below abs_tol / rel_tol, so it is measured relative to max(|u|, abs_tol / rel_tol)
        double const error_scale = r.adaptive ? std::max( max_norm( fine.state ), r.abs_tol / r.rel_tol ) : max_norm( fine.state );

        std::vector<double> parameters;
        std::vector<double> errors;
        std::vector<std::size_t> attempts;

        std::size_t const levels = r.adaptive ? 3 : c.order_levels + r.coarser_levels;
        for ( std::size_t k = 0; k < levels; ++k )
        {
            double const factor     = r.adaptive ? std::pow( 10., -static_cast<double>( k ) )
                                                 : std::pow( 2., static_cast<double>( r.coarser_levels ) - static_cast<double>( k ) );
            double const dt0        = r.adaptive ? r.dt0 : r.dt0 * factor;
            double const tol_factor = r.adaptive ? factor : 1.;

            auto const result = r.execute( dt0, r.abs_tol * tol_factor, r.rel_tol * tol_factor );
            parameters.push_back( r.adaptive ? r.rel_tol * tol_factor : dt0 );
            errors.push_back( max_distance( result.final_state, fine.state ) / error_scale );
            attempts.push_back( result.attempts.size() );
        }

        bool ok = true;
        std::printf( "%s %s (order %zu, %s)\n", c.id.c_str(), r.method_id.c_str(), r.order, r.adaptive ? "adaptive" : "fixed step" );
        for ( std::size_t k = 0; k < levels; ++k )
        {
            std::printf( "    %s = %-12.4e attempts = %-6zu relative error = %-12.4e",
                r.adaptive ? "rel_tol" : "dt     ",
                parameters[k],
                attempts[k],
                errors[k] );
            if ( k > 0 )
            {
                double const slope = std::log( errors[k - 1] / errors[k] ) / std::log( parameters[k - 1] / parameters[k] );
                std::printf( " slope = %6.3f", slope );
            }
            std::printf( "\n" );
        }

        // the last slope is measured where the error is still well above the accuracy of the fine solution and above the
        // accumulation of round-off errors (100 epsilon per attempt)
        auto floor = [&]( std::size_t k ) -> double
        {
            return std::max( 100. * fine.relative_accuracy,
                100. * std::numeric_limits<double>::epsilon() * static_cast<double>( std::max<std::size_t>( attempts[k], 1 ) ) );
        };
        std::size_t last = levels - 1;
        while ( last > 0 && errors[last] < floor( last ) )
        {
            --last;
        }

        if ( r.adaptive )
        {
            // tolerance proportionality: the error decreases with the tolerance, by at least a factor 2 per decade
            for ( std::size_t k = 1; k <= last; ++k )
            {
                ok = ok && ( errors[k] < 0.5 * errors[k - 1] );
            }
            std::printf( "    verdict: %s (error decreases with the tolerance)\n", ok ? "OK" : "NOT CONSISTENT" );
        }
        else // ! r.adaptive
        {
            if ( last == 0 )
            {
                std::printf( "    verdict: error below the accuracy of the fine solution\n" );
                return true;
            }
            double const slope = std::log( errors[last - 1] / errors[last] ) / std::log( parameters[last - 1] / parameters[last] );
            ok                 = slope > static_cast<double>( r.order ) - 0.35;
            std::printf( "    verdict: %s (last slope %.3f, announced order %zu)\n", ok ? "OK" : "NOT CONSISTENT", slope, r.order );
        }
        return ok;
    }

    /**
     * @brief command line of a C++ generator
     *
     * `gen_<source> --output <dir> --source-commit <sha> [--case <id>]... [--check-order]`
     *
     * Without `--case`, every case of the generator runs. With `--check-order`, the generator writes no file and
     * prints the order check of every selected run instead.
     */
    inline int
    generator_main( int argc,
        char** argv,
        std::string const& source,
        std::string const& generator,
        std::vector<reference_case> const& cases,
        std::vector<reference_run> const& runs,
        std::size_t max_cases_per_process = 0 )
    {
        try
        {
            std::filesystem::path output = ".";
            std::string source_commit    = "unknown";
            std::vector<std::string> selected;
            bool order_check = false;

            for ( int i = 1; i < argc; ++i )
            {
                std::string const arg = argv[i];
                auto next             = [&]() -> std::string
                {
                    if ( i + 1 >= argc )
                    {
                        throw std::invalid_argument( "missing value after " + arg );
                    }
                    return argv[++i];
                };

                if ( arg == "--output" )
                {
                    output = next();
                }
                else if ( arg == "--source-commit" )
                {
                    source_commit = next();
                }
                else if ( arg == "--case" )
                {
                    selected.push_back( next() );
                }
                else if ( arg == "--check-order" )
                {
                    order_check = true;
                }
                else
                {
                    throw std::invalid_argument( "unknown argument " + arg );
                }
            }

            if ( selected.empty() )
            {
                for ( auto const& c : cases )
                {
                    selected.push_back( c.id );
                }
            }
            if ( max_cases_per_process != 0 && selected.size() > max_cases_per_process )
            {
                throw std::invalid_argument(
                    "this generator runs at most " + std::to_string( max_cases_per_process ) + " case per process, select it with --case" );
            }

            bool all_ok = true;
            for ( auto const& id : selected )
            {
                auto const it = std::find_if( cases.begin(),
                    cases.end(),
                    [&]( auto const& c ) -> bool
                    {
                        return c.id == id;
                    } );
                if ( it == cases.end() )
                {
                    throw std::invalid_argument( "unknown case " + id );
                }
                auto const& c = *it;

                if ( order_check )
                {
                    auto const fine = c.fine();
                    std::printf( "== %s: fine solution %s, relative accuracy %.2e\n",
                        c.id.c_str(),
                        fine.description.c_str(),
                        fine.relative_accuracy );
                    for ( auto const& r : runs )
                    {
                        if ( r.case_id == c.id )
                        {
                            all_ok = check_order( c, r, fine ) && all_ok;
                        }
                    }
                    continue;
                }

                std::filesystem::create_directories( output );
                for ( auto const& r : runs )
                {
                    if ( r.case_id != c.id )
                    {
                        continue;
                    }
                    auto const result = r.execute( r.dt0, r.abs_tol, r.rel_tol );
                    auto const path   = output / ( c.id + "_" + r.method_id + ".csv" );
                    write_reference_data( path, make_reference_data( source, source_commit, generator, c, r, result ) );
                    std::printf( "%s: %zu attempts\n", path.string().c_str(), result.attempts.size() );
                }
            }

            if ( order_check )
            {
                std::printf( "order check: %s\n", all_ok ? "all runs consistent" : "SOME RUNS NOT CONSISTENT" );
            }
            return all_ok ? 0 : 1;
        }
        catch ( std::exception const& e )
        {
            std::cerr << "error: " << e.what() << '\n';
            return 2;
        }
    }

} // namespace ponio_reference
