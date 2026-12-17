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
#include <valarray>
#include <vector>

#include <ponio/observer.hpp>
#include <ponio/runge_kutta.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>

#include "run_data.hpp"

/**
 * @brief Driver of the generators of reference data: runs a method, records its attempts and writes them in a run file.
 *
 * The driver steps with `ponio::make_solver_range` of the source it is built against, so the last step and the sum
 * of the steps follow the rules of that source: PR #109 predates the last step rule of `ponio::detail::step_reaches`
 * (PR #112), PR #107 and PR #109 predate the compensated sum of the steps (PR #122). One increment of the iterator
 * is one attempt:
 *
 * - it starts at the time of the current solution with its step, shortened by the solver to end on \f$t_{end}\f$;
 * - an accepted attempt moves the time, a rejected one keeps it;
 * - an adaptive method proposes the next step, a fixed step method keeps its step.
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
        std::valarray<double> final_state;
    };

    /**
     * @brief copies a state (scalar or range) into a valarray of doubles
     */
    template <typename state_t>
    std::valarray<double>
    to_valarray( state_t const& u )
    {
        if constexpr ( std::is_arithmetic_v<state_t> )
        {
            return { static_cast<double>( u ) };
        }
        else
        {
            std::valarray<double> values( static_cast<std::size_t>( u.size() ) );
            std::size_t i = 0;
            for ( auto const& x : u )
            {
                values[i++] = static_cast<double>( x );
            }
            return values;
        }
    }

    /**
     * @brief maximum norm of a state, NaN if a component is NaN
     */
    inline double
    max_norm( std::valarray<double> const& u )
    {
        if ( u.size() == 0 )
        {
            return 0.;
        }
        // std::abs( u ).max() can skip a NaN component; the sum is NaN as soon as one component is
        double const sum = u.sum();
        return std::isnan( sum ) ? sum : std::abs( u ).max();
    }

    /**
     * @brief maximum norm of the difference of two states of the same size
     */
    inline double
    max_distance( std::valarray<double> const& u, std::valarray<double> const& v )
    {
        // an arithmetic operation on valarrays of different sizes is undefined behaviour
        if ( u.size() != v.size() )
        {
            throw std::invalid_argument( "states of different sizes" );
        }
        return max_norm( u - v );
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

        auto range                 = ::ponio::make_solver_range( pb, algorithm, u0, ::ponio::time_span<double>{ t0, t_end }, dt0 );
        auto& it                   = range.begin();
        constexpr bool is_adaptive = std::remove_cvref_t<decltype( it.meth )>::is_embedded;

        run_result result;

        // stepping variables:
        // | variable | mathematic representation                                                  |
        // |----------|----------------------------------------------------------------------------|
        // | it->time | $t^n$, compensated sum of the accepted steps, moved by the solver          |
        // | t_start  | $t^n$ at the beginning of the attempt                                      |
        // | dt       | $\Delta t$ held by the solver before the attempt                           |
        // | dt_try   | step given to the method: $\Delta t$, or $t_{end} - t^n$ on the last step  |

        // the solver sets the time to t_end after the last step, except the one of PR #109, which keeps t + (t_end - t): that
        // sum can be a few ulps away from t_end
        auto const ends_on_t_end = [t_end]( double t ) -> bool
        {
            return t_end - t <= 4. * std::numeric_limits<double>::epsilon() * std::abs( t_end );
        };

        while ( !ends_on_t_end( it->time ) )
        {
            if ( result.attempts.size() >= max_attempts )
            {
                throw std::runtime_error( "too many attempts" );
            }
            if ( !( it->time_step > 0. ) || it->time_step < 1e-14 * std::max( 1., std::abs( t_end ) ) )
            {
                throw std::runtime_error( "time step too small" );
            }

            double const t_start = it->time;
            double const dt      = it->time_step;

            counters.reset();
            ++it;

            auto const& info    = it.info();
            bool const accepted = info.success;

            // the solver shortens the last step to stop on t_end
            double const dt_try = ( accepted && ends_on_t_end( it->time ) ) ? t_end - t_start : dt;

            // it->time - t_start carries the rounding of the time, a few ulps of t
            double const step_tolerance = 1e-10 * dt_try + 4. * std::numeric_limits<double>::epsilon() * std::abs( it->time );
            if ( accepted && std::abs( ( it->time - t_start ) - dt_try ) > step_tolerance )
            {
                // a method may shorten the step internally (more than 200 ROCK2 stages for instance): the recorded step would
                // then be wrong, so a reference configuration must avoid it
                throw std::runtime_error( "the method changed the step of an accepted attempt" );
            }
            if ( !accepted && t_start + dt * ( 1. + 1e-6 ) >= t_end )
            {
                // the step given to the method is not visible from the solver on a rejected attempt: dt, or t_end - t_start if
                // the solver shortened it, so a reference configuration must avoid it
                throw std::runtime_error( "a rejected attempt on the last step" );
            }
            if ( !is_adaptive && !accepted )
            {
                throw std::runtime_error( "a fixed step method rejected a step" );
            }

            result.attempts.push_back(
                attempt_record{ t_start, dt_try, accepted, info.number_of_stages, counters, static_cast<double>( info.error ) } );
        }

        result.final_state = to_valarray( it->state );
        return result;
    }

    /**
     * @brief solution at @p t_end of `ponio::runge_kutta::rk_44` (classical RK4 of Kutta) with steps \f$(t_{end} - t_0)/n_{steps}\f$
     *
     * The solution is computed with `ponio::solve` of the source, which shortens the last step to end on \f$t_{end}\f$.
     *
     * @param f       autonomous right hand side, called as `f( u, du )`
     * @param u0      initial state
     * @param t0      initial time
     * @param t_end   final time
     * @param n_steps number of steps
     */
    template <typename rhs_t, typename state_t>
    state_t
    rk_44_solution( rhs_t&& f, state_t const& u0, double t0, double t_end, std::size_t n_steps )
    {
        double const h = ( t_end - t0 ) / static_cast<double>( n_steps );

        auto pb = [&f]( double, state_t const& u, state_t& du )
        {
            f( u, du );
        };

        return ::ponio::solve( pb,
            ::ponio::runge_kutta::rk_44(),
            u0,
            ::ponio::time_span<double>{ t0, t_end },
            h,
            ::ponio::observer::null_observer() );
    }

    /**
     * @brief fine reference solution at the final time and an estimate of its accuracy
     */
    struct fine_solution
    {
        std::valarray<double> state;
        double relative_accuracy; /**< relative distance to the same computation with half the step (or 0 if exact) */
        std::string description;
    };

    /**
     * @brief `ponio::runge_kutta::rk_44` solution with @p n_steps and @p 2 n_steps steps; returns the finer one
     */
    template <typename rhs_t, typename state_t>
    fine_solution
    rk_44_fine_solution( rhs_t&& f, state_t const& u0, double t0, double t_end, std::size_t n_steps )
    {
        auto const coarse = to_valarray( rk_44_solution( f, u0, t0, t_end, n_steps ) );
        auto const fine   = to_valarray( rk_44_solution( f, u0, t0, t_end, 2 * n_steps ) );
        return { fine,
            max_distance( coarse, fine ) / max_norm( fine ),
            "ponio::runge_kutta::rk_44 with " + std::to_string( 2 * n_steps ) + " steps" };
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
     * @brief builds the content of the run file of a run
     */
    inline run_data
    make_run_data( std::string const& source,
        std::string const& source_commit,
        std::string const& generator,
        reference_case const& c,
        reference_run const& r,
        run_result const& result )
    {
        using detail::format_number;

        run_data data;
        data.add_meta( "format", "ponio-stabilized-run 1" );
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

        data.steps.columns = step_columns( r.has_reaction );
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
            data.steps.rows.push_back( std::move( row ) );
        }

        data.final_state = result.final_state;

        return data;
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

        // the last slope is measured where the error is well above the accuracy of the fine solution and above the
        // accumulation of round-off errors (100 epsilon per attempt): 10 times above, so that rounding cannot move the level
        // that gives the verdict
        auto floor = [&]( std::size_t k ) -> double
        {
            return 10.
                 * std::max( 100. * fine.relative_accuracy,
                     100. * std::numeric_limits<double>::epsilon() * static_cast<double>( std::max<std::size_t>( attempts[k], 1 ) ) );
        };
        std::size_t last = levels - 1;
        while ( last > 0 && errors[last] < floor( last ) )
        {
            --last;
        }

        // a verdict needs two levels above the floor
        if ( last == 0 )
        {
            std::printf( "    verdict: NOT CHECKED (one level only above the accuracy of the fine solution and round-off)\n" );
            return false;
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
     * Without `--case`, every case of the generator runs. Each run writes the run file `<case>_<method>.csv` in the
     * output directory. With `--check-order`, the generator writes no file and prints the order check of every selected
     * run instead.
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
                            try
                            {
                                all_ok = check_order( c, r, fine ) && all_ok;
                            }
                            catch ( std::exception const& e )
                            {
                                std::cerr << "error in " << c.id << "_" << r.method_id << ": " << e.what() << '\n';
                                all_ok = false;
                            }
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
                    // a run that fails is named, and the other runs go on
                    try
                    {
                        auto const result = r.execute( r.dt0, r.abs_tol, r.rel_tol );
                        auto const path   = output / ( c.id + "_" + r.method_id + ".csv" );
                        write_run_data( path, make_run_data( source, source_commit, generator, c, r, result ) );
                        std::printf( "%s: %zu attempts\n", path.string().c_str(), result.attempts.size() );
                    }
                    catch ( std::exception const& e )
                    {
                        std::cerr << "error in " << c.id << "_" << r.method_id << ": " << e.what() << '\n';
                        all_ok = false;
                    }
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
