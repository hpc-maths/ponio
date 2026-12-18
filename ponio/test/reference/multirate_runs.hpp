// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Runs of the multirate methods mRKC and mROCK2 and of the single rate RKC1 on the case heat_multirate, through the public
// factories of PR #109. They build against the `ponio/include` of PR #109 (gen_pr109.cpp, the reference data) and against this
// checkout (gen_branch.cpp, compared with the reference data by test_reference.py): the same factories, time steps and
// tolerances.

#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include <ponio/method.hpp>
#include <ponio/problem.hpp>
#include <ponio/runge_kutta/mrkc.hpp>
#include <ponio/runge_kutta/mrock.hpp>
#include <ponio/runge_kutta/rkc.hpp>

#include "reference_cases.hpp"
#include "reference_driver.hpp"

namespace ponio_reference::multirate_runs
{
    using c          = cases::heat_multirate;
    using metadata_t = std::vector<std::pair<std::string, std::string>>;

    inline std::string
    radii_text()
    {
        return "rho_fast = 4 nu/h_f^2 = " + ::ponio_reference::detail::format_number( c::rho_fast() )
             + ", rho_slow = 4 nu/h_c^2 = " + ::ponio_reference::detail::format_number( c::rho_slow() );
    }

    /**
     * @brief problem with the fast operator first and the slow operator second, as PR #109 expects
     */
    inline auto
    multirate_problem( eval_counters& counters )
    {
        return ::ponio::make_problem(
            [&counters]( double, c::state_t const& u, c::state_t& du )
            {
                ++counters.fast;
                c::fast( u, du );
            },
            [&counters]( double, c::state_t const& u, c::state_t& du )
            {
                ++counters.slow;
                c::slow( u, du );
            } );
    }

    /**
     * @brief whole operator (fast + slow), counted as one diffusion evaluation, for the single rate RKC1
     */
    inline auto
    single_rate_problem( eval_counters& counters )
    {
        return [&counters]( double, c::state_t const& u, c::state_t& du )
        {
            ++counters.D;
            c::rhs( u, du );
        };
    }

    template <typename build_problem_t, typename make_t>
    reference_run
    make_run( std::string method_id,
        std::string factory,
        std::size_t order,
        bool adaptive,
        double dt0,
        double tol,
        metadata_t metadata,
        build_problem_t build_problem,
        make_t make )
    {
        return { "heat_multirate",
            std::move( method_id ),
            std::move( factory ),
            order,
            adaptive,
            dt0,
            tol,
            tol,
            false,
            std::move( metadata ),
            [build_problem, make]( double dt, double atol, double rtol ) -> run_result
            {
                eval_counters counters;
                auto pb         = build_problem( counters );
                auto const algo = make( atol, rtol );

                return run_method( algo, pb, c::initial_state(), c::t0, c::t_end, dt, counters );
            } };
    }

    inline std::vector<reference_run>
    heat_multirate_runs()
    {
        namespace chebyshev = ::ponio::runge_kutta::chebyshev;
        namespace mrock     = ::ponio::runge_kutta::mrock;

        double const dt  = ( c::t_end - c::t0 ) / static_cast<double>( c::n_steps_default );
        double const dt0 = 1e-3;
        double const tol = 1e-4;

        std::string const err_fixed = "info().error, unused by a fixed step method";
        std::string const err_mrkc = "info().error: RMS norm of the RKC1 estimate a1 y_{s-2} + a2 y_{s-1} + a3 y_s weighted by atol + rtol "
                                     "max(|u^n|,|u^n+1|), accepted if <= 1";
        std::string const err_mrock2 = "info().error: error of the inner ROCK2 (RMS norm weighted by atol + rtol max(|u^n|,|u^n+1|)), "
                                       "accepted if < 1";

        auto meta = [&]( std::string const& n_stages, std::string const& err ) -> metadata_t
        {
            return metadata_t{
                {"spectral_radius", radii_text()                     },
                { "dimensioning",   "multirate_dimensioning::general"},
                { "n_stages",       n_stages                         },
                { "err",            err                              }
            };
        };

        std::string const n_stages_mrkc   = "info().number_of_stages = s, macro stages of RKC1";
        std::string const n_stages_mrock2 = "info().number_of_stages = mdeg + 2 of the macro ROCK2";
        std::string const n_stages_rkc1   = "info().number_of_stages = m, stages of RKC1";

        std::string const eig_rho_fast = "eig = []( auto&&, double, auto&, double, auto& ) { return rho_fast; } with " + radii_text();

        std::vector<reference_run> r;

        r.push_back( make_run( "mrkc",
            "mrkc( rho_fast, rho_slow )",
            1,
            false,
            dt,
            0.,
            meta( n_stages_mrkc, err_fixed ),
            multirate_problem,
            []( double, double )
            {
                return chebyshev::mrkc( c::rho_fast(), c::rho_slow() );
            } ) );
        r.push_back( make_run( "mrock2",
            "mrock2( rho_fast, rho_slow )",
            2,
            false,
            dt,
            0.,
            meta( n_stages_mrock2, err_fixed ),
            multirate_problem,
            []( double, double )
            {
                return mrock::mrock2( c::rho_fast(), c::rho_slow() );
            } ) );
        r.push_back( make_run( "mrkc_embedded",
            "mrkc<true>( rho_fast, rho_slow ).abs_tol( abs_tol ).rel_tol( rel_tol )",
            1,
            true,
            dt0,
            tol,
            meta( n_stages_mrkc, err_mrkc ),
            multirate_problem,
            []( double atol, double rtol )
            {
                return chebyshev::mrkc<true>( c::rho_fast(), c::rho_slow() ).abs_tol( atol ).rel_tol( rtol );
            } ) );
        r.push_back( make_run( "mrock2_embedded",
            "mrock2<true>( rho_fast, rho_slow ).abs_tol( abs_tol ).rel_tol( rel_tol )",
            2,
            true,
            dt0,
            tol,
            meta( n_stages_mrock2, err_mrock2 ),
            multirate_problem,
            []( double atol, double rtol )
            {
                return mrock::mrock2<true>( c::rho_fast(), c::rho_slow() ).abs_tol( atol ).rel_tol( rtol );
            } ) );
        r.push_back( make_run( "rkc1",
            "rkc1( eig ) on the whole operator, eig returning rho_fast",
            1,
            false,
            dt,
            0.,
            metadata_t{
                {"spectral_radius", eig_rho_fast },
                { "n_stages",       n_stages_rkc1},
                { "err",            err_fixed    }
        },
            single_rate_problem,
            []( double, double )
            {
                return chebyshev::rkc1(
                    []( auto&&, double, auto&, double, auto& ) -> double
                    {
                        return c::rho_fast();
                    } );
            } ) );

        return r;
    }
} // namespace ponio_reference::multirate_runs
