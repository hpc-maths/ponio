// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include <ponio/problem.hpp>
#include <ponio/runge_kutta/rkc.hpp>
#include <ponio/runge_kutta/rkl.hpp>
#include <ponio/runge_kutta/rock.hpp>

#include "reference_cases.hpp"
#include "reference_driver.hpp"
#include "run_data.hpp"

/**
 * @brief Runs of the methods of `main` (ROCK2, ROCK4, RKC2, RKL1, RKL2) on the cases `lin` and `heat1d`.
 *
 * `gen_main.cpp` writes them; `test_main` of `test_reference.py` runs them again and compares them with the files.
 */
namespace ponio_reference::main_runs
{
    namespace detail
    {
        inline std::string const err_rock2  = "info().error: RMS norm of the embedded estimate weighted by atol + rtol max(|u^n|,|u^n+1|)";
        inline std::string const err_rock4  = "info().error: RMS norm of the embedded estimate weighted by atol + rtol |u^n+1|";
        inline std::string const err_fixed  = "info().error, unused by a fixed step method";
        inline std::string const n_stages   = "info().number_of_stages";
        inline std::string const power      = "power method of rock.hpp (ponio::runge_kutta::rock::detail::power_method)";
        inline std::string const eig_lambda = "eig = []( auto&&, double, auto&, double, auto& ) { return spectral_radius; }";

        /**
         * @brief metadata of a run; RKC2, RKL1 and RKL2 have a fixed number of stages and take no spectral radius
         */
        inline std::vector<std::pair<std::string, std::string>>
        run_metadata( std::string const& method_id, std::string const& spectral_radius, std::string const& err )
        {
            std::vector<std::pair<std::string, std::string>> metadata;
            if ( method_id.starts_with( "rock" ) )
            {
                metadata.emplace_back( "spectral_radius", spectral_radius );
            }
            metadata.emplace_back( "n_stages", n_stages );
            metadata.emplace_back( "err", err );
            return metadata;
        }

        /**
         * @brief builds a run of a method on the scalar problem `lin`
         *
         * @param make builds the algorithm from the absolute and relative tolerances (ignored by a fixed step method)
         */
        template <typename make_t>
        reference_run
        lin_run( std::string method_id, std::string factory, std::size_t order, bool adaptive, double dt0, double abs_tol, double rel_tol, make_t make )
        {
            using c = cases::lin;

            std::string const err = adaptive ? ( order == 4 ? err_rock4 : err_rock2 ) : err_fixed;

            auto metadata = run_metadata( method_id, power, err );

            return { "lin",
                std::move( method_id ),
                std::move( factory ),
                order,
                adaptive,
                dt0,
                abs_tol,
                rel_tol,
                false,
                std::move( metadata ),
                [make]( double dt, double atol, double rtol ) -> run_result
                {
                    eval_counters counters;
                    auto f = [&counters]( double, double const& u, double& du )
                    {
                        ++counters.D;
                        c::diffusion( u, du );
                    };
                    auto const algo = make( atol, rtol );

                    return run_method( algo, f, c::initial_state(), c::t0, c::t_end, dt, counters );
                } };
        }

        /**
         * @brief builds a run of a method on `heat1d`
         *
         * @param make builds the algorithm from the absolute and relative tolerances (ignored by a fixed step method)
         */
        template <typename make_t>
        reference_run
        heat1d_run( std::string method_id,
            std::string factory,
            std::size_t order,
            bool adaptive,
            double dt0,
            double abs_tol,
            double rel_tol,
            make_t make )
        {
            using c = cases::heat1d;

            std::string const eig_text = eig_lambda + " with spectral_radius = 4/dx^2 = "
                                       + ::ponio_reference::detail::format_number( c::spectral_radius() );
            std::string const err = adaptive ? ( order == 4 ? err_rock4 : err_rock2 ) : err_fixed;

            auto metadata = run_metadata( method_id, eig_text, err );

            return { "heat1d",
                std::move( method_id ),
                std::move( factory ),
                order,
                adaptive,
                dt0,
                abs_tol,
                rel_tol,
                false,
                std::move( metadata ),
                [make]( double dt, double atol, double rtol ) -> run_result
                {
                    eval_counters counters;
                    auto f = [&counters]( double, c::state_t const& u, c::state_t& du )
                    {
                        ++counters.D;
                        c::diffusion( u, du );
                    };
                    auto const algo = make( atol, rtol );

                    return run_method( algo, f, c::initial_state(), c::t0, c::t_end, dt, counters );
                } };
        }

        inline auto
        heat1d_eig()
        {
            return []( auto&&, double, auto&, double, auto& ) -> double
            {
                return cases::heat1d::spectral_radius();
            };
        }
    } // namespace detail

    inline std::vector<reference_case>
    cases()
    {
        return { cases::lin::description(), cases::heat1d::description() };
    }

    inline std::vector<reference_run>
    runs()
    {
        namespace rk = ::ponio::runge_kutta;
        using detail::heat1d_eig;
        using detail::heat1d_run;
        using detail::lin_run;

        std::vector<reference_run> r;

        // lin: dt = 0.1 (10 steps), default spectral radius estimator (power method)
        double const lin_dt = 0.1;
        // relative error control: with abs_tol = rel_tol the absolute tolerance would drive the steps once u < abs_tol
        double const lin_abs_tol = 1e-30;
        double const lin_rel_tol = 1e-3;
        double const lin_dt0     = 0.01;

        r.push_back( lin_run( "rock2",
            "ponio::runge_kutta::rock::rock2()",
            2,
            false,
            lin_dt,
            0.,
            0.,
            []( double, double )
            {
                return rk::rock::rock2();
            } ) );
        r.push_back( lin_run( "rock4",
            "ponio::runge_kutta::rock::rock4()",
            4,
            false,
            lin_dt,
            0.,
            0.,
            []( double, double )
            {
                return rk::rock::rock4();
            } ) );
        r.push_back( lin_run( "rkc2_s10",
            "ponio::runge_kutta::explicit_rkc2<10>()",
            2,
            false,
            lin_dt,
            0.,
            0.,
            []( double, double )
            {
                return rk::chebyshev::explicit_rkc2<10>();
            } ) );
        r.push_back( lin_run( "rkl1_s10",
            "ponio::runge_kutta::explicit_rkl1<10>()",
            1,
            false,
            lin_dt,
            0.,
            0.,
            []( double, double )
            {
                return rk::legendre::explicit_rkl1<10>();
            } ) );
        r.push_back( lin_run( "rkl1_s5",
            "ponio::runge_kutta::explicit_rkl1<5>()",
            1,
            false,
            lin_dt,
            0.,
            0.,
            []( double, double )
            {
                return rk::legendre::explicit_rkl1<5>();
            } ) );
        r.push_back( lin_run( "rkl2_s10",
            "ponio::runge_kutta::explicit_rkl2<10>()",
            2,
            false,
            lin_dt,
            0.,
            0.,
            []( double, double )
            {
                return rk::legendre::explicit_rkl2<10>();
            } ) );
        r.push_back( lin_run( "rkl2_s5",
            "ponio::runge_kutta::explicit_rkl2<5>()",
            2,
            false,
            lin_dt,
            0.,
            0.,
            []( double, double )
            {
                return rk::legendre::explicit_rkl2<5>();
            } ) );
        r.push_back( lin_run( "rock2_embedded",
            "ponio::runge_kutta::rock::rock2<true>().abs_tol( abs_tol ).rel_tol( rel_tol )",
            2,
            true,
            lin_dt0,
            lin_abs_tol,
            lin_rel_tol,
            []( double atol, double rtol )
            {
                return rk::rock::rock2<true>().abs_tol( atol ).rel_tol( rtol );
            } ) );
        r.push_back( lin_run( "rock4_embedded",
            "ponio::runge_kutta::rock::rock4<true>().abs_tol( abs_tol ).rel_tol( rel_tol )",
            4,
            true,
            lin_dt0,
            lin_abs_tol,
            lin_rel_tol,
            []( double atol, double rtol )
            {
                return rk::rock::rock4<true>().abs_tol( atol ).rel_tol( rtol );
            } ) );

        // heat1d: constant spectral radius 4/dx^2. RKC2 and RKL take a step close to their stability limit. ROCK2 and ROCK4 take
        // smaller steps (8 and 9 stages): the high modes of sin(pi x) only hold round-off errors, which the finishing procedure
        // amplifies like (rho dt)^2 for ROCK2 and (rho dt)^4 for ROCK4; with dt = t_end/10 two builds of the same code (with and
        // without fused multiply-add) differ by 4e-12 (ROCK2) and 2e-9 (ROCK4). For the same reason ROCK4 embedded is left out of
        // heat1d: its error estimate is driven by these round-off errors at every tolerance.
        double const heat_tol = 1e-6;
        double const heat_dt0 = 1e-3;
        double const t_end    = cases::heat1d::t_end;

        r.push_back( heat1d_run( "rock2",
            "ponio::runge_kutta::rock::rock2( eig )",
            2,
            false,
            t_end / 40.,
            0.,
            0.,
            []( double, double )
            {
                return rk::rock::rock2( heat1d_eig() );
            } ) );
        r.push_back( heat1d_run( "rock4",
            "ponio::runge_kutta::rock::rock4( eig )",
            4,
            false,
            t_end / 80.,
            0.,
            0.,
            []( double, double )
            {
                return rk::rock::rock4( heat1d_eig() );
            } ) );
        r.back().coarser_levels = 3; // the error at t_end / 80 is already close to round-off
        r.push_back( heat1d_run( "rkc2_s10",
            "ponio::runge_kutta::explicit_rkc2<10>()",
            2,
            false,
            t_end / 30.,
            0.,
            0.,
            []( double, double )
            {
                return rk::chebyshev::explicit_rkc2<10>();
            } ) );
        r.push_back( heat1d_run( "rkl1_s10",
            "ponio::runge_kutta::explicit_rkl1<10>()",
            1,
            false,
            t_end / 20.,
            0.,
            0.,
            []( double, double )
            {
                return rk::legendre::explicit_rkl1<10>();
            } ) );
        r.push_back( heat1d_run( "rkl1_s5",
            "ponio::runge_kutta::explicit_rkl1<5>()",
            1,
            false,
            t_end / 70.,
            0.,
            0.,
            []( double, double )
            {
                return rk::legendre::explicit_rkl1<5>();
            } ) );
        r.push_back( heat1d_run( "rkl2_s10",
            "ponio::runge_kutta::explicit_rkl2<10>()",
            2,
            false,
            t_end / 40.,
            0.,
            0.,
            []( double, double )
            {
                return rk::legendre::explicit_rkl2<10>();
            } ) );
        r.push_back( heat1d_run( "rkl2_s5",
            "ponio::runge_kutta::explicit_rkl2<5>()",
            2,
            false,
            t_end / 160.,
            0.,
            0.,
            []( double, double )
            {
                return rk::legendre::explicit_rkl2<5>();
            } ) );
        r.push_back( heat1d_run( "rock2_embedded",
            "ponio::runge_kutta::rock::rock2<true>( eig ).abs_tol( abs_tol ).rel_tol( rel_tol )",
            2,
            true,
            heat_dt0,
            heat_tol,
            heat_tol,
            []( double atol, double rtol )
            {
                return rk::rock::rock2<true>( heat1d_eig() ).abs_tol( atol ).rel_tol( rtol );
            } ) );
        return r;
    }

} // namespace ponio_reference::main_runs
