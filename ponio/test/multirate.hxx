// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <valarray>
#include <vector>

#include <doctest/doctest.h>

#include <ponio/observer.hpp>
#include <ponio/problem.hpp>
#include <ponio/runge_kutta.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>

namespace multirate_test
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    namespace rk   = ::ponio::runge_kutta;

    /**
     * @brief slope of the least squares line through \f$(\log x_i, \log y_i)\f$
     */
    inline double
    log_log_slope( std::vector<double> const& x, std::vector<double> const& y )
    {
        std::vector<double> lx( x.size() );
        std::vector<double> ly( y.size() );
        for ( std::size_t i = 0; i < x.size(); ++i )
        {
            lx[i] = std::log( x[i] );
            ly[i] = std::log( y[i] );
        }

        double const n      = static_cast<double>( x.size() );
        double const mean_x = std::accumulate( lx.begin(), lx.end(), 0. ) / n;
        double const mean_y = std::accumulate( ly.begin(), ly.end(), 0. ) / n;

        double sxy = 0.;
        double sxx = 0.;
        for ( std::size_t i = 0; i < x.size(); ++i )
        {
            sxy += ( lx[i] - mean_x ) * ( ly[i] - mean_y );
            sxx += ( lx[i] - mean_x ) * ( lx[i] - mean_x );
        }
        return sxy / sxx;
    }

    /**
     * @brief \f$\bar{f}_{\eta,k}(y)\f$ of the split operator \f$f_F(y) = \lambda y\f$, \f$f_S(y) = \zeta y\f$, with \f$m\f$ micro stages
     */
    template <std::size_t order>
    double
    averaged_force_value( double lambda, double zeta, double y, std::size_t m, double eta, ponio::evaluation_counts& evals )
    {
        auto fast = [lambda]( double, double& u, double& du )
        {
            du = lambda * u;
        };
        auto slow = [zeta]( double, double& u, double& du )
        {
            du = zeta * u;
        };
        stab::split_operator<decltype( fast ), decltype( slow )> op{ fast, slow };

        stab::averaged_force<order> decorator{};
        decorator.set_micro_plan( m, eta );

        std::array<double, stab::averaged_force<order>::storage> U{};
        auto fbar_op = decorator.template decorate<0>( op, U, evals );

        double fbar = 0.;
        fbar_op( 0., y, fbar );
        return fbar;
    }

    /**
     * @brief discrete Laplacian \f$\nu\partial_{xx}\f$ on \f$(0, 1)\f$, \f$N\f$ interior nodes, homogeneous Dirichlet
     */
    struct laplacian
    {
        std::size_t N = 64;
        double nu     = 1.;

        [[nodiscard]] double
        h() const
        {
            return 1. / static_cast<double>( N + 1 );
        }

        /**
         * @brief exact spectral radius \f$\frac{4\nu}{h^2}\sin^2\left(\frac{N\pi}{2(N+1)}\right)\f$
         */
        [[nodiscard]] double
        spectral_radius() const
        {
            double const s = std::sin( static_cast<double>( N ) * std::numbers::pi / ( 2. * static_cast<double>( N + 1 ) ) );
            return 4. * nu / ( h() * h() ) * s * s;
        }

        void
        operator()( double, std::valarray<double> const& u, std::valarray<double>& du ) const
        {
            double const c = nu / ( h() * h() );
            for ( std::size_t i = 0; i < N; ++i )
            {
                double const left  = ( i == 0 ) ? 0. : u[i - 1];
                double const right = ( i + 1 == N ) ? 0. : u[i + 1];
                du[i]              = c * ( left - 2. * u[i] + right );
            }
        }

        [[nodiscard]] std::valarray<double>
        initial_state() const
        {
            std::valarray<double> u( N );
            for ( std::size_t i = 0; i < N; ++i )
            {
                double const x = static_cast<double>( i + 1 ) * h();
                u[i]           = std::sin( std::numbers::pi * x ) + 0.5 * std::sin( 3. * std::numbers::pi * x );
            }
            return u;
        }
    };

    inline double
    max_norm( std::valarray<double> const& u )
    {
        return std::abs( u ).max();
    }

    /**
     * @brief final state of a method on a problem, with a fixed step
     */
    template <typename method_t, typename problem_t, typename state_t>
    state_t
    solve_fixed( method_t const& method, problem_t& pb, state_t const& u0, double t_end, double dt )
    {
        return ponio::solve( pb, method, u0, { 0., t_end }, dt, ponio::observer::null_observer() );
    }

} // namespace multirate_test

TEST_CASE( "multirate::averaged_force_order" )
{
    // \| \bar{f}_{\eta,k}(y) - f(y) \| = O(\eta^k) on f_F(y) = \lambda y, f_S(y) = \zeta y
    using namespace multirate_test;

    double const lambda  = -1e3;
    double const zeta    = -1.;
    double const y       = 1.;
    std::size_t const m  = 10;
    double const f_exact = ( lambda + zeta ) * y;

    std::vector<double> const etas = { 1e-4, 5e-5, 2.5e-5, 1.25e-5 };

    auto slope_of_order = [&]<std::size_t order>( std::integral_constant<std::size_t, order> ) -> double
    {
        std::vector<double> errors;
        for ( double const eta : etas )
        {
            ponio::evaluation_counts evals;
            errors.push_back( std::abs( averaged_force_value<order>( lambda, zeta, y, m, eta, evals ) - f_exact ) );

            // one evaluation of f_S, k m evaluations of f_F
            CHECK( evals.slow == 1 );
            CHECK( evals.fast == order * m );
        }
        INFO( "errors: ", errors[0], " ", errors[1], " ", errors[2], " ", errors[3] );
        return log_log_slope( etas, errors );
    };

    double const slope_1 = slope_of_order( std::integral_constant<std::size_t, 1>() );
    double const slope_2 = slope_of_order( std::integral_constant<std::size_t, 2>() );

    CHECK( slope_1 == doctest::Approx( 1. ).epsilon( 0.1 ) );
    CHECK( slope_2 == doctest::Approx( 2. ).epsilon( 0.05 ) );
}

TEST_CASE( "multirate::degenerate_is_rock2" )
{
    // f_F = 0: mROCK2 with fixed_multirate{ s, m, eta } gives ROCK2 with fixed_stages{ s }, to 1e-14
    //
    // The averaged force is then F_S up to a relative rounding of F_S: \bar{f}_{\eta,2} = c_m \eta q / \eta with c_m = P_m'(0) = 1 up
    // to rounding. The cases keep \rho \Delta t = 4: on a Laplacian of 64 nodes with \rho \Delta t = 17, ROCK2 itself moves by 1.4e-14
    // over 50 steps when F is multiplied by 1 + 2.2e-16, so that 1e-14 would only measure its amplification of the rounding.
    using namespace multirate_test;
    using state_t = std::valarray<double>;

    laplacian const slow{ 16, 1. };
    auto fast = []( double, state_t const&, state_t& du )
    {
        du = 0.;
    };

    double const dt    = 4. / slow.spectral_radius();
    double const t_end = 50. * dt;

    auto fast_scalar = []( double, double, double& du )
    {
        du = 0.;
    };
    auto slow_scalar = []( double, double u, double& du )
    {
        du = -u;
    };

    for ( std::size_t const s : std::array<std::size_t, 3>{ 5, 9, 14 } )
    {
        for ( std::size_t const m : std::array<std::size_t, 3>{ 1, 2, 7 } )
        {
            for ( double const eta_factor : { 1. / 3., 1. } )
            {
                INFO( "s = ", s, ", m = ", m, ", eta = ", eta_factor, " dt" );

                auto pb_mr = ponio::make_problem( fast, slow );
                auto u_mr  = solve_fixed( rk::mrock::mrock2( 1., 1. ).stages( stab::fixed_multirate<double>{ s, m, eta_factor * dt } ),
                    pb_mr,
                    slow.initial_state(),
                    t_end,
                    dt );

                auto f   = slow;
                auto u_r = solve_fixed( rk::rock::rock2().stages( s ), f, slow.initial_state(), t_end, dt );

                CHECK( max_norm( u_mr - u_r ) <= 1e-14 * max_norm( u_r ) );

                // scalar, \zeta = -1, \Delta t = 0.1
                auto pb_scalar = ponio::make_problem( fast_scalar, slow_scalar );
                double const v_mr = solve_fixed( rk::mrock::mrock2( 1., 1. ).stages( stab::fixed_multirate<double>{ s, m, eta_factor * 0.1 } ),
                    pb_scalar,
                    1.,
                    1.,
                    0.1 );
                auto g           = slow_scalar;
                double const v_r = solve_fixed( rk::rock::rock2().stages( s ), g, 1., 1., 0.1 );

                CHECK( std::abs( v_mr - v_r ) <= 1e-14 * std::abs( v_r ) );
            }
        }
    }
}

TEST_CASE( "multirate::rkc1_error_estimate" )
{
    // the weights of the estimate of rkc1_embedded_finish: \sum a_i = 0, \sum a_i c_i = 0, \sum a_i d_i = d_s - 1
    using namespace multirate_test;

    stab::rkc1_poly<double> const poly;
    for ( std::size_t const s : std::array<std::size_t, 4>{ 2, 3, 5, 12 } )
    {
        auto const plan            = poly.plan( s );
        auto const [a_1, a_2, a_3] = stab::rkc1_embedded_finish::weights( poly, plan );

        std::array<double, 3> const c = { poly.dP0( plan, s - 2 ), poly.dP0( plan, s - 1 ), poly.dP0( plan, s ) };
        std::array<double, 3> const d = { poly.ddP0( plan, s - 2 ), poly.ddP0( plan, s - 1 ), poly.ddP0( plan, s ) };

        INFO( "s = ", s );
        CHECK( a_1 + a_2 + a_3 == doctest::Approx( 0. ).epsilon( 1e-12 ) );
        CHECK( a_1 * c[0] + a_2 * c[1] + a_3 * c[2] == doctest::Approx( 0. ).epsilon( 1e-12 ) );
        CHECK( a_1 * d[0] + a_2 * d[1] + a_3 * d[2] == doctest::Approx( d[2] - 1. ).epsilon( 1e-12 ) );
    }

    CHECK_THROWS_AS( stab::rkc1_embedded_finish::weights( poly, poly.plan( 1 ) ), std::invalid_argument );
}

TEST_CASE( "multirate::stability" )
{
    // \lambda = -1e5, \zeta = -10, \Delta t = 0.1: the solution stays bounded over 100 steps with the automatic dimensioning
    using namespace multirate_test;

    double const lambda = -1e5;
    double const zeta   = -10.;
    double const dt     = 0.1;

    auto pb = ponio::make_problem(
        [lambda]( double, double u, double& du )
        {
            du = lambda * u;
        },
        [zeta]( double, double u, double& du )
        {
            du = zeta * u;
        } );

    auto check_bounded = [&]( auto const& method )
    {
        auto range        = ponio::make_solver_range( pb, method, 1., { 0., 100. * dt }, dt );
        auto it           = range.begin();
        std::size_t steps = 0;
        double max_u      = 0.;
        while ( steps < 100 )
        {
            ++it;
            ++steps;
            max_u = std::max( max_u, std::abs( it->state ) );
        }
        INFO( "method ", it.meth.alg.id, ", s = ", it.info().number_of_stages, ", m = ", it.meth.alg.decorator.plan.m );
        CHECK( max_u <= 1. );
        CHECK( std::isfinite( it->state ) );
    };

    check_bounded( rk::mrock::mrock2( -lambda, -zeta ) );
    check_bounded( rk::chebyshev::mrkc( -lambda, -zeta ) );
    check_bounded( rk::mrock::mrock2( -lambda, -zeta, rk::chebyshev::multirate_dimensioning::relaxed ) );
    check_bounded( rk::chebyshev::mrkc( -lambda, -zeta, rk::chebyshev::multirate_dimensioning::relaxed ) );
}

TEST_CASE( "multirate::evaluation_counts" )
{
    // per step: evals.slow is the number of evaluations of the averaged force (s for RKC1 and ROCK2), evals.fast is 2m (mROCK2) or m
    // (mRKC) times it, and they are the calls to the operators of the user
    using namespace multirate_test;
    using state_t = std::valarray<double>;

    laplacian const fast_op{ 64, 50. };
    laplacian const slow_op{ 64, 1. };

    std::size_t n_fast = 0;
    std::size_t n_slow = 0;

    auto pb = ponio::make_problem(
        [&]( double t, state_t const& u, state_t& du )
        {
            ++n_fast;
            fast_op( t, u, du );
        },
        [&]( double t, state_t const& u, state_t& du )
        {
            ++n_slow;
            slow_op( t, u, du );
        } );

    auto check_counts = [&]( auto const& method, std::size_t k, double t_end, double dt )
    {
        auto range                 = ponio::make_solver_range( pb, method, fast_op.initial_state(), { 0., t_end }, dt );
        auto it                    = range.begin();
        std::size_t n_rejected     = 0;
        std::size_t const max_iter = 10000;
        std::size_t iter           = 0;
        while ( it->time < t_end && iter < max_iter )
        {
            n_fast = 0;
            n_slow = 0;
            ++it;
            ++iter;

            auto const& info    = it.info();
            std::size_t const m = it.meth.alg.decorator.plan.m;

            INFO( "method ", it.meth.alg.id, ", attempt ", iter );
            CHECK( info.evals.slow == info.number_of_stages );
            CHECK( info.evals.fast == k * m * info.evals.slow );
            CHECK( info.evals.diffusion == 0 );
            CHECK( info.evals.slow == n_slow );
            CHECK( info.evals.fast == n_fast );
            CHECK( info.number_of_eval == n_fast + n_slow );
            n_rejected += info.success ? 0 : 1;
        }
        return n_rejected;
    };

    check_counts( rk::mrock::mrock2( fast_op.spectral_radius(), slow_op.spectral_radius() ), 2, 0.05, 1e-3 );
    check_counts( rk::chebyshev::mrkc( fast_op.spectral_radius(), slow_op.spectral_radius() ), 1, 0.05, 1e-3 );

    // with rejections
    auto const rejected_mrock2 = check_counts(
        rk::mrock::mrock2<true>( fast_op.spectral_radius(), slow_op.spectral_radius() ).abs_tol( 1e-6 ).rel_tol( 1e-6 ),
        2,
        0.05,
        1e-2 );
    auto const rejected_mrkc = check_counts(
        rk::chebyshev::mrkc<true>( fast_op.spectral_radius(), slow_op.spectral_radius() ).abs_tol( 1e-4 ).rel_tol( 1e-4 ),
        1,
        0.05,
        1e-2 );
    CHECK( rejected_mrock2 > 0 );
    CHECK( rejected_mrkc > 0 );
}

TEST_CASE( "multirate::spectral_radius_estimators" )
{
    using namespace multirate_test;
    using state_t = std::valarray<double>;

    laplacian const fast_op{ 64, 50. };
    laplacian const slow_op{ 64, 1. };

    std::size_t n_fast = 0;
    std::size_t n_slow = 0;

    auto pb = ponio::make_problem(
        [&]( double t, state_t const& u, state_t& du )
        {
            ++n_fast;
            fast_op( t, u, du );
        },
        [&]( double t, state_t const& u, state_t& du )
        {
            ++n_slow;
            slow_op( t, u, du );
        } );

    SUBCASE( "user functions: no power method, no estimate after a rejection" )
    {
        std::size_t n_rho_fast = 0;
        std::size_t n_rho_slow = 0;

        auto method = rk::mrock::mrock2<true>(
            [&]( double, state_t const& ) -> double
            {
                ++n_rho_fast;
                return fast_op.spectral_radius();
            },
            [&]( double, state_t const& ) -> double
            {
                ++n_rho_slow;
                return slow_op.spectral_radius();
            } )
                          .abs_tol( 1e-6 )
                          .rel_tol( 1e-6 );

        double const t_end = 0.05;
        auto range         = ponio::make_solver_range( pb, method, fast_op.initial_state(), { 0., t_end }, 1e-2 );
        auto it            = range.begin();

        bool previous_rejected     = false;
        std::size_t n_rejected     = 0;
        std::size_t const max_iter = 10000;
        std::size_t iter           = 0;
        while ( it->time < t_end && iter < max_iter )
        {
            n_fast     = 0;
            n_slow     = 0;
            n_rho_fast = 0;
            n_rho_slow = 0;
            ++it;
            ++iter;

            auto const& info = it.info();

            INFO( "attempt ", iter );
            // the operators are only called by the averaged force: the power method is never called
            CHECK( n_slow == info.number_of_stages );
            CHECK( n_fast == 2 * it.meth.alg.decorator.plan.m * info.number_of_stages );
            // one estimate per step, none after a rejection
            CHECK( n_rho_fast == ( previous_rejected ? 0 : 1 ) );
            CHECK( n_rho_slow == ( previous_rejected ? 0 : 1 ) );

            previous_rejected = !info.success;
            n_rejected += previous_rejected ? 1 : 0;
        }
        CHECK( n_rejected > 0 );
    }

    SUBCASE( "power method on each operator" )
    {
        auto check_radii = [&]( auto const& method )
        {
            auto range = ponio::make_solver_range( pb, method, fast_op.initial_state(), { 0., 1e-2 }, 1e-3 );
            auto it    = range.begin();
            n_fast     = 0;
            n_slow     = 0;
            ++it;

            auto const& alg = it.meth.alg;
            INFO( "method ",
                alg.id,
                ", rho_F = ",
                alg.decorator.rho_fast,
                " (exact ",
                fast_op.spectral_radius(),
                "), rho_S = ",
                alg.decorator.rho_slow,
                " (exact ",
                slow_op.spectral_radius(),
                ")" );
            CHECK( std::abs( alg.decorator.rho_fast - fast_op.spectral_radius() ) <= 0.2 * fast_op.spectral_radius() );
            CHECK( std::abs( alg.decorator.rho_slow - slow_op.spectral_radius() ) <= 0.2 * slow_op.spectral_radius() );

            // the evaluations of the power method are counted with the operator that it estimates
            CHECK( it.info().evals.fast == n_fast );
            CHECK( it.info().evals.slow == n_slow );
            CHECK( n_slow > it.info().number_of_stages );
        };

        check_radii( rk::mrock::mrock2() );
        check_radii( rk::chebyshev::mrkc() );
        check_radii( rk::mrock::mrock2( stab::power_method(), stab::power_method() ) );
    }
}

TEST_CASE( "multirate::factories" )
{
    using namespace multirate_test;

    // the problem of PR #109, ponio::problem( f_fast, f_slow ), or a named problem with a split diffusion give the same result
    laplacian const fast_op{ 32, 20. };
    laplacian const slow_op{ 32, 1. };

    auto pb_109   = ponio::make_problem( fast_op, slow_op );
    auto pb_named = stab::make_stabilized_problem( stab::diffusion( stab::split_operator<laplacian, laplacian>{ fast_op, slow_op } ) );

    auto method = rk::mrock::mrock2( fast_op.spectral_radius(), slow_op.spectral_radius() );
    auto u_109  = solve_fixed( method, pb_109, fast_op.initial_state(), 0.02, 2e-3 );
    auto u_nam  = solve_fixed( method, pb_named, fast_op.initial_state(), 0.02, 2e-3 );
    CHECK( max_norm( u_109 - u_nam ) == 0. );

    // a constant spectral radius is a constant function
    auto u_fn = solve_fixed( rk::mrock::mrock2(
                                 [&]( double, auto const& ) -> double
                                 {
                                     return fast_op.spectral_radius();
                                 },
                                 [&]( double, auto const& ) -> double
                                 {
                                     return slow_op.spectral_radius();
                                 } ),
        pb_109,
        fast_op.initial_state(),
        0.02,
        2e-3 );
    CHECK( max_norm( u_109 - u_fn ) == 0. );

    CHECK( decltype( rk::mrock::mrock2( 1., 1. ) )::id == "mROCK2" );
    CHECK( decltype( rk::chebyshev::mrkc( 1., 1. ) )::id == "mRKC" );
    CHECK( decltype( rk::mrock::mrock2( 1., 1. ) )::order == 2 );
    CHECK( decltype( rk::chebyshev::mrkc( 1., 1. ) )::order == 1 );

    CHECK_THROWS_AS( rk::mrock::mrock2( -1., 1. ), std::invalid_argument );
    CHECK_THROWS_AS( rk::chebyshev::mrkc( 1., -1. ), std::invalid_argument );
    CHECK_THROWS_AS( rk::chebyshev::mrkc( 1., 1., rk::chebyshev::multirate_dimensioning::general, 2. ), std::invalid_argument );
}
