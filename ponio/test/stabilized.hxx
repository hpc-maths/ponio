// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <valarray>
#include <vector>

#include <doctest/doctest.h>

#include <ponio/observer.hpp>
#include <ponio/runge_kutta.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>

#include "test_order.hxx"

namespace stabilized_test
{
    namespace stab = ::ponio::runge_kutta::stabilized;

    /**
     * @brief \f$T_n\f$, \f$T_n'\f$ and \f$T_n''\f$ at \f$x\f$ in long double, independently of the library
     */
    inline std::array<long double, 3>
    chebyshev_long_double( std::size_t n, long double x )
    {
        long double t_jm1 = 1.L, dt_jm1 = 0.L, ddt_jm1 = 0.L;
        long double t_j = x, dt_j = 1.L, ddt_j = 0.L;
        if ( n == 0 )
        {
            return { t_jm1, dt_jm1, ddt_jm1 };
        }
        for ( std::size_t j = 2; j <= n; ++j )
        {
            long double const t_jp1   = 2.L * x * t_j - t_jm1;
            long double const dt_jp1  = 2.L * t_j + 2.L * x * dt_j - dt_jm1;
            long double const ddt_jp1 = 4.L * dt_j + 2.L * x * ddt_j - ddt_jm1;
            t_jm1                     = t_j;
            dt_jm1                    = dt_j;
            ddt_jm1                   = ddt_j;
            t_j                       = t_jp1;
            dt_j                      = dt_jp1;
            ddt_j                     = ddt_jp1;
        }
        return { t_j, dt_j, ddt_j };
    }

    /**
     * @brief \f$T_n(x)\f$ for a complex \f$x\f$
     */
    inline std::complex<double>
    chebyshev_complex( std::size_t n, std::complex<double> x )
    {
        std::complex<double> t_jm1 = 1.;
        std::complex<double> t_j   = x;
        if ( n == 0 )
        {
            return t_jm1;
        }
        for ( std::size_t j = 2; j <= n; ++j )
        {
            std::complex<double> const t_jp1 = 2. * x * t_j - t_jm1;
            t_jm1                            = t_j;
            t_j                              = t_jp1;
        }
        return t_j;
    }

    /**
     * @brief \f$u^{(n)}\f$ of the Chebyshev sweep on \f$u' = zu\f$, \f$u^{(0)} = 1\f$, \f$h = 1\f$, that is \f$P_n(z)\f$
     */
    template <typename poly_t, typename state_t, std::ptrdiff_t... offsets>
    auto
    sweep_value( poly_t const& poly, typename poly_t::plan_t const& plan, std::size_t n, state_t z, stab::keep_stages<offsets...> keep = {} )
    {
        auto f = [z]( double, state_t const& u, state_t& du )
        {
            du = z * u;
        };
        std::array<state_t, 8> U{};
        state_t u0 = 1.;
        auto sweep = stab::chebyshev_sweep( f, poly, plan, n, 0., 1., u0, stab::make_work_view<0, 8>( U ), keep );
        if constexpr ( sizeof...( offsets ) > 0 )
        {
            return std::make_tuple( sweep.u_n, sweep.t_n, sweep.t_kept, stab::slot<0>( sweep.u_kept ) );
        }
        else // sizeof...( offsets ) == 0
        {
            return std::make_tuple( sweep.u_n, sweep.t_n, sweep.t_kept, state_t{} );
        }
    }

    /**
     * @brief one step of size 1 of a method on \f$u' = zu\f$, \f$u^n = 1\f$: \f$R(z)\f$
     */
    template <typename method_t, typename state_t>
    state_t
    one_step( method_t algo, state_t z )
    {
        auto f = [z]( double, state_t const& u, state_t& du )
        {
            du = z * u;
        };
        std::array<state_t, method_t::N_storage> U{};
        double tn    = 0.;
        double dt    = 1.;
        state_t un   = 1.;
        state_t unp1 = 0.;
        algo( f, tn, un, U, dt, unp1 );
        return unp1;
    }

    /**
     * @brief \f$R(z)\f$ of ROCK2 of \f$s\f$ stages from the tables, independently of the sweep: \f$P_{s-2}(z)(1 + 2\sigma z + \tau z^2)\f$
     */
    inline std::complex<double>
    rock2_stability_function( std::size_t s, std::complex<double> z )
    {
        stab::rock2_poly<double> const poly;
        auto const plan  = poly.plan( s );
        using rock_coeff = stab::rock2_poly<double>::rock_coeff;

        std::complex<double> p_jm2 = 1.;
        std::complex<double> p_jm1 = 1. + poly.coeffs( plan, 1 ).mu_t * z;
        for ( std::size_t j = 2; j <= plan.degree; ++j )
        {
            auto const c                   = poly.coeffs( plan, j );
            double const kappa             = -c.nu;
            std::complex<double> const p_j = ( 1. + kappa ) * p_jm1 - kappa * p_jm2 + c.mu_t * z * p_jm1;
            p_jm2                          = p_jm1;
            p_jm1                          = p_j;
        }
        double const sigma = rock_coeff::fp1[plan.deg_index - 1];
        double const tau   = sigma * rock_coeff::fp2[plan.deg_index - 1] + sigma * sigma;
        return p_jm1 * ( 1. + 2. * sigma * z + tau * z * z );
    }

    /**
     * @brief rkc1_alpha_m of PR #109 (`averaged_forces.hpp`), \f$\omega_1^2 T_m''(\omega_0)/T_m(\omega_0)\f$
     */
    inline double
    pr109_rkc1_alpha_m( std::size_t m, double eps )
    {
        double const w0 = 1. + eps / ( static_cast<double>( m ) * static_cast<double>( m ) );

        // omega_1 = T_m( w0 ) / T_m'( w0 )
        double t_jm2 = 1., t_jm1 = w0, dt_jm2 = 0., dt_jm1 = 1.;
        for ( std::size_t j = 2; j <= m; ++j )
        {
            double const t_j  = 2. * w0 * t_jm1 - t_jm2;
            double const dt_j = 2. * t_jm1 + 2. * w0 * dt_jm1 - dt_jm2;
            t_jm2             = t_jm1;
            t_jm1             = t_j;
            dt_jm2            = dt_jm1;
            dt_jm1            = dt_j;
        }
        double const w1 = t_jm1 / dt_jm1;

        if ( m == 1 )
        {
            return 0.;
        }

        t_jm2          = 1.;
        t_jm1          = w0;
        dt_jm2         = 0.;
        dt_jm1         = 1.;
        double ddt_jm2 = 0., ddt_jm1 = 0.;
        for ( std::size_t j = 2; j <= m; ++j )
        {
            double const t_j   = 2. * w0 * t_jm1 - t_jm2;
            double const dt_j  = 2. * t_jm1 + 2. * w0 * dt_jm1 - dt_jm2;
            double const ddt_j = 4. * dt_jm1 + 2. * w0 * ddt_jm1 - ddt_jm2;
            t_jm2              = t_jm1;
            t_jm1              = t_j;
            dt_jm2             = dt_jm1;
            dt_jm1             = dt_j;
            ddt_jm2            = ddt_jm1;
            ddt_jm1            = ddt_j;
        }
        return w1 * w1 * ddt_jm1 / t_jm1;
    }

    /**
     * @brief constant spectral radius estimator that counts its calls
     */
    struct counting_estimator
    {
        std::size_t calls = 0;
        double rho        = 100.;

        template <typename problem_t, typename state_t, typename array_t>
        double
        operator()( problem_t&&, double, state_t&, double, array_t& )
        {
            ++calls;
            return rho;
        }
    };
} // namespace stabilized_test

TEST_CASE( "stabilized::polynomial_consistency" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;

    // P_s'(0) = 1 for the families without finishing procedure
    for ( std::size_t s : { 2UL, 3UL, 5UL, 10UL, 50UL, 200UL } )
    {
        INFO( "s = ", s );
        stab::rkc1_poly<double> const rkc1;
        stab::rkc2_poly<double> const rkc2;
        stab::rkl1_poly<double> const rkl1;
        stab::rkl2_poly<double> const rkl2;
        CHECK( rkc1.dP0( rkc1.plan( s ), s ) == doctest::Approx( 1. ).epsilon( 1e-12 ) );
        CHECK( rkc2.dP0( rkc2.plan( s ), s ) == doctest::Approx( 1. ).epsilon( 1e-12 ) );
        CHECK( rkl1.dP0( rkl1.plan( s ), s ) == doctest::Approx( 1. ).epsilon( 1e-12 ) );
        CHECK( rkl2.dP0( rkl2.plan( s ), s ) == doctest::Approx( 1. ).epsilon( 1e-12 ) );
        // the abscissa follows the coefficients: c_j = \mu_j c_{j-1} + \nu_j c_{j-2} + \tilde{\mu}_j + \tilde{\gamma}_j
        auto const plan = rkc2.plan( s );
        for ( std::size_t j = 2; j <= s; ++j )
        {
            auto const c = rkc2.coeffs( plan, j );
            CHECK( c.c
                   == doctest::Approx( c.mu * rkc2.abscissa( plan, j - 1 ) + c.nu * rkc2.abscissa( plan, j - 2 ) + c.mu_t + c.gamma_t )
                          .epsilon( 1e-12 ) );
        }
    }

    // ROCK2: R'(0) = P_{s-2}'(0) + 2 \sigma = 1, for each tabulated degree
    {
        stab::rock2_poly<double> const rock2;
        using rock_coeff = stab::rock2_poly<double>::rock_coeff;
        for ( std::size_t i = 0; i < rock_coeff::ms.size(); ++i )
        {
            std::size_t const s = rock_coeff::ms[i] + 2;
            auto const plan     = rock2.plan( s );
            INFO( "ROCK2, s = ", s );
            CHECK( plan.deg_index == i + 1 );
            CHECK( rock2.dP0( plan, s - 2 ) + 2. * rock_coeff::fp1[i] == doctest::Approx( 1. ).epsilon( 1e-12 ) );
        }
    }

    // ROCK4: R'(0) = P_{s-4}'(0) + \sum_i b_i = 1, for each tabulated degree
    {
        stab::rock4_poly<double> const rock4;
        using rock_coeff = stab::rock4_poly<double>::rock_coeff;
        for ( std::size_t i = 0; i < rock_coeff::ms.size(); ++i )
        {
            std::size_t const s = rock_coeff::ms[i] + 4;
            auto const plan     = rock4.plan( s );
            auto const& b       = rock_coeff::fpb[i];
            INFO( "ROCK4, s = ", s );
            CHECK( rock4.dP0( plan, s - 4 ) + b[0] + b[1] + b[2] + b[3] == doctest::Approx( 1. ).epsilon( 1e-12 ) );
        }
    }
}

TEST_CASE( "stabilized::chebyshev_closed_form" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    using stabilized_test::chebyshev_long_double;
    using stabilized_test::sweep_value;

    // R(z) of the sweep on u' = zu equals a_s + b_s T_s( \omega_0 + \omega_1 z ) on [-\ell_s, 0]
    for ( std::size_t s : { 2UL, 5UL, 10UL, 50UL } )
    {
        stab::rkc1_poly<double> const rkc1;
        stab::rkc2_poly<double> const rkc2;

        auto const plan_1 = rkc1.plan( s );
        auto const plan_2 = rkc2.plan( s );

        auto const t_w0_1 = chebyshev_long_double( s, plan_1.w0 );
        auto const t_w0_2 = chebyshev_long_double( s, plan_2.w0 );

        long double const b_s_2 = t_w0_2[2] / ( t_w0_2[1] * t_w0_2[1] );
        long double const a_s_2 = 1.L - b_s_2 * t_w0_2[0];

        for ( std::size_t k = 0; k <= 10; ++k )
        {
            double const z_1 = -rkc1.stability_bound( s ) * static_cast<double>( k ) / 10.;
            double const z_2 = -rkc2.stability_bound( s ) * static_cast<double>( k ) / 10.;

            long double const r_1 = chebyshev_long_double( s, plan_1.w0 + static_cast<long double>( plan_1.w1 ) * z_1 )[0] / t_w0_1[0];
            long double const r_2 = a_s_2 + b_s_2 * chebyshev_long_double( s, plan_2.w0 + static_cast<long double>( plan_2.w1 ) * z_2 )[0];

            INFO( "s = ", s, ", k = ", k );
            CHECK( std::abs( std::get<0>( sweep_value( rkc1, plan_1, s, z_1 ) ) - static_cast<double>( r_1 ) ) <= 1e-12 );
            CHECK( std::abs( std::get<0>( sweep_value( rkc2, plan_2, s, z_2 ) ) - static_cast<double>( r_2 ) ) <= 1e-12 );
            CHECK( std::abs( r_1 ) <= 1.L + 1e-12L );
            CHECK( std::abs( r_2 ) <= 1.L + 1e-12L );
        }
    }

    // ddP0 of RKC1 is \alpha_m of mROCK2 (rkc1_alpha_m of PR #109)
    for ( double eps : { 0.05, 0.1, 2. / 13. } )
    {
        stab::rkc1_poly<double> const rkc1( eps );
        for ( std::size_t m = 1; m <= 60; ++m )
        {
            INFO( "eps = ", eps, ", m = ", m );
            double const alpha_m = stabilized_test::pr109_rkc1_alpha_m( m, eps );
            CHECK( std::abs( rkc1.ddP0( rkc1.plan( m ), m ) - alpha_m ) <= 1e-13 * std::max( 1., std::abs( alpha_m ) ) );
        }
    }
}

TEST_CASE( "stabilized::rock_stability" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    namespace rock = ::ponio::runge_kutta::rock;
    using stabilized_test::one_step;

    // |R(z)| <= 1 on [-0.8 c s^2, 0] for each tabulated number of stages s, cut at the interval [-(c s^2 - offset), 0] that the plan
    // stabilizes with s stages: for ROCK4 with s = 5 and 6, 0.8 c s^2 is above c s^2 - 3 and the domain of R ends at about c s^2 - 3
    auto check_bounded = []( auto const& method, double c, double offset, std::size_t s )
    {
        double const s2    = static_cast<double>( s * s );
        double const z_max = std::min( 0.8 * c * s2, c * s2 - offset );
        double max_abs_r   = 0.;
        for ( std::size_t k = 0; k < 200; ++k )
        {
            double const z = -z_max * static_cast<double>( k ) / 199.;
            max_abs_r      = std::max( max_abs_r, std::abs( one_step( method, z ) ) );
        }
        INFO( method.id, ", s = ", s, ", max |R(z)| = ", max_abs_r );
        CHECK( max_abs_r <= 1. + 1e-12 );
    };

    for ( std::size_t mdeg : stab::rock2_poly<double>::rock_coeff::ms )
    {
        check_bounded( rock::rock2().stages( mdeg + 2 ),
            stab::rock2_poly<double>::default_stability_constant,
            stab::rock2_poly<double>::stability_offset,
            mdeg + 2 );
    }
    for ( std::size_t mdeg : stab::rock4_poly<double>::rock_coeff::ms )
    {
        check_bounded( rock::rock4().stages( mdeg + 4 ),
            stab::rock4_poly<double>::default_stability_constant,
            stab::rock4_poly<double>::stability_offset,
            mdeg + 4 );
    }
}

TEST_CASE( "stabilized::keep_stages" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    using stabilized_test::sweep_value;

    // ROCK2 sweep beyond the degree (recf2) keeps u^{(s-2)} and its time
    stab::rock2_poly<double> const rock2;
    for ( std::size_t s : { 3UL, 8UL, 22UL } )
    {
        auto const plan = rock2.plan( s );
        double const z  = -3.;

        auto const [u_sm2, t_sm2, t_kept_0, u_kept_0] = sweep_value( rock2, plan, plan.degree, z );
        for ( std::size_t ell : { 1UL, 2UL } )
        {
            auto const [u_sm2pl, t_sm2pl, t_kept, u_kept] = sweep_value( rock2, plan, plan.degree + ell, z, stab::keep_stages<0>() );

            INFO( "s = ", s, ", ell = ", ell );
            CHECK( u_kept == u_sm2 );
            CHECK( t_kept[0] == t_sm2 );
            CHECK( t_sm2pl == doctest::Approx( rock2.abscissa( plan, plan.degree + ell ) ) );
        }
        CHECK_THROWS_AS( std::ignore = sweep_value( rock2, plan, plan.degree + 3, z ), std::out_of_range );
    }
}

TEST_CASE( "stabilized::fixed_stages" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    namespace rk   = ::ponio::runge_kutta;
    using stabilized_test::one_step;

    SUBCASE( "the spectral radius estimator is never called" )
    {
        stabilized_test::counting_estimator eig;

        auto pb = []( double, std::valarray<double> const& u, std::valarray<double>& du )
        {
            du = -u;
        };
        auto solve = [&]( auto const& algo )
        {
            return ponio::solve( pb,
                algo,
                std::valarray<double>{ 1., 2. },
                ponio::time_span<double>{ 0., 1. },
                0.1,
                ponio::observer::null_observer() );
        };

        solve( rk::rock::rock2( eig ).stages( 10 ) );
        solve( rk::rock::rock4( eig ).stages( 9 ) );
        solve( rk::rock::rock2<true>( eig ).stages( 10 ) );
        solve( rk::rkc1( eig ).stages( 7 ) );
        solve( rk::rkc2( eig ).stages( 7 ) );
        solve( rk::rkl1( eig ).stages( 7 ) );
        solve( rk::rkl2( eig ).stages( 7 ) );
        CHECK( eig.calls == 0 );

        // and called once per step otherwise
        solve( rk::rkc2( eig ) );
        CHECK( eig.calls == 10 );
    }

    SUBCASE( "ROCK2 and ROCK4 need a tabulated number of stages" )
    {
        // s-2 = 21 and s-4 = 21 are not tabulated
        CHECK_THROWS_AS( std::ignore = rk::rock::rock2().stages( 23 ), std::invalid_argument );
        CHECK_THROWS_AS( std::ignore = rk::rock::rock4().stages( 25 ), std::invalid_argument );
        CHECK_THROWS_AS( std::ignore = rk::rock::rock2().stages( 2 ), std::invalid_argument );
        CHECK_THROWS_AS( std::ignore = rk::rock::rock4().stages( 4 ), std::invalid_argument );
        CHECK_THROWS_AS( std::ignore = rk::rkc2().stages( 1 ), std::invalid_argument );
        CHECK_THROWS_AS( std::ignore = rk::rkl2().stages( 1 ), std::invalid_argument );
        // s-2 = 5 is tabulated
        CHECK_NOTHROW( std::ignore = rk::rock::rock2().stages( 7 ) );
        CHECK( rk::rock::rock2().stages( 7 ).fixed_plan.s == 7 );
    }

    SUBCASE( "one step on u' = \\lambda u, \\lambda complex, gives R(\\lambda \\Delta t)" )
    {
        using cplx = std::complex<double>;

        for ( cplx z : { cplx( -1., 0. ), cplx( -10., 3. ), cplx( -25., -1. ), cplx( -0.5, 2. ) } )
        {
            INFO( "z = ", z.real(), " + i ", z.imag() );

            // \lambda = z / \Delta t
            double const dt      = 0.5;
            cplx const lambda_dt = z;
            auto pb_scaled       = [z, dt]( double, cplx const& u, cplx& du )
            {
                du = z / dt * u;
            };

            // RKC2, 10 stages: R(z) = a_s + b_s T_s( \omega_0 + \omega_1 z )
            stab::rkc2_poly<double> const rkc2;
            auto const plan   = rkc2.plan( 10 );
            auto const t_w0   = stabilized_test::chebyshev_long_double( 10, plan.w0 );
            double const b_s  = static_cast<double>( t_w0[2] / ( t_w0[1] * t_w0[1] ) );
            double const a_s  = 1. - b_s * static_cast<double>( t_w0[0] );
            cplx const r_rkc2 = a_s + b_s * stabilized_test::chebyshev_complex( 10, plan.w0 + plan.w1 * lambda_dt );

            cplx const u_rkc2 = ponio::solve( pb_scaled,
                rk::rkc2().stages( 10 ),
                cplx( 1., 0. ),
                ponio::time_span<double>{ 0., dt },
                dt,
                ponio::observer::null_observer() );
            CHECK( std::abs( u_rkc2 - r_rkc2 ) <= 1e-12 * std::max( 1., std::abs( r_rkc2 ) ) );
            CHECK( std::abs( one_step( rk::explicit_rkc2<10>(), z ) - r_rkc2 ) <= 1e-12 * std::max( 1., std::abs( r_rkc2 ) ) );

            // ROCK2, 12 stages: R(z) = P_{s-2}(z) ( 1 + 2 \sigma z + \tau z^2 )
            cplx const r_rock2 = stabilized_test::rock2_stability_function( 12, lambda_dt );
            cplx const u_rock2 = ponio::solve( pb_scaled,
                rk::rock::rock2().stages( 12 ),
                cplx( 1., 0. ),
                ponio::time_span<double>{ 0., dt },
                dt,
                ponio::observer::null_observer() );
            CHECK( std::abs( u_rock2 - r_rock2 ) <= 1e-12 * std::max( 1., std::abs( r_rock2 ) ) );
            CHECK( std::abs( one_step( rk::rock::rock2().stages( 12 ), z ) - r_rock2 ) <= 1e-12 * std::max( 1., std::abs( r_rock2 ) ) );

            // the other families run on a complex state too
            CHECK( std::abs( one_step( rk::rock::rock4().stages( 9 ), z ) ) > 0. );
            CHECK( std::abs( one_step( rk::rkc1().stages( 9 ), z ) ) > 0. );
            CHECK( std::abs( one_step( rk::rkl1().stages( 9 ), z ) ) > 0. );
            CHECK( std::abs( one_step( rk::rkl2().stages( 9 ), z ) ) > 0. );
            CHECK( std::abs( one_step( rk::rock::rock2<true>().stages( 12 ), z ) ) > 0. );
        }
    }
}

TEST_CASE( "stabilized::adaptive_stages" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;

    // smallest s whose stability interval contains \rho \Delta t
    auto check_smallest = []( auto const& poly, auto bound )
    {
        for ( double z : { 0., 0.5, 3., 10., 77., 1000., 12345. } )
        {
            double dt       = 1.;
            auto const plan = poly.plan( z, dt );
            INFO( poly.id, ", z = ", z, ", s = ", plan.s );
            CHECK( dt == 1. );
            CHECK( bound( plan.s ) >= z );
            if ( plan.s > poly.s_min )
            {
                CHECK( bound( plan.s - 1 ) < z );
            }
        }
    };

    stab::rkc1_poly<double> const rkc1;
    stab::rkc2_poly<double> const rkc2;
    check_smallest( rkc1,
        [&]( std::size_t s )
        {
            return rkc1.stability_bound( s );
        } );
    check_smallest( rkc2,
        [&]( std::size_t s )
        {
            return rkc2.stability_bound( s );
        } );
    check_smallest( stab::rkl1_poly<double>(),
        []( std::size_t s )
        {
            return static_cast<double>( s * s + s );
        } );
    check_smallest( stab::rkl2_poly<double>(),
        []( std::size_t s )
        {
            return static_cast<double>( s * s + s - 2 ) / 2.;
        } );

    // ROCK2 above 200 stages reduces the time step
    stab::rock2_poly<double> const rock2;
    double dt       = 1.;
    auto const plan = rock2.plan( 1e6, dt );
    CHECK( plan.s == 200 );
    CHECK( dt < 1. );
}

TEST_CASE_TEMPLATE_DEFINE( "stabilized::non_autonomous_as_autonomous", method_tag, stabilized_non_autonomous_as_autonomous )
{
    // same check as stage_times::non_autonomous_as_autonomous, on the adaptive methods (with a constant spectral radius)
    double const t0 = 0.3;
    double const tf = 1.3;
    double const dt = 0.1;

    auto non_autonomous = []( double t, double y, double& dy )
    {
        dy = std::cos( t ) - y;
    };
    auto autonomous = []( double, std::valarray<double> const& u, std::valarray<double>& du )
    {
        du = { std::cos( u[1] ) - u[0], 1. };
    };

    double const y                = ponio::solve( non_autonomous,
        method_tag::make(),
        1.,
        ponio::time_span<double>{ t0, tf },
        dt,
        ponio::observer::null_observer() );
    std::valarray<double> const u = ponio::solve( autonomous,
        method_tag::make(),
        std::valarray<double>{ 1., t0 },
        ponio::time_span<double>{ t0, tf },
        dt,
        ponio::observer::null_observer() );

    INFO( method_tag::id );
    CHECK( y == doctest::Approx( u[0] ).epsilon( 1e-13 ) );
}

namespace stabilized_test
{
    inline auto
    eig_100()
    {
        return []( auto&&, double, auto&, double, auto& )
        {
            return 100.;
        };
    }

    struct rkc1_tag
    {
        static constexpr std::string_view id = "RKC1";

        static auto
        make()
        {
            return ponio::runge_kutta::rkc1( eig_100() );
        }
    };

    struct rkc2_tag
    {
        static constexpr std::string_view id = "RKC2";

        static auto
        make()
        {
            return ponio::runge_kutta::rkc2( eig_100() );
        }
    };

    struct rkl1_tag
    {
        static constexpr std::string_view id = "RKL1";

        static auto
        make()
        {
            return ponio::runge_kutta::rkl1( eig_100() );
        }
    };

    struct rkl2_tag
    {
        static constexpr std::string_view id = "RKL2";

        static auto
        make()
        {
            return ponio::runge_kutta::rkl2( eig_100() );
        }
    };

    struct rock2_tag
    {
        static constexpr std::string_view id = "ROCK2";

        static auto
        make()
        {
            return ponio::runge_kutta::rock::rock2( eig_100() );
        }
    };

    struct rock4_tag
    {
        static constexpr std::string_view id = "ROCK4";

        static auto
        make()
        {
            return ponio::runge_kutta::rock::rock4( eig_100() );
        }
    };
} // namespace stabilized_test

TEST_CASE_TEMPLATE_INVOKE( stabilized_non_autonomous_as_autonomous,
    stabilized_test::rkc1_tag,
    stabilized_test::rkc2_tag,
    stabilized_test::rkl1_tag,
    stabilized_test::rkl2_tag,
    stabilized_test::rock2_tag,
    stabilized_test::rock4_tag );

TEST_CASE( "order::stabilized_adaptive_stages" )
{
    // NOLINTBEGIN(misc-include-cleaner)
    using stabilized_methods = std::tuple<decltype( ponio::runge_kutta::rkc1() ),
        decltype( ponio::runge_kutta::rkc2() ),
        decltype( ponio::runge_kutta::rkl1() ),
        decltype( ponio::runge_kutta::rkl2() )>;
    // NOLINTEND(misc-include-cleaner)

    test_order<class_method::explicit_method>::on<stabilized_methods>();
}
