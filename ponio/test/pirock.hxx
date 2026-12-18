// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <valarray>

#include <doctest/doctest.h>

#include <ponio/observer.hpp>
#include <ponio/problem.hpp>
#include <ponio/runge_kutta.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>

#include "reference/reference_cases.hpp"

namespace pirock_test
{
    namespace stab = ::ponio::runge_kutta::stabilized;

    /**
     * @brief `rock2_finish` of WP2, before ROCK2 became `pirock_finish<0, alpha_one>`: the body of `close_diffusion` is copied as it
     * was, only its signature follows the interface of the finishing procedures
     */
    struct wp2_rock2_finish : stab::uncoupled_finish
    {
        template <bool is_embedded, bool has_R = false, bool has_A = false>
        static constexpr std::size_t n_storage = 4;

        template <bool is_embedded, bool coupled, typename problem_t, typename poly_t, typename coefficients_t, typename sweep_t, typename value_t, typename state_t, typename array_t>
        stab::diffusion_result<state_t>
        close_diffusion( problem_t& f,
            poly_t const&,
            typename poly_t::plan_t const& plan,
            coefficients_t const&,
            sweep_t& sweep,
            value_t,
            value_t dt,
            state_t&,
            array_t& U ) const
        {
            using rock_coeff = typename poly_t::rock_coeff;

            auto& u_sm2      = sweep.u_n;
            auto& us_sm1     = U[0];
            auto& fe_tmp_bis = U[2];
            auto& fe_tmp     = U[3];

            value_t const t_sm2     = sweep.t_n;
            value_t const delta_t_1 = dt * rock_coeff::fp1[plan.deg_index - 1]; // \sigma \Delta t
            value_t const delta_t_2 = dt * rock_coeff::fp2[plan.deg_index - 1]; // -\sigma (1 - \tau/\sigma^2) \Delta t

            f( t_sm2, u_sm2, fe_tmp );
            us_sm1 = u_sm2 + delta_t_1 * fe_tmp;

            f( t_sm2 + delta_t_1, us_sm1, fe_tmp_bis );

            if constexpr ( is_embedded )
            {
                auto& err_D = fe_tmp;
                err_D       = -delta_t_2 * ( fe_tmp_bis - fe_tmp );

                auto& us_s = u_sm2;
                us_s       = us_sm1 + delta_t_1 * fe_tmp_bis - err_D;

                return { us_s, err_D, 2 };
            }
            else // ! is_embedded
            {
                auto& us_s = u_sm2;
                us_s       = us_sm1 + ( delta_t_1 + delta_t_2 ) * fe_tmp_bis - delta_t_2 * fe_tmp;

                return { us_s, us_s, 2 };
            }
        }
    };

    template <bool is_embedded>
    using wp2_rock2 = stab::stabilized_rk<stab::rock2_poly<double>,
        wp2_rock2_finish,
        stab::rock_standard<2, double>,
        is_embedded,
        stab::adaptive_stages,
        stab::detail::power_method,
        stab::scaled_rms_max,
        stab::roles::single>;

    using heat1d = ::ponio_reference::cases::heat1d;

    inline auto
    heat1d_diffusion()
    {
        return []( double, heat1d::state_t const& u, heat1d::state_t& du )
        {
            heat1d::diffusion( u, du );
        };
    }

    /**
     * @brief \f$u(t_{end})\f$ of heat1d with a method and a time step
     */
    template <typename method_t, typename problem_t>
    heat1d::state_t
    solve_heat1d( problem_t& pb, method_t&& method, double dt )
    {
        return ::ponio::solve( pb,
            std::forward<method_t>( method ),
            heat1d::initial_state(),
            ::ponio::time_span<double>{ heat1d::t0, heat1d::t_end },
            dt,
            ::ponio::observer::null_observer() );
    }

    /**
     * @brief \f$\max_i |u_i - v_i| / \max_i |v_i|\f$
     */
    inline double
    relative_distance( heat1d::state_t const& u, heat1d::state_t const& v )
    {
        return std::abs( u - v ).max() / std::abs( v ).max();
    }

    /**
     * @brief true if the two states have the same bits
     */
    inline bool
    same_bits( heat1d::state_t const& u, heat1d::state_t const& v )
    {
        return u.size() == v.size() && std::equal( std::begin( u ), std::end( u ), std::begin( v ) );
    }

    /**
     * @brief constant spectral radius estimator
     */
    struct constant_estimator
    {
        double rho;

        template <typename problem_t, typename state_t, typename array_t>
        double
        operator()( problem_t&&, double, state_t&, double, array_t& ) const
        {
            return rho;
        }
    };
} // namespace pirock_test

TEST_CASE( "pirock::rock2_is_pirock_finish_0" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    namespace rock = ::ponio::runge_kutta::rock;
    using namespace pirock_test;

    static_assert( std::same_as<stab::rock2_finish, stab::pirock_finish<0, stab::alpha_one>> );
    static_assert( std::same_as<std::remove_cvref_t<decltype( rock::rock2().finish )>, stab::pirock_finish<0, stab::alpha_one>> );

    auto pb = heat1d_diffusion();

    // the same u^{n+1} as the ROCK2 of WP2, bit for bit
    for ( std::size_t s : { 3, 5, 10, 20 } )
    {
        INFO( "s = ", s );

        double const dt = 1e-3;

        auto const u_wp2 = solve_heat1d( pb, wp2_rock2<false>().stages( s ), dt );
        auto const u_new = solve_heat1d( pb, rock::rock2().stages( s ), dt );
        CHECK( same_bits( u_new, u_wp2 ) );

        auto const u_wp2_embedded = solve_heat1d( pb, wp2_rock2<true>().stages( s ).abs_tol( 1e-6 ).rel_tol( 1e-6 ), dt );
        auto const u_new_embedded = solve_heat1d( pb, rock::rock2<true>().stages( s ).abs_tol( 1e-6 ).rel_tol( 1e-6 ), dt );
        CHECK( same_bits( u_new_embedded, u_wp2_embedded ) );
    }
}

TEST_CASE( "pirock::diffusion_only_is_rock2" )
{
    namespace stab   = ::ponio::runge_kutta::stabilized;
    namespace rock   = ::ponio::runge_kutta::rock;
    namespace pirock = ::ponio::runge_kutta::pirock;
    using namespace pirock_test;

    // PIROCK on a problem made of a diffusion only, with alpha = 1: the coupling vanishes and PIROCK is ROCK2 (design §2.2, 2)
    auto f  = heat1d_diffusion();
    auto pb = stab::make_stabilized_problem( stab::diffusion( heat1d_diffusion() ) );

    static_assert( !decltype( pb )::has_reaction && !decltype( pb )::has_advection );

    for ( std::size_t s : { 5, 10, 20 } )
    {
        INFO( "s = ", s );

        double const dt = 1e-3;

        auto const u_rock2 = solve_heat1d( f, rock::rock2().stages( s ), dt );

        auto const u_l1 = solve_heat1d( pb, pirock::pirock<1>( pirock::alpha_fixed<double>( 1. ), constant_estimator{ 1. } ).stages( s ), dt );
        auto const u_l2 = solve_heat1d( pb, pirock::pirock<2>( pirock::alpha_fixed<double>( 1. ), constant_estimator{ 1. } ).stages( s ), dt );
        auto const u_DA  = solve_heat1d( pb, pirock::pirock_DA_a1( constant_estimator{ 1. } ).stages( s ), dt );
        auto const u_RDA = solve_heat1d( pb, pirock::pirock_RDA_a1( constant_estimator{ 1. } ).stages( s ), dt );

        CHECK( relative_distance( u_l1, u_rock2 ) <= 1e-13 );
        CHECK( relative_distance( u_l2, u_rock2 ) <= 1e-13 );
        CHECK( relative_distance( u_DA, u_rock2 ) <= 1e-13 );
        CHECK( relative_distance( u_RDA, u_rock2 ) <= 1e-13 );
    }

    SUBCASE( "no operator but the diffusion is evaluated, and no stage is added to the s stages of ROCK2" )
    {
        auto algo = pirock::pirock<1>( pirock::alpha_fixed<double>( 1. ), constant_estimator{ 1. } ).stages( 10 );

        // with the deleted call operator of zero_operator, the coupling or a reaction solver would not compile here
        static_assert( std::same_as<decltype( stab::make_reaction_solver( pb.reaction,
                                        algo.finish.shampine,
                                        1.,
                                        0.,
                                        std::declval<heat1d::state_t&>(),
                                        std::declval<std::size_t&>() ) ),
            stab::no_reaction_solver> );

        std::array<heat1d::state_t, decltype( algo )::N_storage> U;
        U.fill( heat1d::state_t( heat1d::N ) );
        double tn            = 0.;
        double dt            = 1e-3;
        heat1d::state_t un   = heat1d::initial_state();
        heat1d::state_t unp1 = un;

        algo( pb, tn, un, U, dt, unp1 );

        CHECK( algo.info().number_of_stages == 10 );
        CHECK( algo.info().evals.diffusion == 10 );
        CHECK( algo.info().evals.reaction == 0 );
        CHECK( algo.info().evals.advection == 0 );
    }
}

TEST_CASE( "pirock::early_rejection" )
{
    namespace stab   = ::ponio::runge_kutta::stabilized;
    namespace pirock = ::ponio::runge_kutta::pirock;
    using namespace pirock_test;

    // a stiff diffusion and a first time step far too large for the tolerance: E_D > 1 at the first attempt
    double const k     = 1e3;
    double const tol   = 1e-8;
    double const t0    = 0.;
    double const dt0   = 1.;
    double const u0    = 1.;
    std::size_t n_D    = 0;
    std::size_t n_R    = 0;
    std::size_t n_A    = 0;
    std::size_t n_jacR = 0;

    auto f_D = [&]( double t, double u, double& du )
    {
        ++n_D;
        du = -k * u + std::cos( t );
    };
    auto f_R = [&]( double, double u, double& du )
    {
        ++n_R;
        du = -u * u;
    };
    auto df_R = [&]( double, double u ) -> double
    {
        ++n_jacR;
        return -2. * u;
    };
    auto f_A = [&]( double, double u, double& du )
    {
        ++n_A;
        du = 0.5 * u;
    };

    auto check_rejected = [&]( auto& algo, auto& pb, std::size_t n_reaction_stages, std::size_t n_advection_stages )
    {
        std::array<double, std::remove_cvref_t<decltype( algo )>::N_storage> U{};
        double tn   = t0;
        double dt   = dt0;
        double un   = u0;
        double unp1 = 0.;

        n_D = n_R = n_A = n_jacR = 0;
        algo( pb, tn, un, U, dt, unp1 );

        auto const& info = algo.info();
        INFO( "E_D = ", info.error );
        CHECK_FALSE( info.success );
        CHECK( info.error >= 1. );
        // rejected before the coupling: no reaction nor advection
        CHECK( info.evals.reaction == 0 );
        CHECK( info.evals.advection == 0 );
        CHECK( n_R == 0 );
        CHECK( n_jacR == 0 );
        CHECK( n_A == 0 );
        CHECK( info.evals.diffusion == n_D );
        // the time is unchanged and the output of the attempt is u^n (the solver swaps it with its state), the time step is reduced
        CHECK( tn == t0 );
        CHECK( unp1 == u0 );
        CHECK( dt < dt0 );
        // number of stages of the attempt as in PR #107 (s + l + 3 or s + l + 5)
        CHECK( info.number_of_stages >= 4 + 1 + 1 + n_reaction_stages + n_advection_stages );
    };

    SUBCASE( "reaction-diffusion" )
    {
        auto pb   = ::ponio::make_imex_jacobian_problem( f_D, f_R, df_R );
        auto algo = pirock::pirock<1, true>( pirock::beta_0<double>(), constant_estimator{ k }, stab::no_shampine_trick() )
                        .abs_tol( tol )
                        .rel_tol( tol );
        check_rejected( algo, pb, 2, 0 );
    }

    SUBCASE( "diffusion-advection" )
    {
        auto pb   = ::ponio::make_problem( f_D, f_A );
        auto algo = pirock::pirock_DA<2, true>( pirock::alpha_fixed<double>( 1. ), constant_estimator{ k } ).abs_tol( tol ).rel_tol( tol );
        check_rejected( algo, pb, 0, 2 );
    }

    SUBCASE( "reaction-diffusion-advection" )
    {
        auto pb   = ::ponio::make_problem( ::ponio::make_implicit_problem( f_R, df_R ), f_D, f_A );
        auto algo = pirock::pirock_RDA<1, true>( pirock::beta_0<double>(), constant_estimator{ k }, stab::no_shampine_trick() )
                        .abs_tol( tol )
                        .rel_tol( tol );
        check_rejected( algo, pb, 2, 2 );
    }

    SUBCASE( "the next attempt starts again from F_D( t^n, u^n ) of the rejected one, and ends the step" )
    {
        auto pb   = ::ponio::make_imex_jacobian_problem( f_D, f_R, df_R );
        auto algo = pirock::pirock<1, true>( pirock::beta_0<double>(), constant_estimator{ k }, stab::no_shampine_trick() )
                        .abs_tol( tol )
                        .rel_tol( tol );

        std::array<double, decltype( algo )::N_storage> U{};
        double tn   = t0;
        double dt   = dt0;
        double un   = u0;
        double unp1 = 0.;

        std::size_t n_attempts = 0;
        while ( tn == t0 && n_attempts < 100 )
        {
            n_D = 0;
            algo( pb, tn, un, U, dt, unp1 );
            ++n_attempts;
            if ( n_attempts > 1 )
            {
                // s + l + 3 stages; the constant estimator evaluates nothing, the sweep evaluates F_D at u^{(1)}, ..., u^{(s-2+l-1)}
                // (F_D( t^n, u^n ) is kept), 2 evaluations close the diffusion, and 2 more in the coupling if it is reached
                std::size_t const s       = algo.info().number_of_stages - 1 - 3;
                bool const coupling_done  = algo.info().evals.reaction > 0;
                std::size_t const n_sweep = ( s - 2 + 1 ) - 1;
                CHECK( n_D == n_sweep + 2 + ( coupling_done ? 2 : 0 ) );
                CHECK( algo.info().evals.diffusion == n_D );
            }
        }
        CHECK( n_attempts > 1 );
        CHECK( tn > t0 );
    }
}

TEST_CASE( "pirock::coefficients" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;

    // the analysis of PIROCK exists for ROCK2 only
    static_assert( stab::has_pirock_coefficients<stab::rock2_poly<double>, 0> );
    static_assert( stab::has_pirock_coefficients<stab::rock2_poly<double>, 1> );
    static_assert( stab::has_pirock_coefficients<stab::rock2_poly<double>, 2> );
    static_assert( !stab::has_pirock_coefficients<stab::rkc2_poly<double>, 1> );
    static_assert( !stab::has_pirock_coefficients<stab::rock4_poly<double>, 1> );

    using c1 = stab::pirock_coefficients<stab::rock2_poly<double>, 1>;
    using c2 = stab::pirock_coefficients<stab::rock2_poly<double>, 2>;
    CHECK( c1::stability_constant == 0.432 );
    CHECK( c2::stability_constant == 0.811 );
    CHECK( c1::s_min == 4 );
    CHECK( stab::pirock_coefficients<stab::rock2_poly<double>, 0>::s_min == 3 );

    // with alpha = 1, sigma_alpha (1 - tau_alpha / sigma_alpha^2) = -fp2 (design §2.2, 2)
    stab::rock2_poly<double> const poly( c2::stability_constant, c2::s_min );
    stab::pirock_finish<2, stab::alpha_fixed<double>> const finish( stab::alpha_fixed<double>( 1. ) );
    for ( std::size_t s : { 4, 5, 7, 12, 22 } )
    {
        INFO( "s = ", s );
        auto const plan = poly.plan( s );
        auto const c    = finish.coefficients( poly, plan );

        CHECK( c.alpha == 1. );
        CHECK( c.sigma_a == c2::sigma( plan ) );
        CHECK( c.err_a == doctest::Approx( c2::err_coefficient( plan ) ).epsilon( 1e-12 ) );
        CHECK( c.beta == 1. - 2. * poly.dP0( plan, plan.degree + 2 ) );

        // beta_0: beta = 0
        stab::pirock_finish<2, stab::beta_0<double>> const finish_b0;
        CHECK( finish_b0.coefficients( poly, plan ).beta == 0. );
        CHECK( finish_b0.coefficients( poly, plan ).alpha == doctest::Approx( 0.5 / poly.dP0( plan, plan.degree + 2 ) ) );
    }
}
