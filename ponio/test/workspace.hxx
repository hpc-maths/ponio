// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

#include <doctest/doctest.h>

#include <ponio/problem.hpp>
#include <ponio/runge_kutta.hpp>

namespace workspace_test
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    namespace rk   = ::ponio::runge_kutta;

    template <typename method_t>
    constexpr std::size_t n_storage = std::remove_cvref_t<method_t>::N_storage;

    /**
     * @brief spectral radius estimator that returns a constant and records the view it is given
     *
     * With `scribble`, it also overwrites every slot of its view, as an estimator is allowed to do.
     */
    template <bool scribble>
    struct recording_estimator
    {
        double rho;
        std::size_t offset = 0;
        std::size_t size   = 0;

        template <typename problem_t, typename state_t, typename view_t>
        double
        operator()( problem_t&&, double, state_t&, double, view_t& U )
        {
            offset = view_t::offset;
            size   = view_t::size;
            if constexpr ( scribble )
            {
                for ( std::size_t i = 0; i < view_t::size; ++i )
                {
                    U[i] = std::numeric_limits<double>::quiet_NaN();
                }
            }
            return rho;
        }
    };

    /**
     * @brief estimator that declares its need of slots of the work array
     */
    struct greedy_estimator
    {
        static constexpr std::size_t storage = 9;

        std::size_t size = 0;

        template <typename problem_t, typename state_t, typename view_t>
        double
        operator()( problem_t&&, double, state_t&, double, view_t& )
        {
            size = view_t::size;
            return 100.;
        }
    };

    /**
     * @brief states \f$u^n\f$ and time steps of the attempts of a method on \f$u' = -100u - u^3\f$ (diffusion and reaction), and
     * number of rejected attempts
     */
    template <typename method_t>
    auto
    attempts( method_t& method )
    {
        auto pb = ::ponio::make_imex_jacobian_problem(
            []( double, double const& u, double& du )
            {
                du = -100. * u;
            },
            []( double, double const& u, double& du )
            {
                du = -u * u * u;
            },
            []( double, double const& u ) -> double
            {
                return -3. * u * u;
            } );

        std::array<double, n_storage<method_t>> U{};
        double tn   = 0.;
        double dt   = 0.5;
        double un   = 1.;
        double unp1 = 0.;

        std::vector<double> history;
        std::size_t n_rejected = 0;
        // for n=0, ..., 29
        for ( std::size_t n = 0; n < 30; ++n )
        {
            method( pb, tn, un, U, dt, unp1 );
            if ( !method.info().success )
            {
                ++n_rejected;
            }
            std::swap( un, unp1 );
            history.push_back( un );
            history.push_back( dt );
        }
        return std::make_pair( history, n_rejected );
    }
} // namespace workspace_test

TEST_CASE( "stabilized::work_view" )
{
    using namespace workspace_test;

    using array_t = std::array<int, 8>;
    array_t U     = { 0, 1, 2, 3, 4, 5, 6, 7 };

    auto view = stab::make_work_view<2, 4>( U );
    static_assert( decltype( view )::offset == 2 && decltype( view )::size == 4 );

    // the slot k of a view is the slot offset + k of the array
    CHECK( &stab::slot<0>( view ) == &U[2] );
    CHECK( &stab::slot<3>( view ) == &U[5] );
    CHECK( &view.slot<1>() == &U[3] );
    CHECK( &view[2] == &U[4] );

    // a sub-view is a view of the same array
    auto sub = view.slots<1, 2>();
    static_assert( std::same_as<decltype( sub ), stab::work_view<3, 2, array_t>> );
    CHECK( &stab::slot<0>( sub ) == &U[3] );
    CHECK( &stab::slot<1>( sub ) == &U[4] );

    stab::slot<1>( sub ) = 42;
    CHECK( U[4] == 42 );

    // intervals of slots: two views share a slot or not, an empty view shares none
    static_assert( stab::disjoint_views<stab::work_view<0, 2, array_t>, stab::work_view<2, 3, array_t>> );
    static_assert( !stab::disjoint_views<stab::work_view<0, 3, array_t>, stab::work_view<2, 3, array_t>> );
    static_assert( !stab::disjoint_views<stab::work_view<2, 3, array_t>, stab::work_view<0, 3, array_t>> );
    static_assert( !stab::disjoint_views<stab::work_view<1, 6, array_t>, stab::work_view<3, 1, array_t>> );
    static_assert( stab::disjoint_views<stab::work_view<0, 3, array_t>, stab::work_view<1, 0, array_t>> );
    static_assert( stab::disjoint_views<stab::work_view<0, 1, array_t>, stab::work_view<1, 1, array_t>, stab::work_view<7, 1, array_t>> );
    static_assert( !stab::disjoint_views<stab::work_view<0, 1, array_t>, stab::work_view<1, 1, array_t>, stab::work_view<0, 8, array_t>> );

#ifdef PONIO_DEBUG_WORKSPACE
    CHECK( stab::debug_workspace );
#else
    CHECK( !stab::debug_workspace );
#endif
}

TEST_CASE( "stabilized::N_storage" )
{
    using namespace workspace_test;

    using beta_0 = rk::pirock::beta_0<double>;
    using power  = stab::power_method;
    using no_tr  = stab::no_shampine_trick;
    using tr     = stab::shampine_trick_on;

    // number of slots of the work array of each configuration: the values before the views (WP5), never more than PR #107 (RD 13
    // or 19, DA 15 or 16, RDA 21 or 27, ROCK2 4, ROCK4 7)
    // | configuration                  | N_storage |
    // |--------------------------------|-----------|
    // | ROCK2, embedded or not         | 4         |
    // | ROCK4                          | 6         |
    // | ROCK4 embedded                 | 7         |
    // | RKC1, RKL1                     | 4         |
    // | RKC2, RKL2                     | 5         |
    // | PIROCK RD                      | 8         |
    // | PIROCK RD embedded             | 9         |
    // | PIROCK RD, Shampine's trick    | 10        |
    // | PIROCK RD embedded, Shampine's | 11        |
    // | PIROCK DA                      | 9         |
    // | PIROCK DA embedded             | 10        |
    // | PIROCK RDA                     | 11        |
    // | PIROCK RDA embedded            | 12        |
    // | PIROCK RDA, Shampine's trick   | 13        |
    // | PIROCK RDA embedded, Shampine  | 14        |
    CHECK( n_storage<decltype( rk::rock::rock2() )> == 4 );
    CHECK( n_storage<decltype( rk::rock::rock2<true>() )> == 4 );
    CHECK( n_storage<decltype( rk::rock::rock4() )> == 6 );
    CHECK( n_storage<decltype( rk::rock::rock4<true>() )> == 7 );
    CHECK( n_storage<decltype( rk::rkc1() )> == 4 );
    CHECK( n_storage<decltype( rk::rkl1() )> == 4 );
    CHECK( n_storage<decltype( rk::rkc2() )> == 5 );
    CHECK( n_storage<decltype( rk::rkl2() )> == 5 );
    CHECK( n_storage<decltype( rk::explicit_rkl2<7>() )> == 5 );

    CHECK( n_storage<decltype( rk::pirock::pirock<1>() )> == 8 );
    CHECK( n_storage<decltype( rk::pirock::pirock<2>() )> == 8 );
    CHECK( n_storage<decltype( rk::pirock::pirock_a1() )> == 8 );
    CHECK( n_storage<decltype( rk::pirock::pirock<1, true>( beta_0(), power(), no_tr() ) )> == 9 );
    CHECK( n_storage<decltype( rk::pirock::pirock<1, false>( beta_0(), power(), tr() ) )> == 10 );
    CHECK( n_storage<decltype( rk::pirock::pirock<1, true>( beta_0(), power(), tr() ) )> == 11 );
    CHECK( n_storage<decltype( rk::pirock::pirock_DA<1>() )> == 9 );
    CHECK( n_storage<decltype( rk::pirock::pirock_DA<1, true>( beta_0(), power() ) )> == 10 );
    CHECK( n_storage<decltype( rk::pirock::pirock_RDA<1>() )> == 11 );
    CHECK( n_storage<decltype( rk::pirock::pirock_RDA<1, true>( beta_0(), power(), no_tr() ) )> == 12 );
    CHECK( n_storage<decltype( rk::pirock::pirock_RDA<1, false>( beta_0(), power(), tr() ) )> == 13 );
    CHECK( n_storage<decltype( rk::pirock::pirock_RDA<1, true>( beta_0(), power(), tr() ) )> == 14 );
}

TEST_CASE( "stabilized::spectral_radius_view" )
{
    using namespace workspace_test;

    SUBCASE( "an estimator works in its own view, without F(t^n, u^n) kept after a rejection" )
    {
        // PIROCK RD embedded keeps F_D( t^n, u^n ) in the last slot of its 9 slots
        auto make = []( auto estimator )
        {
            return rk::pirock::pirock<1, true>( rk::pirock::beta_0<double>(), std::move( estimator ), stab::no_shampine_trick() );
        };
        auto clean    = make( recording_estimator<false>{ 150. } );
        auto scribble = make( recording_estimator<true>{ 150. } );
        static_assert( n_storage<decltype( clean )> == 9 );

        auto const [history_clean, n_rejected_clean] = attempts( clean );
        auto const [history, n_rejected]             = attempts( scribble );

        // the attempts reuse F_D( t^n, u^n ) after a rejection: the estimator that overwrites its slots changes nothing
        CHECK( n_rejected_clean > 0 );
        CHECK( n_rejected == n_rejected_clean );
        CHECK( history == history_clean );

        CHECK( scribble.eig_computer.offset == 0 );
        CHECK( scribble.eig_computer.size == 3 );
    }

    SUBCASE( "an estimator may declare its need" )
    {
        auto method = rk::rock::rock2( greedy_estimator{} );
        static_assert( stab::eig_storage<greedy_estimator> == 9 );
        static_assert( stab::eig_storage<stab::power_method> == 3 );
        static_assert( n_storage<decltype( method )> == 9 );

        std::array<double, 9> U{};
        double tn = 0., dt = 0.1, un = 1., unp1 = 0.;
        auto pb = []( double, double const& u, double& du )
        {
            du = -u;
        };
        method( pb, tn, un, U, dt, unp1 );
        CHECK( method.eig_computer.size == 9 );
    }
}
