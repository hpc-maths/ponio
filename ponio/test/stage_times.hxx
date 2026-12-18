// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <cmath>
#include <string_view>
#include <valarray>

#include <doctest/doctest.h>

#include <ponio/observer.hpp>
#include <ponio/runge_kutta.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>

// A method must evaluate the right hand side of y' = f(t, y) at the time of each stage. Solving the autonomous
// system (y, tau)' = (f(tau, y), 1) instead, the stages carry their time in tau: both solutions must agree to
// rounding. An order test on y' = cos t alone misses a wrong stage time in a first order method.
TEST_CASE_TEMPLATE_DEFINE( "stage_times::non_autonomous_as_autonomous", method_tag, stage_times_non_autonomous_as_autonomous )
{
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

    double const y = ponio::solve( non_autonomous,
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

namespace stage_times_test
{
    struct rkc2_tag
    {
        static constexpr std::string_view id = "RKC2<10>";

        static auto
        make()
        {
            return ponio::runge_kutta::chebyshev::explicit_rkc2<10>();
        }
    };

    struct rkl1_tag
    {
        static constexpr std::string_view id = "RKL1<10>";

        static auto
        make()
        {
            return ponio::runge_kutta::legendre::explicit_rkl1<10>();
        }
    };

    struct rkl2_tag
    {
        static constexpr std::string_view id = "RKL2<10>";

        static auto
        make()
        {
            return ponio::runge_kutta::legendre::explicit_rkl2<10>();
        }
    };

    struct rkl2_s5_tag
    {
        static constexpr std::string_view id = "RKL2<5>";

        static auto
        make()
        {
            return ponio::runge_kutta::legendre::explicit_rkl2<5>();
        }
    };
} // namespace stage_times_test

TEST_CASE_TEMPLATE_INVOKE( stage_times_non_autonomous_as_autonomous,
    stage_times_test::rkc2_tag,
    stage_times_test::rkl1_tag,
    stage_times_test::rkl2_tag,
    stage_times_test::rkl2_s5_tag );
