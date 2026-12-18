// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Benchmark of the stabilized methods (not run by the CI): heat equation in 1D with N = 1e5 interior nodes and std::valarray, at a
// given number of stages. It only uses factories that exist before and after the stabilized engine (rock2, rock4, explicit_rkc2,
// explicit_rkl1, explicit_rkl2), so that the same file measures both implementations.
//
//   bench_stabilized [n_repeat]
//
// prints, for each method, the number of stages, the best time per step over n_repeat runs (default 7) and the middle value of
// the state before the last step.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numbers>
#include <string>
#include <valarray>

#include <ponio/runge_kutta.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>

namespace
{
    constexpr std::size_t n_nodes = 100'000;
    constexpr std::size_t n_steps = 40;

    double const dx  = 1. / static_cast<double>( n_nodes + 1 );
    double const rho = 4. / ( dx * dx );

    // \partial_t u = \partial_{xx} u, homogeneous Dirichlet
    void
    heat( double, std::valarray<double> const& u, std::valarray<double>& du )
    {
        double const oneoverdx2 = 1. / ( dx * dx );
        std::size_t const n     = u.size();

        du[0] = ( -2. * u[0] + u[1] ) * oneoverdx2;
        for ( std::size_t i = 1; i < n - 1; ++i )
        {
            du[i] = ( u[i - 1] - 2. * u[i] + u[i + 1] ) * oneoverdx2;
        }
        du[n - 1] = ( u[n - 2] - 2. * u[n - 1] ) * oneoverdx2;
    }

    std::valarray<double>
    initial_state()
    {
        std::valarray<double> u( n_nodes );
        for ( std::size_t i = 0; i < n_nodes; ++i )
        {
            u[i] = std::sin( std::numbers::pi * static_cast<double>( i + 1 ) * dx );
        }
        return u;
    }

    auto
    eig()
    {
        return []( auto&&, double, auto&, double, auto& ) -> double
        {
            return rho;
        };
    }

    // best time per step (in ms) over n_repeat runs of n_steps steps of size z / rho
    template <typename algorithm_t>
    void
    bench( std::string const& name, algorithm_t const& algo, double z, int n_repeat )
    {
        double const dt      = z / rho;
        double best          = std::numeric_limits<double>::max();
        std::size_t n_stages = 0;
        double checksum      = 0.;

        for ( int r = 0; r < n_repeat; ++r )
        {
            auto range = ponio::make_solver_range( heat, algo, initial_state(), { 0., static_cast<double>( n_steps ) * dt }, dt );

            auto const start = std::chrono::steady_clock::now();
            for ( auto it = range.begin(); it != range.end(); ++it )
            {
                n_stages = it.info().number_of_stages;
                checksum = it->state[n_nodes / 2];
            }
            auto const stop = std::chrono::steady_clock::now();

            best = std::min( best, std::chrono::duration<double, std::milli>( stop - start ).count() / static_cast<double>( n_steps ) );
        }

        std::printf( "| %-12s | %3zu | %9.3f | %.6e |\n", name.c_str(), n_stages, best, checksum );
    }
} // namespace

int
main( int argc, char** argv )
{
    int const n_repeat = argc > 1 ? std::atoi( argv[1] ) : 7;

    namespace rk = ponio::runge_kutta;

    std::printf( "| method       |   s | ms / step | checksum     |\n" );
    std::printf( "|--------------|-----|-----------|--------------|\n" );

    // z = rho dt chosen so that rock2 takes s = 20 and rock4 s = 20 stages
    bench( "ROCK2", rk::rock::rock2( eig() ), 0.811 * 19.5 * 19.5 - 1.5, n_repeat );
    bench( "ROCK4", rk::rock::rock4( eig() ), 0.353 * 19.5 * 19.5 - 3., n_repeat );
    bench( "RKC2<10>", rk::explicit_rkc2<10>(), 50., n_repeat );
    bench( "RKC2<40>", rk::explicit_rkc2<40>(), 800., n_repeat );
    bench( "RKL1<10>", rk::explicit_rkl1<10>(), 100., n_repeat );
    bench( "RKL2<10>", rk::explicit_rkl2<10>(), 50., n_repeat );

    return 0;
}
