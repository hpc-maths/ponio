// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include <doctest/doctest.h>

#include <Eigen/Dense>

#include <ponio/problem.hpp>
#include <ponio/runge_kutta.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>

namespace stabilized_controllers_test
{
    namespace stab = ::ponio::runge_kutta::stabilized;

    /**
     * @brief copy of the controller of PR #107 (`pirock.hpp`, namespace `adaptive`), the reference of `pirock_controller`
     */
    template <typename value_t>
    struct controller_pr107
    {
        value_t
        raw_factor( value_t error )
        {
            ++attempt_count;

            if ( attempt_count % 100 == 0 )
            {
                if ( rejected_since_update >= 10 )
                {
                    damping_factor *= static_cast<value_t>( 0.8 );
                }
                if ( rejected_since_update == 0 )
                {
                    damping_factor *= static_cast<value_t>( 1.02 );
                }

                damping_factor        = std::min( static_cast<value_t>( 0.8 ), std::max( static_cast<value_t>( 0.4 ), damping_factor ) );
                rejected_since_update = 0;
            }

            // The stored error is RMS^2, hence the -1/4 exponent.
            return std::pow( error, static_cast<value_t>( -0.25 ) );
        }

        value_t
        apply_memory( value_t factor, value_t diffusion_error, value_t competing_error, value_t dt ) const
        {
            // A factor 10 on RMS corresponds to 100 in RMS^2.
            if ( previous_error != static_cast<value_t>( 0. ) && !previous_rejected && diffusion_error >= 100. * competing_error )
            {
                value_t const memory_factor = std::pow( previous_error, static_cast<value_t>( 0.25 ) ) * factor * factor
                                            * ( dt / previous_dt );
                return std::min( factor, memory_factor );
            }

            return factor;
        }

        value_t
        limit_factor( value_t factor )
        {
            if ( previous_rejected )
            {
                maximum_factor = static_cast<value_t>( 1. );
            }

            return std::min( maximum_factor, std::max( static_cast<value_t>( 0.1 ), damping_factor * factor ) );
        }

        value_t
        rejected_step( value_t new_dt, value_t current_time )
        {
            value_t retry_dt = static_cast<value_t>( 0.8 ) * new_dt;

            if ( previous_rejection_time == current_time )
            {
                ++consecutive_rejections;
                if ( consecutive_rejections == 10 )
                {
                    retry_dt = static_cast<value_t>( 1.0e-5 );
                }
            }
            previous_rejection_time = current_time;

            ++rejected_since_update;
            previous_rejected = true;

            return retry_dt;
        }

        value_t
        accepted_step( value_t error, value_t current_dt, value_t new_dt )
        {
            previous_error = error;
            previous_dt    = current_dt;

            if ( previous_rejected )
            {
                new_dt                 = std::min( new_dt, current_dt );
                consecutive_rejections = 0;
            }

            maximum_factor    = static_cast<value_t>( 2. );
            previous_rejected = false;

            return new_dt;
        }

        value_t maximum_factor = static_cast<value_t>( 5. );
        value_t damping_factor = static_cast<value_t>( 0.8 );

        std::size_t attempt_count         = 0;
        std::size_t rejected_since_update = 0;
        bool previous_rejected            = false;

        value_t previous_error = static_cast<value_t>( 0. );
        value_t previous_dt    = static_cast<value_t>( 0. );

        value_t previous_rejection_time    = static_cast<value_t>( 0. );
        std::size_t consecutive_rejections = 0;
    };

    /**
     * @brief one attempt: norms of the errors of the diffusion and of the reaction
     */
    struct attempt
    {
        double err_D;
        double err_R;
    };

    /**
     * @brief time steps given by a controller on a sequence of attempts, driven like `stabilized_rk` with an early rejection
     *
     * @param ctl      controller
     * @param attempts errors of the attempts
     * @param dt0      first time step
     */
    template <typename controller_t>
    std::vector<double>
    drive( controller_t ctl, std::vector<attempt> const& attempts, double dt0 )
    {
        std::vector<double> dts = { dt0 };
        stab::step_history<double> h;
        double tn = 0.;
        double dt = dt0;

        for ( auto const& a : attempts )
        {
            h.time = tn;

            stab::errors<double, true, false, false> const early{ a.err_D, 0., 0. };
            if ( ctl.early_reject( early ) )
            {
                ctl.reject( early, dt, h );
                h.rejected();
                dts.push_back( dt );
                continue;
            }

            stab::errors<double, true, false> const err{ a.err_D, a.err_R, 0. };
            double const error    = ctl.combine( err );
            double const dt_tried = dt;
            if ( error < 1. )
            {
                ctl.accept( err, dt, h );
                h.accepted( error, dt_tried );
                tn += dt_tried;
            }
            else
            {
                ctl.reject( err, dt, h );
                h.rejected();
            }
            dts.push_back( dt );
        }

        return dts;
    }

    /**
     * @brief time steps given by the controller of PR #107 on the same sequence (code of `pirock_impl::operator()`)
     */
    inline std::vector<double>
    drive_pr107( std::vector<attempt> const& attempts, double dt0 )
    {
        controller_pr107<double> ctl;
        std::vector<double> dts = { dt0 };
        double tn               = 0.;
        double dt               = dt0;

        for ( auto const& a : attempts )
        {
            double const err_D_scalar = a.err_D * a.err_D;
            double const err_R_scalar = a.err_R * a.err_R;

            if ( err_D_scalar >= 1.0 )
            {
                double fac = ctl.raw_factor( err_D_scalar );
                fac        = ctl.limit_factor( fac );
                dt         = ctl.rejected_step( dt * fac, tn );
                dts.push_back( dt );
                continue;
            }

            double const error  = std::max( err_D_scalar, err_R_scalar );
            double fac          = ctl.raw_factor( error );
            fac                 = ctl.apply_memory( fac, err_D_scalar, err_R_scalar, dt );
            fac                 = ctl.limit_factor( fac );
            double const new_dt = dt * fac;

            if ( error < 1.0 )
            {
                tn += dt;
                dt = ctl.accepted_step( error, dt, new_dt );
            }
            else
            {
                dt = ctl.rejected_step( new_dt, tn );
            }
            dts.push_back( dt );
        }

        return dts;
    }

    /**
     * @brief user controller: constant factor, always accepts
     */
    struct constant_factor_controller
    {
        double factor = 1.5;

        template <typename errors_t>
        bool
        early_reject( errors_t const& ) const
        {
            return false;
        }

        template <typename errors_t>
        double
        combine( errors_t const& ) const
        {
            return 0.;
        }

        template <typename errors_t, typename history_t>
        void
        accept( errors_t const&, double& dt, history_t const& ) const
        {
            dt *= factor;
        }

        template <typename errors_t, typename history_t>
        void
        reject( errors_t const&, double& dt, history_t const& ) const
        {
            dt /= factor;
        }
    };

    /**
     * @brief heat equation \f$\dot{u} = \partial_{xx}u\f$ on \f$]0, 1[\f$ with homogeneous Dirichlet conditions, \f$N\f$ interior points
     */
    struct heat
    {
        std::size_t n = 50;

        void
        operator()( double, std::valarray<double> const& u, std::valarray<double>& du ) const
        {
            double const dx    = 1. / static_cast<double>( n + 1 );
            double const oodx2 = 1. / ( dx * dx );
            for ( std::size_t i = 0; i < n; ++i )
            {
                double const u_l = ( i == 0 ) ? 0. : u[i - 1];
                double const u_r = ( i == n - 1 ) ? 0. : u[i + 1];
                du[i]            = oodx2 * ( u_l - 2. * u[i] + u_r );
            }
        }

        double
        spectral_radius() const
        {
            double const dx = 1. / static_cast<double>( n + 1 );
            return 4. / ( dx * dx );
        }

        std::valarray<double>
        initial_state() const
        {
            std::valarray<double> u( n );
            for ( std::size_t i = 0; i < n; ++i )
            {
                double const x = static_cast<double>( i + 1 ) / static_cast<double>( n + 1 );
                u[i]           = std::sin( M_PI * x ) + 0.5 * std::sin( 3. * M_PI * x );
            }
            return u;
        }
    };

    /**
     * @brief record of the attempts of an adaptive run: time step, acceptance, error
     */
    struct run_record
    {
        std::vector<double> dt; // time step given for the next attempt
        std::vector<bool> success;
        std::vector<double> error;
        std::valarray<double> final_state;
    };

    /**
     * @brief runs a method on `heat` with `make_solver_range` and records its attempts
     */
    template <typename problem_t, typename method_t>
    run_record
    run_heat( problem_t pb, method_t method, heat const& h, double t_end, double dt0 )
    {
        run_record r;
        auto range = ponio::make_solver_range( pb, method, h.initial_state(), { 0., t_end }, dt0 );
        auto it    = range.begin();
        while ( it->time < t_end )
        {
            ++it;
            r.dt.push_back( it->time_step );
            r.success.push_back( it.info().success );
            r.error.push_back( it.info().error );
        }
        r.final_state = it->state;
        return r;
    }

    /**
     * @brief true if `make_stabilized_problem` accepts these arguments
     */
    template <typename... tagged_t>
    concept can_make_stabilized_problem = requires( tagged_t... tagged ) { stab::make_stabilized_problem( tagged... ); };

} // namespace stabilized_controllers_test

TEST_CASE( "stabilized::error_norms" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;

    // with a_tol = r_tol = 1:
    // | i | e_i | u^n_i | u^{n+1}_i | 1 + max(|u^n_i|, |u^{n+1}_i|) | w_i (max) | 1 + |u^{n+1}_i| | w_i (unp1) |
    // |---|-----|-------|-----------|-------------------------------|-----------|-----------------|------------|
    // | 0 | 3   | 1     | 2         | 3                             | 1         | 3               | 1          |
    // | 1 | -6  | -2    | 1         | 3                             | 2         | 2               | 3          |
    // | 2 | 4   | 0.5   | -1        | 2                             | 2         | 2               | 2          |
    double const rms_max  = std::sqrt( ( 1. + 4. + 4. ) / 3. );
    double const rms_unp1 = std::sqrt( ( 1. + 9. + 4. ) / 3. );
    double const max_norm = 2.;

    auto check_norms =
        []( auto const& e, auto const& un, auto const& unp1, double expected_rms_max, double expected_rms_unp1, double expected_max )
    {
        CHECK( stab::scaled_rms_max()( e, un, unp1, 1., 1. ) == doctest::Approx( expected_rms_max ).epsilon( 1e-15 ) );
        CHECK( stab::scaled_rms_unp1()( e, un, unp1, 1., 1. ) == doctest::Approx( expected_rms_unp1 ).epsilon( 1e-15 ) );
        CHECK( stab::scaled_max_norm()( e, un, unp1, 1., 1. ) == doctest::Approx( expected_max ).epsilon( 1e-15 ) );
    };

    SUBCASE( "std::array" )
    {
        check_norms( std::array<double, 3>{ 3., -6., 4. },
            std::array<double, 3>{ 1., -2., 0.5 },
            std::array<double, 3>{ 2., 1., -1. },
            rms_max,
            rms_unp1,
            max_norm );
    }
    SUBCASE( "std::valarray" )
    {
        check_norms( std::valarray<double>{ 3., -6., 4. },
            std::valarray<double>{ 1., -2., 0.5 },
            std::valarray<double>{ 2., 1., -1. },
            rms_max,
            rms_unp1,
            max_norm );
    }
    SUBCASE( "Eigen::Vector3d" )
    {
        check_norms( Eigen::Vector3d( 3., -6., 4. ), Eigen::Vector3d( 1., -2., 0.5 ), Eigen::Vector3d( 2., 1., -1. ), rms_max, rms_unp1, max_norm );
    }
    SUBCASE( "range of ranges is flattened" )
    {
        using state_t = std::vector<std::array<double, 1>>;
        check_norms( state_t{ { 3. }, { -6. }, { 4. } },
            state_t{ { 1. }, { -2. }, { 0.5 } },
            state_t{ { 2. }, { 1. }, { -1. } },
            rms_max,
            rms_unp1,
            max_norm );
    }
    SUBCASE( "scalars" )
    {
        // one degree of freedom: every norm is |e| / ( a_tol + r_tol scale )
        check_norms( -6., -2., 1., 2., 3., 2. );
        check_norms( std::complex<double>( 0., -6. ), std::complex<double>( -2., 0. ), std::complex<double>( 0., 1. ), 2., 3., 2. );
    }

    static_assert( stab::error_norm<stab::scaled_rms_max, std::valarray<double>, double> );
    static_assert( stab::error_norm<stab::scaled_rms_unp1, std::valarray<double>, double> );
    static_assert( stab::error_norm<stab::scaled_max_norm, std::valarray<double>, double> );
}

TEST_CASE( "stabilized::controllers" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    using namespace stabilized_controllers_test;

    static_assert( stab::step_controller<stab::rock_standard<2>> );
    static_assert( stab::step_controller<stab::rock_standard<4>> );
    static_assert( stab::step_controller<stab::watts_gustafsson<>> );
    static_assert( stab::step_controller<stab::pirock_controller<>> );
    static_assert( stab::step_controller<constant_factor_controller> );
    static_assert( !stab::step_controller<stab::fixed_step_controller> );

    std::vector<double> const sequence = { 0.5, 2.0, 0.8, 0.1 };
    double const dt0                   = 0.1;

    std::vector<attempt> diffusion_only;
    for ( double err : sequence )
    {
        diffusion_only.push_back( { err, 0. } );
    }

    SUBCASE( "rock_standard" )
    {
        // ROCK2: 0.8 min( 2, max( 0.5, err^{-1/2} ) ); ROCK4: min( 5, max( 0.1, 0.8 err^{-1/4} ) ), after acceptance or rejection
        auto const dts_2 = drive( stab::rock_standard<2>(), diffusion_only, dt0 );
        auto const dts_4 = drive( stab::rock_standard<4>(), diffusion_only, dt0 );

        double dt_2 = dt0;
        double dt_4 = dt0;
        for ( std::size_t k = 0; k < sequence.size(); ++k )
        {
            dt_2 = 0.8 * std::min( 2., std::max( 0.5, std::sqrt( 1. / sequence[k] ) ) ) * dt_2;
            dt_4 = std::min( 5., std::max( 0.1, 0.8 * std::pow( 1. / sequence[k], 0.25 ) ) ) * dt_4;
            CHECK( dts_2[k + 1] == dt_2 );
            CHECK( dts_4[k + 1] == dt_4 );
        }
    }

    SUBCASE( "watts_gustafsson" )
    {
        auto const dts = drive( stab::watts_gustafsson<>(), diffusion_only, dt0 );

        // formula written by hand for {0.5, 2.0, 0.8, 0.1}
        // attempt 1, accepted, no history:        fac = 0.5^{-1/2}
        double const dt_1 = dt0 * std::min( 5., std::max( 0.1, 0.8 * std::sqrt( 2. ) ) );
        // attempt 2, rejected, memory from attempt 1: fac = min( 2^{-1/2}, 0.5^{1/2} fac^2 dt_1/dt0 ), then times 0.8
        double const fac_2 = std::min( std::sqrt( 0.5 ), std::sqrt( 0.5 ) * 0.5 * ( dt_1 / dt0 ) );
        double const dt_2  = 0.8 * dt_1 * std::min( 5., std::max( 0.1, 0.8 * fac_2 ) );
        // attempt 3, accepted after a rejection: standard formula, fac_max = 1
        double const dt_3 = dt_2 * std::min( 1., std::max( 0.1, 0.8 * std::sqrt( 1. / 0.8 ) ) );
        // attempt 4, accepted after an accepted attempt: memory from attempt 3 (err 0.8, step dt_2), fac_max = 5
        double const fac_4 = std::min( std::sqrt( 10. ), std::sqrt( 0.8 ) * 10. * ( dt_3 / dt_2 ) );
        double const dt_4  = dt_3 * std::min( 5., std::max( 0.1, 0.8 * fac_4 ) );

        CHECK( dts[1] == doctest::Approx( dt_1 ).epsilon( 1e-15 ) );
        CHECK( dts[2] == doctest::Approx( dt_2 ).epsilon( 1e-15 ) );
        CHECK( dts[3] == doctest::Approx( dt_3 ).epsilon( 1e-15 ) );
        CHECK( dts[4] == doctest::Approx( dt_4 ).epsilon( 1e-15 ) );

        // and after two accepted attempts, the memory: sequence {0.5, 0.2}
        auto const dts_memory = drive( stab::watts_gustafsson<>(),
            {
                {0.5,  0.},
                { 0.2, 0.}
        },
            dt0 );
        double const fac_m    = std::min( std::sqrt( 5. ), std::sqrt( 0.5 ) * 5. * ( dt_1 / dt0 ) );
        CHECK( dts_memory[2] == doctest::Approx( dt_1 * std::min( 5., std::max( 0.1, 0.8 * fac_m ) ) ).epsilon( 1e-15 ) );
    }

    SUBCASE( "pirock_controller" )
    {
        // the controller works on RMS^2: an early rejection at E_D = 2
        CHECK( drive( stab::pirock_controller<>(), diffusion_only, dt0 ) == drive_pr107( diffusion_only, dt0 ) );

        // reaction and diffusion: memory when the diffusion dominates, early and final rejections
        std::vector<attempt> const coupled = {
            {0.5,  0.01},
            { 0.3, 0.02},
            { 0.9, 1.5 },
            { 0.4, 0.3 },
            { 0.1, 0.5 },
            { 2.0, 0.  },
            { 0.6, 0.01}
        };
        CHECK( drive( stab::pirock_controller<>(), coupled, dt0 ) == drive_pr107( coupled, dt0 ) );

        // a long sequence: damping updated every 100 attempts, ten repeated rejections at the same time
        std::vector<attempt> long_sequence;
        std::uint64_t state = 12345;
        auto next           = [&]() -> double
        {
            state = state * 6364136223846793005ULL + 1442695040888963407ULL;
            return static_cast<double>( state >> 11 ) / 9007199254740992.;
        };
        for ( std::size_t k = 0; k < 400; ++k )
        {
            if ( k % 97 == 50 )
            {
                for ( std::size_t j = 0; j < 12; ++j )
                {
                    long_sequence.push_back( { 0.5, 3. } ); // final rejections at the same time
                }
            }
            long_sequence.push_back( { 1.4 * next(), 0.2 * next() } );
        }
        CHECK( drive( stab::pirock_controller<>(), long_sequence, dt0 ) == drive_pr107( long_sequence, dt0 ) );
    }
}

TEST_CASE( "stabilized::controller_and_norm_of_method" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    namespace rock = ::ponio::runge_kutta::rock;
    using namespace stabilized_controllers_test;

    heat const h;
    auto eig = [rho = h.spectral_radius()]( auto&&... ) -> double
    {
        return rho;
    };
    double const t_end = 0.05;
    double const dt0   = 1e-4;

    SUBCASE( "defaults" )
    {
        // the default controllers and norms are the explicit ones
        auto const r2      = run_heat( h, rock::rock2<true>( eig ), h, t_end, dt0 );
        auto const r2_expl = run_heat( h,
            rock::rock2<true>( eig ).controller( stab::rock_standard<2>() ).norm( stab::scaled_rms_max() ),
            h,
            t_end,
            dt0 );
        CHECK( r2.dt == r2_expl.dt );
        CHECK( r2.error == r2_expl.error );

        auto const r4      = run_heat( h, rock::rock4<true>( eig ), h, t_end, dt0 );
        auto const r4_expl = run_heat( h,
            rock::rock4<true>( eig ).controller( stab::rock_standard<4>() ).norm( stab::scaled_rms_unp1() ),
            h,
            t_end,
            dt0 );
        CHECK( r4.dt == r4_expl.dt );
        CHECK( r4.error == r4_expl.error );
    }

    SUBCASE( "user controller" )
    {
        // constant factor 1.5, always accepted
        auto const r = run_heat( h, rock::rock2<true>( eig ).controller( constant_factor_controller() ), h, t_end, dt0 );
        REQUIRE( r.dt.size() > 3 );
        // the solver range gives the time step of the next attempt
        double dt = 1.5 * dt0;
        for ( std::size_t k = 0; k + 1 < r.dt.size(); ++k ) // the last step is shortened to reach t_end
        {
            CHECK( r.success[k] );
            CHECK( r.dt[k] == doctest::Approx( dt ).epsilon( 1e-15 ) );
            dt *= 1.5;
        }
    }

    SUBCASE( "other norms and controllers" )
    {
        // the max norm is greater than the RMS norm: no larger step, and a different sequence
        auto const r_rms = run_heat( h, rock::rock2<true>( eig ).abs_tol( 1e-6 ).rel_tol( 1e-6 ), h, t_end, dt0 );
        auto const r_max = run_heat( h, rock::rock2<true>( eig ).abs_tol( 1e-6 ).rel_tol( 1e-6 ).norm( stab::scaled_max_norm() ), h, t_end, dt0 );
        CHECK( r_max.dt.size() > r_rms.dt.size() );

        auto const r_wg = run_heat( h, rock::rock2<true>( eig ).controller( stab::watts_gustafsson<>() ), h, t_end, dt0 );
        CHECK( std::abs( r_wg.final_state - r_rms.final_state ).max() < 1e-3 );

        // the tolerances and the controller are kept by stages(s)
        auto const method = rock::rock2<true>( eig ).abs_tol( 1e-3 ).controller( constant_factor_controller() ).stages( 11 );
        CHECK( method.info().absolute_tolerance == 1e-3 );
        CHECK( method.dt_controller.factor == 1.5 );
    }
}

TEST_CASE( "stabilized::named_problem" )
{
    namespace stab = ::ponio::runge_kutta::stabilized;
    using namespace stabilized_controllers_test;

    auto fd = []( double, double u, double& du )
    {
        du = -u;
    };
    auto fr = []( double, double u, double& du )
    {
        du = -2. * u;
    };
    auto fa = []( double, double u, double& du )
    {
        du = -3. * u;
    };

    SUBCASE( "make_stabilized_problem" )
    {
        auto pb = stab::make_stabilized_problem( stab::advection( fa ), stab::diffusion( fd ) );
        static_assert( !decltype( pb )::has_reaction );
        static_assert( decltype( pb )::has_advection );
        static_assert( std::same_as<decltype( pb.reaction ), stab::zero_operator> );

        double du = 0.;
        pb.diffusion( 0., 1., du );
        CHECK( du == -1. );
        pb.advection( 0., 1., du );
        CHECK( du == -3. );

        auto pb_rda = stab::make_stabilized_problem( stab::reaction( fr ), stab::advection( fa ), stab::diffusion( fd ) );
        static_assert( decltype( pb_rda )::has_reaction && decltype( pb_rda )::has_advection );

        // each role at most once, a diffusion required, only tagged operators
        static_assert( can_make_stabilized_problem<decltype( stab::diffusion( fd ) ), decltype( stab::advection( fa ) )> );
        static_assert( !can_make_stabilized_problem<decltype( stab::diffusion( fd ) ), decltype( stab::diffusion( fd ) )> );
        static_assert(
            !can_make_stabilized_problem<decltype( stab::diffusion( fd ) ), decltype( stab::reaction( fr ) ), decltype( stab::reaction( fr ) )> );
        static_assert( !can_make_stabilized_problem<decltype( stab::advection( fa ) )> );
        static_assert( !can_make_stabilized_problem<decltype( stab::diffusion( fd ) ), decltype( fa )> );
    }

    SUBCASE( "zero_operator" )
    {
        static_assert( !std::invocable<stab::zero_operator, double, double&, double&> );
        static_assert( !std::invocable<stab::zero_operator const&, double, double const&, double&> );
        static_assert( stab::is_zero_v<stab::zero_operator const&> );
    }

    SUBCASE( "adapters" )
    {
        // callable alone
        auto v_single = stab::as_stabilized_problem( fd, stab::roles::single() );
        static_assert( !decltype( v_single )::has_reaction && !decltype( v_single )::has_advection );
        CHECK( &v_single.diffusion == &fd );

        // imex_problem
        auto pb_imex = ponio::make_imex_jacobian_problem( fd,
            fr,
            []( double, double )
            {
                return -2.;
            } );
        auto v_imex  = stab::as_stabilized_problem( pb_imex, stab::roles::imex() );
        static_assert( decltype( v_imex )::has_reaction && !decltype( v_imex )::has_advection );
        CHECK( &v_imex.diffusion == &pb_imex.explicit_part );
        CHECK( &v_imex.reaction == &pb_imex.implicit_part );

        // problem( fR, fD, fA ), order RDA
        auto pb_rda = ponio::make_problem( fr, fd, fa );
        auto v_rda  = stab::as_stabilized_problem( pb_rda, stab::roles::rda() );
        static_assert( decltype( v_rda )::has_reaction && decltype( v_rda )::has_advection );
        CHECK( &v_rda.reaction == &std::get<0>( pb_rda.system ) );
        CHECK( &v_rda.diffusion == &std::get<1>( pb_rda.system ) );
        CHECK( &v_rda.advection == &std::get<2>( pb_rda.system ) );

        // problem( fD, fA ), order DA of PR #107
        auto pb_da = ponio::make_problem( fd, fa );
        auto v_da  = stab::as_stabilized_problem( pb_da, stab::roles::da() );
        static_assert( !decltype( v_da )::has_reaction && decltype( v_da )::has_advection );
        CHECK( &v_da.diffusion == &std::get<0>( pb_da.system ) );
        CHECK( &v_da.advection == &std::get<1>( pb_da.system ) );

        // problem( f_fast, f_slow ), multirate of PR #109
        auto v_mr = stab::as_stabilized_problem( pb_da, stab::roles::multirate() );
        static_assert( !decltype( v_mr )::has_reaction && !decltype( v_mr )::has_advection );
        CHECK( &v_mr.diffusion.fast == &std::get<0>( pb_da.system ) );
        CHECK( &v_mr.diffusion.slow == &std::get<1>( pb_da.system ) );

        // a stabilized_problem is a view on itself, whatever the roles
        auto pb_named = stab::make_stabilized_problem( stab::diffusion( fd ), stab::reaction( fr ) );
        auto v_named  = stab::as_stabilized_problem( pb_named, stab::roles::rda() );
        static_assert( decltype( v_named )::has_reaction && !decltype( v_named )::has_advection );
        CHECK( &v_named.diffusion == &pb_named.diffusion );
        CHECK( &v_named.reaction == &pb_named.reaction );
    }

    SUBCASE( "solve a named problem" )
    {
        // a problem with zero_operator compiles, so the engine never calls them; same result as the callable alone
        heat const h;
        auto eig = [rho = h.spectral_radius()]( auto&&... ) -> double
        {
            return rho;
        };
        auto pb_named = stab::make_stabilized_problem( stab::diffusion( h ) );

        auto const r_callable = run_heat( h, ponio::runge_kutta::rock::rock2<true>( eig ), h, 0.05, 1e-4 );
        auto const r_named    = run_heat( pb_named, ponio::runge_kutta::rock::rock2<true>( eig ), h, 0.05, 1e-4 );
        CHECK( r_named.dt == r_callable.dt );
        CHECK( std::abs( r_named.final_state - r_callable.final_state ).max() == 0. );
    }
}

TEST_CASE( "stabilized::named_evaluation_counts" )
{
    using namespace stabilized_controllers_test;

    heat const h;
    std::size_t n_calls = 0;
    auto f              = [&]( double t, std::valarray<double> const& u, std::valarray<double>& du )
    {
        ++n_calls;
        h( t, u, du );
    };

    auto range = ponio::make_solver_range( f, ponio::runge_kutta::rock::rock2<true>(), h.initial_state(), { 0., 0.01 }, 1e-4 );
    auto it    = range.begin();
    while ( it->time < 0.01 )
    {
        n_calls = 0;
        ++it;
        auto const& info = it.info();
        CHECK( info.evals.diffusion == n_calls );
        CHECK( info.number_of_eval == n_calls );
        CHECK( info.evals.reaction == 0 );
        CHECK( info.evals.advection == 0 );
        CHECK( info.evals.total() == n_calls );
    }
}
