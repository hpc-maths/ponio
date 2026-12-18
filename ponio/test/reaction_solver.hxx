// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <doctest/doctest.h>

#ifdef PONIO_TESTS_WITH_EIGEN

#include <cmath>
#include <concepts>
#include <cstddef>
#include <thread>
#include <type_traits>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <ponio/eigen_linear_algebra.hpp>
#include <ponio/observer.hpp>
#include <ponio/problem.hpp>
#include <ponio/runge_kutta.hpp>
#include <ponio/solver.hpp>
#include <ponio/time_span.hpp>

#include "reference/reference_cases_eigen.hpp"

namespace reaction_solver_test
{
    namespace stab   = ::ponio::runge_kutta::stabilized;
    namespace pirock = ::ponio::runge_kutta::pirock;

    using vector_t = Eigen::VectorXd;
    using dense_t  = Eigen::MatrixXd;
    using sparse_t = Eigen::SparseMatrix<double>;

    /**
     * @brief linear reaction \f$F_R(u) = Au\f$, with its Jacobian \f$A\f$
     */
    template <typename state_t, typename matrix_t>
    struct linear_reaction
    {
        matrix_t A;

        void
        operator()( double, state_t const& u, state_t& du ) const
        {
            du = A * u;
        }

        matrix_t
        df( double, state_t const& ) const
        {
            return A;
        }
    };

    /**
     * @brief cubic reaction \f$F_R(u)_i = -k u_i^3\f$, with its diagonal Jacobian \f$-3k\,\mathrm{diag}(u_i^2)\f$
     */
    template <typename matrix_t>
    struct cubic_reaction
    {
        double k;

        void
        operator()( double, vector_t const& u, vector_t& du ) const
        {
            du = -k * u.array().cube().matrix();
        }

        matrix_t
        df( double, vector_t const& u ) const
        {
            vector_t const diagonal = -3. * k * u.array().square().matrix();
            if constexpr ( std::same_as<matrix_t, sparse_t> )
            {
                sparse_t J( u.size(), u.size() );
                J.reserve( Eigen::VectorXi::Constant( u.size(), 1 ) );
                for ( Eigen::Index i = 0; i < u.size(); ++i )
                {
                    J.insert( i, i ) = diagonal[i];
                }
                J.makeCompressed();
                return J;
            }
            else
            {
                return dense_t( diagonal.asDiagonal() );
            }
        }
    };

    // A, not symmetric, with a negative spectrum
    inline dense_t
    matrix_A()
    {
        dense_t A( 3, 3 );
        A << -20., 10., 0., 5., -30., 10., 0., 10., -40.;
        return A;
    }

    inline vector_t
    vector_3( double x0, double x1, double x2 )
    {
        vector_t v( 3 );
        v << x0, x1, x2;
        return v;
    }

    inline double
    relative_distance( vector_t const& u, vector_t const& v )
    {
        return ( u - v ).lpNorm<Eigen::Infinity>() / v.lpNorm<Eigen::Infinity>();
    }

    inline bool
    same_bits( vector_t const& u, vector_t const& v )
    {
        return u.size() == v.size() && ( u.array() == v.array() ).all();
    }

    /**
     * @brief constant spectral radius estimator
     */
    inline auto
    constant_estimator( double rho )
    {
        return [rho]( auto&&, double, auto&, double, auto& ) -> double
        {
            return rho;
        };
    }

    /**
     * @brief solves the two stages of a step with a reaction solver, and returns \f$F_R^{-1}x\f$ and \f$F_R^{-2}x\f$
     */
    template <typename solver_t, typename reaction_t, typename state_t>
    std::pair<state_t, state_t>
    filters_after_stages( solver_t& rs, reaction_t& f_R, double a, state_t const& K, state_t x, state_t work )
    {
        state_t u     = work;
        state_t f_R_u = work;
        state_t tmp   = work;
        state_t out   = work;

        std::size_t n_eval = 0;

        rs.template solve<1>( f_R, a, 0., K, u, f_R_u, n_eval );
        state_t const f1 = rs.template filter<1>( x, tmp, out );

        // the stage 2 does not change the Jacobian of the filter
        state_t const rhs_2 = K + 0.5 * u;
        rs.template solve<2>( f_R, a, 0.3, rhs_2, u, f_R_u, n_eval );
        state_t const f2 = rs.template filter<2>( x, tmp, out );

        return { f1, f2 };
    }

} // namespace reaction_solver_test

TEST_CASE( "reaction_solver::kind" )
{
    using namespace reaction_solver_test;

    using scalar_reaction_t = linear_reaction<double, double>;
    using dense_reaction_t  = linear_reaction<vector_t, dense_t>;
    using sparse_reaction_t = linear_reaction<vector_t, sparse_t>;

    static_assert( std::same_as<stab::reaction_solver_t<scalar_reaction_t, stab::shampine_trick_on, double, double>,
        stab::newton_reaction_solver<stab::newton_kind::full, double, double, double, true>> );
    static_assert( std::same_as<stab::reaction_solver_t<dense_reaction_t, stab::no_shampine_trick, double, vector_t>,
        stab::newton_reaction_solver<stab::newton_kind::full, dense_t, double, vector_t, false>> );
    static_assert(
        std::same_as<stab::reaction_solver_t<sparse_reaction_t, ::ponio::shampine_trick::shampine_trick<vector_t>, double, vector_t>,
            stab::newton_reaction_solver<stab::newton_kind::frozen, sparse_t, double, vector_t, true>> );
    static_assert(
        std::same_as<stab::reaction_solver_t<stab::zero_operator, stab::shampine_trick_on, double, vector_t>, stab::no_reaction_solver> );

    static_assert(
        stab::reaction_solver<stab::reaction_solver_t<scalar_reaction_t, stab::shampine_trick_on, double, double>, scalar_reaction_t, double, double> );
    static_assert(
        stab::reaction_solver<stab::reaction_solver_t<dense_reaction_t, stab::shampine_trick_on, double, vector_t>, dense_reaction_t, double, vector_t> );
    static_assert(
        stab::reaction_solver<stab::reaction_solver_t<sparse_reaction_t, stab::shampine_trick_on, double, vector_t>, sparse_reaction_t, double, vector_t> );
}

TEST_CASE( "reaction_solver::filter" )
{
    // F_R(u) = A u: filter<1>( x ) = (I - a A)^{-1} x and filter<2>( x ) = (I - a A)^{-2} x, against a direct inversion
    using namespace reaction_solver_test;

    double const a = 0.05;

    SUBCASE( "scalar" )
    {
        linear_reaction<double, double> f_R{ -7. };
        double const K = 0.8;
        double const x = -1.5;

        using solver_t = stab::reaction_solver_t<decltype( f_R ), stab::shampine_trick_on, double, double>;
        solver_t rs;

        auto const [f1, f2] = filters_after_stages( rs, f_R, a, K, x, 0. );

        double const m = 1. - a * f_R.A;
        CHECK( std::abs( f1 - x / m ) <= 1e-12 * std::abs( x / m ) );
        CHECK( std::abs( f2 - x / m / m ) <= 1e-12 * std::abs( x / m / m ) );
    }

    vector_t const K = vector_3( 0.8, -0.3, 1.2 );
    vector_t const x = vector_3( -1.5, 2., 0.25 );

    dense_t const m_inverse   = ( dense_t::Identity( 3, 3 ) - a * matrix_A() ).inverse();
    vector_t const expected_1 = m_inverse * x;
    vector_t const expected_2 = m_inverse * ( m_inverse * x );

    SUBCASE( "Eigen dense" )
    {
        linear_reaction<vector_t, dense_t> f_R{ matrix_A() };

        using solver_t = stab::reaction_solver_t<decltype( f_R ), stab::shampine_trick_on, double, vector_t>;
        solver_t rs;

        auto const [f1, f2] = filters_after_stages( rs, f_R, a, K, x, vector_t( K ) );

        CHECK( relative_distance( f1, expected_1 ) <= 1e-12 );
        CHECK( relative_distance( f2, expected_2 ) <= 1e-12 );
    }

    SUBCASE( "Eigen sparse" )
    {
        sparse_t A = matrix_A().sparseView();
        A.makeCompressed();
        linear_reaction<vector_t, sparse_t> f_R{ A };

        using solver_t = stab::reaction_solver_t<decltype( f_R ), ::ponio::shampine_trick::shampine_trick<vector_t>, double, vector_t>;
        solver_t rs;

        auto const [f1, f2] = filters_after_stages( rs, f_R, a, K, x, vector_t( K ) );

        CHECK( relative_distance( f1, expected_1 ) <= 1e-12 );
        CHECK( relative_distance( f2, expected_2 ) <= 1e-12 );
    }

    SUBCASE( "without Shampine's trick, the filter is the identity" )
    {
        linear_reaction<vector_t, dense_t> f_R{ matrix_A() };

        using solver_t = stab::reaction_solver_t<decltype( f_R ), stab::no_shampine_trick, double, vector_t>;
        solver_t rs;

        auto const [f1, f2] = filters_after_stages( rs, f_R, a, K, x, vector_t( K ) );

        CHECK( same_bits( f1, x ) );
        CHECK( same_bits( f2, x ) );
    }
}

TEST_CASE( "reaction_solver::shampine_jacobian_at_K" )
{
    // F_R(u) = -k u^3 with a k = 10: from K, the simplified Newton iteration needs more than five corrections, so that it
    // refreshes its factorization; the filter still solves with I - a J_R( K )
    using namespace reaction_solver_test;

    double const a = 0.1;
    double const k = 100.;

    vector_t const K = vector_3( 1., 0.8, 1.2 );
    vector_t const x = vector_3( -1.5, 2., 0.25 );

    // (I - a J_R( K ))^{-1} x, with J_R( K ) = -3k diag( K_i^2 )
    vector_t const m_K        = ( 1. + 3. * a * k * K.array().square() ).matrix();
    vector_t const expected_1 = ( x.array() / m_K.array() ).matrix();
    vector_t const expected_2 = ( expected_1.array() / m_K.array() ).matrix();

    SUBCASE( "Eigen sparse, simplified Newton" )
    {
        cubic_reaction<sparse_t> f_R{ k };

        using solver_t = stab::reaction_solver_t<decltype( f_R ), stab::shampine_trick_on, double, vector_t>;
        static_assert( std::same_as<solver_t, stab::newton_reaction_solver<stab::newton_kind::frozen, sparse_t, double, vector_t, true>> );
        solver_t rs;

        vector_t u     = K;
        vector_t f_R_u = K;
        vector_t tmp   = K;
        vector_t out   = K;
        vector_t x_    = x;

        std::size_t n_eval = 0;
        rs.template solve<1>( f_R, a, 0., K, u, f_R_u, n_eval );

        INFO( "refreshed factorizations of the stage 1: ", rs.n_refresh );
        REQUIRE( rs.n_refresh > 0 );
        // u solves u + a k u^3 = K
        CHECK( ( u.array() + a * k * u.array().cube() - K.array() ).abs().maxCoeff() <= 1e-9 );

        CHECK( relative_distance( vector_t( rs.template filter<1>( x_, tmp, out ) ), expected_1 ) <= 1e-12 );
        CHECK( relative_distance( vector_t( rs.template filter<2>( x_, tmp, out ) ), expected_2 ) <= 1e-12 );
    }

    SUBCASE( "Eigen dense, Newton" )
    {
        cubic_reaction<dense_t> f_R{ k };

        using solver_t = stab::reaction_solver_t<decltype( f_R ), stab::shampine_trick_on, double, vector_t>;
        solver_t rs;

        auto const [f1, f2] = filters_after_stages( rs, f_R, a, K, x, vector_t( K ) );

        CHECK( relative_distance( f1, expected_1 ) <= 1e-12 );
        CHECK( relative_distance( f2, expected_2 ) <= 1e-12 );
    }
}

namespace reaction_solver_test
{
    using nagumo = ::ponio_reference::cases::nagumo_rd;
    using bruss  = ::ponio_reference::cases::bruss_rda;

    /**
     * @brief Nagumo, PIROCK RD, with the Jacobian of the reaction as a sparse or a dense matrix
     */
    template <typename matrix_t>
    auto
    nagumo_problem()
    {
        return ::ponio::make_imex_jacobian_problem(
            []( double, vector_t const& u, vector_t& du )
            {
                nagumo::diffusion( u, du );
            },
            []( double, vector_t const& u, vector_t& du )
            {
                nagumo::reaction( u, du );
            },
            []( double, vector_t const& u ) -> matrix_t
            {
                return matrix_t( nagumo::reaction_jacobian( u ) );
            } );
    }

    /**
     * @brief Brusselator without advection, PIROCK RD: same size as nagumo_rd, another sparsity pattern of \f$J_R\f$
     */
    inline auto
    bruss_problem()
    {
        return ::ponio::make_imex_jacobian_problem(
            []( double, vector_t const& u, vector_t& du )
            {
                bruss::diffusion( u, du );
            },
            []( double, vector_t const& u, vector_t& du )
            {
                bruss::reaction( u, du );
            },
            []( double, vector_t const& u ) -> sparse_t
            {
                return bruss::reaction_jacobian( u );
            } );
    }

    /**
     * @brief embedded PIROCK RD with Shampine's trick, tolerance 1e-5
     */
    template <std::size_t ell, typename case_t>
    auto
    embedded_pirock()
    {
        auto method = pirock::pirock<ell, true>( pirock::beta_0<double>(),
            constant_estimator( case_t::spectral_radius() ),
            ::ponio::shampine_trick::shampine_trick<vector_t>() );
        method.abs_tol( 1e-5 ).rel_tol( 1e-5 );
        return method;
    }

    inline vector_t
    solve_nagumo( auto&& method, double dt )
    {
        auto pb = nagumo_problem<sparse_t>();
        return ::ponio::solve( pb,
            method,
            nagumo::initial_state(),
            ::ponio::time_span<double>{ nagumo::t0, nagumo::t_end },
            dt,
            ::ponio::observer::null_observer() );
    }

    inline vector_t
    solve_bruss( auto&& method, double dt )
    {
        auto pb = bruss_problem();
        return ::ponio::solve( pb,
            method,
            bruss::initial_state(),
            ::ponio::time_span<double>{ bruss::t0, bruss::t_end },
            dt,
            ::ponio::observer::null_observer() );
    }
} // namespace reaction_solver_test

TEST_CASE( "reaction_solver::reentrance" )
{
    // two PIROCK RD with Eigen sparse Jacobians of different patterns, in two threads, give the results of a sequential run
    using namespace reaction_solver_test;

    vector_t const u_nagumo = solve_nagumo( embedded_pirock<1, nagumo>(), 1e-3 );
    vector_t const u_bruss  = solve_bruss( embedded_pirock<2, bruss>(), 1e-3 );

    // for each round, two threads
    for ( int round = 0; round < 3; ++round )
    {
        vector_t u_nagumo_thread;
        vector_t u_bruss_thread;

        std::thread nagumo_thread(
            [&]()
            {
                u_nagumo_thread = solve_nagumo( embedded_pirock<1, nagumo>(), 1e-3 );
            } );
        std::thread bruss_thread(
            [&]()
            {
                u_bruss_thread = solve_bruss( embedded_pirock<2, bruss>(), 1e-3 );
            } );
        nagumo_thread.join();
        bruss_thread.join();

        CHECK( same_bits( u_nagumo_thread, u_nagumo ) );
        CHECK( same_bits( u_bruss_thread, u_bruss ) );
    }

    // one method, two problems of different patterns one after the other: the solver of the method analyzes each pattern
    auto method                   = pirock::pirock<1>( pirock::beta_0<double>(),
        constant_estimator( nagumo::spectral_radius() ),
        ::ponio::shampine_trick::shampine_trick<vector_t>() );
    vector_t const u_nagumo_fixed = solve_nagumo( method, 0.01 );
    vector_t const u_bruss_fixed  = solve_bruss( method, 0.01 );
    CHECK( same_bits( solve_nagumo( method, 0.01 ), u_nagumo_fixed ) );
    CHECK( same_bits( solve_bruss( method, 0.01 ), u_bruss_fixed ) );
}

TEST_CASE( "reaction_solver::factorization_per_method" )
{
    // the reaction solver lives in the method: the pattern of I - a J_R is analyzed by its first step only
    using namespace reaction_solver_test;

    auto method = pirock::pirock<1>( pirock::beta_0<double>(),
        constant_estimator( nagumo::spectral_radius() ),
        ::ponio::shampine_trick::shampine_trick<vector_t>() );
    auto pb     = nagumo_problem<sparse_t>();
    auto spb    = stab::as_stabilized_problem( pb, stab::roles::imex() );

    using solver_t = stab::reaction_solver_t<decltype( spb.reaction ), ::ponio::shampine_trick::shampine_trick<vector_t>, double, vector_t>;
    static_assert( std::same_as<solver_t, stab::newton_reaction_solver<stab::newton_kind::frozen, sparse_t, double, vector_t, true>> );

    std::array<vector_t, decltype( method )::N_storage> U;
    U.fill( vector_t( nagumo::N ) );
    double tn                 = nagumo::t0;
    double dt                 = 0.01;
    vector_t un               = nagumo::initial_state();
    vector_t unp1             = un;
    std::size_t const n_steps = 5;

    // for n=0, ..., n_steps-1
    for ( std::size_t n = 0; n < n_steps; ++n )
    {
        method( pb, tn, un, U, dt, unp1 );
        std::swap( un, unp1 );
    }

    auto& rs = method.finish.reaction_solvers.get<solver_t>();
    CHECK( rs.M_K.number_of_analyses() == 1 );
    CHECK( rs.M_K.number_of_factorizations() == n_steps );

    // a copy of the method starts without reaction solver
    auto copy = method;
    CHECK( copy.finish.reaction_solvers.get<solver_t>().M_K.number_of_factorizations() == 0 );
}

TEST_CASE( "reaction_solver::backends" )
{
    // the Jacobian path of PIROCK RD with Shampine's trick, on a scalar, an Eigen dense and an Eigen sparse Jacobian
    using namespace reaction_solver_test;

    double const d  = 50.;
    double const k  = 50.;
    double const u0 = 0.3;
    double const dt = 0.01;

    ::ponio::time_span<double> const t_span = { 0., 0.2 };

    // F_D( u ) = -d u, F_R( u ) = k u^2 ( 1 - u )
    auto f_D_scalar = [d]( double, double u, double& du )
    {
        du = -d * u;
    };
    auto f_R_scalar = [k]( double, double u, double& du )
    {
        du = k * u * u * ( 1. - u );
    };
    auto df_R_scalar = [k]( double, double u ) -> double
    {
        return k * ( 2. * u - 3. * u * u );
    };

    auto f_D_vector = [d]( double, vector_t const& u, vector_t& du )
    {
        du = -d * u;
    };
    auto f_R_vector = [k]( double, vector_t const& u, vector_t& du )
    {
        du = k * ( u.array().square() * ( 1. - u.array() ) ).matrix();
    };
    auto df_R_dense = [k]( double, vector_t const& u ) -> dense_t
    {
        dense_t J( 1, 1 );
        J( 0, 0 ) = k * ( 2. * u[0] - 3. * u[0] * u[0] );
        return J;
    };
    auto df_R_sparse = [k]( double, vector_t const& u ) -> sparse_t
    {
        sparse_t J( 1, 1 );
        J.insert( 0, 0 ) = k * ( 2. * u[0] - 3. * u[0] * u[0] );
        J.makeCompressed();
        return J;
    };

    auto scalar_pb = ::ponio::make_imex_jacobian_problem( f_D_scalar, f_R_scalar, df_R_scalar );
    auto dense_pb  = ::ponio::make_imex_jacobian_problem( f_D_vector, f_R_vector, df_R_dense );
    auto sparse_pb = ::ponio::make_imex_jacobian_problem( f_D_vector, f_R_vector, df_R_sparse );

    vector_t const u0_vector = vector_t::Constant( 1, u0 );

    auto check_backends = [&]( auto make_method )
    {
        double const u_scalar   = ::ponio::solve( scalar_pb, make_method(), u0, t_span, dt, ::ponio::observer::null_observer() );
        vector_t const u_dense  = ::ponio::solve( dense_pb, make_method(), u0_vector, t_span, dt, ::ponio::observer::null_observer() );
        vector_t const u_sparse = ::ponio::solve( sparse_pb, make_method(), u0_vector, t_span, dt, ::ponio::observer::null_observer() );

        // Newton's method (scalar, dense) and the simplified Newton iteration (sparse) agree to their tolerance, 1e-10
        INFO( "scalar ", u_scalar, ", dense ", u_dense[0], ", sparse ", u_sparse[0] );
        CHECK( std::isfinite( u_scalar ) );
        CHECK( u_dense[0] == doctest::Approx( u_scalar ).epsilon( 1e-12 ) );
        CHECK( u_sparse[0] == doctest::Approx( u_scalar ).epsilon( 1e-9 ) );
    };

    auto eig = constant_estimator( d );

    SUBCASE( "l = 1, Shampine's trick" )
    {
        check_backends(
            [&]()
            {
                return pirock::pirock<1>( pirock::beta_0<double>(), eig, stab::shampine_trick_on() );
            } );
    }

    SUBCASE( "l = 2, Shampine's trick" )
    {
        check_backends(
            [&]()
            {
                return pirock::pirock<2>( pirock::alpha_fixed<double>( 1. ), eig, stab::shampine_trick_on() );
            } );
    }

    SUBCASE( "l = 1, without Shampine's trick" )
    {
        check_backends(
            [&]()
            {
                return pirock::pirock<1>( eig );
            } );
    }

    SUBCASE( "Nagumo, dense and sparse Jacobians" )
    {
        auto dense_nagumo  = nagumo_problem<dense_t>();
        auto sparse_nagumo = nagumo_problem<sparse_t>();

        auto method = pirock::pirock<2>( pirock::alpha_fixed<double>( 1. ),
            constant_estimator( nagumo::spectral_radius() ),
            ::ponio::shampine_trick::shampine_trick<vector_t>() );

        ::ponio::time_span<double> const nagumo_span = { nagumo::t0, nagumo::t_end };

        vector_t const u_dense  = ::ponio::solve( dense_nagumo,
            method,
            nagumo::initial_state(),
            nagumo_span,
            0.01,
            ::ponio::observer::null_observer() );
        vector_t const u_sparse = ::ponio::solve( sparse_nagumo,
            method,
            nagumo::initial_state(),
            nagumo_span,
            0.01,
            ::ponio::observer::null_observer() );

        CHECK( relative_distance( u_dense, u_sparse ) <= 1e-9 );
    }
}

#endif
