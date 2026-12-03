// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Generator of the reference data of PIROCK as rewritten by PR #107: variants RD, DA and RDA.
// Build it against the `ponio/include` of PR #107 (see README.md). It only calls the public factories of the PR.
//
// The Eigen sparse backend of PR #107 (`linear_algebra<Eigen::SparseMatrix<double>>`) keeps its SparseLU solver and the
// "pattern analyzed" flag in static storage: two problems with different sparsity patterns cannot run in the same process.
// This generator therefore runs one case per process.
//
// `ponio::shampine_trick::shampine_trick<Eigen::VectorXd>` of PR #107 holds an `Eigen::SparseLU`, which is neither copyable nor
// movable: no PIROCK built with it can be returned by a factory nor copied by `ponio::make_method`. On the matrix path, PIROCK
// calls `initialize()` (which selects the factorization left by the reaction stages), `apply<l>` and `finalize()`. The
// generator passes `external_factorization_shampine` below instead, which does exactly what `shampine_trick<Eigen::VectorXd>`
// does after `initialize()`, through the public `linear_algebra<Eigen::SparseMatrix<double>>::solve_factorized`.

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include <ponio/eigen_linear_algebra.hpp>
#include <ponio/method.hpp>
#include <ponio/problem.hpp>
#include <ponio/runge_kutta/pirock.hpp>

#include "reference_cases.hpp"
#include "reference_cases_eigen.hpp"
#include "reference_driver.hpp"

namespace
{
    using namespace ponio_reference;
    namespace pirock = ::ponio::runge_kutta::pirock;

    using metadata_t = std::vector<std::pair<std::string, std::string>>;

    /**
     * @brief copyable Shampine's trick caller: applies \f$(I - \gamma\Delta t J_R)^{-\ell}\f$ with the factorization left by the
     * reaction stages, as `shampine_trick<Eigen::VectorXd>::apply` does after `initialize()`
     */
    struct external_factorization_shampine
    {
        void
        initialize()
        {
        }

        template <std::size_t l, typename state_t>
        void
        apply( state_t const& rhs, state_t& u_tmp, state_t& result )
        {
            using sparse_algebra = ::ponio::linear_algebra::linear_algebra<Eigen::SparseMatrix<double>>;
            static_assert( l == 1 || l == 2 );

            if constexpr ( l == 1 )
            {
                // result = ( I - \gamma \Delta t J_R )^{-1} rhs
                result = sparse_algebra::solve_factorized( rhs );
            }
            else // l == 2
            {
                // u_tmp  = ( I - \gamma \Delta t J_R )^{-1} rhs
                // result = ( I - \gamma \Delta t J_R )^{-1} u_tmp
                u_tmp  = sparse_algebra::solve_factorized( rhs );
                result = sparse_algebra::solve_factorized( u_tmp );
            }
        }

        void
        finalize()
        {
        }
    };

    std::string const n_stages_rd_da = "info().number_of_stages = s + l + 3";
    std::string const n_stages_rda   = "info().number_of_stages = s + l + 5";
    std::string const newton         = "two SDIRK reaction stages solved by nonlinear_solver::pirock_newton (simplified Newton, tolerance "
                                       "1e-10 on the mean absolute correction, Jacobian refreshed from the 6th correction) with "
                                       "linear_algebra<Eigen::SparseMatrix<double>> (SparseLU)";
    std::string const shampine       = "external_factorization_shampine of gen_pr107.cpp: (I - gamma dt J_R)^(-l) applied with the "
                                       "factorization left by the reaction stages, as shampine_trick<Eigen::VectorXd> does after "
                                       "initialize() (that class is not copyable)";

    /**
     * @brief constant spectral radius estimator of a case
     */
    template <typename case_t>
    auto
    eig()
    {
        return []( auto&&, double, auto&, double, auto& ) -> double
        {
            return case_t::spectral_radius();
        };
    }

    template <typename case_t>
    std::string
    eig_text()
    {
        return "eig = []( auto&&, double, auto&, double, auto& ) { return spectral_radius; } with spectral_radius = "
             + ::ponio_reference::detail::format_number( case_t::spectral_radius() );
    }

    /**
     * @brief builds a run
     *
     * @param build_problem builds the ponio problem from the evaluation counters
     * @param make          builds the algorithm from the absolute and relative tolerances
     */
    template <typename case_t, typename build_problem_t, typename make_t>
    reference_run
    make_run( std::string case_id,
        std::string method_id,
        std::string factory,
        bool adaptive,
        double dt0,
        double tol,
        bool has_reaction,
        metadata_t metadata,
        build_problem_t build_problem,
        make_t make )
    {
        metadata.insert( metadata.begin(), { "spectral_radius", eig_text<case_t>() } );

        return { std::move( case_id ),
            std::move( method_id ),
            std::move( factory ),
            2,
            adaptive,
            dt0,
            tol,
            tol,
            has_reaction,
            std::move( metadata ),
            [build_problem, make]( double dt, double atol, double rtol ) -> run_result
            {
                eval_counters counters;
                auto pb         = build_problem( counters );
                auto const algo = make( atol, rtol );

                return run_method( algo, pb, case_t::initial_state(), case_t::t0, case_t::t_end, dt, counters );
            } };
    }

    // --- nagumo_rd: PIROCK RD -------------------------------------------------------------------------------------------

    auto
    nagumo_problem( eval_counters& counters )
    {
        using c = cases::nagumo_rd;
        return ::ponio::make_imex_jacobian_problem(
            [&counters]( double, c::state_t const& u, c::state_t& du )
            {
                ++counters.D;
                c::diffusion( u, du );
            },
            [&counters]( double, c::state_t const& u, c::state_t& du )
            {
                ++counters.R;
                c::reaction( u, du );
            },
            [&counters]( double, c::state_t const& u ) -> c::matrix_t
            {
                ++counters.jac_R;
                return c::reaction_jacobian( u );
            } );
    }

    std::vector<reference_run>
    nagumo_runs()
    {
        using c = cases::nagumo_rd;

        double const dt  = 0.01;
        double const dt0 = 1e-3;
        double const tol = 1e-5;

        std::string const err_fixed = "info().error, unused by a fixed step method";
        std::string const err_rd    = "info().error = max(err_D, err_R), mean of squares (RMS^2) of the estimates weighted by atol + rtol "
                                      "max(|u^n|,|u^n+1|); err_D alone when the attempt is rejected before the reaction stages";

        auto meta = []( std::string const& l, std::string const& ab, std::string const& err, bool with_shampine ) -> metadata_t
        {
            metadata_t m = {
                {"l",                l             },
                { "alpha_beta",      ab            },
                { "n_stages",        n_stages_rd_da},
                { "err",             err           },
                { "reaction_solver", newton        }
            };
            if ( with_shampine )
            {
                m.emplace_back( "shampine_trick", shampine );
            }
            return m;
        };

        std::string const b0 = "beta_0: alpha = 1/(2 P'_{s-2+l}(0)), beta = 0";
        std::string const a1 = "alpha_fixed(1): alpha = 1, beta = 1 - 2 P'_{s-2+l}(0)";

        std::vector<reference_run> r;

        r.push_back( make_run<c>( "nagumo_rd",
            "pirock",
            "pirock<1>( eig )",
            false,
            dt,
            0.,
            true,
            meta( "1", b0, err_fixed, false ),
            nagumo_problem,
            []( double, double )
            {
                return pirock::pirock<1>( eig<c>() );
            } ) );
        r.push_back( make_run<c>( "nagumo_rd",
            "pirock_a1",
            "pirock_a1( eig )",
            false,
            dt,
            0.,
            true,
            meta( "2", a1, err_fixed, false ),
            nagumo_problem,
            []( double, double )
            {
                return pirock::pirock_a1( eig<c>() );
            } ) );
        r.push_back( make_run<c>( "nagumo_rd",
            "pirock_b0",
            "pirock_b0( eig )",
            false,
            dt,
            0.,
            true,
            meta( "1", b0, err_fixed, false ),
            nagumo_problem,
            []( double, double )
            {
                return pirock::pirock_b0( eig<c>() );
            } ) );
        r.push_back( make_run<c>( "nagumo_rd",
            "pirock_b0_shampine",
            "pirock<1, false>( beta_0<double>(), eig, external_factorization_shampine() )",
            false,
            dt,
            0.,
            true,
            meta( "1", b0, err_fixed, true ),
            nagumo_problem,
            []( double, double )
            {
                return pirock::pirock<1, false>( pirock::beta_0<double>(), eig<c>(), external_factorization_shampine() );
            } ) );
        r.push_back( make_run<c>( "nagumo_rd",
            "pirock_a1_shampine",
            "pirock<2, false>( alpha_fixed<double>( 1. ), eig, external_factorization_shampine() )",
            false,
            dt,
            0.,
            true,
            meta( "2", a1, err_fixed, true ),
            nagumo_problem,
            []( double, double )
            {
                return pirock::pirock<2, false>( pirock::alpha_fixed<double>( 1. ), eig<c>(), external_factorization_shampine() );
            } ) );
        r.push_back( make_run<c>( "nagumo_rd",
            "pirock_b0_embedded",
            "pirock<1, true>( beta_0<double>(), eig, external_factorization_shampine() ).abs_tol( abs_tol ).rel_tol( rel_tol )",
            true,
            dt0,
            tol,
            true,
            meta( "1", b0, err_rd, true ),
            nagumo_problem,
            []( double atol, double rtol )
            {
                return pirock::pirock<1, true>( pirock::beta_0<double>(), eig<c>(), external_factorization_shampine() )
                    .abs_tol( atol )
                    .rel_tol( rtol );
            } ) );
        r.push_back( make_run<c>( "nagumo_rd",
            "pirock_a1_embedded",
            "pirock<2, true>( alpha_fixed<double>( 1. ), eig, external_factorization_shampine() ).abs_tol( abs_tol ).rel_tol( rel_tol )",
            true,
            dt0,
            tol,
            true,
            meta( "2", a1, err_rd, true ),
            nagumo_problem,
            []( double atol, double rtol )
            {
                return pirock::pirock<2, true>( pirock::alpha_fixed<double>( 1. ), eig<c>(), external_factorization_shampine() )
                    .abs_tol( atol )
                    .rel_tol( rtol );
            } ) );

        return r;
    }

    // --- advdiff_da: PIROCK DA ------------------------------------------------------------------------------------------

    auto
    advdiff_problem( eval_counters& counters )
    {
        using c = cases::advdiff_da;
        return ::ponio::make_problem(
            [&counters]( double, c::state_t const& u, c::state_t& du )
            {
                ++counters.D;
                c::diffusion( u, du );
            },
            [&counters]( double, c::state_t const& u, c::state_t& du )
            {
                ++counters.A;
                c::advection( u, du );
            } );
    }

    std::vector<reference_run>
    advdiff_runs()
    {
        using c = cases::advdiff_da;

        double const dt  = 0.01;
        double const dt0 = 1e-3;
        double const tol = 1e-5;

        std::string const err_fixed = "info().error, unused by a fixed step method";
        std::string const err_da    = "info().error = max(err_D, err_A^(2/3)), err_D and err_A mean of squares (RMS^2) of the estimates "
                                      "weighted by atol + rtol max(|u^n|,|u^n+1|); err_D alone when the attempt is rejected before the "
                                      "advection stages";

        auto meta = []( std::string const& l, std::string const& ab, std::string const& err ) -> metadata_t
        {
            return metadata_t{
                {"l",           l             },
                { "alpha_beta", ab            },
                { "n_stages",   n_stages_rd_da},
                { "err",        err           }
            };
        };

        std::string const b0 = "beta_0: alpha = 1/(2 P'_{s-2+l}(0)), beta = 0";
        std::string const a1 = "alpha_fixed(1): alpha = 1, beta = 1 - 2 P'_{s-2+l}(0)";

        std::vector<reference_run> r;

        r.push_back( make_run<c>( "advdiff_da",
            "pirock_DA",
            "pirock_DA<1>( eig )",
            false,
            dt,
            0.,
            false,
            meta( "1", b0, err_fixed ),
            advdiff_problem,
            []( double, double )
            {
                return pirock::pirock_DA<1>( eig<c>() );
            } ) );
        r.push_back( make_run<c>( "advdiff_da",
            "pirock_DA_a1",
            "pirock_DA_a1( eig )",
            false,
            dt,
            0.,
            false,
            meta( "2", a1, err_fixed ),
            advdiff_problem,
            []( double, double )
            {
                return pirock::pirock_DA_a1( eig<c>() );
            } ) );
        r.push_back( make_run<c>( "advdiff_da",
            "pirock_DA_b0",
            "pirock_DA_b0( eig )",
            false,
            dt,
            0.,
            false,
            meta( "1", b0, err_fixed ),
            advdiff_problem,
            []( double, double )
            {
                return pirock::pirock_DA_b0( eig<c>() );
            } ) );
        r.push_back( make_run<c>( "advdiff_da",
            "pirock_DA_b0_embedded",
            "pirock_DA<1, true>( beta_0<double>(), eig ).abs_tol( abs_tol ).rel_tol( rel_tol )",
            true,
            dt0,
            tol,
            false,
            meta( "1", b0, err_da ),
            advdiff_problem,
            []( double atol, double rtol )
            {
                return pirock::pirock_DA<1, true>( pirock::beta_0<double>(), eig<c>() ).abs_tol( atol ).rel_tol( rtol );
            } ) );
        r.push_back( make_run<c>( "advdiff_da",
            "pirock_DA_a1_embedded",
            "pirock_DA<2, true>( alpha_fixed<double>( 1. ), eig ).abs_tol( abs_tol ).rel_tol( rel_tol )",
            true,
            dt0,
            tol,
            false,
            meta( "2", a1, err_da ),
            advdiff_problem,
            []( double atol, double rtol )
            {
                return pirock::pirock_DA<2, true>( pirock::alpha_fixed<double>( 1. ), eig<c>() ).abs_tol( atol ).rel_tol( rtol );
            } ) );

        return r;
    }

    // --- bruss_rda: PIROCK RDA ------------------------------------------------------------------------------------------

    auto
    bruss_problem( eval_counters& counters )
    {
        using c = cases::bruss_rda;
        // PR #107 expects the reaction first, then the diffusion, then the advection
        return ::ponio::make_problem(
            ::ponio::make_implicit_problem(
                [&counters]( double, c::state_t const& u, c::state_t& du )
                {
                    ++counters.R;
                    c::reaction( u, du );
                },
                [&counters]( double, c::state_t const& u ) -> c::matrix_t
                {
                    ++counters.jac_R;
                    return c::reaction_jacobian( u );
                } ),
            [&counters]( double, c::state_t const& u, c::state_t& du )
            {
                ++counters.D;
                c::diffusion( u, du );
            },
            [&counters]( double, c::state_t const& u, c::state_t& du )
            {
                ++counters.A;
                c::advection( u, du );
            } );
    }

    std::vector<reference_run>
    bruss_runs()
    {
        using c = cases::bruss_rda;

        double const dt  = 0.02;
        double const dt0 = 1e-3;
        double const tol = 1e-5;

        std::string const err_fixed = "info().error, unused by a fixed step method";
        std::string const err_rda   = "info().error = max(err_D, err_A^(2/3), err_R), mean of squares (RMS^2) of the estimates weighted by "
                                      "atol + rtol max(|u^n|,|u^n+1|); err_D alone when the attempt is rejected before the reaction stages";

        auto meta = []( std::string const& l, std::string const& ab, std::string const& err, bool with_shampine ) -> metadata_t
        {
            metadata_t m = {
                {"l",                l           },
                { "alpha_beta",      ab          },
                { "n_stages",        n_stages_rda},
                { "err",             err         },
                { "reaction_solver", newton      }
            };
            if ( with_shampine )
            {
                m.emplace_back( "shampine_trick", shampine );
            }
            return m;
        };

        std::string const b0 = "beta_0: alpha = 1/(2 P'_{s-2+l}(0)), beta = 0";
        std::string const a1 = "alpha_fixed(1): alpha = 1, beta = 1 - 2 P'_{s-2+l}(0)";

        std::vector<reference_run> r;

        r.push_back( make_run<c>( "bruss_rda",
            "pirock_RDA",
            "pirock_RDA<1>( eig )",
            false,
            dt,
            0.,
            true,
            meta( "1", b0, err_fixed, false ),
            bruss_problem,
            []( double, double )
            {
                return pirock::pirock_RDA<1>( eig<c>() );
            } ) );
        r.push_back( make_run<c>( "bruss_rda",
            "pirock_RDA_a1",
            "pirock_RDA_a1( eig )",
            false,
            dt,
            0.,
            true,
            meta( "2", a1, err_fixed, false ),
            bruss_problem,
            []( double, double )
            {
                return pirock::pirock_RDA_a1( eig<c>() );
            } ) );
        r.push_back( make_run<c>( "bruss_rda",
            "pirock_RDA_b0",
            "pirock_RDA_b0( eig )",
            false,
            dt,
            0.,
            true,
            meta( "1", b0, err_fixed, false ),
            bruss_problem,
            []( double, double )
            {
                return pirock::pirock_RDA_b0( eig<c>() );
            } ) );
        r.push_back( make_run<c>( "bruss_rda",
            "pirock_RDA_b0_shampine",
            "pirock_RDA<1, false>( beta_0<double>(), eig, external_factorization_shampine() )",
            false,
            dt,
            0.,
            true,
            meta( "1", b0, err_fixed, true ),
            bruss_problem,
            []( double, double )
            {
                return pirock::pirock_RDA<1, false>( pirock::beta_0<double>(), eig<c>(), external_factorization_shampine() );
            } ) );
        r.push_back( make_run<c>( "bruss_rda",
            "pirock_RDA_a1_shampine",
            "pirock_RDA<2, false>( alpha_fixed<double>( 1. ), eig, external_factorization_shampine() )",
            false,
            dt,
            0.,
            true,
            meta( "2", a1, err_fixed, true ),
            bruss_problem,
            []( double, double )
            {
                return pirock::pirock_RDA<2, false>( pirock::alpha_fixed<double>( 1. ), eig<c>(), external_factorization_shampine() );
            } ) );
        r.push_back( make_run<c>( "bruss_rda",
            "pirock_RDA_b0_embedded",
            "pirock_RDA<1, true>( beta_0<double>(), eig, external_factorization_shampine() ).abs_tol( abs_tol ).rel_tol( rel_tol )",
            true,
            dt0,
            tol,
            true,
            meta( "1", b0, err_rda, true ),
            bruss_problem,
            []( double atol, double rtol )
            {
                return pirock::pirock_RDA<1, true>( pirock::beta_0<double>(), eig<c>(), external_factorization_shampine() )
                    .abs_tol( atol )
                    .rel_tol( rtol );
            } ) );
        r.push_back( make_run<c>( "bruss_rda",
            "pirock_RDA_a1_embedded",
            "pirock_RDA<2, true>( alpha_fixed<double>( 1. ), eig, external_factorization_shampine() ).abs_tol( abs_tol ).rel_tol( rel_tol )",
            true,
            dt0,
            tol,
            true,
            meta( "2", a1, err_rda, true ),
            bruss_problem,
            []( double atol, double rtol )
            {
                return pirock::pirock_RDA<2, true>( pirock::alpha_fixed<double>( 1. ), eig<c>(), external_factorization_shampine() )
                    .abs_tol( atol )
                    .rel_tol( rtol );
            } ) );

        return r;
    }
} // namespace

int
main( int argc, char** argv )
{
    std::vector<reference_case> const all_cases = { cases::nagumo_rd::description(),
        cases::advdiff_da::description(),
        cases::bruss_rda::description() };

    std::vector<reference_run> all_runs;
    for ( auto* runs : { &nagumo_runs, &advdiff_runs, &bruss_runs } )
    {
        auto const r = runs();
        all_runs.insert( all_runs.end(), r.begin(), r.end() );
    }

    return generator_main( argc, argv, "pr107", "ponio/test/reference/gen_pr107.cpp", all_cases, all_runs, 1 );
}
