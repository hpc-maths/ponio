// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

// NOLINTBEGIN(misc-include-cleaner)

#if __has_include( <eigen3/Eigen/Dense>)
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Sparse>
#elif __has_include( <Eigen/Dense>)
#include <Eigen/Dense>
#include <Eigen/Sparse>
#else
#error "Eigen should be included"
#endif

// NOLINTEND(misc-include-cleaner)

#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "linear_algebra.hpp"

namespace ponio::linear_algebra
{
    template <typename scalar_t, int size, int options, int maxrows, int maxcols>
    struct linear_algebra<Eigen::Matrix<scalar_t, size, size, options, maxrows, maxcols>> // NOLINT(misc-include-cleaner)
    {
        using matrix_type = Eigen::Matrix<scalar_t, size, size>; // NOLINT(misc-include-cleaner)
        using vector_type = Eigen::Vector<scalar_t, size>;       // NOLINT(misc-include-cleaner)

        static matrix_type
        identity( vector_type const& )
        {
            return matrix_type::Identity();
        }

        /**
         * @brief Build the shifted matrix \f$I - \alpha A\f$.
         *
         * @param matrix matrix \f$A\f$
         * @param alpha  scalar \f$\alpha\f$
         */
        static matrix_type
        identity_minus( matrix_type const& matrix, scalar_t alpha )
        {
            return matrix_type::Identity() - alpha * matrix;
        }

        static vector_type
        solver( matrix_type const& dfx, vector_type const& fx )
        {
            return dfx.householderQr().solve( fx );
        }
    };

    template <typename scalar_t>
    struct linear_algebra<Eigen::Matrix<scalar_t, Eigen::Dynamic, Eigen::Dynamic>> // NOLINT(misc-include-cleaner)
    {
        using matrix_type = Eigen::Matrix<scalar_t, Eigen::Dynamic, Eigen::Dynamic>; // NOLINT(misc-include-cleaner)
        using vector_type = Eigen::Vector<scalar_t, Eigen::Dynamic>;                 // NOLINT(misc-include-cleaner)

        static matrix_type
        identity( vector_type const& u )
        {
            return matrix_type::Identity( u.rows(), u.rows() );
        }

        /**
         * @brief Build the shifted matrix \f$I - \alpha A\f$.
         *
         * @param matrix matrix \f$A\f$
         * @param alpha  scalar \f$\alpha\f$
         */
        static matrix_type
        identity_minus( matrix_type const& matrix, scalar_t alpha )
        {
            return matrix_type::Identity( matrix.rows(), matrix.cols() ) - alpha * matrix;
        }

        static vector_type
        solver( matrix_type const& dfx, vector_type const& fx )
        {
            return dfx.colPivHouseholderQr().solve( fx );
        }
    };

    /**
     * @brief Linear algebra specialization for Eigen sparse matrices.
     *
     * SparseLU is used instead of a Cholesky factorization because the linear
     * systems arising from implicit methods are not assumed to be symmetric or
     * positive definite. This makes the sparse Eigen backend applicable to a
     * broader class of problems.
     *
     * The symbolic analysis and the numerical factorization are deliberately
     * separated. For a fixed sparse pattern, the symbolic analysis is performed
     * only once, while the numerical factorization may be updated whenever the
     * matrix coefficients change.
     *
     * The factorization is stored in a static solver so that several solves can
     * reuse it. In particular, this is required by simplified Newton iterations and
     * by Shampine's trick, where the same factorized matrix may be applied more
     * than once.
     *
     * @warning The solver of factorize() and solve_factorized(), and its
     * analyzed pattern, are shared by the whole process, for every matrix of
     * type `Eigen::SparseMatrix<scalar_t>`:
     *   - the symbolic analysis is done by the first successful factorize() only,
     *     so every matrix factorized afterwards must have the same size and the
     *     same sparsity pattern;
     *   - two methods, or two threads, that factorize through this backend
     *     overwrite each other's factorization between factorize() and
     *     solve_factorized().
     *
     * solver() does not use this shared solver.
     */
    template <typename scalar_t>
    struct linear_algebra<Eigen::SparseMatrix<scalar_t>> // NOLINT(misc-include-cleaner)
    {
        using matrix_type = Eigen::SparseMatrix<scalar_t>;           // NOLINT(misc-include-cleaner)
        using vector_type = Eigen::Vector<scalar_t, Eigen::Dynamic>; // NOLINT(misc-include-cleaner)
        using solver_type = Eigen::SparseLU<matrix_type>;            // NOLINT(misc-include-cleaner)

      private:

        // NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
        inline static matrix_type I;

        // Keep the factorization available for subsequent right-hand sides.
        // NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
        inline static solver_type sparse_solver;

        // The sparse pattern is assumed fixed for this Eigen backend.
        // NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
        inline static bool pattern_analyzed = false;

      public:

        static matrix_type const&
        identity( vector_type const& u )
        {
            I.resize( u.size(), u.size() );
            I.setIdentity();

            return I;
        }

        /**
         * @brief Build the shifted matrix \f$I - \alpha A\f$.
         *
         * Sparse storage details are kept inside the Eigen backend so that
         * algorithms using linear_algebra do not depend on Eigen-specific
         * operations such as coeffRef() or makeCompressed(). The returned
         * matrix is compressed and its diagonal is always stored.
         *
         * @param matrix matrix \f$A\f$
         * @param alpha  scalar \f$\alpha\f$
         */
        static matrix_type
        identity_minus( matrix_type const& matrix, scalar_t alpha )
        {
            // shifted_matrix = -\alpha A
            matrix_type shifted_matrix;
            shifted_matrix = matrix;
            shifted_matrix *= -alpha;

            // shifted_matrix = I - \alpha A: coeffRef() inserts the diagonal entries that A does not store
            for ( Eigen::Index i = 0; i < shifted_matrix.rows(); ++i )
            {
                shifted_matrix.coeffRef( i, i ) += static_cast<scalar_t>( 1. );
            }

            shifted_matrix.makeCompressed();

            return shifted_matrix;
        }

        /**
         * @brief Analyze and factorize a sparse matrix.
         *
         * The symbolic analysis is performed only on the first successful call
         * of the process. Subsequent calls reuse the same symbolic structure and
         * update only the numerical factorization (see the warning of this
         * structure).
         *
         * @param matrix Matrix to factorize.
         */
        static void
        factorize( matrix_type const& matrix )
        {
            if ( !pattern_analyzed )
            {
                sparse_solver.analyzePattern( matrix );
            }

            sparse_solver.factorize( matrix );

            if ( sparse_solver.info() != Eigen::Success )
            {
                throw std::runtime_error( "Eigen SparseLU factorization failed in "
                                          "ponio::linear_algebra." );
            }

            // The symbolic pattern is reusable only after a successful factorization.
            pattern_analyzed = true;
        }

        /**
         * @brief Solve a system using the factorization stored by factorize().
         *
         * This function intentionally does not perform a new factorization. It
         * is used when several right-hand sides, Newton corrections, or
         * Shampine inverse applications share the same linear system.
         *
         * @param rhs Right-hand side of the linear system.
         *
         * @return Solution of the factorized system.
         */
        static vector_type
        solve_factorized( vector_type const& rhs )
        {
            vector_type solution = sparse_solver.solve( rhs );

            if ( sparse_solver.info() != Eigen::Success )
            {
                throw std::runtime_error( "Eigen SparseLU solve failed in "
                                          "ponio::linear_algebra." );
            }

            return solution;
        }

        /**
         * @brief Factorize a matrix and solve the associated linear system.
         *
         * This function preserves the original linear_algebra interface. Its
         * factorization is local to the call: it neither uses nor changes the
         * factorization of factorize(), so it accepts matrices of any size and
         * pattern. Code that needs to reuse the same factorization should call
         * factorize() once and solve_factorized() for each right-hand side.
         *
         * @param matrix matrix of the linear system
         * @param rhs    right-hand side of the linear system
         *
         * @return solution of the linear system
         */
        static vector_type
        solver( matrix_type const& matrix, vector_type const& rhs )
        {
            solver_type local_solver;
            local_solver.compute( matrix );

            if ( local_solver.info() != Eigen::Success )
            {
                throw std::runtime_error( "Eigen SparseLU factorization failed in "
                                          "ponio::linear_algebra." );
            }

            vector_type solution = local_solver.solve( rhs );

            if ( local_solver.info() != Eigen::Success )
            {
                throw std::runtime_error( "Eigen SparseLU solve failed in "
                                          "ponio::linear_algebra." );
            }

            return solution;
        }
    };

} // namespace ponio::linear_algebra

namespace ponio::shampine_trick
{
    /**
     * @brief Sparse Eigen implementation of Shampine's trick.
     *
     * Shampine's trick applies the inverse of \f$I - \alpha J\f$ one or two
     * times, depending on the value of \f$\ell\f$. The initialization,
     * application and finalization steps are kept explicit so that PIROCK only
     * depends on a small Shampine interface and not on Eigen-specific solver
     * details.
     *
     * The object can either prepare its own SparseLU factorization or reuse the
     * factorization already computed by the sparse linear algebra backend. In
     * both cases, every call to apply() uses the same prepared factorization.
     *
     * The local factorization is a cache rebuilt by initialize() at every
     * step. A copy or a move does not carry it, since `Eigen::SparseLU` can be
     * neither copied nor moved: the new object starts without factorization,
     * as a default-constructed one, and initialize() must be called before
     * apply(). This keeps the object copyable and movable, which a method
     * holding it (PIROCK) requires.
     *
     * @tparam scalar_t type of the coefficients of the state (a column vector)
     */
    template <typename scalar_t, int size, int options, int maxrows>
    struct shampine_trick<Eigen::Matrix<scalar_t, size, 1, options, maxrows, 1>> // NOLINT(misc-include-cleaner)
    {
        using value_t         = scalar_t;
        using sparse_matrix_t = Eigen::SparseMatrix<value_t>;     // NOLINT(misc-include-cleaner)
        using sparse_solver_t = Eigen::SparseLU<sparse_matrix_t>; // NOLINT(misc-include-cleaner)

      private:

        // reaction Jacobian J, and J_R = I - \alpha J, whose factorization is held by sparse_solver
        sparse_matrix_t J_reac;
        sparse_matrix_t J_R;
        sparse_solver_t sparse_solver;

        // Reuse the symbolic analysis while the sparse pattern remains fixed.
        bool sparse_pattern_analyzed = false;

        // Select the PIROCK factorization instead of the local Shampine one.
        bool use_external_factorization = false;

        /**
         * @brief Drop the cached matrices and the local factorization.
         *
         * The next initialize() analyzes the pattern again, which replaces the
         * whole state of sparse_solver.
         */
        void
        reset()
        {
            J_reac                     = sparse_matrix_t{};
            J_R                        = sparse_matrix_t{};
            sparse_pattern_analyzed    = false;
            use_external_factorization = false;
        }

        void
        analyze_pattern_if_needed()
        {
            if ( !sparse_pattern_analyzed )
            {
                sparse_solver.analyzePattern( J_R );
            }
        }

        /**
         * @brief Solve a system with the factorization selected by initialize().
         *
         * The external factorization is the one prepared by
         * ponio::linear_algebra during the implicit PIROCK stages. Otherwise,
         * the factorization stored locally by this object is used.
         */
        template <typename state_t>
        state_t
        solve( state_t const& rhs )
        {
            if ( use_external_factorization )
            {
                return ::ponio::linear_algebra::linear_algebra<sparse_matrix_t>::solve_factorized( rhs );
            }

            // sparse_pattern_analyzed is only set by a successful factorization in initialize()
            if ( !sparse_pattern_analyzed )
            {
                throw std::logic_error( "Shampine's trick applied before initialize()." );
            }

            state_t solution = sparse_solver.solve( rhs );

            if ( sparse_solver.info() != Eigen::Success )
            {
                throw std::runtime_error( "Eigen SparseLU solve failed in Shampine's trick." );
            }

            return solution;
        }

      public:

        shampine_trick() = default;

        /**
         * @brief Copy constructor: the copy starts without factorization.
         *
         * The factorization is a cache that initialize() rebuilds, and
         * `Eigen::SparseLU` cannot be copied.
         */
        shampine_trick( shampine_trick const& )
            : shampine_trick()
        {
        }

        /**
         * @brief Move constructor: the new object starts without factorization.
         *
         * `Eigen::SparseLU` cannot be moved either.
         */
        shampine_trick( shampine_trick&& )
            : shampine_trick()
        {
        }

        /**
         * @brief Copy assignment: drops the factorization of this object.
         */
        shampine_trick&
        operator=( shampine_trick const& )
        {
            reset();
            return *this;
        }

        /**
         * @brief Move assignment: drops the factorization of this object.
         */
        shampine_trick&
        operator=( shampine_trick&& )
        {
            reset();
            return *this;
        }

        ~shampine_trick() = default;

        /**
         * @brief Initialize Shampine's trick with a locally factorized system.
         *
         * The reaction Jacobian is evaluated at the supplied initial guess and
         * the matrix \f$I - \alpha J\f$ is assembled. Its symbolic pattern is
         * analyzed once per object, while its numerical factorization is updated
         * at every call.
         *
         * This overload preserves the standalone behavior of the original
         * Shampine implementation.
         *
         * @param alpha         in Shampine's trick \f$\alpha = \gamma \Delta t\f$
         * @param jacobian_reac function that returns the Jacobian \f$J\f$ of the reaction at a given state, as an
         * `Eigen::SparseMatrix<value_t>`
         * @param initial_guess state where the Jacobian is evaluated
         */
        template <typename jacobian_reac_t, typename state_t>
        void
        initialize( value_t alpha, jacobian_reac_t&& jacobian_reac, state_t const& initial_guess )
        {
            using returned_matrix_t = std::decay_t<decltype( jacobian_reac( initial_guess ) )>;

            static_assert( std::is_same_v<returned_matrix_t, sparse_matrix_t>,
                "The Eigen implementation of Shampine's trick expects "
                "Eigen::SparseMatrix<value_t>." );

            // J_R = I - \alpha J
            J_reac = jacobian_reac( initial_guess );
            J_R    = ::ponio::linear_algebra::linear_algebra<sparse_matrix_t>::identity_minus( J_reac, alpha );

            analyze_pattern_if_needed();
            sparse_solver.factorize( J_R );

            if ( sparse_solver.info() != Eigen::Success )
            {
                throw std::runtime_error( "Eigen SparseLU factorization failed in "
                                          "Shampine's trick." );
            }

            // The symbolic pattern is considered reusable only after a successful numerical factorization.
            sparse_pattern_analyzed    = true;
            use_external_factorization = false;
        }

        /**
         * @brief Initialize Shampine's trick from an existing factorization.
         *
         * PIROCK reuses the factorization left by the implicit stages so that
         * Shampine's correction can apply the current LU factors directly. The
         * factorization is the one held by
         * `ponio::linear_algebra::linear_algebra<Eigen::SparseMatrix<value_t>>`,
         * with the limits stated there.
         */
        void
        initialize()
        {
            use_external_factorization = true;
        }

        /**
         * @brief Apply \f$(I - \alpha J)^{-\ell}\f$ to a right-hand side.
         *
         * For \f$\ell = 1\f$, one linear solve is performed. For \f$\ell = 2\f$,
         * the first solution is reused as the right-hand side of a second solve.
         * Both solves use the factorization selected during initialize().
         *
         * @tparam ell number of applications, 1 or 2
         * @param rhs    right-hand side
         * @param u_tmp  temporary state (holds the first solution when \f$\ell = 2\f$)
         * @param result \f$(I - \alpha J)^{-\ell}\f$ rhs
         */
        template <std::size_t ell, typename state_t>
        void
        apply( state_t const& rhs, state_t& u_tmp, state_t& result )
        {
            if constexpr ( ell == 1 )
            {
                // result = (I - \alpha J)^{-1} rhs
                result = solve( rhs );
            }
            else if constexpr ( ell == 2 )
            {
                // u_tmp = (I - \alpha J)^{-1} rhs
                // result = (I - \alpha J)^{-1} u_tmp = (I - \alpha J)^{-2} rhs
                u_tmp  = solve( rhs );
                result = solve( u_tmp );
            }
            else
            {
                static_assert( ell == 1 || ell == 2, "Eigen Shampine's trick only supports ell = 1 or ell = 2." );
            }
        }

        /**
         * @brief Finalize the current Shampine application sequence.
         */
        void
        finalize()
        {
            use_external_factorization = false;
        }

        /**
         * @brief Assemble, factorize and apply Shampine's trick.
         *
         * This operator preserves the original direct-call interface. New code
         * can use initialize(), apply() and finalize() explicitly when several
         * inverse applications share the same factorization.
         *
         * @tparam ell number of applications, 1 or 2
         * @param alpha           in Shampine's trick \f$\alpha = \gamma \Delta t\f$
         * @param jacobian_reac   function that returns the Jacobian \f$J\f$ of the reaction at a given state
         * @param initial_guess   state where the Jacobian is evaluated
         * @param rhs             right-hand side
         * @param u_tmp           temporary state
         * @param shampine_result \f$(I - \alpha J)^{-\ell}\f$ rhs
         */
        template <std::size_t ell, typename jacobian_reac_t, typename state_t>
        void
        operator()( value_t alpha, jacobian_reac_t&& jacobian_reac, state_t& initial_guess, state_t& rhs, state_t& u_tmp, state_t& shampine_result )
        {
            initialize( alpha, std::forward<jacobian_reac_t>( jacobian_reac ), initial_guess );
            apply<ell>( rhs, u_tmp, shampine_result );
            finalize();
        }
    };

} // namespace ponio::shampine_trick
