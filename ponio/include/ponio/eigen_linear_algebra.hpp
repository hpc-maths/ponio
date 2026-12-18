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

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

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
     * @brief LU factorization of an Eigen sparse matrix, owned by its user
     *
     * Each object holds its own `Eigen::SparseLU` solver, so that two methods, or two threads, never share a factorization. The
     * symbolic analysis (ordering and elimination tree) depends on the sparsity pattern only: it is done by the first
     * factorization of the object, and done again only when the pattern changes (size, or positions of the stored entries of a
     * compressed matrix; an uncompressed matrix is always analyzed again). Every other factorization only updates the numerical
     * factors.
     *
     * The factorization is a cache: a copy or a move does not carry it, since `Eigen::SparseLU` can be neither copied nor moved.
     * The new object starts without factorization, as a default-constructed one, and an assignment drops the factorization of the
     * target. This keeps the objects that hold a factorization (methods, Shampine's trick) copyable and movable.
     *
     * @tparam scalar_t type of the coefficients
     */
    template <typename scalar_t>
    class sparse_lu
    {
      public:

        using matrix_type   = Eigen::SparseMatrix<scalar_t>;           // NOLINT(misc-include-cleaner)
        using vector_type   = Eigen::Vector<scalar_t, Eigen::Dynamic>; // NOLINT(misc-include-cleaner)
        using solver_type   = Eigen::SparseLU<matrix_type>;            // NOLINT(misc-include-cleaner)
        using storage_index = typename matrix_type::StorageIndex;

      private:

        solver_type lu;

        // pattern of the last symbolic analysis: size and positions of the stored entries
        Eigen::Index rows = -1;
        Eigen::Index cols = -1;
        std::vector<storage_index> outer_index;
        std::vector<storage_index> inner_index;

        bool factorized          = false;
        std::size_t n_analyses   = 0;
        std::size_t n_factorized = 0;

        /**
         * @brief true if @p matrix has the pattern of the last symbolic analysis
         */
        bool
        same_pattern( matrix_type const& matrix ) const
        {
            if ( !matrix.isCompressed() || matrix.rows() != rows || matrix.cols() != cols
                 || static_cast<std::size_t>( matrix.nonZeros() ) != inner_index.size() )
            {
                return false;
            }

            return std::equal( outer_index.begin(), outer_index.end(), matrix.outerIndexPtr() )
                && std::equal( inner_index.begin(), inner_index.end(), matrix.innerIndexPtr() );
        }

        /**
         * @brief records the pattern of @p matrix, analyzed by the solver
         */
        void
        record_pattern( matrix_type const& matrix )
        {
            rows = matrix.rows();
            cols = matrix.cols();

            if ( matrix.isCompressed() )
            {
                outer_index.assign( matrix.outerIndexPtr(), matrix.outerIndexPtr() + matrix.outerSize() + 1 );
                inner_index.assign( matrix.innerIndexPtr(), matrix.innerIndexPtr() + matrix.nonZeros() );
            }
            else // ! matrix.isCompressed()
            {
                // never the same pattern: the next factorization analyzes again
                rows = -1;
                outer_index.clear();
                inner_index.clear();
            }
        }

        /**
         * @brief drops the factorization and the analyzed pattern
         */
        void
        reset()
        {
            rows = -1;
            cols = -1;
            outer_index.clear();
            inner_index.clear();
            factorized   = false;
            n_analyses   = 0;
            n_factorized = 0;
        }

      public:

        sparse_lu() = default;

        /**
         * @brief Copy constructor: the copy starts without factorization
         */
        sparse_lu( sparse_lu const& )
            : sparse_lu()
        {
        }

        /**
         * @brief Move constructor: the new object starts without factorization
         */
        sparse_lu( sparse_lu&& )
            : sparse_lu()
        {
        }

        /**
         * @brief Copy assignment: drops the factorization of this object
         */
        sparse_lu&
        operator=( sparse_lu const& )
        {
            reset();
            return *this;
        }

        /**
         * @brief Move assignment: drops the factorization of this object
         */
        sparse_lu&
        operator=( sparse_lu&& )
        {
            reset();
            return *this;
        }

        ~sparse_lu() = default;

        /**
         * @brief factorizes a matrix, with a new symbolic analysis only if its pattern changed
         *
         * @param matrix matrix to factorize
         * @throw std::runtime_error if the factorization fails
         */
        void
        factorize( matrix_type const& matrix )
        {
            if ( !same_pattern( matrix ) )
            {
                lu.analyzePattern( matrix );
                record_pattern( matrix );
                ++n_analyses;
            }

            lu.factorize( matrix );
            factorized = ( lu.info() == Eigen::Success );

            if ( !factorized )
            {
                // the analysis is kept: it only depends on the pattern
                throw std::runtime_error( "Eigen SparseLU factorization failed in ponio::linear_algebra::sparse_lu." );
            }

            ++n_factorized;
        }

        /**
         * @brief solves \f$Mx = b\f$ with the factorization of the last call to factorize()
         *
         * @param rhs right-hand side \f$b\f$
         * @return solution \f$x\f$
         * @throw std::logic_error if no matrix is factorized
         * @throw std::runtime_error if the solve fails
         */
        vector_type
        solve( vector_type const& rhs ) const
        {
            if ( !factorized )
            {
                throw std::logic_error( "ponio::linear_algebra::sparse_lu: solve() before factorize()." );
            }

            vector_type solution = lu.solve( rhs );

            if ( lu.info() != Eigen::Success )
            {
                throw std::runtime_error( "Eigen SparseLU solve failed in ponio::linear_algebra::sparse_lu." );
            }

            return solution;
        }

        /**
         * @brief true if a matrix is factorized
         */
        bool
        is_factorized() const
        {
            return factorized;
        }

        /**
         * @brief number of symbolic analyses since the construction of this object
         */
        std::size_t
        number_of_analyses() const
        {
            return n_analyses;
        }

        /**
         * @brief number of successful factorizations since the construction of this object
         */
        std::size_t
        number_of_factorizations() const
        {
            return n_factorized;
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
     * A matrix that is factorized once for several solves (simplified Newton
     * iterations, chord method, Shampine's trick) goes to a `factorization_type`
     * object, owned by the code that needs it: the backend has no state.
     */
    template <typename scalar_t>
    struct linear_algebra<Eigen::SparseMatrix<scalar_t>> // NOLINT(misc-include-cleaner)
    {
        using matrix_type        = Eigen::SparseMatrix<scalar_t>;           // NOLINT(misc-include-cleaner)
        using vector_type        = Eigen::Vector<scalar_t, Eigen::Dynamic>; // NOLINT(misc-include-cleaner)
        using solver_type        = Eigen::SparseLU<matrix_type>;            // NOLINT(misc-include-cleaner)
        using factorization_type = sparse_lu<scalar_t>;

        static matrix_type
        identity( vector_type const& u )
        {
            matrix_type id( u.size(), u.size() );
            id.setIdentity();

            return id;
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
         * @brief Factorize a matrix and solve the associated linear system.
         *
         * The factorization is local to the call, so it accepts matrices of
         * any size and pattern. Code that needs to reuse the same factorization
         * should hold a `factorization_type`.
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
     * times, depending on the value of \f$\ell\f$. `initialize()` evaluates the
     * Jacobian and factorizes \f$I - \alpha J\f$, `apply()` uses this
     * factorization as many times as needed, `finalize()` ends the sequence.
     *
     * Given to a PIROCK factory, an object of this type turns Shampine's trick
     * on: the reaction solver of the method then applies the filter with its
     * own factorization (see `ponio::runge_kutta::stabilized::reaction_solver`),
     * and this object is not called. It remains usable on its own.
     *
     * The factorization belongs to the object (`ponio::linear_algebra::sparse_lu`):
     * a copy or a move starts without factorization, and initialize() must be
     * called before apply().
     *
     * @tparam scalar_t type of the coefficients of the state (a column vector)
     */
    template <typename scalar_t, int size, int options, int maxrows>
    struct shampine_trick<Eigen::Matrix<scalar_t, size, 1, options, maxrows, 1>> // NOLINT(misc-include-cleaner)
    {
        using value_t         = scalar_t;
        using sparse_matrix_t = Eigen::SparseMatrix<value_t>; // NOLINT(misc-include-cleaner)
        using factorization_t = typename ::ponio::linear_algebra::linear_algebra<sparse_matrix_t>::factorization_type;

        // factorization of I - \alpha J
        factorization_t factorization;

        /**
         * @brief Initialize Shampine's trick: factorize \f$I - \alpha J\f$.
         *
         * The reaction Jacobian is evaluated at the supplied initial guess and
         * the matrix \f$I - \alpha J\f$ is assembled. Its symbolic pattern is
         * analyzed once per object (again if it changes), while its numerical
         * factorization is updated at every call.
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

            // factorization of I - \alpha J
            factorization.factorize(
                ::ponio::linear_algebra::linear_algebra<sparse_matrix_t>::identity_minus( jacobian_reac( initial_guess ), alpha ) );
        }

        /**
         * @brief Apply \f$(I - \alpha J)^{-\ell}\f$ to a right-hand side.
         *
         * For \f$\ell = 1\f$, one linear solve is performed. For \f$\ell = 2\f$,
         * the first solution is reused as the right-hand side of a second solve.
         * Both solves use the factorization of initialize().
         *
         * @tparam ell number of applications, 1 or 2
         * @param rhs    right-hand side
         * @param u_tmp  temporary state (holds the first solution when \f$\ell = 2\f$)
         * @param result \f$(I - \alpha J)^{-\ell}\f$ rhs
         * @throw std::logic_error if initialize() was not called
         */
        template <std::size_t ell, typename state_t>
        void
        apply( state_t const& rhs, state_t& u_tmp, state_t& result ) const
        {
            static_assert( ell == 1 || ell == 2, "Eigen Shampine's trick only supports ell = 1 or ell = 2." );

            if ( !factorization.is_factorized() )
            {
                throw std::logic_error( "Shampine's trick applied before initialize()." );
            }

            if constexpr ( ell == 1 )
            {
                // result = (I - \alpha J)^{-1} rhs
                result = factorization.solve( rhs );
            }
            else // ell == 2
            {
                // u_tmp = (I - \alpha J)^{-1} rhs
                // result = (I - \alpha J)^{-1} u_tmp = (I - \alpha J)^{-2} rhs
                u_tmp  = factorization.solve( rhs );
                result = factorization.solve( u_tmp );
            }
        }

        /**
         * @brief Finalize the current Shampine application sequence: the factorization is kept for the next initialize().
         */
        void
        finalize()
        {
        }

        /**
         * @brief Assemble, factorize and apply Shampine's trick.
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
