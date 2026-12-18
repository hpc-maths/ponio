// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

// NOLINTBEGIN(misc-include-cleaner)

#include <concepts>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "../../detail.hpp"
#include "../../linear_algebra.hpp"
#include "../../ponio_config.hpp"
#include "../newton.hpp"
#include "problem.hpp"

// NOLINTEND(misc-include-cleaner)

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief no Shampine's trick: the filter of the coupling is the identity
     */
    struct no_shampine_trick
    {
    };

    /**
     * @brief Shampine's trick, with any backend: the reaction solver applies the filter with its own linear solver
     *
     * Any other type than `no_shampine_trick` given to a PIROCK factory also turns Shampine's trick on, as
     * `ponio::shampine_trick::shampine_trick<state_t>` does. With a reaction given as an operator (samurai), the filter is computed
     * by `ponio::shampine_trick::shampine_trick<state_t>`.
     */
    struct shampine_trick_on
    {
    };

    /**
     * @brief true if @p shampine_t turns Shampine's trick on
     */
    template <typename shampine_t>
    inline constexpr bool is_shampine_trick_enabled_v = !std::same_as<std::remove_cvref_t<shampine_t>, no_shampine_trick>;

    /**
     * @brief concept of the solver of the implicit reaction stages of PIROCK, and of Shampine's filter
     *
     * A solver object lives as long as the method that holds it, and owns its matrices and factorizations. In one step:
     *
     * - `solve<1>( f_R, a, t^n, K, u, f_R_u, n_eval )` solves \f$u - aF_R(t^n, u) = K\f$ from the initial guess \f$K\f$; it fixes
     *   the point \f$(t^n, K)\f$ of the Jacobian \f$J_R\f$ of Shampine's trick (the frozen solver follows PR #107: its
     *   filter uses the matrix last refreshed by the Newton iterations of the stages);
     * - `solve<2>( f_R, a, t, rhs, u, f_R_u, n_eval )` solves \f$u - aF_R(t, u) = rhs\f$ from the initial guess \f$rhs\f$;
     * - `filter<k>( x, tmp, out )` returns \f$(I - aJ_R(t^n, K))^{-k}x\f$, computed in `out` with the temporary `tmp`, with
     *   Shampine's trick, and \f$x\f$ itself without it.
     *
     * Each stage leaves in `f_R_u` the value of \f$F_R\f$ that the coupling uses for this stage, and adds the evaluations of
     * \f$F_R\f$ to `n_eval`. The states `u`, `f_R_u`, `tmp` and `out` are slots of the work array of the method.
     *
     * @tparam solver_t   type to test
     * @tparam reaction_t type of the reaction
     * @tparam value_t    type of time
     * @tparam state_t    type of state
     */
    template <typename solver_t, typename reaction_t, typename value_t, typename state_t>
    concept reaction_solver = requires( solver_t s,
        reaction_t& f_R,
        value_t a,
        value_t t,
        state_t const& rhs,
        state_t& u,
        state_t& f_R_u,
        state_t& x,
        std::size_t& n_eval ) {
                                  s.template solve<1>( f_R, a, t, rhs, u, f_R_u, n_eval );
                                  s.template solve<2>( f_R, a, t, rhs, u, f_R_u, n_eval );
                                  {
                                      s.template filter<1>( x, u, f_R_u )
                                      } -> std::convertible_to<state_t const&>;
                                  {
                                      s.template filter<2>( x, u, f_R_u )
                                      } -> std::convertible_to<state_t const&>;
                              };

    /**
     * @brief solver of a problem without reaction: no implicit stage, the filter is the identity
     */
    struct no_reaction_solver
    {
        static constexpr bool shampine_trick_enable = false;

        template <std::size_t stage, typename reaction_t, typename value_t, typename state_t>
        void
        solve( reaction_t&, value_t, value_t, state_t const&, state_t&, state_t&, std::size_t& ) = delete;

        /**
         * @brief returns @p x
         */
        template <std::size_t k, typename state_t>
        state_t const&
        filter( state_t& x, state_t&, state_t& ) const
        {
            return x;
        }
    };

    /**
     * @brief solver of the reaction stages of PIROCK for a reaction given as an operator (`implicit_operator_problem`, samurai)
     *
     * Each stage is solved by `operator_algebra::solve`, then \f$F_R\f$ is evaluated at the solution. Shampine's filter is computed
     * by the Shampine's trick of the state (`ponio::shampine_trick::shampine_trick<state_t>`, PETSc for samurai), which assembles
     * and solves \f$I - aJ_R\f$ at each call, with \f$J_R\f$ the operator at \f$t^n\f$ and \f$K\f$ as initial guess, both
     * recorded by the stage 1 of the step.
     *
     * @tparam reaction_t type of the reaction operator problem
     * @tparam shampine_t type of Shampine's trick (`no_shampine_trick` without it)
     * @tparam value_t    type of time
     * @tparam state_t    type of state
     */
    template <typename reaction_t, typename shampine_t, typename value_t, typename state_t>
    struct operator_reaction_solver
    {
        static constexpr bool shampine_trick_enable = is_shampine_trick_enabled_v<shampine_t>;

        // the object that computes the filter: the one given to the factory, or the Shampine's trick of the state
        using shampine_computer_t = std::
            conditional_t<std::same_as<shampine_t, shampine_trick_on>, ::ponio::shampine_trick::shampine_trick<state_t>, shampine_t>;

        shampine_computer_t shampine;

        // point of Shampine's trick, recorded by the stage 1 of the current step
        reaction_t* f_R_n = nullptr; ///< reaction of the step
        value_t a_n       = {};      ///< \f$a = \gamma\Delta t\f$
        value_t t_n       = {};      ///< \f$t^n\f$
        state_t* K        = nullptr; ///< \f$K\f$, initial guess of the linear solves

        operator_reaction_solver() = default;

        /**
         * @brief Construct a new solver from the Shampine's trick given to the factory
         */
        explicit operator_reaction_solver( shampine_t const& shampine_ )
            requires( !std::same_as<shampine_t, shampine_trick_on> )
            : shampine( shampine_ )
        {
        }

        /**
         * @brief Construct a new solver with the Shampine's trick of the state
         */
        explicit operator_reaction_solver( shampine_trick_on const& )
            requires std::same_as<shampine_t, shampine_trick_on>
            : shampine()
        {
        }

        /**
         * @brief solves \f$u - aF_R(t, u) = rhs\f$ and evaluates \f$F_R(t, u)\f$
         *
         * @tparam stage index of the reaction stage: 1 records \f$(t, rhs) = (t^n, K)\f$ for Shampine's trick
         * @param f_R    reaction
         * @param a      \f$\gamma\Delta t\f$
         * @param t      time of the stage
         * @param rhs    right-hand side, also the initial guess
         * @param u      solution
         * @param f_R_u  \f$F_R(t, u)\f$
         * @param n_eval counter of the evaluations of \f$F_R\f$
         */
        template <std::size_t stage>
        void
        solve( reaction_t& f_R, value_t a, value_t t, state_t const& rhs, state_t& u, state_t& f_R_u, std::size_t& n_eval )
        {
            static_assert( stage == 1 || stage == 2, "PIROCK has two reaction stages" );

            using operator_algebra_t = ::ponio::linear_algebra::operator_algebra<state_t>;

            if constexpr ( stage == 1 )
            {
                f_R_n = &f_R;
                a_n   = a;
                t_n   = t;
                K     = const_cast<state_t*>( &rhs ); // NOLINT(cppcoreguidelines-pro-type-const-cast): the samurai assembly takes it as
                                                      // non-const
            }

            std::size_t n_eval_stage = 0;

            // u - a F_R( t, u ) = rhs
            auto op = operator_algebra_t::identity( rhs ) - a * f_R.f_t( t );

            u = rhs;
            operator_algebra_t::solve( op, u, rhs, n_eval_stage );

            // operator-based solves do not keep F_R: it is evaluated at the solution
            n_eval += n_eval_stage + 1;
            f_R( t, u, f_R_u );
        }

        /**
         * @brief \f$(I - aJ_R(t^n, K))^{-k}x\f$ with Shampine's trick, \f$x\f$ otherwise
         *
         * @tparam k number of applications (1 or 2)
         * @param x   right-hand side
         * @param tmp temporary state
         * @param out result (with Shampine's trick)
         * @throw std::logic_error with Shampine's trick, if no stage 1 was solved
         */
        template <std::size_t k>
        state_t const&
        filter( state_t& x, state_t& tmp, state_t& out )
        {
            static_assert( k == 1 || k == 2, "Shampine's filter is applied once or twice" );

            if constexpr ( shampine_trick_enable )
            {
                if ( f_R_n == nullptr )
                {
                    throw std::logic_error( "Shampine's filter applied before the first reaction stage of the step." );
                }

                // out = (I - a J_R( t^n ))^{-k} x, from the initial guess K
                shampine.template operator()<k>( a_n, f_R_n->f_t( t_n ), *K, x, tmp, out );

                return out;
            }
            else // ! shampine_trick_enable
            {
                return x;
            }
        }
    };

    /**
     * @brief kinds of Newton iteration of `newton_reaction_solver`
     */
    namespace newton_kind
    {
        /**
         * @brief Newton's method, the Jacobian evaluated and the linear system solved at every iteration
         * (`nonlinear_solver::newton` with `linear_algebra<matrix_t>::solver`)
         */
        struct full
        {
        };

        /**
         * @brief simplified Newton iteration on a factorization kept by the solver (`nonlinear_solver::pirock_newton`), for a
         * backend with `factorization_type`
         */
        struct frozen
        {
        };
    } // namespace newton_kind

    /**
     * @brief solver of the reaction stages of PIROCK for a reaction given with its Jacobian (`implicit_problem`)
     *
     * @tparam kind_t                 `newton_kind::full` or `newton_kind::frozen`
     * @tparam matrix_t               type of the Jacobian \f$J_R\f$
     * @tparam value_t                type of time
     * @tparam state_t                type of state
     * @tparam shampine_trick_enable_ true with Shampine's trick
     */
    template <typename kind_t, typename matrix_t, typename value_t, typename state_t, bool shampine_trick_enable_>
    struct newton_reaction_solver;

    /**
     * @brief solver of the reaction stages of PIROCK by Newton's method (dense Jacobian, scalar, or any backend without
     * factorization)
     *
     * Each stage is solved by `nonlinear_solver::newton`, which evaluates \f$J_R\f$ at every iteration and solves with
     * `linear_algebra<matrix_t>::solver`; the value of \f$F_R\f$ kept for the stage is the last one computed by the iteration, at
     * the returned iterate. With Shampine's trick, the matrix \f$M_K = I - aJ_R(t^n, K)\f$ of the first iteration of the stage 1 is
     * kept, and the filter solves with it by `linear_algebra<matrix_t>::solver`.
     *
     * @tparam matrix_t               type of the Jacobian \f$J_R\f$
     * @tparam value_t                type of time
     * @tparam state_t                type of state
     * @tparam shampine_trick_enable_ true with Shampine's trick
     */
    template <typename matrix_t, typename value_t, typename state_t, bool shampine_trick_enable_>
    struct newton_reaction_solver<newton_kind::full, matrix_t, value_t, state_t, shampine_trick_enable_>
    {
        static constexpr bool shampine_trick_enable = shampine_trick_enable_;

        using matrix_linear_algebra_t = ::ponio::linear_algebra::linear_algebra<matrix_t>;

        // M_K = I - a J_R( t^n, K ), with Shampine's trick
        matrix_t M_K = {};
        bool has_M_K = false;

        /**
         * @brief solves \f$u - aF_R(t, u) = rhs\f$ by Newton's method, keeps in @p f_R_u the last value of \f$F_R\f$
         *
         * @tparam stage index of the reaction stage: 1 keeps \f$M_K\f$ with Shampine's trick
         * @param f_R    reaction, with its Jacobian `df`
         * @param a      \f$\gamma\Delta t\f$
         * @param t      time of the stage
         * @param rhs    right-hand side, also the initial guess
         * @param u      solution
         * @param f_R_u  last value of \f$F_R\f$ computed by Newton's method
         * @param n_eval counter of the evaluations of \f$F_R\f$
         */
        template <std::size_t stage, typename reaction_t>
        void
        solve( reaction_t& f_R, value_t a, value_t t, state_t const& rhs, state_t& u, state_t& f_R_u, std::size_t& n_eval )
        {
            static_assert( stage == 1 || stage == 2, "PIROCK has two reaction stages" );

            if constexpr ( stage == 1 )
            {
                has_M_K = false;
            }

            // g( u ) = u - a F_R( t, u ) - rhs
            auto g = [&]( state_t& v ) -> state_t
            {
                ++n_eval;
                f_R( t, v, f_R_u );

                return v - a * f_R_u - rhs;
            };

            auto const identity = matrix_linear_algebra_t::identity( rhs );

            // dg( u ) = I - a J_R( t, u ); the first call of the stage 1 is at ( t^n, K ): M_K
            auto dg = [&]( state_t& v ) -> matrix_t
            {
                matrix_t dg_v = identity - a * f_R.df( t, v );

                if constexpr ( shampine_trick_enable && stage == 1 )
                {
                    if ( !has_M_K )
                    {
                        M_K     = dg_v;
                        has_M_K = true;
                    }
                }

                return dg_v;
            };

            u = ::ponio::runge_kutta::nonlinear_solver::newton<value_t>( g,
                dg,
                rhs,
                matrix_linear_algebra_t::solver,
                ::ponio::default_config::newton_tolerance,
                ::ponio::default_config::newton_max_iterations );

            if constexpr ( shampine_trick_enable && stage == 1 )
            {
                // K already solves the stage: Newton's method did not evaluate J_R
                if ( !has_M_K )
                {
                    M_K     = identity - a * f_R.df( t, rhs );
                    has_M_K = true;
                }
            }
        }

        /**
         * @brief \f$M_K^{-k}x\f$ with Shampine's trick, \f$x\f$ otherwise
         *
         * @tparam k number of applications (1 or 2)
         * @param x   right-hand side
         * @param tmp temporary state
         * @param out result (with Shampine's trick)
         * @throw std::logic_error with Shampine's trick, if no stage 1 was solved
         */
        template <std::size_t k>
        state_t const&
        filter( state_t& x, state_t& tmp, state_t& out )
        {
            static_assert( k == 1 || k == 2, "Shampine's filter is applied once or twice" );

            if constexpr ( shampine_trick_enable )
            {
                if ( !has_M_K )
                {
                    throw std::logic_error( "Shampine's filter applied before the first reaction stage of the step." );
                }

                if constexpr ( k == 1 )
                {
                    // out = M_K^{-1} x
                    out = matrix_linear_algebra_t::solver( M_K, x );
                }
                else // k == 2
                {
                    // tmp = M_K^{-1} x
                    // out = M_K^{-1} tmp = M_K^{-2} x
                    tmp = matrix_linear_algebra_t::solver( M_K, x );
                    out = matrix_linear_algebra_t::solver( M_K, tmp );
                }

                return out;
            }
            else // ! shampine_trick_enable
            {
                return x;
            }
        }
    };

    /**
     * @brief solver of the reaction stages of PIROCK by a simplified Newton iteration on factorizations owned by the solver
     *
     * The stage 1 factorizes \f$M_K = I - aJ_R(t^n, K)\f$ and starts `nonlinear_solver::pirock_newton` from \f$K\f$ with it. From
     * the sixth correction on, the iteration factorizes \f$I - aJ_R(t, u_k)\f$ at the current iterate, in a second factorization
     * \f$M_k\f$. The stage 2 starts from the last factorization of the stage 1 (\f$M_K\f$, or \f$M_k\f$ if it was refreshed), and
     * follows the same rule. The value of \f$F_R\f$ kept for each stage is the last one computed, at the iterate before the last
     * correction (PR #107).
     *
     * Shampine's filter solves with the last factorization of the stages, as in PR #107: \f$M_K\f$, or \f$M_k\f$ if a stage
     * refreshed it. Each factorization analyzes the sparsity pattern once per solver, and again only if it changes.
     *
     * @tparam matrix_t               type of the Jacobian \f$J_R\f$, whose `linear_algebra` has a `factorization_type`
     * @tparam value_t                type of time
     * @tparam state_t                type of state
     * @tparam shampine_trick_enable_ true with Shampine's trick
     */
    template <typename matrix_t, typename value_t, typename state_t, bool shampine_trick_enable_>
    struct newton_reaction_solver<newton_kind::frozen, matrix_t, value_t, state_t, shampine_trick_enable_>
    {
        static constexpr bool shampine_trick_enable = shampine_trick_enable_;

        using matrix_linear_algebra_t = ::ponio::linear_algebra::linear_algebra<matrix_t>;
        using factorization_t         = typename matrix_linear_algebra_t::factorization_type;

        // factorizations held by the solver:
        // | name | matrix                       | role                                                    |
        // |------|------------------------------|---------------------------------------------------------|
        // | M_K  | $I - a J_R(t^n, K)$          | first matrix of the stage 1                             |
        // | M_k  | $I - a J_R(t, u_k)$          | matrix refreshed at the iterate $u_k$ of a stage        |
        factorization_t M_K;
        factorization_t M_k;
        bool refreshed        = false; ///< true if the iteration solves with M_k
        std::size_t n_refresh = 0;     ///< number of refreshed factorizations of the last stage

        /**
         * @brief solves \f$u - aF_R(t, u) = rhs\f$, keeps in @p f_R_u the last value of \f$F_R\f$
         *
         * @tparam stage index of the reaction stage: 1 factorizes \f$M_K = I - aJ_R(t^n, K)\f$, 2 starts from the last
         * factorization of the stage 1
         * @param f_R    reaction, with its Jacobian `df`
         * @param a      \f$\gamma\Delta t\f$
         * @param t      time of the stage
         * @param rhs    right-hand side, also the initial guess
         * @param u      solution
         * @param f_R_u  last value of \f$F_R\f$ computed by the nonlinear solver
         * @param n_eval counter of the evaluations of \f$F_R\f$
         */
        template <std::size_t stage, typename reaction_t>
        void
        solve( reaction_t& f_R, value_t a, value_t t, state_t const& rhs, state_t& u, state_t& f_R_u, std::size_t& n_eval )
        {
            static_assert( stage == 1 || stage == 2, "PIROCK has two reaction stages" );

            // g( u ) = u - a F_R( t, u ) - rhs
            auto g = [&]( state_t& v ) -> state_t
            {
                ++n_eval;
                f_R( t, v, f_R_u );

                return v - a * f_R_u - rhs;
            };

            if constexpr ( stage == 1 )
            {
                // M_K = I - a J_R( t^n, K ), the frozen matrix of the step
                M_K.factorize( matrix_linear_algebra_t::identity_minus( f_R.df( t, rhs ), a ) );
                refreshed = false;
            }
            // stage 2 starts from the factorization left by stage 1

            // M_k = I - a J_R( t, u_k ), refreshed at the iterate u_k
            n_refresh    = 0;
            auto refresh = [&]( state_t const& v ) -> void
            {
                ++n_refresh;
                M_k.factorize( matrix_linear_algebra_t::identity_minus( f_R.df( t, v ), a ) );
                refreshed = true;
            };

            // x = M^{-1} b, with M = M_k once refreshed, M_K before
            auto solve_M = [&]( state_t const& b ) -> state_t
            {
                if ( refreshed )
                {
                    return M_k.solve( b );
                }
                else // ! refreshed
                {
                    return M_K.solve( b );
                }
            };

            u = ::ponio::runge_kutta::nonlinear_solver::pirock_newton<value_t>( g, rhs, solve_M, refresh );
        }

        /**
         * @brief \f$M^{-k}x\f$ with Shampine's trick, \f$M\f$ the last factorization of the stages, \f$x\f$ otherwise
         *
         * @tparam k number of applications (1 or 2)
         * @param x   right-hand side
         * @param tmp temporary state
         * @param out result (with Shampine's trick)
         */
        template <std::size_t k>
        state_t const&
        filter( state_t& x, state_t& tmp, state_t& out )
        {
            static_assert( k == 1 || k == 2, "Shampine's filter is applied once or twice" );

            if constexpr ( shampine_trick_enable )
            {
                // The filter follows PR #107: M is the last factorization of the stages, M_k if refreshed, M_K otherwise, so
                // J_R depends on the number of Newton corrections. Fixing J_R at ( t^n, K ) is an open point (WP9).
                factorization_t const& M = refreshed ? M_k : M_K;

                if constexpr ( k == 1 )
                {
                    // out = M^{-1} x
                    out = M.solve( x );
                }
                else // k == 2
                {
                    // tmp = M^{-1} x
                    // out = M^{-1} tmp = M^{-2} x
                    tmp = M.solve( x );
                    out = M.solve( tmp );
                }

                return out;
            }
            else // ! shampine_trick_enable
            {
                return x;
            }
        }
    };

    namespace detail
    {
        template <typename reaction_t, typename shampine_t, typename value_t, typename state_t>
        struct reaction_solver_for
        {
            static_assert( is_zero_v<reaction_t>,
                "PIROCK solves the reaction implicitly: the reaction must be an operator problem (f_t) or have a Jacobian (df)" );

            using type = no_reaction_solver;
        };

        template <typename reaction_t, typename shampine_t, typename value_t, typename state_t>
            requires( !is_zero_v<reaction_t> && ::ponio::detail::problem_operator<reaction_t, value_t> )
        struct reaction_solver_for<reaction_t, shampine_t, value_t, state_t>
        {
            using type = operator_reaction_solver<reaction_t, shampine_t, value_t, state_t>;
        };

        template <typename reaction_t, typename shampine_t, typename value_t, typename state_t>
            requires( !is_zero_v<reaction_t> && !::ponio::detail::problem_operator<reaction_t, value_t>
                      && ::ponio::detail::problem_jacobian<reaction_t, value_t, state_t> )
        struct reaction_solver_for<reaction_t, shampine_t, value_t, state_t>
        {
            using matrix_t = std::decay_t<decltype( std::declval<reaction_t&>().df( std::declval<value_t>(), std::declval<state_t&>() ) )>;
            using kind_t   = std::conditional_t<::ponio::linear_algebra::has_factorization<matrix_t, state_t, value_t>,
                newton_kind::frozen,
                newton_kind::full>;

            using type = newton_reaction_solver<kind_t, matrix_t, value_t, state_t, is_shampine_trick_enabled_v<shampine_t>>;
        };
    } // namespace detail

    /**
     * @brief solver of the reaction stages chosen from the kind of reaction
     *
     * | reaction                                    | solver                                        |
     * |---------------------------------------------|-----------------------------------------------|
     * | `zero_operator` (no reaction)               | `no_reaction_solver`                          |
     * | operator problem (`f_t`, samurai)           | `operator_reaction_solver`                    |
     * | Jacobian (`df`), backend with factorization | `newton_reaction_solver<newton_kind::frozen>` |
     * | Jacobian (`df`), other backend              | `newton_reaction_solver<newton_kind::full>`   |
     *
     * @tparam reaction_t type of the reaction (without reference)
     * @tparam shampine_t Shampine's trick, or `no_shampine_trick`
     * @tparam value_t    type of time
     * @tparam state_t    type of state
     */
    template <typename reaction_t, typename shampine_t, typename value_t, typename state_t>
    using reaction_solver_t = typename detail::reaction_solver_for<std::remove_cvref_t<reaction_t>, shampine_t, value_t, state_t>::type;

    /**
     * @brief number of slots of the work array that a reaction solver takes from the method: `tmp` and `out` of Shampine's filter
     *
     * The solver of a problem is only known at the first step, but it is chosen among the solvers above, which all need these two
     * states with Shampine's trick and none without it (the filter is then the identity): the need is known from the trick alone.
     *
     * @tparam shampine_trick_enable true with Shampine's trick (and a reaction)
     */
    template <bool shampine_trick_enable>
    inline constexpr std::size_t reaction_solver_storage = shampine_trick_enable ? 2 : 0;

    /**
     * @brief holder of the reaction solver of a method, built at the first step
     *
     * The type of the reaction solver depends on the problem, which a method only knows at its first step: the solver is built
     * then, and kept for the next steps, so that its matrices and factorizations (and the analysis of a sparsity pattern) belong
     * to the method. A step with a problem of another type builds a new solver. A copy or a move starts without solver: the
     * matrices and factorizations are caches, rebuilt at each step, and two copies of a method never share them.
     */
    class reaction_solver_holder
    {
        struct holder_base
        {
            holder_base()                     = default;
            holder_base( holder_base const& ) = delete;
            holder_base( holder_base&& )      = delete;
            holder_base&
            operator=( holder_base const& ) = delete;
            holder_base&
            operator=( holder_base&& ) = delete;
            virtual ~holder_base()     = default;
        };

        template <typename solver_t>
        struct holder final : holder_base
        {
            solver_t solver;

            template <typename... args_t>
            explicit holder( args_t&&... args )
                : solver( std::forward<args_t>( args )... )
            {
            }
        };

        std::unique_ptr<holder_base> held;

      public:

        reaction_solver_holder() = default;

        /**
         * @brief Copy constructor: the copy starts without solver
         */
        reaction_solver_holder( reaction_solver_holder const& )
            : reaction_solver_holder()
        {
        }

        /**
         * @brief Move constructor: the new object starts without solver
         */
        reaction_solver_holder( reaction_solver_holder&& ) noexcept
            : reaction_solver_holder()
        {
        }

        /**
         * @brief Copy assignment: drops the solver of this object
         */
        reaction_solver_holder&
        operator=( reaction_solver_holder const& )
        {
            held.reset();
            return *this;
        }

        /**
         * @brief Move assignment: drops the solver of this object
         */
        reaction_solver_holder&
        operator=( reaction_solver_holder&& ) noexcept
        {
            held.reset();
            return *this;
        }

        ~reaction_solver_holder() = default;

        /**
         * @brief the solver of type @p solver_t, built from @p args if this object holds no solver of this type
         *
         * @tparam solver_t type of the solver
         * @param args arguments of the constructor of the solver, used only to build it
         */
        template <typename solver_t, typename... args_t>
        solver_t&
        get( args_t&&... args )
        {
            if ( auto* h = dynamic_cast<holder<solver_t>*>( held.get() ); h != nullptr )
            {
                return h->solver;
            }

            auto h          = std::make_unique<holder<solver_t>>( std::forward<args_t>( args )... );
            solver_t& built = h->solver;
            held            = std::move( h );

            return built;
        }
    };

} // namespace ponio::runge_kutta::stabilized
