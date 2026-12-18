// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

// NOLINTBEGIN(misc-include-cleaner)

#include <concepts>
#include <cstddef>
#include <type_traits>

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
     * @brief concept of the solver of the implicit reaction stages of PIROCK
     *
     * A solver is built for one step, with \f$a = \gamma\Delta t\f$, the time \f$t^n\f$ and the grafted stage \f$K\f$:
     *
     * - `solve<stage>( t, rhs, u, f_R_u )` solves \f$u - aF_R(t, u) = rhs\f$ from the initial guess \f$rhs\f$, and leaves in `f_R_u`
     *   the last value of \f$F_R\f$ computed by the solver (stage 1 starts the frozen Jacobian of the step, stage 2 reuses it);
     * - `filter<k>( x, tmp, out )` returns \f$(I - aJ_R)^{-k}x\f$ (Shampine's trick, \f$J_R\f$ the Jacobian of \f$F_R\f$ at
     *   \f$(t^n, K)\f$), computed in `out` with the temporary `tmp`, or \f$x\f$ itself without Shampine's trick.
     *
     * @tparam solver_t type to test
     * @tparam value_t  type of time
     * @tparam state_t  type of state
     */
    template <typename solver_t, typename value_t, typename state_t>
    concept reaction_solver = requires( solver_t s, value_t t, state_t const& rhs, state_t& u, state_t& f_R_u, state_t& x ) {
                                  s.template solve<1>( t, rhs, u, f_R_u );
                                  s.template solve<2>( t, rhs, u, f_R_u );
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

        template <std::size_t stage, typename value_t, typename state_t>
        void
        solve( value_t, state_t const&, state_t&, state_t& ) = delete;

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
     * The code of PR #107, as is: each stage is solved by `operator_algebra::solve`, then \f$F_R\f$ is evaluated at the solution.
     * Shampine's trick builds and solves its own system \f$I - aJ_R\f$, with \f$J_R\f$ the operator at \f$t^n\f$, from \f$K\f$.
     *
     * @tparam reaction_t type of the reaction operator
     * @tparam shampine_t type of Shampine's trick (`no_shampine_trick` without it)
     * @tparam value_t    type of time
     * @tparam state_t    type of state
     */
    template <typename reaction_t, typename shampine_t, typename value_t, typename state_t>
    struct operator_reaction_solver
    {
        static constexpr bool shampine_trick_enable = !std::same_as<shampine_t, no_shampine_trick>;

        reaction_t& f_R;
        shampine_t& shampine;
        value_t a;           ///< \f$\gamma\Delta t\f$
        value_t t_n;         ///< \f$t^n\f$, time of the operator of Shampine's trick
        state_t& K;          ///< \f$K = u^{(s-2+\ell)}\f$, initial guess of Shampine's trick
        std::size_t& n_eval; ///< evaluations of \f$F_R\f$

        /**
         * @brief solves \f$u - aF_R(t, u) = rhs\f$ and evaluates \f$F_R(t, u)\f$
         *
         * @tparam stage index of the reaction stage (1 or 2), without effect for an operator
         * @param t     time of the stage
         * @param rhs   right-hand side, also the initial guess
         * @param u     solution
         * @param f_R_u \f$F_R(t, u)\f$
         */
        template <std::size_t stage>
        void
        solve( value_t t, state_t const& rhs, state_t& u, state_t& f_R_u )
        {
            using operator_algebra_t = ::ponio::linear_algebra::operator_algebra<state_t>;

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
         * @brief \f$(I - aJ_R)^{-k}x\f$ with Shampine's trick, \f$x\f$ otherwise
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
            if constexpr ( shampine_trick_enable )
            {
                shampine.template operator()<k>( a, f_R.f_t( t_n ), K, x, tmp, out );

                return out;
            }
            else // ! shampine_trick_enable
            {
                return x;
            }
        }
    };

    /**
     * @brief solver of the reaction stages of PIROCK for a reaction given with its Jacobian (`implicit_problem`)
     *
     * The code of PR #107, as is. With a backend that factorizes a matrix once for several solves (`identity_minus`, `factorize`,
     * `solve_factorized` of `linear_algebra`), the stages are solved by `nonlinear_solver::pirock_newton`: the first stage factorizes
     * \f$I - aJ_R(t^n, K)\f$, the second one starts from the last factorization of the first one, and both refactorize at the
     * current iterate from the sixth correction on. Otherwise, the stages are solved by `nonlinear_solver::newton`. In both cases
     * the value of \f$F_R\f$ kept for the stage is the last one computed, at the iterate before the last correction.
     *
     * Shampine's trick applies the factorization left by the reaction stages (`initialize()`, `apply<k>`, `finalize()`).
     *
     * @tparam reaction_t type of the reaction problem
     * @tparam shampine_t type of Shampine's trick (`no_shampine_trick` without it)
     * @tparam value_t    type of time
     * @tparam state_t    type of state
     */
    template <typename reaction_t, typename shampine_t, typename value_t, typename state_t>
    struct newton_reaction_solver
    {
        static constexpr bool shampine_trick_enable = !std::same_as<shampine_t, no_shampine_trick>;

        using matrix_t = std::decay_t<decltype( std::declval<reaction_t&>().df( std::declval<value_t>(), std::declval<state_t&>() ) )>;
        using matrix_linear_algebra_t = ::ponio::linear_algebra::linear_algebra<matrix_t>;

        static constexpr bool can_reuse_factorization = requires( matrix_t const& matrix, state_t const& rhs ) {
                                                            matrix_linear_algebra_t::identity_minus( matrix, value_t{} );
                                                            matrix_linear_algebra_t::factorize( matrix );
                                                            matrix_linear_algebra_t::solve_factorized( rhs );
                                                        };

        reaction_t& f_R;
        shampine_t& shampine;
        value_t a;           ///< \f$\gamma\Delta t\f$
        value_t t_n;         ///< \f$t^n\f$
        state_t& K;          ///< \f$K = u^{(s-2+\ell)}\f$
        std::size_t& n_eval; ///< evaluations of \f$F_R\f$

        /**
         * @brief solves \f$u - aF_R(t, u) = rhs\f$, keeps in @p f_R_u the last value of \f$F_R\f$
         *
         * @tparam stage index of the reaction stage: 1 factorizes \f$I - aJ_R(t, rhs)\f$, 2 reuses the last factorization
         * @param t     time of the stage
         * @param rhs   right-hand side, also the initial guess
         * @param u     solution
         * @param f_R_u last value of \f$F_R\f$ computed by the nonlinear solver
         */
        template <std::size_t stage>
        void
        solve( value_t t, state_t const& rhs, state_t& u, state_t& f_R_u )
        {
            static_assert( stage == 1 || stage == 2, "PIROCK has two reaction stages" );

            // g( u ) = u - a F_R( t, u ) - rhs
            auto g = [&]( state_t& v ) -> state_t
            {
                ++n_eval;
                f_R( t, v, f_R_u );

                return v - a * f_R_u - rhs;
            };

            if constexpr ( can_reuse_factorization )
            {
                // M = I - a J_R( t, v ), factorized
                auto refactorize = [&]( state_t const& v ) -> void
                {
                    matrix_t const stage_matrix = matrix_linear_algebra_t::identity_minus( f_R.df( t, v ), a );
                    matrix_linear_algebra_t::factorize( stage_matrix );
                };

                if constexpr ( stage == 1 )
                {
                    // the frozen Jacobian of the step, at the initial guess K
                    refactorize( rhs );
                }
                // stage 2 starts from the factorization left by stage 1

                u = ::ponio::runge_kutta::nonlinear_solver::pirock_newton<value_t, state_t, matrix_t>( g, rhs, refactorize );
            }
            else // ! can_reuse_factorization
            {
                auto const identity = matrix_linear_algebra_t::identity( rhs );

                // dg( u ) = I - a J_R( t, u )
                auto dg = [&]( state_t& v ) -> matrix_t
                {
                    return identity - a * f_R.df( t, v );
                };

                u = ::ponio::runge_kutta::nonlinear_solver::newton<value_t>( g,
                    dg,
                    rhs,
                    matrix_linear_algebra_t::solver,
                    ::ponio::default_config::newton_tolerance,
                    ::ponio::default_config::newton_max_iterations );
            }
        }

        /**
         * @brief \f$(I - aJ_R)^{-k}x\f$ with Shampine's trick (factorization left by the reaction stages), \f$x\f$ otherwise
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
            if constexpr ( shampine_trick_enable )
            {
                shampine.initialize();
                shampine.template apply<k>( x, tmp, out );
                shampine.finalize();

                return out;
            }
            else // ! shampine_trick_enable
            {
                return x;
            }
        }
    };

    /**
     * @brief solver of the reaction stages of one step of PIROCK, chosen from the kind of reaction
     *
     * @param f_R      reaction: `zero_operator` (no reaction), an operator problem (`f_t`) or a problem with a Jacobian (`df`)
     * @param shampine Shampine's trick, or `no_shampine_trick`
     * @param a        \f$\gamma\Delta t\f$
     * @param t_n      \f$t^n\f$
     * @param K        grafted stage \f$K\f$
     * @param n_eval   counter of the evaluations of \f$F_R\f$
     */
    template <typename reaction_t, typename shampine_t, typename value_t, typename state_t>
    auto
    make_reaction_solver( reaction_t& f_R, shampine_t& shampine, value_t a, value_t t_n, state_t& K, std::size_t& n_eval )
    {
        using problem_t = std::remove_cvref_t<reaction_t>;

        if constexpr ( is_zero_v<problem_t> )
        {
            return no_reaction_solver{};
        }
        else if constexpr ( ::ponio::detail::problem_operator<problem_t, value_t> )
        {
            return operator_reaction_solver<reaction_t, shampine_t, value_t, state_t>{ f_R, shampine, a, t_n, K, n_eval };
        }
        else
        {
            static_assert( ::ponio::detail::problem_jacobian<problem_t, value_t, state_t>,
                "PIROCK solves the reaction implicitly: the reaction must be an operator problem (f_t) or have a Jacobian (df)" );

            return newton_reaction_solver<reaction_t, shampine_t, value_t, state_t>{ f_R, shampine, a, t_n, K, n_eval };
        }
    }

} // namespace ponio::runge_kutta::stabilized
