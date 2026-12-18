// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <array>
#include <concepts>
#include <cstddef>
#include <limits>
#include <tuple>
#include <type_traits>
#include <utility>

#include "../../problem.hpp"

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief absent operator: known at compile time, never called, never stored
     *
     * Its call operator is deleted, so that a call by mistake does not compile.
     */
    struct zero_operator
    {
        template <typename... args_t>
        void
        operator()( args_t&&... ) const = delete;
    };

    /**
     * @brief true if the operator is absent
     *
     * @tparam operator_t type of operator
     */
    template <typename operator_t>
    inline constexpr bool is_zero_v = std::same_as<std::remove_cvref_t<operator_t>, zero_operator>;

    /**
     * @brief operator split into a fast and a slow part (multirate methods)
     *
     * @tparam fast_t type of the fast operator
     * @tparam slow_t type of the slow operator
     */
    template <typename fast_t, typename slow_t>
    struct split_operator
    {
        fast_t fast;
        slow_t slow;
    };

    /**
     * @brief problem of a stabilized method, whose operators are named
     *
     * \f[
     *   \dot{u} = F_D(u) + F_R(u) + F_A(u)
     * \f]
     * with \f$F_D\f$ the diffusion, treated by the Chebyshev sweep, \f$F_R\f$ the reaction, treated implicitly, and \f$F_A\f$ the
     * advection, treated explicitly. An absent operator is a `zero_operator`. A member may be a reference, when the problem is a view
     * on the operators of another problem (see `as_stabilized_problem`).
     *
     * @tparam diffusion_t type of diffusion operator
     * @tparam reaction_t  type of reaction operator (`simple_problem`, `implicit_problem` or `implicit_operator_problem`)
     * @tparam advection_t type of advection operator
     */
    template <typename diffusion_t, typename reaction_t = zero_operator, typename advection_t = zero_operator>
    struct stabilized_problem
    {
        static constexpr bool is_stabilized_problem = true;
        static constexpr bool has_reaction          = !is_zero_v<reaction_t>;
        static constexpr bool has_advection         = !is_zero_v<advection_t>;

        diffusion_t diffusion;
        reaction_t reaction;
        advection_t advection;
    };

    /**
     * @brief concept of a `stabilized_problem`
     *
     * @tparam problem_t type to test
     */
    template <typename problem_t>
    concept is_stabilized_problem = std::remove_cvref_t<problem_t>::is_stabilized_problem;

    // --- TAGS -------------------------------------------------------------------

    /**
     * @brief kind of an operator in a `stabilized_problem`
     */
    enum class operator_role
    {
        diffusion,
        reaction,
        advection
    };

    /**
     * @brief operator tagged with its role, argument of `make_stabilized_problem`
     *
     * @tparam role       role of the operator
     * @tparam operator_t type of operator
     */
    template <operator_role role, typename operator_t>
    struct tagged_operator
    {
        static constexpr operator_role tagged_role = role;
        operator_t op;
    };

    /**
     * @brief tags an operator as the diffusion
     *
     * @param f operator \f$F_D\f$
     */
    template <typename operator_t>
    auto
    diffusion( operator_t&& f )
    {
        return tagged_operator<operator_role::diffusion, std::remove_cvref_t<operator_t>>{ std::forward<operator_t>( f ) };
    }

    /**
     * @brief tags an operator as the reaction
     *
     * @param f operator \f$F_R\f$
     */
    template <typename operator_t>
    auto
    reaction( operator_t&& f )
    {
        return tagged_operator<operator_role::reaction, std::remove_cvref_t<operator_t>>{ std::forward<operator_t>( f ) };
    }

    /**
     * @brief tags an operator as the advection
     *
     * @param f operator \f$F_A\f$
     */
    template <typename operator_t>
    auto
    advection( operator_t&& f )
    {
        return tagged_operator<operator_role::advection, std::remove_cvref_t<operator_t>>{ std::forward<operator_t>( f ) };
    }

    namespace detail
    {
        template <typename T>
        struct is_tagged_operator : std::false_type
        {
        };

        template <operator_role role, typename operator_t>
        struct is_tagged_operator<tagged_operator<role, operator_t>> : std::true_type
        {
        };

        /**
         * @brief number of tagged operators of a role
         */
        template <operator_role role, typename... tagged_t>
        inline constexpr std::size_t count_role = ( std::size_t{ 0 } + ... + ( std::remove_cvref_t<tagged_t>::tagged_role == role ? 1 : 0 ) );

        /**
         * @brief index of the first tagged operator of a role, or the number of tagged operators if there is none
         */
        template <operator_role role, typename... tagged_t>
        consteval std::size_t
        index_of_role()
        {
            constexpr std::array<operator_role, sizeof...( tagged_t )> roles = { std::remove_cvref_t<tagged_t>::tagged_role... };
            for ( std::size_t i = 0; i < roles.size(); ++i )
            {
                if ( roles[i] == role )
                {
                    return i;
                }
            }
            return roles.size();
        }

        /**
         * @brief operator of a role taken from the tagged operators, or `zero_operator` if there is none
         */
        template <operator_role role, typename tuple_t>
        auto
        take_role( tuple_t&& tagged )
        {
            constexpr std::size_t index = []<typename... tagged_t>( std::type_identity<std::tuple<tagged_t...>> )
            {
                return index_of_role<role, tagged_t...>();
            }( std::type_identity<std::remove_cvref_t<tuple_t>>{} );

            if constexpr ( index < std::tuple_size_v<std::remove_cvref_t<tuple_t>> )
            {
                return std::move( std::get<index>( tagged ).op );
            }
            else
            {
                return zero_operator{};
            }
        }
    } // namespace detail

    /**
     * @brief arguments of `make_stabilized_problem`: tagged operators with a diffusion, each role at most once
     *
     * @tparam tagged_t types of the arguments
     */
    template <typename... tagged_t>
    concept stabilized_problem_arguments = ( detail::is_tagged_operator<std::remove_cvref_t<tagged_t>>::value && ... )
                                        && detail::count_role<operator_role::diffusion, tagged_t...> == 1
                                        && detail::count_role<operator_role::reaction, tagged_t...> <= 1
                                        && detail::count_role<operator_role::advection, tagged_t...> <= 1;

    /**
     * @brief builds a `stabilized_problem` from tagged operators, in any order
     *
     * ```cpp
     * auto pb = make_stabilized_problem( advection( fa ), diffusion( fd ) ); // no reaction
     * ```
     *
     * The diffusion is required; each role is given at most once, otherwise the call does not compile.
     *
     * @param tagged operators tagged by `diffusion`, `reaction` and `advection`
     */
    template <typename... tagged_t>
        requires stabilized_problem_arguments<tagged_t...>
    auto
    make_stabilized_problem( tagged_t&&... tagged )
    {
        auto tuple = std::make_tuple( std::forward<tagged_t>( tagged )... );

        auto d = detail::take_role<operator_role::diffusion>( tuple );
        auto r = detail::take_role<operator_role::reaction>( tuple );
        auto a = detail::take_role<operator_role::advection>( tuple );

        return stabilized_problem<decltype( d ), decltype( r ), decltype( a )>{ std::move( d ), std::move( r ), std::move( a ) };
    }

    // --- ADAPTERS ---------------------------------------------------------------

    /**
     * @brief roles of the operators of a problem, given by the factory of a method
     */
    namespace roles
    {
        /**
         * @brief index of an absent operator
         */
        inline constexpr std::size_t absent = std::numeric_limits<std::size_t>::max();

        /**
         * @brief a callable alone is the diffusion: \f$\{D = f\}\f$ (ROCK, RKC, RKL)
         */
        struct single
        {
        };

        /**
         * @brief an `imex_problem` gives \f$\{D = \text{explicit part}, R = \text{implicit part}\}\f$
         */
        struct imex
        {
        };

        /**
         * @brief a `ponio::problem` whose operators are given by their indices
         *
         * @tparam d index of the diffusion
         * @tparam r index of the reaction, or `absent`
         * @tparam a index of the advection, or `absent`
         */
        template <std::size_t d, std::size_t r = absent, std::size_t a = absent>
        struct indexed
        {
            static constexpr std::size_t diffusion = d;
            static constexpr std::size_t reaction  = r;
            static constexpr std::size_t advection = a;
        };

        /**
         * @brief order RDA of PIROCK: `ponio::problem( fR, fD, fA )`
         */
        using rda = indexed<1, 0, 2>;

        /**
         * @brief order DA of PR #107: `ponio::problem( fD, fA )`
         */
        using da = indexed<0, absent, 1>;

        /**
         * @brief multirate methods of PR #109: `ponio::problem( f_fast, f_slow )` gives \f$\{D = \text{split\_operator}(f_F, f_S)\}\f$
         */
        struct multirate
        {
        };
    } // namespace roles

    /**
     * @brief operators that the roles of a factory can give besides the diffusion: the work array of a method is sized for them
     *
     * A `stabilized_problem` given to a method may hold fewer operators than its roles, not more.
     *
     * @tparam roles_t roles of the operators of a problem
     */
    template <typename roles_t>
    struct roles_capacity
    {
        static constexpr bool reaction  = false;
        static constexpr bool advection = false;
    };

    template <>
    struct roles_capacity<roles::imex>
    {
        static constexpr bool reaction  = true;
        static constexpr bool advection = false;
    };

    template <std::size_t d, std::size_t r, std::size_t a>
    struct roles_capacity<roles::indexed<d, r, a>>
    {
        static constexpr bool reaction  = r != roles::absent;
        static constexpr bool advection = a != roles::absent;
    };

    /**
     * @brief operator that counts its evaluations, or `zero_operator` if the operator is absent
     *
     * A call to an absent operator still does not compile.
     *
     * @param f      operator
     * @param n_eval counter of evaluations
     */
    template <typename operator_t>
    auto
    counted_operator( operator_t& f, std::size_t& n_eval )
    {
        if constexpr ( is_zero_v<operator_t> )
        {
            return zero_operator{};
        }
        else
        {
            return [&f, &n_eval]( auto t, auto& u, auto& du ) -> void
            {
                ++n_eval;
                f( t, u, du );
            };
        }
    }

    namespace detail
    {
        /**
         * @brief reference to the operator of index I of a `ponio::problem`, or `zero_operator` if it is absent
         */
        template <std::size_t I, typename problem_t>
        decltype( auto )
        operator_at( problem_t& pb )
        {
            if constexpr ( I == roles::absent )
            {
                return zero_operator{};
            }
            else
            {
                return std::get<I>( pb.system );
            }
        }
    } // namespace detail

    /**
     * @brief a `stabilized_problem` is already named: returns a view on it whatever the roles
     *
     * @param pb problem
     */
    template <typename problem_t, typename roles_t>
        requires is_stabilized_problem<problem_t>
    auto
    as_stabilized_problem( problem_t& pb, roles_t )
    {
        using d_t = decltype( pb.diffusion );
        using r_t = decltype( pb.reaction );
        using a_t = decltype( pb.advection );

        // a member that is already a reference is kept as is, an absent operator stays a `zero_operator`
        using d_ref_t = std::conditional_t<std::is_reference_v<d_t>, d_t, d_t&>;
        using r_ref_t = std::conditional_t<is_zero_v<r_t> || std::is_reference_v<r_t>, r_t, r_t&>;
        using a_ref_t = std::conditional_t<is_zero_v<a_t> || std::is_reference_v<a_t>, a_t, a_t&>;

        return stabilized_problem<d_ref_t, r_ref_t, a_ref_t>{ pb.diffusion, pb.reaction, pb.advection };
    }

    /**
     * @brief a callable alone is the diffusion
     *
     * @param f operator \f$F_D\f$
     */
    template <typename problem_t>
        requires( !is_stabilized_problem<problem_t> )
    auto as_stabilized_problem( problem_t& f, roles::single )
    {
        return stabilized_problem<problem_t&>{ f, zero_operator{}, zero_operator{} };
    }

    /**
     * @brief an `imex_problem` gives the diffusion (explicit part) and the reaction (implicit part)
     *
     * @param pb IMEX problem
     */
    template <typename explicit_t, typename implicit_t>
    auto
    as_stabilized_problem( ::ponio::imex_problem<explicit_t, implicit_t>& pb, roles::imex )
    {
        return stabilized_problem<explicit_t&, implicit_t&>{ pb.explicit_part, pb.implicit_part, zero_operator{} };
    }

    /**
     * @brief a `ponio::problem` whose operators are given by their indices
     *
     * @param pb problem
     */
    template <typename... callables_t, std::size_t d, std::size_t r, std::size_t a>
    auto
    as_stabilized_problem( ::ponio::problem<callables_t...>& pb, roles::indexed<d, r, a> )
    {
        static_assert( d < sizeof...( callables_t ), "The diffusion operator is not in the problem" );
        static_assert( r == roles::absent || r < sizeof...( callables_t ), "The reaction operator is not in the problem" );
        static_assert( a == roles::absent || a < sizeof...( callables_t ), "The advection operator is not in the problem" );

        using d_t = decltype( detail::operator_at<d>( pb ) );
        using r_t = decltype( detail::operator_at<r>( pb ) );
        using a_t = decltype( detail::operator_at<a>( pb ) );

        return stabilized_problem<d_t, r_t, a_t>{ detail::operator_at<d>( pb ), detail::operator_at<r>( pb ), detail::operator_at<a>( pb ) };
    }

    /**
     * @brief a `ponio::problem` of a fast and a slow operator gives a split diffusion
     *
     * @param pb problem
     */
    template <typename fast_t, typename slow_t>
    auto
    as_stabilized_problem( ::ponio::problem<fast_t, slow_t>& pb, roles::multirate )
    {
        using split_t = split_operator<fast_t&, slow_t&>;

        return stabilized_problem<split_t>{
            split_t{ std::get<0>( pb.system ), std::get<1>( pb.system ) },
            zero_operator{},
            zero_operator{}
        };
    }

    /**
     * @brief type of the view given by `as_stabilized_problem`
     *
     * @tparam problem_t type of problem
     * @tparam roles_t   roles of its operators
     */
    template <typename problem_t, typename roles_t>
    using stabilized_view_t = decltype( as_stabilized_problem( std::declval<problem_t&>(), roles_t{} ) );

} // namespace ponio::runge_kutta::stabilized
