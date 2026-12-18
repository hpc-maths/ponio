// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#pragma once

#include <array> // NOLINT(misc-include-cleaner)
#include <cmath>
#include <concepts>
#include <cstddef>
#include <numeric>
#include <ranges>
#include <tuple> // NOLINT(misc-include-cleaner)
#include <type_traits>
#include <utility>

#include "expressions/state.hpp"

namespace ponio::detail
{

#ifndef IN_DOXYGEN
    template <typename state_t>
    auto
    norm( state_t const& x )
    {
        using namespace std;
        return abs( x );
    }
#endif

    /**
     * @brief compute \f$L_2\f$ (Euclidean) norm of a container: \f$\sqrt{\sum_i x_i^2}\f$
     *
     * @tparam state_t type of computed value
     * @param x        container
     */
    template <typename state_t>
        requires std::ranges::range<state_t>
    auto
    norm( state_t const& x )
    {
        auto zero = static_cast<decltype( *std::begin( x ) )>( 0. );
        auto accu = std::accumulate( std::begin( x ),
            std::end( x ),
            zero,
            []( auto const& acc, auto const& xi )
            {
                using namespace std;
                return acc + abs( xi ) * abs( xi );
            } );

        using namespace std;
        return sqrt( accu );
    }

#ifndef IN_DOXYGEN
    template <typename state_t>
    auto
    norm_l1( state_t const& x )
    {
        using namespace std;
        return abs( x );
    }
#endif

    /**
     * @brief compute \f$L_1\f$ norm of a container: \f$\sum_i |x_i|\f$
     *
     * @tparam state_t type of computed value
     * @param x        container
     */
    template <typename state_t>
        requires std::ranges::range<state_t>
    auto
    norm_l1( state_t const& x )
    {
        auto zero = static_cast<decltype( *std::begin( x ) )>( 0. );
        auto accu = std::accumulate( std::begin( x ),
            std::end( x ),
            zero,
            []( auto const& acc, auto const& xi )
            {
                using namespace std;
                return acc + abs( xi );
            } );

        return accu;
    }

    /**
     * @brief Compute the mean absolute norm of a state: \f$\frac{1}{N}\sum_i |x_i|\f$
     *
     * For a container this is the \f$L_1\f$ norm divided by the number of degrees of
     * freedom \f$N\f$. For a scalar it reduces to the absolute value. Eigen-like
     * states are handled through their array interface.
     *
     * The overload taking @p n_dof is useful when the same state size is used
     * repeatedly, so callers can compute it once and avoid traversing the state
     * only to recover its size.
     *
     * @tparam state_t type of state
     * @param x state
     */
    template <typename state_t>
    auto
    mean_abs_norm( state_t const& x )
    {
        if constexpr ( std::ranges::range<state_t> )
        {
            auto const n_dof = std::ranges::distance( x );
            using value_t    = std::remove_cvref_t<decltype( *std::ranges::cbegin( x ) )>;

            return static_cast<value_t>( norm_l1( x ) ) / static_cast<value_t>( n_dof );
        }
        else if constexpr ( requires {
                                x.array().abs().sum();
                                x.size();
                            } )
        {
            auto const l1_norm = x.array().abs().sum();
            return l1_norm / static_cast<decltype( l1_norm )>( x.size() );
        }
        else
        {
            return norm_l1( x );
        }
    }

    /**
     * @brief Compute the mean absolute norm using a precomputed number of degrees of freedom.
     *
     * @tparam state_t   type of state
     * @tparam size_type type of the number of degrees of freedom
     * @param x     state
     * @param n_dof number of degrees of freedom \f$N\f$ of @p x
     */
    template <typename state_t, typename size_type>
    auto
    mean_abs_norm( state_t const& x, size_type n_dof )
    {
        if constexpr ( std::ranges::range<state_t> )
        {
            using value_t = std::remove_cvref_t<decltype( *std::ranges::cbegin( x ) )>;
            return static_cast<value_t>( norm_l1( x ) ) / static_cast<value_t>( n_dof );
        }
        else if constexpr ( requires { x.array().abs().sum(); } )
        {
            auto const l1_norm = x.array().abs().sum();
            return l1_norm / static_cast<decltype( l1_norm )>( n_dof );
        }
        else
        {
            using value_t = std::remove_cvref_t<decltype( norm_l1( x ) )>;
            return static_cast<value_t>( norm_l1( x ) ) / static_cast<value_t>( n_dof );
        }
    }

#ifndef IN_DOXYGEN
    template <typename state_t, typename value_t>
    auto
    error_estimate( state_t const& un, state_t const& unp1, state_t const& unp1bis, value_t a_tol, value_t r_tol )
    {
        using namespace std;
        return abs( ( unp1 - unp1bis ) / ( a_tol + r_tol * std::max( abs( un ), abs( unp1 ) ) ) );
    }
#endif

    /**
     * @brief compute an error \f[\sqrt{\frac{1}{N}\sum_i \left( \frac{|u^{n+1}_i - \tilde{u}^{n+1}_i|}{a_{tol}+ r_{tol} \max(|u^n_i|,
     * |u^{n+1}_i|)}\right)^2}\f]
     *
     * @tparam state_t type of computed value
     * @tparam value_t type of tolerances
     * @param un       state \f$u^n\f$
     * @param unp1     state \f$u^{n+1}\f$
     * @param unp1bis  state \f$\tilde{u}^{n+1}\f$
     * @param a_tol    absolute tolerance
     * @param r_tol    relative tolerance
     */
    template <typename state_t, typename value_t>
        requires std::ranges::range<state_t>
    auto
    error_estimate( state_t const& un, state_t const& unp1, state_t const& unp1bis, value_t a_tol, value_t r_tol )
    {
        auto it_unp1    = std::ranges::cbegin( unp1 );
        auto it_unp1bis = std::ranges::cbegin( unp1bis );
        auto last       = std::ranges::cend( un );

        auto n_elm = std::distance( std::ranges::cbegin( un ), last );

        // using value_t = std::remove_cvref_t<decltype( *it_unp1 )>;
        auto r = static_cast<value_t>( 0. );

        using namespace std;
        for ( auto it_un = std::ranges::cbegin( un ); it_un != last; ++it_un, ++it_unp1, ++it_unp1bis )
        {
            auto tmp = abs( *it_unp1 - *it_unp1bis ) / ( a_tol + r_tol * max( abs( *it_un ), abs( *it_unp1 ) ) );
            r += tmp * tmp;
        }

        return sqrt( ( 1. / static_cast<double>( n_elm ) ) * r );

        /*
        return std::sqrt(
          std::accumulate(
            std::cbegin(un), std::cend(un),
            [&it_unp1,&it_unp1bis]( auto r , auto uni ) mutable {
              return std::pow(
                  (*it_unp1 - *it_unp1bis++)/(1.0 + std::max(uni,*it_unp1++))
                , 2u );
            }
          )
        );
        */
    }

#ifndef IN_DOXYGEN
    template <typename state_t, typename value_t>
        requires( !std::ranges::range<state_t> && !requires( state_t const& state ) { state.array(); } )
    auto error_estimate_squared( state_t const& error, state_t const& un, state_t const& unp1, value_t a_tol, value_t r_tol )
    {
        using namespace std;

        auto const normalized_error = abs( error ) / ( a_tol + r_tol * max( abs( un ), abs( unp1 ) ) );

        return normalized_error * normalized_error;
    }
#endif

    /**
     * @brief Compute the mean squared normalized error \f[\frac{1}{N}\sum_i \left( \frac{|e_i|}{a_{tol}+ r_{tol} \max(|u^n_i|,
     * |u^{n+1}_i|)}\right)^2\f]
     *
     * Unlike error_estimate(), the error \f$e\f$ is given directly and the square root is not taken.
     *
     * @tparam state_t type of state
     * @tparam value_t type of tolerances
     * @param error    local error estimate
     * @param un       state \f$u^n\f$
     * @param unp1     state \f$u^{n+1}\f$
     * @param a_tol    absolute tolerance
     * @param r_tol    relative tolerance
     */
    template <typename state_t, typename value_t>
        requires std::ranges::range<state_t>
    auto
    error_estimate_squared( state_t const& error, state_t const& un, state_t const& unp1, value_t a_tol, value_t r_tol )
    {
        auto it_un   = std::ranges::cbegin( un );
        auto it_unp1 = std::ranges::cbegin( unp1 );
        auto last    = std::ranges::cend( error );

        auto n_elm = std::distance( std::ranges::cbegin( error ), last );

        value_t result = static_cast<value_t>( 0. );

        using namespace std;
        // for i=0, ..., N-1, with N = n_elm
        // result += ( |e_i| / ( a_{tol} + r_{tol} \max( |u^n_i|, |u^{n+1}_i| ) ) )^2
        for ( auto it_error = std::ranges::cbegin( error ); it_error != last; ++it_error, ++it_un, ++it_unp1 )
        {
            auto const normalized_error = abs( *it_error ) / ( a_tol + r_tol * max( abs( *it_un ), abs( *it_unp1 ) ) );

            result += normalized_error * normalized_error;
        }

        return result / static_cast<value_t>( n_elm );
    }

#ifndef IN_DOXYGEN
    template <typename state_t, typename value_t>
        requires( !std::ranges::range<state_t> && requires( state_t const& state ) { state.array(); } )
    auto error_estimate_squared( state_t const& error, state_t const& un, state_t const& unp1, value_t a_tol, value_t r_tol )
    {
        return error_estimate_squared( error.array(), un.array(), unp1.array(), a_tol, r_tol );
    }
#endif

    /**
     * @brief calls a function on each degree of freedom of an error estimate and of the two solutions around it
     *
     * A range is walked element by element, recursively, so that a range of ranges is flattened; a state with an `array()` interface
     * (Eigen) is walked through it; anything else is one degree of freedom.
     *
     * @tparam function_t type of the function, called as `fn( e_i, un_i, unp1_i )`
     * @tparam state_t    type of state
     * @param fn     function called on each degree of freedom
     * @param error  error estimate of the step
     * @param un     solution at \f$t^n\f$
     * @param unp1   solution at \f$t^{n+1}\f$
     */
    template <typename function_t, typename state_t>
    void
    for_each_dof( function_t&& fn, state_t const& error, state_t const& un, state_t const& unp1 )
    {
        if constexpr ( std::ranges::range<state_t> )
        {
            auto it_un   = std::ranges::cbegin( un );
            auto it_unp1 = std::ranges::cbegin( unp1 );
            auto last    = std::ranges::cend( error );

            for ( auto it_error = std::ranges::cbegin( error ); it_error != last; ++it_error, ++it_un, ++it_unp1 )
            {
                for_each_dof( fn, *it_error, *it_un, *it_unp1 );
            }
        }
        else if constexpr ( requires { error.array(); } )
        {
            auto const error_array = error.array();
            auto const un_array    = un.array();
            auto const unp1_array  = unp1.array();

            for_each_dof( fn, error_array, un_array, unp1_array );
        }
        else
        {
            fn( error, un, unp1 );
        }
    }

    // cppcheck-suppress-begin unusedFunction

    /**
     * @brief error estimate of a state, as the adaptive controllers consume it
     *
     * The default implementation walks the whole state, which is what the
     * degrees of freedom of the problem amount to for a contiguous container.
     * A state type whose storage also holds values that are not degrees of
     * freedom — the ghost cells of a mesh, for instance — specializes this
     * structure so that only the degrees of freedom weigh in the estimate.
     *
     * @tparam state_t type of state
     */
    template <typename state_t>
    struct error_algebra
    {
        /**
         * @brief squared normalized error, averaged over the degrees of freedom
         *
         * @param error  error estimate of the step
         * @param un     solution at \f$t^n\f$
         * @param unp1   solution at \f$t^{n+1}\f$
         * @param a_tol  absolute tolerance
         * @param r_tol  relative tolerance
         */
        template <typename value_t>
        static value_t
        estimate_squared( state_t const& error, state_t const& un, state_t const& unp1, value_t a_tol, value_t r_tol )
        {
            return static_cast<value_t>( error_estimate_squared( error, un, unp1, a_tol, r_tol ) );
        }

        /**
         * @brief calls a function on each degree of freedom, the building block of the error norms
         *
         * @param fn     function called as `fn( e_i, un_i, unp1_i )`
         * @param error  error estimate of the step
         * @param un     solution at \f$t^n\f$
         * @param unp1   solution at \f$t^{n+1}\f$
         */
        template <typename function_t>
        static void
        for_each_dof( function_t&& fn, state_t const& error, state_t const& un, state_t const& unp1 )
        {
            ::ponio::detail::for_each_dof( std::forward<function_t>( fn ), error, un, unp1 );
        }
    };

    // cppcheck-suppress-end unusedFunction

    template <typename state_t, typename value_t, typename ArrayA_t, typename ArrayB_t>
    concept tpl_inner_product_requirement = requires( ArrayA_t a, ArrayB_t b, state_t init, value_t mul_coeff, state_t output ) {
                                                output = init + mul_coeff * a[0] * b[0];
                                            };

    /* tpl_inner_product */
    template <typename state_t, typename value_t, typename ArrayA_t, typename ArrayB_t, std::size_t... Is>
        requires tpl_inner_product_requirement<state_t, value_t, ArrayA_t, ArrayB_t>
    constexpr void
    tpl_inner_product_impl( ArrayA_t const& a,
        ArrayB_t const& b,
        state_t const& init,
        [[maybe_unused]] value_t const& mul_coeff,
        state_t& output,
        std::index_sequence<Is...> )
    {
        output = ( init + ... + ( mul_coeff * ( a[Is] * b[Is] ) ) );
    }

    template <typename state_t, typename value_t, typename ArrayA_t, typename ArrayB_t, std::size_t... Is>
    constexpr void
    tpl_inner_product_impl( ArrayA_t const& a,
        ArrayB_t const& b,
        state_t const& init,
        [[maybe_unused]] value_t const& mul_coeff,
        state_t& output,
        std::index_sequence<Is...> )
    {
        expression::make_state( output ) = ( expression::make_state( init ) + ...
                                             + ( expression::make_scalar( mul_coeff )
                                                 * ( expression::make_scalar( a[Is] ) * expression::make_state( b[Is] ) ) ) );
    }

    /**
     * @brief inner product between two array from 0 to N
     *
     * @tparam N        number of elements to compute
     * @tparam state_t  type of computed value
     * @tparam value_t  type of coefficents
     * @tparam ArrayA_t type of first array
     * @tparam ArrayB_t type of second array
     *
     * @param a         first array
     * @param b         second array
     * @param init      starting value to add other values to
     * @param mul_coeff coefficient to multiply each multiplication of inner product
     * @param output    output to store result
     *
     * @details This function compute \f$\texttt{init} + \sum_{i=0}^N \texttt{mul_coeff}a_ib_i\f$ without loop thanks to template.
     */
    template <std::size_t N, typename state_t, typename value_t, typename ArrayA_t, typename ArrayB_t>
    constexpr void
    tpl_inner_product( ArrayA_t const& a, ArrayB_t const& b, state_t const& init, value_t const& mul_coeff, state_t& output )
    {
        tpl_inner_product_impl( a, b, init, mul_coeff, output, std::make_index_sequence<N>() );
    }

    /* init_fill_array */
    // first version with a value
    template <typename T, std::size_t... Is>
    constexpr std::array<std::remove_cvref_t<T>, sizeof...( Is )>
    init_fill_array_impl( T&& value, std::index_sequence<Is...> )
    {
        return { { ( static_cast<void>( Is ), std::forward<T>( value ) )... } };
    }

    /**
     * @brief fill an uninitialize array
     *
     * @tparam N size of array to fill
     * @tparam T type of stored value in array
     *
     * @param value value to fill in uninitialize array
     *
     * @code{,cpp}
     *   int i = 42;
     *   const std::array<int,8> arr = ponio::detail::init_fill_array<8>( i ); // all values of `arr` are `42`
     * @endcode
     *
     * @details `value` can also be an invokable object that take an unsigned integer and return type stored in array `T`.
     *
     * @code{,cpp}
     *   const std::array<int,8> arr = ponio::detail::init_fill_array<8>([](int i){ return i*i; }); // get {0,1,4,9,16,25,36,49}
     * @endcode
     *
     */
    template <std::size_t N, typename T>
    constexpr std::array<std::remove_cvref_t<T>, N>
    init_fill_array( T&& value ) // NOLINT(cppcoreguidelines-missing-std-forward)
    {
        return init_fill_array_impl( std::forward<T>( value ), std::make_index_sequence<N>() );
    }

    /* applyable_impl */
    // unpack tuple to test if `function_t` is invocable with types in tuple
    template <typename function_t, typename tuple_args_t, std::size_t... Is>
    constexpr bool
    applyable_impl( std::index_sequence<Is...> )
    {
        return std::invocable<function_t, std::tuple_element_t<Is, tuple_args_t>...>;
    }

    /**
     * @brief concept that specifies that a callable type `function_t` can be called with the unpacked `tuple_args_t` tuple
     *
     * @tparam function_t   type of callable
     * @tparam tuple_args_t type of tuple to unpack
     */
    template <typename function_t, typename tuple_args_t>
    concept applyable = applyable_impl<function_t, tuple_args_t>( std::make_index_sequence<std::tuple_size_v<tuple_args_t>>{} );

#ifndef IN_DOXYGEN
    // second version with a invocable parameter and its arguments
    template <typename Return_t, typename Function_t, typename TupleArgs_t, std::size_t... Is>
        requires applyable<Function_t, TupleArgs_t>
    constexpr std::array<Return_t, sizeof...( Is )>
    init_fill_array_impl( Function_t&& f, TupleArgs_t&& args, std::index_sequence<Is...> )
    {
        return { { ( static_cast<void>( Is ), std::apply( std::forward<Function_t>( f ), std::forward<TupleArgs_t>( args ) ) )... } };
    }

    /**
     * @brief fill an uninitialize array with a generator
     *
     * @tparam N size of array to fill
     * @tparam Function_t type of invocable object
     * @tparam Args       types of arguments to call Function_t
     *
     * @param f invocable object that need to get a `Args...` and return the value type of output array
     * @param args arguments of function `f`
     *
     * @code{,cpp}
     *   const std::array<int,8> arr = ponio::detail::init_fill_array<3>([](int i){ return i*i; }, 2); // get {4,4,4}
     * @endcode
     */
    template <std::size_t N, typename Function_t, typename... Args>
        requires std::invocable<Function_t, Args...>
    constexpr std::array<typename std::invoke_result_t<Function_t, Args...>, N>
    init_fill_array( Function_t&& f, Args&&... args )
    {
        return init_fill_array_impl<typename std::invoke_result_t<Function_t, Args...>>( std::forward<Function_t>( f ),
            std::forward_as_tuple( args... ),
            std::make_index_sequence<N>() );
    }
#endif

    template <typename Arithmetic, std::size_t... Is>
    constexpr Arithmetic
    power_impl( Arithmetic&& value, std::index_sequence<Is...> )
    {
        return ( static_cast<Arithmetic>( 1.0 ) * ... * ( static_cast<void>( Is ), std::forward<Arithmetic>( value ) ) );
    }

    /**
     * @brief return `Iexp` multiplication of `value` to make an efficient power function for integers
     *
     * @tparam Iexp exponent of expression
     * @tparam Arithmetic_t arithmetic type (need multiplication and `1` can be converted into this type)
     * @param value value to powered
     * @return constexpr Arithmetic_t \f$\texttt{value}^{\texttt{Iexp}}=1\times\underbrace{\texttt{value}\times\cdots\times
     * \texttt{value}}_{\texttt{Iexp}\ \text{times}}\f$ with \f$\texttt{Iexp}\in\mathbb{N}\f$ (could be equal to zero)
     *
     * @note if we remove condition \p Iexp could be equal to zero, we could remove the requirement `1` can be converted into
     * `Arithmetic_t`.
     */
    template <std::size_t Iexp, typename Arithmetic_t>
    constexpr Arithmetic_t
    power( Arithmetic_t value )
    {
        return power_impl( std::forward<Arithmetic_t>( value ), std::make_index_sequence<Iexp>() );
    }

    template <std::size_t N>
    struct string_constexpr
    {
        char value[N];

        constexpr string_constexpr( char const ( &str )[N] )
        {
            std::copy_n( str, N, value );
        }
    };

    // /**
    //  * @brief join id of a list of Butcher tableaus
    //  *
    //  * @tparam tableau_ts list of Butcher tableaus type
    //  */
    // template <typename... tableau_ts>
    // struct join_id
    // {
    //     using size       = std::integral_constant<std::size_t, ( tableau_ts::id.size() + ... + 0 )>;
    //     using c_str_type = std::array<char, size() + 1>;

    //     static constexpr c_str_type
    //     join_as_array() noexcept
    //     {
    //         c_str_type data{};

    //         auto append = [i = 0ul, &data]( auto const& id ) mutable
    //         {
    //             for ( auto character : id )
    //             {
    //                 data[i++] = character;
    //             }
    //         };

    //         ( append( tableau_ts::id ), ... );

    //         data[size()] = 0; // last character is null like c-string
    //         return data;
    //     }

    //     static constexpr c_str_type c_str = join_as_array();
    //     static constexpr std::string_view value{ c_str.data(), size() };
    // };

    // /**
    //  * @brief helper for join_id structure
    //  *
    //  * @tparam tableau_ts list of Butcher tableaus type
    //  */
    // template <typename... tableau_ts>
    // static constexpr auto join_id_v = join_id<tableau_ts...>::value;

    // /**
    //  * @brief just a classical separator in a constant expression variable
    //  *
    //  */
    // static constexpr std::string_view underscore = "_";

    // /**
    //  * @brief a simple separator for join_id structure
    //  *
    //  * @tparam sep string_view to use as separator
    //  */
    // template <std::string_view const& sep = underscore>
    // struct separator
    // {
    //     static constexpr std::string_view id = sep;
    // };

    /**
     * @brief conditional constexpr value
     *
     * @tparam expression   constant expression to evaluate
     * @tparam T            type of value
     * @tparam value_true   value if ``expression == true``
     * @tparam value_false  value if ``expression == false``
     *
     * This is similar to :code:`std::conditional_type` but with values
     */
    template <bool expression, typename T, T value_true, T value_false>
    struct conditional_value
    {
        using value_type                  = T;
        static constexpr value_type value = value_true;
    };

    template <typename T, T value_true, T value_false>
    struct conditional_value<false, T, value_true, value_false>
    {
        using value_type                  = T;
        static constexpr value_type value = value_false;
    };

    template <bool expression, typename T, T value_true, T value_false>
    constexpr T conditional_v = conditional_value<expression, T, value_true, value_false>::value;

    /**
     * @brief tells if a time step should stop exactly on a target time
     *
     * @tparam value_t type of time
     * @param tn       current time
     * @param dt       time step
     * @param target   target time
     * @return true if the step goes past the target, or stops short of it by less than a millionth of the time step
     *
     * @details The tolerance absorbs the rounding errors of accumulated time: ten steps of 0.1 end at 0.9999999999999999,
     * and without it an eleventh step of 1e-16 is taken to reach 1.
     */
    template <typename value_t>
    constexpr bool
    step_reaches( value_t tn, value_t dt, value_t target )
    {
        constexpr value_t relative_tolerance = 1e-6;
        return tn + dt * ( 1 + relative_tolerance ) >= target;
    }

    /**
     * @brief time of a solver, advanced by compensated (Kahan) summation of the time steps
     *
     * @tparam value_t type of time
     *
     * @details Adding the time steps one by one rounds each sum: after \f$n\f$ steps of \f$\Delta t\f$ the time is off by up to
     * \f$n\f$ units in the last place, \f$10^{-12}\f$ in relative value after 40 000 steps. The last step, shortened to stop on
     * the final time, takes this error into the duration covered by the steps. The compensation keeps the rounding error of
     * each sum and puts it back into the next one, so that the time stays within a few units in the last place of the exact sum
     * of the steps.
     */
    template <typename value_t>
    struct compensated_time
    {
        value_t compensation = 0; /**< rounding error of the last sum, put back into the next one */

        /**
         * @brief time after a call to a method
         *
         * @param tn       time before the call
         * @param dt       time step given to the method
         * @param t_method time given back by the method
         * @return \f$t^n + \Delta t\f$ by compensated summation if the method took the step \f$\Delta t\f$ (`t_method` is
         * `tn + dt`), @p tn if it rejected the step, and @p t_method otherwise (the compensation then restarts from zero)
         */
        value_t
        advance( value_t tn, value_t dt, value_t t_method )
        {
            // the method did not move the time: a rejected step of an adaptive method
            if ( t_method == tn )
            {
                return tn;
            }
            // the method moved the time by another step than dt (shortened inside the algorithm, as ROCK2 above 200 stages)
            if ( t_method != tn + dt )
            {
                compensation = 0;
                return t_method;
            }

            value_t const step = dt - compensation;
            value_t const t    = tn + step;
            compensation       = ( t - tn ) - step;
            return t;
        }

        /**
         * @brief restarts the compensation, when the time is set to an exact value
         */
        void
        reset()
        {
            compensation = 0;
        }
    };

    // some concepts
    template <typename T>
    concept has_identity_method = std::is_member_function_pointer_v<decltype( &T::identity )>;

    template <typename T, typename... Args>
    concept has_solver_method = std::is_member_function_pointer_v<decltype( &T::template solver<Args...> )>;

    template <typename T, typename... Args>
    concept has_newton_method = std::is_member_function_pointer_v<decltype( &T::template newton<Args...> )>;

    template <typename Problem_t, typename value_t>
    concept problem_operator = std::invocable<decltype( &Problem_t::f_t ), Problem_t, value_t>
                            || std::invocable<decltype( Problem_t::f_t ), value_t>;

    template <typename Problem_t, typename value_t, typename state_t>
    concept problem_jacobian = std::invocable<decltype( &Problem_t::df ), Problem_t, value_t, state_t>
                            || std::invocable<decltype( Problem_t::df ), value_t, state_t>;

    template <typename state_t>
    concept has_array_range = requires( state_t u ) { requires std::ranges::range<decltype( u.array() )>; };

} // namespace ponio::detail
