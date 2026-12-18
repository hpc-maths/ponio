// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <array>
#include <cassert>
#include <cstddef>
#include <tuple>
#include <type_traits>

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief true when the views of the work array check, at compile time, that two bricks active at the same time share no slot
     *
     * Set by the macro `PONIO_DEBUG_WORKSPACE` (`-DPONIO_DEBUG_WORKSPACE`), which also checks the index of `work_view::operator[]`.
     */
#ifdef PONIO_DEBUG_WORKSPACE
    inline constexpr bool debug_workspace = true;
#else
    inline constexpr bool debug_workspace = false;
#endif

    /**
     * @brief view on the slots \f$[\mathrm{offset}, \mathrm{offset} + N)\f$ of the work array of a method
     *
     * The work array `U` of a stabilized method (`std::array<state_t, N_storage>`) is shared by its bricks: the spectral radius
     * estimator, the Chebyshev sweep, the finishing procedure, the reaction solver. Each brick declares how many slots it needs and
     * receives a view on them, so that no brick writes an index of the array: the slot \f$k\f$ of a view is the slot
     * \f$\mathrm{offset} + k\f$ of the array. The offset and the size are known at compile time and a view holds a reference, so a
     * view costs nothing at run time.
     *
     * @tparam Offset  first slot of the view in the work array
     * @tparam N       number of slots of the view
     * @tparam array_t type of the work array
     */
    template <std::size_t Offset, std::size_t N, typename array_t>
    struct work_view
    {
        using state_t = std::remove_reference_t<decltype( std::declval<array_t&>()[0] )>;

        static constexpr std::size_t offset = Offset;
        static constexpr std::size_t size   = N;

        static_assert( Offset + N <= std::tuple_size_v<array_t>, "The view goes beyond the work array: N_storage is too small" );

        /**
         * @brief type of the view on the slots \f$[\mathrm{first}, \mathrm{first} + \mathrm{count})\f$ of this view
         */
        template <std::size_t first, std::size_t count>
        using sub_view = work_view<Offset + first, count, array_t>;

        array_t& storage; ///< the work array

        /**
         * @brief slot \f$k\f$ of the view, checked at compile time
         *
         * @tparam k index of the slot in the view
         */
        template <std::size_t k>
        state_t&
        slot() const
        {
            static_assert( k < N, "This slot is not in the view: the brick uses more slots than it declares" );

            return storage[Offset + k];
        }

        /**
         * @brief slot \f$i\f$ of the view, for a slot known at run time only (kept stages, user spectral radius estimator)
         *
         * @param i index of the slot in the view
         */
        state_t&
        operator[]( std::size_t i ) const
        {
            if constexpr ( debug_workspace )
            {
                assert( i < N && "This slot is not in the view" );
            }

            return storage[Offset + i];
        }

        /**
         * @brief view on the slots \f$[\mathrm{first}, \mathrm{first} + \mathrm{count})\f$ of this view
         *
         * @tparam first first slot of the sub-view in this view
         * @tparam count number of slots of the sub-view
         */
        template <std::size_t first, std::size_t count>
        sub_view<first, count>
        slots() const
        {
            static_assert( first + count <= N, "The sub-view is not in the view" );

            return { storage };
        }
    };

    /**
     * @brief slot \f$k\f$ of a view (see `work_view::slot`)
     *
     * @tparam k index of the slot in the view
     * @param view view on the work array
     */
    template <std::size_t k, std::size_t Offset, std::size_t N, typename array_t>
    auto&
    slot( work_view<Offset, N, array_t> const& view )
    {
        return view.template slot<k>();
    }

    /**
     * @brief view on the slots \f$[\mathrm{offset}, \mathrm{offset} + N)\f$ of a work array
     *
     * @tparam Offset first slot of the view
     * @tparam N      number of slots of the view
     * @param U work array, of at least \f$\mathrm{offset} + N\f$ slots
     */
    template <std::size_t Offset, std::size_t N, typename array_t>
    work_view<Offset, N, array_t>
    make_work_view( array_t& U )
    {
        return { U };
    }

    /**
     * @brief interval of slots \f$[\mathrm{offset}, \mathrm{offset} + \mathrm{size})\f$ of the work array
     */
    struct slot_interval
    {
        std::size_t offset; ///< first slot
        std::size_t size;   ///< number of slots

        /**
         * @brief true if the two intervals have a slot in common
         *
         * @param other other interval
         */
        [[nodiscard]] constexpr bool
        overlaps( slot_interval const& other ) const
        {
            return size > 0 && other.size > 0 && offset < other.offset + other.size && other.offset < offset + size;
        }
    };

    /**
     * @brief interval of the slots of a view
     *
     * @tparam view_t type of a view, `work_view<Offset, N, array_t>`
     */
    template <typename view_t>
    inline constexpr slot_interval interval_of = { std::remove_cvref_t<view_t>::offset, std::remove_cvref_t<view_t>::size };

    /**
     * @brief true if no two of the intervals have a slot in common
     *
     * @param intervals intervals of slots
     */
    template <std::size_t n>
    constexpr bool
    pairwise_disjoint( std::array<slot_interval, n> const& intervals )
    {
        for ( std::size_t i = 0; i < n; ++i )
        {
            for ( std::size_t j = i + 1; j < n; ++j )
            {
                if ( intervals[i].overlaps( intervals[j] ) )
                {
                    return false;
                }
            }
        }
        return true;
    }

    /**
     * @brief true if no two of the views have a slot in common
     *
     * @tparam views_t types of the views
     */
    template <typename... views_t>
    inline constexpr bool disjoint_views = pairwise_disjoint( std::array<slot_interval, sizeof...( views_t )>{ interval_of<views_t>... } );

    /**
     * @brief in debug mode (`PONIO_DEBUG_WORKSPACE`), checks at compile time that the views of bricks active at the same time share no
     * slot
     *
     * The views are given by their types: a brick builds its view where it uses it, as a temporary, so that the compiler sees through
     * it and keeps the work array as it would without views (a view stored in a local variable and captured by reference keeps the
     * array in memory, which changes the optimization of small states).
     *
     * @tparam views_t types of the views of the bricks active at the same time
     */
    template <typename... views_t>
    constexpr void
    check_disjoint()
    {
        if constexpr ( debug_workspace )
        {
            static_assert( disjoint_views<views_t...>, "Two bricks active at the same time share a slot of the work array" );
        }
    }

} // namespace ponio::runge_kutta::stabilized
