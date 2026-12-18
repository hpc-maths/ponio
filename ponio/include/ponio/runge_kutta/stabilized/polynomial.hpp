// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>

#include "../rock_coeff.hpp"

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief coefficients of the stage \f$j\f$ of a stabilized Runge-Kutta method
     *
     * Every family of ponio writes its stages as the three-term recurrence
     * \f[
     *   u^{(j)} = (1-\mu_j-\nu_j)u^{(0)} + \mu_j u^{(j-1)} + \nu_j u^{(j-2)} + \tilde{\mu}_j h F(u^{(j-1)}) + \tilde{\gamma}_j h F(u^{(0)})
     * \f]
     * with \f$u^{(-1)} = u^{(0)}\f$ and \f$h\f$ the step of the recurrence. The stage is \f$u^{(j)} = P_j(hF)u^{(0)}\f$ on a linear
     * problem, and the structure also carries \f$P_j'(0)\f$ (the abscissa of the stage) and \f$P_j''(0)\f$.
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t>
    struct stage_coefficients
    {
        value_t mu;      ///< \f$\mu_j\f$, coefficient of \f$u^{(j-1)}\f$ (\f$1-\nu_j\f$ for a family without \f$u^{(0)}\f$ term)
        value_t nu;      ///< \f$\nu_j\f$, coefficient of \f$u^{(j-2)}\f$
        value_t mu_t;    ///< \f$\tilde{\mu}_j\f$, coefficient of \f$hF(u^{(j-1)})\f$
        value_t gamma_t; ///< \f$\tilde{\gamma}_j\f$, coefficient of \f$hF(u^{(0)})\f$
        value_t c;       ///< \f$c_j = P_j'(0)\f$, abscissa of the stage
        value_t dd;      ///< \f$P_j''(0)\f$
    };

    /**
     * @brief family of stabilization polynomials
     *
     * A family gives a plan (number of stages and everything that depends on it) from a spectral radius or from a fixed number of
     * stages, and the coefficients of the stages of a plan. `recurrence( plan )` returns a generator whose `next()` gives the
     * coefficients of the stages \f$j = 1, 2, \dots\f$ in order, each in constant time. `coeffs`, `abscissa`, `dP0` and `ddP0` give
     * the same values for one stage.
     */
    template <typename poly_t>
    concept stabilized_polynomial = requires( poly_t const& poly,
        typename poly_t::plan_t const& plan,
        typename poly_t::value_t rho,
        typename poly_t::value_t& dt,
        std::size_t j ) {
                                        // clang-format off
        typename poly_t::value_t;
        typename poly_t::plan_t;
        { poly_t::id } -> std::convertible_to<std::string_view>;
        { poly_t::order } -> std::convertible_to<std::size_t>;
        { poly_t::uses_u0 } -> std::convertible_to<bool>;
        { plan.s } -> std::convertible_to<std::size_t>;
        { plan.degree } -> std::convertible_to<std::size_t>;
        { poly.plan( rho, dt ) } -> std::same_as<typename poly_t::plan_t>;
        { poly.plan( j ) } -> std::same_as<typename poly_t::plan_t>;
        { poly.recurrence( plan ).next() } -> std::same_as<stage_coefficients<typename poly_t::value_t>>;
        { poly.coeffs( plan, j ) } -> std::same_as<stage_coefficients<typename poly_t::value_t>>;
        { poly.abscissa( plan, j ) } -> std::same_as<typename poly_t::value_t>;
        { poly.dP0( plan, j ) } -> std::same_as<typename poly_t::value_t>;
        { poly.ddP0( plan, j ) } -> std::same_as<typename poly_t::value_t>;
                                        // clang-format on
                                    };

    namespace detail
    {
        /**
         * @brief random access to the coefficients of a family through its generator
         *
         * @tparam poly_t family of polynomials (CRTP)
         */
        template <typename poly_t>
        struct random_access_coefficients
        {
            /**
             * @brief coefficients of the stage \f$j \geq 1\f$
             *
             * @param plan plan of the step
             * @param j    index of the stage
             */
            template <typename plan_t>
            auto
            coeffs( plan_t const& plan, std::size_t j ) const
            {
                auto recurrence     = static_cast<poly_t const&>( *this ).recurrence( plan );
                auto coefficients_j = recurrence.next();
                for ( std::size_t k = 2; k <= j; ++k )
                {
                    coefficients_j = recurrence.next();
                }
                return coefficients_j;
            }

            /**
             * @brief abscissa \f$c_j = P_j'(0)\f$ of the stage \f$j\f$, \f$c_0 = 0\f$
             *
             * @param plan plan of the step
             * @param j    index of the stage
             */
            template <typename plan_t>
            auto
            abscissa( plan_t const& plan, std::size_t j ) const
            {
                using value_t = typename poly_t::value_t;
                return ( j == 0 ) ? static_cast<value_t>( 0. ) : coeffs( plan, j ).c;
            }

            /**
             * @brief \f$P_n'(0)\f$
             *
             * @param plan plan of the step
             * @param n    index of the stage
             */
            template <typename plan_t>
            auto
            dP0( plan_t const& plan, std::size_t n ) const
            {
                return abscissa( plan, n );
            }

            /**
             * @brief \f$P_n''(0)\f$
             *
             * @param plan plan of the step
             * @param n    index of the stage
             */
            template <typename plan_t>
            auto
            ddP0( plan_t const& plan, std::size_t n ) const
            {
                using value_t = typename poly_t::value_t;
                return ( n == 0 ) ? static_cast<value_t>( 0. ) : coeffs( plan, n ).dd;
            }
        };

        /**
         * @brief smallest number of stages \f$s \geq s_{min}\f$ whose stability interval \f$\ell_s\f$ contains \f$z\f$
         *
         * @param z      \f$\rho\Delta t\f$
         * @param s_min  smallest number of stages of the family
         * @param guess  first guess of \f$s\f$
         * @param bound  stability interval \f$\ell_s\f$, increasing with \f$s\f$
         */
        template <typename value_t, typename bound_t>
        std::size_t
        smallest_stable_degree( value_t z, std::size_t s_min, std::size_t guess, bound_t&& bound )
        {
            std::size_t s = std::max( s_min, guess );

            while ( s > s_min && bound( s - 1 ) >= z )
            {
                --s;
            }
            while ( bound( s ) < z )
            {
                ++s;
            }

            return s;
        }

        /**
         * @brief value of a Chebyshev polynomial of the first kind and of its two first derivatives
         *
         * @tparam value_t type of coefficients
         */
        template <typename value_t>
        struct chebyshev_value
        {
            value_t T;   ///< \f$T_j(x)\f$
            value_t dT;  ///< \f$T_j'(x)\f$
            value_t ddT; ///< \f$T_j''(x)\f$

            /**
             * @brief \f$T_0\f$, \f$T_0'\f$, \f$T_0''\f$
             */
            static chebyshev_value
            zero()
            {
                return { static_cast<value_t>( 1. ), static_cast<value_t>( 0. ), static_cast<value_t>( 0. ) };
            }

            /**
             * @brief \f$T_1\f$, \f$T_1'\f$, \f$T_1''\f$ at \f$x\f$
             *
             * @param x point of evaluation
             */
            static chebyshev_value
            one( value_t x )
            {
                return { x, static_cast<value_t>( 1. ), static_cast<value_t>( 0. ) };
            }

            /**
             * @brief \f$T_{j+1}\f$ and its derivatives at \f$x\f$ from the degrees \f$j\f$ and \f$j-1\f$, by the linear recurrences
             * \f$T_{j+1} = 2xT_j - T_{j-1}\f$, \f$T_{j+1}' = 2T_j + 2xT_j' - T_{j-1}'\f$, \f$T_{j+1}'' = 4T_j' + 2xT_j'' - T_{j-1}''\f$
             *
             * @param x   point of evaluation
             * @param t_j degree \f$j\f$
             * @param t_jm1 degree \f$j-1\f$
             */
            static chebyshev_value
            next( value_t x, chebyshev_value const& t_j, chebyshev_value const& t_jm1 )
            {
                return { static_cast<value_t>( 2. ) * x * t_j.T - t_jm1.T,
                    static_cast<value_t>( 2. ) * t_j.T + static_cast<value_t>( 2. ) * x * t_j.dT - t_jm1.dT,
                    static_cast<value_t>( 4. ) * t_j.dT + static_cast<value_t>( 2. ) * x * t_j.ddT - t_jm1.ddT };
            }

            /**
             * @brief \f$T_n\f$ and its derivatives at \f$x\f$
             *
             * @param n degree
             * @param x point of evaluation
             */
            static chebyshev_value
            of_degree( std::size_t n, value_t x )
            {
                if ( n == 0 )
                {
                    return zero();
                }

                chebyshev_value t_jm1 = zero();
                chebyshev_value t_j   = one( x );

                // for j=2, ..., n
                for ( std::size_t j = 2; j <= n; ++j )
                {
                    chebyshev_value const t_jp1 = next( x, t_j, t_jm1 );

                    t_jm1 = t_j;
                    t_j   = t_jp1;
                }

                return t_j;
            }
        };

        /**
         * @brief plan of a ROCK method: tabulated degree of the Chebyshev part and position of its coefficients
         */
        struct rock_plan
        {
            std::size_t s;           ///< number of stages of the method
            std::size_t degree;      ///< degree of the Chebyshev part, \f$s\f$ minus the stages of the finishing procedure
            std::size_t deg_index;   ///< index (from 1) of the degree in `ms`, `fp1`, `fp2`, `fpa`... (`mz` in ROCK)
            std::size_t start_index; ///< index (from 1) of the first coefficient of the degree in `recf` (`mr` in ROCK)
        };

        /**
         * @brief tabulated plan of degree \f$\geq\f$ `mdeg` (smallest tabulated degree above `mdeg`)
         *
         * @tparam rock_coeff_t tables of ROCK2 or ROCK4
         * @param mdeg          requested degree of the Chebyshev part
         * @param n_finish      number of stages of the finishing procedure
         */
        template <typename rock_coeff_t>
        rock_plan
        rock_tabulated_plan( std::size_t mdeg, std::size_t n_finish )
        {
            std::size_t deg_index   = 1;
            std::size_t start_index = 1;

            for ( std::size_t i = 0; i < rock_coeff_t::ms.size(); ++i )
            {
                deg_index = i + 1;
                if ( rock_coeff_t::ms[i] >= mdeg )
                {
                    break;
                }
                start_index += 2 * rock_coeff_t::ms[i] - 1;
            }

            std::size_t const degree = rock_coeff_t::ms[deg_index - 1];
            return { degree + n_finish, degree, deg_index, start_index };
        }

        /**
         * @brief plan of a fixed number of stages \f$s\f$ of a ROCK method
         *
         * @tparam rock_coeff_t tables of ROCK2 or ROCK4
         * @param s             number of stages
         * @param n_finish      number of stages of the finishing procedure
         * @param id            name of the method, for the error message
         * @throw std::invalid_argument if \f$s-\f$ `n_finish` is not a tabulated degree
         */
        template <typename rock_coeff_t>
        rock_plan
        rock_fixed_plan( std::size_t s, std::size_t n_finish, std::string_view id )
        {
            if ( s <= n_finish || std::ranges::find( rock_coeff_t::ms, s - n_finish ) == rock_coeff_t::ms.end() )
            {
                throw std::invalid_argument( std::string( id ) + ": " + std::to_string( s ) + " stages is not a tabulated number of stages (s-"
                                             + std::to_string( n_finish ) + " must be a degree of the table ms)" );
            }

            return rock_tabulated_plan<rock_coeff_t>( s - n_finish, n_finish );
        }

        /**
         * @brief generator of the coefficients of a ROCK method
         *
         * The stage \f$j\f$ is \f$u^{(j)} = (1+\kappa_j)u^{(j-1)} - \kappa_j u^{(j-2)} + \mu_j h F(u^{(j-1)})\f$, so
         * \f$\nu_j = -\kappa_j\f$ and \f$\tilde{\mu}_j = \mu_j\f$ (table `recf`). Beyond the degree of the plan, the recurrence
         * goes on with the `extension` table (`recf2` of ROCK2), if any. \f$P_j'(0)\f$ and \f$P_j''(0)\f$ follow the same
         * recurrence.
         *
         * @tparam value_t      type of coefficients
         * @tparam rock_coeff_t tables of ROCK2 or ROCK4
         * @tparam n_extension  number of stages tabulated beyond the degree
         */
        template <typename value_t, typename rock_coeff_t, std::size_t n_extension>
        struct rock_recurrence
        {
            rock_plan plan;
            std::size_t j  = 0;
            value_t c_jm1  = static_cast<value_t>( 0. );
            value_t c_jm2  = static_cast<value_t>( 0. );
            value_t dd_jm1 = static_cast<value_t>( 0. );
            value_t dd_jm2 = static_cast<value_t>( 0. );

            stage_coefficients<value_t>
            next()
            {
                ++j;

                value_t const zero = static_cast<value_t>( 0. );
                value_t const one  = static_cast<value_t>( 1. );

                value_t mu_j    = zero;
                value_t kappa_j = zero;

                if ( j == 1 )
                {
                    mu_j = rock_coeff_t::recf[plan.start_index - 1];
                }
                else if ( j <= plan.degree )
                {
                    mu_j    = rock_coeff_t::recf[plan.start_index + 2 * ( j - 2 )];
                    kappa_j = rock_coeff_t::recf[plan.start_index + 2 * ( j - 2 ) + 1];
                }
                else
                {
                    std::size_t const k = j - plan.degree;
                    if ( k > n_extension )
                    {
                        throw std::out_of_range( "stabilized polynomial: no coefficient tabulated this far beyond the degree" );
                    }
                    if constexpr ( n_extension > 0 )
                    {
                        mu_j    = rock_coeff_t::recf2[4 * ( plan.deg_index - 1 ) + 2 * ( k - 1 )];
                        kappa_j = rock_coeff_t::recf2[4 * ( plan.deg_index - 1 ) + 2 * ( k - 1 ) + 1];
                    }
                }

                // c_j = c_{j-1} + \kappa_j ( c_{j-1} - c_{j-2} ) + \mu_j
                // P_j''(0) = P_{j-1}''(0) + \kappa_j ( P_{j-1}''(0) - P_{j-2}''(0) ) + 2 \mu_j c_{j-1}
                value_t const c_j  = c_jm1 + kappa_j * ( c_jm1 - c_jm2 ) + mu_j;
                value_t const dd_j = dd_jm1 + kappa_j * ( dd_jm1 - dd_jm2 ) + static_cast<value_t>( 2. ) * mu_j * c_jm1;

                c_jm2  = c_jm1;
                c_jm1  = c_j;
                dd_jm2 = dd_jm1;
                dd_jm1 = dd_j;

                return { one + kappa_j, -kappa_j, mu_j, zero, c_j, dd_j };
            }
        };
    } // namespace detail

    /**
     * @brief family of the ROCK2 polynomials (Abdulle and Medovikov, 2001)
     *
     * The plan gives the degree \f$s-2\f$ of the Chebyshev part, chosen among the tabulated degrees `ms`. The finishing procedure
     * (two stages) is `rock2_finish`.
     *
     * @tparam _value_t type of coefficients
     */
    template <typename _value_t = double>
    struct rock2_poly : detail::random_access_coefficients<rock2_poly<_value_t>>
    {
        using value_t    = _value_t;
        using rock_coeff = ::ponio::runge_kutta::rock::rock2_coeff<value_t>;
        using plan_t     = detail::rock_plan;

        static constexpr std::string_view id                = "ROCK2";
        static constexpr std::size_t order                  = 2;
        static constexpr bool uses_u0                       = false;
        static constexpr std::size_t n_finish_stages        = 2;
        static constexpr std::size_t n_extension            = 2;
        static constexpr std::size_t max_stages             = 200;
        static constexpr value_t stability_offset           = static_cast<value_t>( 1.5 );
        static constexpr value_t default_stability_constant = static_cast<value_t>( 0.811 );

        value_t stability_constant; ///< \f$c\f$ in \f$s = \lceil\sqrt{(1.5 + \rho\Delta t)/c}\rceil\f$
        std::size_t s_min;          ///< smallest number of stages

        rock2_poly( value_t c = default_stability_constant, std::size_t s_min_ = 3 )
            : stability_constant( c )
            , s_min( s_min_ )
        {
        }

        /**
         * @brief plan from the spectral radius; above `max_stages` stages, \f$\Delta t\f$ is reduced
         *
         * @param rho spectral radius
         * @param dt  time step, reduced if needed
         */
        plan_t
        plan( value_t rho, value_t& dt ) const
        {
            auto mdeg = static_cast<std::size_t>( std::ceil( std::sqrt( ( stability_offset + dt * rho ) / stability_constant ) ) );
            if ( mdeg > max_stages )
            {
                mdeg = max_stages;
                dt   = static_cast<value_t>( 0.8 ) * ( static_cast<value_t>( mdeg * mdeg ) * stability_constant - stability_offset ) / rho;
            }

            mdeg = std::max( mdeg, s_min ) - n_finish_stages;

            return detail::rock_tabulated_plan<rock_coeff>( mdeg, n_finish_stages );
        }

        /**
         * @brief plan of \f$s\f$ stages
         *
         * @param s number of stages, \f$s-2\f$ must be a tabulated degree
         * @throw std::invalid_argument if \f$s-2\f$ is not a tabulated degree
         */
        plan_t
        plan( std::size_t s ) const
        {
            return detail::rock_fixed_plan<rock_coeff>( s, n_finish_stages, id );
        }

        /**
         * @brief generator of the coefficients of the stages \f$1, \dots, s-2\f$, then \f$s-1\f$ and \f$s\f$ (`recf2`)
         *
         * @param p plan of the step
         */
        auto
        recurrence( plan_t const& p ) const
        {
            return detail::rock_recurrence<value_t, rock_coeff, n_extension>{ p };
        }
    };

    /**
     * @brief family of the ROCK4 polynomials (Abdulle, 2002)
     *
     * The plan gives the degree \f$s-4\f$ of the Chebyshev part, chosen among the tabulated degrees `ms`. The finishing procedure
     * (four stages) is `rock4_finish`.
     *
     * @tparam _value_t type of coefficients
     */
    template <typename _value_t = double>
    struct rock4_poly : detail::random_access_coefficients<rock4_poly<_value_t>>
    {
        using value_t    = _value_t;
        using rock_coeff = ::ponio::runge_kutta::rock::rock4_coeff<value_t>;
        using plan_t     = detail::rock_plan;

        static constexpr std::string_view id                = "ROCK4";
        static constexpr std::size_t order                  = 4;
        static constexpr bool uses_u0                       = false;
        static constexpr std::size_t n_finish_stages        = 4;
        static constexpr std::size_t n_extension            = 0;
        static constexpr std::size_t max_stages             = 152;
        static constexpr value_t stability_offset           = static_cast<value_t>( 3. );
        static constexpr value_t default_stability_constant = static_cast<value_t>( 0.353 );

        value_t stability_constant; ///< \f$c\f$ in \f$s = \lfloor\sqrt{(3 + \rho\Delta t)/c}\rfloor + 1\f$
        std::size_t s_min;          ///< smallest number of stages

        rock4_poly( value_t c = default_stability_constant, std::size_t s_min_ = 5 )
            : stability_constant( c )
            , s_min( s_min_ )
        {
        }

        /**
         * @brief plan from the spectral radius; above `max_stages` stages, \f$\Delta t\f$ is reduced
         *
         * @param rho spectral radius
         * @param dt  time step, reduced if needed
         */
        plan_t
        plan( value_t rho, value_t& dt ) const
        {
            auto mdeg = static_cast<std::size_t>( ( std::sqrt( ( stability_offset + dt * rho ) / stability_constant ) ) ) + 1;
            if ( mdeg > max_stages )
            {
                mdeg = max_stages;
                dt   = static_cast<value_t>( 0.8 ) * ( static_cast<value_t>( mdeg * mdeg ) * stability_constant - stability_offset ) / rho;
            }

            mdeg = std::max( mdeg, s_min ) - n_finish_stages;

            return detail::rock_tabulated_plan<rock_coeff>( mdeg, n_finish_stages );
        }

        /**
         * @brief plan of \f$s\f$ stages
         *
         * @param s number of stages, \f$s-4\f$ must be a tabulated degree
         * @throw std::invalid_argument if \f$s-4\f$ is not a tabulated degree
         */
        plan_t
        plan( std::size_t s ) const
        {
            return detail::rock_fixed_plan<rock_coeff>( s, n_finish_stages, id );
        }

        /**
         * @brief generator of the coefficients of the stages \f$1, \dots, s-4\f$
         *
         * @param p plan of the step
         */
        auto
        recurrence( plan_t const& p ) const
        {
            return detail::rock_recurrence<value_t, rock_coeff, n_extension>{ p };
        }
    };

    /**
     * @brief plan of a Runge-Kutta-Chebyshev or Runge-Kutta-Legendre method
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t>
    struct closed_form_plan
    {
        std::size_t s;      ///< number of stages
        std::size_t degree; ///< degree of the polynomial, equal to \f$s\f$
        value_t w0;         ///< \f$\omega_0\f$ (1 for RKL)
        value_t w1;         ///< \f$\omega_1\f$
    };

    /**
     * @brief family of the first order Runge-Kutta-Chebyshev polynomials with damping \f$\varepsilon\f$
     *
     * \f$P_s(z) = T_s(\omega_0+\omega_1 z)/T_s(\omega_0)\f$ with \f$\omega_0 = 1+\varepsilon/s^2\f$, \f$\omega_1 =
     * T_s(\omega_0)/T_s'(\omega_0)\f$, \f$b_j = 1/T_j(\omega_0)\f$, and the stages
     * \f$u^{(j)} = \nu_j u^{(j-1)} + \kappa_j u^{(j-2)} + \mu_j h F(u^{(j-1)})\f$ with \f$\mu_1 = \omega_1/\omega_0\f$,
     * \f$\mu_j = 2\omega_1 b_j/b_{j-1}\f$, \f$\nu_j = 2\omega_0 b_j/b_{j-1}\f$, \f$\kappa_j = -b_j/b_{j-2}\f$.
     *
     * @tparam _value_t type of coefficients
     */
    template <typename _value_t = double>
    struct rkc1_poly : detail::random_access_coefficients<rkc1_poly<_value_t>>
    {
        using value_t = _value_t;
        using plan_t  = closed_form_plan<value_t>;
        using cheb_t  = detail::chebyshev_value<value_t>;

        static constexpr std::string_view id         = "RKC1";
        static constexpr std::size_t order           = 1;
        static constexpr bool uses_u0                = false;
        static constexpr std::size_t n_finish_stages = 0;
        static constexpr std::size_t s_min           = 1;
        static constexpr value_t default_eps         = static_cast<value_t>( 0.05 );

        value_t eps; ///< damping \f$\varepsilon\f$

        rkc1_poly( value_t eps_ = default_eps )
            : eps( eps_ )
        {
        }

        /**
         * @brief plan of \f$s\f$ stages
         *
         * @param s number of stages
         */
        plan_t
        plan( std::size_t s ) const
        {
            if ( s < s_min )
            {
                throw std::invalid_argument( "RKC1: the number of stages must be at least 1" );
            }

            value_t const w0 = static_cast<value_t>( 1. ) + eps / ( static_cast<value_t>( s ) * static_cast<value_t>( s ) );
            cheb_t const t_s = cheb_t::of_degree( s, w0 );
            value_t const w1 = t_s.T / t_s.dT;
            return { s, s, w0, w1 };
        }

        /**
         * @brief stability interval \f$\ell_s = 2\omega_0/\omega_1\f$
         *
         * @param s number of stages
         */
        value_t
        stability_bound( std::size_t s ) const
        {
            plan_t const p = plan( s );
            return static_cast<value_t>( 2. ) * p.w0 / p.w1;
        }

        /**
         * @brief plan of the smallest number of stages whose stability interval contains \f$\rho\Delta t\f$
         *
         * @param rho spectral radius
         * @param dt  time step (unchanged)
         */
        plan_t
        plan( value_t rho, value_t const& dt ) const
        {
            value_t const z     = std::abs( dt ) * rho;
            value_t const beta  = static_cast<value_t>( 2. ) - static_cast<value_t>( 4. ) * eps / static_cast<value_t>( 3. );
            auto const guess    = static_cast<std::size_t>( std::ceil( std::sqrt( z / beta ) ) );
            std::size_t const s = detail::smallest_stable_degree( z,
                s_min,
                guess,
                [this]( std::size_t m )
                {
                    return stability_bound( m );
                } );
            return plan( s );
        }

        /**
         * @brief generator of the coefficients
         */
        struct recurrence_t
        {
            plan_t plan;
            std::size_t j = 0;
            cheb_t t_jm1  = cheb_t::zero(); // T_{j-1}( \omega_0 ) once next() returned the stage j-1
            cheb_t t_jm2  = cheb_t::zero();
            value_t b_jm1 = static_cast<value_t>( 1. ); // b_0 = 1 / T_0 = 1
            value_t b_jm2 = static_cast<value_t>( 1. );

            stage_coefficients<value_t>
            next()
            {
                ++j;

                value_t const one  = static_cast<value_t>( 1. );
                value_t const zero = static_cast<value_t>( 0. );
                value_t const w0   = plan.w0;
                value_t const w1   = plan.w1;

                cheb_t const t_j  = ( j == 1 ) ? cheb_t::one( w0 ) : cheb_t::next( w0, t_jm1, t_jm2 );
                value_t const b_j = one / t_j.T;

                stage_coefficients<value_t> coefficients_j{};
                if ( j == 1 )
                {
                    // u^{(1)} = u^{(0)} + \mu_1 h F( u^{(0)} )
                    coefficients_j = { one, zero, w1 / w0, zero, w1 / w0, zero };
                }
                else
                {
                    value_t const mu_t_j = static_cast<value_t>( 2. ) * w1 * b_j / b_jm1;
                    value_t const mu_j   = static_cast<value_t>( 2. ) * w0 * b_j / b_jm1;
                    value_t const nu_j   = -b_j / b_jm2;

                    coefficients_j = { mu_j, nu_j, mu_t_j, zero, w1 * t_j.dT / t_j.T, w1 * w1 * t_j.ddT / t_j.T };
                }

                t_jm2 = t_jm1;
                t_jm1 = t_j;
                b_jm2 = b_jm1;
                b_jm1 = b_j;

                return coefficients_j;
            }
        };

        /**
         * @brief generator of the coefficients of the stages \f$1, \dots, s\f$
         *
         * @param p plan of the step
         */
        recurrence_t
        recurrence( plan_t const& p ) const
        {
            return recurrence_t{ p };
        }
    };

    /**
     * @brief family of the second order Runge-Kutta-Chebyshev polynomials with damping \f$\varepsilon\f$ (Sommeijer, Shampine and
     * Verwer, 1998)
     *
     * \f$P_j(z) = a_j + b_jT_j(\omega_0+\omega_1 z)\f$ with \f$\omega_0 = 1+\varepsilon/s^2\f$, \f$\omega_1 =
     * T_s'(\omega_0)/T_s''(\omega_0)\f$, \f$b_j = T_j''(\omega_0)/(T_j'(\omega_0))^2\f$ (\f$b_0 = b_1 = b_2\f$), \f$a_j =
     * 1-b_jT_j(\omega_0)\f$, and the coefficients \f$\mu_j = 2b_j\omega_0/b_{j-1}\f$, \f$\nu_j = -b_j/b_{j-2}\f$, \f$\tilde{\mu}_j =
     * 2b_j\omega_1/b_{j-1}\f$, \f$\tilde{\gamma}_j = -a_{j-1}\tilde{\mu}_j\f$, \f$\tilde{\mu}_1 = b_1\omega_1\f$. \f$T_j\f$ and its
     * derivatives come from their linear recurrences.
     *
     * @tparam _value_t type of coefficients
     */
    template <typename _value_t = double>
    struct rkc2_poly : detail::random_access_coefficients<rkc2_poly<_value_t>>
    {
        using value_t = _value_t;
        using plan_t  = closed_form_plan<value_t>;
        using cheb_t  = detail::chebyshev_value<value_t>;

        static constexpr std::string_view id         = "RKC2";
        static constexpr std::size_t order           = 2;
        static constexpr bool uses_u0                = true;
        static constexpr std::size_t n_finish_stages = 0;
        static constexpr std::size_t s_min           = 2;
        static constexpr value_t default_eps         = static_cast<value_t>( 2. / 13. );

        value_t eps; ///< damping \f$\varepsilon\f$

        rkc2_poly( value_t eps_ = default_eps )
            : eps( eps_ )
        {
        }

        /**
         * @brief plan of \f$s\f$ stages
         *
         * @param s number of stages
         */
        plan_t
        plan( std::size_t s ) const
        {
            if ( s < s_min )
            {
                throw std::invalid_argument( "RKC2: the number of stages must be at least 2" );
            }

            value_t const w0 = static_cast<value_t>( 1. ) + eps / static_cast<value_t>( s * s );
            cheb_t const t_s = cheb_t::of_degree( s, w0 );
            value_t const w1 = t_s.dT / t_s.ddT;
            return { s, s, w0, w1 };
        }

        /**
         * @brief stability interval \f$\ell_s = (1+\omega_0)/\omega_1\f$
         *
         * @param s number of stages
         */
        value_t
        stability_bound( std::size_t s ) const
        {
            plan_t const p = plan( s );
            return ( static_cast<value_t>( 1. ) + p.w0 ) / p.w1;
        }

        /**
         * @brief plan of the smallest number of stages whose stability interval contains \f$\rho\Delta t\f$
         *
         * @param rho spectral radius
         * @param dt  time step (unchanged)
         */
        plan_t
        plan( value_t rho, value_t const& dt ) const
        {
            value_t const z  = std::abs( dt ) * rho;
            auto const guess = static_cast<std::size_t>(
                std::ceil( std::sqrt( static_cast<value_t>( 1.5 ) * z + static_cast<value_t>( 1. ) ) ) );
            std::size_t const s = detail::smallest_stable_degree( z,
                s_min,
                guess,
                [this]( std::size_t m )
                {
                    return stability_bound( m );
                } );
            return plan( s );
        }

        /**
         * @brief generator of the coefficients
         */
        struct recurrence_t
        {
            plan_t plan;
            std::size_t j = 0;
            cheb_t t_jm1  = cheb_t::zero(); // T_{j-1}( \omega_0 ) once next() returned the stage j-1
            cheb_t t_jm2  = cheb_t::zero();
            value_t b_jm1 = static_cast<value_t>( 0. );
            value_t b_jm2 = static_cast<value_t>( 0. );

            stage_coefficients<value_t>
            next()
            {
                ++j;

                value_t const one  = static_cast<value_t>( 1. );
                value_t const zero = static_cast<value_t>( 0. );
                value_t const two  = static_cast<value_t>( 2. );
                value_t const w0   = plan.w0;
                value_t const w1   = plan.w1;

                stage_coefficients<value_t> coefficients_j{};
                cheb_t t_j = cheb_t::one( w0 );
                value_t b_j;

                if ( j == 1 )
                {
                    // b_0 = b_1 = b_2
                    cheb_t const t_2 = cheb_t::next( w0, t_j, t_jm1 );
                    b_j              = t_2.ddT / ( t_2.dT * t_2.dT );
                    b_jm1            = b_j;

                    // u^{(1)} = u^{(0)} + \tilde{\mu}_1 h F( u^{(0)} )
                    value_t const mu_t_1 = b_j * w1;
                    coefficients_j       = { one, zero, mu_t_1, zero, mu_t_1, zero };
                }
                else
                {
                    t_j = cheb_t::next( w0, t_jm1, t_jm2 );
                    b_j = t_j.ddT / ( t_j.dT * t_j.dT );

                    value_t const mu_j      = two * b_j / b_jm1 * w0;
                    value_t const nu_j      = -b_j / b_jm2;
                    value_t const mu_t_j    = two * b_j / b_jm1 * w1;
                    value_t const gamma_t_j = -( one - b_jm1 * t_jm1.T ) * mu_t_j;

                    coefficients_j = { mu_j, nu_j, mu_t_j, gamma_t_j, w1 * t_j.ddT / t_j.dT, b_j * w1 * w1 * t_j.ddT };
                }

                t_jm2 = t_jm1;
                t_jm1 = t_j;
                b_jm2 = b_jm1;
                b_jm1 = b_j;

                return coefficients_j;
            }
        };

        /**
         * @brief generator of the coefficients of the stages \f$1, \dots, s\f$
         *
         * @param p plan of the step
         */
        recurrence_t
        recurrence( plan_t const& p ) const
        {
            return recurrence_t{ p };
        }
    };

    /**
     * @brief family of the first order Runge-Kutta-Legendre polynomials (Meyer, Balsara and Aslam, 2014)
     *
     * \f$P_j(z) = L_j(1+\omega_1 z)\f$ with \f$\omega_1 = 2/(s^2+s)\f$ and \f$L_j\f$ the Legendre polynomials;
     * \f$\mu_j = (2j-1)/j\f$, \f$\nu_j = (1-j)/j\f$, \f$\tilde{\mu}_j = \mu_j\omega_1\f$, \f$c_j = (j^2+j)/(s^2+s)\f$.
     *
     * @tparam _value_t type of coefficients
     */
    template <typename _value_t = double>
    struct rkl1_poly : detail::random_access_coefficients<rkl1_poly<_value_t>>
    {
        using value_t = _value_t;
        using plan_t  = closed_form_plan<value_t>;

        static constexpr std::string_view id         = "RKL1";
        static constexpr std::size_t order           = 1;
        static constexpr bool uses_u0                = false;
        static constexpr std::size_t n_finish_stages = 0;
        static constexpr std::size_t s_min           = 1;

        /**
         * @brief plan of \f$s\f$ stages
         *
         * @param s number of stages
         */
        plan_t
        plan( std::size_t s ) const
        {
            if ( s < s_min )
            {
                throw std::invalid_argument( "RKL1: the number of stages must be at least 1" );
            }

            return { s, s, static_cast<value_t>( 1. ), static_cast<value_t>( 2. ) / static_cast<value_t>( s * s + s ) };
        }

        /**
         * @brief plan of the smallest number of stages whose stability interval \f$\ell_s = s^2+s\f$ contains \f$\rho\Delta t\f$
         *
         * @param rho spectral radius
         * @param dt  time step (unchanged)
         */
        plan_t
        plan( value_t rho, value_t const& dt ) const
        {
            value_t const z  = std::abs( dt ) * rho;
            auto const guess = static_cast<std::size_t>(
                std::ceil( ( std::sqrt( static_cast<value_t>( 1. ) + static_cast<value_t>( 4. ) * z ) - 1 ) / 2 ) );
            std::size_t const s = detail::smallest_stable_degree( z,
                s_min,
                guess,
                []( std::size_t m )
                {
                    return static_cast<value_t>( m * m + m );
                } );
            return plan( s );
        }

        /**
         * @brief generator of the coefficients
         */
        struct recurrence_t
        {
            plan_t plan;
            std::size_t j = 0;

            stage_coefficients<value_t>
            next()
            {
                ++j;

                std::size_t const s  = plan.s;
                value_t const s2ps   = static_cast<value_t>( s * s + s );
                value_t const mu_j   = static_cast<value_t>( 2 * j - 1 ) / static_cast<value_t>( j );
                value_t const nu_j   = ( 1 - static_cast<value_t>( j ) ) / static_cast<value_t>( j );
                value_t const mu_t_j = static_cast<value_t>( 2 * j - 1 ) / static_cast<value_t>( j ) * static_cast<value_t>( 2. ) / s2ps;
                value_t const c_j    = static_cast<value_t>( j * j + j ) / s2ps;
                // L_j''(1) = (j-1) j (j+1) (j+2) / 8
                value_t const dd_j = plan.w1 * plan.w1 * static_cast<value_t>( ( j - 1 ) * j * ( j + 1 ) * ( j + 2 ) )
                                   / static_cast<value_t>( 8. );

                return { mu_j, nu_j, mu_t_j, static_cast<value_t>( 0. ), c_j, dd_j };
            }
        };

        /**
         * @brief generator of the coefficients of the stages \f$1, \dots, s\f$
         *
         * @param p plan of the step
         */
        recurrence_t
        recurrence( plan_t const& p ) const
        {
            return recurrence_t{ p };
        }
    };

    /**
     * @brief family of the second order Runge-Kutta-Legendre polynomials (Meyer, Balsara and Aslam, 2014)
     *
     * \f$P_j(z) = a_j + b_jL_j(1+\omega_1 z)\f$ with \f$\omega_1 = 4/(s^2+s-2)\f$, \f$b_j = (j^2+j-2)/(2j(j+1))\f$ (\f$b_0 = b_1 =
     * 1/3\f$), \f$a_j = 1-b_j\f$, and the coefficients \f$\mu_j = (2j-1)b_j/(jb_{j-1})\f$, \f$\nu_j = -(j-1)b_j/(jb_{j-2})\f$,
     * \f$\tilde{\mu}_j = \mu_j\omega_1\f$, \f$\tilde{\gamma}_j = -a_{j-1}\tilde{\mu}_j\f$, \f$\tilde{\mu}_1 = b_1\omega_1\f$.
     *
     * @tparam _value_t type of coefficients
     */
    template <typename _value_t = double>
    struct rkl2_poly : detail::random_access_coefficients<rkl2_poly<_value_t>>
    {
        using value_t = _value_t;
        using plan_t  = closed_form_plan<value_t>;

        static constexpr std::string_view id         = "RKL2";
        static constexpr std::size_t order           = 2;
        static constexpr bool uses_u0                = true;
        static constexpr std::size_t n_finish_stages = 0;
        static constexpr std::size_t s_min           = 2;

        /**
         * @brief \f$b_j\f$
         *
         * @param j index of the stage
         */
        static value_t
        b( std::size_t j )
        {
            if ( j < 2 )
            {
                return static_cast<value_t>( 1. / 3. );
            }
            return static_cast<value_t>( j * j + j - 2 ) / static_cast<value_t>( 2 * j * ( j + 1 ) );
        }

        /**
         * @brief plan of \f$s\f$ stages
         *
         * @param s number of stages
         */
        plan_t
        plan( std::size_t s ) const
        {
            if ( s < s_min )
            {
                throw std::invalid_argument( "RKL2: the number of stages must be at least 2" );
            }

            return { s, s, static_cast<value_t>( 1. ), static_cast<value_t>( 4. ) / static_cast<value_t>( s * s + s - 2 ) };
        }

        /**
         * @brief plan of the smallest number of stages whose stability interval \f$\ell_s = (s^2+s-2)/2\f$ contains \f$\rho\Delta t\f$
         *
         * @param rho spectral radius
         * @param dt  time step (unchanged)
         */
        plan_t
        plan( value_t rho, value_t const& dt ) const
        {
            value_t const z  = std::abs( dt ) * rho;
            auto const guess = static_cast<std::size_t>(
                std::ceil( ( std::sqrt( static_cast<value_t>( 9. ) + static_cast<value_t>( 8. ) * z ) - 1 ) / 2 ) );
            std::size_t const s = detail::smallest_stable_degree( z,
                s_min,
                guess,
                []( std::size_t m )
                {
                    return static_cast<value_t>( m * m + m - 2 ) / static_cast<value_t>( 2. );
                } );
            return plan( s );
        }

        /**
         * @brief generator of the coefficients
         */
        struct recurrence_t
        {
            plan_t plan;
            std::size_t j = 0;

            stage_coefficients<value_t>
            next()
            {
                ++j;

                value_t const one   = static_cast<value_t>( 1. );
                value_t const zero  = static_cast<value_t>( 0. );
                value_t const w1    = plan.w1;
                std::size_t const s = plan.s;

                if ( j == 1 )
                {
                    // u^{(1)} = u^{(0)} + \tilde{\mu}_1 h F( u^{(0)} ), with c_1 = \omega_1 / 3
                    return { one, zero, b( 1 ) * w1, zero, w1 / static_cast<value_t>( 3. ), zero };
                }

                value_t const b_j       = b( j );
                value_t const mu_j      = static_cast<value_t>( 2 * j - 1 ) * b_j / ( static_cast<value_t>( j ) * b( j - 1 ) );
                value_t const nu_j      = -( static_cast<value_t>( j - 1 ) * b_j ) / ( static_cast<value_t>( j ) * b( j - 2 ) );
                value_t const mu_t_j    = mu_j * w1;
                value_t const gamma_t_j = -( one - b( j - 1 ) ) * mu_t_j;
                value_t const c_j       = static_cast<value_t>( j * j + j - 2 ) / static_cast<value_t>( s * s + s - 2 );
                // L_j''(1) = (j-1) j (j+1) (j+2) / 8
                value_t const dd_j = b_j * w1 * w1 * static_cast<value_t>( ( j - 1 ) * j * ( j + 1 ) * ( j + 2 ) )
                                   / static_cast<value_t>( 8. );

                return { mu_j, nu_j, mu_t_j, gamma_t_j, c_j, dd_j };
            }
        };

        /**
         * @brief generator of the coefficients of the stages \f$1, \dots, s\f$
         *
         * @param p plan of the step
         */
        recurrence_t
        recurrence( plan_t const& p ) const
        {
            return recurrence_t{ p };
        }
    };

} // namespace ponio::runge_kutta::stabilized
