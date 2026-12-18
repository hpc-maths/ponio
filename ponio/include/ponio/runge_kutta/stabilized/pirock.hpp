// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

// NOLINTBEGIN(misc-include-cleaner)

#include <concepts>
#include <cstddef>
#include <numbers>
#include <string_view>
#include <type_traits>

#include "../../detail.hpp"
#include "../../iteration_info.hpp"
#include "finish.hpp"
#include "polynomial.hpp"
#include "problem.hpp"
#include "reaction_solver.hpp"
#include "sweep.hpp"

// NOLINTEND(misc-include-cleaner)

namespace ponio::runge_kutta::stabilized
{
    // --- COEFFICIENTS OF A PIROCK METHOD ----------------------------------------

    /**
     * @brief coefficients of a method of type PIROCK built on a family of polynomials, with \f$\ell\f$ stages grafted after
     * \f$u^{(s-2)}\f$
     *
     * A family of polynomials alone does not make a method of type PIROCK: the order of the coupling, the stability of
     * \f$R(z_D, z_R, z_A)\f$ and the error estimator come from an analysis of the family. This trait gathers the coefficients of that
     * analysis; it is not defined by default, so that `pirock_finish` on a family without analysis does not compile. Only ROCK2 has one
     * (`pirock_coefficients<rock2_poly<value_t>, ell>`). A specialization gives:
     *
     * - `stability_constant` and `s_min`: the constant \f$c\f$ of \f$s = \sqrt{(1.5 + \rho\Delta t)/c}\f$ and the smallest number of
     *   stages, given to the family;
     * - `sigma( plan )`, `tau( plan )`: \f$\sigma\f$ and \f$\tau\f$ of the two-stage finishing procedure;
     * - `err_coefficient( plan )`: \f$\sigma(1 - \tau/\sigma^2)\f$, the coefficient of the embedded error of the diffusion;
     * - `graft_stage( plan )`: index \f$s-2+\ell\f$ of the grafted stage \f$K\f$;
     * - `dP0( poly, plan, n )`: \f$P_n'(0)\f$, from which \f$\alpha\f$ and \f$\beta\f$ are computed.
     *
     * The stages beyond the degree of the plan come from the recurrence of the family (`recf2` for ROCK2).
     *
     * @tparam poly_t family of polynomials
     * @tparam ell    number of stages grafted after \f$u^{(s-2)}\f$
     */
    template <typename poly_t, std::size_t ell>
    struct pirock_coefficients;

    /**
     * @brief true if a family of polynomials has the coefficients of a method of type PIROCK with \f$\ell\f$ grafted stages
     *
     * @tparam poly_t family of polynomials
     * @tparam ell    number of stages grafted after \f$u^{(s-2)}\f$
     */
    template <typename poly_t, std::size_t ell>
    concept has_pirock_coefficients = requires { sizeof( pirock_coefficients<poly_t, ell> ); };

    /**
     * @brief coefficients of PIROCK (Abdulle and Vilmart, 2013) on the ROCK2 polynomials
     *
     * With \f$\ell = 0\f$ the method is ROCK2.
     *
     * @tparam value_t type of coefficients
     * @tparam ell     number of stages grafted after \f$u^{(s-2)}\f$ (0, 1 or 2)
     */
    template <typename value_t, std::size_t ell>
    struct pirock_coefficients<rock2_poly<value_t>, ell>
    {
        using poly_t     = rock2_poly<value_t>;
        using plan_t     = typename poly_t::plan_t;
        using rock_coeff = typename poly_t::rock_coeff;

        static_assert( ell <= poly_t::n_extension, "The table recf2 of ROCK2 gives two stages beyond the degree: ell must be 0, 1 or 2" );

        // c = 0.432 for ell = 1 (PR #107), 0.811 otherwise
        static constexpr value_t stability_constant = ( ell == 1 ) ? static_cast<value_t>( 0.432 ) : poly_t::default_stability_constant;
        // ell = 0 is ROCK2
        static constexpr std::size_t s_min = ( ell == 0 ) ? 3 : 4;

        /**
         * @brief \f$\sigma\f$ (`fp1`)
         *
         * @param plan plan of the step
         */
        static value_t
        sigma( plan_t const& plan )
        {
            return rock_coeff::fp1[plan.deg_index - 1];
        }

        /**
         * @brief \f$\tau = \sigma\,\mathrm{fp2} + \sigma^2\f$
         *
         * @param plan plan of the step
         */
        static value_t
        tau( plan_t const& plan )
        {
            value_t const sigma_ = sigma( plan );
            return sigma_ * rock_coeff::fp2[plan.deg_index - 1] + sigma_ * sigma_;
        }

        /**
         * @brief \f$\sigma(1 - \tau/\sigma^2) = -\mathrm{fp2}\f$, tabulated
         *
         * @param plan plan of the step
         */
        static value_t
        err_coefficient( plan_t const& plan )
        {
            return -rock_coeff::fp2[plan.deg_index - 1];
        }

        /**
         * @brief index \f$s-2+\ell\f$ of the grafted stage \f$K\f$
         *
         * @param plan plan of the step
         */
        static std::size_t
        graft_stage( plan_t const& plan )
        {
            return plan.degree + ell;
        }

        /**
         * @brief \f$P_n'(0)\f$
         *
         * @param poly family of polynomials
         * @param plan plan of the step
         * @param n    index of the stage
         */
        static value_t
        dP0( poly_t const& poly, plan_t const& plan, std::size_t n )
        {
            return poly.dP0( plan, n );
        }
    };

    // --- ALPHA AND BETA ---------------------------------------------------------

    /**
     * @brief \f$\alpha = 1\f$ known at compile time: the finishing procedure of ROCK2, with its tabulated coefficients
     *
     * \f$\beta = 1 - 2P'_{s-2+\ell}(0)\f$.
     */
    struct alpha_one
    {
        static constexpr bool is_unit = true;

        template <typename value_t>
        value_t
        alpha( value_t ) const
        {
            return static_cast<value_t>( 1. );
        }

        template <typename value_t>
        value_t
        beta( value_t dP0_K ) const
        {
            return static_cast<value_t>( 1. ) - static_cast<value_t>( 2. ) * dP0_K;
        }
    };

    /**
     * @class alpha_fixed
     * @brief computer of \f$\alpha\f$ and \f$\beta\f$ with a fixed value of \f$\alpha\f$
     *
     * \f$\beta = 1 - 2\alpha P'_{s-2+\ell}(0)\f$.
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t = double>
    struct alpha_fixed
    {
        static constexpr bool is_unit = false;

        value_t _alpha;

        alpha_fixed( value_t a = static_cast<value_t>( 1. ) )
            : _alpha( a )
        {
        }

        /**
         * @brief returns \f$\alpha\f$ (value given to the constructor)
         */
        value_t
        alpha( value_t ) const
        {
            return _alpha;
        }

        /**
         * @brief returns \f$\beta = 1 - 2\alpha P'_{s-2+\ell}(0)\f$
         *
         * @param dP0_K \f$P'_{s-2+\ell}(0)\f$
         */
        value_t
        beta( value_t dP0_K ) const
        {
            return 1. - 2. * alpha( dP0_K ) * dP0_K;
        }
    };

    /**
     * @class beta_0
     * @brief computer of \f$\alpha\f$ and \f$\beta\f$ with \f$\beta = 0\f$
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t = double>
    struct beta_0
    {
        static constexpr bool is_unit = false;

        /**
         * @brief returns \f$\alpha = \frac{1}{2P'_{s-2+\ell}(0)}\f$, such that \f$\beta = 0\f$
         *
         * @param dP0_K \f$P'_{s-2+\ell}(0)\f$
         */
        value_t
        alpha( value_t dP0_K ) const
        {
            return 1. / ( 2. * dP0_K );
        }

        /**
         * @brief returns \f$\beta = 0\f$
         */
        value_t
        beta( value_t ) const
        {
            return 0.;
        }
    };

    // --- PIROCK FINISHING PROCEDURE ---------------------------------------------

    /**
     * @brief coefficients of one step of a PIROCK finishing procedure
     *
     * @tparam value_t type of coefficients
     */
    template <typename value_t>
    struct pirock_step_coefficients
    {
        value_t alpha;   ///< \f$\alpha\f$, the recurrence runs with the step \f$\alpha\Delta t\f$
        value_t beta;    ///< \f$\beta = 1 - 2\alpha P'_{s-2+\ell}(0)\f$
        value_t sigma_a; ///< \f$\sigma_\alpha = (1-\alpha)/2 + \alpha\sigma\f$
        value_t err_a;   ///< \f$\sigma_\alpha(1 - \tau_\alpha/\sigma_\alpha^2)\f$
    };

    /**
     * @brief slots of the work array used by the coupling of PIROCK
     *
     * The slots 0 to 4 are those of the Chebyshev sweep and of `close_diffusion`: \f$K\f$ in 1, \f$u_D\f$ in 4, the others free. The
     * operators that are present add their slots after 5.
     *
     * @tparam has_R   true with a reaction
     * @tparam has_A   true with an advection
     * @tparam filters true with Shampine's trick (and a reaction)
     */
    template <bool has_R, bool has_A, bool filters>
    struct pirock_coupling_layout
    {
        static constexpr std::size_t u_s   = 0;
        static constexpr std::size_t K     = 1;
        static constexpr std::size_t f_D_1 = 2;
        static constexpr std::size_t u_3   = 3;
        static constexpr std::size_t u_D   = 4;
        static constexpr std::size_t f_D_3 = 5;

        static constexpr std::size_t f_R_1 = 6;
        static constexpr std::size_t f_R_2 = 7;
        static constexpr std::size_t f_A_1 = has_R ? 8 : 6;
        static constexpr std::size_t f_A_4 = f_A_1 + 1;
        static constexpr std::size_t f_A_5 = f_A_1 + 2;

        // without Shampine's trick the filter is the identity, which writes nothing: both names alias F_D(u^{(s+3)})
        static constexpr std::size_t filtered = filters ? 6 + ( has_R ? 2 : 0 ) + ( has_A ? 3 : 0 ) : f_D_3;
        static constexpr std::size_t u_tmp    = filters ? filtered + 1 : f_D_3;

        static constexpr std::size_t size = 6 + ( has_R ? 2 : 0 ) + ( has_A ? 3 : 0 ) + ( filters ? 2 : 0 );
    };

    /**
     * @brief finishing procedure of PIROCK (Abdulle and Vilmart, 2013), with ROCK2 as the case \f$\ell = 0\f$, \f$\alpha = 1\f$
     *
     * The Chebyshev sweep runs with the step \f$\alpha\Delta t\f$ up to \f$K = u^{(s-2+\ell)}\f$ (up to \f$u^{(s-2)}\f$ without
     * coupling), then the procedure has two phases:
     *
     * 1. `close_diffusion`: the two-stage finishing of ROCK2 with \f$(\sigma_\alpha, \tau_\alpha)\f$ gives \f$u_D\f$ and the embedded
     *    error \f$err_D\f$;
     * 2. `couple`, only with a reaction or an advection: two implicit stages in reaction (SDIRK, \f$\gamma = 1-\sqrt{2}/2\f$), three
     *    explicit stages in advection, and the coupling with the diffusion, from \f$K\f$ and \f$u_D\f$.
     *
     * Between the two phases, an embedded method may reject the step from \f$err_D\f$ alone (early rejection): the engine then never
     * calls `couple`. The variants RD, DA, RDA and "diffusion only" of PR #107 only differ by the operators of the problem.
     *
     * @tparam ell          number of stages grafted after \f$u^{(s-2)}\f$
     * @tparam alpha_beta_t computer of \f$\alpha\f$ and \f$\beta\f$ (`beta_0`, `alpha_fixed`, `alpha_one`)
     * @tparam shampine_t   Shampine's trick applied to the stiff terms of the coupling (`no_shampine_trick` without it)
     */
    template <std::size_t ell, typename alpha_beta_t = beta_0<double>, typename shampine_t = no_shampine_trick>
    struct pirock_finish
    {
        static constexpr std::size_t n_grafted_stages = ell;
        static constexpr std::string_view id          = ( ell == 0 ) ? "ROCK2" : "PIROCK";
        static constexpr bool can_couple              = ( ell > 0 );
        static constexpr bool early_rejection         = true;
        static constexpr bool shampine_trick_enable   = is_shampine_trick_enabled_v<shampine_t>;

        alpha_beta_t alpha_beta;
        shampine_t shampine;
        // the reaction solver, built at the first step with a reaction: its matrices and factorizations belong to this method
        reaction_solver_holder reaction_solvers;
        [[no_unique_address]] no_reaction_solver no_reaction;

        pirock_finish() = default;

        /**
         * @brief Construct a new PIROCK finishing procedure
         *
         * @param alpha_beta_ computer of \f$\alpha\f$ and \f$\beta\f$
         * @param shampine_   Shampine's trick
         */
        pirock_finish( alpha_beta_t const& alpha_beta_, shampine_t const& shampine_ = {} )
            : alpha_beta( alpha_beta_ )
            , shampine( shampine_ )
        {
        }

        /**
         * @brief stages kept by the Chebyshev sweep: \f$u^{(s-2)}\f$ when the sweep goes on up to \f$K\f$
         *
         * @tparam coupled true with a reaction or an advection
         */
        template <bool coupled>
        using keep = std::conditional_t<coupled, keep_stages<0>, keep_stages<>>;

        /**
         * @brief true if \f$F_D(t^n, u^n)\f$ is kept after a rejection, to start the next attempt (PR #107)
         *
         * ROCK2 (\f$\ell = 0\f$) evaluates it again, as the ROCK2 of `main`.
         */
        template <bool is_embedded>
        static constexpr bool keeps_f_un = is_embedded && ( ell > 0 );

        /**
         * @brief number of slots of the work array
         *
         * @tparam is_embedded true for an embedded method
         * @tparam has_R       true if the problem can have a reaction
         * @tparam has_A       true if the problem can have an advection
         */
        template <bool is_embedded, bool has_R = false, bool has_A = false>
        static constexpr std::size_t n_storage = ( ( can_couple && ( has_R || has_A ) )
                                                         ? pirock_coupling_layout<has_R, has_A, shampine_trick_enable && has_R>::size
                                                         : 4 )
                                               + ( keeps_f_un<is_embedded> ? 1 : 0 );

        /**
         * @brief family of polynomials with the stability constant and the smallest number of stages of the method
         */
        template <typename poly_t>
        static poly_t
        polynomial()
        {
            static_assert( has_pirock_coefficients<poly_t, ell>,
                "A method of type PIROCK needs the coefficients of an analysis of its family of polynomials: "
                "specialize pirock_coefficients<poly_t, ell> (only ROCK2 has them)" );

            using coefficients_t = pirock_coefficients<poly_t, ell>;
            return poly_t( coefficients_t::stability_constant, coefficients_t::s_min );
        }

        /**
         * @brief number of stages of a step: \f$s\f$, plus \f$\ell\f$ and the stages of the coupling (\f$u^{(s+1)}\f$ to
         * \f$u^{(s+5)}\f$ with the reaction and the advection)
         *
         * @tparam has_R true with a reaction
         * @tparam has_A true with an advection
         * @param plan plan of the step
         */
        template <bool has_R, bool has_A, typename plan_t>
        static std::size_t
        number_of_stages( plan_t const& plan )
        {
            if constexpr ( has_R || has_A )
            {
                return plan.s + ell + 1 + ( has_R ? 2 : 0 ) + ( has_A ? 2 : 0 );
            }
            else // ! ( has_R || has_A )
            {
                return plan.s;
            }
        }

        /**
         * @brief \f$\alpha\f$, \f$\beta\f$, \f$\sigma_\alpha\f$ and \f$\sigma_\alpha(1 - \tau_\alpha/\sigma_\alpha^2)\f$ of a step
         *
         * \f[
         *   \sigma_\alpha = \frac{1-\alpha}{2} + \alpha\sigma,\quad
         *   \tau_\alpha = \frac{(\alpha-1)^2}{2} + 2\alpha(1-\alpha)\sigma + \alpha^2\tau
         * \f]
         * With \f$\alpha = 1\f$ known at compile time (`alpha_one`), the tabulated coefficients of ROCK2 are taken as they are.
         *
         * @param poly family of polynomials
         * @param plan plan of the step
         */
        template <typename poly_t>
        auto
        coefficients( poly_t const& poly, typename poly_t::plan_t const& plan ) const
        {
            static_assert( has_pirock_coefficients<poly_t, ell>,
                "A method of type PIROCK needs the coefficients of an analysis of its family of polynomials: "
                "specialize pirock_coefficients<poly_t, ell> (only ROCK2 has them)" );

            using coefficients_t = pirock_coefficients<poly_t, ell>;
            using value_t        = typename poly_t::value_t;

            value_t const sigma = coefficients_t::sigma( plan );

            if constexpr ( alpha_beta_t::is_unit && ell == 0 )
            {
                // ROCK2: beta is not used
                return pirock_step_coefficients<value_t>{ static_cast<value_t>( 1. ),
                    static_cast<value_t>( 0. ),
                    sigma,
                    coefficients_t::err_coefficient( plan ) };
            }
            else // ! ( alpha_beta_t::is_unit && ell == 0 )
            {
                // P'_{s-2+\ell}(0)
                value_t const dP0_K = coefficients_t::dP0( poly, plan, coefficients_t::graft_stage( plan ) );

                value_t const alpha = static_cast<value_t>( alpha_beta.alpha( dP0_K ) );
                value_t const beta  = static_cast<value_t>( alpha_beta.beta( dP0_K ) );

                if constexpr ( alpha_beta_t::is_unit )
                {
                    return pirock_step_coefficients<value_t>{ alpha, beta, sigma, coefficients_t::err_coefficient( plan ) };
                }
                else // ! alpha_beta_t::is_unit
                {
                    value_t const tau = coefficients_t::tau( plan );

                    value_t const sigma_a = 0.5 * ( 1.0 - alpha ) + alpha * sigma;
                    value_t const tau_a   = 0.5 * ::ponio::detail::power<2>( alpha - 1. ) + 2. * alpha * ( 1. - alpha ) * sigma
                                        + alpha * alpha * tau;

                    return pirock_step_coefficients<value_t>{ alpha, beta, sigma_a, sigma_a * ( 1. - tau_a / ( sigma_a * sigma_a ) ) };
                }
            }
        }

        /**
         * @brief computes \f$u_D = u^{\star(s)}\f$ and \f$err_D\f$, the two-stage finishing procedure of ROCK2 with
         * \f$(\sigma_\alpha, \tau_\alpha)\f$
         *
         * \f[
         *   u^{\star(s-1)} = u^{(s-2)} + \sigma_\alpha\Delta t F_D(u^{(s-2)}),\quad
         *   err_D = \sigma_\alpha\left(1-\frac{\tau_\alpha}{\sigma_\alpha^2}\right)\Delta t\left(F_D(u^{\star(s-1)}) -
         * F_D(u^{(s-2)})\right), \f] \f[ u_D = u^{\star(s-1)} + \sigma_\alpha\Delta t F_D(u^{\star(s-1)}) - err_D \f] \f$F_D(u^{(s-2)})\f$
         * is evaluated at the time of \f$u^{(s-2)}\f$ in the sweep.
         *
         * @tparam is_embedded true for an embedded method
         * @tparam coupled     true if the sweep went on up to \f$K\f$ (\f$u^{(s-2)}\f$ is then a kept stage)
         * @param f     operator \f$F_D\f$
         * @param c     coefficients of the step
         * @param sweep result of the Chebyshev sweep
         * @param dt    time step
         * @param U     work array
         */
        template <bool is_embedded, bool coupled, typename problem_t, typename poly_t, typename coefficients_t, typename sweep_t, typename value_t, typename state_t, typename array_t>
        diffusion_result<state_t>
        close_diffusion( problem_t& f,
            poly_t const&,
            typename poly_t::plan_t const&,
            coefficients_t const& c,
            sweep_t& sweep,
            value_t,
            value_t dt,
            state_t&,
            array_t& U ) const
        {
            // U worker references:
            // | index | variables  | mathematic representation                                    |
            // |-------|------------|--------------------------------------------------------------|
            // | 1     | u_sm2      | $u^{(s-2)}$, last stage of the sweep (without coupling)      |
            // | 4     | u_sm2      | $u^{(s-2)}$, kept stage of the sweep (with coupling)         |
            // | 1, 4  | us_s       | $u^{\star(s)} = u_D$, in the slot of $u^{(s-2)}$             |
            // | 3     | fe_tmp     | $F_D(u^{(s-2)})$                                             |
            // | 3     | err_D      | $err_D$ (embedded)                                           |
            // | 0     | us_sm1     | $u^{\star(s-1)}$                                             |
            // | 2     | fe_tmp_bis | $F_D(u^{\star(s-1)})$                                        |
            //
            // > with coupling, the slot 1 keeps K = u^{(s-2+\ell)}

            auto& u_sm2 = [&]() -> state_t&
            {
                if constexpr ( coupled )
                {
                    return U[sweep_storage<poly_t::uses_u0>];
                }
                else // ! coupled
                {
                    return sweep.u_n;
                }
            }();
            value_t const t_sm2 = [&]() -> value_t
            {
                if constexpr ( coupled )
                {
                    return sweep.t_kept[0];
                }
                else // ! coupled
                {
                    return sweep.t_n;
                }
            }();

            auto& us_sm1     = U[0];
            auto& fe_tmp_bis = U[2];
            auto& fe_tmp     = U[3];

            value_t const delta_t_1 = c.sigma_a * dt; // \sigma_\alpha \Delta t
            value_t const delta_t_2 = c.err_a * dt;   // \sigma_\alpha (1 - \tau_\alpha/\sigma_\alpha^2) \Delta t

            // u^{\star(s-1)} = u^{(s-2)} + \sigma_\alpha \Delta t F_D( u^{(s-2)} )
            f( t_sm2, u_sm2, fe_tmp );
            us_sm1 = u_sm2 + delta_t_1 * fe_tmp;

            f( t_sm2 + delta_t_1, us_sm1, fe_tmp_bis );

            if constexpr ( is_embedded )
            {
                // err_D goes to a slot that holds an output of F: the error norm runs over the whole storage of the state, which
                // includes the ghost cells of a samurai field, and only the outputs of F have the right ones
                // err_D = \sigma_\alpha (1 - \tau_\alpha/\sigma_\alpha^2) \Delta t ( F_D( u^{\star(s-1)} ) - F_D( u^{(s-2)} ) )
                auto& err_D = fe_tmp;
                err_D       = delta_t_2 * ( fe_tmp_bis - fe_tmp );

                // u^{(s-2)} is no longer needed
                // u^{\star(s)} = u^{\star(s-1)} + \sigma_\alpha \Delta t F_D( u^{\star(s-1)} ) - err_D
                auto& us_s = u_sm2;
                us_s       = us_sm1 + delta_t_1 * fe_tmp_bis - err_D;

                return { us_s, err_D, 2 };
            }
            else // ! is_embedded
            {
                // u^{(s-2)} is no longer needed
                // u^{\star(s)} = u^{\star(s-1)} + \sigma_\alpha \Delta t F_D( u^{\star(s-1)} ) - err_D
                // with
                // err_D = \sigma_\alpha (1 - \tau_\alpha/\sigma_\alpha^2) \Delta t ( F_D( u^{\star(s-1)} ) - F_D( u^{(s-2)} ) )
                auto& us_s = u_sm2;
                us_s       = us_sm1 + ( delta_t_1 - delta_t_2 ) * fe_tmp_bis + delta_t_2 * fe_tmp;

                return { us_s, us_s, 2 };
            }
        }

        /**
         * @brief the reaction solver of the problem, kept by this method from one step to the next
         *
         * Without reaction, the solver is `no_reaction_solver`, held by no object.
         *
         * @tparam problem_t type of the stabilized problem
         * @tparam value_t   type of time
         * @tparam state_t   type of state
         */
        template <typename problem_t, typename value_t, typename state_t>
        auto&
        reaction_solver()
        {
            using reaction_t = std::remove_cvref_t<decltype( std::declval<problem_t&>().reaction )>;
            using solver_t   = reaction_solver_t<reaction_t, shampine_t, value_t, state_t>;

            if constexpr ( std::same_as<solver_t, no_reaction_solver> )
            {
                return no_reaction;
            }
            else if constexpr ( std::constructible_from<solver_t, shampine_t const&> )
            {
                static_assert( ::ponio::runge_kutta::stabilized::reaction_solver<solver_t, reaction_t, value_t, state_t> );
                return reaction_solvers.template get<solver_t>( shampine );
            }
            else // ! std::constructible_from<solver_t, shampine_t const&>
            {
                static_assert( ::ponio::runge_kutta::stabilized::reaction_solver<solver_t, reaction_t, value_t, state_t> );
                return reaction_solvers.template get<solver_t>();
            }
        }

        /**
         * @brief coupling of the diffusion with the reaction and the advection: computes \f$u^{n+1}\f$ and the errors \f$E_R\f$,
         * \f$E_A\f$
         *
         * With \f$K = u^{(s-2+\ell)}\f$ at time \f$t_K = t^n + \alpha P'_{s-2+\ell}(0)\Delta t\f$, and the terms of the absent
         * operators removed:
         * \f[
         *   \begin{aligned}
         *     u^{(s+1)} &= K + \gamma\Delta t F_R(u^{(s+1)}) \quad (K \text{ without reaction}) \\
         *     u^{(s+2)} &= K + \beta\Delta t F_D(u^{(s+1)}) + \Delta t F_A(u^{(s+1)}) + (1-2\gamma)\Delta t F_R(u^{(s+1)})
         *                  + \gamma\Delta t F_R(u^{(s+2)}) \\
         *     u^{(s+3)} &= K + (1-2\gamma)\Delta t F_A(u^{(s+1)}) + (1-\gamma)\Delta t F_R(u^{(s+1)}) \\
         *     u^{(s+4)} &= K + \frac{\Delta t}{3} F_A(u^{(s+1)}) \\
         *     u^{(s+5)} &= K + \frac{2}{3}\beta\Delta t F_D(u^{(s+1)}) + \frac{2}{3}\Delta t \tilde{F}_A(u^{(s+4)})
         *                  + \left(\frac{2}{3}-\gamma\right)\Delta t F_R(u^{(s+1)}) + \frac{2}{3}\gamma\Delta t F_R(u^{(s+2)}) \\
         *     u^{n+1} &= u_D + \frac{\Delta t}{2-4\gamma}\tilde{\delta}_D + \frac{\Delta t}{2}\left(F_R(u^{(s+1)}) + F_R(u^{(s+2)})\right)
         *                + \frac{\Delta t}{4}F_A(u^{(s+1)}) + \frac{3\Delta t}{4}F_A(u^{(s+5)})
         *   \end{aligned}
         * \f]
         * with \f$\delta_D = F_D(u^{(s+3)}) - F_D(u^{(s+1)})\f$, the \f$F_D\f$ of the coupling at \f$t_K\f$, and the filters of
         * Shampine's trick \f$\tilde{\delta}_D = (I-\gamma\Delta tJ_R)^{-\ell}\delta_D\f$, \f$\tilde{F}_A = (I-\gamma\Delta
         * tJ_R)^{-1}F_A\f$ (identity without it), where \f$J_R\f$ is the Jacobian of \f$F_R\f$ chosen by the reaction solver (at \f$(t^n,
         * K)\f$, or, with a frozen Newton iteration, as in PR #107, where it was last refreshed). The errors are \f[ err_R =
         * (I-\gamma\Delta tJ_R)^{-1}\frac{\Delta t}{6}\left(F_R(u^{(s+2)}) - F_R(u^{(s+1)})\right),\quad err_A = \Delta
         * t\left(-0.15F_A(u^{(s+1)}) + 0.3F_A(u^{(s+4)}) - 0.15F_A(u^{(s+5)})\right) \f]
         *
         * @tparam is_embedded true for an embedded method
         * @param pb         stabilized problem, with a reaction or an advection
         * @param c          coefficients of the step
         * @param sweep      result of the Chebyshev sweep, \f$K\f$ in slot 1
         * @param d          result of `close_diffusion`, \f$u_D\f$ in slot 4
         * @param tn         current time
         * @param dt         time step
         * @param U          work array
         * @param unp1       \f$u^{n+1}\f$
         * @param evals      counters of evaluations of the operators
         * @param err        errors of the step: \f$E_R\f$ and \f$E_A\f$ are set (embedded)
         * @param error_norm norm of an error estimate, called as `error_norm( e, unp1 )`
         */
        template <bool is_embedded,
            typename problem_t,
            typename coefficients_t,
            typename sweep_t,
            typename value_t,
            typename state_t,
            typename array_t,
            typename errors_t,
            typename norm_t>
        void
        couple( problem_t& pb,
            coefficients_t const& c,
            sweep_t& sweep,
            diffusion_result<state_t> const& d,
            value_t tn,
            value_t dt,
            array_t& U,
            state_t& unp1,
            ::ponio::evaluation_counts& evals,
            errors_t& err,
            norm_t&& error_norm )
        {
            constexpr bool has_R = std::remove_cvref_t<problem_t>::has_reaction;
            constexpr bool has_A = std::remove_cvref_t<problem_t>::has_advection;

            static_assert( ell > 0, "ROCK2 (ell = 0) has no coupling: the problem must be made of a diffusion only" );
            static_assert( has_R || has_A, "The coupling needs a reaction or an advection" );

            using layout_t = pirock_coupling_layout<has_R, has_A, shampine_trick_enable && has_R>;

            // U worker references:
            // | index    | variables | mathematic representation                                    |
            // |----------|-----------|--------------------------------------------------------------|
            // | 0        | u_sp1     | $u^{(s+1)}$ (with reaction)                                  |
            // | 0        | u_sp2     | $u^{(s+2)}$ (with reaction)                                  |
            // | 0        | u_sp4     | $u^{(s+4)}$ (with advection)                                 |
            // | 0        | u_sp5     | $u^{(s+5)}$ (with advection)                                 |
            // | 0        | err_A     | $err_A$ (embedded, with advection)                           |
            // | 1        | K         | $K = u^{(s-2+\ell)}$, also $u^{(s+1)}$ without reaction      |
            // | 2        | f_D_1     | $F_D(u^{(s+1)})$                                             |
            // | 2        | err_R     | $err_R$ (embedded, with reaction and Shampine's trick)       |
            // | 3        | c_2       | right-hand side of $u^{(s+2)}$ (with reaction)               |
            // | 3        | u_sp3     | $u^{(s+3)}$                                                  |
            // | 3        | rhs_R     | $\Delta t/6 (F_R(u^{(s+2)}) - F_R(u^{(s+1)}))$ (embedded)    |
            // | 4        | u_D       | $u_D$ from `close_diffusion`                                 |
            // | 5        | f_D_u     | $F_D(u^{(s+3)}) - F_D(u^{(s+1)})$                            |
            // | R        | f_R_1     | $F_R(u^{(s+1)})$, last value of the reaction solver          |
            // | R        | f_R_2     | $F_R(u^{(s+2)})$, last value of the reaction solver          |
            // | A        | f_A_1     | $F_A(u^{(s+1)})$                                             |
            // | A        | f_A_4     | $F_A(u^{(s+4)})$                                             |
            // | A        | f_A_5     | $F_A(u^{(s+5)})$                                             |
            // | Shampine | filtered  | filtered $F_A(u^{(s+4)})$, then filtered $F_D$ difference    |
            // | Shampine | u_tmp     | temporary state of Shampine's trick                          |
            //
            // > the slots R, A and Shampine follow the slot 5, for the operators that are present

            auto& u_s   = U[layout_t::u_s];
            auto& K     = sweep.u_n;
            auto& f_D_1 = U[layout_t::f_D_1];
            auto& u_3   = U[layout_t::u_3];
            auto& u_D   = d.u_D;
            auto& f_D_3 = U[layout_t::f_D_3];

            auto& filtered = U[layout_t::filtered];
            auto& u_tmp    = U[layout_t::u_tmp];

            value_t const gamma = 1. - 0.5 * std::numbers::sqrt2;
            value_t const beta  = c.beta;

            // the F_D of the coupling are evaluated at the time of K: t_K = t^n + \alpha P'_{s-2+\ell}(0) \Delta t
            value_t const t_K   = sweep.t_n;
            value_t const t_sp2 = tn + ( 1. - gamma ) * dt;
            value_t const t_sp4 = tn + dt / 3.;
            value_t const t_sp5 = tn + 2. * dt / 3.;

            auto f_D = counted_operator( pb.diffusion, evals.diffusion );
            auto f_A = counted_operator( pb.advection, evals.advection );

            // a = \gamma \Delta t, the coefficient of the implicit stages and of Shampine's filter
            value_t const a = gamma * dt;

            auto& rs = reaction_solver<problem_t, value_t, state_t>();

            // u^{(s+1)} = K + \gamma \Delta t F_R( t^n, u^{(s+1)} ), and u^{(s+1)} = K without reaction
            auto& u_sp1 = [&]() -> state_t&
            {
                if constexpr ( has_R )
                {
                    return u_s;
                }
                else // ! has_R
                {
                    return K;
                }
            }();

            if constexpr ( has_R )
            {
                auto& f_R_1 = U[layout_t::f_R_1];

                rs.template solve<1>( pb.reaction, a, tn, K, u_sp1, f_R_1, evals.reaction );
            }

            f_D( t_K, u_sp1, f_D_1 );

            if constexpr ( has_A )
            {
                auto& f_A_1 = U[layout_t::f_A_1];

                f_A( tn, u_sp1, f_A_1 );
            }

            if constexpr ( has_R )
            {
                auto& f_R_1 = U[layout_t::f_R_1];
                auto& f_R_2 = U[layout_t::f_R_2];

                // u^{(s+2)} = c_2 + \gamma \Delta t F_R( t^n + (1-\gamma) \Delta t, u^{(s+2)} )
                // with
                // c_2 = K + \beta \Delta t F_D( u^{(s+1)} ) + \Delta t F_A( u^{(s+1)} ) + (1-2\gamma) \Delta t F_R( u^{(s+1)} )
                auto& c_2 = u_3;
                if constexpr ( has_A )
                {
                    auto& f_A_1 = U[layout_t::f_A_1];

                    c_2 = K + beta * dt * f_D_1 + dt * f_A_1 + ( 1. - 2. * gamma ) * dt * f_R_1;
                }
                else // ! has_A
                {
                    c_2 = K + beta * dt * f_D_1 + ( 1. - 2. * gamma ) * dt * f_R_1;
                }

                // u^{(s+1)} is no longer needed: only its evaluations are
                auto& u_sp2 = u_s;
                rs.template solve<2>( pb.reaction, a, t_sp2, c_2, u_sp2, f_R_2, evals.reaction );
            }

            // c_2 is no longer needed
            // u^{(s+3)} = K + (1-2\gamma) \Delta t F_A( u^{(s+1)} ) + (1-\gamma) \Delta t F_R( u^{(s+1)} )
            auto& u_sp3 = u_3;
            if constexpr ( has_R && has_A )
            {
                auto& f_R_1 = U[layout_t::f_R_1];
                auto& f_A_1 = U[layout_t::f_A_1];

                u_sp3 = K + ( 1. - 2. * gamma ) * dt * f_A_1 + ( 1. - gamma ) * dt * f_R_1;
            }
            else if constexpr ( has_A ) // ! has_R
            {
                auto& f_A_1 = U[layout_t::f_A_1];

                u_sp3 = K + ( 1. - 2. * gamma ) * dt * f_A_1;
            }
            else // ! has_A
            {
                auto& f_R_1 = U[layout_t::f_R_1];

                u_sp3 = K + ( 1. - gamma ) * dt * f_R_1;
            }

            if constexpr ( has_A )
            {
                auto& f_A_1 = U[layout_t::f_A_1];
                auto& f_A_4 = U[layout_t::f_A_4];
                auto& f_A_5 = U[layout_t::f_A_5];

                // u^{(s+2)} is no longer needed: only its evaluation is
                // u^{(s+4)} = K + \Delta t/3 F_A( u^{(s+1)} )
                auto& u_sp4 = u_s;
                u_sp4       = K + dt / 3. * f_A_1;

                f_A( t_sp4, u_sp4, f_A_4 );

                // \tilde{F}_A( u^{(s+4)} ) = (I - \gamma \Delta t J_R)^{-1} F_A( u^{(s+4)} ), or F_A( u^{(s+4)} ) without Shampine's trick
                auto const& f_A_4_filtered = rs.template filter<1>( f_A_4, u_tmp, filtered );

                // u^{(s+5)} = K + 2/3 \beta \Delta t F_D( u^{(s+1)} ) + 2/3 \Delta t \tilde{F}_A( u^{(s+4)} )
                //             + (2/3-\gamma) \Delta t F_R( u^{(s+1)} ) + 2/3 \gamma \Delta t F_R( u^{(s+2)} )
                auto& u_sp5 = u_s;
                if constexpr ( has_R )
                {
                    auto& f_R_1 = U[layout_t::f_R_1];
                    auto& f_R_2 = U[layout_t::f_R_2];

                    u_sp5 = K + 2. / 3. * beta * dt * f_D_1 + 2. / 3. * dt * f_A_4_filtered + ( 2. / 3. - gamma ) * dt * f_R_1
                          + 2. / 3. * gamma * dt * f_R_2;
                }
                else // ! has_R
                {
                    u_sp5 = K + 2. / 3. * beta * dt * f_D_1 + 2. / 3. * dt * f_A_4_filtered;
                }

                f_A( t_sp5, u_sp5, f_A_5 );
            }

            // f_D_1 still stores F_D( u^{(s+1)} ); only F_D( u^{(s+3)} ) is new
            // \delta_D = F_D( t_K, u^{(s+3)} ) - F_D( t_K, u^{(s+1)} )
            auto& f_D_u = f_D_3;
            f_D( t_K, u_sp3, f_D_u );
            f_D_u = f_D_u - f_D_1;

            // \tilde{\delta}_D = (I - \gamma \Delta t J_R)^{-\ell} \delta_D, or \delta_D without Shampine's trick
            auto const& f_D_u_filtered = rs.template filter<ell>( f_D_u, u_tmp, filtered );

            // u^{n+1} = u_D + \Delta t/2 ( F_R( u^{(s+1)} ) + F_R( u^{(s+2)} ) ) + \Delta t/4 F_A( u^{(s+1)} )
            //           + \Delta t/(2-4\gamma) \tilde{\delta}_D + 3\Delta t/4 F_A( u^{(s+5)} )
            if constexpr ( has_R && has_A )
            {
                auto& f_R_1 = U[layout_t::f_R_1];
                auto& f_R_2 = U[layout_t::f_R_2];
                auto& f_A_1 = U[layout_t::f_A_1];
                auto& f_A_5 = U[layout_t::f_A_5];

                unp1 = u_D + 0.5 * dt * f_R_1 + 0.25 * dt * f_A_1 + 0.5 * dt * f_R_2 + dt / ( 2. - 4. * gamma ) * f_D_u_filtered
                     + 0.75 * dt * f_A_5;
            }
            else if constexpr ( has_A ) // ! has_R
            {
                auto& f_A_1 = U[layout_t::f_A_1];
                auto& f_A_5 = U[layout_t::f_A_5];

                unp1 = u_D + 0.25 * dt * f_A_1 + dt / ( 2. - 4. * gamma ) * f_D_u_filtered + 0.75 * dt * f_A_5;
            }
            else // ! has_A
            {
                auto& f_R_1 = U[layout_t::f_R_1];
                auto& f_R_2 = U[layout_t::f_R_2];

                unp1 = u_D + 0.5 * dt * f_R_1 + 0.5 * dt * f_R_2 + dt / ( 2. - 4. * gamma ) * f_D_u_filtered;
            }

            if constexpr ( is_embedded && has_R )
            {
                auto& f_R_1 = U[layout_t::f_R_1];
                auto& f_R_2 = U[layout_t::f_R_2];

                // u^{(s+3)} and F_D( u^{(s+1)} ) are no longer needed
                // err_R = (I - \gamma \Delta t J_R)^{-1} \Delta t/6 ( F_R( u^{(s+2)} ) - F_R( u^{(s+1)} ) )
                auto& rhs_R = u_3;
                rhs_R       = dt / 6. * ( f_R_2 - f_R_1 );

                auto const& err_R = rs.template filter<1>( rhs_R, u_tmp, f_D_1 );

                err.reaction = error_norm( err_R, unp1 );
            }

            if constexpr ( is_embedded && has_A )
            {
                auto& f_A_1 = U[layout_t::f_A_1];
                auto& f_A_4 = U[layout_t::f_A_4];
                auto& f_A_5 = U[layout_t::f_A_5];

                // u^{(s+5)} is no longer needed
                // err_A = \Delta t ( -0.15 F_A( u^{(s+1)} ) + 0.3 F_A( u^{(s+4)} ) - 0.15 F_A( u^{(s+5)} ) )
                auto& err_A = u_s;
                err_A       = -0.15 * dt * f_A_1 + 0.3 * dt * f_A_4 - 0.15 * dt * f_A_5;

                err.advection = error_norm( err_A, unp1 );
            }
        }
    };

    /**
     * @brief finishing procedure of ROCK2: PIROCK without grafted stage, with \f$\alpha = 1\f$
     *
     * With the tabulated \f$\sigma\f$ (`fp1`) and \f$\sigma(1-\tau/\sigma^2) = -\mathrm{fp2}\f$:
     * \f[
     *   u^{\star(s-1)} = u^{(s-2)} + \sigma\Delta t F(u^{(s-2)}),\quad
     *   err_D = \sigma\left(1-\frac{\tau}{\sigma^2}\right)\Delta t\left(F(u^{\star(s-1)}) - F(u^{(s-2)})\right),\quad
     *   u^{\star(s)} = u^{\star(s-1)} + \sigma\Delta t F(u^{\star(s-1)}) - err_D
     * \f]
     */
    using rock2_finish = pirock_finish<0, alpha_one>;

} // namespace ponio::runge_kutta::stabilized
