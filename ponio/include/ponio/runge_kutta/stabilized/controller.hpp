// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// IWYU pragma: private

#pragma once

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>

namespace ponio::runge_kutta::stabilized
{
    /**
     * @brief norms of the error estimates of one attempt, one per operator of the problem
     *
     * The components of the absent operators are never computed: their flags are known at compile time and the controllers skip
     * them with `if constexpr`.
     *
     * @tparam value_t        type of the norms
     * @tparam _has_reaction  true if the problem has a reaction operator
     * @tparam _has_advection true if the problem has an advection operator
     * @tparam _is_final      false for the errors of an early rejection: only \f$E_D\f$ is known, the coupling was not computed
     */
    template <typename value_t, bool _has_reaction = false, bool _has_advection = false, bool _is_final = true>
    struct errors
    {
        static constexpr bool has_reaction  = _has_reaction;
        static constexpr bool has_advection = _has_advection;
        static constexpr bool is_final      = _is_final;

        value_t diffusion = static_cast<value_t>( 0. ); ///< \f$E_D\f$, norm of the error estimate of the diffusion
        value_t reaction  = static_cast<value_t>( 0. ); ///< \f$E_R\f$, norm of the error estimate of the reaction
        value_t advection = static_cast<value_t>( 0. ); ///< \f$E_A\f$, norm of the error estimate of the advection
    };

    /**
     * @brief combination of the errors of one attempt: \f$\max(E_D, E_R, E_A^{2/3})\f$
     *
     * The estimator of the advection is of order 3, hence the exponent \f$2/3\f$.
     *
     * @param e errors of the attempt
     */
    template <typename value_t, bool has_reaction, bool has_advection, bool is_final>
    value_t
    combine_errors( errors<value_t, has_reaction, has_advection, is_final> const& e )
    {
        value_t err = e.diffusion;

        if constexpr ( has_reaction && is_final )
        {
            err = std::max( err, e.reaction );
        }
        if constexpr ( has_advection && is_final )
        {
            err = std::max( err, std::pow( e.advection, static_cast<value_t>( 2. ) / static_cast<value_t>( 3. ) ) );
        }

        return err;
    }

    /**
     * @brief history of the attempts, kept by the engine and read by the controllers
     *
     * The engine updates it after each call to the controller, so a controller reads the state left by the previous attempts.
     *
     * @tparam value_t type of time
     */
    template <typename value_t>
    struct step_history
    {
        value_t time                       = static_cast<value_t>( 0. ); ///< \f$t^n\f$, time of the current attempt
        value_t previous_error             = static_cast<value_t>( 0. ); ///< \f$err_{n-1}\f$, combined error of the last accepted step
        value_t previous_dt                = static_cast<value_t>( 0. ); ///< \f$\Delta t_{n-1}\f$, time step of the last accepted step
        bool previous_rejected             = false;                      ///< true if the previous attempt was rejected
        std::size_t consecutive_rejections = 0;                          ///< number of rejections since the last accepted step

        /**
         * @brief records an accepted attempt
         *
         * @param err combined error of the attempt
         * @param dt  time step of the attempt
         */
        void
        accepted( value_t err, value_t dt )
        {
            previous_error         = err;
            previous_dt            = dt;
            previous_rejected      = false;
            consecutive_rejections = 0;
        }

        /**
         * @brief records a rejected attempt
         */
        void
        rejected()
        {
            previous_rejected = true;
            ++consecutive_rejections;
        }
    };

    /**
     * @brief concept of a time step controller
     *
     * A controller only computes time steps; the engine keeps the history of the attempts and decides of the acceptance:
     *
     * - `combine( e )` returns the error of the attempt, which is accepted if it is lower than 1 (\f$\max(E_D, E_R, E_A^{2/3})\f$
     *   for the controllers of ponio);
     * - `early_reject( e )` tells, from \f$E_D\f$ alone, whether to reject the attempt before the coupling (may always be false);
     * - `accept( e, dt, h )` and `reject( e, dt, h )` replace `dt`, the time step of the attempt, by the time step of the next one.
     *
     * @tparam controller_t type to test
     * @tparam value_t      type of time
     */
    template <typename controller_t, typename value_t = double>
    concept step_controller = requires( controller_t c, errors<value_t> const& e, value_t& dt, step_history<value_t> const& h ) {
                                  {
                                      c.early_reject( e )
                                      } -> std::convertible_to<bool>;
                                  c.reject( e, dt, h );
                                  c.accept( e, dt, h );
                                  {
                                      c.combine( e )
                                      } -> std::convertible_to<value_t>;
                              };

    /**
     * @brief controller of a fixed time step method: no error, no new time step
     */
    struct fixed_step_controller
    {
    };

    /**
     * @brief standard controller of ROCK2 (\f$p=2\f$) and ROCK4 (\f$p=4\f$)
     *
     * After an accepted or a rejected attempt, the new time step is
     * \f[
     *   \Delta t \leftarrow \min(\mathrm{fac}_{\max}, \max(\mathrm{fac}_{\min}, \mathrm{safety}\,err^{-1/p}))\Delta t
     * \f]
     * with \f$err = \max(E_D, E_R, E_A^{2/3})\f$. The default bounds are those of ROCK2 (\f$[0.4, 1.6]\f$) and ROCK4 (\f$[0.1, 5]\f$).
     *
     * @tparam p       order of the error estimate
     * @tparam value_t type of time
     */
    template <std::size_t p, typename value_t = double>
    struct rock_standard
    {
        value_t safety     = static_cast<value_t>( 0.8 );
        value_t factor_min = ( p == 2 ) ? static_cast<value_t>( 0.4 ) : static_cast<value_t>( 0.1 );
        value_t factor_max = ( p == 2 ) ? static_cast<value_t>( 1.6 ) : static_cast<value_t>( 5. );

        /**
         * @brief no early rejection
         */
        template <typename errors_t>
        bool
        early_reject( errors_t const& ) const
        {
            return false;
        }

        /**
         * @brief error of the attempt: \f$\max(E_D, E_R, E_A^{2/3})\f$
         *
         * @param e errors of the attempt
         */
        template <typename errors_t>
        value_t
        combine( errors_t const& e ) const
        {
            return combine_errors( e );
        }

        /**
         * @brief new time step after an accepted attempt
         *
         * @param e  errors of the attempt
         * @param dt time step of the attempt, replaced by the next one
         */
        template <typename errors_t, typename history_t>
        void
        accept( errors_t const& e, value_t& dt, history_t const& ) const
        {
            dt = factor( combine( e ) ) * dt;
        }

        /**
         * @brief new time step after a rejected attempt
         *
         * @param e  errors of the attempt
         * @param dt time step of the attempt, replaced by the next one
         */
        template <typename errors_t, typename history_t>
        void
        reject( errors_t const& e, value_t& dt, history_t const& ) const
        {
            dt = factor( combine( e ) ) * dt;
        }

        /**
         * @brief factor of the time step: \f$\min(\mathrm{fac}_{\max}, \max(\mathrm{fac}_{\min}, \mathrm{safety}\,err^{-1/p}))\f$
         *
         * @param err error of the attempt
         */
        value_t
        factor( value_t err ) const
        {
            value_t const one = static_cast<value_t>( 1. );

            value_t err_pow = static_cast<value_t>( 0. ); // err^{-1/p}
            if constexpr ( p == 2 )
            {
                err_pow = std::sqrt( one / err );
            }
            else // p != 2
            {
                err_pow = std::pow( one / err, one / static_cast<value_t>( p ) );
            }

            return std::min( factor_max, std::max( factor_min, safety * err_pow ) );
        }
    };

    /**
     * @brief controller of Watts and Gustafsson: the standard controller bounded by a controller with memory (mROCK2, mPIROCK)
     *
     * With \f$err = \max(E_D, E_R, E_A^{2/3})\f$ and \f$\mathrm{fac} = err^{-1/p}\f$, the factor is bounded by the formula with memory
     * when the previous attempt was accepted
     * \f[
     *   \mathrm{fac} \leftarrow \min\left(\mathrm{fac}, err_{n-1}^{1/p}\,\mathrm{fac}^2\,\frac{\Delta t}{\Delta t_{n-1}}\right)
     * \f]
     * and the standard formula is kept after a rejection. The new time step is then
     * \f[
     *   \Delta t \leftarrow \min(\mathrm{fac}_{\max}, \max(\mathrm{fac}_{\min}, \mathrm{safety}\,\mathrm{fac}))\Delta t
     * \f]
     * with \f$\mathrm{fac}_{\max} = 1\f$ if the previous attempt was rejected, and the time step after a rejection is multiplied by
     * `rejection_factor` (`adaptive.py` of the Python reference of mPIROCK).
     *
     * @tparam p       order of the error estimate
     * @tparam value_t type of time
     */
    template <std::size_t p = 2, typename value_t = double>
    struct watts_gustafsson
    {
        value_t safety           = static_cast<value_t>( 0.8 );
        value_t factor_min       = static_cast<value_t>( 0.1 );
        value_t factor_max       = static_cast<value_t>( 5. );
        value_t rejection_factor = static_cast<value_t>( 0.8 );

        /**
         * @brief no early rejection
         */
        template <typename errors_t>
        bool
        early_reject( errors_t const& ) const
        {
            return false;
        }

        /**
         * @brief error of the attempt: \f$\max(E_D, E_R, E_A^{2/3})\f$
         *
         * @param e errors of the attempt
         */
        template <typename errors_t>
        value_t
        combine( errors_t const& e ) const
        {
            return combine_errors( e );
        }

        /**
         * @brief new time step after an accepted attempt
         *
         * @param e  errors of the attempt
         * @param dt time step of the attempt, replaced by the next one
         * @param h  history of the previous attempts
         */
        template <typename errors_t>
        void
        accept( errors_t const& e, value_t& dt, step_history<value_t> const& h ) const
        {
            dt = factor( combine( e ), dt, h ) * dt;
        }

        /**
         * @brief new time step after a rejected attempt
         *
         * @param e  errors of the attempt
         * @param dt time step of the attempt, replaced by the next one
         * @param h  history of the previous attempts
         */
        template <typename errors_t>
        void
        reject( errors_t const& e, value_t& dt, step_history<value_t> const& h ) const
        {
            dt = rejection_factor * factor( combine( e ), dt, h ) * dt;
        }

        /**
         * @brief factor of the time step
         *
         * @param err error of the attempt
         * @param dt  time step of the attempt
         * @param h   history of the previous attempts
         */
        value_t
        factor( value_t err, value_t dt, step_history<value_t> const& h ) const
        {
            value_t const one = static_cast<value_t>( 1. );
            value_t const q   = one / static_cast<value_t>( p ); // 1/p

            // fac = err^{-1/p}
            value_t fac = std::pow( one / err, q );

            // fac = \min( fac, err_{n-1}^{1/p} fac^2 \Delta t / \Delta t_{n-1} ), only after an accepted attempt
            if ( !h.previous_rejected && h.previous_error > static_cast<value_t>( 0. ) && h.previous_dt > static_cast<value_t>( 0. ) )
            {
                fac = std::min( fac, std::pow( h.previous_error, q ) * fac * fac * ( dt / h.previous_dt ) );
            }

            value_t const fac_max = h.previous_rejected ? one : factor_max;

            return std::min( fac_max, std::max( factor_min, safety * fac ) );
        }
    };

    /**
     * @brief controller of PIROCK, port of PR #107
     *
     * The controller works on the squares of the root mean square norms (RMS\f$^2\f$), as PR #107 does: `combine` returns
     * \f$\max(E_D^2, E_R^2, (E_A^2)^{2/3})\f$, which is also the error reported by the method. With \f$err\f$ this value:
     *
     * - the raw factor is \f$err^{-1/4}\f$; every 100 attempts, the damping factor is multiplied by 0.8 if 10 attempts or more were
     *   rejected since the last update, by 1.02 if none was, and kept in \f$[0.4, 0.8]\f$;
     * - when the previous attempt was accepted and the diffusion dominates (\f$E_D^2 \geq 100\max(E_R^2, (E_A^2)^{2/3})\f$), the factor is
     *   bounded by the formula with memory \f$err_{n-1}^{1/4}\mathrm{fac}^2\Delta t/\Delta t_{n-1}\f$; there is no memory in an early
     *   rejection, where \f$E_R\f$ and \f$E_A\f$ are not known;
     * - the factor is \f$\min(\mathrm{fac}_{\max}, \max(0.1, \mathrm{damping}\times\mathrm{fac}))\f$, with \f$\mathrm{fac}_{\max}\f$ set
     *   to 1 after a rejection and to 2 after an acceptance (5 before the first one);
     * - after a rejection, the time step is multiplied by 0.8, and set to \f$10^{-5}\f$ at the tenth repeated rejection at the same time;
     * - after an acceptance that follows a rejection, the time step cannot grow;
     * - an attempt is rejected early when \f$E_D^2 \geq 1\f$.
     *
     * The statistics of this controller (attempts, damping, consecutive rejections at the same time) belong to it, as in PR #107.
     *
     * @tparam value_t type of time
     */
    template <typename value_t = double>
    struct pirock_controller
    {
        value_t maximum_factor = static_cast<value_t>( 5. );
        value_t damping_factor = static_cast<value_t>( 0.8 );

        std::size_t attempt_count         = 0;
        std::size_t rejected_since_update = 0;

        value_t previous_rejection_time    = static_cast<value_t>( 0. );
        std::size_t consecutive_rejections = 0;

        /**
         * @brief early rejection: \f$E_D^2 \geq 1\f$
         *
         * @param e errors of the attempt
         */
        template <typename errors_t>
        bool
        early_reject( errors_t const& e ) const
        {
            return e.diffusion * e.diffusion >= static_cast<value_t>( 1. );
        }

        /**
         * @brief error of the attempt: \f$\max(E_D^2, E_R^2, (E_A^2)^{2/3})\f$
         *
         * @param e errors of the attempt
         */
        template <typename errors_t>
        value_t
        combine( errors_t const& e ) const
        {
            return std::max( e.diffusion * e.diffusion, competing_error( e ) );
        }

        /**
         * @brief new time step after an accepted attempt
         *
         * @param e  errors of the attempt
         * @param dt time step of the attempt, replaced by the next one
         * @param h  history of the previous attempts
         */
        template <typename errors_t>
        void
        accept( errors_t const& e, value_t& dt, step_history<value_t> const& h )
        {
            value_t new_dt = dt * factor( e, dt, h );

            if ( h.previous_rejected )
            {
                new_dt                 = std::min( new_dt, dt );
                consecutive_rejections = 0;
            }

            maximum_factor = static_cast<value_t>( 2. );

            dt = new_dt;
        }

        /**
         * @brief new time step after a rejected attempt
         *
         * @param e  errors of the attempt
         * @param dt time step of the attempt, replaced by the next one
         * @param h  history of the previous attempts
         */
        template <typename errors_t>
        void
        reject( errors_t const& e, value_t& dt, step_history<value_t> const& h )
        {
            value_t retry_dt = static_cast<value_t>( 0.8 ) * ( dt * factor( e, dt, h ) );

            if ( previous_rejection_time == h.time )
            {
                ++consecutive_rejections;
                if ( consecutive_rejections == 10 )
                {
                    retry_dt = static_cast<value_t>( 1.0e-5 );
                }
            }
            previous_rejection_time = h.time;

            ++rejected_since_update;

            dt = retry_dt;
        }

        /**
         * @brief \f$\max(E_R^2, (E_A^2)^{2/3})\f$, the errors that compete with the diffusion (0 without reaction and advection)
         *
         * @param e errors of the attempt
         */
        template <typename errors_t>
        value_t
        competing_error( errors_t const& e ) const
        {
            value_t err = static_cast<value_t>( 0. );

            if constexpr ( errors_t::has_reaction && errors_t::is_final )
            {
                err = std::max( err, e.reaction * e.reaction );
            }
            if constexpr ( errors_t::has_advection && errors_t::is_final )
            {
                // the estimator of the advection is of order 3: ||err_A||^{2/3}, (RMS^2)^{2/3} in RMS^2
                err = std::max( err, std::pow( e.advection * e.advection, static_cast<value_t>( 2. ) / static_cast<value_t>( 3. ) ) );
            }

            return err;
        }

        /**
         * @brief factor of the time step: raw factor, memory, then bounds
         *
         * @param e  errors of the attempt
         * @param dt time step of the attempt
         * @param h  history of the previous attempts
         */
        template <typename errors_t>
        value_t
        factor( errors_t const& e, value_t dt, step_history<value_t> const& h )
        {
            value_t const err = combine( e );

            // raw factor, with the update of the damping factor every 100 attempts
            ++attempt_count;

            if ( attempt_count % 100 == 0 )
            {
                if ( rejected_since_update >= 10 )
                {
                    damping_factor *= static_cast<value_t>( 0.8 );
                }
                if ( rejected_since_update == 0 )
                {
                    damping_factor *= static_cast<value_t>( 1.02 );
                }

                damping_factor = std::min( static_cast<value_t>( 0.8 ), std::max( static_cast<value_t>( 0.4 ), damping_factor ) );

                rejected_since_update = 0;
            }

            // the error is RMS^2, hence the exponent -1/4
            value_t fac = std::pow( err, static_cast<value_t>( -0.25 ) );

            // memory, only when the diffusion dominates; a factor 10 on RMS is 100 on RMS^2
            if constexpr ( errors_t::is_final )
            {
                value_t const err_D = e.diffusion * e.diffusion;

                if ( h.previous_error != static_cast<value_t>( 0. ) && !h.previous_rejected
                     && err_D >= static_cast<value_t>( 100. ) * competing_error( e ) )
                {
                    value_t const memory_factor = std::pow( h.previous_error, static_cast<value_t>( 0.25 ) ) * fac * fac
                                                * ( dt / h.previous_dt );
                    fac = std::min( fac, memory_factor );
                }
            }

            // bounds
            if ( h.previous_rejected )
            {
                maximum_factor = static_cast<value_t>( 1. );
            }

            return std::min( maximum_factor, std::max( static_cast<value_t>( 0.1 ), damping_factor * fac ) );
        }
    };

} // namespace ponio::runge_kutta::stabilized
