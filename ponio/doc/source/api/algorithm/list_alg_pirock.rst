List of IMEX stabilized methods
===============================

The PIROCK method is introduced in :cite:`abdulle:2013`. It is a second-order
partitioned IMEX scheme for problems of the form

.. math::

   \dot{u} = F_R(u) + F_D(u) + F_A(u),

where :math:`F_R` is a reaction operator, treated implicitly, :math:`F_D` is a
diffusion operator stabilized with a modified ROCK2 method and :math:`F_A` is
an advection operator treated explicitly.

.. seealso::

   The reference Fortran implementation of PIROCK is available in the
   `PIROCK archive on Yareta
   <https://yareta.unige.ch/archives/3568b2ed-243f-4595-88e8-906967559eff>`_.
   The archive contains several files; the PIROCK implementation itself is in
   ``pirock.f``.


PIROCK algorithm
----------------

The complete PIROCK scheme depends on three parameters
:math:`\alpha`, :math:`\beta` and :math:`\ell`. For a chosen
:math:`\ell` and :math:`\alpha`, the second-order condition gives

.. math::

   \beta = 1-2\alpha P'_{s-2+\ell}(0),

where :math:`P_{s-2+\ell}` is the stability polynomial associated with the
stabilized diffusion recurrence.

The method can be read in five steps.

1. Diffusion stabilization procedure.

   Starting from :math:`u^{(0)}=u^n`, the stabilized diffusion recurrence is

   .. math::

      \begin{aligned}
         u^{(1)}
         &=
         u^n+\alpha\mu_1\Delta t F_D(u^n), \\
         u^{(j)}
         &=
         \alpha\mu_j\Delta t F_D(u^{(j-1)})
         -\nu_j u^{(j-1)}
         -\kappa_j u^{(j-2)},
         \qquad j=2,\dots,s-2, \\
         u^{(j)}
         &=
         \alpha\mu_j\Delta t F_D(u^{(j-1)})
         -\nu_j u^{(j-1)}
         -\kappa_j u^{(j-2)},
         \qquad j=s-1,\dots,s-2+\ell.
      \end{aligned}

   The coefficients :math:`\mu_j`, :math:`\nu_j` and :math:`\kappa_j` are read
   from the ROCK2 coefficient table ``recf`` for :math:`j\leq s-2`
   (equivalently, up to the code degree ``mdeg``) and from ``recf2`` for the
   :math:`\ell` supplementary stages. In ponio, ``mdeg`` corresponds to
   :math:`s-2`.

   The state :math:`u^{(s-2)}` is kept for the diffusion finishing procedure,
   while the supplementary stages continue the recurrence up to
   :math:`u^{(s-2+\ell)}`.

2. Finishing procedure for diffusion.

   Starting from :math:`u^{(s-2)}`, the two diffusion finishing stages are

   .. math::

      \begin{aligned}
         u^{*(s-1)}
         &=
         u^{(s-2)}
         +\sigma_\alpha\Delta t F_D(u^{(s-2)}), \\
         u^{*(s)}
         &=
         u^{*(s-1)}
         +\sigma_\alpha\Delta t F_D(u^{*(s-1)}).
      \end{aligned}

   The corresponding embedded diffusion error estimator is

   .. math::

      err_D
      =
      \sigma_\alpha
      \left(
         1-\frac{\tau_\alpha}{\sigma_\alpha^2}
      \right)
      \Delta t
      \left(
         F_D(u^{*(s-1)})-F_D(u^{(s-2)})
      \right),

   and the completed diffusion contribution can be written as

   .. math::

      u_D=u^{*(s)}-err_D.

3. Starting value for the partitioned finishing procedure.

   The state produced after the :math:`\ell` supplementary stages is

   .. math::

      U=u^{(s-2+\ell)}.

   Thus :math:`u^{(s-2)}` and :math:`U` have distinct roles:
   :math:`u^{(s-2)}` is used for the diffusion finishing stages, whereas
   :math:`U` is the starting value for the coupling with the other partitions.

4. Finishing procedure for advection-reaction coupling.

   The remaining stages of the complete scheme are

   .. math::

      \begin{aligned}
         u^{(s+1)}
         &=
         U+\gamma\Delta t F_R(u^{(s+1)}), \\
         u^{(s+2)}
         &=
         U+\beta\Delta t F_D(u^{(s+1)})
         +\Delta t F_A(u^{(s+1)})
         +(1-2\gamma)\Delta t F_R(u^{(s+1)})
         +\gamma\Delta t F_R(u^{(s+2)}), \\
         u^{(s+3)}
         &=
         U+(1-2\gamma)\Delta t F_A(u^{(s+1)})
         +(1-\gamma)\Delta t F_R(u^{(s+1)}), \\
         u^{(s+4)}
         &=
         U+\frac{1}{3}\Delta t F_A(u^{(s+1)}), \\
         u^{(s+5)}
         &=
         U+\frac{2\beta}{3}\Delta t F_D(u^{(s+1)})
         +\frac{2}{3}\Delta t J_R^{-1}F_A(u^{(s+4)})
         +\left(\frac{2}{3}-\gamma\right)\Delta t F_R(u^{(s+1)})
         +\frac{2\gamma}{3}\Delta t F_R(u^{(s+2)}).
      \end{aligned}

5. Computation of the integration step.

   The final update is

   .. math::

      \begin{aligned}
         u^{n+1}=u_D
         &+\frac{1}{4}\Delta t F_A(u^{(s+1)})
          +\frac{3}{4}\Delta t F_A(u^{(s+5)}) \\
         &+\frac{1}{2}\Delta t F_R(u^{(s+1)})
          +\frac{1}{2}\Delta t F_R(u^{(s+2)}) \\
         &+\frac{\Delta t}{2-4\gamma}J_R^{-\ell}
          \left(
             F_D(u^{(s+3)})-F_D(u^{(s+1)})
          \right).
      \end{aligned}

The remaining coefficients used in these stages are

.. math::

   \gamma=1-\frac{\sqrt{2}}{2},
   \qquad
   J_R
   =
   I-\gamma\Delta t\frac{\partial F_R}{\partial u}(U),

and

.. math::

   \sigma_\alpha
   =
   \frac{1-\alpha}{2}+\alpha\sigma,
   \qquad
   \tau_\alpha
   =
   \frac{(\alpha-1)^2}{2}
   +2\alpha(1-\alpha)\sigma
   +\alpha^2\tau,

where :math:`\sigma` and :math:`\tau` are the corresponding ROCK2
coefficients.

The ROCK2 degree is selected dynamically at each step from the diffusion
stability requirement. ponio uses the ROCK2 stability constants
:math:`0.432` for :math:`\ell=1` and :math:`0.811` for :math:`\ell=2`, and
selects a supported ROCK2 degree ``mdeg``; the corresponding number of stages
is two more than ``mdeg``.


Variants in ponio
-----------------

ponio provides three specializations of the general PIROCK algorithm.

PIROCK for reaction-diffusion problems
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For reaction-diffusion problems, :math:`F_A=0`.

+ **name:** PIROCK for reaction-diffusion problem
+ **label in ponio:** :cpp:class:`ponio::runge_kutta::pirock::pirock_impl`
+ **helper function in ponio:** :cpp:func:`ponio::runge_kutta::pirock::pirock`
+ **stages:** dynamic number of stages
+ **order:** 2

Following the choice of parameters, ponio provides two fixed-step helper
functions:

+ :math:`\ell=2` and :math:`\alpha=1`, with
  :cpp:func:`ponio::runge_kutta::pirock::pirock_a1`
+ :math:`\ell=1` and :math:`\beta=0`, with
  :cpp:func:`ponio::runge_kutta::pirock::pirock_b0`

PIROCK for diffusion-advection problems
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For diffusion-advection problems, :math:`F_R=0`.

.. warning::

   Since the DA variant has no reaction operator, there is naturally no
   reaction Jacobian :math:`J_R`. Shampine's trick therefore cannot be used
   for this variant.

+ **name:** PIROCK for diffusion-advection problem
+ **label in ponio:** :cpp:class:`ponio::runge_kutta::pirock::pirock_DA_impl`
+ **helper function in ponio:** :cpp:func:`ponio::runge_kutta::pirock::pirock_DA`
+ **stages:** dynamic number of stages
+ **order:** 2

Following the choice of parameters, ponio provides two fixed-step helper
functions:

+ :math:`\ell=2` and :math:`\alpha=1`, with
  :cpp:func:`ponio::runge_kutta::pirock::pirock_DA_a1`
+ :math:`\ell=1` and :math:`\beta=0`, with
  :cpp:func:`ponio::runge_kutta::pirock::pirock_DA_b0`

PIROCK for reaction-diffusion-advection problems
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The complete reaction-diffusion-advection variant keeps the three operators
:math:`F_R`, :math:`F_D` and :math:`F_A`.

+ **name:** PIROCK for reaction-diffusion-advection problem
+ **label in ponio:** :cpp:class:`ponio::runge_kutta::pirock::pirock_RDA_impl`
+ **helper function in ponio:** :cpp:func:`ponio::runge_kutta::pirock::pirock_RDA`
+ **stages:** dynamic number of stages
+ **order:** 2

Following the choice of parameters, ponio provides two fixed-step helper
functions:

+ :math:`\ell=2` and :math:`\alpha=1`, with
  :cpp:func:`ponio::runge_kutta::pirock::pirock_RDA_a1`
+ :math:`\ell=1` and :math:`\beta=0`, with
  :cpp:func:`ponio::runge_kutta::pirock::pirock_RDA_b0`


Parameter choices
-----------------

ponio provides two standard choices for the free PIROCK parameters.

* :math:`\alpha=1` and :math:`\ell=2`, with
  :cpp:class:`ponio::runge_kutta::pirock::alpha_fixed`. In the
  diffusion-only case, this choice recovers the standard ROCK2 method.

* :math:`\ell=1` and
  :math:`\alpha=\frac{1}{2P'_{s-2+\ell}(0)}`, hence :math:`\beta=0`, with
  :cpp:class:`ponio::runge_kutta::pirock::beta_0`.

.. seealso::

   See the ROCK2 presentation in
   :doc:`../../user/time_integrators` for the underlying stabilized method.


Reaction stages and Shampine damping
------------------------------------

For Jacobian-based reaction problems, the implicit stages use a simplified
Newton iteration following the ``ieuler`` routine of the reference
implementation (``pirock.f:990-1054``). The same reaction Jacobian and its
factorization are reused for the first five Newton corrections. If convergence
is not reached, the Jacobian is refreshed before correction 6 and before each
following correction.

The ponio implementation applies these reaction solves to the complete state.
This differs from the reference implementation, where the reaction solves are
performed locally by blocks of size ``npdes``.

The factor :math:`J_R^{-\ell}` is the Shampine damping used in the
diffusion-reaction coupling. The same idea is used for the reaction error
estimator with :math:`J_R^{-1}`. When the reaction matrix is already
factorized by the implicit stages, ponio reuses this factorization for the
Shampine solves. The corresponding reaction-error damping is implemented in
``pirock.f:945-986``.


Adaptive time step
------------------

The embedded PIROCK variants compute one estimator for each active operator:

.. math::

   \begin{aligned}
      err_D
      &=
      \sigma_\alpha
      \left(
         1-\frac{\tau_\alpha}{\sigma_\alpha^2}
      \right)
      \Delta t
      \left(
         F_D(u^{*(s-1)})-F_D(u^{(s-2)})
      \right), \\
      err_R
      &=
      \frac{\Delta t}{6}J_R^{-1}
      \left(
         F_R(u^{(s+2)})-F_R(u^{(s+1)})
      \right), \\
      err_A
      &=
      -\frac{3}{20}\Delta t F_A(u^{(s+1)})
      +\frac{3}{10}\Delta t F_A(u^{(s+4)})
      -\frac{3}{20}\Delta t F_A(u^{(s+5)}).
   \end{aligned}

ponio stores the normalized squared RMS error

.. math::

   E(e)
   =
   \frac{1}{N}\sum_{i=1}^{N}
   \left(
      \frac{|e_i|}
           {a_{tol}+r_{tol}\max(|u_i^n|,|u_i^{n+1}|)}
   \right)^2.

The error used by the controller is

.. math::

   \begin{aligned}
      E_{RD}  &= \max(E(err_D),E(err_R)), \\
      E_{DA}  &= \max(E(err_D),E(err_A)^{2/3}), \\
      E_{RDA} &= \max(E(err_D),E(err_R),E(err_A)^{2/3}).
   \end{aligned}

A step is accepted when :math:`E<1`. Since the stored quantity is an RMS error
squared, the raw step-size factor is :math:`E^{-1/4}`. The controller then
applies the safety factor, growth bounds and, when diffusion dominates, the
memory correction.

A rejected attempt keeps :math:`(t^n,u^n)` unchanged and retries with a smaller
step. The diffusion evaluation at :math:`(t^n,u^n)` is reused on the retry.
The diffusion estimator can also reject a step before the more expensive
reaction/advection finishing stages are computed.

This follows the error-control strategy of the reference implementation, in
particular the controller in ``pirock.f:520-615`` and the normalized error
estimates around ``pirock.f:945-970``.
