Numerical implementation
=======

Introduction 
----------------------

Based on Leijnse (2018)


Flow-related processes
-----

Shallow water equations
%%%%%


Numerical grid
%%%%%


Momentum equations
%%%%%



Advection
%%%%%



Continuity equation
%%%%%



Stability conditions
%%%%%


Wave-related processes
-----


Swash zone modelling approach
%%%%%




Weakly reflective generating-absorbing boundary condition
%%%%%



Wave generation
%%%%%
(Work in progress)



Wave-induced setup
%%%%%
(Work in progress)


Infragravity source term in SnapWave: implicit formulation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

SnapWave solves the stationary energy balances of the incident and the infragravity (IG) waves
with a Gauss-Seidel iteration over the nodes (four sweep directions per iteration) and a
pseudo-time step :math:`\Delta t`. Per node :math:`k` and direction :math:`\theta` the
incident balance is a tridiagonal system in :math:`\theta` (the refraction terms
:math:`\pm c_\theta \partial_\theta` couple neighbouring directions and are omitted below):

.. math::

   \left( \frac{1}{\Delta t} + \frac{c_{g,k}}{\Delta s} + \frac{D_k}{E_k} \right) ee_{\theta,k}^{\,n+1}
   = \frac{ee_{\theta,k}^{\,n}}{\Delta t} + \frac{c_{g,up}\, ee_{\theta,up}}{\Delta s} - s_{inc2ig}\, src_{\theta,k} ,

and the IG balance has the same form with the IG celerities and dissipation and
:math:`+ src_{\theta,k}` as source. All dissipation terms (breaking, friction, vegetation) are
on the diagonal, i.e. implicit in the new energy. The IG source/sink term of Leijnse et al.
(2024) transfers energy from the incident to the IG waves where the bound wave shoals:

.. math::

   src_{\theta,k} = \mathcal{S}_{\theta,k}\, \frac{ee_{\theta,k}}{E_k}, \qquad
   \mathcal{S}_{\theta,k} = \alpha_{ig,fac}\; \alpha_{ig}(\beta, \bar\gamma)\; T(\bar\gamma, \beta)\;
   \sqrt{E_{ig,up}}\; \frac{c_{g,ig,up}}{h_{up}}\; \frac{\Delta S_{xx}}{\Delta s},

with :math:`\bar\gamma = \tfrac{1}{2}(H_{up}/h_{up} + H_k/h_k)` the mean relative wave height,
:math:`\beta` the bed slope towards the upwind point, :math:`\alpha_{ig}` the shoaling
parameter fitted in Leijnse et al. (2024), :math:`T` a smooth switch that turns the term off
where the incident waves break (:math:`\bar\gamma > \gamma_{fac,br}\gamma`), and
:math:`\Delta S_{xx}` the increase of the radiation stress from the upwind point to the node
(from conservative shoaling of the upwind energy for ``snapwave_ig_opt = 1``). The fraction
:math:`s_{inc2ig}` (``snapwave_shinc2ig``) of the transfer is removed from the incident waves.

The important property is that :math:`\mathcal{S}_{\theta,k}` is a *total*: it depends on the
upwind energies and on :math:`H_k`, but not on the local :math:`ee_{\theta,k}`. The factor
:math:`ee_{\theta,k}/E_k` only distributes the total over the directions. The term can
therefore be written as a rate :math:`\mathcal{S}_{\theta,k}/E_k` (1/s) times
:math:`ee_{\theta,k}`, in the same way as the dissipation :math:`D_k/E_k`.

**Explicit treatment (SFINCS up to v2.5.0).** :math:`src_{\theta,k}` was computed for the
whole field once per iteration (at the start of the first sweep) from the previous iterate,
and entered both balances as a fixed number on the right-hand side. It was the only term that
lagged one iteration behind in an otherwise implicit solver; a negative right-hand side had to
be clipped to the minimum energy, which loses energy. The option
``snapwave_iterative_srcig = 1`` recomputed the field every sweep, which reduced the lag at
the cost of a full-field pass per sweep but did not make the term implicit.

**Implicit treatment (current).** The term is evaluated at node :math:`k` inside every sweep,
after the dissipation terms and before the matrix is assembled, from the upwind energies
that were already updated earlier in the same sweep (the node loop stores :math:`E_k`,
:math:`H_k` and :math:`E_{ig,k}` immediately after each solve, so downwind nodes use them):

* the sink in the incident balance goes on the diagonal (Patankar's rule: sinks implicit,
  sources explicit),

  .. math::

     \left( \frac{1}{\Delta t} + \frac{c_{g,k}}{\Delta s} + \frac{D_k}{E_k}
     + s_{inc2ig}\, \frac{\mathcal{S}_{\theta,k}}{E_k^{\,n}} \right) ee_{\theta,k}^{\,n+1}
     = \frac{ee_{\theta,k}^{\,n}}{\Delta t} + \frac{c_{g,up}\, ee_{\theta,up}}{\Delta s} ,

  which keeps the matrix diagonally dominant and :math:`ee^{\,n+1} \geq 0` for any size of the
  sink, without clipping. This is the same construction as the shoaling sink ``srcsh`` on the
  diagonal in the standalone SnapWave code, where it works directly because ``srcsh`` is
  already a rate; for the Leijnse et al. (2024) term the total :math:`\mathcal{S}` has to be
  split off first;

* the source in the IG balance uses the incident energy just solved for this node,
  :math:`+\, \mathcal{S}_{\theta,k}\, ee_{\theta,k}^{\,n+1}/E_k^{\,n+1}`, so that sink and source
  are consistent within the sweep.

At convergence (:math:`ee^{\,n+1} = ee^{\,n}`) both treatments solve identical discrete
equations, so converged results are unchanged up to the iteration tolerance. The keyword
``snapwave_iterative_srcig`` is obsolete and ignored.

Two details make the scheme robust and fast:

* *Cold start.* The local incident energy of the node enters the IG term twice: as the lagged
  energy :math:`E_k^{\,n}` that normalises the sink coefficient, and through :math:`H_k` in the
  relative wave height :math:`\bar\gamma` that switches the source off in the surf zone. Both
  are exact at convergence, but at the first SnapWave call all energies start at the minimum
  value: the sink ratio would then be huge behind the arriving wave front and throttle the first
  sweep, and the halved :math:`\bar\gamma` would switch the source on inside the surf zone, where
  its :math:`1/h` factor makes the sink exceed the inflow. Therefore, where :math:`E_k^{\,n}` is
  less than 1 % of the energy the node would obtain in this sweep from its inflow,
  :math:`\sum_\theta (R_\theta / B_{0,\theta})\, \Delta\theta`, that estimate (and the wave
  height belonging to it) is used instead. The switch is never active at convergence.

* *Cold-start overshoot of the incident waves (pre-existing, optional fix).* At such a cold node
  the dissipation terms are evaluated with the lagged (minimum) wave height, so the first sweep
  runs without dissipation and overshoots strongly in the surf zone; the next sweeps compute a
  very large dissipation ratio from that state (Baldock with ``snapwave_baldock_exponent = 2``),
  which decays only slowly through its under-relaxation, and the energy collapses to the minimum
  and the node is flagged as converged in that state. The explicit scheme shows this in the last
  few wet nodes of a beach at every call. With ``snapwave_coldnode_dissipation = 1`` (default 0)
  the dissipation terms of a cold node are also evaluated from the inflow estimate and the
  dissipation ratio is taken directly; the first sweep then no longer overshoots and the
  shoreline nodes keep their energy. This is off by default because it changes the result in
  the last wet cells of a beach: without the collapse, the discrete balance with Baldock breaking
  can hold wave heights well above the local depth in a coarse swash cell (GLOBEX: correct
  decay to the shoreline; Duck: 0.2-0.3 m waves in 0.06 m depth, with a visible effect on the
  local water level), which exposes a limitation of the breaking formulation rather than of the
  solver.

* *Precomputation.* Everything in :math:`\mathcal{S}_{\theta,k}` that is constant during one
  solve (bed slope :math:`\beta`, the bed slope factors :math:`e^{-17.71\beta}` and
  :math:`0.017/\sqrt{\beta}` of :math:`\alpha_{ig}`, :math:`\gamma_{fac,br}(\beta)`,
  :math:`\alpha_{ig,fac}\, c_{g,ig,up}/(h_{up}\Delta s)`, the shoaling factor
  :math:`c_{g,ig,up}/c_{g,ig,k}\,(2n_k - \tfrac{1}{2})`, :math:`1/h_{up}` and
  :math:`2n - \tfrac{1}{2}`) is computed once per solve in an OpenMP loop. Per sweep and
  direction only the upwind interpolations of :math:`E`, :math:`S_{xx}`, :math:`H` and
  :math:`E_{ig}`, one exponential (the switch :math:`T`) and one square root remain, which is
  less than one tridiagonal solve.

.. figure:: ./figures/snapwave_srcig_implicit_equations.png
   :width: 800px
   :align: center

   Discretised incident and infragravity energy balances with the explicit (old) and implicit
   (new) treatment of the infragravity source/sink term, and the properties of the new scheme.

The coefficient :math:`\mathcal{S}_{\theta,k}` can be under-relaxed between sweeps with
``snapwave_relax_factor_srcig`` (default 1.0, i.e. off; 0.25 corresponds to the relaxation
used for the dissipation ratio ``snapwave_relax_factor_DoverE``). This damps the on/off
switching of :math:`T` near the breaking transition and does not change the converged
solution.


Other processes
-----



Infiltration
%%%%%



Precipitation
%%%%%


Discharge points
%%%%%


Wind forcing
%%%%%


Model limitations
-----



Computational efficiency
-----

