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

* *Cold nodes.* A node is *cold* when it has not received the waves yet: at the first
  SnapWave call, when all energies start at the minimum value, or behind a wave front that has
  not arrived. Before the source and sink terms of a node are computed, the solver estimates
  the energy the node will obtain in this sweep from its inflow and its own previous energy,
  without this sweep's dissipation and without the IG sink:

  .. math::

     E_k^{est} = \sum_\theta \frac{R_\theta}{B_{0,\theta}}\, \Delta\theta, \qquad
     R_\theta = \frac{ee_{\theta,k}^{\,n}}{\Delta t} + \frac{c_{g,up}\, ee_{\theta,up}}{\Delta s}, \qquad
     B_{0,\theta} = \frac{1}{\Delta t} + \frac{c_{g,k}}{\Delta s} + \frac{D_k}{E_k} .

  The node is cold when its own lagged energy is less than 1 % of this estimate,
  :math:`E_k^{\,n} < 0.01\, E_k^{est}`. Once the node carries energy it is no longer cold, and
  at convergence no node is cold, so everything below only affects how the iteration starts.

* *IG term at cold and recovering nodes (always active).* The local incident energy enters the
  IG term twice: as the lagged energy :math:`E_k^{\,n}` that normalises the implicit sink, and
  through :math:`H_k` in the relative wave height :math:`\bar\gamma` that switches the source
  off in the surf zone. The coefficient :math:`\mathcal{S}_{\theta,k}` itself is computed from
  the fresh upwind energies. Where the node's own lagged energy is far below what flows in (a
  cold node, or a node recovering from the collapse described below), the sink rate
  :math:`\mathcal{S}_{\theta,k}/E_k^{\,n}` is then far too large: the node is kept low and is
  flagged as converged in that state. The halved :math:`\bar\gamma` would in addition switch the
  source on inside the surf zone. The IG term therefore uses

  .. math::

     E_k^{IG} = \max\left( E_k^{\,n},\; \tfrac{1}{2} \min\left( E_k^{est},\;
     \tfrac{1}{8}\rho g\, (\gamma_{max} h_k)^2 \right) \right)

  and the wave height belonging to it, with :math:`\gamma_{max}` = ``snapwave_gammax``. The
  estimate is capped at the depth-limited energy because the solved energy cannot exceed it;
  without the cap the bound stayed active at convergence in depth-limited cells. The expression
  is continuous, and it equals :math:`E_k^{\,n}` at convergence as long as the IG sink takes
  less than half of the inflow of a node.

* *Incident wave dissipation at cold nodes (option* ``snapwave_coldnode_dissipation``\ *,
  default 0).* This addresses a cold-start problem of the incident waves that exists
  independently of the IG term, also in the explicit scheme. Breaking, bottom friction and
  vegetation dissipation of a node are computed from its own energy of the previous iteration,
  which is exact at convergence. At a cold node that energy is the minimum value, so the first
  sweep runs without dissipation and overshoots strongly in the surf zone (in GLOBEX: a 0.14 m
  wave in 0.025 m water depth). The next sweeps compute a very large dissipation ratio from this
  state (Baldock with ``snapwave_baldock_exponent = 2`` gives :math:`D/E \approx 17` 1/s), which
  decays only by 25 % per iteration through its under-relaxation
  (``snapwave_relax_factor_DoverE = 0.25``). The energy then collapses to the minimum value, and
  because the convergence check compares the change of a node with the largest energy in the
  domain, the collapsed node was flagged as converged and skipped in all further iterations. In
  GLOBEX the last few wet cells of the beach then stayed at the minimum energy after the first
  SnapWave call, and later calls recovered only gradually. The convergence flag now holds such
  nodes back (see *Convergence criterion*), so they recover within the same call.

  With ``snapwave_coldnode_dissipation = 1`` the dissipation terms of a cold node are evaluated
  with the wave height belonging to :math:`E_k^{est}`, and the dissipation ratio is taken
  directly instead of under-relaxed. The node then already breaks in the first sweep, does not
  overshoot, and does not collapse. Non-cold nodes are treated exactly as before. This is the
  approach of the SnapWave version in SFINCS v2.3.0 (Faber), which always evaluated the
  dissipation from the incoming energy of the current sweep and did not show the collapse; that
  is only done at cold nodes here, because evaluating it from the upwind energy everywhere would
  lag the dissipation by one cell at convergence.

  Limitations: :math:`E_k^{est}` excludes this sweep's dissipation, so it overestimates the
  energy and the first-sweep dissipation is somewhat too strong; this is corrected in the next
  sweep, when the node is no longer cold. The 1 % threshold is a choice, not a calibrated value.
  The option is experimental and off by default. In GLOBEX it removes the first-call collapse and
  the result follows a tightly converged reference to the shoreline. In the Duck field case,
  however, the default scheme agrees with a tightly converged run of the explicit scheme to
  within 0.01 m in the swash cells, while the option produces isolated spikes of up to 0.4 m in
  wave height and 0.6 m in water level in cells at the waterline, at different cells and times.
  It is therefore not recommended for general use.

* *Convergence criterion.* The iteration stops when both the incident and the IG energy have
  converged (relative change below ``snapwave_crit``, or more than 99 % of the nodes
  converged). A node is skipped in further sweeps only when both its incident and its IG energy
  have converged. Previously only the incident energy was checked, so the IG energy could be
  left unconverged and nodes were skipped before their IG energy had converged; this matters
  more now that the IG term is coupled to the incident energy within each sweep. In Duck, on
  the later (warm-start) calls the incident energy converges almost at once while the IG energy
  still adjusts; skipping nodes on the incident check alone gave IG wave height errors of about
  9 mm against a tightly converged run, against 3 mm with both checks.

  In addition, a node is not flagged as converged while it is cold, or while its under-relaxed
  dissipation ratio :math:`D/E` still differs by more than 10 % from the value computed from its
  current energy. The convergence check compares the change of a node with the largest energy in
  the domain, so a node with little energy always looks converged, also when it has collapsed
  after the first-sweep overshoot described above and its :math:`D/E` is still decaying. Such
  nodes are now solved until they have recovered. This removes the first-call collapse of the
  shoreline cells in GLOBEX: the largest difference in incident wave height with a tightly
  converged run at the first call dropped from 7.4 mm to 1.2 mm; in Duck it changes nothing.
  The held-back nodes need no extra iterations, because the stop criterion is unchanged.

  The number of nodes not converged and held back per iteration can be written to the log for
  debugging (a commented-out line in ``snapwave_solver.f90``). The cost is more sweeps per SnapWave call
  (GLOBEX: 1.68 instead of 1.52 iterations on average; Duck: 3.6 instead of 3.0), and nodes whose
  incident energy has converged are still solved fully while their IG energy changes. Measured
  back to back, SnapWave took 0.33 s instead of 0.27 s per call in GLOBEX (about 25 % slower) and
  1.0 s instead of 0.63 s in Duck (about 60 % slower). In Duck 63 % of the node solves are needed
  only for the IG energy (GLOBEX: 6 %), so solving only the IG balance at those nodes is the
  obvious next optimisation.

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

