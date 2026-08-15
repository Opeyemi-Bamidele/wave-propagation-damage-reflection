# Wave Propagation and Damage-Induced Reflection in 1D Structural Elements Using Finite-Difference Methods

Companion piece to a separate structural health monitoring (SHM) project
([shm-vibration-anomaly-detection](https://github.com/Opeyemi-Bamidele/shm-vibration-anomaly-detection)):
that project detected damage *statistically* (via shifts in modal
frequencies); this project investigates the underlying *physical
mechanism* of how a localized stiffness loss actually affects wave
propagation, via impedance mismatch and partial reflection.

**Scope note:** this project does not perform inverse damage localization
or detection. It models the **forward** physical problem: given a
prescribed, known damaged region, how does a wave interact with it? A
natural extension, not built here would be the inverse problem:
inferring an *unknown* damage location and severity from reflected-wave
arrival time and amplitude.

## Status
- **Core 1D wave equation solver** — complete, built from first
  principles, verified against expected physics.
- **Damage extension** (spatially-varying wave speed, representing a
  locally damaged region) — complete, built from first principles,
  reflection/transmission quantified numerically.

## The physics
A vibrating 1D medium (string, rod) obeys the wave equation:
$$\frac{\partial^2 u}{\partial t^2} = c^2 \frac{\partial^2 u}{\partial x^2}$$
which is essentially $F=ma$ generalized to a continuous medium:
acceleration (left side) is proportional to local curvature (right side),
which represents the local restoring force. The wave speed
$c = \sqrt{T/\rho}$ (tension over mass density) sets how fast disturbances
travel — physically the same reasoning as "a lighter guitar string
vibrates at a higher pitch than a heavier rope under the same tension."

## Numerical method
Solved via **finite differences**: space is discretized into a grid of
points, time into discrete steps, and second derivatives are approximated
using neighboring grid values:
$$\frac{d^2u}{dx^2} \approx \frac{u(x+h) - 2u(x) + u(x-h)}{h^2}$$
Applying this to both sides of the wave equation and solving for the
future state gives the update formula:
$$u_i^{n+1} = 2u_i^n - u_i^{n-1} + c^2\frac{\Delta t^2}{h^2}\left(u_{i+1}^n - 2u_i^n + u_{i-1}^n\right)$$
A special starter formula (derived from the zero-initial-velocity
assumption) computes the first step; the general formula handles every
step after.

**Stability**: the time step must satisfy the Courant condition,
$c\Delta t/h \leq 1$ — physically, the numerical scheme's one-grid-point
"reach" per step must be at least as large as the distance the real wave
travels in that time, or the simulation can't keep up with the true
physics and becomes numerically unstable. A Courant number of 0.9 is used
throughout (a safety margin below the theoretical limit of 1.0).

## Setup
- 1D string, length 1.0 m, both ends fixed ($u=0$ at both boundaries)
- Initial condition: triangular "pluck" at the center, released from rest
- 100 spatial grid points, wave speed c = 50 m/s, Courant number 0.9

## Results
`figures/wave_snapshots.png` shows the string's shape at 9 points in
time: the initial triangular pluck splits into two half-height pulses
traveling in opposite directions, reflects off both fixed ends **with
sign inversion** (a real, expected property of fixed-boundary reflection),
passes through itself, and reforms into an inverted triangle — matching
textbook 1D wave behavior.

`figures/wave_spacetime.png` shows the same simulation as a single
space-time heatmap: the diamond/X pattern directly visualizes the wave
characteristics (lines of constant phase) splitting from the initial
pulse, reflecting off both boundaries (visible as the color flip from
blue to red), and reconverging — the entire simulation's behavior visible
in one image rather than requiring many snapshots.

## The damage extension: design and results

**Goal**: real damage in a structure causes localized stiffness loss, and
wave speed depends on stiffness ($c=\sqrt{T/\rho}$ or $\sqrt{E/\rho}$). This
extension asks: if a wave pulse travels down a structure and hits a region
of reduced stiffness, what happens? Physically, a wave crossing a boundary
between media of different wave speed undergoes **impedance mismatch**:
part of it reflects, part transmits through (reduced in amplitude) — the
same underlying principle real ultrasonic non-destructive testing (NDT)
uses to detect defects without direct access to them.

**Setup** (design choices, not physically derived — noted explicitly):
- Damaged region: x = 0.55 to 0.65 (10% of string length), c reduced from
  50 to 25 m/s (50% reduction). Placed away from both boundaries so
  damage-boundary interaction can be cleanly distinguished from
  fixed-end reflection.
- Initial pulse: Gaussian, centered at x=0.15, width (σ) = 0.03 (≈3 grid
  spacings — narrow enough to be localized, wide enough to be
  well-resolved by the grid), launched well clear of the damage region so
  its approach can be observed before interaction.

**Key implementation change from the core solver**: wave speed `c` becomes
an array (`c_field`) rather than a scalar. This has one critical
consequence for stability: the Courant condition must be satisfied
**everywhere**, so `dt` is computed using the *fastest* wave speed present
in the domain, not the slowest — verified by hand that using the slower
(damaged) speed to compute `dt` would violate the Courant condition in the
healthy region.

**Results**: in the numerical simulation, the pulse travels cleanly through
the healthy region, then splits at the damage boundary: the reflected
component reaches 21.8% of the initial pulse amplitude, while the
transmitted component reaches 39.2% — measured directly from the
simulation output, not derived from a theoretical reflection/transmission
coefficient. (Amplitude and energy coefficients are distinct quantities,
and this simplified variable-c formulation hasn't been verified against
the fully conservative variable-stiffness wave equation, so these numbers
should be read as empirical outputs of this specific numerical experiment,
not as general theoretical predictions.)

The space-time plot (`figures/damage_spacetime.png`) shows this
especially clearly: the change in trajectory slope inside the damaged
region reflects the reduced wave speed there, and the path visibly splits
into two distinct trajectories at the boundary — both effects being
independent visual confirmation that the simulated physics matches theory.

**Resolution check**: built at N=100 (≈10 grid points inside the 10%-wide
damaged region) without pre-emptively scaling up, per the "start small,
scale only if evidence demands it" approach used throughout this project.
The resulting wavefield remains visually smooth, with no obvious
grid-scale oscillations in the plotted results — so N=100 appears adequate
for this demonstration. Scaling to a finer grid was not found to be
necessary.

## Files
- `wave_solver.py` — core solver: grid setup, Courant-stable time step,
  initial condition, starter step, main time-stepping loop, both
  visualizations.
- `damage_extension.py` — damage extension: spatially-varying wave
  speed, Gaussian pulse, reflection/transmission quantification, both
  visualizations.
- `figures/` — four result plots (two per script, described above).

## Development notes
Every formula here (wave equation → finite-difference approximation →
update formula → starter formula → Courant condition) was derived by
reasoning from physical first principles before being translated into
code. Three real bugs were hit and understood along the way:
- `np.arange` with a miscalculated stop value silently produced a grid
  spanning the wrong physical length (198 points to ~2m instead of 100
  points to 1m) — fixed by switching to `np.linspace`, which guarantees
  an exact point count and exact endpoints.
- Assigning `u_prev = u0` (without `.copy()`) would have caused `u_prev`
  and `u0` to silently share the same underlying array in memory —
  demonstrated directly, and fixed by using `.copy()` throughout.
- `int(T_total / dt)` under-counted the number of simulation steps by one
  due to floating-point rounding (`164.99999999999997` truncating to
  `164` instead of the mathematically intended `165`) — a genuine
  floating-point precision artifact, not a logic error, noted rather than
  silently ignored.

## Connection to the companion SHM project
This project and the separate
[shm-vibration-anomaly-detection](https://github.com/Opeyemi-Bamidele/shm-vibration-anomaly-detection)
project form one coherent research thread, viewed from two angles:
- **This project** explains the *physical mechanism*: damage changes local
  stiffness, which changes local wave speed, which causes measurable
  reflection at the damage boundary.
- **The SHM project** demonstrates *statistical detection*: how that same
  underlying physical change eventually shows up as shifts in a
  structure's overall modal frequencies, and how to detect those shifts
  reliably despite environmental noise.

## Possible further extensions (not built)
- Vary damage severity (different c_damaged values) and quantify how
  reflected amplitude scales with severity — would turn the current
  single-case demonstration into a proper severity-response curve.
- Compare this classical finite-difference approach against a
  physics-informed neural network (PINN) solving the same problem.
- Extend to 2D (membrane/plate) wave propagation.
