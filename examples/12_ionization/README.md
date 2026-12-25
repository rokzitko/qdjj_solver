# Tutorial 12: ionization of a trapped quasiparticle

## Goal

Compute a spectrum from a discrete subgap state into the quasiparticle continuum,
including an estimate that needs no artificial broadening:

- the escape spectrum of a quasiparticle trapped in the doublet $D$, into the singlet $S$ plus a
  quasiparticle in the continuum, above the threshold $\omega_c=E_S+\Delta-E_D$;
- two estimators that check each other: flow boxes from eigenpairs and their Hellmann–Feynman
  velocities, and twist-averaged Lorentzians, also from Lanczos continued fractions;
- the same calculation with the command-line interface;
- a check against the exact continuum at $U=0$;
- the decay rate of the doublet under a gate drive, against the golden rule.

## Physics in brief

A finite bath turns the continuum above $\omega_c$ into discrete lines, whose positions and
strengths depend on the discretization. `twisted_grid(pairs, z)` cuts the band at the
boundaries $(k+z)h$ of a uniform grid in $x$, with $\xi=a\sinh x$, and mirrors them to negative
$\xi$. As the twist $z$ runs over $[0,1)$, both branches move outwards. For the interior
intervals and the partial interval next to the gap edge,

```math
\frac{\partial\lvert\xi_j\rvert}{\partial z}=\frac{w_j}{\rho}.
```

This gives a flat measure along those trajectories. The outermost interval uses its
mean energy and any tail nodes stay fixed. For one outgoing quasiparticle on an
ideal uniform lattice with fixed couplings and bound complex, twist averaging
recovers the continuum resolvent even below the level spacing. The finite bath
still requires refinement. The averaged spectrum

```math
\bar S_X(\omega)=\int_0^1\mathrm dz\sum_f W_f(z)\,\delta\bigl(\omega-\omega_f(z)\bigr)
```

is evaluated in two ways:

- **Flow boxes.** During its share $1/N_z$ of the period, a pole sweeps an interval
  $\lvert v_f\rvert/N_z$, with the Hellmann–Feynman velocity $v_f=\partial\omega_f/\partial z$. Each
  pole is spread over that interval. No broadening parameter is needed.
- **Twist-averaged Lorentzians.** For smooth, locally linear pole motion the scale
  $e^{-2\pi N_z\eta/v_{\max}}$ motivates a trial width `suggested_eta`. The even
  and odd halves of the twist set can share an error. Compare successive twist
  counts at fixed $\eta$ before reducing the width.
  `twisted_resolvent` gives the same average from Lanczos continued fractions.
  Check `metadata["converged"]` even if the total strength agrees: the
  [one-step example](../../docs/spectroscopy.md#solver-settings-and-convergence)
  preserves that strength while missing the pole structure.

The default `final_cutoff=min(cutoff+1, h.bath_modes)` makes room for one
outgoing quasiparticle in addition to the bound complex. Check the onset by refinement.
The initial and final wavefunctions then come from different truncated spaces.
For the selected doublet spin projection, the inelastic strengths are
$W_f=\lvert\langle f\vert X-\langle X\rangle_i\vert i\rangle\rvert^2$.
Both methods exclude the continuation of the initial state in the final basis.
The gate probes $n_d$ and $n_d-1$ therefore give the same spectrum.

Under a drive $A X\cos\Omega t$ with $\Omega>\omega_c$, an allowed one-photon
transition can ionize the doublet. For an isolated Lorentzian peak its full
width at half maximum estimates the decay rate. At weak drive the golden rule
gives $`\Gamma=(\pi A^2/2)\,S_X(\Omega)`$.

## Physics manual

<!-- BEGIN generated: physics-manual (tools/gen_docs.py) -->
The physics behind this tutorial is explained in the
[physics manual](../../docs/manual/README.md):

- chapter “Example: ionization of a trapped quasiparticle” (`ch:ex-ionization`)
- section “Transitions into the continuum” (`sec:continuum-spectra`)
- appendix “Twist averaging of the discretized continuum” (`app:twist`)
<!-- END generated: physics-manual -->

## Run

From the repository root, after `python -m pip install '.[plots]'` (matplotlib is needed only
for the figure):

```sh
python -B examples/12_ionization/run.py                  # quick: 16 twists, gate probe, about 30 s
python -B examples/12_ionization/run.py --profile full   # 32 twists, gate and flux probes, a decay-rate scan
```

The escape spectrum uses the reference junction of the physics manual ($U=1$, $\Gamma=0.5$,
$\phi=0.8$, $\epsilon=0.2$, half-bandwidth $10$, in units of $\Delta=1$).
Each lead uses `pairs=3`. This is the number of grid steps per side; the
partial intervals give `pairs + 1` mirrored level pairs at interior twists.
The doublet uses the QP cutoff $1$ and the final states the cutoff $2$;
both probes preserve the odd sector. The $U=0$ check uses a dot level $\epsilon=0.3$
coupled to one lead with $\Gamma=0.5$ and `pairs=10`. The decay rate is estimated for a dot
with $U=2$, $\Gamma=0.4$ at half filling, coupled to one lead with `pairs=3`, for the
drive $`0.2\,(n_d-1)\cos\Omega t`$. Both one-lead calculations use half-bandwidth
$100$. The decay calculation uses cutoff two for
both static and driven states. The physics manual uses three and projects
onto a static eigenbasis. Compare widths only after matching these settings.

The profiles differ in the number of twists, in the probes and in the drive frequencies.
The script also runs
`qdjj-solver spectrum` on a copy of `input/spectrum.json` with the number of twists of the profile.
Results are written to `runs/examples/12_ionization/<profile>/`: `results.json` with the numbers
below and the spectra, and `ionization.png`.

The same gate spectrum from the command line:

```sh
qdjj-solver spectrum examples/12_ionization/input/spectrum.json --output spectrum.json
```

## Expected results

<!-- BEGIN generated: expected-results (tools/gen_docs.py) -->
`python tools/check_tutorials.py 12_ionization` runs the quick profile and compares it with
[`reference/quick.json`](reference/quick.json); add `--profile full` for
[`reference/full.json`](reference/full.json).

| Quantity | Key | Quick profile | Full profile | Tolerance |
|---|---|---|---|---|
| Threshold $\omega_c=E_S+\Delta-E_D$, mean over the twists | `threshold` | 1.02607 | 1.02608 | ±1e-08 |
| Spread of $\omega_c$ over the twists | `threshold_spread` | 4.1e-03 | 4.2e-03 | ±1e-08 |
| Minimum level offset from $\omega_c$ over twists (`onset_offset`) | `onset_offset` | at most 1e-05 | at most 1e-05 | upper bound |
| Lorentzian half width $\eta$ from `suggested_eta(1e-3)` | `eta` | 0.1537 | 0.0798 | ±1e-06 relative |
| Half-difference of interleaved spectra, relative to the peak | `aliasing` | at most 3e-02 | at most 3e-02 | upper bound |
| Lanczos continued fractions minus eigenpair Lorentzians, relative to the peak | `lanczos` | at most 1e-04 | at most 1e-04 | upper bound |
| Frequency of the maximum of the gate spectrum | `peak_frequency` | 1.335 | 1.215 | ±1e-06 |
| Maximum of the twist-averaged gate spectrum | `peak` | 0.0403 | 0.0463 | ±1e-06 relative |
| Gate flow-box weight in whole bins above the mean threshold, $1.05\le\omega<2.6$ | `continuum_weight` | 0.0607 | 0.0607 | ±1e-06 relative |
| Smallest fraction of the gate sum rule in the computed lines | `completeness` | 0.9906 | 0.9892 | ±1e-06 relative |
| `qdjj-solver spectrum` minus the Python result | `cli_difference` | at most 1e-12 | at most 1e-12 | upper bound |
| $U=0$ threshold $\Delta-E_A$ | `exact_threshold` | 0.59799 | 0.59799 | ±1e-09 |
| $U=0$: relative $L^1$ error of the twisted flow boxes | `exact_error` | 0.0118 | 0.0087 | ±1e-05 relative |
| $U=0$: relative $L^1$ error of a single bath | `exact_error_single` | 0.185 | 0.185 | ±1e-05 relative |
| Threshold of the driven dot, $E_S+\Delta-E_D$ | `decay_threshold` | 1.2068 | 1.2068 | ±1e-08 |
| Estimated continuum onset of the driven dot at the common QP cutoff 2 | `decay_onset` | 1.5515 | 1.5515 | ±1e-06 |
| Inferred Floquet width (FWHM) at $\Omega=2.2$ | `decay_rate` | 1.673e-03 | 1.839e-03 | ±1e-04 relative |
| Golden-rule estimate for $\Omega=2.2$, including the AC Stark shift | `decay_golden` | 1.789e-03 | 1.789e-03 | ±1e-05 relative |
| Ratio of the Floquet width to the golden rule at $\Omega=2.2$ | `decay_ratio` | 0.935 | 1.028 | ±1e-04 relative |
| AC Stark shift of the dressed doublet at $\Omega=2.2$ | `decay_shift` | -1.46e-04 | -2.38e-04 | ±1e-07 |
| Largest apparent width below the estimated onset | `decay_below` | at most 2e-04 | at most 5e-04 | upper bound |
<!-- END generated: expected-results -->

The full profile gives this figure:

![Escape spectra of the doublet for gate and flux probes, the U=0 comparison with the exact continuum, and the decay rate of the driven doublet against the golden rule](expected.png)

## What to look at

The numbers below are those of the full profile.

- **Threshold.** The escape calculation illustrates the method at low cost.
  At initial cutoff one, $\omega_c=1.0261$ implies $E_D<E_S$. At cutoff two,
  used in the physics manual, $E_D>E_S$. A small spread over twists cannot
  resolve this change in ground-state parity. With final cutoff two, the
  smallest level offset above the estimated edge over all twists is $7\times10^{-9}$.
- **Panel (a).** A single bath ($z=0.5$, grey) broadened with the same $\eta$ has its largest peak
  at $\omega=1.77$, where the continuum has no feature. The flow boxes rise at $\omega_c$ and peak
  just above it. The twist-averaged Lorentzians ($\eta=0.080$ for 32 twists, $0.154$ for 16) are
  the same spectrum smoothed with that $\eta$; their peak is $0.0463$ at $\omega=1.215$.
- **Two estimators.** For the gate probe the Lanczos continued fractions agree with the
  eigenpair Lorentzians to $4\times10^{-6}$ of the peak. The even/odd aliasing estimate is
  1.6% of the peak. The lines below $\omega=12$ carry at least 98.9% of the
  connected sum rule.
- **Panel (b).** The flux probe has a sharp peak at the threshold, where the BCS density of
  states of the outgoing quasiparticle diverges; in the gate spectrum this edge is weaker.
- **Command line.** The input file specifies 16 twists. With the same twist count
  and width, the CLI and Python give the same Lorentzians at the common grid points.
- **Panel (c).** At $U=0$ the single bath misses the exact continuum by 18.5% (relative $L^1$
  error of the binned spectrum), the twist average by 0.87% (1.18% with 16 twists).
- **Panel (d).** At the common QP cutoff $2$, the dashed onset estimate
  ($1.552$) adds the smallest level offset over twists to the mean threshold
  ($1.207$, dotted). The golden-rule curve uses the static spectrum at the
  drive frequency. For the ratios, the script averages it over a bin of width
  $0.02$ centred on $\Omega$ plus the AC Stark shift. Above the estimated onset the
  Floquet width agrees with the golden rule to 3% at $\Omega=2.2$ and within 13% for
  $1.8\le\Omega\le2.6$. Just above the onset, at $\Omega=1.6$, the static spectrum rises steeply,
  and the two differ by a factor of two. Below the one-photon onset the apparent
  width, at most $2.7\times10^{-4}$, includes the twist dependence of the AC Stark
  shift. Check the bath and possible multiphoton channels before inferring a lifetime.

### Separate bath and QP errors

The table uses 32 twists, with the same cutoff $q$ for both bound complexes in
$\omega_c=1+E_S-E_D$. The outgoing QP enters only in the subsequent spectrum.

| `pairs` per lead | $q$ | Mean threshold | Maximum minus minimum |
|---:|---:|---:|---:|
| 3 | 1 | 1.026078 | 0.004169 |
| 6 | 1 | 1.027201 | 0.000475 |
| 3 | 2 | 0.902160 | 0.009016 |
| 6 | 2 | 0.903695 | 0.000996 |

Doubling `pairs` reduces the spread at either cutoff. The mean
still changes with bath size, and the change with $q$ is much larger. These
two refinements alone leave the continuum threshold uncertain. Reproduce the table
without computing the high-energy final states:

```python
import numpy as np
from qdjj_solver import Sector, solve, twist_points
from qdjj_solver.qp_solver import reference_factory

for q in (1, 2):
    for pairs in (3, 6):
        junction = reference_factory(pairs, u=1., gamma=.5, phi=.8, detuning=.2,
                                     bandwidth=10., symmetry=False)
        edges = []
        for z in twist_points(32):
            h = junction(z)
            es = solve(h, cutoff=q, sector=Sector(0, 0)).energies[0]
            ed = solve(h, cutoff=q, sector=Sector(1, 1)).energies[0]
            edges.append(1 + es - ed)
        print(pairs, q, f"{np.mean(edges):.6f}", f"{np.ptp(edges):.6f}")
```

## Try next

- In the quick profile reduce `twists` from 16 to 8. `suggested_eta` nearly
  doubles to $0.30$ and the threshold is smeared over a wider range.
- Insert `probe = lambda h: h.probe("charge") - 1.` at the start of
  `escape_spectrum` and run the gate-only quick profile. The flow boxes and
  both broadened spectra are unchanged.
- Pass `final_cutoff=CUTOFF` in `common` in `escape_spectrum` and set
  `spectrum.final_cutoff` to 1 in the CLI input to keep the comparisons matched.
  The odd final states then contain at most one bath quasiparticle
  and cannot describe a correlated singlet plus an outgoing
  quasiparticle: `onset_offset` grows to $0.92$.
- Change `EXACT_PAIRS` to 5 and 20. With 16 twists the error of the twist average drops from
  4.6% to 0.24%, about fourfold per doubling; the single-bath error goes from 40% to
  9%.
- Compare `DECAY_CUTOFF=2` with the physics manual's cutoff-three calculation.
  Its estimated onset is closer to the threshold. The larger calculation uses
  a static eigenbasis to limit memory use. Above $\Omega=2\Delta$ the drive
  can also break a pair; a common twist for two outgoing quasiparticles still
  requires refinement of the bath.

## Files

| File | Content |
|---|---|
| [`run.py`](run.py) | The calculation: twisted bath families, both estimators, the command-line run, the $U=0$ check, the decay rate and the figure |
| [`input/spectrum.json`](input/spectrum.json) | Input file of `qdjj-solver spectrum` for the gate spectrum |
| [`reference/quick.json`](reference/quick.json), [`reference/full.json`](reference/full.json) | Expected values and tolerances |
| [`expected.png`](expected.png) | Figure of the full profile |

The central call is a factory `z -> Hamiltonian`; `reference_factory` builds the reference model
with `twisted_grid` baths and `compress=False`:

```python
import numpy as np
from qdjj_solver import Sector
from qdjj_solver.qp_solver import reference_factory, twisted_transitions

factory = reference_factory(3, u=1., gamma=.5, phi=.8, detuning=.2, bandwidth=10., symmetry=False)
lines = twisted_transitions(factory, "charge", initial_sector=Sector(1, 1), cutoff=1, omega_max=12.,
                            twists=16)
eta = lines.suggested_eta(1e-3, window=(.6, 2.6))
smooth = lines.broadened(np.linspace(.6, 2.6, 401), eta)
```

## See also

- [Spectra into the continuum](../../docs/spectroscopy.md#spectra-into-the-continuum): estimators,
  parameters and diagnostics
- [Decay of dressed states](../../docs/floquet.md#decay-of-dressed-states) and
  [twisted grids](../../docs/bath_representations.md#twisted-grids-for-continuum-spectra)
- [Continuum spectra from the command line](../../docs/interfaces.md#continuum-spectra) and the
  [record reference](../../docs/reference/records.md#continuum-spectrum-record)
- The [tutorial index](../README.md)
