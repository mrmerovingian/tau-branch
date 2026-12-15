# R2 · Trapped sphere radius and peak focusing

[Study](../index.html) · [Русский](README.ru.md) · [English review](review/EN.html) · [Proof](review/ray.html) · [Local protocol](protocol.md) · [Prior work](review/literature.html)

15 December 2026 · Computational experiment · Local edition 0.79

**Question.** How much peak focusing is required for a strictly trapped sphere of a given size? On such a sphere both future null expansions are negative. Its location need not coincide with an outer horizon.

**At x = ½**, increasing the dimensionless radius from 1.20 to 1.30 increases the necessary threshold from 2.712908… to 34.889146… by a factor of 12.8604. This ratio concerns thresholds. Converting curvature into an energy density requires an observer. [Certified intervals](ray/inverse.csv) use rational arithmetic. At G = 2 a [separate optimizer](ray/README.md) that does not use the R2 formula bounds the radius supremum between 1.16624192565362 and 1.16624192631713.

**Scope.** The argument uses two equations on a single null ray, including sign, positivity and curvature conditions. Sharpness holds for that one-dimensional problem. The resulting inequality is necessary in spherical Einstein gravity with a canonical scalar and Λ > 0. [Realization in a full spacetime](review/extension.html) relies on additional lemmas. Priority and external review remain open. This experiment contains no new laboratory or astronomical measurements.

## Equations and observations

~~~
c = exp(h)                 g₂ = −2c du dv                Λ = 8πG_N = 1
r_uv = [c(r² − 1) − 2 r_u r_v] / (2r)
h_uv = (c + 2 r_u r_v) / r² − φ_u φ_v
φ_uv = −(r_u φ_v + r_v φ_u) / r
2(r_uu − h_u r_u) = −r φ_u²            2(r_vv − h_v r_v) = −r φ_v²
~~~

The areal radius r is expressed in units of 1/√Λ and φ is massless. We impose h = 0 on the two initial null characteristics. The code integrates constraints using fourth-order Runge–Kutta and uses a midpoint cell update with two corrections. The [solver](sim/evolve.cpp) does not use R2. [Scoring](sim/score.py) follows evolution. The second profile has a separately varied amplitude and shares a phase with the weak background of the first. Four families are sampled by design, so the frequencies are specific to these inputs.

On v = 3V/4, let P and L be integrals of c over u in [0,1] and [1,2] respectively. The fraction x = P/(P + L) uses only the available segment. From A₀ to S, t equals the integral of c from 1 to u divided by L. Here b = r(2), K = 2r r_v/L, G is the grid maximum of (L φ_u/c)², J is the integral of r² over 0 ≤ t ≤ 1. Column ru denotes dr/dt at t = 1. Require K₀ > 0 > K₁ and ru < 0. Check b²I(x,G) < J < 1, with I given by [R2](review/ray.html). The balance residual is |J − 1 − K₁ + K₀|. Columns cu and cv give relative RMS constraint residuals.

| Stage | Outcome |
|---|---|
| [Pilot](results/pilot.json) | Seed 20261214, 512 configurations, 187 with the required signs on each grid, two exact controls. A [separate scheme](checks/a5-reference.md) checks three exact solutions and a missing backreaction term. |
| [Main](results/main.json) | Seed 20261215, the same 100,000 inputs on N = 64, 128, 256. Grid size 2N × N/4. At N = 256 there were 2,734 stops and 61,223 sign exclusions. |
| [Screening](results/summary.json) | 36,034 passed signs across all grids. Residuals and convergence left 35,866. Sign margins left 35,860, the population in bins.csv. |
| [Cross-check](results/overlap.json) | Propagated increments at N = 512 on all 100,000. Three of the 35,860 stopped, confirmed at N = 2048. Two other sign changes were outside the selection. [Five cases](results/changed.csv). Final overlap 35,857, zero violations detected. |
| [Refinement](results/refine.json) | 291 cases at N = 512, 1024 and 2048, including near-boundary and systematic selections. 290 passed the original screen. See score.py for selection. |
| [Designed stress test](results/target.json) | 30 profiles at N = 512…4096. Direct subtraction passed the final cv threshold in 6 cases. [Propagating increments](sim/differences.hpp) passed all 30. Smallest margin 0.003750519. These inputs were designed after the main sweep. |
| [Initial direction](results/direction.json) | A separate control using seed 20261216, N = 128, 256 and 512. Of 4,096 cases, 4,017 qualified. Maximum b was 0.957103. |

[Additional runs](results/cross.json) moved A₀ to u = 0.5 or 1.5. Respectively, 47,273 and 7,451 passed signs alone. These groups overlap. The density plot uses N = 256 values for the final 35,857. The [ray in the banner](results/probe.csv) uses every eighth node of run 92415 at N = 2048, giving 513 samples. Margin means I⁻¹ᐟ² − b. Refinement cannot rigorously bound missed peaks between grid points. A solver stop does not diagnose a physical singularity.

## What the initial direction implies

In all 35,857 retained cases both radial derivatives are positive at the initial corner u = v = 0. The more informative sign is at A₀ inside the patch. Put a = r(0), s₀ = r′(0) in t coordinates. At s₀ ≤ 0 concavity gives r(t) ≥ b and therefore b² ≤ J < 1. The curve lies above its chord, hence a² + ab + b² ≤ 3J < 3. Since s₀ ≥ b − a we get

**s₀ > (3b − √(12 − 3b²))/2.**

This follows directly from [A4](../notes/affine.ru.html#affine-2). For b ≥ 1, K₀ > 0 and s₀ > 0 together imply that A₀ is already anti-trapped. The [slope check](sim/sign.py) returned positive s₀ for all 1,607 selected cases with b > 1. In the control with a negative incoming derivative at the corner, s₀ stayed negative in all 4,017 qualifying cases. Several parameters change in this control. It tests the implication on another family and cannot identify a causal effect from differences in frequencies. The calculation is local. It does not supply a regular centre, complete Cauchy slice, end-to-end communication channel or evidence that a daughter universe forms.

## Beyond numerical simulation

- [Lab](lab/README.md). A harmonic trap realizes one of the two equations. After independent calibration randomize 32 + 32 releases, record the signed displacement up to z = 2 and check tolerances. The transverse gravitational equation for K is absent.
- [Telescope](checks/sky.py). With [Planck VI](https://arxiv.org/pdf/1807.06209#page=16) parameters in flat ΛCDM, c/(H₀√(3ΩΛ)) is about 10.05 billion light years. In a vacuum Kottler exterior, identical mass, Λ and static observer position give the same shadow angle by [equation (14)](https://arxiv.org/pdf/1804.04898#page=4). [Thirteen synthetic examples](checks/sky.json) reproduce this relation. A viable test needs a distinguishable exterior effect robust to plasma changes. The interior G cannot be inferred from the shadow alone.

## Reproduction

Run in the experiment directory with Python ≥ 3.10. These checks are read-only and cover hashes, selection from four tables, margins, plotted data and separate mathematical controls.

~~~sh
python3 -B verify.py
python3 -B checks/sky.py
python3 -B checks/check_a5.py
(cd ray && python3 -B check.py --small && python3 -B check.py && python3 -B inverse.py)
~~~

Use a working copy for a full rerun. The following commands replace tables and logs in that copy. Use clang++ with C++17 and NumPy. The Apple M5 run used 10 CPU threads, Apple clang 21, Python 3.9.6 for launching and Python 3.14.8 with NumPy 2.5.5 for analysis. The main sweep took 26.81 s of wall time excluding compression and about 235.53 CPU seconds. The N = 512 cross-check took another 73.91 s. The two alternate starting points have hashes and summaries in the archive, with raw CSV regenerated in the scratch directory by cross.py. Timings and last digits may vary.

~~~sh
set -e
python3 -B sim/run.py pilot
python3 -B sim/run.py main
python3 -B sim/score.py
python3 -B sim/run.py refine
python3 -B sim/score.py refined
python3 -B sim/cross.py
python3 -B sim/audit.py
gzip -n -5 -c ../tmp/run079/cross512-2.csv > results/cross512.csv.gz
../tmp/run079/evolve 2048 5 20261215 @results/changed.ids results/changed.csv
clang++ -std=c++17 -O3 -ffp-contract=off sim/target.cpp -o ../tmp/run079/target
../tmp/run079/target > results/target.csv
clang++ -std=c++17 -O3 -ffp-contract=off -DINCREMENTS sim/target.cpp -o ../tmp/run079/target-delta
../tmp/run079/target-delta > results/target-delta.csv
python3 -B sim/sign.py
python3 -B sim/sign_scene.py
(cd lab && python3 -B plan.py)
python3 -B checks/sky.py --write
python3 -B sim/charts.py
python3 -B verify.py
python3 -B ../analysis/edition.py
python3 -B ../analysis/package.py
~~~
