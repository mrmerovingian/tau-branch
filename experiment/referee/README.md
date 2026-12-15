# R2 · What the reviewer challenged

[Study](../../index.html#critique) · [Full technical audit in Russian](README.ru.md) · [Proof](../review/ray.html) · [Spacetime extension](../review/extension.html) · [Protocol](protocol.md)

Internal review 0.80 · 15 December 2026 · Three agents of the same AI system and the lead agent. External scientific peer review is pending.

**Verdict.** We found no counterexample to R2 under its stated hypotheses. We did refute two broader claims. A peak above the threshold does not ensure trapping for an arbitrary pulse. Agreement across nested grids does not guarantee adequate sampling. World priority of the combined result remains unestablished.

## Prior work

- [Maeda, Koike, Narita and Ishibashi, 1998, Theorem 2, (4.2)](https://arxiv.org/pdf/gr-qc/9712029#page=5) bound the limiting areas of two event horizons by A_B + A_C + √(A_B A_C) ≤ 12π/Λ under (i)–(vii). Set y = √(A_B/A_C). This gives √(Λ A_C/4π) ≤ √[3/(1+y+y²)], exactly our limiting function B with a different argument. R2 uses affine lengths x = P/(P+L) along one ray. Nothing here identifies x with y.
- [Y. Nomura and Remmen, 2018, (28)–(34)](https://arxiv.org/pdf/1805.09339#page=20) give both focusing equations in spherical symmetry. In four dimensions the transverse quantity K is r² times the transverse expansion. The mixed stress component vanishes for the canonical massless scalar. For general matter the longitudinal null energy condition alone cannot replace K′ ≥ r² − 1.
- The string equation of Krein is reported in [Barnes, 1969, p. 43 before (2)](https://msp.org/pjm/1969/29-1/pjm-v29-n1-p04-s.pdf#page=2). In √X tan√X = t/(1−t), setting t = δ/H and √X = ωδ gives precisely ω tan(ωδ) = 1/(H−δ). Krein optimizes an eigenvalue at fixed string mass. We checked Barnes's presentation. The original was not available in full. [Weaver, 1993, Fig. 7, (3)](https://lss.fnal.gov/archive/other/ssc/ssc-n-835.pdf#page=6) gives the same condition for a lens and drift with lengths δ and H−δ. The switching equation itself cannot be claimed as original.
- Related estimates address [null cone areas](https://arxiv.org/pdf/1008.0524#page=8), [weighted cone comparison](https://arxiv.org/pdf/2408.08986#page=44), [affine size](https://arxiv.org/pdf/2206.09404#page=3), [outer marginal surfaces](https://arxiv.org/pdf/gr-qc/9309004#page=5), [more general marginal surfaces](https://arxiv.org/pdf/2604.18474#page=6), [sufficient criteria for trapping](https://arxiv.org/pdf/2005.03434#page=2) and [gluing at the Nariai threshold](https://arxiv.org/pdf/2611.34542#page=45).

**Candidate contribution.** Combining classical comparisons at fixed x and finite G with the transverse integral gives a strict radius inequality and a sharp supremum for the pair of ray equations. We did not locate this full statement in the cited passages. The search covered public articles, arXiv text and semantic queries, references and analogues from optics and string equations. See the Russian report for queries. No exhaustive MathSciNet or zbMATH search was performed. An equivalent formulation or a stronger existing result remains possible.

## Independent derivation

With [the notation of R2](../review/ray.html), q = −f′/f satisfies q(0) < 0 and q′ = q² + T/2. Before its first pole, y = ω tan(ωz) satisfies y′ = y² + G/2. Since (y−q)′ ≥ (y+q)(y−q), an integrating factor gives q < y. Positivity and concavity up to H impose q ≤ 1/(H−z). The derivative of the difference of the two caps at a crossing is ω². Thus there is at most one crossing before the pole. Integrating the tighter cap gives f > F for z > 0. F follows a cosine then its tangent to (H,0), or stays a cosine up to 1. Hence b²I < J < 1. The sharpness argument approximates the switch by smooth profiles with a strictly positive initial slope. Equality is excluded. This proves sharpness on one ray only.

At fixed 0 < x < 1 the tighter cap increases weakly with G and strictly near zero, so I⁻¹ᐟ² rises continuously and strictly from 1 toward B. Positive inverse thresholds exist for 1 < b < B. At x = ½, b = 6/5 satisfies the old test b² < 12/7. But at G = 2, s = ½, R3 gives b²A = 6301/6000 > 1. This proves a strict improvement over that test. At x = ½ with an interior switch set u = tan(ωδ), p = 1+u arctan u. Then G = (arctan u + 1/u)²/2 and I = 1 − (4/p+p²)/(12(1+u²)). [Rational arctangent arithmetic](code/branch-tau-opponent-r2.py) confirms all five thresholds and [encloses the ratio](reports/inverse.txt) between 12.8604234861139046614 and 12.8604234861139046615.

## Counterexamples and limits

1. **Short pulse.** Take x = ½, b = 1.20 and peak 3 over a support of length at most 0.05. Then E = ∫T ≤ 0.15. For v = f′(0)>0 concavity gives f(s) ≤ 1+vs. The integral equation gives f(z) ≥ (1+vz)(1−E/2) for 0 ≤ z ≤ 1. Hence J > (1.20 × 0.925)² = 1.2321, contradicting J < 1 despite a peak above 2.7129.
2. **Missing past.** Set f = cos z + 0.001 sin z on [0,1], G = 2, b = 1.17. Then J < 0.99701 allows opposite transverse signs. But f(1)+f′(1)<0 forbids a positive concave extension up to H = 2. The x = ½ bound cannot be applied without that extension. [Rational checks](verify.py).
3. **Initial direction.** For b ≥ 1 concavity forces r′(0) > (3b−√(12−3b²))/2 ≥ 0. Both headline radii require an initially anti-trapped sphere. The previous negative-slope family was designed to maintain its sign, as proved in the Russian report. Its 4,017 accepted outcomes check implementation.
4. **Sampling.** Adding 10 sin(2π·4096u) to the field derivative along the initial characteristic of 0.79 case 92415 changes no RK4 samples on seven dyadic grids. The [index-form calculation](code/branch-tau-alias.py) proves the new radius has a zero before u = 2. [Finer sampling](reports/alias.txt) finds a sign change near u = 0.441. The modified input violates the positivity hypothesis. It was not in the original four families.
5. **Old screen.** 35,857 satisfied the original protocol and the extra completion and sign check. Applying all filters again on 128, 256 and 512 would retain 35,856 of them. The discrepancy for case 81837 rose to 0.021668 at N = 512, then fell to 0.000183 at N = 6176. See id −1 in [the refinement table](reports/resolved.csv).

## Five-minute experiment

The original 26.81 s measured the three main grids, equivalent to 235.53 CPU seconds. The new [nine batches](reports/blocks.csv) took 304.75 s elapsed, 2748.98 CPU seconds on ten Apple M5 threads. [Run log and hashes](reports/run.json). Each of 73,728 configurations ran on four grids. The [new profiles](code/stress.cpp) include a front, a bipolar wave, an oscillatory packet, a narrow Gaussian, a modulated front and a terminal half-packet. Eight start positions and seven probing rays were available. We varied the other phase independently and reduced amplitudes for 20,488 inputs during backward shooting to preserve positive initial radii. Both studies share the same evolution scheme. These are designed stress cases.

Gates retained 46,944 → 45,114 → 42,236 → 42,147 after signs, residuals, convergence and sign margins. Of these 22,867 had b > 1, all with a positive initial slope. [Summary](reports/result.json). Raw R2 violations by grid fell from 10 to 1, 0 and 0. For the stronger integral constraint the sequence was 71, 19, 3 and 0. All [90 distinct flagged inputs](reports/flags.csv) were investigated. In case 1190 the estimated peak increased from 0.015181 to 0.637246 and the margin changed from −0.004034 to +0.020606 as N increased from 128 to 6176. At 6176 all violations were gone and [85 cases qualified](reports/resolution.json). The other five exceeded the longitudinal residual tolerance. [Further grids](reports/last.json) at 8192, 11360 and 16384 resolved all five. No case was added to the fixed main selection. The smallest main gap was 0.000323338 for 52098. No rigorous between-node bound on the peak follows from these diagnostics.

The [second scoring method](code/crosscheck.py) solves θ + cot θ = Hω for the interior switch, with θ = ωδ. All 294,912 rows were processed again. R2 alone had 11 distinct candidate violations, or 90 when including the stronger inequality. [Result](reports/crosscheck.txt). Run `python3 -B code/crosscheck.py` with NumPy, the 0.79 tables, and stress-data.zip at project root or a local raw folder.

## Reproduction

From experiment/referee with Python ≥ 3.10. Raw hashes are checked automatically when stress-data.zip is in the project root or raw is unpacked here.

~~~sh
python3 -B verify.py
python3 -B code/branch-tau-opponent-r2.py
python3 -B code/branch-tau-alias.py
~~~

For a full replay use NumPy and clang++ with C++17 on a copy without existing replay or rerun folders. Alternatively unpack stress-data.zip here, skip the solver and replace replay by raw in the last three commands. The explicit batch count reproduces the same inputs across machine speeds. Last digits may vary by platform.

~~~sh
set -e
python3 -B code/run.py replay 9
python3 -B code/analyse.py replay rerun
python3 -B code/refine.py replay rerun
python3 -B code/last.py replay rerun
~~~
