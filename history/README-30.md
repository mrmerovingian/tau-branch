# The radius of a trapped sphere · Supplement 30

[Русский](../README.ru.md) · [Main project](https://github.com/mrmerovingian/tau-branch) · [Supplement 29](README-29.md)

<p align="center"><a href="../models/transmission/affine.html"><strong>Open the study ↗</strong></a></p>

Local edition 0.77, 15 December 2026. Extract the archive to use the bilingual model offline. The [mathematical manuscript](../notes/affine.ru.html) is in Russian.

## Proposed results

Consider spherical Einstein gravity with positive Λ and one canonical massless scalar field. Start from a complete Cauchy slice with one regular centre, strictly increasing areal radius and positive outgoing expansion. The incoming light ray through a strictly trapped round sphere travels affine length P before the slice and L from there to the sphere. Set x = P / (P + L), or x = 1 for an infinite past length.

1. The [least upper bound](../notes/affine.md) on the dimensionless radius b = r√Λ is B = √[3 / (1 + x + x²)]. The inequality is strict. For 0 < x < 1 one can approach B while retaining a timelike path from the sphere to a regular expanding future boundary. At x = 1 even a larger radius is unreachable.
2. For fixed 0 < x < 1 the [peak null curvature](../notes/affine-flux.md) 𝒫 along the ray normalised to L = 1 obeys lim inf (B − b)𝒫 ≥ B(1 − x)² as b approaches B. A family of smooth pulses approaches this coefficient. An observer’s energy density would require a separate normalisation.

The finite-past examples already contain anti-trapping and a white-hole singularity to the past. The theorem concerns strictly trapped spheres. The known [area bound for outer marginal surfaces](https://arxiv.org/abs/gr-qc/9309004) concerns different surfaces. The construction places no uniform cap on interior mass. Ordinary stellar collapse creating a universe and information transfer from the exterior remain open. See [literature and limitations](../notes/affine-check.md). Internal checks included AI assistance. Independent peer review and priority are pending.

## Evidence

The [nonlinear calculation](../analysis/affine.py) evolves geometry and matter on a finite characteristic rectangle. The [convergence tests](../data/affine-convergence.csv) use six profiles and five resolutions. The centre, past extension and future boundary are handled analytically. The [flux table](../data/affine-flux.csv) evaluates analytic bounds for a separate profile family. No observations enter the calculation.

## Reproduction

The first two commands check integrity and six test groups. The last two rebuild the tables, model data and manuscript in a working copy. Versions used were Python 3.14.8, NumPy 2.5.5, SymPy 1.14.0, mpmath 1.3.0, Node.js 24.22.3, KaTeX 0.16.22 and marked 17.0.5.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_affine.py
python3 -B analysis/affine.py
node analysis/sign_html.js --affine
~~~
