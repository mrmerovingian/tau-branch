# How a neck forms · Supplement 29

[Русский](README-29.ru.md) · [Main project](https://github.com/mrmerovingian/tau-branch) · [Supplement 28](README-28.md)

<p align="center"><a href="../models/transmission/neck.html"><strong>Open the study ↗</strong></a></p>

Local edition 0.76, 15 December 2026. Extract the full archive to use the English or Russian model offline. The [mathematical manuscript](../notes/neck.ru.html) is in Russian.

## What the equations imply

A spherical solution of the Einstein equations with two canonical scalar fields starts with a single centre and strictly increasing areal radius. Later a spatial minimum of the radius forms. Two regular regions of the future boundary have different causal relations to a trapped sphere. Both have the same limiting vacuum energy. This separation follows from [causal visibility](../notes/null-dichotomy.md). The [earlier single-field theorem](../notes/phase-rigidity.md) concerns unequal limits on a regular connected future boundary. See [the construction](../notes/neck.md) and [an alternative exterior](../notes/neck-vacuum.md).

The initial slice already contains spheres for which both future light fronts grow in area. With one centre, a radially increasing initial radius, initially positive outgoing expansion and radial null convergence, an initially ordinary slice with no such spheres rules out reaching any larger sphere from a strictly trapped round sphere in the globally hyperbolic development. A particular incoming ray must have an incomplete past if growth occurs and null convergence persists to the past. See [X1–X10](../notes/crossing.md). A [separate result without symmetry](../notes/focusing.md) uses additional conditions on initial surfaces.

For positive Λ, [X11–X14](../notes/neck.ru.html#crossing-6) bound the radius b at which outgoing expansion is nonpositive. If x is the fraction of the incoming ray's affine length before the initial slice, then b√Λ < √[3 / (1 + x + x²)]. This uses initial outward expansion, no centre crossing, radial null convergence and nonnegative mixed stress on the segment after the slice. The bound can be approached in the two optical equations alone. Sharpness in a full spacetime is open.

## The record

Opposite signs of an internal field give identical geometries. An ideal sign-sensitive station distinguishes the two records after the local bounce for sufficiently small amplitude A and error at most 0.10 A aₑ². Here aₑ is the scale at preparation. The [numerical first variation](../data/neck-response.csv) is 0.178632. The sign estimate [G19](../notes/neck.ru.html#neck-eq-G19) follows analytically. No positive upper amplitude has been evaluated for a particular detector. The setup does not demonstrate transmission from far outside or creation of a universe by ordinary stellar collapse.

Earlier numerical studies include [Deng, Garriga and Vilenkin](https://arxiv.org/abs/1612.03753). See [the comparison](../notes/neck-literature.md). Internal checks included AI assistance. External peer review and priority remain open.

## Reproduction

The first two commands check integrity and six groups of tests. The last two rebuild the tables, model data and manuscript in a working copy. Tested with Python 3.14.8, NumPy 2.5.5, SymPy 1.14.0, mpmath 1.3.0, Node.js 24.22.3, KaTeX 0.16.22 and marked 17.0.5.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_neck.py
python3 -B analysis/neck.py
node analysis/sign_html.js --neck
~~~
