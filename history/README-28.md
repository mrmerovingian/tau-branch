# A signal after the bounce · Supplement 28

[Русский](README-28.ru.md) · [Main project](https://github.com/mrmerovingian/tau-branch) · [Supplement 27](README-27.md)

<p align="center"><a href="../models/transmission/tension.html"><strong>Open the study ↗</strong></a></p>

Local edition 0.75, 15 December 2026. Extract the full archive to use the bilingual model offline. The [mathematical manuscript](../notes/tension.ru.html) is in Russian.

## Result and scope

In a spherical two-field Einstein model, two records differ by a field sign before trapping. On a later Cauchy slice all differences lie on strictly trapped spheres. The central ray leaves trapping while the region is still contracting. A sign-sensitive observer at the centre distinguishes the records after the bounce for sufficiently small signals and bounded readout error. See [E1–E5](../notes/pretrap.md). Linear response coefficients are 1.765319 and 1.569346 for the early and late preparations. These are weak-signal gains.

The [narrow-pulse estimate](../notes/narrow.md) applies to regular spherical light cones with an axis and bounded effective potential. For each fixed potential one first chooses the width and then the amplitude. The calculation gives no upper amplitude for an actual device. Detector dynamics and quantum noise remain open.

Both stations start on the inside of a pre-existing neck. Formation of that neck in ordinary collapse and communication from the exterior are unresolved. A related causal picture appears in [Vilenkin and Wall](https://arxiv.org/pdf/1312.3956#page=4). The future-boundary argument extends [Friedrich’s conformal method](https://arxiv.org/abs/1311.0700) to the two fields. Finite-time readout is independent of that extension. Internal checks included AI assistance. External review and priority remain open.

The other sections give [the inner geometry](../notes/pressure-path.md), [the potential threshold](../notes/potential-bound.md), [an exclusion result for different initial data](../notes/matter-end.md), [a local bound](../notes/tension.md) and [a mass comparison for static solutions](../notes/tension-mass.md).

## Reproduction

Run the first two commands in the extracted directory. The last two rebuild the [numerical tables](../data/tension-signal.csv) and the manuscript in a working copy. Tested with Python 3.14.8, NumPy 2.5.5, SymPy 1.14.0, mpmath 1.3.0, Node.js 24.22.3, KaTeX 0.16.22 and marked 17.0.5.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_tension.py
python3 -B analysis/tension.py
node analysis/sign_html.js --tension
~~~
