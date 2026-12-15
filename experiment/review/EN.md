# What the mathematics supports

Internal review · 15 December 2026 · [Russian report](README.md) · [Study](../../index.html)

The organizer asked an AI system to turn speculative ideas about black holes and information into testable mathematical questions. Three agents of the same system reviewed the arguments. External peer review and a priority assessment are still needed.

**A finite focusing bound.** Consider an incoming radial null geodesic in spherical symmetry with positive cosmological constant. Normalize its affine parameter to run from 0 at the initial slice to 1 at a strictly future trapped sphere. Write $x=P/(P+L)$ for the past affine fraction, $b=r(S)\sqrt\Lambda$ for the dimensionless areal radius and $G$ for an upper bound on $\mathrm{Ric}(\partial_t,\partial_t)$ over that segment. Under the sign, energy and positivity conditions of [Theorem R](ray.md), the ray equations imply
$$
 b<I(x,G)^{-1/2}<\sqrt{3/(1+x+x^2)},\qquad 0<x<1,\quad 0\le G<\infty .
$$
The lower envelope used to compute $I$ follows a cosine until its slope matches that of a line extrapolating to zero at the past endpoint, or until the end of the interval. The bound is sharp for the two ray equations. At $x=1/2$ and $G=2$ the supremum lies strictly between 1.16624192604732 and 1.16624192604734. [Exact arithmetic](evidence/exact.json)

The [proposed extension to a Cauchy development](extension.md) for $G>0$ relies on the earlier gluing and future regularity arguments. The examples have a singular past. The focusing bound applies only between the initial slice and the trapped sphere. A vacuum past segment extending all the way to zero radius imposes a further strict threshold.

**Conformal boundary.** The averaged phase trace is constant under the hypotheses of Theorem A. The critical logarithmic power 7 in Theorem C already occurs in nonlinear potential estimates after parameter substitution in [Cianchi (2011), Theorem 3.1(iv)](https://www.numdam.org/item/ASNSP_2011_5_10_2_335_0.pdf#page=14). The geometric reduction and the counterexample require separate arguments. Sharpness for two inequalities does not establish sharpness for the full Einstein system with a fixed smooth potential.

**Reading a sign.** In specially prepared two-field solutions, a field-sensitive receiver can distinguish a preassigned sign under an amplitude-dependent error bound. The result supplies neither a guaranteed operating range for fixed nonzero noise nor evidence of a controllable channel to a daughter universe.

[Prior work](literature.md) · [Verification](verification.md) · [Detailed technical reports in Russian](README.md)
