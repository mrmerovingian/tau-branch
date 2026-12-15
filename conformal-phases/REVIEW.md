# Verification record

Edition 02 · 14 December 2026 · [Full checklist in Russian](REVIEW.ru.md) · [Paper](output/pdf/conformal-phases.en.pdf)

This manuscript and its checks were developed with AI assistance, including three parallel technical reviews. All reviews to date are internal. External peer review, formal proof verification and priority remain outstanding. The manuscript has no author attribution and has not been submitted for publication.

## Scope

- **Theorem A.** The rescaled derivative norm tends to zero strongly. The inverse bound ensures a nondegenerate limit. The field-dependent Ricci test retains a factor of the cutoff after differentiation. Fubini and the Poincaré inequality give a constant averaged phase on one connected component. The example saturating the logarithmic bound has a discontinuous conformal metric at the junction.
- **Theorem B.** A first exit contradicts the summability of mean oscillations when $p>4$. Neither a trace of the scalar nor spherical symmetry is assumed.
- **Section 7.** A common full-measure set for a countable family of bands gives a single critical limit in mean under the stated extra hypotheses. A limit on every worldline would require more.
- **Theorem C.** For the two inequalities in (8.1), two chains of balls of bounded multiplicity replace the nested-ball estimate. In four dimensions the threshold is $\gamma>7$. The universal exclusion fails at equality. A local scale $\lambda$ in (8.2) accommodates changes of coordinates for rapidly increasing weights.
- **Physical limitation.** In the counterexample the wave operator diverges along a sequence of zeros of the field. It cannot arise from one smooth potential under the canonical equation. Sharpness for that system and formation of a new expanding region inside a black hole remain open.

## Evidence

Run `python3 -B verify.py` with [the pinned packages](requirements.txt). [Direct curvature](tests/check_example.py) and [the parameter family](tests/check_family.py) independently check the exact solution. [Endpoint tests](tests/check_endpoint.py) derive the operators for dimensions four and five and verify the radial formulas in general dimension. [Additional controls](tests/check_bounds.py) test the null contraction, 768 doubled balls, 12 power cases, 20 geodesic scales and 11,664 rational inequality cases. These are finite checks. Compactness, all limiting arguments and universal statements rely on the written proofs.

Section 10 lists eleven sources. Existing results on weak curvature, Sobolev traces, limiting scalar data and domain walls are distinguished from the specific local inequalities here. An independent expert review should focus on the cutoff step in § 2, coordinate consistency in § 3, the two covering chains in § 8.2 and the non-doubling weight construction in §§ 8.3–8.5.
