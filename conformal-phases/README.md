# Scalar field phase separation at a conformal boundary

**English** · [Русский](README.ru.md) · [Paper · 17 pages](output/pdf/conformal-phases.en.pdf) · [Verification](REVIEW.md) · [Interactive example](index.html) · [Main project · Branch τ](https://github.com/mrmerovingian/tau-branch)

An independent mathematical cosmology manuscript on the coexistence of scalar phases at one connected conformal boundary. External review and priority remain open.

## Results

- **A, §§ 1–3.** In a full four-dimensional collar under (1), a bounded conformal metric with bounded inverse and square-integrable first derivatives has a single constant averaged phase trace. Two open phases require at least logarithmic divergence. The exact family in §§ 5–6 attains this bound.
- **B and C, §§ 4, 8.** For a continuous nondegenerate conformal metric with first derivatives in Lᵖ for p above four, no sequence approaching a boundary point can approach the separating value. At exponent four the additional logarithmic weight gives universal exclusion exactly for γ > 7. The example at equality does not solve the canonical equation for a prescribed smooth potential.
- **Corollary, § 7.** Under the stated assumptions a bounded canonical scalar with no flat interval of the potential approaches one critical value in mean near almost every point of the component.

No symmetry assumption is needed. These results do not establish black hole formation or the birth of a universe. See the [main source](article.typ) and [§ 8](endpoint.typ) for hypotheses, proofs and literature.

## Reproduction

```sh
python3 -m pip install -r requirements.txt
python3 -B verify.py
```

The geometry test builds the connection from the metric and checks every independent Einstein component for a special solution. A separate test checks the family for symbolic parameter values. Estimates and limits are proved analytically. Use `python3 -B build.py` to rebuild only the PDFs.

The paper is part of the local Branch τ edition. The original source archive is retained.
