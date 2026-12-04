# Parity changes of the first mode of a strictly convex clamped plate

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24799878.svg)](https://doi.org/10.5281/zenodo.24799878) · [CC BY 4.0](LICENSE)

**Keywords** · clamped plate, buckling, reflection parity, eigenvalue multiplicity, biharmonic operator, spectral theory, strictly convex domain, compressed plate, sign-changing eigenfunction

[Paper (PDF)](clamped-plate-parity.pdf) · [LaTeX source](clamped-plate-parity.tex) · [Verification instructions](anc/README.txt)

## Abstract

The first mode of a strictly convex clamped plate can change reflection parity twice as the plate is stretched. I give an explicit family of real-analytic planar domains on which the first buckling mode is even, odd, then even under the same reflection. The clamped operator Δ² + 9Δ has the same parity sequence and a positive first eigenvalue throughout its tested span. For each problem I bracket two transverse crossings, prove that the first eigenvalue is double there, and determine the parity between and on either side of them over a finite span. A rectangle with two hinged sides supplies the eigenvalue count. Restoring the mean normal derivative on one side leaves enough separation for a residual bound to control both the first eigenvalue and its derivative.

## Main results

**Theorem 1.** The domains Ω<sub>d</sub>(a) are given by ((X/a)<sup>2</sup> + 19(X/a)<sup>d</sup>)/20 + Y<sup>2</sup> &lt; 1 for d = 4 or 6. The labels EE and OE denote modes that are even in Y and respectively even and odd in X. Each listed bracket contains exactly one crossing. At a crossing the first eigenvalue is double and the two parity branches have different derivatives. At every other point in the stated span, the first eigenvalue is simple.

| Problem | Aspect-ratio span | Crossing brackets | Parity in increasing order of a |
| --- | --- | --- | --- |
| Quartic buckling | [4, 6.5] | (4.86810, 4.86815) | EE → OE |
| Sextic buckling | [3, 6.5] | (3.55160, 3.55170) and (5.98750, 5.98800) | EE → OE → EE |
| Sextic clamped vibration under Δ² + 9Δ | [3.5, 8] | (4.50870, 4.50880) and (6.93450, 6.93500) | EE → OE → EE |

The first eigenvalue for sextic clamped vibration exceeds 1.75 throughout [3.5, 8].

## Reproducing the verification

The packaged checks ran with CPython 3.14 and `python-flint` 0.9.0. From the repository root, install the dependency and run both scripts with assertions enabled.

```sh
python -m pip install python-flint==0.9.0
cd anc
python -B -I verify.py
python -B -I verify_ranges.py
```

The point checker encloses 48 sector eigenvalues and tests 24 parity comparisons. The range checker verifies 783 interval cells covering the three full spans. It uses signs of the parity gap away from the brackets and signs of its derivative inside them. The recorded runs end with these lines.

```text
All 24 parity comparisons, five crossing brackets and compression lower bound passed.
Continuum parity and five unique crossings verified.
```

## Repository contents

| File | Contents |
| --- | --- |
| [clamped-plate-parity.pdf](clamped-plate-parity.pdf) · [clamped-plate-parity.tex](clamped-plate-parity.tex) | Manuscript and LaTeX source |
| [centre-lines.tex](centre-lines.tex) | TikZ coordinates for the centre-line profiles in Figure 1 |
| [anc/verify.py](anc/verify.py) · [anc/trials.json](anc/trials.json) | Point checker and exact-decimal trial coefficients |
| [anc/verify_ranges.py](anc/verify_ranges.py) · [anc/range-trials.json.gz](anc/range-trials.json.gz) | Interval checker and trial polynomials for the continuum certificate |
| [anc/README.txt](anc/README.txt) | Verification commands and output |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.24799878). The manuscript and verification files are covered by [CC BY 4.0](LICENSE).

```bibtex
@misc{duncan2026clampedparity,
  author       = {Duncan, Daniel},
  title        = {{Parity changes of the first mode of a strictly convex clamped plate}},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24799878},
  url          = {https://doi.org/10.5281/zenodo.24799878},
  keywords     = {clamped plate, buckling, reflection parity, eigenvalue multiplicity, biharmonic operator, spectral theory, strictly convex domain, compressed plate, sign-changing eigenfunction},
  copyright    = {Creative Commons Attribution 4.0 International}
}
```

## Related work by the author

- [The magnetic Neumann disk under deformation](https://github.com/Vexpatrix/magnetic-reverse-fk)
- [Connected isospectral polygons with different torsional rigidity](https://github.com/Vexpatrix/isospectral-torsion)
