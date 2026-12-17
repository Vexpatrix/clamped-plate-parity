# Parity changes of the first eigenfunction of a strictly convex clamped plate

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25338742.svg)](https://doi.org/10.5281/zenodo.25338742) · [CC BY 4.0](LICENSE)

**Keywords** · clamped plate, buckling, reflection parity, eigenvalue multiplicity, biharmonic operator, spectral theory, strictly convex domain, compressed plate, sign-changing eigenfunction

[Paper (PDF)](v2/clamped-plate-parity.pdf) · [LaTeX source](v2/clamped-plate-parity.tex) · [Verification instructions](v2/anc/README.txt)

This is the second version of the paper, revised 17 December 2026. The [first version](https://doi.org/10.5281/zenodo.24799878) is in [v1/](v1/). [All versions on Zenodo](https://doi.org/10.5281/zenodo.24799877)

## Abstract

A first eigenfunction can change sign and still be even about both axes of a plate. Can stretching the plate change the symmetry itself? On an explicit family of strictly convex, real-analytic clamped plates, the first buckling eigenfunction is even, then odd, then even again under the same reflection. Vibration at a fixed compression follows the same sequence while the first eigenvalue stays positive. I enclose both crossings for each problem and a further buckling crossing on a second family. All five are transverse, with a double first eigenvalue. The proof compares the minima in the two competing symmetry classes throughout the stated ranges. Imposing just the mean normal derivative on one edge of a comparison rectangle separates the higher modes well enough for interval estimates to decide the ordering.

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
cd v2/anc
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
| [v2/clamped-plate-parity.pdf](v2/clamped-plate-parity.pdf) · [v2/clamped-plate-parity.tex](v2/clamped-plate-parity.tex) | Manuscript and LaTeX source |
| [v2/centre-lines.tex](v2/centre-lines.tex) | TikZ coordinates for the centre-line profiles in Figure 1 |
| [v2/anc/verify.py](v2/anc/verify.py) · [v2/anc/trials.json](v2/anc/trials.json) | Point checker and exact-decimal trial coefficients |
| [v2/anc/verify_ranges.py](v2/anc/verify_ranges.py) · [v2/anc/range-trials.json.gz](v2/anc/range-trials.json.gz) | Interval checker and trial polynomials for the continuum certificate |
| [v2/anc/points.csv](v2/anc/points.csv) · [v2/anc/cells.csv](v2/anc/cells.csv) | Full logs of the point and interval checks |
| [v2/anc/ellipse.py](v2/anc/ellipse.py) | Optional ellipse comparison in Section 2 |
| [v2/anc/README.txt](v2/anc/README.txt) · [v2/anc/SHA256SUMS](v2/anc/SHA256SUMS) | Verification instructions and file hashes |
| [v1/](v1/) | First version of the manuscript with its source and verification files |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.25338742). The manuscript and verification files are covered by [CC BY 4.0](LICENSE).

```bibtex
@misc{duncan2026clampedparity,
  author       = {Duncan, Daniel},
  title        = {{Parity changes of the first eigenfunction of a strictly convex clamped plate}},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25338742},
  url          = {https://doi.org/10.5281/zenodo.25338742},
  keywords     = {clamped plate, buckling, reflection parity, eigenvalue multiplicity, biharmonic operator, spectral theory, strictly convex domain, compressed plate, sign-changing eigenfunction},
  copyright    = {Creative Commons Attribution 4.0 International}
}
```

## Related work by the author

- [The magnetic Neumann disk under deformation](https://github.com/Vexpatrix/magnetic-reverse-fk)
- [Connected isospectral polygons with different torsional rigidity](https://github.com/Vexpatrix/isospectral-torsion)
