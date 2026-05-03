# AGHV K3 Bridge — Companion Data

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![GitHub repo](https://img.shields.io/badge/GitHub-rdnjm/AGHV--K3--Bridge--Companion-181717?logo=github)](https://github.com/rdnjm/AGHV-K3-Bridge-Companion)

Code and reproducibility artifacts accompanying the paper:

> **Five Independent Routes to phi/2 in K3 Fibonacci-Defect Protected
> Observables: Bridge Theorems and a Four-Fold Structural Bound**
> Jeremy Jacala, 2026.
> [arXiv:XXXX.XXXXX](https://arxiv.org/abs/XXXX.XXXXX) (link added after submission)

## Summary

Thirteen self-contained Python scripts that reproduce every numerical
claim in the paper, including:

- five independent unconditional derivations of the protected scalar `phi/2`
  in different observables of the K3 sigma model at the (3)^2(8) Gepner
  point with the AGHV Fibonacci topological defect line;
- four mutually independent structural obstructions to identifying `phi/2`
  with the ordinary unit-normalized K3 graviton observable;
- the geometric Hodge-by-Hodge derivation of the integer Z_10 Mukai
  lattice action via the Lefschetz fixed-point theorem.

Each numbered artifact ships as a triplet `{name}.py` (script),
`{name}.md` (writeup), `{name}.json` (numerical certificate).

## Contents

| Artifact | Cited as | Purpose |
|---|---|---|
| `56_gauged_k3_cft_construction` | Theorem 3.1 | T_gauged categorical orbifold |
| `57_pi338_direct_period_integration` | Section 6 | Picard-Fuchs RK4 monodromies |
| `58_symN_k3_fibonacci_cubic_coupling` | Theorem 3.2 | Sym^N(K3) protected ratio |
| `59_aghv_twined_genus_q_expansion` | Theorem 3.3 | AGHV twined elliptic genus |
| `61_pi338_integer_transition_matrix` | Section 6 | Galois-closed integer Gepner block |
| `62_k3_orientifold_fibonacci_gauging` | Proposition 4.3 | Orientifold non-closure |
| `63_f_grav_n10_absolute_prefactor` | Theorem 3.4 | Absolute Witten at N=10, k=1 |
| `65_routes_completeness_audit` | Table 1 | Eight-route convergence audit |
| `67_pi338_fsw_lattice_action` | Section 6 | Z_10 lattice action and discriminant |
| `68_higher_kk_absolute_witten` | Theorem 3.5 | Higher-KK absolute amplitudes |
| `69_noninvertible_symmetry_K3_embedding` | Proposition 4.4 | Non-invertible-framework non-closure |
| `70_lefschetz_z10_k3_cohomology` | Section 5 | Geometric origin of C61 decomposition |
| `71_cycle_67_70_synthesis_frame` | -- | Master synthesis |

## Requirements

Python 3.10+ and the standard scientific stack:

```sh
pip install numpy scipy sympy mpmath
```

## Usage

Each script is self-contained. From this directory:

```sh
python 56_gauged_k3_cft_construction.py
python 57_pi338_direct_period_integration.py
# ... etc
```

Each script writes its results to a JSON file alongside (overwriting any
previous run). The companion `.md` file describes the script's purpose,
method, run command, expected output, and the corresponding theorem
statement in the paper.

To run all thirteen artifacts in sequence:

```sh
for f in *.py; do echo "=== $f ==="; python "$f" > /dev/null && echo OK || echo FAIL; done
```

All thirteen are expected to print `OK` on a clean Python 3.10+ install.

## Reproducibility checks

Quick numerical spot-checks for the main theorems:

| Theorem | Script | Expected value |
|---|---|---|
| 3.1 (T_gauged) | `56_gauged_k3_cft_construction.py` | `phi/2 = 0.8090169943749475` |
| 3.2 (Sym^N) | `58_symN_k3_fibonacci_cubic_coupling.py` | ratio `phi/2`, all 5 cancellations explicit |
| 3.3 (twined genus) | `59_aghv_twined_genus_q_expansion.py` | `1/2` to 30 decimal digits across 4 modular tau |
| 3.4 (absolute Witten) | `63_f_grav_n10_absolute_prefactor.py` | `f_grav = pi^{3/2}/20000` |
| 3.5 (higher KK) | `68_higher_kk_absolute_witten.py` | non-vanishing amplitudes for SU(2)_R-allowed triples |

## License

[CC BY 4.0](LICENSE). You are free to share and adapt with attribution.

## Citation

If you use this archive, please cite both the paper and the archive
(DOI added after Zenodo upload). See [`CITATION.cff`](CITATION.cff) for
machine-readable citation metadata.

## Contact

Questions about the artifacts: jeremy@ctlyst.pro
Issues with the code: please open a GitHub issue.

## Changelog

- **v1.0.0** (2026-05-03): Initial release of the thirteen-artifact
  companion bundle accompanying the arXiv submission.
