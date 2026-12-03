# Noise stability of three equal Gaussian cells: certified bounds, angular fragmentation, and a first-moment Bellman barrier

Peiwei Wu and Qian Peng · 3 December 2026

**Version 1.0.0.** [Zenodo archival record](https://doi.org/10.5281/zenodo.24774506) · [Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex)

For every dimension at least two and every correlation 0 < rho <= 0.57020, we give a computer-assisted proof that the regular three-sector partition maximizes the Gaussian noise stability of three sets of equal measure. The proof includes 743 interval boxes and a reverse witness at 0.57111 for the three angular comparison bounds. An explicit balanced radial profile defeats separate circular rearrangement near correlation one. The paper derives a joint circle-packing bound and a thin-annulus example. For every positive correlation below one, an admissible Markov diffusion subject to the exact pointwise Gaussian first-moment constraint has payoff above the sector value. At correlation 7/10 the certified excess is greater than 2.74e-8.

Fomalhaut previously announced a positive range through 177/250. The present archive supplies independent certificates for the smaller interval and obstructions for the comparison methods. [Earlier record](https://doi.org/10.5281/zenodo.24356874)

## Verification material

| Directory | Contents |
| --- | --- |
| [half](half) | Finite-band inequality, Lean lemma, and the half-correlation computation |
| [continuation](continuation) | Interval tables, positive coverage, reverse witnesses and three Lean source files |
| [endpoint](endpoint) | Perimeter and near-one rearrangement bounds |
| [joint](joint) | Thin-annulus certificates and the first-moment comparison |
| [joint/hjb](joint/hjb) | Certified Bellman gains and separate numerical PDE diagnostics |

With Python 3, NumPy, SciPy, mpmath and a C++20 compiler, the following commands check the input hashes and recorded interval coverage and replay the radial certificates. The optional HJB grid solver also uses Numba. See [the radial report](continuation/REPORT.md) and [the Bellman notes](joint/hjb/RESULT.md) for the individual computations.

```sh
cd continuation
shasum -a 256 -c INPUTS.sha256
python3 -B audit.py
python3 -B audit.py --replay --workers 3
python3 -B audit_reverse.py
cd ../joint/hjb
python3 -B strict_gap.py
python3 -B box_gain.py
```

The four Lean files cover individual algebraic and spectral lemmas. The full analytic argument is in the paper. Numerical interval verifiers and their recorded output accompany the source. The manuscript can be compiled with Tectonic.

## Author contributions and use of AI

Peiwei Wu and Qian Peng selected the intermediate positive-correlation three-cell problem, directed the investigation of the radial–angular reach, fragmentation and first-moment obstructions, and reviewed parts of the mathematical argument and the exposition. Codex assisted with the derivations, interval verifiers, HJB solvers, Lean 4 lemma checks, literature search and manuscript. Google Gemini assisted with review, figures and typesetting.
