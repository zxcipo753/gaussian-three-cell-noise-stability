# Noise stability of three equal Gaussian cells: certified sector optimality, angular fragmentation, and a first-moment Bellman barrier

Peiwei Wu ([ORCID 0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)) and Qian Peng ([ORCID 0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485), `qianpeng@student.unimelb.edu.au`) · 5 December 2026

**Version 1.1.0.** [Zenodo concept DOI](https://doi.org/10.5281/zenodo.24774505) · [Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [SHA-256 manifest](MANIFEST.sha256)

Let $A$ be a measurable partition of $\mathbb{R}^n$ ($n \ge 2$) into three sets of equal Gaussian measure. Combining Baernstein's circular rearrangement, three quadratic angular majorants, and certified radial operator bounds, we give a computer-assisted proof that the regular three-sector partition $\Theta$ maximizes noise stability for every $0 < \rho \le 0.57020$. At $\rho = 0.57111$, an explicit mean-zero radial test function defeats every radius-dependent convex mixture of these angular majorants, confining the reach of the quadratic comparison below $0.57111$.

Near correlation one, an explicit balanced radial profile makes the individually centered arc relaxation strictly exceed $S_\rho(\Theta)$ on $0.99997 \le \rho < 1$, whereas a genuine tiling with the same profile falls strictly below $S_\rho(\Theta)$. We quantify joint circle tiling via a sharp connected-source inequality and a six-vector semidefinite moment bound, and exhibit a balanced thin annulus at $\rho = 7/10$ whose realized fragmentation loss is quadratic in its mass while connected-slice and diagonal deficits remain linear.

Finally, relaxing genuine partitions to continuous simplex martingales constrained only by the exact set of achievable Gaussian first-moment matrices, we construct an admissible Markov diffusion whose payoff strictly exceeds $S_\rho(\Theta)$ for every $0 < \rho < 1$ (with certified gain $> 2.74 \times 10^{-8}$ at $\rho = 7/10$). Consequently, no supermartingale proof relying solely on pointwise first moments can close the three-cell conjecture.

An earlier record by Fomalhaut announces optimality through $\rho = 177/250$; the present archive supplies independent certificates on $(0, 0.57020]$ and obstructions for the comparison methods ([earlier record](https://doi.org/10.5281/zenodo.24356874)).

## Verification material

| Directory | Contents |
| --- | --- |
| [half](half) | Finite-band inequality, Lean lemma, and the half-correlation computation |
| [continuation](continuation) | Interval tables, positive coverage, reverse witnesses, and three Lean 4 modules |
| [endpoint](endpoint) | Perimeter and near-one rearrangement bounds |
| [joint](joint) | Thin-annulus certificates and the first-moment comparison |
| [joint/hjb](joint/hjb) | Certified Bellman gains and separate numerical PDE diagnostics |

With Python 3, NumPy, SciPy, mpmath, and a C++20 compiler, the following commands verify the input hashes, recorded interval coverage, radial certificates, and Bellman barrier certificates (the optional HJB grid solver also uses Numba). See [continuation/REPORT.md](continuation/REPORT.md) and [joint/hjb/RESULT.md](joint/hjb/RESULT.md) for individual logs.

```sh
cd continuation
shasum -a 256 -c INPUTS.sha256
python3 -B audit.py
python3 -B audit.py --replay --workers 3
python3 -B audit_reverse.py
cd ../endpoint
python3 -B perimeter.py
cd ..
python3 -B joint/check.py
cd joint/hjb
python3 -B strict_gap.py
python3 -B box_gain.py
```

The four Lean 4 modules (`half/SmallBandwidth.lean`, `continuation/FirstMode.lean`, `continuation/AngularObstruction.lean`, `continuation/SpectralResidual.lean`) kernel-check individual algebraic and spectral lemmas; numerical interval quadratures and first-moment Bellman integrals are verified outside Lean. The manuscript compiles cleanly with Tectonic (`tectonic paper.tex`).

## Author contributions and use of AI

Peiwei Wu and Qian Peng selected the intermediate positive-correlation three-cell problem, directed the investigation of the radial-angular reach, angular fragmentation, and first-moment Bellman obstructions, and reviewed parts of the mathematical argument and the exposition. Codex assisted with deriving the analytical inequalities, implementing and replaying the interval verifiers, HJB solvers, and Lean 4 lemma checks, checking the literature, and drafting the manuscript. Google Gemini assisted with verification review, strategic diagnostics, figures, and typesetting.
