# Exact Asymptotics and Certified Bounds for the Weak Competitive Ratio of Secretary Trading

**Author:** Cheng Xu (`21896721a@gmail.com`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25653773.svg)](https://doi.org/10.5281/zenodo.25653773)
[![SSRN](https://img.shields.io/badge/SSRN-Abstract%207868278-003366.svg)](https://ssrn.com/abstract=7868278)
[![Paper PDF](https://img.shields.io/badge/Paper-PDF%20(20%20pages)-b31b1b.svg)](paper/main.pdf)
[![Certification](https://img.shields.io/badge/Verification-mpmath.iv%20%2B%20Exact%20%E2%84%9A-2e8b57.svg)](code/certify_bounds.py)
[![License: MIT / CC BY 4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC%20BY%204.0-blue.svg)](LICENSE)

This repository accompanies the manuscript *"Exact Asymptotics and Certified Bounds for the Weak Competitive Ratio of Secretary Trading"*, resolving the rank-based open problem **[`finance-secretary-trading-weak-ratio`](https://lefttosolve.com/p/finance-secretary-trading-weak-ratio)** (posed by Chen, Hu, Wang, Xiong, and Ye, *Online Trading as a Secretary Problem Variant*, [`arXiv:2604.15933`](https://arxiv.org/abs/2604.15933), 2026) to six significant digits and sharply tightening the unconditional general upper bound for all $n \ge 1$.

## Summary of Main Results

| Quantity | Prior Best (`arXiv:2604.15933`) | Certified in This Paper | Improvement |
| :--- | :--- | :--- | :--- |
| Rank-based $c^*_{\mathrm{rank}}$ | $[1.762391,\; 1.836833]$ | **$[1.76716855,\; 1.76717123]$** | Gap cut by **99.996%** ($7.44 \times 10^{-2} \to 2.68 \times 10^{-6}$) |
| General $c^* = \sup_{n \ge 1} c_n$ | $[1.761594^\dagger,\; 1.836833]$ | **$[1.76159416,\; 1.76717123]$** | Upper bound $-0.06966$; gap cut by **92.6%** |
| Finite-$n$ monotonicity | 6-page Appendix B ($R=2$ only) | 3-line proof ($\forall n \ge 1$) | $c_1^{\mathrm{rank}} \le c_2^{\mathrm{rank}} \le \cdots \uparrow c^*_{\mathrm{rank}}$ |
| Optimal policy & adversary | Open ($R=2$ gave $1.83683$) | $1 - t_r^* \sim \frac{A^*}{(1-A^*)r^2}$, $\mu_k^* \sim C k^{-3}$ | $\alpha^* \approx 1.30348$, $\mathrm{supp}(\mu^*) = \{1\} \cup \{k \ge 4\}$ |

> $^\dagger$ Section 6 of the paper audits Theorem 4.5 of `arXiv:2604.15933` (`1.762391`) and identifies a gap in its Ramsey sparsity / mediant step for value-aware algorithms, while confirming their single-rank bound $2e^2/(e^2+1) \approx 1.761594$ remains completely unconditional.

### Key Theorems & Computer-Assisted Certificates
1. **Finite-$n$ Monotonicity & Exact Sample-Path Dominance (Theorem 2.1):** Dummy-buyer padding yields $c_1^{\mathrm{rank}} \le c_2^{\mathrm{rank}} \le \dots \uparrow c^*_{\mathrm{rank}}$, and any continuum infinite-threshold policy transfers without loss to every finite $n \ge 1$ via a simple $O(n)$-time sorted-timestamp algorithm.
2. **Seller-Averaged Minimax LP & Bellman Super-Solution Duality (Theorem 3.1):** Averaging over the seller's arrival time yields an exact continuum LP whose dual is the backward Bellman ODE $-v'(t) = \frac{1}{t}\sum_{r \ge 1} (g_r(t) - v(t))_+$, $v(1) = 0$. Any piecewise-$C^1$ super-solution with downward jumps rigorously certifies $\lim_{n \to \infty} c_n^{\mathrm{rank}} \ge 1/\int_0^1 \bar{v}(t)\, dt$.
3. **Quadratic Threshold Law & Cubic Adversary Tail (Theorem 4.3 & Lemma 4.2):** Exact generating-function and deficit identities prove $1 - t_r^* \sim \frac{A^*}{(1-A^*)r^2}$, $p_i^* = \frac{A^*}{i(i+1)}$ for $i \ge 5$, and $\mu_k^* \sim \frac{2 S_\infty A^*}{(1-A^*)k^3}$, together with an elementary closed-form tail bound covering all $k \ge 361$.
4. **24-Digit Outward-Rounded Interval Certification (Theorem 5.1):** Certified in [`code/certify_bounds.py`](code/certify_bounds.py) using `mpmath.iv` with zero uncertified ODE solvers or quadrature rules (`width = 2.676e-06`).
5. **Exact Rational Cardinal-vs-Ordinal Separation (Theorem 6.1):** Certified in [`code/certify_cardinal_sep.py`](code/certify_cardinal_sep.py) purely in `fractions.Fraction` across all $C_5 = 42$ ratio polytopes of $\mathbb{R}_{>0}^5$: for $n=5$ and $\mathrm{OPT}(X) = \frac{31}{50}X_1 + \frac{19}{50}X_2$, an explicit scale-invariant cardinal algorithm achieves $\frac{27889}{40620} \approx 0.686583$, strictly beating the exact optimal rank-based ratio $\frac{55}{81} \approx 0.679012$ by $+\frac{8303}{1096740}$.

## Repository Structure

```text
.
├── paper/
│   ├── main.tex                   # Complete LaTeX source (with full rational certificates in Appendix A)
│   ├── references.bib             # Verified BibTeX bibliography
│   ├── main.bbl                   # Prebuilt BibTeX output (for arXiv)
│   └── main.pdf                   # Compiled 20-page manuscript (0 errors, 0 warnings, 0 overfull hboxes)
├── code/
│   ├── certify_bounds.py          # 24-digit mpmath.iv certification of Theorem 5.1 (~75s)
│   ├── certify_cardinal_sep.py    # Exact fractions.Fraction certification of Theorem 6.1 (~1.3s)
│   ├── finite_n_and_figures.py    # Exact finite-n LPs, finite-R convergence, and 4 PDF figures (~35s)
│   ├── certified_bounds_output.json
│   ├── certified_cardinal_sep.json
│   └── tables_data.json
├── figures/
│   ├── fig1_thresholds_and_q.pdf
│   ├── fig2_adversary_and_dual.pdf
│   ├── fig3_finite_n_and_R_conv.pdf
│   └── fig4_primal_profile_and_tail.pdf
├── arxiv_submission.tar.gz        # Self-contained, test-compiled flat arXiv upload bundle (with anc/)
├── PUBLISH_COPY.md                # Ready-to-use copy for GitHub, arXiv, Left to Solve, and announcements
├── SUBMISSION_CHECKLIST.md        # Step-by-step submission guide
├── CITATION.cff                   # GitHub citation metadata
├── requirements.txt
└── LICENSE
```

## Quick Start: Reproduce All Certificates & Figures

```bash
pip install -r requirements.txt

# 1. Exact rational certification of Theorem 6.1 (~1.3s)
python code/certify_cardinal_sep.py

# 2. 24-digit interval-arithmetic certification of Theorem 5.1 (~75s)
python code/certify_bounds.py

# 3. Exact finite-n / finite-R tables and all 4 vector PDF figures (~35s)
python code/finite_n_and_figures.py
```

## Preprints & Citation

- **Zenodo Concept DOI (all versions):** [`10.5281/zenodo.25653773`](https://doi.org/10.5281/zenodo.25653773)
- **Zenodo Latest Preprint (`v1.0.2`, inline PDF + archive):** [`10.5281/zenodo.25654868`](https://doi.org/10.5281/zenodo.25654868) ([Zenodo Record](https://zenodo.org/records/25654868))
- **SSRN Preprint:** [`https://ssrn.com/abstract=7868278`](https://ssrn.com/abstract=7868278)
- **Left to Solve Problem Page:** [`finance-secretary-trading-weak-ratio`](https://lefttosolve.com/p/finance-secretary-trading-weak-ratio)

```bibtex
@misc{xu2026secretary,
  author    = {Cheng Xu},
  title     = {Exact Asymptotics and Certified Bounds for the Weak Competitive Ratio of Secretary Trading},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25653773},
  url       = {https://doi.org/10.5281/zenodo.25653773},
  note      = {Also available on SSRN: https://ssrn.com/abstract=7868278}
}
```
