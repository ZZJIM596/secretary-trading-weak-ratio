# Paper Submission Checklist (arXiv / Journal / Left to Solve)

Because external submission requires the author's real identity, affiliation, account credentials, and explicit sign-off, this package has been prepared as a complete, ready-to-submit bundle. Follow these steps when ready to publish:

## 1. Author Metadata (Required Before Submission)
- Open `paper/main.tex` and replace the `\author{...}` block with your name(s), affiliation(s), email address, and ORCID (if desired).
- Recompile `paper/main.tex` (`pdflatex` $\to$ `bibtex` $\to$ `pdflatex` $\times 2$) to update `paper/main.pdf`.

## 2. arXiv Submission Package (`math.OC` primary, `cs.DS` / `math.PR` cross-list)
1. Create a flat `.tar.gz` or `.zip` archive containing:
   - `main.tex` (update `\includegraphics{../figures/...}` to `\includegraphics{fig1_thresholds_and_q.pdf}` etc. for a flat arXiv upload)
   - `main.bbl` (arXiv prefers `.bbl` included directly alongside `.tex`, or include `references.bib`)
   - `fig1_thresholds_and_q.pdf`, `fig2_adversary_and_dual.pdf`, `fig3_finite_n_and_R_conv.pdf`, `fig4_primal_profile_and_tail.pdf`
   - Optionally attach `code/certify_bounds.py` and `code/certify_cardinal_sep.py` as arXiv **ancillary files** (`anc/`), and reference them in the manuscript's Reproducibility paragraph.
2. Recommended arXiv categories:
   - **Primary**: `math.OC` (Optimization and Control) or `cs.DS` (Data Structures and Algorithms)
   - **Cross-list**: `cs.GT` (Computer Science and Game Theory), `math.PR` (Probability)
3. Verify compilation in arXiv's preview compiler before clicking **Submit**.

## 3. Target Venues (Peer-Reviewed Journals / Conferences)
- **Journals**: *Mathematics of Operations Research*, *Operations Research*, *SIAM Journal on Discrete Mathematics*, *ACM Transactions on Economics and Computation (TEAC)*, *Foundations of Computational Mathematics*.
- **Conferences** (if an abridged conference version is desired): SODA, EC (ACM Conference on Economics and Computation), WINE, ICALP.

## 4. Reporting Progress on Left to Solve (`finance-secretary-trading-weak-ratio`)
- Problem URL: `https://lefttosolve.com/p/finance-secretary-trading-weak-ratio`
- Once the arXiv preprint has an identifier (or code is hosted on a public GitHub repo), you can submit a result note / PR to the Left to Solve repository citing:
  - Certified rank-based bracket $c^*_{\mathrm{rank}} \in [1.76716855, 1.76717123]$ (closing the rank-based gap from $0.0744$ to $2.68 \times 10^{-6}$).
  - Unconditional general upper bound $c_n \le 1.76717123$ for all $n \ge 1$ (improving Chen et al.'s `1.83683`).
  - Identification of the Ramsey sparsity/mediant gap in Theorem 4.5 of `arXiv:2604.15933` and the remaining open question $c^* \stackrel{?}{=} c^*_{\mathrm{rank}} \in [1.761594, 1.767171]$.

## 5. Independent Verification Status (Already Passed Locally)
- [x] `code/certify_bounds.py`: PASS (`mpmath.iv`, 24 dps, width `2.676e-06`, 0 errors)
- [x] `code/certify_cardinal_sep.py`: PASS (`fractions.Fraction`, all 42 polytopes dual-certified, `27889/40620 > 55/81`, 0 errors)
- [x] `code/finite_n_and_figures.py`: PASS (exact finite-$n$ LP table $n=1\dots 120$, finite-$R$ table $R=1\dots 35$, 4 vector PDF figures, 0 warnings)
- [x] `paper/main.pdf`: PASS (20 pages, 0 LaTeX errors, 0 undefined citations/refs)
