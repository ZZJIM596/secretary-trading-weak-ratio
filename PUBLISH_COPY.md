# Publication & Announcement Copy (Ready to Paste)

This file collects ready-to-paste metadata, release notes, arXiv submission fields, Left to Solve progress report text, and bilingual announcement posts for publishing the paper and repository.

---

## 1. GitHub Repository Settings & Release `v1.0.0`

- **Suggested Repository Name:** `secretary-trading-weak-ratio`
- **Short Description (<= 350 chars):**
  > Certified bounds ($1.76716855 \le c^*_{\mathrm{rank}} \le 1.76717123$) and exact quadratic/cubic boundary-layer asymptotics for zero-price secretary trading (SPVT0, arXiv:2604.15933), with 24-digit interval-arithmetic (`mpmath.iv`) and exact rational (`fractions.Fraction`) verification suites.
- **Topics / Tags:**
  `secretary-problem`, `online-algorithms`, `competitive-analysis`, `optimal-stopping`, `interval-arithmetic`, `computer-assisted-proof`, `linear-programming`, `mathematics`

### GitHub Release `v1.0.0` Notes
```markdown
## v1.0.0 — Complete Manuscript, Certified Bounds, and arXiv Bundle

This release provides the complete 20-page manuscript (*Exact Asymptotics and Certified Bounds for the Weak Competitive Ratio of Secretary Trading*), all four vector PDF figures, the flat `arxiv_submission.tar.gz` bundle, and 100% self-contained verification scripts.

### Highlights
- **Certified Rank-Based Competitive Ratio (Theorem 5.1):** `1.7671685539 <= c*_rank <= 1.7671712295` (bracket width `2.68e-6`, reducing the prior gap in `arXiv:2604.15933` by 99.996%), verified in 24-digit outward-rounded interval arithmetic (`code/certify_bounds.py`).
- **Unconditional Universal Upper Bound (Theorems 2.1 & 5.1):** `c_n <= 1.7671712295` for **all** `n >= 1` and **all** online algorithms (improving `1.83683` by `0.06966`, closing 92.6% of the general gap to `2e^2/(e^2+1) = 1.761594`).
- **Exact Asymptotics (Theorem 4.3):** Quadratic boundary-layer thresholds `1 - t_r* ~ A*/((1-A*) r^2)` (`alpha* ~ 1.30348`) and cubic adversary tail `mu_k* ~ 2 S_inf A*/((1-A*) k^3)` on support `{1} U {k >= 4}`.
- **Audit & Exact Rational Cardinal-vs-Ordinal Separation (Theorem 6.1):** Identifies the Ramsey sparsity/mediant gap in Theorem 4.5 of `arXiv:2604.15933` and certifies purely in `fractions.Fraction` across all 42 ratio polytopes that cardinal beats ordinal (`27889/40620 > 55/81`) for `n=5`, `OPT = (31/50) X_1 + (19/50) X_2` (`code/certify_cardinal_sep.py`).
```

---

## 2. arXiv Submission Form (`https://arxiv.org/submit`)

- **Upload File:** `arxiv_submission.tar.gz` (already flat-packaged with `main.tex`, `main.bbl`, 4 vector PDF figures, and `anc/` Python scripts; independently test-compiled cleanly to 20 pages with 0 warnings)
- **Primary Category:** `math.OC` (Optimization and Control) *(alternative: `cs.DS`)*
- **Cross-list Categories:** `cs.DS` (Data Structures and Algorithms), `cs.GT` (Computer Science and Game Theory), `math.PR` (Probability)
- **Title:**
  ```text
  Exact Asymptotics and Certified Bounds for the Weak Competitive Ratio of Secretary Trading
  ```
- **Authors:**
  ```text
  Cheng Xu
  ```
- **MSC-class:**
  ```text
  60G40, 68W27, 90C05, 91B26
  ```
- **Comments:**
  ```text
  20 pages, 4 figures, 5 tables. Accompanied by self-contained Python verification scripts in anc/ certifying all numerical bounds in 24-digit interval arithmetic (mpmath.iv) and exact rational arithmetic (fractions.Fraction). Archived code and data: https://doi.org/10.5281/zenodo.25653773 ; SSRN: https://ssrn.com/abstract=7868278
  ```
- **Abstract (plain-text LaTeX ready for arXiv form):**
  ```text
  We study the secretary problem variant for trading with a zero-price seller (SPVT0), introduced by Chen, Hu, Wang, Xiong, and Ye (arXiv:2604.15933, 2026), in which one zero-price seller and n buyers with unknown positive valuations X_1 > X_2 > ... > X_n > 0 arrive in uniformly random order. An intermediary buys irrevocably from the seller and resells to at most one subsequent buyer, competing against the weak offline benchmark OPT(X) = \sum_{i=1}^n X_i / (i(i+1)). Previously, the supremum weak competitive ratio c* = \sup_{n >= 1} c_n was bracketed only between 1.76239 and 1.83683, and characterizing the optimal multi-threshold policy remained open.

  We resolve the rank-based problem to six significant digits and sharply tighten the general upper bound. First, a three-line dummy-buyer argument establishes monotonicity c_1^{rank} <= c_2^{rank} <= ... -> c*_{rank}, and a sample-path coupling proves that any continuum infinite-threshold policy transfers without loss to all finite n >= 1 via a simple O(n)-time timestamp algorithm. Second, averaging over the seller's arrival time reduces the continuum problem to a seller-time-independent infinite-dimensional linear program whose exact dual is a backward Bellman ODE. Third, via an exact generating-function identity and deficit expansion, we prove that the optimal rank-based policy uses an infinite sequence of thresholds satisfying the quadratic boundary-layer law 1 - t_r* ~ A* / ((1 - A*) r^2) (where A* = 1/c*_{rank}), while the optimal adversary has support {1} \cup {k >= 4} (with k = 2, 3 strictly slack) and cubic tail \mu_k* ~ 2 S_\infty A* / ((1 - A*) k^3). Fourth, using 24-digit outward-rounded interval arithmetic (mpmath.iv) together with an explicit closed-form piecewise super-solution (dual) and an elementary analytic tail proof covering all k >= 361 (primal), we certify 1.76716855 <= c*_{rank} <= 1.76717123 (width 2.68 x 10^{-6}), and unconditionally c_n <= 1.76717123 for all n >= 1 and all online algorithms (closing over 92.5% of the general gap to the unconditional single-rank lower bound 2e^2/(e^2+1) \approx 1.761594 and over 99.996% of the rank-based gap). Finally, we audit the Ramsey-to-ordinal reduction in Theorem 4.5 of Chen et al., identify a gap in its sparsity/mediant step, and certify in exact rational arithmetic over all 42 ratio polytopes of R_{>0}^5 that scale-invariant cardinal algorithms strictly beat rank-based algorithms on multi-rank linear secretary objectives (27889/40620 > 55/81 for n = 5, OPT(X) = (31/50)X_1 + (19/50)X_2), while explaining quantitatively why simple ratio-cutoff rules fail to beat c*_{rank} on SPVT0 itself.
  ```

---

## 3. Left to Solve Progress Note (`finance-secretary-trading-weak-ratio`)

> Target problem: `https://lefttosolve.com/p/finance-secretary-trading-weak-ratio`

```markdown
### Progress / Resolution Note for `finance-secretary-trading-weak-ratio`

We have resolved the rank-based version of SPVT0 (`arXiv:2604.15933`) to six significant digits, unconditionally sharpened the general upper bound for all finite $n \ge 1$, and identified a subtle gap in the paper's Ramsey-to-ordinal claim (Theorem 4.5):

1. **Certified Rank-Based Competitive Ratio:**
   $$1.7671685539 \le c^*_{\mathrm{rank}} \le 1.7671712295 \quad (\text{width } 2.68 \times 10^{-6}),$$
   certified in 24-digit outward-rounded interval arithmetic (`mpmath.iv`) via an explicit closed-form piecewise super-solution of the seller-averaged backward Bellman ODE (dual) and an explicit infinite-threshold policy $t_r = 1 - \frac{257/200}{(r + 28257/20000)^2}$ ($r \ge 46$) with an elementary closed-form tail proof for all $k \ge 361$ (primal).
2. **Unconditional General Upper Bound for All $n \ge 1$:**
   By pointwise sample-path dominance of sorted-timestamp continuum policies, $c_n \le c_n^{\mathrm{rank}} \le c^*_{\mathrm{rank}} \le 1.7671712295$ holds for every $n \ge 1$ and every online algorithm (improving `1.83683` by `0.06966`).
3. **Audit of Theorem 4.5 of `arXiv:2604.15933` (Important for Formalization):**
   The proof of Theorem 4.5 (p. 16 of `arXiv:2604.15933`) relies on Lemma 3.3's Ramsey subset $V \subset \mathbb{N}$ (which may be arbitrarily sparse so $X'_2/X'_1 \to 0$) and reverses the mediant inequality for two ranks. We further certify in exact rational arithmetic (`fractions.Fraction`) across all 42 ratio polytopes of $\mathbb{R}_{>0}^5$ that scale-invariant cardinal algorithms strictly outperform rank-based algorithms on two-rank linear objectives (`27889/40620 > 55/81` for $n=5$, $\mathrm{OPT} = \frac{31}{50}X_1 + \frac{19}{50}X_2$). Thus, while $c^*_{\mathrm{rank}} = 1.767170 \pm 1.4 \times 10^{-6}$ is now settled, the general value-aware ratio $c^*$ currently stands rigorously in $[2e^2/(e^2+1),\; 1.76717123] \approx [1.761594,\; 1.767171]$, leaving $c^* \stackrel{?}{=} c^*_{\mathrm{rank}}$ as a clean open question.

Manuscript, Zenodo archival DOI (`10.5281/zenodo.25653773`), and reproducible verification scripts: https://doi.org/10.5281/zenodo.25653773 · https://github.com/ZZJIM596/secretary-trading-weak-ratio
```

---

## 4. Academic / Social Announcement Copy

### 中文推广文案（知乎 / 微信 / 公众号）
> **解决一个 2026 年在线交易秘书难题：将零价格卖家弱竞争比压缩至 6 位有效数字，并发现原论文 Ramsey 归约中的微妙漏洞**
>
> 近期陈旭瑾等人在 `arXiv:2604.15933` 中提出了零价格卖家秘书交易问题（SPVT0）：1 名 0 元卖家与 $n$ 名未知报价买家随机到达，中介低买高卖一次，竞争离线弱基准 $\mathrm{OPT}(X)=\sum_{i=1}^n \frac{X_i}{i(i+1)}$。原论文给出的弱竞争比范围为 $[1.76239, 1.83683]$，并将缩小区间与刻画最优多阈值策略列为开放问题（收录于 Left to Solve）。
>
> 在新完成的论文与全自动区间/有理数认证代码中，我们取得了五项核心进展：
> 1. **3 行虚拟买家单调性 + 逐样本路径耦合**：证明 $c_1^{\mathrm{rank}} \le c_2^{\mathrm{rank}} \le \dots \uparrow c^*_{\mathrm{rank}}$，且连续时间无穷阈值策略通过简单的 $O(n)$ 随机时间戳算法可无损适用于一切有限 $n \ge 1$。
> 2. **精确连续对偶与二次/三次边界层律**：导出卖家到达时间平均化的连续 LP 与后向 Bellman ODE，证明最优策略必须有无穷多个阈值，且逼近 $1$ 的速度满足 $1 - t_r^* \sim \frac{A^*}{(1-A^*)r^2}$（$\alpha^* \approx 1.3035$）；最优对手支撑为 $\{1\} \cup \{k \ge 4\}$（$k=2,3$ 严格松弛），尾部按 $k^{-3}$ 衰减。
> 3. **24 位区间算术严格认证（零 ODE/积分误差假设）**：锁定序数竞争比 $1.76716855 \le c^*_{\mathrm{rank}} \le 1.76717123$（区间宽度 $2.68 \times 10^{-6}$，缩小原差距 **99.996%**），并将一般在线算法对所有 $n \ge 1$ 的无条件上界从 `1.83683` 刷新至 `1.76717123`（缩小一般差距 **92.6%**）。
> 4. **审计发现原论文定理 4.5 的 Ramsey 稀疏性/中项不等式漏洞，并给出精确有理数基数-序数分离反例**：在 $n=5$、$\mathrm{OPT}=\frac{31}{50}X_1+\frac{19}{50}X_2$ 上遍历全部 42 个比值多胞体，纯有理数证明基数算法可达到 $\frac{27889}{40620} > \frac{55}{81}$，否定了多秩线性目标的通用 Ramsey 序数归约。
>
> 论文 PDF、完整 LaTeX 源码及可在 2 分钟内一键复现的 Python 认证脚本已全部开源：Zenodo 永久 DOI `https://doi.org/10.5281/zenodo.25653773`（v1.0.2 在线预览 `https://zenodo.org/records/25654868`）· SSRN `https://ssrn.com/abstract=7868278` · GitHub `https://github.com/ZZJIM596/secretary-trading-weak-ratio`

### English Announcement Copy (X / Mastodon / Mathstodon)
> New paper + computer-assisted verification suite solving the rank-based weak competitive ratio of zero-price secretary trading (SPVT0, `arXiv:2604.15933`, Left to Solve `finance-secretary-trading-weak-ratio`):
>
> - Certified 6-digit rank-based ratio via 24-digit outward-rounded interval arithmetic (`mpmath.iv`): $1.76716855 \le c^*_{\mathrm{rank}} \le 1.76717123$ (width $2.68 \times 10^{-6}$, closing 99.996% of the prior $[1.76239, 1.83683]$ gap).
> - Unconditional upper bound $c_n \le 1.76717123$ for ALL $n \ge 1$ and ALL online algorithms via pointwise sample-path dominance of an $O(n)$ infinite-threshold algorithm.
> - Exact boundary-layer asymptotics: optimal thresholds $1 - t_r^* \sim \frac{A^*}{(1-A^*)r^2}$ ($\alpha^* \approx 1.3035$), adversary support $\{1\} \cup \{k \ge 4\}$ with cubic tail $\mu_k^* \sim C k^{-3}$.
> - Audit of `arXiv:2604.15933` Thm 4.5 + exact `fractions.Fraction` proof over all 42 ratio polytopes that cardinal beats ordinal on multi-rank linear objectives ($\frac{27889}{40620} > \frac{55}{81}$).
>
> Paper & reproducible code: Zenodo DOI `https://doi.org/10.5281/zenodo.25653773` · SSRN `https://ssrn.com/abstract=7868278` · GitHub `https://github.com/ZZJIM596/secretary-trading-weak-ratio`
