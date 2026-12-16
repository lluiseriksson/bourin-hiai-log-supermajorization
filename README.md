# Bourin-Hiai Log-Supermajorization Conjecture and Doubly Concave Anti-Norm Problem

Verification and formalization repository for the paper:

**Complete Resolution of Bourin and Hiai's Log-Supermajorization Conjecture and Doubly Concave Anti-Norm Problem for Geometrically Convex Operator Means**  
Author: Lluis Eriksson (December 2026)

## Overview of Results

This repository accompanies the complete unconditional resolution of both open problems posed by J.-C. Bourin and F. Hiai in *Jensen and Minkowski inequalities for operator means and anti-norms* (`arXiv:1106.2213v3`, Sept 2011; *Linear Algebra Appl.* 456 (2014), 22-53):

1. **Theorem 1 (Log-Supermajorization Characterization):** A Kubo-Ando operator mean $\sigma$ with representing function $h$ satisfies $A^{\downarrow}\,\sigma\,B^{\uparrow} \prec^{w(\log)} A\,\sigma\,B \prec^{w(\log)} A^{\downarrow}\,\sigma\,B^{\downarrow}$ for all $n \ge 1$ and $A, B \in \mathbb{M}_n^{+}$ if and only if $h$ is geometrically convex on $(0, \infty)$ (equivalently, either half alone or the Minkowski determinantal inequality on diagonal $\mathbb{M}_2^{++}$).
2. **Theorem 2 & Corollary 1 (Dual Log-Submajorization and Weighted Geometric Log-Majorization):** Geometrically concave Kubo-Ando means are characterized by two-sided log-submajorization, upgrading weighted geometric means $\#_{\alpha}$ ($\alpha \in [0, 1]$) to full two-sided log-majorization $A^{\downarrow}\,\#_{\alpha}\,B^{\uparrow} \prec_{(\log)} A\,\#_{\alpha}\,B \prec_{(\log)} A^{\downarrow}\,\#_{\alpha}\,B^{\downarrow}$.
3. **Theorem 3 (Doubly Concave Anti-Norm Inequality):** $\|\varphi(A\,\sigma\,B)\|_! \ge \|\varphi(A)\|_!\,\sigma\,\|\varphi(B)\|_!$ holds for every interval $\Omega \subset [0, \infty)$, every continuous doubly concave $\varphi : \Omega \to [0, \infty)$ (monotone or non-monotone), every geometrically convex Kubo-Ando mean $\sigma$ (including all operator $p$-means $\sigma_p$ for $0 \le p \le 1$), and every derived anti-norm $\|\cdot\|_!$.
4. **Theorem 4 (Sharp Non-Geodesic Phase Transition at $c_* = 4$):** For the rational non-geodesic family $h_c(t) = 2(1 + t + c t/(t+1))/(4+c)$ ($c \ge 0$), geometric convexity holds for $c \in [0, 4]$ and fails for all $c > 4$ with exact rational deficit $-(c-4)^3 / ((c-2)(c+4)^2)$ in every dimension $n \ge 2$.

## Verification Layers

- `verify/verify_zero_float.py`: Strict AST `(0, 0, 0)` exact-$\mathbb{Q}$ (`fractions.Fraction`) and 50-digit FLINT-Arb (`python-flint`) certification.
- `verify/hp_check.py`: Independent 60-digit `mpmath` cross-check (`HP_ALL_PASS`).
- `verify/check_tex_parity.py`: Digit-for-digit parity audit between `paper/main.tex` and `verify/cert_summary.json`.
- `tests/test_bourin_hiai.py`: `pytest -W error` suite including adversarial negative controls and singular boundary limits.
- `lean/BourinHiaiCert.lean` and `lean/AuditAxioms.lean`: Pure `Init`-only Lean 4.36.0 mechanization (`-DwarningAsError=true`, zero `sorry`/`admit`/`native_decide`, standard axioms $\subseteq \{\texttt{propext}, \texttt{Quot.sound}\}$).

## Running Locally

```bash
python verify/verify_zero_float.py
python verify/hp_check.py
python verify/check_tex_parity.py
pytest -W error -v
cd lean && lake build && lake env lean AuditAxioms.lean
```
