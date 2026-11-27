# Rationality and periodicity for additive arithmetic functions


This repository holds the manuscript (LaTeX source and PDF), an audit of the earlier version, and pure-Python scripts that check the elementary ingredients of the proof.

## The paper in brief

Let b ≥ 2 and let f be an integer-valued additive function (f(mn) = f(m) + f(n) for coprime m, n), with f(p) bounded and Σ_p Σ_{k≥2} \|f(p^k) − f(p^{k−1})\|/p^k < ∞.

* **Main theorem.** Σ_{n≥1} f(n)/bⁿ is rational if and only if f is periodic. Equivalently, the Lambert series Σ_{p,k} a_{p,k}/(b^{p^k} − 1) is rational iff only finitely many a_{p,k} are nonzero. The higher increments may be signed and unbounded.
* **Linear independence.** For each base b, the numbers 1, Σ ω(n)/bⁿ and Σ Ω_r(n)/bⁿ (r = 1, …, m), where Ω_r(n) = Σ_p v_p(n)^r, are linearly independent over Q. This extends Tao–Teräväinen's irrationality of Σ ω(n)/2ⁿ.
* **Rational relations.** A rational combination of admissible Lambert values is rational iff the combined array of increments has finite support.

**Method.** If Σ_p f(p)²/p converges, the argument is local, one prime at a time. If it diverges, the proof uses the Tao–Teräväinen correlation theorem and their prime-cube construction. The new steps remove large prime powers without bounds on their coefficients, then compare with an independent model whose variance tends to infinity.

## Repository layout

| Path | Contents |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | The rewritten manuscript (16 pages) |
| `AUDIT.md` | Audit of the earlier version: one corrected statement, clarified steps, reference checks, notation changes, independent confirmations |
| `original/` | The earlier version that was audited |
| `verification/` | Verification scripts (Python standard library only) |

## Running the checks

```bash
python3 verification/run_all.py
```

This runs 78 checks in about half a minute and needs no third-party packages.

| Script | What it checks |
|---|---|
| `check_A_setup_summable.py` | the Lambert identity, the growth bound, integrality of T(n), the kernel Θ_m and its conditional means, the summable-case inequalities, and finite support ⇔ periodicity |
| `check_B_divergent.py` | the Möbius identity and equidistribution behind the correlation step, prime cubes for K ≤ 4, the progression construction, the exact dilation congruence, the moments of X_p, and the inequalities of the final contradiction |
| `check_C_parameters_corollaries.py` | the parameter limits, admissibility of Ω_r and of p^{α(k−1)} arrays, the increment criterion for Corollary 1.3, and numerical values of the Lambert series |

The checks are sanity tests of the ingredients. The proof in the paper is complete without them.

## Building the PDF

```bash
cd paper && latexmk -pdf main.tex
```
