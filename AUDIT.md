# Audit of the original manuscript

**Original:** *Rationality and periodicity for additive arithmetic functions*, 19 pages (`original/Rationality_Periodicity_Additive_Functions.pdf`).
**Rewrite:** `paper/main.tex` (compiled to `paper/main.pdf`, 16 pages).
**Checks:** `verification/`. There are 78 automated checks and all pass; run `python3 verification/run_all.py`.

Every proof was read line by line. The elementary identities, inequalities and constructions were tested numerically or exactly. **No mathematical error affecting the results was found.** Theorem 1, both corollaries and the rational-relation criterion are correct as stated, with the proofs given. Below: one imprecise statement, steps that needed a sentence of justification, the references checked, and the notation changes. Equation numbers refer to the original.

## A. Imprecise statement, now corrected

| # | Location | Issue | Resolution |
|---|----------|-------|------------|
| A1 | §5.3, eq. (27) | After "removing the deterministic phase", the original asserts 𝔼 e(Σ_{p∤Q} X_p) = 1 + o(1). The removed phase (the contribution of primes dividing Q) is the same for all n in the progression, but there is no reason for it to be an integer. Removing it multiplies the exponential by a fixed unit complex number. So only **\|𝔼 e(Σ X_p)\| = 1 + o(1)** follows. | Stated with the modulus, in (5.9) and (6.1). Only the modulus is used later: (33) concludes \|𝔼 e(Z)\| = 1 + o(1). So the proof is unaffected. |

## B. Steps that needed justification

| # | Location | Issue | Resolution |
|---|----------|-------|------------|
| B1 | Prop. 4, values of K_m | "Its values on a complete residue system are b^j/(b^m − 1)" stated without the computation. | Added: if h₀ is the least h with m \| n + h, then K_m(n) = b^{−h₀}/(1 − b^{−m}). |
| B2 | Prop. 4, Step 2 | "\|φ_p\| = 1" follows from \|Π_{q≤z} φ_{q,z}\| ≤ \|φ_{p,z}\|; this was implicit. | Spelled out. |
| B3 | Prop. 4, values at residues 0 and 1 | Why K_{p^k}(r) = b^r/(b^{p^k} − 1) for r ∈ {0, 1} was not said. | Follows from B1 (h₀ = p^k or p^k − 1); stated. |
| B4 | Prop. 6, pair bound (12) | The inequality m − 1_{m≥1} ≤ binom(m, 2) was used silently. | Stated. Also noted what T counts compared with V_X. |
| B5 | Prop. 6, "coefficients sum to zero" | This remark is not needed: T − m_T = −Σ j(g − δ) holds directly. | Replaced by the direct identity. |
| B6 | §4.1, J⁴-type limit claims (13) | The case analysis for Λ = A^{1/(2γ)} versus Λ = t² was compressed. | Each limit now has its case argument. |
| B7 | §4.2 | It was not stated that each cube prime divides n + r_{ε,j} exactly once, which §5.2 needs. | Stated. |
| B8 | §6.1, primes in (R, Y] | Σ_{R<p≤Y} 1/p ≤ 2 log A was asserted. | Computed: log(log Y/log R) = log(A²/100). |
| B9 | §6.1 | That the centring term m_X(N) cancels in the alternating sum, and that Prop. 6 applies because η = 1/100 gives X^η = Y, was implicit. | Stated. |
| B10 | §6.2 | The inequality (2π)^M\|z\|^M/M! ≤ e^{−M}(e^{2πez} + e^{−2πez}) was not derived. | One line: it is (2πe\|z\|)^ν/ν! ≤ e^{2πe\|z\|}. |

## C. References

| # | Reference | Status |
|---|-----------|--------|
| C1 | Tao–Teräväinen, arXiv:2512.01739, Theorem 3.1 | Checked against the arXiv version. The hypotheses (real g₁; equidistribution in progressions with error O(N/L), L ≤ log X; g₁(p) = 1 on exp((log X)^{1/11}) ≤ p ≤ exp((log X)^{1/10})) and the conclusion (an exceptional set of log-measure ≪ L^{−c}, moduli W ≤ L^c, shifts O(L^c)) match the paraphrase. The rewrite states the imported form as a separate Theorem 3.2. |
| C2 | Tao–Teräväinen, Theorem 1.3 and §1.3 | Confirmed: Theorem 1.3 is the irrationality of Σ ω(n)/2ⁿ = Σ_p 1/(2^p − 1). §1.3 mentions other bases and Ω. |
| C3 | Tao–Teräväinen, Lemma 5.2 (prime cube) | Not checked against the source (it was outside the part retrieved). Existence of such cubes was confirmed numerically for K ≤ 4. |
| C4 | Pratt, Erdős, Luca–Tachiya, Duverney–Tachiya, Montgomery–Vaughan | Not re-checked; kept as cited. |

## D. Presentation and notation

* **Overloaded symbols.** The rewrite separates them:

  | Object | Original | Rewrite |
  |---|---|---|
  | Lambert value | L_b(a) | 𝓛_b(a) |
  | periodic kernel | K_m | Θ_m (K is the cube dimension) |
  | set of primes in Lemma 5 | B | 𝓑 (B = 2^K) |
  | squarefree set in Lemma 5 | D | 𝓓 |
  | d(b − 1) | D | d′ |
  | approximating function in Prop. 6 | T | Ṽ (T(n) are the integers in (4)) |
  | exceptional set | E_X | 𝓔_X |
  | max p^{e_p} | E_Q | Q* |
  | events | F_r, G | 𝓕_r, 𝓖 |
  | periodic test function | G | ψ (G_p is the local random variable) |
  | moment order 2⌈A⌉ | M | ν (M is a period) |
  | shift set | R | 𝓡 (R = X^{1/A²}) |
  | \|R\| | L | written as \|𝓡\| = B⁴ |
  | tail Σ_{p>B} S_p | S(B) | S_>(B) |
  | random sums | S, Z | Σ_X, Σ_Z |
  | set of primes ≤ R not dividing Q | S₁ | 𝓟₁ |
  | U_h | U_h | 𝓤_h |
  | residue variable in Lemma 5 | a | a₀ (a is the array) |

* **Definitions added.** Lambert series, increments, support, 1-bounded and multiplicative functions, Möbius function, retained shifts and cube primes, and the random p-adic integer.
* **Structure.** The introduction now has background, notation, results and strategy; the strategy explains both cases in words before the details. The imported correlation theorem is a numbered statement (Theorem 3.2) separate from its consequence (Prop. 3.3). Rational relations are a numbered Proposition 7.1.
* **Author information.** Full name, postal address and e-mail, and an author-contributions statement; the original AI-assistance and other declarations are kept.

## E. Independent confirmations (see `verification/`)

* **Setup:**
  * The Lambert identity holds to 50 digits for random signed arrays with unbounded higher increments.
  * \|f(n)\| ≤ Cω(n) + nS holds for n < 3000.
  * T(n) is an integer for finite-support arrays (exact).
* **Kernel Θ_m:** its values and mean are as claimed, and the conditional mean 𝔼(Θ_{p^k}(U) \| U ≡ r mod p^L) = p^{L−k} b^r/(b^{p^L} − 1) holds exactly.
* **Summable case:** the tail bound (7), the divisibility (b^{p^k} − 1) \| (b^{p^L} − 1), and the decay of the leading-term ratio all check out.
* **Corollary 2:** both directions were checked on random finite-support and periodic examples.
* **Lemma 5:** the Möbius identity holds exactly, and the progression error is far below N/log N at N = 2·10⁵.
* **Prime cubes:** cubes with all shifts distinct were found for K = 1, 2, 3, 4. The ε_j-independence of r_{ε,j} for j ≤ K holds.
* **Progression of §4.2:** built on a small cube, with 43 primes in Q. All valuations are fixed, and each cube prime divides exactly once.
* **Dilation congruence (§5.2):** verified **exactly** for finite-support arrays. So is f(px) − f(x) = a_{p, v_p(x)+1}.
* **X_p:** the mean is 0 and the second moment matches (29) exactly. B/b^{2K} = B^{−γ}. The CRT moment factorization holds.
* **§6 inequalities:** the Taylor-tail inequality, 1 − cos 2πu ≥ 16u² for \|u\| ≤ 1/4, and the characteristic-function bound all hold.
* **Parameter limits (13) and (14):** their trends were checked in logarithmic scale.
* **Corollaries:** Ω_r and α-power arrays are admissible. The increments of uω + Σ v_r Ω_r behave as claimed. Σ ω(n)/2ⁿ = 0.516942819805…
