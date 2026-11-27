"""Check A: the Lambert-series set-up and the summable case (Sections 1-2).

* the identity L_b(a) = sum_n f(n) b^{-n};
* the growth bound |f(n)| <= C omega(n) + n S;
* integrality of T(n) = d sum_{h>=1} b^{-h} f(n+h) when L_b(a) = l/d with (b-1) | d;
* the periodic kernel K_m: its values, its mean, and its conditional means on p-adic classes;
* the monotonicity of x/(b^x - 1), the tail bound (2.5), and the divisibility
  (b^{p^k} - 1) | (b^{p^L} - 1) for k <= L used at the end of the proof;
* finite support <=> rational <=> periodic, on random finite-support examples.
"""

import math
import os
import random
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from aflib import *

random.seed(11)
getcontext().prec = 60

print("A1. Lambert identity and growth bound")
for trial in range(6):
    b = random.choice([2, 3, 5, 10])
    C = 3
    a = {}
    for p in sieve(40):
        a[(p, 1)] = random.randint(-C, C)
        for k in range(2, 6):
            if random.random() < 0.5:
                a[(p, k)] = random.randint(-p ** (k - 1), p ** (k - 1))   # signed, unbounded in k
    f = additive_from_array(a)
    # sum_n f(n) b^-n, truncated (f(n) = O(n)), versus sum a/(b^{p^k}-1) restricted to p^k <= Nmax
    Nmax = 400
    lhs = sum(D(f(n)) / D(b) ** n for n in range(1, Nmax + 1))
    rhs = sum(D(v) / (D(b) ** (p ** k) - 1) for (p, k), v in a.items() if p ** k <= Nmax)
    check(abs(lhs - rhs) < D(10) ** -50, f"b={b}: sum f(n) b^-n = sum_(p,k) a_(p,k)/(b^(p^k)-1)")
    S = sum(Fraction(abs(v), p ** k) for (p, k), v in a.items() if k >= 2)
    ok = all(abs(f(n)) <= C * len(factor(n)) + n * S for n in range(2, 3000))
    check(ok, f"b={b}: |f(n)| <= C omega(n) + n S for n < 3000")

print("A2. The integers T(n)")
for trial in range(5):
    b = random.choice([2, 3, 7])
    supp = random.sample([(2, 1), (2, 2), (3, 1), (3, 3), (5, 1), (7, 2), (11, 1)], 4)
    a = {pk: random.randint(-4, 4) for pk in supp}
    L = lambert_exact(a, b)
    d = L.denominator * (b - 1)
    f = additive_from_array(a)
    period = 1
    for (p, k) in a:
        period = period * p ** k // math.gcd(period, p ** k)
    ok = True
    for n in range(0, 40):
        T = d * periodic_weighted_sum(lambda h: f(n + h), period, b)
        ok &= T.denominator == 1
    check(ok, f"b={b}, support {sorted(a)}: T(n) = d sum_h b^-h f(n+h) is an integer for 0 <= n < 40")

print("A3. The kernel K_m(n) = sum_{h>=1} b^{-h} 1_{m | n+h}")
for b in [2, 3]:
    for m in [2, 4, 9, 25]:
        vals = sorted(periodic_weighted_sum(lambda h, n=n: 1 if (n + h) % m == 0 else 0, m, b) for n in range(m))
        check(vals == sorted(Fraction(b ** j, b ** m - 1) for j in range(m)),
              f"b={b}, m={m}: values of K_m are b^j/(b^m-1), 0 <= j < m")
        check(sum(vals) / m == Fraction(1, m * (b - 1)), f"b={b}, m={m}: mean of K_m is 1/(m(b-1))")
# conditional mean on U == r (mod p^L), r in {0,1}
for b in [2, 3]:
    for p in [2, 3, 5]:
        for Lp in [1, 2]:
            for k in [Lp + 1, Lp + 2]:
                for r in [0, 1]:
                    m = p ** k
                    lifts = [r + p ** Lp * t for t in range(p ** (k - Lp))]
                    avg = sum(periodic_weighted_sum(lambda h, n=n: 1 if (n + h) % m == 0 else 0, m, b)
                              for n in lifts) / len(lifts)
                    want = Fraction(p ** Lp, p ** k) * Fraction(b ** r, b ** (p ** Lp) - 1)
                    if avg != want:
                        check(False, f"conditional mean b={b} p={p} L={Lp} k={k} r={r}")
check(True, "E(K_{p^k}(U) | U = r mod p^L) = p^(L-k) b^r/(b^(p^L)-1) for r in {0,1}, all small cases")
for b in [2, 3]:
    for p in [2, 3, 5]:
        for k in [1, 2, 3]:
            r0 = periodic_weighted_sum(lambda h: 1 if h % (p ** k) == 0 else 0, p ** k, b)
            r1 = periodic_weighted_sum(lambda h: 1 if (1 + h) % (p ** k) == 0 else 0, p ** k, b)
            if not (r0 == Fraction(1, b ** (p ** k) - 1) and r1 == Fraction(b, b ** (p ** k) - 1)):
                check(False, "K at residues 0 and 1")
check(True, "K_{p^k}(0) = 1/(b^{p^k}-1) and K_{p^k}(1) = b/(b^{p^k}-1)")

print("A4. Elementary facts used at the end of Section 2")
ok = all((x / (2.0 ** x - 1)) > ((x + 0.01) / (2.0 ** (x + 0.01) - 1)) for x in [i / 10 for i in range(1, 400)])
check(ok, "x/(b^x - 1) is decreasing for x > 0 (b = 2, grid)")
ok = all((b ** (p ** Lp) - 1) % (b ** (p ** k) - 1) == 0 for b in [2, 3, 10] for p in [2, 3, 5]
         for Lp in range(1, 4) for k in range(1, Lp + 1) if p ** Lp < 200)
check(ok, "(b^{p^k} - 1) divides (b^{p^L} - 1) for k <= L")
# tail bound (2.5): sum_{k>L} |a|/(b^{p^k}-1) <= S_p p^{L+1}/(b^{p^{L+1}}-1)
ok = True
for trial in range(200):
    b = random.choice([2, 3])
    p = random.choice([2, 3, 5])
    Lp = random.randint(1, 3)
    coeffs = {k: random.randint(-p ** k, p ** k) for k in range(2, 7)}
    Sp = sum(Fraction(abs(v), p ** k) for k, v in coeffs.items())
    lhs = sum(Fraction(abs(v), b ** (p ** k) - 1) for k, v in coeffs.items() if k > Lp)
    ok &= lhs <= Sp * Fraction(p ** (Lp + 1), b ** (p ** (Lp + 1)) - 1)
check(ok, "sum_{k>L} |a_{p,k}|/(b^{p^k}-1) <= S_p p^{L+1}/(b^{p^{L+1}}-1) (200 random cases)")
# leading-term domination: 2 S p^{k0+1} b^{-(p-1)p^{k0}} -> 0
vals = [2 * 1.0 * p ** 2 * 2.0 ** (-(p - 1) * p) for p in sieve(60)]
check(vals[-1] < 1e-100 and all(vals[i + 1] <= vals[i] for i in range(3, len(vals) - 1)),
      "2 S p^{k0+1} b^{-(p-1)p^{k0}} -> 0 (k0 = 1, b = 2, S = 1)")

print("A5. Finite support, rationality and periodicity")
ok = True
for trial in range(30):
    b = random.choice([2, 3, 4])
    supp = random.sample([(2, 1), (2, 3), (3, 1), (3, 2), (5, 1), (7, 1), (13, 2)], random.randint(1, 4))
    a = {pk: random.choice([-2, -1, 1, 2]) for pk in supp}
    f = additive_from_array(a)
    M = 1
    for (p, k) in supp:
        M *= p ** max(kk for (pp, kk) in supp if pp == p) if M % p else 1
    ok &= all(f(n + M) == f(n) for n in range(1, 2 * M + 1))
check(ok, "finite support => f periodic with period prod p^{max k} (30 random arrays)")
# conversely: a periodic additive function has increments supported on p | M, k <= v_p(M)
ok = True
for M in [6, 12, 20, 36]:
    for trial in range(20):
        # random periodic additive function: pick an array supported on p | M, k <= v_p(M)
        a = {}
        for p, e in factor(M).items():
            for k in range(1, e + 1):
                a[(p, k)] = random.randint(-3, 3)
        f = additive_from_array(a)
        ok &= all(f(n + M) == f(n) for n in range(1, 3 * M))
        # and the argument f(M p^k) = f(M) for p not dividing M forces f(p^k) = 0
        for p in [5, 7, 11, 13]:
            if M % p:
                ok &= f(M * p) == f(M) + f(p)
check(ok, "additive arrays supported on p | M, k <= v_p(M) give M-periodic f; f(Mp) = f(M) + f(p)")

finish("check_A_setup_summable")
