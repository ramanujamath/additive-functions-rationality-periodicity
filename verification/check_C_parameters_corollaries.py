"""Check C: parameter bookkeeping (Section 4.1) and the corollaries (Section 7).

* the limits (4.1): log A / B^gamma -> 0, A / B^gamma -> infinity,
  (A + exp(c B^2)) b^{-H} -> 0, along sequences with A <= C^2 log log X and
  t = log log log X -> infinity; also P < R < Y and R^{2M} = X^{o(1)};
* the admissibility of Omega_r: sum_{k>=2} (k^r - (k-1)^r)/p^k << 1/p^2;
* the increments of u*omega + sum v_r Omega_r and the finite-support criterion;
* the admissibility of |a_{p,k}| <= C p^{alpha (k-1)}, alpha < 1;
* numerical values: sum omega(n)/2^n = sum_p 1/(2^p - 1) = 0.5169428...
"""

import math
import os
import random
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from aflib import *

random.seed(5)

print("C1. Parameters of Section 4.1 (in logarithmic scale)")


def params(t, A, b):
    """t = log log log X, A = A(X) <= C^2 log log X = C^2 e^t."""
    beta = math.log(b) / math.log(2)
    gamma = 2 * beta - 1
    Lam = min(A ** (1 / (2 * gamma)), t * t)
    K = math.floor(math.log(Lam) / math.log(2))
    B = 2 ** K
    H = B ** 3
    return gamma, B, H


for b in [2, 3, 10]:
    for regime in ["A small", "A large"]:
        rows = []
        for t in [6, 10, 20, 40, 80]:
            # A may be as large as C^2 log log X = C^2 e^t, or much smaller (but -> infinity)
            A = math.exp(t) if regime == "A large" else t ** 3
            gamma, B, H = params(t, A, b)
            r1 = math.log(A) / B ** gamma
            r2 = A / B ** gamma
            # log of (A + exp(c B^2)) b^{-H} with c = 1
            r3 = max(math.log(A), B * B) + math.log(2) - H * math.log(b)
            rows.append((r1, r2, r3))
        first, last = rows[0], rows[-1]
        check(last[0] < first[0] and last[1] > 10 * first[1] and last[2] < first[2] and last[2] < -4,
              f"b={b}, {regime}: t=6 -> 80: log A/B^gamma {first[0]:.3g} -> {last[0]:.3g}, "
              f"A/B^gamma {first[1]:.3g} -> {last[1]:.3g}, log[(A+e^(B^2)) b^-H] {first[2]:.3g} -> {last[2]:.3g}")
# P < R < Y and R^{2M} = X^{o(1)}: compare logarithms (log X = e^{e^t})
ok = True
for t in [5, 8, 12, 20]:
    loglogX = math.exp(t)
    A = math.exp(t)            # worst case, A ~ log log X
    gamma, B, H = params(t, A, 2)
    llP = math.log(B * B)                  # log log P
    llR = loglogX - 2 * math.log(A)        # log log R, R = X^(1/A^2)
    llY = loglogX - math.log(100)          # log log Y
    M = 2 * math.ceil(A)
    ok &= llP < llR < llY and (2 * M / A ** 2) < 5 / A
check(ok, "log P < log R < log Y, and log R^{2M} / log X = 2M/A^2 = O(1/A)")

print("C2. Corollary 3: Omega_r is admissible")
for r in [1, 2, 3, 5]:
    ratio = max(sum(Fraction(k ** r - (k - 1) ** r, p ** k) for k in range(2, 60)) * p * p for p in [2, 3, 5, 7, 11, 101])
    check(ratio < 2 ** (r + 3) * 10, f"r={r}: p^2 sum_(k>=2) (k^r - (k-1)^r)/p^k <= {float(ratio):.2f} (bounded)")
print("C3. Increments of u omega + sum v_r Omega_r")
ok = True
for trial in range(300):
    m = random.randint(1, 4)
    v = [random.randint(-3, 3) for _ in range(m)]
    u = random.randint(-3, 3)
    P0 = lambda t: sum(v[r - 1] * t ** r for r in range(1, m + 1))
    incr = [u + P0(1)] + [P0(k) - P0(k - 1) for k in range(2, 40)]
    trivial = (u == 0 and all(x == 0 for x in v))
    nonzero_count = sum(1 for x in incr if x != 0)
    if trivial:
        ok &= nonzero_count == 0
    elif any(v):
        ok &= nonzero_count >= 30          # nonzero polynomial difference: finitely many zeros
    else:
        ok &= incr[0] != 0
    # cross-check with the additive function itself at a prime
    p = 3
    fam = lambda n: u * len(factor(n)) + sum(v[r - 1] * sum(e ** r for e in factor(n).values()) for r in range(1, m + 1)) if n > 1 else 0
    ok &= all(fam(p ** k) - fam(p ** (k - 1)) == incr[k - 1] for k in range(1, 8))
check(ok, "increments are u + P0(1) at k = 1 and P0(k) - P0(k-1) at k >= 2; infinite support unless trivial")
print("C4. Arrays with |a_{p,k}| <= C p^{alpha (k-1)}")
for alpha in [0.0, 0.5, 0.9]:
    vals = [sum(math.exp((alpha * (k - 1) - k) * math.log(p)) for k in range(2, 200)) / p ** (alpha - 2) for p in [2, 3, 5, 101, 10007]]
    check(max(vals) < 1 / (1 - 2 ** (alpha - 1)) + 1e-9,
          f"alpha={alpha}: sum_(k>=2) p^(alpha(k-1))/p^k <= p^(alpha-2)/(1 - p^(alpha-1))")
print("C5. Numerical values")
getcontext().prec = 40
val = sum(D(1) / (D(2) ** p - 1) for p in sieve(200))
direct = sum(D(len(factor(n))) / D(2) ** n for n in range(2, 200))
check(abs(val - direct) < D(10) ** -35 and str(val).startswith("0.5169428"),
      f"sum omega(n)/2^n = sum_p 1/(2^p-1) = {str(val)[:14]}...")
valO = sum(D(1) / (D(3) ** (p ** k) - 1) for p in sieve(150) for k in range(1, 8) if p ** k < 400)
directO = sum(D(sum(factor(n).values())) / D(3) ** n for n in range(2, 400))
check(abs(valO - directO) < D(10) ** -35, f"sum Omega(n)/3^n = sum_(p,k) 1/(3^(p^k)-1) = {str(valO)[:14]}...")

finish("check_C_parameters_corollaries")
