"""Check B: ingredients of the divergent case (Sections 3-6).

* Lemma 3.1: equidistribution of g_B in progressions (numerical illustration) and the
  Moebius identity g_B(n) = sum_{d | n, d in D} mu(d);
* Proposition 3.3: the pair-count bound m - 1_{m>=1} <= binom(m, 2) and the identity
  T - m_T = -sum j (g - delta);
* Lemma 4.1: prime cubes with distinct shifts exist (small instances found by search);
  and r_{eps,j} for j <= K does not depend on eps_j;
* Section 4.2: the progression n = c (mod Q) built from a small cube fixes every
  valuation at primes dividing Q, and each cube prime divides n + r_{eps,j} exactly once;
* the dilation congruence of Section 5.2, exactly, for finite-support arrays;
* the alternating-sum cancellation for j <= K;
* mean zero and the second-moment formula for X_p; complete-residue means of products
  equal independent mixed moments (CRT);
* the inequalities used in Section 6.
"""

import itertools
import math
import os
import random
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from aflib import *

random.seed(3)

print("B1. Lemma 3.1 and Proposition 3.3")


def mobius(n):
    f = factor(n)
    if any(e > 1 for e in f.values()):
        return 0
    return -1 if len(f) % 2 else 1


Bset = [p for p in sieve(2000) if p > 30 and random.random() < 0.5]
Bs = set(Bset)
ok = True
for n in range(1, 1500):
    g = 0 if any(n % p == 0 for p in Bset) else 1
    divs = [d for d in range(1, n + 1) if n % d == 0 and all(q in Bs for q in factor(d)) and mobius(d) != 0] if n > 1 else [1]
    ok &= g == sum(mobius(d) for d in divs)
check(ok, "g_B(n) = sum over squarefree d | n made of primes of B of mu(d), n < 1500")
N = 200000
gvals = [0] * (2 * N + 1)
for n in range(N + 1, 2 * N + 1):
    gvals[n] = 0 if any(n % p == 0 for p in Bset if p <= n) else 1
delta = sum(gvals[N + 1:2 * N + 1]) / N
worst = 0.0
for r in [1, 2, 3, 7, 10, 29, 97]:
    for a0 in range(0, r, max(1, r // 4)):
        cnt = sum(gvals[n] for n in range(N + 1, 2 * N + 1) if n % r == a0)
        worst = max(worst, abs(cnt - delta * N / r))
check(worst < N / math.log(N), f"N=2e5: |sum_(n = a mod r) g_B - delta N/r| <= {worst:.0f} < N/log N = {N/math.log(N):.0f}")
check(all(m - (1 if m >= 1 else 0) <= m * (m - 1) // 2 for m in range(0, 50)), "m - 1_{m>=1} <= binom(m,2)")
# T - m_T = -sum j (g - delta) with T = sum j (1 - g)
ok = True
for trial in range(50):
    js = [random.randint(-3, 3) for _ in range(5)]
    gs = [random.randint(0, 1) for _ in range(5)]
    ds = [random.random() for _ in range(5)]
    T = sum(j * (1 - g) for j, g in zip(js, gs))
    mT = sum(j * (1 - d) for j, d in zip(js, ds))
    ok &= abs((T - mT) + sum(j * (g - d) for j, g, d in zip(js, gs, ds))) < 1e-12
check(ok, "T(n) - m_T = -sum_(l,j) j (g_(l,j)(n) - delta_(l,j))")

print("B2. Prime cubes (Lemma 4.1), small instances")


def find_cube(K, H, P, tries=2000):
    """build a K-cube of primes in [P/2, P] one direction at a time, then test the shifts."""
    primes = [p for p in sieve(P) if p >= P // 2]
    pset = set(primes)
    for _ in range(tries):
        p0 = random.choice(primes)
        verts = {(): p0}
        vs = []
        for dim in range(K):
            cands = list(range(-P // 2, P // 2 + 1))
            random.shuffle(cands)
            found = None
            for v in cands:
                if v == 0:
                    continue
                if all((x + v) in pset for x in verts.values()):
                    found = v
                    break
            if found is None:
                break
            vs.append(found)
            new = {}
            for eps, x in verts.items():
                new[eps + (0,)] = x
                new[eps + (1,)] = x + found
            verts = new
        if len(vs) < K or len(set(verts.values())) != 2 ** K:
            continue
        shifts = []
        for eps, pe in verts.items():
            s = sum((j + 1) * e * v for j, (e, v) in enumerate(zip(eps, vs)))
            for h in range(1, H + 1):
                shifts.append(pe * (h + K) - s)
        if len(set(shifts)) == len(shifts):
            return p0, vs, verts
    return None


for (K, H, P) in [(1, 4, 200), (2, 6, 2000), (3, 8, 20000), (4, 4, 200000)]:
    res = find_cube(K, H, P)
    check(res is not None, f"K={K}, H={H}: a cube of {2**K} primes in [P/2, P], P={P}, with {2**K*H} distinct shifts")

# r_{eps,j} = p_eps j - s_eps does not depend on eps_j for j <= K
ok = True
for trial in range(200):
    K = random.randint(1, 5)
    p0 = random.randint(10, 1000)
    vs = [random.randint(-50, 50) for _ in range(K)]
    for j in range(1, K + 1):
        for eps in itertools.product([0, 1], repeat=K):
            pe = p0 + sum(e * v for e, v in zip(eps, vs))
            s = sum((i + 1) * e * v for i, (e, v) in enumerate(zip(eps, vs)))
            flip = list(eps)
            flip[j - 1] ^= 1
            pf = p0 + sum(e * v for e, v in zip(flip, vs))
            sf = sum((i + 1) * e * v for i, (e, v) in enumerate(zip(flip, vs)))
            ok &= pe * j - s == pf * j - sf
check(ok, "r_(eps,j) = p_eps j - s_eps is independent of eps_j for 1 <= j <= K")

print("B3. The progression of Section 4.2 on a small cube")
K, H = 2, 3
p0, vs, verts = find_cube(K, H, 2000)
Bc = 2 ** K
R = []
s_of = {}
for eps, pe in verts.items():
    s = sum((j + 1) * e * v for j, (e, v) in enumerate(zip(eps, vs)))
    s_of[eps] = s
    for h in range(1, H + 1):
        R.append(pe * (h + K) - s)
Lr = len(R)
D0 = 1
for r, rr in itertools.combinations(R, 2):
    D0 *= abs(r - rr)
rad = set(factor(abs(D0)).keys()) | set(verts.values()) | set(p for p in sieve(Bc))
cube = set(verts.values())
mods = {}
for p in rad:
    if p in cube:
        eps = [e for e, q in verts.items() if q == p][0]
        extra = [p * j - s_of[eps] for j in range(1, K + 1)]
        for lift in range(p):
            c = s_of[eps] % p + p * lift
            if all((c + r) % (p * p) != 0 for r in R + extra):
                mods[p] = (p * p, c)
                break
    else:
        e = 1
        while p ** e <= Lr:
            e += 1
        forb = {(-r) % (p ** e) for r in R}
        c = next(x for x in range(p ** e) if x not in forb)
        mods[p] = (p ** e, c)
# CRT
Q, c = 1, 0
for m, r in mods.values():
    # solve x = c mod Q, x = r mod m
    t = ((r - c) * pow(Q, -1, m)) % m
    c, Q = c + Q * t, Q * m
ok = True
ok_cube = True
for t in range(1, 30):
    n = c + Q * t
    for p, (m, _) in mods.items():
        e = round(math.log(m, p))
        for r in R:
            v = vp(n + r, p)
            ok &= v < e and v == vp(c + Q + r, p)
    for eps, pe in verts.items():
        for j in range(1, K + H + 1):
            ok_cube &= vp(n + pe * j - s_of[eps], pe) == 1
check(ok, f"Q has {len(mods)} prime factors; for n = c mod Q every v_p(n+r), p | Q, r in R, is fixed and < e_p")
check(ok_cube, "each cube prime p_eps divides n + r_(eps,j) exactly once for j <= K + H")

print("B4. The dilation congruence (Section 5.2), exactly")
ok = True
for trial in range(25):
    b = random.choice([2, 3])
    supp = random.sample([(2, 1), (2, 2), (3, 1), (3, 2), (5, 1), (5, 2), (7, 1)], 4)
    a = {pk: random.randint(-3, 3) for pk in supp}
    L = lambert_exact(a, b)
    d = L.denominator * (b - 1)
    f = additive_from_array(a)
    per = 1
    for (p, k) in a:
        per = per * p ** k // math.gcd(per, p ** k)
    for p in [2, 3, 5]:
        wp = a.get((p, 1), 0)
        for m in [p * t for t in range(1, 6)]:
            lhs = d * periodic_weighted_sum(lambda j: f(m + p * j), per, b)
            rhs = d * periodic_weighted_sum(lambda j: a.get((p, vp(m // p + j, p) + 1), 0) - wp, per * p, b)
            ok &= (lhs - rhs).denominator == 1
check(ok, "d sum_j f(m+pj)/b^j = d sum_j (a_(p, v_p(m/p+j)+1) - w_p)/b^j  (mod 1), p | m")
# f(px) - f(x) = a_{p, v_p(x)+1}
ok = True
a = {(p, k): random.randint(-5, 5) for p in [2, 3, 5, 7] for k in range(1, 5)}
f = additive_from_array(a)
for p in [2, 3, 5, 7]:
    for x in range(1, 500):
        ok &= f(p * x) - f(x) == a.get((p, vp(x, p) + 1), 0)
check(ok, "f(px) - f(x) = a_(p, v_p(x)+1)")

print("B5. Moments of X_p")
ok_mean = ok_var = True
for trial in range(40):
    b = random.choice([2, 3])
    K = random.randint(1, 3)
    H = random.randint(1, 3)
    p = random.choice([101, 103, 107, 109, 113])
    wp, dd = random.randint(-3, 3), random.randint(1, 4)
    # distinct shifts modulo p
    shifts = random.sample(range(p), 2 ** K * H)
    keys = [(eps, h) for eps in itertools.product([0, 1], repeat=K) for h in range(1, H + 1)]
    tot = Fraction(0)
    tot2 = Fraction(0)
    for n in range(p):
        X = sum(Fraction(dd * wp * (-1) ** sum(eps), b ** (K + h)) for (eps, h), r in zip(keys, shifts) if (n + r) % p == 0)
        tot += X
        tot2 += X * X
    ok_mean &= tot == 0
    B = 2 ** K
    formula = Fraction(dd * dd * wp * wp * B, p * b ** (2 * K)) * sum(Fraction(1, b ** (2 * h)) for h in range(1, H + 1))
    ok_var &= tot2 / p == formula
check(ok_mean, "X_p has mean zero over a complete residue system")
check(ok_var, "E X_p^2 = d^2 w_p^2 B/(p b^{2K}) sum_{h<=H} b^{-2h}")
gam_ok = all(abs(Fraction(2 ** K, b ** (2 * K)) - Fraction(1, 1) / (2 ** K) ** (2 * math.log2(b) - 1)) < 1e-12
             for b in [2, 4, 8] for K in range(1, 6))
check(gam_ok, "B/b^{2K} = B^{-gamma} with gamma = 2 log b/log 2 - 1 (b = 2, 4, 8)")
# CRT: complete-residue mean of a product equals the independent mixed moment
ok = True
for trial in range(20):
    p, q = 11, 13
    Fp = [random.randint(-3, 3) for _ in range(p)]
    Fq = [random.randint(-3, 3) for _ in range(q)]
    lhs = Fraction(sum(Fp[n % p] ** 2 * Fq[n % q] for n in range(p * q)), p * q)
    rhs = Fraction(sum(x * x for x in Fp), p) * Fraction(sum(Fq), q)
    ok &= lhs == rhs
check(ok, "complete-residue mean of X_p^2 X_q equals E Z_p^2 E Z_q (CRT)")

print("B6. Inequalities in Section 6")
ok = True
for M in [2, 4, 10, 30, 60]:
    for z in [0.001, 0.1, 0.5, 1.0, 3.0, -2.0]:
        lhs = M * math.log(2 * math.pi * abs(z)) - math.lgamma(M + 1)
        rhs = -M + math.log(math.exp(2 * math.pi * math.e * z) + math.exp(-2 * math.pi * math.e * z))
        ok &= lhs <= rhs + 1e-12
check(ok, "(2 pi)^M |z|^M / M! <= e^{-M} (exp(2 pi e z) + exp(-2 pi e z))")
c0 = min((1 - math.cos(2 * math.pi * u)) / u ** 2 for u in [i / 1000 for i in range(1, 251)])
check(c0 > 8, f"1 - cos(2 pi u) >= {c0:.2f} u^2 for 0 < |u| <= 1/4")
ok = True
for trial in range(100):
    vals = [random.uniform(-0.05, 0.05) for _ in range(7)]
    probs = [random.random() for _ in range(7)]
    s = sum(probs)
    probs = [x / s for x in probs]
    mean = sum(v * w for v, w in zip(vals, probs))
    vals = [v - mean for v in vals]
    char = sum(w * complex(math.cos(2 * math.pi * v), math.sin(2 * math.pi * v)) for v, w in zip(vals, probs))
    cosavg = sum(w1 * w2 * math.cos(2 * math.pi * (v1 - v2)) for v1, w1 in zip(vals, probs) for v2, w2 in zip(vals, probs))
    var = sum(w * v * v for v, w in zip(vals, probs))
    ok &= abs(abs(char) ** 2 - cosavg) < 1e-12 and abs(char) ** 2 <= 1 - 2 * 8 * var + 1e-12
    ok &= sum(w * math.exp(2 * math.pi * math.e * v) for v, w in zip(vals, probs)) <= math.exp(300 * var) + 1e-12
check(ok, "|E e(Z)|^2 = E cos(2 pi (Z - Z')) <= 1 - 2 c0 Var Z, and E exp(2 pi e Z) <= exp(O(Var Z))")

finish("check_B_divergent")
