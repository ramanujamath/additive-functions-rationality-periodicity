"""Shared helpers (Python standard library only)."""

import math
import random
import sys
from fractions import Fraction

_results = {"pass": 0, "fail": 0}


def check(cond, msg):
    if cond:
        _results["pass"] += 1
        print("  [ok]  " + msg)
    else:
        _results["fail"] += 1
        print("  [FAIL] " + msg)


def finish(name):
    p, f = _results["pass"], _results["fail"]
    print(f"{name}: {p} passed, {f} failed")
    sys.exit(0 if f == 0 else 1)


def sieve(N):
    s = bytearray([1]) * (N + 1)
    s[0] = s[1] = 0
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]:
            s[i * i:: i] = bytearray(len(range(i * i, N + 1, i)))
    return [i for i in range(N + 1) if s[i]]


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def factor(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def vp(n, p):
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def additive_from_array(a):
    """a: dict (p, k) -> integer increment.  Returns f(n) = sum_p sum_{k<=v_p(n)} a[p,k]."""
    def f(n):
        s = 0
        for p, e in factor(n).items():
            for k in range(1, e + 1):
                s += a.get((p, k), 0)
        return s
    return f


def lambert_exact(a, b):
    """L_b(a) = sum a_{p,k}/(b^{p^k} - 1) for a finite-support array (exact)."""
    return sum(Fraction(v, b ** (p ** k) - 1) for (p, k), v in a.items())


def periodic_weighted_sum(g, period, b):
    """sum_{j>=1} g(j) b^{-j} for a period-`period` sequence g (exact)."""
    s = sum(Fraction(g(j), b ** j) for j in range(1, period + 1))
    return s / (1 - Fraction(1, b ** period))
