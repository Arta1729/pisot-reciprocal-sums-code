#!/usr/bin/env python3
"""Values of (1-mu)*k^3 for the k-generalized Fibonacci numbers (Remark 7.1).

mu is the largest modulus among the non-dominant roots of
Phi_k(z) = z^k - z^{k-1} - ... - 1.  Since (z-1)*Phi_k(z) = z^{k+1} - 2 z^k + 1,
these roots solve z^k (z-2) = -1.  For k <= 80 we use mpmath.polyroots on Phi_k;
for larger k we polish the heuristic start theta ~ 2*pi/(k-1), rho ~ 1 - theta^2/k
by Newton's method and check the result against polyroots at k = 40 and k = 80.
"""
import sys
from mpmath import mp, mpf, pi, exp, findroot, polyroots

mp.dps = 200

def mu_polyroots(k):
    rts = polyroots([1] + [-1] * k, maxsteps=3000, extraprec=3000)
    rts = sorted(rts, key=lambda z: -abs(z))
    assert abs(rts[0] - rts[0].real) < mpf(10) ** -30 and rts[0].real > 1
    return abs(rts[1])

def mu_newton(k):
    theta = 2 * pi / (k - 1)
    z0 = (1 - theta ** 2 / k) * exp(1j * theta)
    f = lambda z: z ** (k + 1) - 2 * z ** k + 1
    z = findroot(f, z0, tol=mpf(10) ** -100, maxsteps=200)
    return abs(z)

for k in (40, 80):  # cross-check the two methods
    assert abs(mu_polyroots(k) - mu_newton(k)) < mpf(10) ** -30, k

# Values quoted in Remark 7.1 of the paper (rounded as printed there).
QUOTED = {10: 31.8, 20: 40.2, 40: 41.3, 80: 40.7, 160: 40.2, 320: 39.83}

print(f"{'k':>5} {'(1-mu)k^3':>12} {'ratio to 4pi^2':>16}")
ok = True
for k in (10, 20, 40, 80, 160, 320):
    mu = mu_polyroots(k) if k <= 80 else mu_newton(k)
    v = (1 - mu) * k ** 3
    print(f"{k:>5} {float(v):>12.4f} {float(v / (4 * pi ** 2)):>16.5f}")
    digits = 2 if k == 320 else 1
    ok = ok and round(float(v), digits) == QUOTED[k]

print("All values agree with Remark 7.1." if ok else "MISMATCH with Remark 7.1.")
sys.exit(0 if ok else 1)
