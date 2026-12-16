"""Arithmetic audit of complete monotonicity of E(T), Gaussian Weil family.

E(T) = D(T) + P(T) + A(T), computed WITHOUT Riemann zeros as input:
  D(T) = 2 exp(T/4)
  P(T) = -(pi T)^(-1/2) sum_{p,m} (log p / p^(m/2)) exp(-(m log p)^2/(4T))
  A(T) = (1/pi) int_0^inf exp(-T r^2) [Re psi(1/4 + i r/2) - log pi] dr

Under RH, E(T) = sum_gamma exp(-T gamma^2), which is completely monotone:
(-1)^n E^(n)(T) >= 0 for all n, T > 0.  This script checks finitely many
(n, T) from the arithmetic side only.  Positive values are numerical
evidence, not a proof of RH; Gaussian positivity is necessary, not
sufficient, and complete monotonicity for all n, T is as hard as Weil's
criterion.

Derivatives are analytic (no finite differences).  With x = (m log p)^2/(4T)
and Q_0 = 1, Q_{n+1}(x) = (x - n - 1/2) Q_n(x) - x Q_n'(x):
  (-1)^n P^(n)(T) = -(-1)^n / (sqrt(pi) T^(n+1/2))
                    * sum_{p,m} (log p / p^(m/2)) exp(-x) Q_n(x)
  (-1)^n A^(n)(T) = (1/pi) int_0^inf r^(2n) exp(-T r^2)
                    [Re psi(1/4 + i r/2) - log pi] dr
  (-1)^n D^(n)(T) = 2 (-1/4)^n exp(T/4)

Requires mpmath.  Run:  python audit_e.py
"""
from mpmath import mp, mpf, exp, log, sqrt, pi, digamma, quad, polyval

mp.dps = 50

# Prime powers p^m <= exp(10); the omitted tail is < 1e-190 for the
# parameters below (Gaussian factor exp(-(log k)^2/(4T))).
CUTOFF = exp(10)

def prime_powers():
    limit = int(CUTOFF)
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = b"\x00" * len(sieve[i*i::i])
    terms = []
    for p in range(2, limit + 1):
        if sieve[p]:
            pk, m = p, 1
            while pk <= limit:
                terms.append((mpf(m) * log(p), log(p) / sqrt(mpf(pk))))
                if pk > limit // p:
                    break
                pk *= p
                m += 1
    return terms

TERMS = prime_powers()  # (m log p, log p / p^(m/2))

def q_poly(n):
    """Coefficients (highest first) of Q_n."""
    coeffs = [mpf(1)]  # Q_0
    for k in range(n):
        # derivative coefficients
        deg = len(coeffs) - 1
        deriv = [coeffs[i] * (deg - i) for i in range(deg)] or [mpf(0)]
        # (x - k - 1/2) Q_k  -  x Q_k'
        nxt = [mpf(0)] * (len(coeffs) + 1)
        for i, c in enumerate(coeffs):
            nxt[i] += c
            nxt[i + 1] -= (k + mpf("0.5")) * c
        for i, c in enumerate(deriv):
            nxt[i + 1] -= c
        coeffs = nxt
    return coeffs

Q = [q_poly(n) for n in range(9)]

def s_n(n, T):
    """(-1)^n E^(n)(T) from primes + archimedean factor only."""
    T = mpf(T)
    discrete = 2 * (mpf(-1) / 4) ** n * exp(T / 4)
    prime = mpf(0)
    for a, w in TERMS:
        x = a * a / (4 * T)
        if x < 200:  # exp(-x) Q_n(x) is negligible beyond this
            prime += w * exp(-x) * polyval(Q[n], x)
    prime *= -(-1) ** n / (sqrt(pi) * T ** (n + mpf("0.5")))
    sqT = sqrt(T)
    arch = quad(
        lambda x: x ** (2 * n) * exp(-x * x)
        * (digamma(mpf("0.25") + 1j * x / (2 * sqT)).real - log(pi)),
        [0, 12],
    ) / (pi * T ** (n + mpf("0.5")))
    return discrete + prime + arch

if __name__ == "__main__":
    print(f"prime-power terms: {len(TERMS)}")
    cases = [(T, range(5)) for T in ("0.01", "0.02", "0.05")]
    cases += [(T, range(9)) for T in ("0.005", "0.002", "0.001")]
    total = positive = 0
    for T, orders in cases:
        for n in orders:
            v = s_n(n, T)
            total += 1
            positive += v > 0
            print(f"T={T:>6}  n={n}  (-1)^n E^(n)(T) = {mp.nstr(v, 12)}")
    print(f"\n{positive} of {total} values positive. "
          "Numerical evidence only, not a proof of RH.")
