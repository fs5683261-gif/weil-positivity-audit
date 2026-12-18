"""Certificacion intervalar de S_n(T)=(-1)^n E^(n)(T), lado aritmetico.

Usa python-flint/Arb. La integral finita y la suma prima finita son bolas Arb;
las colas se acotan analiticamente y se suman como radios.
"""
from flint import arb, acb, ctx
from math import comb, exp, log, sqrt, ceil

ctx.prec = 320
TS = ["0.01", "0.03", "0.1", "0.3"]
NS = [0, 1, 2]
D = log(10) * 55
H_COEFFS = {
    0: [(0, 1)],
    1: [(0, -2), (2, 4)],
    2: [(0, 12), (2, -48), (4, 16)],
}
RF_HALF = {0: arb(1), 1: arb(1) / 2, 2: arb(3) / 4}


def prime_powers(M):
    sieve = bytearray([1]) * (M + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(M**0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = bytearray(len(range(i*i, M + 1, i)))
    out = []
    for p in range(2, M + 1):
        if sieve[p]:
            pk = p
            while pk <= M:
                out.append((pk, p))
                pk *= p
    return out


def hermite(n, u):
    return sum(c * u**j for j, c in H_COEFFS[n])


def upper(x):
    """Extremo superior como bola Arb (su propio radio incluido)."""
    return x.upper()


def gamma_tail_integral(k, T, R):
    # int_R^inf r^k exp(-T r^2) dr
    return arb(1) / (2 * T ** (arb(k + 1) / 2)) * (T * R * R).gamma_upper(arb(k + 1) / 2)


def integral_part(n, T, Tf):
    R = max(2, ceil(sqrt(160 / Tf)))
    Rb = arb(R)

    def f(z, _analytic):
        return z ** (2 * n) * (-T * z * z).exp() * (
            acb(arb(1) / 4, arb(0)) + acb(arb(0), arb(1) / 2) * z
        ).digamma()

    finite = acb.integral(f, 0, R, abs_tol=arb("1e-72")).real / arb.pi()
    # Para r>=2, Binet da |Re psi(1/4+ir/2)| <= log(1+r)+2/3.
    # log(1+r) <= log(1+R)+(r-R)/(1+R) para r>=R.
    A = (1 + Rb).log() + arb(2) / 3 - Rb / (1 + Rb)
    B = arb(1) / (1 + Rb)
    tail = (
        A * gamma_tail_integral(2 * n, T, Rb)
        + B * gamma_tail_integral(2 * n + 1, T, Rb)
    ) / arb.pi()
    return finite, upper(tail), R


def prime_part(n, T, Tf):
    M = int(exp(sqrt(4 * Tf * D))) + 1
    sqrtT = T.sqrt()
    s = arb(0)
    for m, p in prime_powers(M):
        u = arb(m).log() / (2 * sqrtT)
        s += arb(p).log() / arb(m).sqrt() * hermite(n, u) * (-u * u).exp()
    coeff = -((-1) ** n) * (4 * T) ** (-n) / (arb.pi() * T).sqrt()
    finite = coeff * s

    # Cola: Lambda(m)<=log m y suma sobre todo m>M.
    a = arb(M).log()
    # f(x)=(log x)^(2n+1)x^-1/2 exp(-(log x)^2/(4T)) decrece si
    # (2n+1)/log M < 1/2+(log M)/(2T).
    assert (arb(1) / 2 + a / (2 * T) - arb(2 * n + 1) / a) > 0
    u0 = a / (2 * sqrtT)
    kpoly = sum(abs(c) * u0 ** (j - 2 * n) for j, c in H_COEFFS[n])
    kh = kpoly / (2 * sqrtT) ** (2 * n)
    # int_M^inf f(x)dx, con u=log x y completando el cuadrado.
    v0 = (a - T) / (2 * sqrtT)
    integral = arb(0)
    q = 2 * n + 1
    for k in range(q + 1):
        integral += (
            comb(q, k)
            * T ** (q - k)
            * (2 * sqrtT) ** k
            * (v0 * v0).gamma_upper(arb(k + 1) / 2)
            / 2
        )
    integral *= (T / 4).exp() * 2 * sqrtT
    tail = abs(coeff) * kh * integral
    return finite, upper(tail), M


def S_certified(n, Ts):
    T = arb(Ts)
    Tf = float(Ts)
    poles = 2 * (arb(-1) / 4) ** n * (T / 4).exp()
    logpi = -arb.pi().log() / (2 * arb.pi().sqrt()) * RF_HALF[n] * T ** (
        -arb(1) / 2 - n
    )
    gamma, gamma_tail, R = integral_part(n, T, Tf)
    primes, prime_tail, M = prime_part(n, T, Tf)
    total_tail = gamma_tail + prime_tail
    value = poles + logpi + gamma + primes + arb(0, upper(total_tail))
    return value, R, M, gamma_tail, prime_tail


if __name__ == "__main__":
    for Ts in TS:
        for n in NS:
            value, R, M, gt, pt = S_certified(n, Ts)
            print(f"T={Ts} n={n} M={M} R={R}")
            print(f"  S = {value.str(30)}")
            print(f"  lower = {value.lower().str(30)}")
            print(f"  upper = {value.upper().str(30)}")
            print(f"  tails: gamma={gt.str(5)} prime={pt.str(5)}")
            print(f"  L>0: {value.lower() > 0}")
