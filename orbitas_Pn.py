"""Enchufa datos de orbitas (longitud, amplitud con signo) y devuelve P_n(T).

La distribucion de orbitas es sum_j A_j delta(x-ell_j). Su contribucion a
S_n(T)=(-1)^n E^(n)(T) es
  sum_j A_j (-1)^n (4T)^-n / sqrt(pi T)
        H_{2n}(ell_j/(2 sqrt T)) exp(-ell_j^2/(4T)).
Para Weil, A=-log(p)*p^(-k/2), ell=k*log(p).
"""
from flint import arb, ctx

ctx.prec = 320
H_COEFFS = {
    0: [(0, 1)],
    1: [(0, -2), (2, 4)],
    2: [(0, 12), (2, -48), (4, 16)],
}


def orbit_Pn(orbits, n, T):
    """orbits: iterable de (ell, A), con ell>0 y A con signo. T: arb o str."""
    T = arb(T) if isinstance(T, str) else T
    sqrtT = T.sqrt()
    total = arb(0)
    for ell, A in orbits:
        ell = arb(ell) if isinstance(ell, str) else ell
        A = arb(A) if isinstance(A, str) else A
        u = ell / (2 * sqrtT)
        hermite = sum(c * u**j for j, c in H_COEFFS[n])
        total += A * hermite * (-u * u).exp()
    return ((-1) ** n) * (4 * T) ** (-n) / (arb.pi() * T).sqrt() * total


def prime_orbits(M):
    sieve = bytearray([1]) * (M + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(M**0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = bytearray(len(range(i*i, M + 1, i)))
    for p in range(2, M + 1):
        if sieve[p]:
            pk = p
            k = 1
            while pk <= M:
                yield (k * arb(p).log(), -arb(p).log() / arb(pk).sqrt())
                pk *= p
                k += 1


if __name__ == "__main__":
    # Control: orbitas primas exactas hasta el mismo M del script certificado.
    for Ts, M in [("0.01", 10), ("0.03", 50), ("0.1", 1234), ("0.3", 225853)]:
        orbits = list(prime_orbits(M))
        for n in range(3):
            print(Ts, n, orbit_Pn(orbits, n, Ts).str(30))
