# Complete monotonicity of E(T) is equivalent to RH — and it is already in the literature

Status note for the weil-positivity-audit repository. Prepared 2026-12-17.
This is an equivalence, not a proof of RH, and it is not claimed as new:
see the references at the end.

## Statement

Let

    E(T) = sum_rho exp(T (rho - 1/2)^2),   T > 0,

the sum over all nontrivial zeros rho of zeta, counted with multiplicity.
By the Weil explicit formula with the Gaussian test function, E(T) also
equals the arithmetic side D(T) + P(T) + A(T) audited in this repository
(discrete term, prime-power sum, archimedean integral), with no zero
ordinates used as input.

Theorem. The following are equivalent:

  (i)  the Riemann Hypothesis;
  (ii) E is completely monotone on (0, infinity):
       (-1)^n E^(n)(T) >= 0 for all n >= 0 and all T > 0.

## Proof

Write rho = 1/2 + delta + i gamma and x_rho = -(rho - 1/2)^2
= gamma^2 - delta^2 - 2 i gamma delta. Since |gamma| > 14 and
|delta| < 1/2, Re x_rho > 0, and sum_rho 1/|x_rho| < infinity by zero
counting (x_rho ~ gamma^2). Hence the series for E and all its
derivatives converge locally uniformly for T > 0.

(i) => (ii). Under RH every delta = 0, so
(-1)^n E^(n)(T) = sum_rho gamma^{2n} exp(-T gamma^2) >= 0,
term by term.

(ii) => (i). Consider the Laplace transform, for s > 0,

    F(s) = int_0^infty exp(-sT) E(T) dT = sum_rho 1/(s + x_rho),

integrating term by term (justified since sum 1/(s + Re x_rho)
converges). The right-hand side is meromorphic on the whole complex
plane, with a pole at each -x_rho whose residue is the number of zeros
giving that same x_rho: a positive integer. No cancellation is possible.

If E is completely monotone, Bernstein's theorem gives
E(T) = int_{[0,infinity)} exp(-Tx) dmu(x) with mu >= 0, and Tonelli's
theorem gives

    F(s) = int_{[0,infinity)} dmu(x)/(x + s),   s > 0.

The right-hand side is holomorphic on C \ (-infinity, 0] (a Stieltjes
transform). It agrees with the meromorphic sum for s > 0, hence on the
slit plane away from the poles. A pole at -x_rho inside the slit plane
would contradict holomorphicity there, since the residue is nonzero.
Therefore every x_rho lies in [0, infinity), so Im x_rho = -2 gamma
delta = 0; as gamma != 0, delta = 0 for every zero. That is RH. QED

Remark. With u = sqrt(s), F(s) = (xi'/xi)(1/2 + u)/u, so (ii) says
exactly that this function of s is a Stieltjes transform.

## What this does and does not give

- Finite numerical checks of (-1)^n E^(n)(T) >= 0 (such as the 42/42
  audit in this repository) are evidence only. The theorem needs all
  n and all T > 0.
- Proving complete monotonicity from the arithmetic side D + P + A is
  therefore exactly as hard as RH. The equivalence reorganizes the
  problem; it does not solve it.
- Gaussian Gram positivity M_ij = E((t_i + t_j)/2) >= 0 for finite
  families remains only necessary, not sufficient.

## Prior art (checked 2026-12-17)

The equivalence is already published, with the normalization
Theta(T) = E(T)/2 (sum over zeros with gamma > 0 only):

- N. G. Polson, "On Hilbert's 8th Problem", arXiv:1708.02653v26
  (October 2026), Theorem 2.2: RH iff Theta is completely monotone.
  https://arxiv.org/abs/1708.02653
- S. Sra, "On some positivity properties of the Riemann Xi function",
  arXiv:2611.02944v1: H(t) = E(t)/2 completely monotone under RH, and
  conversely each such positivity property implies RH (Proposition A.1).
  https://arxiv.org/abs/2611.02944

So this note records the equivalence for the repository's own framing
and audit; no novelty is claimed for the criterion itself.
