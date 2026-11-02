# Explicit finite amplified testers below the 256-bit characteristic scale

2 November 2026. These are exact finite rank-bound certificates, not an
extrapolation of the asymptotic theorem. They certify failures at padding
ratios 3, 4 and 5 while the spanning-curve degree is below 2^240.

Use the notation of `amplification_derivation.md`: m=2p+1,
N=binom(m,p)binom(2a+q,a), δ_p=binom(m,p)/2^m, and θ_p=D_p is the exact
characteristic-zero universal padding rank obtained from the 5×5 moment
determinant. The odd integer q will be 5 in all examples.

## Uniform finite error in the exterior-module reduction

For s generic q-forms, the product starting in degree a-jq, 0<=j<=s,
has s stages. Let B=binom(2a+q,a) and

    L=binom(2a+q,a-sq),       a>=sq.

Every stage dimension lies between L and B. Their sequence is unimodal.
The Sylvester expression sum of adjacent minima minus the interior
sizes is at least 2L−B: if the sequence crosses its maximum, it is the
sum of the endpoint dimensions minus that maximum; for a monotone
sequence it is the smaller endpoint. Consequently every product rank is
at least 2^(-s)(2L−B).

Moreover

    L/B = product_(i=0)^(sq−1) (a−i)/(a+q+i+1)
        = product_i [1−(q+2i+1)/(a+q+i+1)].

The elementary product bound product(1−x_i)>=1−sum x_i for x_i in [0,1]
gives

    1−L/B <= s(s+1)q²/a.

Thus all shifted free-module multiplicities satisfy

    h_j >= (1−η_s)B/2^s,
    η_s=2s(s+1)q²/a.                                      (1)

This uses no binomial approximation and no asymptotic generic-rank claim.

For the scalar response, the total canonical kernel fraction is at least
δ_p, so (1) yields

    ρ/N <= 1−(1−η_m)δ_p.

For padding, the characteristic-zero canonical kernel fraction is
10−θ_p, which is a lower bound for that kernel fraction in every
characteristic. Therefore

    τ/N <= θ_p+(10−θ_p)η_(5m).                             (2)

The sharper coefficient 10−θ_p in (2) follows by retaining all canonical
kernel dimensions in the free-module argument; replacing it by 10 would
be valid but weaker.

The exact normalized curve rank is

    R_(p,q,a) = [(p+1)/(2p+1)]
                    product_(j=1)^q (a+j)/(2a+j).

The actual gate therefore obeys

    γ/N <= G:=1−(1−η_m)δ_p+R_(p,q,a).                      (3)

Define U as the right side of (2). The exact rational upper bound on the
joint normalized margin is

    4γ/N+cτ/N−(4+6c) <= 4G+cU−(4+6c).                     (4)

## Finite certificates

The table uses outward-rounded upper bounds. Each entry is backed by an
exact rational inequality in `finite_amplifier_bounds.json`.

| c | p | q | a | upper γ/N | upper τ/N | upper margin in (4) | curve-degree bits |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | 50 | 5 | 13,629,685,424 | 0.936973730621 | 6.083667166274 | −0.001103578694 | 180 |
| 4 | 200 | 5 | 217,183,805,215 | 0.975895316437 | 6.023736012286 | −0.001474685112 | 202 |
| 5 | 300 | 5 | 16,005,899,303,121 | 0.983145190005 | 6.013472595631 | −0.000056261828 | 234 |

The spanning curve has degree at most

    (2p+1)(2a+q)^q−1.

For the c=5 certificate this is a 234-bit integer, and hence is below
2^234 and below the adopted conservative cap 2^240. A prime of approximately
2^256 is therefore much larger than this curve degree. The statements are
about algebraic generic ranks over that characteristic; the proof does not
claim an explicit inexpensive realization of the enormous tester matrices.

A 234-bit integer is, by definition, less than 2^234; its exact value is
retained in the JSON. The rank proof itself is characteristic independent:
only the finite universal auxiliary matrix was evaluated in characteristic
zero, and reducing that integer matrix cannot increase rank.

## Reproduction and parameter choice

Run, from the repository root:

    python research_log/third_pass/odd_wedge_amplification/finite_amplifier_bounds.py

The script computes δ_p and θ_p exactly, uses only products of q small
rational factors to evaluate R, and substitutes (1)–(4). It never constructs
binom(2a+q,a) or any ambient matrix. The arithmetic run takes well below
one second on this host.

For each fixed p,q,c with a negative limiting margin, the right side of
(4) decreases with a: both η terms decrease, and each factor
(a+j)/(2a+j) decreases. The script doubles an upper endpoint and performs
an integer binary search for the smallest a satisfying this particular
sufficient bound, then multiplies it by 11/10 to leave a strict margin.
This is not a claim of globally minimal tester parameters.

The formal unbounded-ratio theorem allows the field size to grow with the
chosen tester. At one fixed 256-bit prime, only degree-admissible parameters
are asserted. The displayed c=3,4,5 certificates meet that stated degree
constraint explicitly.
