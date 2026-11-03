# Quadratic multiplication and hook-Pieri probes

2 November 2026. These were new candidate mechanisms tested after the user
asked to prioritize counterexample families. The small tested instances
are not adverse. The subsequent successful odd-form family is recorded
under `research_log/pass_003/odd_exterior_forms/`, and its amplified
extension under `research_log/pass_003/odd_wedge_amplification/`.

## Quadratic row multiplication

The coefficient space consists of s-tuples of quadrics, acting as

    (Sym²V)^s -> Sym⁴V,       (u_i) |-> sum_i q_i u_i.

If s=(n+2)(n+3)/12 is integral, the matrix is square of size B=binom(n+3,4)
and has full nc rank by irreducibility under GL(V) times GL_s. A polynomial
curve whose coefficients are all scalar multiples of v(t)² spans the full
coefficient space using separated Sidon exponents. Its actual rank is
r=dim Sym²V=B/s. The usual independent commutativity syzygies give
ρ<=B−binom(s,2), and the actual gate is at most ρ+r.

The first square case n=6,s=6 has B=126. The exact generic ranks in
characteristic zero are

    ρ=111,       r=21,       γ=132,       τ=1155.

The modular sample reaches the scalar Koszul upper bound and the universal
gate upper bound. For the padding upper bound, the 105 polynomial syzygies
Λ⁴(C5)* tensor Sym²(C6) are constructed explicitly in
`commutativity_certificate.py`. In Hodge coordinates their columns are

    sum_a (contraction_a η) tensor
                   [w_i tensor q_(a,j)+w_j tensor q_(a,i)].

Applying the pairing cancels terms by commutativity of the quadratic
products. Their full modular column rank proves generic independence over
Q, so τ<=1260−105=1155. The retained sample has rank 1155, proving equality.
This is a genuine upper/lower certificate, not an extrapolated sample rank.

The n=3,s=3 rectangular calibration took 0.005 seconds for the 150×180
padding rank. The n=6 square case took 1.1 seconds for its 1260×1260 rank.
The independent syzygy certificate took 0.14 seconds. The family was not
expanded to much larger dense matrices after this weak response appeared.

## Quadratic exterior-hook map

A second candidate uses the actual Pieri map

    Sym²V tensor Λ^pV -> S_(2,1^p)V,
    Q,u |-> sum_(i,j) Q_ij e_i tensor(e_j wedge u).

The target is the kernel of V tensor Λ^(p+1)V→Λ^(p+2)V. Stacking s copies
makes the map square when s=(n−p)(n+1)/(p+2) is integral, again with full
nc rank by irreducible balance. Pure quadratic marks v² have rank
binom(n−1,p), and separated polynomial exponents give a spanning curve.

The two calibrated square cases have generic full scalar and padding rank:

| n | p | s | ψ | r | γ | τ |
|---|---|---|---|---|---|---|
| 4 | 1 | 5 | 20 | 3 | 23 | 200 |
| 6 | 2 | 7 | 105 | 10 | 115 | 1050 |

Full modular rank certifies the maximum possible generic ranks over Q;
the gate samples reach the universal upper bound ρ+r. These cases do not
supply an obstruction. The 200×200 calibration took 0.017 seconds, and
the 1050×1050 case took 0.70 seconds.

All scripts retain seeds, primes, dimensions and timings in their JSON
outputs. They use NumPy from `research_log/pass_001/audit_extensions/.venv`; no new
package was installed for these probes. General claims in positive
characteristic beyond the tested prime are not inferred from the samples.
