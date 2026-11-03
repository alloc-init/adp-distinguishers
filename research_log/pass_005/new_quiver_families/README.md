# Derivative-Hankel factors and cyclic block constructions

**Later result:** the [sixth-pass padding proof](../../pass_006/derivative_hankel/README.md)
closes every small odd derivative-Hankel case discussed below. The entire
family under size 2^64 is controlled at 1.204340856767, for every spanning
curve. This note retains the earlier proof and historical open range.

2 November 2026. New family search; no new adverse tester found here.

The main result is an all-size exclusion for a new rank-two-curve factor.
For every even N, the derivative-Hankel space described below, amplified
by any central Koszul tester of total size at most 2^64, is controlled by
c=5456/4651=1.173081... . This applies to every actual spanning curve,
not only the explicit product curve used to discover the family.

## A concrete new family with an actual low-rank curve

Let n=N−1 and v(t)=(1,t,...,t^n)^T. Define

    P_n(t)=v(t)v'(t)^T−v'(t)v(t)^T,
    R_n={ ((j−i) h_(i+j−1))_(0≤i,j≤n) : h_0,...,h_(2n−2) arbitrary }.

Terms with i=j are zero. P_n has rank two, degree 2n−2, and spans R_n:
its distinct monomial coefficients are exactly the nonzero anti-diagonal
matrices in the displayed definition. This is the top SL2 component
Sym^(2n−2) inside Lambda^2 Sym^n, but the proofs below need no
representation-theoretic decomposition.

For T=K_(p;2p+1) tensor R_n, put d=binom(2p+1,p), b=dN. Its explicit
product curve is

    K_(p;2p+1)(sum_(i=0)^(2p) t^((2n−1)i)e_i) tensor P_n(t).

The separated exponent intervals prove full coefficient span. Its rank
is 2 binom(2p,p), and its degree is (2p+1)(2n−1)−1. At b≤2^64 this
degree is far below the stated approximately 2^256 characteristic.

The family has full nc rank. One elementary proof uses the torus/support
lemma in `../../pass_001/audit_extensions/chain_improvement.md`: the R_n support
graph has all off-diagonal edges and is regular; each individual column
and anti-diagonal coefficient hits a single row. The corresponding
product support graph for T is regular as well. The source weights can
be made distinct using the outer Koszul torus and the diagonal torus on
the monomial indices. Thus there are no shrunk subspaces. Characteristic
greater than n suffices for the support coefficients j−i to remain
nonzero, and holds in the intended parameter range.

## Convex diagonal degeneration: an all-size reduction

Partition the ordered index set {0,...,n} into consecutive intervals
I_1,...,I_k of sizes N_1,...,N_k. Choose a rational convex function f on
[0,n] which is affine on each interval and has strictly increasing slopes
across the gaps. Multiply row i and column i by epsilon^f(i), clearing
denominators in the weights first. Independently rescale the coefficient
matrix supported on i+j=l by the smallest occurring epsilon exponent.

For l/2 strictly inside one interval I_a, convexity shows that the
minimum-weight nonzero terms are exactly those with i,j in I_a. They
retain their coefficients j−i. The anti-diagonals

    2 min(I_a)+1 ≤ l ≤ 2 max(I_a)−1

therefore converge to the independent coefficient matrices of R_(N_a−1)
in that block. Different blocks use disjoint anti-diagonal coefficient
indices. Other coefficients may be set to zero.

Consequently a degeneration of R_n contains the independent block sum

    R_(N_1−1) direct-sum ... direct-sum R_(N_k−1).       (1)

This is a rank-lower-certificate argument: a nonzero minor of a
specialization in the limiting space has a nonzero initial term in the
original parameterized minor. No rank upper bound is inferred from a
specialization.

## Six-direction witnesses and the even-size theorem

The fixed matrices in `six_direction_search.json` give six directions
A_1,...,A_6 in R_(N−1), for N=4,5,6,7, whose exterior-up operators

    D_j=sum_i (e_i wedge −) tensor A_i

are injective for j=0,1,2. Skew-symmetry and exterior duality give the
other ranks. Thus the rank vector is

    N [1,6,15,15,6,1,0].                              (2)

All matrices have integral entries. The witnesses use normalized
single anti-diagonals, with indices i+j as follows:

| N | selected anti-diagonal indices | log2 Hadamard bound for D_2 |
|---|---|---|
| 4 | 1,2,3,4,5, plus a zero sixth direction | 50.235 |
| 5 | 1,2,3,4,6,7 | 68.945 |
| 6 | 1,2,4,6,7,8 | 87.460 |
| 7 | 1,2,5,7,8,9 | 183.778 |

`verify_six_direction.py` verifies every rank modulo 1009 and the
Hadamard bounds using the actual column norms. In particular all needed
nonzero integer minors have absolute value below 2^184. They stay
nonzero in every characteristic greater than 2^184. Repeated modular
sampling is not the characteristic-transfer argument.

Every integer N≥4 is a sum of 4,5,6,7. Apply (1), choosing the same six
direction positions in each block, to prove (2) for every R_n of size
N≥4. Every even N≥4 is already a sum of 4 and 6, and needs only minors
bounded by 2^88.

For even N, the central anti-diagonal i+j=n is invertible: its entries
n−2i are all nonzero. The six-direction theorem in
`../new_group_families/five_direction_exclusion.md` now applies. Therefore

    b≤2^64, N even, N≥4  =>
    4 gamma + c tau ≥ (4+6c)b,  c=5456/4651.            (3)

This holds for every actual spanning curve. The trivial N=2 factor is
one-dimensional and invertible; its explicit product curve is already
favorable. Formula (3) establishes an exclusion, not a counterexample.

## Odd sizes: an exclusion for every N≥85

For odd N, R_n consists of odd-size skew matrices and has scalar rank
N−1. Hence the invertible-factor hypothesis used in (3) fails, although
(1), (2), and full nc rank remain valid.

Nevertheless, all odd N≥85 are also excluded below the old threshold.
Put x_p=t_p/d, with t_p the exact rank of K_(2;5) tensor K_(p;2p+1)
from the fourth-pass full-scalar-factor calculation. For p≥3, (2) gives
rho(T)≥N t_p/10. A rank-(N−1) member of R_n separately gives
tau(T)≥(N−1)t_p. Therefore gamma≥rho+1 shows that it suffices to take

    c≥[4−(2/5)x_p]/[x_p(1−1/N)−6].                   (4)

When N≥85 and b≤2^64, necessarily p≤29. Exact rational evaluation for
p=3,...,29, followed by monotonicity in N of the denominator, bounds (4)
by

    41412/33329=1.242521527798614... <1.24437.          (5)

The small p=1,2 exceptions are scalar-full for all N≥85. To certify this,
`small_outer_full_scalar.json` supplies full-rank K_(1;3) witnesses for
factor sizes 3,4,5, and full-rank K_(2;5) witnesses for factor sizes
4,6,7. The relevant nonzero minor bounds are below 2^223. Convex block
degeneration proves the p=1 claim for every N≥3, and the p=2 claim for
every even N≥4 and every odd N≥11 (also N=7). A scalar-full tester has
gamma>b and tau≥6b, so these exceptions require no positive ratio.
The exploratory N=9,p=2 witness is retained but is not used: its simple
Hadamard bound exceeds the characteristic-transfer cutoff.

Thus the remaining range for this family is finite in N: odd 3≤N≤83,
with the outer parameter restricted by dN≤2^64. No universal exclusion
for that entire remaining range is claimed here.

## Direct probes and remaining scope

The direct gate probe retained in `transvectant_hankel_results.json` and
`transvectant_hankel_odd_size.json` covered 58 parameter/prime cases,
including p≤4 and N≤20. Every actual marked gate sample had gamma>b.
The code uses the exact rank formula 2r+rank(Y:ker P→coker P); these
samples are lower certificates and suffice to reject those concrete
parameter cases, but do not prove a universal formula. Generic scalar
rank was often full once N grew, another unfavorable feature for this
candidate. The calibration was 0.057 seconds, and the entire two retained
gate sweeps took about two seconds in the existing NumPy environment.

A possible route to all odd N was tested by applying the six-direction
criterion to K_(2;5) tensor R_n itself. For size N=3, the first three
observed ranks were [30,175,420], below [30,180,450], consistently in
three samples. For N=5 the sample gave [50,300,749], and for N=7 it gave
[70,420,1050]. These are lower bounds only. The large witness minors in
the N=7 padding calculation exceed the simple characteristic-transfer
bound; no all-large-characteristic result is claimed from that sample.

## A block-graph obstruction encountered in the search

Suppose a square matrix space T of size b=sum b_i contains a block
diagonal specialization with diagonal spaces T_i (simultaneous generic
projection to each T_i suffices). Then

    rho(T)≥sum rho(T_i),    tau(T)≥sum tau(T_i),
    gamma(T)≥rho(T).

Consequently any common c satisfying the curve-free inequalities

    4 rho(T_i)+c tau(T_i)≥(4+6c)b_i

also controls T, irrespective of how low the rank of its actual curve is.
Adding arbitrary independent cyclic bridges cannot escape this ceiling.
The same argument applies to correlated off-diagonal additions that
admit a diagonal torus degeneration removing all bridges (in particular
an acyclic block graph). A new graph construction must therefore remove
this specialization or use bases not already controlled by the relevant
curve-free bound. This explains why replacing the old passive chain by
an independent singular Koszul core did not improve the old envelope.

No new external theorem is required for the proofs in this note. The
general quiver/noncommutative-rank literature search returned Huszar,
*Non-commutative Rank and Semi-stability of Quiver Representations*,
arXiv:2111.00039; its abstract was consulted as background only. The
parent subsequently saved the paper for reference as
`literature/huszar_quiver_ncrank_semistability_2111.00039.pdf`.

## Other new-family artifacts in this directory

* `stacked_odd_forms.md` defines odd-form row stacks and proves that
  generic constant compression makes every near-balanced rectangular
  instance a valid full-nc square tester with a spanning low-rank curve.
* `stacked_universal_relations.md` proves the complete linear/cubic
  generator theorem for the two-row canonical padding kernel, explains
  the pooled nonfree-module witnesses, and records the strongest finite
  certificate, 0.336264. It contains reproduction commands.
* `stacked_odd_forms_bounds.py/json` retains the first 1,658-case
  full-product-only scan; `stacked_s1_pooled.py/json` retains the
  intermediate linear-only improvement; `stacked_cubic_relations.py`
  and `stacked_cubic_pooled_bounds.py` reproduce the strongest result.
* `paired_rank5_exclusion.md` proves the complete practical-size a=1
  paired-family exclusion. A new full rank-five site padding witness
  excludes all 33,300 formerly surviving cases, with a worst sufficient
  ratio 0.783529 on that window. The earlier bounds cover the other
  a=1 cases. Its regenerating runners are `paired_rank5_site.py`
  (use `--verify` for all exact block certificates) and
  `paired_rank5_window_scan.py`.
