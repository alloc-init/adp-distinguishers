# Degree-minimal rank-two skew curves in odd matrix size

2 November 2026. This is a new coefficient-efficient family in this
investigation. It has full nc rank, a rank-two spanning curve, and the
smallest possible degree and coefficient dimension for those two ranks
in odd size. Its central Koszul amplifications fit both caps. Small
modular observations motivated a complete certified exclusion: the
[Hankel-block proof](exclusion.md) controls all 25,159 admissible parameter
pairs at sufficient ratio **1.220950858164**, for every spanning curve.
The initial observations below are retained as part of the construction's
evaluation history.

## Construction and exact curve data

Let N=2n+1>=3, with basis

    y_0,...,y_(n-1), c, x_1,...,x_n.

Define two degree-n vector polynomials

    u(t)=c+sum_(i=1)^n t^i x_i,
    v(t)=sum_(j=0)^(n-1) t^j y_j+t^n c,
    P(t)=u(t)v(t)^t-v(t)u(t)^t.

The vectors are independent at every finite t: at t=0 they are c,y_0,
and for nonzero t the x_n component of u is nonzero whereas v has no
x component. The leading coefficient is x_n wedge c, also nonzero.
Thus the actual rank is constantly two and the degree is exactly 2n=N-1.

Let R_n be the coefficient span, with coefficients h_0,...,h_(2n).
Writing u_i=x_i for i>=1, u_0=c, v_j=y_j for j<n, v_n=c gives

    R(h)=sum_(i,j=0)^n h_(i+j) (u_i v_j^t-v_j u_i^t).

The i=0,j=n term is zero. Give the basis vectors weights
`w(y_j)=j`, `w(c)=n`, `w(x_i)=n+i`. Every entry of coefficient h_k has
row-weight plus column-weight n+k. These nonempty supports are disjoint,
so the N coefficient matrices are independent: dim R_n=N exactly.

Setting h_n=1 and all other coefficients zero gives a nondegenerate
alternating map between the n x-vectors and n y-vectors, with c in its
kernel. Every odd alternating matrix is singular, so

    rho(R_n)=N-1.

## An explicit full-nc witness

Set all coefficients except h_0,h_n,h_(2n) to zero. The resulting matrix
is a direct sum of an arbitrary three-dimensional alternating matrix on
`{y_0,c,x_n}` and n-1 alternating two-dimensional blocks, each using
h_n. The three-dimensional block has the form

    [[0,-h_0,-h_n], [h_0,0,-h_(2n)], [h_n,h_(2n),0]].

For a two-by-two matrix blowup assign

    h_0=E=[[0,1],[0,0]],
    h_n=H=[[1,0],[0,-1]],
    h_(2n)=F=[[0,0],[1,0]].

Since H is invertible, eliminate the first and third block coordinates.
The remaining Schur complement is, up to sign,

    E H^(-1) F - F H^(-1) E = -Id_2.

Hence the six-by-six core is invertible. The remaining blocks are also
invertible because they use H. This is a full-rank two-by-two blowup of
R_n, proving psi(R_n)=N over every field. No random blowup is needed.

An independent torus/Hall proof gives the same result. The support graph
is a complete bipartite graph between the x and y vertices, with c joined
to all of them. A directed triangle on c,x_1,y_0 and two-cycles on
x_i,y_(i-1) for i>=2 form a perfect bipartite support matching. A maximum
shrunk subspace may be chosen torus-invariant; since its source weights
are distinct, it is coordinate. Each coefficient hits at most one row
from any column, so Hall's condition excludes a coordinate shrunk space.

## Minimality and the original degree constraint

For a rank-two polynomial curve of degree D, the proved degree bound is

    psi <= 2 floor((D+2)/2).

For odd psi=N=2n+1 it forces D>=2n=N-1. Similarly the coefficient-dimension
bound, under degree below characteristic, gives

    N <= 2 floor((m+1)/2),

which forces m>=N. This family attains both lower bounds simultaneously.
The rank-two curve uses exactly N consecutive coefficient slots. It is
strictly more coefficient-efficient than the earlier derivative-Hankel
rank-two curve, whose coefficient dimension is 2N-3 for N>3.

## Central amplification and a padding lower bound

Put m=2p+1, d=binom(m,p), and

    T_(p,n)=K_(p;m) tensor R_n,       b=dN.

Tensoring invertible blowups proves psi(T)=b. Injectivity of the two
coefficient maps gives coefficient dimension mN. The actual curve

    K_(p;m)(sum_(i=0)^(m-1)t^(Ni)e_i) tensor P(t)

has degree mN-1, spans the full coefficient space, and has constant rank
`r=2 binom(2p,p)`. Thus admissibility is exactly checked by

    mN<=30000,       dN<=2^64.

All coefficients and degrees remain far below the field characteristic.
For a generic nonzero curve parameter, the marked gate can be evaluated
at t=1: the one-dimensional torus above sends P(t) to a nonzero scalar
multiple of P(at). The point t=0 is a boundary and can have a smaller
marked-gate rank. It is not substituted for the actual generic mark.

Let t_p=rho(K_(2;5) tensor K_(p;m)), and let q_p be the certified padding
lower rank of K_(p;m) tensor Alt_3 from the sixth pass. The three-coefficient
specialization above gives

    tau(T_(p,n)) >= q_p+(N-3)t_p.                    (1)

Although the blocks share h_n, their rank-open conditions are compatible:
a generic tuple of the three sets of outer vectors attains the core lower
rank and the ordinary two-Koszul rank on h_n simultaneously. Equivalently,
the product of their nonzero witnessing minors is nonzero. This is a
valid lower bound, not a claim that the full space decomposes into those
blocks. In the intended field one can realize the open condition over
the base field, since the required total minor degree is at most 10b,
far below its size.

## Initial calibrated evaluation

`probe.py` uses the existing NumPy environment. It first calibrated the
15-by-15 tester (p=1,N=5), including its 150-by-150 padding matrix, in
about 0.02 seconds. The scalar/gate sweep covers p=1,...,4 and
N=3,5,7,9,13,17. The actual generic-mark gate observation exceeds b in
every tested case. In particular, at p=4,N=5 it is 638>b=630; using the
boundary mark at zero would instead give 626 and misleadingly suggest a
possible gate deficit.

These are modular lower observations at prime 1009. They do not establish
an upper rank, nor do they alone certify the intended characteristic.
The retained JSON labels them accordingly. No large padding matrices
were built after calibration. Exact generic scalar and gate profiles for
small factor sizes can instead be computed in finitely many outer
coordinates, then convolved with unused exterior directions. Those
field-uniform calculations, if available, supplement this initial report.

Reproduction:

    research_log/pass_001/audit_extensions/.venv/bin/python research_log/pass_007/overlap_skew_curves/probe.py --calibrate --padding
    research_log/pass_001/audit_extensions/.venv/bin/python research_log/pass_007/overlap_skew_curves/probe.py

The source degree bound and coefficient-dimension bound are in the
[earlier curve audit](../../pass_006/model_audit/README.md). The core
padding certificates used in (1) are in the
[derivative-Hankel exclusion](../../pass_006/derivative_hankel/README.md).
