# Two-form wedge amplification under both size caps

2 November 2026. A new application of the sixth-pass Boolean padding
argument excludes this full family, including every possible spanning
curve. This is an ordinary large-characteristic construction. It does
not use the characteristic-dependent nilpotence of the archived
third-pass even-form proposal.

Let E have dimension m=2p+1 and V have dimension n=2a+2. Consider

    R_a = {phi wedge - : Lambda^a V -> Lambda^(a+2) V : phi in Lambda^2 V},
    T_(p,a) = K_(p;2p+1) tensor R_a,
    d=binom(m,p), L=binom(2a+2,a), N=dL.

We take p,a>=1. The a=0 factor is one-dimensional and adds no new family;
the unamplified p=0 space contains an invertible scalar matrix and already
satisfies the local inequality. The coefficient dimension for p,a>=1 is
`m binom(n,2)`. The coefficient map is injective: a nonzero two-form can
be changed to alternating normal form, and its first term acts nontrivially
on an a-fold wedge avoiding those two coordinates. Equivariance also gives
this directly from irreducibility of Lambda^2 V.

The square source and target are irreducible for GL(E) times GL(V), so
the full coefficient space has nc rank N. Alternatively, R_a contains
an invertible matrix: multiplication by a nondegenerate symplectic form
is a Lefschetz isomorphism from degree a to a+2. The central Koszul factor
has full nc rank, and tensoring its invertible blowup with this matrix
certifies the assertion.

## Curves and the marked gate

A decomposable two-form has rank

    r_a=binom(2a,a), beta=r_a/L=(a+2)/(2(2a+1)).

There is an explicit decomposable spanning curve of degree at most
`D=2[binom(n,2)-1]`: at binom(n,2) distinct field points, interpolate
two vectors whose wedges are the standard two-form basis. Each vector
has degree at most binom(n,2)-1. Its wedge is generically nonzero and
has coefficient span exactly Lambda^2 V. Multiplying by an outer vector
curve with exponents `0,D+1,...,(m-1)(D+1)` gives the full tensor coefficient
span and degree at most `m(D+1)-1`. This is an available degree bound,
not a lower bound for all curves. Of the 527 parameter pairs screened
below, 466 already have this particular bound below 30,000.

The exclusion does not require this curve. Every nonzero mark in the
full tensor space degenerates, under GL(E), to `e tensor phi` with
phi nonzero. Alternating normal form and a diagonal degeneration in
GL(V) then give a nonzero decomposable two-form. These transformations
preserve the matrix space up to source and target equivalence. Generic
gate rank cannot increase in a degeneration of its mark.

Since R_a contains an invertible scalar matrix, the elementary
[two-active-vector gate calculation](../../fourth_pass/small_size_families/product_mark_full_scalar.md)
therefore gives, for every spanning curve,

    gamma >= G = binom(2p,p)(L+r_a)
               = [(p+1)/(2p+1)](1+beta)N.                 (1)

The degeneration is what extends the product-mark lemma to arbitrary
marks here; a generic curve is not assumed to factor.

## Padding through commuting pair operators

Write V as the direct sum of a+1 two-dimensional spaces with bases
`x_i,y_i`. Restrict the two-form coefficients to
`eta_i=x_i wedge y_i`. These even operators commute and square to zero.
An exterior monomial has, in each pair, either no vector, one selected
vector, or both vectors. The single occupancies are spectators.

Suppose k pairs are active, meaning either empty or double, and a+1-k
pairs are singly occupied. A source of exterior degree a has
`(k-1)/2` double pairs. Thus k is odd, and the active map is precisely
the middle Boolean map on k sites, from degree `(k-1)/2` to `(k+1)/2`.
Its multiplicity is

    M_k=binom(a+1,k) 2^(a+1-k).

The dimensions satisfy the exact identity

    L=sum_(odd k>=1) M_k binom(k,(k-1)/2).                (2)

Use the certified three-site padding rank X_3(p) and ordinary two-Koszul
rank t_p from the [sixth-pass proof](../../sixth_pass/boolean_padding/README.md).
For p>=2,

    t_p/d=5(p+1)(11p^2-20p+6)/[(2p+1)(2p-1)(2p-3)],

and t_1=24. Put Delta_p=X_3(p)-3t_p. The three-site profile used for X_3
is the saved characteristic-uniform certificate, whose middle entry is
169079, not the larger experimental modular rank.

For m>=20 the Boolean local lemma bounds the k-site padding block by

    binom(k,(k-1)/2)t_p + Cat_((k-3)/2) Delta_p,          (3)

for odd k>=3; the k=1 rank is t_p. On summing (3), the padding response
satisfies

    tau >= Q = L t_p + max(0,W_a Delta_p),
    W_a=sum_(odd k>=3) M_k Cat_((k-3)/2).                (4)

For m<20 we use Q=L t_p. This baseline holds for every m by taking all
pair coefficients equal: the Boolean central maps are invertible.

The same mask variables act in several occupancy blocks. Their separate
rank witnesses are compatible because each is a nonempty rank-open
condition in the full allowed mask parameter space. The product of the
selected nonzero minor polynomials has total degree at most 10N<2^68.
Consequently a field of characteristic greater than 2^250 contains a
simultaneous witness. The Boolean Lefschetz denominators are much smaller
than the characteristic; the reused three-site minor certificate has
already been checked uniformly in this range. No independence assumption
on all 5(a+1) outer coefficient vectors is needed.

## Exact finite exclusion

The script imposes the necessary coefficient-dimension cap and the
independent matrix-size cap:

    (2p+1)binom(2a+2,2)<=30000, N<=2^64.

This deliberately includes cases whose displayed interpolation curve is
too long. Excluding that larger set also excludes every shorter spanning
curve that could exist. It says nothing automatic about proper coefficient
subspaces, which change the mask space.

There are 527 pairs. All have Q>6N, and all satisfy

    4(G-N)+c(Q-6N)>=0

at the uniform sufficient value

    c=118842829312130/113134090416547
      =1.0504599354143749... < 1.24437.

The worst certified pair is p=17,a=16:

    N=10000624086615739500,
    coefficient dimension=19635,
    G=6545863038512120400,
    Q=73158976553330522160.

The extra Catalan contribution to Q at this pair is
1642154953610927160. The screen uses exact rational arithmetic. Since
`4 binom(67,33)>2^64`, p>=33 is impossible; at p=1 already a=32
exceeds the size cap, so the finite loop a<100 covers every possibility.

Reproduce with:

    python3 research_log/seventh_pass/even_wedge_amplification/screen.py

The [independent audit](independent_audit.md) checks the occupancy
identification, all-mark argument, field transfer, and finite coverage.
