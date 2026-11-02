# Product marks sharpen the full-scalar-factor exclusion

2 November 2026. This completes an argument identified in the independent
small-family investigation. The two-active-vector calculation below is
explicit and uses no representation multiplicity assumptions.

Let R be an N-by-N matrix space containing an invertible A_0, and let
T=K_(p;2p+1) tensor R. Put d=binom(2p+1,p), k=binom(2p,p), b=dN.
Assume its actual spanning curve has the product form

    P(t)=K(v(t)) tensor B(t),       rank B(t)=r generically.

Then in every characteristic its marked triangular response satisfies

    gamma(T) >= k(N+r).                                    (1)

Fix a regular mark v,B of the indicated ranks, and choose w independent
of v. Specialize the mask to K(w) tensor A_0. Split F=span(v,w) direct-sum G.
Both wedge maps preserve the G degree. On active degree zero their matrix
columns are respectively (B,0)^T and (0,A_0)^T. The corresponding triangular
gate has rank N+r: its second source vector is recovered through A_0,
while its first contributes the independent rank-r image through B.

On active degree one the maps are the rows (0,B) and (-A_0,0).
The upper output is unrestricted through A_0, while the lower output has
rank r, so this gate also has rank N+r. Active degree two contributes zero.
The two nonzero cases have multiplicities binom(2p-1,p) and
binom(2p-1,p-1), respectively. Their sum is k, proving (1).
A specialization is sufficient for this lower bound on generic gate rank.

Use t_p and C_p from full_scalar_factor.md. In characteristic >3,

tau(T)>=t_p N, so the leading joint margin is nonnegative whenever

    c >= max{0, C_p[1−((p+1)/p)(r/N)]}.                   (2)

Unlike the general-curve bound in that note, (2) uses the actual rank of
the factor curve. It does not claim an additive margin of four by itself.

## Small coefficient dimension of the factor curve

Suppose the coefficient span of B(t) has dimension m_R<=4. Spanning of
the full product tester implies that B(t) spans R. The proved sharp
coefficient-dimension theorem gives

    N=psi(R) <= r floor((m_R+1)/2) <=2r,

in characteristic zero or characteristic greater than the polynomial
degree of B(t). For a polynomial product curve one can choose primitive
polynomial factors, each of degree at most the original curve degree.
Thus the user's degree-below-characteristic assumption suffices.

For p=1 the right side of (2) is zero. For p>=2 it is at most

    D_p=C_p(p−1)/(2p)
       =2(p−1)(2p−1)(2p−3)/(7p^3+27p^2−58p+12)
       <8/7.                                               (3)

The denominator is positive for p>=2. After cross multiplication, the
strict inequality in (3) reduces to

    6(64p^2−103p+23)>0,

which is immediate at p=2 and increases thereafter. Therefore every such
product-mark tester satisfies the leading local budget at c=8/7, below
the supplied necessary ratio near 1.24437. No ambient-size restriction is
needed for this exclusion class.

More generally, if f=floor((m_R+1)/2), replace r/N in (2) by 1/f. This
provides a dimension-independent sufficient ratio for each factor
coefficient dimension; it need not improve the existing threshold when
m_R is larger.

The hypotheses matter: the factor must have full scalar rank, and the
actual curve must factor as displayed. No statement about arbitrary
nonproduct marks or non-full-scalar second factors follows from (1).
