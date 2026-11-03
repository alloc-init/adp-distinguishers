# A degree-optimal minimal-nilpotent curve for the full adjoint family

2 November 2026. This supplies a new full-coefficient family respecting
the original dense-slot budget. The unamplified family is excluded here;
the [adjoint block evaluation](adjoint_blocks/README.md) now also excludes
every central amplification under both caps, for every spanning curve.

Let g=sl_n, n>=2, L=n^2-1, and R=ad(g) acting on g. Work in prime
characteristic greater than 2^250, with the matrix-size bounds below.
The adjoint SL_n module is irreducible in this range and ad is injective.
The invariant maximally shrunk-subspace argument gives psi(R)=L.
A regular diagonal coefficient has scalar rank n^2-n, and this is the
generic rank because matrices with distinct eigenvalues are dense.

## 1. A nilpotent spanning curve of degree exactly L-1

Use indices 0,...,n-1 and define

    u_i(t)=t^i,
    w_j(t)=t^(n(j-1)),                    1<=j<=n-1,
    w_0(t)=-sum_(j=1)^(n-1)t^(n(j-1)+j),
    A(t)=u(t)w(t)^T.                                 (1)

Since w^T u=0, A(t) has trace zero and square zero. Its rank is one
at every t: u_0=w_1=1. Its largest exponent is n^2-2=L-1.

The L coefficients are independent. To prove this, suppose a linear
functional with entries b_(i,j) annihilates (1). Then

    sum_(j=1)^(n-1)t^(n(j-1))
       [sum_i b_(i,j)t^i-t^j sum_i b_(i,0)t^i]=0.     (2)

The highest n-1 coefficients, in degrees n(n-1),...,n^2-2, come only
from the final negative summand and force b_(i,0)=0 for i>=1. The
remaining brackets in (2) lie in disjoint blocks of n consecutive
exponents. They force b_(i,j)=b_(0,0) delta_(i,j). Thus the annihilator
consists exactly of the trace functional, proving full span of sl_n.
A curve spanning an L-dimensional coefficient space has degree at
least L-1, so (1) is degree-optimal for this full space.

All nonzero rank-one square-zero matrices are conjugate to E_(0,1).
Its commutator map has rank 2n-2. Therefore

    P(t)=ad_(A(t))

has constant rank 2n-2, degree L-1, and full coefficient span R.
The 30,000-slot condition is precisely n^2-1<=30000, allowing n<=173.
This is not an interpolation bound requiring a multiple of L slots.

## 2. The unamplified adjoint family is excluded

Embed sl2 in sl_n by its irreducible n-dimensional representation.
The elementary Clebsch-Gordan decomposition gives

    sl_n = V_2 direct-sum V_4 direct-sum ... direct-sum V_(2n-2)

under this subalgebra. There are no trivial components. The three-color
calculation in [the sl2 note](README.md) gives exactly eight times the
dimension on each summand for the restricted K_(2;5) padding. Thus

    tau(R)>=8L.

Independently rho(R)=L-(n-1), and every actual gate has gamma>=rho.
Consequently

    4gamma+c tau-(4+6c)L >= -4(n-1)+2cL.

The sufficient ratio is c=2/(n+1), at most 2/3. This excludes the
unamplified full adjoint family for every spanning curve. The characteristic
claim follows from the explicit sl2 splittings and eigenvalues, whose
weights are at most 2n; no modular version of an unproved generic-rank
assertion is being used.

## 3. Central amplification and its separate exclusion

For m=2p+1 and d=binom(m,p), put

    T=K_(p;m) tensor ad(sl_n),         N=dL.

The equivariant irreducibility argument again proves psi(T)=N. Its
coefficient dimension is exactly mL. An explicit spanning curve is

    K_(p;m)(sum_(i=0)^(m-1)t^(Li)e_i) tensor ad_(A(t)),

with exactly mL consecutive slots, degree mL-1, and actual rank

    r=2(n-1)binom(2p,p).                              (3)

The two caps are therefore mL<=30000 and dL<=2^64, independently.
For n=2 this is the b=3 sl2 family already excluded by the companion
note. For p=1 the principal sl2 middle-map isomorphism makes T scalar-full.
The remaining n>=3,p>=2 cases do not inherit the companion sl2 gate
bound: their minimal-nilpotent marks lie outside the principal sl2
subspace used for its mask witness. Enlarging coefficient spaces changes
both the generic masks and which marked orbits can occur.

The [completed block evaluation](adjoint_blocks/README.md) handles these
remaining cases directly. It degenerates every nonzero marked tensor to
a minimal-nilpotent pure mark, decomposes masks into two- and
three-dimensional defining blocks, and combines the resulting gate
bounds with a certified five-color standard-sl2 padding profile. All
960 capped `(p,n)` pairs with p>=2 are excluded at the uniform sufficient
ratio `291549796097/403623974952=0.7223302236485626...`.
The kernel mechanisms below remain valid structural facts, but no
longer represent an unresolved full-family case. They can still matter
when considering proper coefficient restrictions.

## 4. A Jacobi kernel obstructs the previous six-direction method

For coefficients X_1,...,X_m in sl_n write

    D=sum_i (e_i wedge) tensor ad_(X_i),
    B=sum_(i<j)e_i wedge e_j tensor [X_i,X_j].

The Jacobi identity gives D B=0. More generally every eta wedge B lies
in the corresponding D-kernel. In particular, for six chosen directions,
the map at exterior degree two cannot be injective unless every bracket
vanishes. If every bracket vanishes, the common commuting coefficient
space also cannot give the six-direction maximal-rank profile. Thus the
full-profile exclusion used for Clifford and several other factors does
not apply to this mechanism.

This relation can sometimes be quantitatively certified. Pair B with a
regular semisimple Z using the trace form. Its scalar component is the
pullback of the Kirillov alternating form

    (X,Y) -> tr(Z[X,Y]),

which has rank n^2-n. If n(n-1)>=2p, choose the X_i so the pullback has
rank 2p on the (2p+1)-dimensional outer space. Exterior Lefschetz then
makes multiplication by that scalar two-form injective from degree p-2
to degree p. Consequently the universal vector-valued kernel map has
rank at least binom(m,p-2), giving

    rho(T)<=N-binom(m,p-2)                           (4)

in this range. This bound alone does not give a gate deficit after adding
(3), so it is a structural starting point rather than a breach certificate.

## 5. A separate universal padding relation

In the tensor product of two exterior algebras put

    A=sum_(c=1)^5 sum_(i=1)^m f_c e_i X_(c,i),

of bidegree (1,1). On a g-valued element Z of bidegree (2,p), the padding
map is the signed commutator

    D Z=A Z-(-1)^p Z A.

If eta has bidegree (1,p-1), then A eta=(-1)^p eta A. Therefore
`Z=eta A` is universally in the kernel. The image rank of this universal
map may be certified by taking one nonzero linear functional on sl_n and
making the corresponding scalar component of A equal to
`sum_(c=1)^5 f_c e_c`. On the five active outer directions, its multiplication
ranks from F^5 tensor Lambda^a F^5 to Lambda^2 F^5 tensor Lambda^(a+1)F^5 are

    [5,25,50,50,10,0], a=0,...,5.

These are exact symplectic Lefschetz ranks on the active ten-dimensional
space. The unused m-5 outer coordinates are spectators. Hence for p>=2,

    tau(T)<=10N-U_p,
    U_p=sum_(a=0)^5 [5,25,50,50,10,0]_a binom(m-5,p-1-a). (5)

The map is not generally injective: the active symplectic form has rank
ten, not full rank on all m+5 variables. Formula (5) retains this limitation.
It is another valid but currently weak upper certificate.

For n>=3, the traceless part of A^2 gives a further universal relation
of bidegree (2,2). Combining its image with the first relation requires
an actual independence or intersection calculation; their ranks cannot
simply be added. Likewise higher even powers of an odd Grassmann-valued
matrix give scalar-kernel relations, but their combined image remains
a separate rank problem. No generic exactness is presumed here.

## 6. Literature and reproducibility

Ivanyos, Mittal, and Qiao's
[primary paper](https://arxiv.org/abs/2109.06403) proves full nc rank for
nontrivial irreducible matrix Lie algebras over C (Theorem 1.2). Its
Theorem 1.5 characterizes the faithful irreducible semisimple
representations with a homogeneous linear symbolic-kernel vector: apart
from the trivial case, these are precisely adjoint representations of
simple Lie algebras. This motivates the adjoint source. The field-uniform
nc proof for the concrete family above uses algebraic-group equivariance
and simplicity of sl_n in the stated range, separately from that paper's
complex theorem.

Heaton, Sriwongsa, and Willenbring's
[principal-embedding paper](https://www.numdam.org/item/10.5802/alco.138.pdf)
is additional primary background. The specific type-A branching needed
above follows directly from Clebsch-Gordan and is reproduced here.
Both PDFs are saved in literature, and searchable extracts are retained
in this directory. The nilpotent curve, gate formulas, and padding
inequalities above are deductions for this investigation, not claims
quoted from those papers.

`adjoint_curve_check.py` verifies coefficient independence and the two
adjoint ranks for n=2,...,8 as small consistency checks. The proofs above
are not extrapolations from those checks. No large tester is assembled.
