# Jordan multiplication: a new candidate, excluded at the practical size

2 November 2026. Proved in characteristic greater than 2^210, covering the
user's approximately 256-bit characteristic. The construction initially
escaped the full-symmetric-factor and anticommutation exclusions. A
separate block argument and small bounded-minor certificates settle it.

Let J_n=Sym_n(k), N=n(n+1)/2, and define

    R_n={L_A : X maps to AX+XA on J_n, A in J_n}.

Consider T=K_(p;2p+1) tensor R_n, of size b=dN, d=binom(2p+1,p).
Since L_I=2I, this has full nc rank b. The rank-one coefficient curve
A(t)=u(t)u(t)^transpose has actual R_n-rank n: the map X maps to Xu is
surjective from Sym_n to k^n, and v maps to uv^transpose+vu^transpose is
injective for u!=0. Thus a product marked curve has rank

    r=binom(2p,p)n.

There is an actual spanning polynomial curve: interpolate u(t) through a
rank-one spanning set for Sym_n, and v(t) through the m=2p+1 exterior
coefficient basis vectors, using mN paired points. Then
K(v(t)) tensor L_(u(t)u(t)^transpose) has degree at most 3(mN-1), below
2^66 when dN<=2^64. This is a genuine low-rank curve; formal coefficient
span has not been substituted for an unspecified mark.

**Result.** Every member of this product-curve family with dN<=2^64 is
excluded as a source of a ratio above 1.24437. For n>=5, a stronger
statement holds for every actual spanning curve:

    c=29185/23508=1.2414922579... suffices.               (1)

The proximity of (1) to the supplied threshold is incidental; it is a
conservative scalar/padding lower bound, not an exact response.

## Six-direction lower profiles

For six operators B_i in an L-by-L coefficient space, let

    D_j=sum_i e_i wedge tensor B_i
       : Lambda^j k^6 tensor k^L -> Lambda^(j+1) k^6 tensor k^L.

The maximal possible profile is L times

    [1,6,15,15,6,1], j=0,...,5.                          (2)

All the Jordan operators are self-adjoint for the trace pairing
tr(XY), which is nondegenerate in odd characteristic. Exterior duality
therefore makes the ranks symmetric about j=5/2. Three retained fixtures
give the following lower profiles, expressed as deficits from (2):

| Jordan block | Dimension L | Deficits from (2) |
|---|---:|---|
| Sym_1 | 1 | [0,1,5,5,1,0] |
| Sym_2 | 3 | [0,1,9,9,1,0] |
| Sym_3 | 6 | [0,1,6,6,1,0] |
| Sym_5, separate sparse fixture | 15 | [0,1,8,8,1,0] |

For Sym_1, one nonzero scalar direction proves the profile directly.
The other three fixtures are stored in `jordan_n2_certificate.json`,
`jordan_n3_certificate.json`, and `jordan_n5_certificate.json`.

These are genuine lower certificates in every sufficiently large
characteristic. Their selected integer minors reduce to full rank modulo
65521. The squared Hadamard bounds have at most 84, 354, and 420 bits,
respectively. Hence their determinants are nonzero integers of absolute
value less than 2^210. Every prime greater than 2^210 preserves them.
The script `jordan_bounds.py` rechecks the retained minors and their
bounds; no unproved generic upper-rank claim is used.

## Block diagonal coefficient matrices

Write n=3k+r with 0<=r<=2. Restrict each coefficient A_i to block diagonal
form with k blocks of size three and one residual block of size r if
needed. Then Sym_n decomposes into its diagonal symmetric blocks and its
off-diagonal rectangular blocks. On an off-diagonal block X of size a by b,

    L_(A_i)(X)=A_i^(a)X+X A_i^(b).

Every such rectangular block has a nonempty open condition for profile
(2). To see this, set the coefficient matrices on one side to zero and
on a size-three side use the full six-direction Sym_3 fixture from
`six_direction_witness.json`. The rectangular action is a direct sum of
copies of those standard three-by-three matrices. All cross blocks here
have a size-three side.

Each diagonal block has a nonempty open condition for its retained lower
profile. These finitely many open sets intersect in the irreducible affine
space of all six block diagonal coefficient tuples. Therefore a single
six-tuple simultaneously attains all the required lower bounds. This
argument is over the algebraic closure of the base field, which suffices
for generic rank; it does not require counting base-field specializations.

The total deficit from N times (2) is thus

    [0,y,z,z,y,0],
    y=k+1_(r>0),
    z=6k + (0 if r=0, 5 if r=1, 9 if r=2).              (3)

## Convert the profiles to ADP bounds

For m=2p+1>=7 define

    U_p=binom(m-6,p-1)+binom(m-6,p-4),
    V_p=binom(m-6,p-2)+binom(m-6,p-3),
    x_p=5(p+1)(11p^2-20p+6)/[m(2p-1)(2p-3)].

The unused m-6 exterior coordinates give the scalar lower bound

    rho(T)>=N d x_p/10 - y U_p-z V_p.                   (4)

Independently, the invertible member L_I gives tau(T)>=N d x_p. The
actual spanning curve theorem gives gamma(T)>=rho(T)+1. Consequently

    c >= [4-(2/5)x_p+4(yU_p+zV_p)/(Nd)]/(x_p-6)         (5)

is sufficient, with a positive residual margin of at least four.

For fixed p and residue r, the normalized loss (yU_p+zV_p)/N strictly
decreases as n increases in that residue class. Its numerator is A n+B_r,
where A=(U_p+6V_p)/3>0 and

    B_0=0, B_1=(2/3)U_p+3V_p, B_2=(1/3)U_p+5V_p.

Dividing by N=n(n+1)/2 makes the monotonicity immediate. For all n>=6,
the size bound implies p<=30. It is therefore enough to check (5) for
n=6,7,8 and p=3,...,30. Exact rational evaluation gives the maximum (1),
at n=7,p=30. The cases p=1,2 are already excluded by the fourth-pass
full-scalar-factor theorem.

For n=5, use its separate profile with y=1,z=8. The size bound implies
p<=31, and the maximum of (5) over p=3,...,31 is

    2155678/1745235=1.2351792165... < (1).

For n<=4, the product mark has relative factor rank n/N=2/(n+1)>=2/5.
The fourth-pass product-mark full-scalar bound, with p<=33, gives at most

    (9009/4651)[1-(34/33)(2/5)] <1.139 < (1).

Thus the canonical product-curve Jordan family is excluded at every n.
The n>=5 theorem applies even to other actual spanning curves.

## Reproduction and research significance

Run `jordan_bounds.py` with the existing audit NumPy environment. It
verifies only small retained minors and 113 exact rational cases; the
large testers are never constructed. `jordan_sparse_certificate.py`
reconstructs the sparse n=5 fixture in under one second on this machine.
The exploratory `jordan_probe.py` found the near-maximal profiles at
n=3,...,8, but those samples are not the proof for arbitrary n or for the
actual characteristic. The block argument and bounded minors supply it.

This family was a credible new mechanism because its actual rank falls
as 2/(n+1) while its full-scalar coefficient space has only N dimensions.
The exclusion identifies why it fails: even six coefficient directions
already force a sufficiently large scalar response at the practical size.
