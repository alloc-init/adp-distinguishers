# A new primitive symplectic family with a finite actual gate deficit

2 November 2026. Proved. This is a new practical-size family with an
actual-curve gate deficit, but its retained padding certificate does
**not** improve the known approximately 1.24437 ratio.

The marked-rank derivation in `primitive_symplectic_draft.md` has passed
the independent audit at
`../new_graded_families/primitive_symplectic_audit.md`. In the notation of
that derivation, choose

    n=11, a=q=3, s=44,
    A=Lambda(k^22)/(omega), P_3=1518, P_6=67298,
    T: A_3 tensor (k^44)* -> Hom(A_3 tensor k^44,A_6).

Its matrix dimensions are 67298 by 66792. If a square presentation is
required, append 506 zero source columns. This leaves all ranks below
unchanged, including psi, while the square size remains 67298.

The group Sp_22 times GL_44 acts irreducibly on source and target, so the
nonzero equivariant matrix space has

    b=psi(T)=66792.

An actual spanning curve of row covectors times isotropic 3-volumes has

    r=binom(19,3)-binom(19,1)=950.

The interpolation construction in the draft gives a polynomial curve
of degree at most

    (2nq+1)(s P_3-1)=67*66791=4474997<2^23.

Both matrix size and curve degree are comfortably within the user's
stated range.

## Scalar gate certificate

For independent forms phi_1,...,phi_s in A_q, q odd, the row multiplication
map M has an explicit kernel map

    Sym^2(k^s) -> k^s tensor A_q,
    u v maps to u tensor phi_v + v tensor phi_u.

It is injective when the phi_j are independent and the characteristic
is not two. Its composition with M is zero because odd forms anticommute.
The independence condition is open and nonempty since s<=P_q. Hence

    rho(T)<=s P_q-binom(s+1,2)=66792-990=65802.

Using the actual-curve inequality gamma<=rho+r gives

    gamma(T)<=66752=b-40.                               (1)

Thus this is a genuine gate deficit, established without sampled large
matrix ranks. No exact scalar-rank equality is claimed.

## Padding certificate

Use exterior Hodge duality to write K_(2;5) as contraction from Lambda^3 E
to Lambda^2 E. Let the 5s generic coefficient forms be phi_(i,j) in A_q.
There is a universal kernel map

    Lambda^4 E tensor Lambda^2(k^s)
       -> Lambda^3 E tensor k^s tensor A_q,

    eta tensor (u wedge v)
       maps to sum_i iota_i(eta) tensor
             [v tensor phi_(i,u)-u tensor phi_(i,v)].    (2)

The composite with the padding operator is zero: the contractions
anticommute, the phi_(i,j) anticommute, and the column alternation in (2)
cancels the two terms. If the 5s forms are independent, (2) is injective.
Indeed, before replacing the coefficient symbols by forms it is the
tensor product, followed by a factor permutation, of the injective
exterior comultiplications on Lambda^4 E and Lambda^2(k^s).

Here 5s=220<=1518, so that independence is generic. Therefore

    tau(T)<=10b-5 binom(s,2)=667920-4730=663190.          (3)

Combining (1) and (3) gives a strictly negative leading local margin for

    c < 4*40/(663190-6*66792)
      = 80/131219 ~=0.000609667.

This is far below 1.24437. The point of the example is that a genuinely
new primitive symplectic construction has a proved actual-curve gate
deficit at small matrix size, with a degree-one padding kernel and a
fully explicit finite characteristic argument. Improving its response
requires stronger higher-degree kernel bounds; the small displayed
threshold must not be presented as a stronger ADP obstruction.
