# Lie-orbit families: small-coefficient constructions and full-family exclusions

2 November 2026. This branch investigates coefficient spaces coming from
Lie algebra representations and polynomial curves in nilpotent orbits.
These differ from exterior-form multiplication, primitive quotients,
Clifford spaces, and the derivative-Hankel family.

The strongest completed result is an exclusion of **every central Koszul
amplification of a nontrivial irreducible sl2 representation**, under the
matrix-size ceiling, for every spanning curve. All these families have
an explicit nilpotent spanning curve with at most 195 coefficients. The
uniform sufficient ratio proved here is

    c=18239/42530=0.4288502233717376... .               (1)

A second source, the full adjoint representation of sl_n, has an explicit
minimal-degree curve in the minimal nilpotent orbit. Its unamplified
members and all central amplifications under both caps are now excluded.
The [adjoint block evaluation](adjoint_blocks/README.md) proves the latter
with a separate marked-gate argument and five-color padding certificate:
all 960 capped pairs with p>=2 satisfy the sufficient bound
`c=291549796097/403623974952=0.7223302236485626...`. The p=1 spaces are
scalar-full. This conclusion holds for every spanning curve of each full
coefficient space; proper coefficient restrictions require separate work.

All statements below are valid in prime characteristic greater than
2^250 under matrix size at most 2^64. The low-degree constructions respect
the 30,000-slot bound. Numeric ranks are exact rational calculations or
bounded-integer-minor lower certificates, never sampled upper bounds.

## 1. The amplified sl2 representation family

Let V_ell=Sym^ell(F^2), ell>=1, of dimension b=ell+1. Let pi_ell denote
the standard sl2 representation with basis v_0,...,v_ell:

    E v_i=i v_(i-1), H v_i=(ell-2i)v_i,
    F v_i=(ell-i)v_(i+1).

Set m=2p+1, d=binom(m,p), and

    T_(p,ell)=K_(p;m) tensor pi_ell(sl2),    N=bd.

The source and target are irreducible under GL_m times SL2. The tester
is a nonzero equivariant matrix space between equal-dimensional modules;
the canonical maximally shrunk-subspace argument proves psi(T)=N.
The coefficient map is injective, so its dimension is exactly 3m.

The coefficient polynomial `E+tH-t^2F` is nonzero and nilpotent at every
t. Its image under pi has constant rank ell=b-1. Thus

    P(t)=K_(p;m)(sum_(i=0)^(m-1)t^(3i)e_i)
                           tensor pi(E+tH-t^2F)

spans all 3m coefficient directions, has degree 3m-1, and has actual rank

    r=binom(2p,p)(b-1).

The exponent intervals are disjoint, so the degree is minimal for a
spanning curve in this full coefficient space. Since b>=2 and N<=2^64,
p<=32; hence there are at most 195 slots and the degree is at most 194.

## 2. A three-direction operator that is always invertible in the middle

Put W=sl2* and consider

    D_j=sum_(i=1)^3 (w_i wedge) tensor pi(x_i)
      : Lambda^j W tensor V_ell -> Lambda^(j+1) W tensor V_ell,

where x_i and w_i are dual bases. The endpoint maps are respectively
injective and surjective because V_ell and its dual have no common
annihilated vectors. After exterior volume and Killing-form identifications,
D_1 is a nonzero scalar multiple of the cross-Casimir on V_2 tensor V_ell.
The decomposition is

    V_2 tensor V_ell = V_(ell+2) + V_ell + V_(ell-2),

with the last summand omitted for ell=1. From the Casimir value
C(j)=j(j+2), the eigenvalues, up to one common nonzero factor, are

    ell, -2, -ell-2.

They are nonzero in the stated field. Consequently the exact local ranks
are `[b,3b,b,0]`. The Clebsch-Gordan splitting and these identities are
valid here: every highest weight involved is less than 2^64+2, far below
the characteristic, and the usual explicit sl2 splittings divide only
by smaller positive integers. In particular p=1 gives a scalar-full
amplified tester, immediately excluded by gamma>=N and tau>=6N.

Restricting K_(2;5) to these three color directions decomposes it as
K_(2;3), two copies of K_(1;3), and K_(0;3). Thus an unamplified nontrivial
sl2 module has padding rank at least 8b. This fact also supplies the
adjoint-family exclusion in the companion note.

## 3. Exact actual gate in only four outer directions

For p>=2 choose the pure mark `K(e_0) tensor pi(E)`. A generic mask has
three independent outer coefficient vectors, which together with e_0
are independent. A GL_m change identifies these four vectors with
coordinates e_0,e_1,e_2,e_3. On Lambda^j F^4 tensor V_ell put

    P=e_0 wedge tensor E,
    Y=e_1 wedge tensor E + e_2 wedge tensor H + e_3 wedge tensor F.

The local triangular gate `[[P,Y],[0,P]]` has exact rank profile

    G_j=[2b-1,6b-1,6b-1,2b-1,0], j=0,...,4.          (2)

Here is an elementary kernel calculation. At j=0, the lower gate
condition forces the lower vector into ker E. Its H component in the
upper condition then forces that vector to zero. The upper vector is
free in ker E, giving nullity one and rank 2b-1.

At j=1, write the upper input as e_0 a+sum e_i b_i and the lower as
e_0 c+sum e_i d_i. The lower gate condition says E d_i=0. The component
of the upper equation in Lambda^2 span(e_1,e_2,e_3) says D_1(d_i)=0;
Section 2 implies d_i=0. The remaining conditions are

    E b_i=X_i c,  X_i=E,H,F.

The latter require c to have zero coordinates at v_ell and v_(ell-1),
so there are b-2 choices for c; every b_i then has one free ker E
coordinate. The vector a is arbitrary. Total nullity is
`(b-2)+3+b=2b+1`, giving rank 8b-(2b+1)=6b-1.
Exterior duality, contragredience of V_ell, and interchange of the two
gate blocks identify j=2,3 with j=1,0. This proves (2).

Splitting off the other outer variables yields the exact pure-mark gate

    gamma_pure=sum_j G_j binom(2p-3,p-j),
    gamma_pure/N=1+1/(2p+1)
                    -(p^2-1)/[b(4p^2-1)].            (3)

The script `sl2_gate_profile.py` independently checks (2) for ell=1,...,20
by exact rational elimination in weight blocks of size at most twelve.
This is a consistency check of the displayed all-ell proof, not its basis.

### Scope for every actual curve

The coefficient representation is F^m tensor Sym^2 F^2. Every nonzero
coefficient tensor degenerates to a pure tensor e_0 tensor E: project
the outer component to a nonzero binary quadratic, change SL2 basis so
its highest coefficient is nonzero, then take its highest-weight limit.
These group actions preserve T and are induced by source/target changes.
Generic-mask gate rank cannot increase in the limit. Therefore (3) is
a lower bound at **every nonzero mark** and on every actual spanning
curve. Equality is asserted for the explicit nilpotent curve.

## 4. Padding and a finite uniform exclusion

Let t_p=rho(K_(2;5) tensor K_(p;m)) and x_p=t_p/d. The earlier exact
formula is

    x_p=5(p+1)(11p^2-20p+6)/[(2p+1)(2p-1)(2p-3)].

If b is even, pi(H) is invertible and tau>=b t_p. If b is odd, it has
rank b-1 and tau>=(b-1)t_p. Formula (3) gives gamma_pure>=N whenever

    b >= (p^2-1)/(2p-1).

For p<=32 this threshold is less than 17. Also the odd-b scalar padding
bound already exceeds 6N for every b>=9. Thus only b=2,...,16 can require
a positive ratio from these bounds; all larger b are covered analytically.
The exceptional odd dimensions b=3,5,7 receive additional padding bounds.

For b=3 use the certified alternating-core profiles from
[the sixth pass](../../sixth_pass/derivative_hankel/README.md), together
with the stronger actual gate (3). For b=5,7 restrict the padding colors
to three, and take nine independent outer coefficient directions:

    D=sum_(i=E,H,F) sum_(c=0)^2
          (f_c wedge) tensor (e_(i,c) wedge) tensor pi(i).

The unused two padding coordinates decompose K_(2;5) as in Section 2.
Exact rational calculations give the following total local rank profiles:

    b=5: [50,450,1659,3570,4740,3570,1659,450,50,0],
    b=7: [70,630,2324,4998,6636,4998,2324,630,70,0].  (4)

Convolution with binom(m-9,p-j) gives a padding lower bound for p>=4.
For p=2,3 the scalar-factor bound suffices. These are ranks of one fixed
nine-direction specialization; they are not generic upper ranks.

The weight blocks preserve the three color differences
`padding occupancy minus outer color occupancy`, and the sl2 total
weight. Permutations of colors and the sl2 Weyl involution identify
blocks, by signed or nonzero diagonal basis changes. Their orbit keys
are the sorted color weights and the absolute sl2 weight. The code
checks modular ranks against exact rational elimination of one block
per orbit. The largest pivot numerator remains below 2^250 (in fact
far smaller; exact metadata are retained). Every introduced denominator
has prime factors among earlier pivot numerators, so the same rank lower
certificates hold over the intended field. The complete two profiles
took about one second after a 0.03-second low-grade calibration.

The exact finite calculation uses

    c_suff=4(N-gamma_pure)/(tau_lower-6N).

Every denominator is positive. Its largest values are:

| Factor dimension | Largest sufficient ratio | Parameters |
| --- | ---: | --- |
| b even | 18239/42530 = 0.428850223372 | p=32,b=2 |
| b=3 | 8563968059/38061311967 = 0.225004541788 | p=32 |
| b=5 | 16137916/52991313 = 0.304538896781 | p=32 |
| b=7 | 13144846/76130859 = 0.172661206936 | p=31 |
| b odd, b>=9 | 18544/90445 = 0.205030681630 | p=32,b=9 |

Thus (1) controls the entire family, for every spanning curve. This is an
exclusion, not an adverse-ratio certificate. It does not claim optimality
of (1), since the padding bounds can be strict.

## 5. Reproduction and companion construction

    python3 research_log/seventh_pass/lie_orbit_families/sl2_gate_profile.py
    python3 research_log/seventh_pass/lie_orbit_families/sl2_padding_profile.py --ell 4 --rational
    python3 research_log/seventh_pass/lie_orbit_families/sl2_padding_profile.py --ell 6 --rational
    python3 research_log/seventh_pass/lie_orbit_families/finite_screen.py

All code uses standard-library Python and the existing fifth-pass exact
elimination routines. No new environment or package was installed.

[The adjoint-orbit note](adjoint_sl_n.md) gives the degree-optimal full
sl_n curve, the unamplified exclusion, and the Jacobi kernel mechanism.
The [completed adjoint evaluation](adjoint_blocks/README.md) excludes
central amplification using different block witnesses despite that
kernel. The literature source and scope are recorded in the orbit note.
