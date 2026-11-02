# Nonrectangular isotypic exterior sectors

2 November 2026. This is a new family **within this investigation**, extending
the rectangular invariant sector from the third and fourth passes. It is not a
claim that these Young flattenings are new in representation theory.

The construction is valid, has full nc rank and an actual spanning pure-power
curve, and permits exact finite scalar/padding bounds without constructing its
large matrices. The new cubic universal-syzygy argument also counts nonfree
exterior modules with only three or four active generators. Nevertheless, the
250 checked practical-size cases do not improve the supplied ratio near
1.24437. The best new nonrectangular certified necessary ratio is approximately
0.481243. These are limitations of the certificates, **not exclusions of the
actual generic ranks**.

## 1. The family

Let Q be odd, W=F^Q, and let

\[
\mu=(\mu_1\ge\cdots\ge\mu_Q=0),\qquad
\mu_i+\mu_{Q+1-i}=w.
\]

Because Q is odd, w=2b is even and the middle entry is b. Fix a>=0 and put

\[
n=2a+w+1,\qquad V=F^n,\qquad
M_k=S_{(\mu+k^Q)'}V,\quad 0\le k\le n-w.
\tag{1}
\]

Work in characteristic zero or characteristic ell>nQ. Exterior Cauchy
decomposition in Lambda(V tensor W) identifies M_k with the multiplicity
space of the GL(W) representation S_(mu+k^Q) W. Multiplication by its
degree-Q determinant-isotypic coefficient space

\[
Z=\operatorname{Sym}^Q V\otimes\det W
\]

maps M_k to M_(k+1). We suppress the one-dimensional determinant factor.
Since Q is odd, the coefficient operators anticommute and square to zero.

The multiplication map is nonzero at every allowable neighboring stage.
Take the exterior monomial having column heights mu_i+k; it is a highest
weight vector for GL(W). There is an empty V-row when k<n-w. Multiplication
by all Q generators in that row is nonzero, and is again a GL(W) highest
weight vector, now of weight mu+(k+1)^Q. This verifies nonzero multiplication
on the multiplicity spaces, without presuming a nonzero Pieri map merely
from a character calculation.

Each M_k is irreducible for GL(V). The invariant maximally shrunk-subspace
argument therefore gives

\[
\psi(Z:M_k\to M_{k+1})=\min(\dim M_k,\dim M_{k+1}).
\tag{2}
\]

The self-complementary condition on mu identifies M_a and M_(a+1) as dual
representations up to a determinant twist. Thus the central tester is square,
of size B=dim M_a, and has full nc rank B.

The rectangle is precisely mu=0. For Q=3 every self-complementary choice is
mu=(2b,b,0). For example a=0,b=1 gives the 8 by 8 ternary-cubic Aronhold
flattening, a useful check that this is a genuine familiar representation
construction. Ottaviani explicitly identifies its nonzero Pfaffian with the
Aronhold invariant. His five-variable cubic construction likewise has size
45 and marked rank six, agreeing with a=0,b=2; its generic scalar rank is
45. Both small examples are scalar-full and consequently not adverse
testers. See the sources below.

## 2. Dimensions, adjacent stages, and actual marked rank

For column heights h_i=mu_i+k, the hook-content formula becomes

\[
D(n,k,\mu)=
\prod_{i=1}^Q
\frac{(n+i-1)!}{(n+i-1-h_i)!\,(h_i+Q-i)!}
\prod_{i<j}(h_i-h_j+j-i).
\tag{3}
\]

It is zero outside 0<=k<=n-w. Self-complementarity gives the useful exact
neighbor formula

\[
\frac{D(n,a-j,\mu)}{D(n,a,\mu)}
=\prod_{i=1}^Q\prod_{t=0}^{j-1}
\frac{a+\mu_i+Q-i-t}{a+\mu_i+Q-i+t+2}.
\tag{4}
\]

Adding nonzero mu changes the Hilbert profile and can flatten some of these
factors. It also changes the matrix size; it is not a free improvement.

For a nonzero v in V define

\[
\alpha(v)=(v\otimes w_1)\wedge\cdots\wedge(v\otimes w_Q).
\]

Split V=Fv direct-sum V'. Multiplication by alpha(v) kills positive occupancy
in the v-row and is injective on occupancy zero. The surviving multiplicity
space is exactly S_(mu+a^Q)' V'. Hence the **actual** marked rank is

\[
r=D(n-1,a,\mu),\qquad
\frac rB=\prod_{i=1}^Q
\frac{n+i-1-a-\mu_i}{n+i-1}.
\tag{5}
\]

Pure powers span Sym^Q V in the stated characteristic range. The explicit
weak-composition interpolation curve used for the rectangular family works
unchanged: with L=binom(n+Q-1,Q), interpolate the L vectors given by weak
compositions of Q, then take their Qth powers. This produces a spanning
polynomial curve of degree at most Q(L-1), with rank r at a generic point.
Require additionally ell>Q(L-1). The degrees in the finite scans are tiny
compared with a 256-bit prime; no characteristic-sized-degree device is used.

## 3. Exact diagonal witnesses on the multiplicity module

Put H=direct-sum_(j=1)^(Q-1) Lambda^j W. Let

\[
h_\mu(\ell,d)=[S_{\mu+d^Q}W:H^{\otimes\ell}].
\]

Exterior Cauchy and removal of empty/full rows give the exact inversion

\[
D(\ell,k,\mu)=
\sum_{j=0}^{\ell}\binom\ell j
\sum_d h_\mu(j,d)\binom{\ell-j}{k-d}.
\tag{6}
\]

This triangular identity computes every h_mu using integers. The code checks
nonnegativity and the degree-support condition
ell<=|mu|+Qd<=(Q-1)ell.

Choose diagonal coefficients phi_i=sum_r c_(ir) alpha(e_r), where the
5 by n matrix c has every subset of at most five columns independent.
A Vandermonde matrix at distinct field points supplies such a choice.
Once ell partial rows are fixed, the remaining m=n-ell empty/full rows form
an ordinary exterior module Lambda F^m. Its degree is k-d, its multiplicity
is binom(n,ell) h_mu(ell,d), and the five coefficient actions have rank
min(m,5). Koszul signs from the partial rows can be absorbed by rescaling
the active generators.

For s generic diagonal coefficients the product-rank witness is therefore

\[
R_s(n,k,\mu)=
\sum_{\ell=0}^{n-s}\binom n\ell\sum_d
h_\mu(\ell,d)\binom{n-\ell-s}{k-d}.
\tag{7}
\]

At the preceding stage, a scalar coefficient image lies in the central
coefficient kernel. Thus

\[
\rho\le B-L,\qquad
L=\max\left\{R_1(n,a-1,\mu),
\left\lfloor D(n,a-1,\mu)/2\right\rfloor+1\right\},
\tag{8}
\]

where the second term is omitted if the preceding stage is zero. It uses
full preceding nc rank and the strict scalar/nc factor-two theorem.
Consequently the actual gate obeys gamma<=B-L+r.

## 4. The new nonfree cubic-syzygy padding certificate

Let E=F^5, and let K_3 be the kernel of

\[
\sum_i(e_i\wedge -)\otimes(z_i\wedge -):
\Lambda^2 E\otimes\Lambda^3F^5
\longrightarrow\Lambda^3 E\otimes\Lambda^4F^5.
\]

Its dimension is 50. Substitution z_i -> phi_i defines a universal map

\[
K_3\otimes M_{a-3}\longrightarrow\Lambda^2 E\otimes M_a
\tag{9}
\]

whose image is always in the padding kernel. Therefore the rank of (9)
at **any** specialization is a lower bound on the generic padding kernel.
This is why a diagonal specialization gives an upper bound on generic
padding rank; the direction would be wrong for the padding matrix itself.

The independent rational audit in canonical_projection_audit.py constructs
K_3, projects to k active generators, and then multiplies by those
generators. It obtains all restricted kernels in degrees at least three:

| Active generators k | Degree-three generated kernel polynomial |
|---|---|
| 0,1,2 | 0 |
| 3 | 10 t^3 |
| 4 | 30 t^3 + 10 t^4 |
| 5 | 50 t^3 + 40 t^4 + 10 t^5 |

Every rational elimination pivot has numerator and denominator supported
only at prime 2. Thus these generation ranks hold in every odd
characteristic. This is a characteristic-transfer certificate, not a rank
sample at a small prime. The family already requires the stronger ell>nQ.

For m>5 append the passive exterior factor (1+t)^(m-5). Calling the above
polynomials K_k(t), the resulting padding-kernel lower bound is

\[
\mathcal K=
\sum_{\ell=0}^n\binom n\ell\sum_d h_\mu(\ell,d)
[t^{a-d}]\,K_{\min(n-\ell,5)}(t)(1+t)^{\max(n-\ell-5,0)}.
\tag{10}
\]

Hence tau<=10B-mathcal K. The old free-module product certificate discards
the m=3 and m=4 summands. Equation (10) retains them, so it explicitly
crosses one of the fourth pass's method barriers. It does not by itself
give a useful practical padding ratio.

## 5. Practical-size exhaustive checks within the stated families

The middle column has height (n-1)/2. Its fundamental GL_n highest weight
is a summand of the highest weight of M_a. Monotonicity of each Weyl
dimension factor in the nonnegative Dynkin coordinates gives

\[
B\ge\binom n{(n-1)/2}.
\]

Thus B<=2^64 forces n<=67 and a+b<=33. This supplies a finite search bound
without assuming monotonicity in the shape parameters.

The scripts check all Q=3 parameters a,b>=0 under the cap (145 cases), and
all self-complementary Q=5,7 shapes with a>=3 under the cap (105 cases).
For a<3 the cubic source vanishes and this padding upper bound remains 10B;
even an ideal gate estimate cannot certify a ratio above one with it.
No exhaustive claim for Q>=9 is made.

For positive gate deficit, the reported certified necessary ratio is
4(B-gamma_upper)/(tau_upper-6B). It is based on valid rank upper bounds,
not on replacing them by experimental lower ranks.

| Shape family | Best new certified necessary ratio | Parameters |
|---|---:|---|
| Q=3 nonrectangular | 0.48124345897225546 | a=11, mu=(2,1,0), n=25, B=3837663784553040000 |
| Q=3 including rectangle | 0.48351002081121647 | a=12, mu=0, n=25, B=738012266260200000 |
| Q=5,7 nonrectangular | 0.23693187699037088 | Q=5, a=7, mu=(2,1,1,1,0), n=17 |
| Q=5,7 including rectangle | 0.24173218888431047 | Q=5, a=8, mu=0, n=17 |

The old free-product-only bounds at the first two entries were about
0.471894 and 0.474576. The nonfree improvement is real but small here.

The code uses exact integers and rational arithmetic, finishes in about a
second on the current machine, and constructs no large tester matrix.
The complete case records are isotypic_sector_scan.json and
higher_isotypic_scan.json. canonical_projection_audit.json records the
small exact matrix audit and its characteristic scope.

## Sources and remaining opening

The exterior Cauchy/skew Howe decomposition is reviewed in Section 2.2 of
Nazarov, Postnova, and Scrimshaw, *Skew Howe duality and limit shapes of
Young diagrams* ([author-hosted PDF](https://www.omu.ac.jp/orp/ocami/assets/21_10.pdf)).
The PDF is saved as
literature/nazarov_postnova_scrimshaw_skew_howe_limit_shapes.pdf.
The large-characteristic semisimplicity reduction is the same degree-bounded
Schur-Weyl argument used in the already audited rectangular sector.

The a=0,b=1,Q=3 check is Ottaviani, *An invariant regarding Waring's problem
for cubic polynomials*, Sections 2 and 3
([author-hosted PDF](https://people.dimai.unifi.it/ottaviani/pubblic/inv15.pdf));
saved as literature/ottaviani_aronhold_waring_invariant.pdf.

What remains open is the actual generic padding kernel away from this
simultaneously diagonal specialization. Nonrectangular sectors provide
genuine additional representation parameters and retain short universal
syzygies. Improving their certificate now requires a richer specialization
or control of additional syzygy images, rather than the missing nc-rank or
curve-span argument.
