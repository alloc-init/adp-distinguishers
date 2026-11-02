# Other families under a 30,000-coefficient cap

2 November 2026. Exact finite arithmetic, with a new primitive padding
lower bound. The cap in this note is **coefficient-space dimension**
`m<=30000`; the matrix presentation must separately have size at most
`2^64`. This does not identify coefficient dimension with polynomial
degree. Results concern the full indicated coefficient spaces, retaining
zero padding if a square matrix is required. Restricting a larger family
to a coefficient subspace is a different question.

The substantial new exclusion is for primitive symplectic vector stacks:
all admissible stacks with `s>=2` and source degree `a>=3`, and all
admissible stacks with `s>=2` and `N>=5s`, satisfy the local inequality throughout
`1.244<=c<=1.245`. The exclusion holds for every spanning curve of the
full matrix space. Only 5,403 low-degree parameter tuples remain outside
these certificates. The earlier nonrectangular cubic isotypic example and
every unresolved small odd derivative-Hankel example survive both the
coefficient cap and a degree cap of 29,999.

The reproducible script is [coefficient_cap_scan.py](coefficient_cap_scan.py).
Its [JSON output](coefficient_cap_scan.json) contains all retained old-grid
rows, the complete unexcluded primitive parameters in 194 row-count intervals, and
the exact rational certificates. It uses only Python's standard library
and existing audited formulae. Calibration through `N=200` took 0.40 s
for 647,625 parameter checks; the final full calculation took about four
seconds. No matrix rank sampling was used.

## 1. Primitive symplectic vector stacks

Put `V=F^N`, with `N` even, and `A=Lambda(V)/(omega)` for a nondegenerate
alternating form. Write

    P(N,j)=binom(N,j)-binom(N,j-2).

The coefficient space `V tensor (F^s)*` acts from `(A_a)^s` to `A_(a+1)`,
where `1<=a<N/2`, `s>=2`. The coefficient map is injective: it is nonzero
on the irreducible `Sp_N x GL_s` coefficient representation. Thus

    m=sN,
    source=sP(N,a), target=P(N,a+1), b=min(source,target).

The old exact scalar rank and pure-mark gate formula are

    rho=target-max(0,P(N-s,a+1)),
    r=P(N-1,a), gamma_pure=rho+r.                    (1)

For `s>=N` the scalar cokernel is zero; the binomial convention in the
script implements this case directly. The underlying proofs are in the
[primitive-vector note](../../fifth_pass/new_group_families/primitive_vector_result.md).

### A shorter explicit spanning curve

Every vector of a symplectic vector space is isotropic. Therefore take

    v(t)=(1,t,...,t^(N-1)),
    z(t)=(1,t^N,...,t^((s-1)N)),
    P(t)=multiplication by v(t) tensor z(t).

Its `sN` coefficient vectors are the distinct standard tensor basis
vectors, in degrees `0,...,sN-1`. It spans the full coefficient space,
has the actual pure-mark rank `r`, and has degree exactly `sN-1`.
Consequently every coefficient-admissible vector stack has a spanning
curve of degree at most 29,999. The much larger old Cayley interpolation
bound is unnecessary for `q=1`.

### The gate lower bound holds for every mark

Let a nonzero mark have coefficient tuple `(v_1,...,v_s)`. Reorder rows
so that `v_1!=0`, then apply the one-parameter source-row scaling
`diag(1,t,...,t)`. For `t!=0` the mark is equivalent under `GL_s` to the
original mark; at `t=0` it is `(v_1,0,...,0)`. The coefficient matrix
space is invariant under this action. Generic gate rank cannot increase
under specialization: equivalently, the condition that every generic
mask minor above a given size vanishes is closed in the mark. Finally,
`Sp_N` is transitive on nonzero vectors. Hence every nonzero mark obeys

    gamma(mark)>=gamma_pure=rho+r.                  (2)

The exclusion below thus applies to every spanning curve, not just the
displayed monomial pure-mark curve. The exact threshold examples below
continue to refer to that pure-mark curve.

### A padding lower bound without a Lefschetz hypothesis

For `N>=5s`, let `C` be the ordinary exterior padding cokernel. The proved
[cross-Casimir calculation](../../fifth_pass/new_group_families/row_casimir_exact.md)
gives its Hilbert series

    H_C(z)=kappa_s(z)(1+z)^(N-5s).

Right-exact base change from `Lambda(V)` to `A` identifies the primitive
padding cokernel with `C/omega C`. It follows immediately that

    tau >= 10P(N,a+1)-[z^(a+1)]H_C(z).              (3)

This is a **lower** bound: a quotient has dimension at most that of the
original cokernel. It uses no injectivity of multiplication by `omega`.
The old upper bound instead subtracts the difference of two coefficients
of `H_C`; it cannot by itself exclude a candidate.

When `2a<=N-5s`, the old proof establishes injectivity, and the exact rank is

    tau=10P(N,a+1)-[z^(a+1)](1-z^2)H_C(z).          (4)

For arbitrary `s`, specializing all but `u` row blocks to zero gives
`tau_s>=tau_u`. We use (3) with `u=min(s,floor(N/5))` and (4) with
`t=min(s,floor((N-2a)/5))`, omitting a bound when its row count is zero.
There is also the independent specialization

    tau_s>=6rho_s,                                  (5)

obtained by making the five padding coefficient directions proportional
to a common generic row map; an ordinary nonzero `K_(2;5)` has rank six.
All lower bounds are absolute ranks in the original target. They are
compared to the **full** `b_s`, not the smaller subrow value `b_u`.

Finally the supplied [hybrid-model derivation](../../../adp_curve_rank_progress_2026-10-31/source_context/hybrid_model_writeup.txt)
proves the universal lower bound

    tau>=6b-(7/36)(b-rho)+(1/2)max(0,2b-3rho).       (5a)

The script rounds (5a) upward to an integer. The additional
[restricted-color proof](restricted_color_padding.md) computes actual
ordinary-exterior cokernels with two, three, and four independent
coefficient directions. It passes to the primitive quotient exactly as
in (3), and also obtains exact restricted ranks in the spectator region
`2a<=N-rs`. Specializing colors and row blocks gives further lower bounds
for the full five-color padding. This removes another 11,009 cases beyond
(3)--(5a); no maximal-rank assumption on generic linear quotients is used.

For each tuple the script takes the strongest available lower bound,
using (4) directly when valid for the full `s`. It verifies both endpoints of

    4(gamma_pure-b)+c(tau_lower-6b)>=0,
    c in [311/250,249/200]=[1.244,1.245].             (6)

Linearity in `c` proves the whole interval. This interval contains the
previous approximately 1.244374632 barrier without requiring its decimal
rounding to be treated as an exact constant.

### Exhaustive scope and results

Since `s>=2` and `sN<=30000`, every admissible even `N` is at most 15,000.
The matrix-size bound gives `a<=34`: already `P(72,36)>2^64`, and
primitive dimensions in that degree range increase with ambient
dimension. The scan covers every row count

    2<=s<=min(floor(30000/N),floor(2^64/P(N,a))),

every `1<=a<min(N/2,35)`, and every even `4<=N<=15000`, discarding
`P(N,a+1)>2^64`. There are 992,064 admissible tuples in total.

| Region | Admissible tuples | Certified by (6) | Remaining |
|---|---:|---:|---:|
| `2a<=N-5s` (exact padding) | 322,798 | 322,798 | 0 |
| `N>=5s`, outside exact padding | 7,033 | 7,033 | 0 |
| `N<5s` | 662,233 | 656,830 | 5,403 |
| Total | 992,064 | 986,661 | 5,403 |

Of the 172,896 tuples with an actual pure-mark gate deficit, 167,493 are
excluded by (6); 5,403 remain. Every admissible tuple with
`gamma_pure>=b` is now excluded as well.

All remaining tuples have `a<=2`. Their parameter envelopes are:

| `a` | Remaining tuples | Ambient `N` range | Row-count `s` range |
|---|---:|---:|---:|
| 1 | 5,300 | 14--270, even | 6--161 |
| 2 | 103 | 128--302, even | 42--100 |

These are envelopes, not Cartesian products. The exact parameters are in
the JSON field
`primitive_vectors.unexcluded_parameter_intervals_N_a_smin_smax`; each
entry `[N,a,s_min,s_max]` includes every integer row count in that range.
The smallest remaining example is `(N,a,s)=(14,1,6)`: it has 84
coefficients, a degree-83 curve, `(source,target,b)=(84,90,84)`,
`rho=63`, `r=13`, and `gamma_pure=76`. Its current padding lower bound is
522. Its survival means the bound is insufficient; it is not evidence
that the actual padding rank gives a breach.

The maximum **exact** pure-curve local threshold among the coefficient-
admissible exact-padding gate-deficit cases is

    2400836029233484/2725178442073711 = 0.8809830549688995,
    N=512, a=8, s=56, m=28672, curve degree=28671,
    source=6206756426847115776,
    target=b=6206360764424291328,
    gamma=4146443451341962056,
    tau=46590976999742724120.

The previous maximum `N=566,a=8,s=62` has 35,092 coefficients and fails
the new cap. The best retained **upper-response certificate** outside
the exact-padding region is 0.699988901569 at `N=384,a=4,s=76`, with
29,184 coefficients. The new lower bound (3) now excludes that example
at the old barrier; the smaller upper-response certificate was never an
exclusion by itself.

The scan and exclusion theorem above explicitly concern `s>=2` and
`a>=1`. They do not claim an exhaustive classification of subspaces or
other primitive odd degrees.

## 2. Higher primitive odd degree

For primitive `q`-forms, the coefficient dimension is

    m=sP(N,q),

because the coefficient representation is irreducible and the
multiplication map is nonzero. The old finite actual gate-deficit example
`N=22,a=q=3,s=44` has `m=44*1518=66792`; it is inadmissible under this
full-space coefficient cap.

For the specific first-syzygy construction with `a=q`, source at most
target, and odd `q>=3`, the rank certificates are

    scalar kernel >= binom(s+1,2),
    marked rank r=P(N-q,q),
    certified gate deficit >= binom(s+1,2)-r.

The cap allows exactly 133 tuples in this setup; all have a nonpositive
displayed gate-deficit certificate. The enumeration is finite because
`N>=4q`, `s>=2`, and `2P(N,q)<=30000`; only `q=3,5` are possible. Thus
this particular elementary construction cannot recover its old certified
gate deficit under the cap. This does **not** exclude all higher-
primitive families or possible additional generic syzygies.

## 3. Other saved finite grids

For these families we filter existing exact-bound grids; we do not
pretend the old grids were a classification of every representation.
The numbers in the last column are necessary-ratio certificates from
upper response bounds, **not** upper bounds on the true obstruction.

| Full coefficient family | Coefficient dimension | Retained / old grid | Best retained certificate |
|---|---|---:|---:|
| Central odd exterior forms | `binom(n,q)` | 29 / 174 | 0.326337983134 |
| Odd exterior row stacks | `s binom(n,q)` | 352 / 1,658 | 0.177031609906 |
| Two-row cubic-enhanced grid | `2 binom(n,q)` | 133 / 439 | 0.207131113689 |
| Cubic isotypic sectors | `binom(n+2,3)` | 142 / 145 | 0.483510020811 |
| Higher isotypic sectors | `binom(n+Q-1,Q)` | 71 / 105 | 0.241732188884 |

For central odd forms, the old best `q=3,a=32,n=67` had 47,905
coefficients and is removed. The new best is `q=3,a=27,n=57`, with
29,260 coefficients. The surviving degrees are `q=3` (25 cases) and
`q=5` (four cases). The available old literal curve has degree 185,192
at this best example, so it does not by itself establish feasibility
under a **degree** cap of 29,999. A long known curve is not a lower bound
on the shortest possible spanning curve.

For both row-stack grids, the new best is `n=42,a=17,q=3,s=2`, with
22,960 coefficients. Its old literal curve bound is 148,175, again
separate from coefficient admissibility. Zero padding preserves the
coefficient dimension; a generic compression may require a fresh
injectivity audit, and a separately chosen coefficient subspace may have
smaller dimension.

The old strongest genuinely nonrectangular cubic isotypic example
**survives unchanged**:

    Q=3, a=11, mu=(2,1,0), n=25,
    matrix size=3837663784553040000,
    m=binom(27,3)=2925,
    explicit interpolation curve degree=3*(m-1)=8772,
    retained certificate=0.48124345897225546.

Its rectangular counterpart also survives, with certificate
0.48351002081121647. The best nonrectangular `Q=5` example has
`a=7,mu=(2,1,1,1,0),n=17`, coefficient dimension 20,349, and certificate
0.23693187699037088. It survives the coefficient cap, but its current
interpolation curve bound `5*(20349-1)=101740` exceeds the degree cap.
No impossibility of a shorter curve is claimed.

## 4. Small odd derivative-Hankel factors

Let the derivative-Hankel factor have matrix size `L`; its coefficient
dimension is `2L-3` and its rank-two curve has degree `2L-4`. Tensoring
with a central Koszul factor gives

    m=(2p+1)(2L-3),
    explicit mixed-radix product-curve degree=m-1.

The remaining odd-size cases from the fifth pass have `3<=L<=83`.
The matrix-size cap forces `p<=33` (already `binom(69,34)>2^64`).
Consequently every one of these remaining cases has

    m<=67*163=10921, curve degree<=10920.

The actual simultaneous size cap is stricter, so these bounds are
conservative. The coefficient cap removes none of this fifth-pass small-odd frontier.
The prior exclusions of even sizes and odd sizes at least 85 are
unaffected. No additional rank assertion is inferred from the cap.
The [parallel sixth-pass derivative-Hankel analysis](../derivative_hankel/README.md)
may narrow this frontier by stronger padding bounds; the statement here
only concerns coefficient and degree feasibility.

## Limitations and next question

The coefficient cap makes the primitive vector investigation finite and
excludes its full `a>=3` range, but it does not eliminate the low source
degrees. A useful remaining target is the primitive vector padding rank
for `a=1,2` with `N<5s`. It is the quotient of the universal row-stack
cokernel by `5s-N` generic linear forms and then `omega`. The universal
Hilbert series alone does not determine the ranks of those linear-form
multiplication maps; treating a formal truncated quotient series as an
equality would insert an unproved maximal-rank assertion.

The same cap leaves the cubic isotypic and small odd derivative-Hankel
families intact. These surviving cases, and arbitrary low-dimensional
coefficient subspaces of larger full families, prevent a general
exclusion theorem from following from coefficient count alone.
