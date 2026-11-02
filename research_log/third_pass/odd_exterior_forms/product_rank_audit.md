# Independent audit of the odd exterior-form counterfamily

2 November 2026. The quantitative-interface agent independently checked the
new construction, including the product-rank argument and simultaneous
free submodules. No substantive gap was found. The stronger actual-gate
estimate gives the thresholds12/7 at q=3 and15/7 at q=5, approaching16/7.

The curve/field audit in `../odd_form_curve_and_field_audit.md` independently
covers the same construction. This note isolates the two potentially
fragile steps and supplies exact finite formulas without building the
ambient matrices.

## 1. Independent-group scalarization is valid

Let A_i(x_i):V_(i-1)->V_i, i=1,...,k, be linear matrix spaces with
independent coefficient groups. Write n_i=dim V_i and psi_i=psi(A_i).
Let h be the maximum scalar rank of A_k(x_k)...A_1(x_1). Then

    h >= [sum_i psi_i-sum_(i=1)^(k-1) n_i]/2^k.          (1)

A negative right-hand side is replaced by zero. To prove this, choose
finite blowups of the individual stages attaining their nc ranks and
put the k substitutions on separate tensor factors. After tensoring up
to a common product size D, every stage has rank D psi_i. Ordinary
Sylvester gives product rank at least D times the numerator in(1).

Now hold every group except x_i fixed. Since its substitution tensor
factor commutes with all other groups, the product is an ordinary
blowup of a linear matrix space in x_i. The inequality psi<=2rho says
that some scalar specialization of x_i retains at least the old rank
divided by2d_i, where d_i was that group's blowup size. Repeat for every
group. The final scalar product has rank at least the original product
rank divided by2^kD, proving(1).

This is not a use of scalar Sylvester on nc ranks without independent
variables. Separate tensor factors, and the resulting linearity in each
group during scalarization, are essential. They are available for the
five independently selected coefficient forms.

For wedge multiplication by q-forms, each rectangular stage has full
possible nc rank. Source and target exterior powers are irreducible;
the canonical maximal-shrinkage subspace argument proves full column
rank when the target is larger, and transposition proves the other case.

## 2. The free submodules really coexist

Let A be the exterior algebra on five generators, acting on M=Lambda V
by the five odd q-forms. The socle of a free A-module is its top exterior
monomial times its generator space. Every nonzero submodule of a finite
free A-module meets this socle: apply a maximal nonzero power of the
nilpotent augmentation ideal.

For j=3,4,5, let h_j be the rank of the product of the five forms from
degree a-jq. Choose homogeneous preimages of a basis for each product
image and form the map from the direct sum of the corresponding free
A-modules into M. It is injective on its socle. Within a degree this is
how the preimages were chosen; across the three groups the socle images
have distinct ordinary degrees a+2q,a+q,a. Therefore the entire module
map is injective.

In source degree a, the three kinds of free summand contribute internal
A-degrees3,4,5. Their K_{2;5} domain and target dimensions are

    100 -> 50,    50 -> 10,    10 -> 0.

Thus they contribute at least50,40,10 kernel dimensions. Exact ranks of
these internal maps are unnecessary. Since the free modules form an
injective direct sum, the corresponding kernel subspaces are independent,
and

    tau <= 10B-50h_3-40h_4-10h_5.                      (2)

The bases may depend on the generic five-tuple. This is legitimate for
bounding the generic rank: all three product-rank lower bounds hold on
a simultaneous nonempty open set, and the construction is performed at
one such generic tuple. No moving-kernel specialization is used.

## 3. Exact finite Sylvester numerators

Let n=2a+q, B=binom(n,a), a>=5q, and C_k=binom(n,a-kq).
The five stage dimensions form a unimodal binomial sequence. Evaluating
its consecutive minima in(1) gives exactly

    L_3=C_3+C_1-B,
    L_4=C_4,
    L_5=C_5.

Consequently h_j>=ceil(max(L_j,0)/32), and(2) gives a completely explicit
finite upper bound. The actual curve rank is r=binom(2a,a), while

    rho <= B-C_1/2,
    gamma <= rho+r <= B-C_1/2+r.                       (3)

The strict scalar/nc inequality improves the half-integer rounding as
recorded in the parent's script; rounding is irrelevant to the limit.

For fixed odd q and a tending to infinity, C_k/B tends to1 and r/B to2^-q.
Equations(2)--(3) therefore give

    limsup tau/B <=55/8,
    limsup gamma/B <=1/2+2^-q.

For every fixed c below16/7-2^(5-q)/7, the leading joint expression
4gamma+c tau-(4+6c)B is negative for all sufficiently large a.

As an independent arithmetic check, using only short rational products
for C_k/B, the unrounded bounds give:

    q=3,a=5000:  gamma/B<=0.62687104327,
                 tau/B<=6.97459100840,  necessary c>=1.53142786468;
    q=5,a=5000:  gamma/B<=0.53626900116,
                 tau/B<=7.14386857782,  necessary c>=1.62162335020;
    q=5,a=20000: gamma/B<=0.53250997117,
                 tau/B<=6.94451802212,  necessary c>=1.97980353105.

The independently written parent script `finite_bounds.py` implements the
slightly sharper integer versions and records many more finite witnesses.

## 4. Optional explicit product witnesses

There is also a concrete route that avoids the nc scalarization step,
though its asymptotic coefficient estimate is not needed for the theorem.
Partition V into five groups, each containing m disjoint q-dimensional
blocks, and take phi_i to be the sum of the volume forms in group i.
For one group, the complex with differential wedge phi_i has homology
polynomial

    H_m(z)=((1+z)^q-1-z^q)^m.

Its free-generator rank polynomial is exactly

    F_m(z)=[(1+z)^(mq)-H_m(z)]/(1+z^q).

The quotient is a polynomial with nonnegative integer coefficients,
because it counts the two-term free summands of that complex. The product
of the five forms has rank from degree d equal to[z^d]F_m(z)^5.
These are explicit finite combinatorial witnesses. A separate central
coefficient estimate would recover the B/32 asymptotic; no such estimate
is assumed anywhere in the audited proof above.

## 5. Characteristic and nc-rank inputs checked against primary sources

The nc-rank/shrinkage characterization is the constant zero-block
characterization in Fortin--Reutenauer, *Commutative/noncommutative rank
of linear matrices and subspaces of matrices of low rank*, Section2,
Theorem1. That paper takes an arbitrary commutative base field; passing
to an algebraic closure supplies the infinite field needed for generic
scalar ranks. Its Corollary2 gives the factor-two comparison.

Finite blowup attainment and the strict comparison used for rounding are
recorded in Derksen--Makam, *On non-commutative rank and tensor rank*,
Lemma1.8 and Proposition1.11. The ambient setup there fixes an infinite
field, with no characteristic-zero assumption for these results.
The PDFs are already saved as

    literature/fortin_reutenauer_ncrank.pdf
    literature/derksen_makam_noncommutative_rank_tensor_rank_1606.06701.pdf.

The actual wedge spaces need no semisimple decomposition theorem.
Over an algebraic closure, an invariant subspace of an exterior power
is a sum of its distinct torus weight spaces; permutation matrices
connect every basis wedge. Hence those representations are irreducible
in every characteristic. Odd-form squares vanish also in characteristic
two by the monomial expansion. The exterior algebra remains local with
one-dimensional socle, and the kernel counts use only dimensions.
Thus the all-characteristic algebraic-generic scope of the parent's
`theorem.md` is justified. The distinction between generic algebraic
parameters and availability of rational specializations over one small
finite field should remain explicit.

The full main proof `theorem.md` was re-read after completion; its stated
finite formulas, parameter scopes, generic-mark use, and iterated-limit
interpretation agree with this audit.
