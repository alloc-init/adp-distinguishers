# Exact quadratic envelope for self-dual GL5 middle-cell spaces

Work over C. Let integers p >= a >= 0, and set

    lambda = (2p+1, p+a+1, p, p-a, 0),
    nu     = (2p+1, p+a+1, p+1, p-a, 0).

Let T be the coefficient space of the nonzero Pieri map
V tensor S_lambda V -> S_nu V, where dim V=5. Put

    B = psi(T), rho = rho(T), epsilon = 1-rho/B,
    tau = rho(K_{2;5} tensor T).

All ranks refer to the actual matrix space, not a character upper bound.
This parametrizes every self-dual GL5 middle-cell pair , after a determinant twist. The duality is
nu_i = 2p+1-lambda_(6-i), so both dimensions equal B.

## Result

Write x=p+5/2, y=a+3/2, U=x^2-1/4, W=y^2-1/4. Then

    B = xy (U-W)^2 U W / 72,
    epsilon = (x^2+xy+y^2-1/4) / (2xy(x+y)),
    tau/B - 6 = 4(U+W+4)/(UW).                         (1)

Consequently every finite member satisfies

    tau/B - 6 > (128/9) epsilon^2.                    (2)

The constant 128/9 is sharp as an infimum: take a=p and let p tend to
infinity. More precisely, if a/p -> t in (0,1), then

    p epsilon -> c(t) = (1+t+t^2)/(2t(1+t)),
    (tau/B-6)/epsilon^2 ->
      A(t) = 16(1+t^2)(1+t)^2/(1+t+t^2)^2.             (3)

The plateau a=p gives the same limiting formula at t=1. The exact identity

    A(t)-128/9 =
      16(1-t)^2(t^2+4t+1)/(9(1+t+t^2)^2)              (4)

shows that the plateau uniquely minimizes the fixed slope asymptotic.
Inequality (2) also covers arbitrary varying slopes and boundary regimes.

## Why the nc rank equals the representation dimension

Choose invariant Hermitian inner products for the compact unitary group
and an orthonormal basis T_1,...,T_5 of the coefficient representation.
Irreducibility and equivariance give

    sum T_i^* T_i = alpha I_source,
    sum T_i T_i^* = alpha I_target,

with the same positive alpha because source and target have equal
dimension. If every T_i maps a subspace S into R, Hilbert-Schmidt norms
imply alpha dim S <= alpha dim R. There is no shrunk subspace, hence full
nc rank. This standard argument is also recorded in the Pieri notes in
`../../young_and_stacked/`.

## Exact scalar corank

The standard one-cell Pieri branching rule says that the source summands
lost on evaluating at a nonzero coefficient vector are exactly

    mu = (mu_1, p, mu_3, mu_4),
    p+a+1 <= mu_1 <= 2p+1,
    p-a <= mu_3 <= p,
    0 <= mu_4 <= p-a.

Every such summand appears with multiplicity one. Thus Delta=B-rho is the
sum of their GL4 dimensions. This is the scalar-rank rule used in
`../../young_and_stacked/pieri_scan.py` and the preceding GL5 plateau note.
Here is an exact evaluation of that sum.

Put u=p+2 and v=a+1. Subtract p+2 from the shifted GL4 Weyl coordinates
(mu_1+3, p+2, mu_3+1, mu_4). They become (h,0,-s,-j), where

    h,j range independently from v+1 to u,
    s ranges from 1 to v.

The Weyl numerator is

    h j s (h+j)(h+s)(j-s).

Expand (h+s)(j-s)=hj+s(j-h)-s^2. The term with j-h cancels on summing
symmetrically over h,j. If M_k=sum_(h=v+1)^u h^k and
S_k=sum_(s=1)^v s^k, then

    Delta = (M_2/6)(S_1 M_3-S_3 M_1).

Since U=u(u+1) and W=v(v+1), the familiar power sums give

    S_1 M_3-S_3 M_1 = UW(U-W)/8,
    M_2 = [U(2u+1)-W(2v+1)]/6.

Therefore

    Delta = UW(U-W)[U(2u+1)-W(2v+1)]/288.

The GL5 Weyl formula gives

    B = (2u+1)(2v+1)(U-W)^2 UW/288.

Dividing, and putting x=u+1/2, y=v+1/2, proves the epsilon formula in (1).
This evaluation avoids asymptotic or numerical rank assumptions.

## Exact K_{2;5} response

Wu's one-cell image theorem, as applied in the preceding GL5 notes,
identifies the image with the direct sum of S_pi V, where pi is obtained
from nu by adding a vertical two-strip avoiding its middle row. Thus tau
is the sum of the dimensions of those actual image summands.

There is a short evaluation by the usual exterior Pieri rule. Let d(z)
be the Weyl dimension with the four outer rows fixed and middle row z.
The total two-strip sum has dimension 10 d(p+1)=10B. The excluded summands
are those adding the middle row and one other row. Their total is

    5 d(p+2)-d(p+3).

For a=1 the last middle addition is invalid by one box and its formal Weyl
dimension d(p+3) is zero, so this identity remains valid. Outer-row
collisions in any strip likewise contribute zero. If a=0, the only possible
excluded strip must add both row 2 and row 3. In that case d(p+2)=0 and
Weyl straightening swaps the adjacent shifted coordinates in d(p+3),
giving minus its formal dimension (zero if p=0, when this strip is also
invalid). Hence the same
formula remains valid. Duality gives

    d(p+2)=d(p-1), d(p+3)=d(p-2).

Only the four middle-to-outer Weyl factors change, so

    d(p-1)/B = (1-2/U)(1-2/W),
    d(p-2)/B = (1-6/U)(1-6/W).

Hence

    tau/B = 10-5(1-2/U)(1-2/W)+(1-6/U)(1-6/W),

which simplifies to (1). In particular its leading surplus is
4(1+t^(-2))/p^2, as expected.

## Optimization and all boundary regimes

From (1), the exact quadratic ratio is

    16 x^2 y^2 (x+y)^2 (x^2+y^2+7/2)
      / [(x^2-1/4)(y^2-1/4)(x^2+xy+y^2-1/4)^2].

Each of the three corrections to its homogeneous part is strictly
positive. Therefore it is strictly larger than

    16 (x^2+y^2)(x+y)^2/(x^2+xy+y^2)^2 = A(y/x).

Here 0<y/x<1, and (4) proves (2). This is stronger than optimizing fixed
positive slopes: no choice of the integer sequence a=a(p) can produce a
smaller limiting quadratic coefficient.

For a=p, putting q=p+2 yields the previous plateau formulas

    epsilon = 3q/(4q^2-1),
    tau/B-6 = 8(q^2+2)/(q^2(q^2-1)),

and their quadratic ratio tends to 128/9.

## Independent integral check

For a/p -> t in (0,1), the leading GL4 branching sum is p^9 I(t)/12,
where

    I(t) = integral_(1+t)^2 integral_(1-t)^1 integral_0^(1-t)
      (h-1)(h-s)(h-j)(1-s)(1-j)(s-j) dj ds dh.

It is the determinant of the four rows of moments of powers (3,2,1,0),
respectively over [1+t,2], the point 1, [1-t,1], and [0,1-t]. Exact rational
polynomial arithmetic gives

    I(t)=t^2(1-t)^2(1+t)(1+t+t^2)/12.

The GL5 leading dimension is p^10 t^3(1-t^2)^2/72, recovering (3).
The moment calculation applies in the open interval; the exact formula
above handles coincident slopes without exchanging singular limits.

## Checks, scope, and sources

`check.py` uses only the Python standard library. It verifies the moment
polynomial exactly, compares the scalar determinant with 104 direct
branching sums, and checks 1326 finite formulas against Wu's dimension sum.
It records exact-arithmetic evaluations at six ratios through p=10000 in
`results.json`. The initial calibrated run took 0.026 seconds; the expanded run took
about 0.10 seconds.

The proof uses characteristic-zero representation theory. For each fixed
shape, rational models preserve these ranks outside finitely many primes;
no uniform characteristic threshold over all growing shapes is asserted.
The result is restricted to self-dual GL5 middle-cell spaces, not arbitrary
Pieri shapes or arbitrary coefficient spaces.

Primary representation-theoretic inputs are those already catalogued in
`../../young_and_stacked/gl5_plateau_family.md` and
`../../young_and_stacked/higher_plateau_asymptotic.md`; this deduction
required no new literature download.

## Optional stronger finite envelope

The exact formulas also give the uniform strict inequality

    tau/B-6 > (128/9) epsilon^2 / (1-(17/9)epsilon^2).       (5)

The denominator is positive. Indeed, for fixed y the expression

    epsilon=1/(2y)+(y^2-1/4)/(2yx(x+y))

decreases with x. Since x>=y+1 and y>=3/2, the plateau formula bounds
it by 2/5.

Here is an exact polynomial certificate for (5). Put h=p-a>=0,
x=a+h+5/2, y=a+3/2 and

    E=(x^2+xy+y^2-1/4)^2, D=4x^2y^2(x+y)^2,
    S=4(U+W+4), Q=UW.

The required numerator is P=9S(D-(17/9)E)-128QE. Its expansion
P=sum_(i=0)^6 a^i P_i(h) has the following coefficient lists in increasing
powers of h:

    P_0: 50112, 67248, 29832, 5064, 240
    P_1: 205632, 254880, 118740, 31320, 6276, 864, 48
    P_2: 312912, 330420, 137344, 35640, 6748, 672, 16
    P_3: 236736, 198864, 68648, 16240, 2464, 128
    P_4: 95832, 58260, 16036, 3376, 304
    P_5: 19872, 7272, 1728, 288
    P_6: 1656, 192, 96.

All coefficients are positive, proving the claim. `nonlinear_probe.py`
reproduces the expansion by exact rational polynomial operations, and
`nonlinear_certificate.json` records it. The number 17/9 is optimal
within envelopes of this precise form: along a=0, p->infinity, epsilon
tends to 1/3 and tau/B-6 tends to 2, forcing beta<=17/9 in an envelope
with denominator 1-beta epsilon^2 and numerator constant 128/9.
