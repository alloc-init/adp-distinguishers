# Seven primitive directions close the mixed-family padding frontier

2 November 2026. This supplies a new curve-independent padding lower
bound for the d=6 primitive vector factor. It closes the 22 cases left
by the base mixed-family screen. Together with the gate bounds and their
scope in the main family note, all 1,337 capped cases have sufficient
ratio at most `126511/104600=1.209474187380497...`.

No large tester is assembled. The largest local weight block has size
118, and the complete certificate takes substantially less than a second
with the retained standard-library sparse rank routines.

## 1. The primitive factor and a limitation of six directions

Let `V` have dimension 46, let omega be symplectic, and write

```
A = Λ(V)/(omega),
T(v): A_20 -> A_21,
B = dim A_20 = dim A_21 = 2789279908316,
q = tau(T) = 20313575060660.
```

The exact q is independently established by the main branch's active-six
calculation. Let `B_3` be the commutative square-zero Boolean algebra on
three sites, with raising operators eta_i. Define `X3(T)` as the generic
rank of

```
sum_(i=0)^2 sum_(c=0)^4 (f_c wedge) ⊗ T(v_(i,c)) ⊗ eta_i
```

from `Λ²F^5 ⊗ A_20 ⊗ B_3^1` to
`Λ³F^5 ⊗ A_21 ⊗ B_3^2`.

There is a genuine obstruction to improving `X3>=3q` with only six
primitive directions. A generic six-dimensional span is symplectic.
Split off this active symplectic space from a 40-dimensional spectator.
For a spectator primitive vector of degree j, its Lefschetz string
reduces the quotient to `Λ(F^6)/(omega_active^(21-j))`, shifted by j.
At total source degree 20 put `k=20-j`; the relation has degree `2k+2`,
above target degree `k+1`. Consequently there are no local relations.
Even granting maximal rank in every rectangular local block, the
three-site local rank profile cannot exceed

```
[30,180,450,450,180,30,0].
```

With `P(M,j)=max(0,binom(M,j)-binom(M,j-2))`, convolution gives exactly

```
sum_k P(40,20-k) [30,180,450,450,180,30,0]_k
   = 60940725181980 = 3q.
```

This is a dimension upper bound, not an upper inference from sampled
ranks. It applies to arbitrary coefficient choices whose span has at
most six directions: the parameter space of such choices is irreducible,
its generic six-dimensional span is symplectic, and specialization cannot
increase rank. In particular, varying three-site coefficients along five
shared primitive vectors cannot supply the needed gain.

## 2. A sparse seven-direction witness

Take an active symplectic eight-dimensional space with basis e_0,...,e_7
and form

```
omega_active = e_0 e_6 + e_1 e_5 + e_2 e_4 + e_3 e_7.
```

Choose only seven primitive coefficient directions, by setting

```
v_(i,c)=e_(i+c),       0<=i<=2, 0<=c<=4.
```

First disregard the relation and work on the seven-dimensional span of
e_0,...,e_6. The local operator on exterior degree k is

```
sum_(i,c) (f_c wedge) ⊗ (e_(i+c) wedge) ⊗ eta_i.
```

The script `three_site_seven_directions.py` gives the certified rank
lower profile

```
R7=[30,210,630,1028,630,210,30,0].
```

The conserved integer weight of a basis vector is

```
sum_(c in padding subset)(c-2)
+ sum_(i in Boolean subset)(i-1)
+ sum_(j in exterior subset)(3-j).
```

Every nonzero matrix entry preserves this weight, which the script
checks explicitly. The largest block has size 118. Sparse elimination
modulo 1009 selects independent integer columns. For every block their
squared norm product is below `2^202`, so Hadamard's inequality gives
a nonzero integer minor of absolute value below `2^101`. Thus all
displayed lower ranks survive every prime greater than `2^250`.
No modular rank is used as an upper bound or claimed to be a generic
rank formula.

## 3. Passing through the actual symplectic quotient

Split `V=F^8+F^38` as symplectic spaces. A primitive spectator vector
of degree j has a Lefschetz string of length `20-j`, and the quotient
by `omega_active+omega_spectator` identifies its active module with

```
Λ(F^8)/(omega_active^(20-j)), shifted by j,
```

with multiplicity `P(38,j)`, for `0<=j<=19`. This is the same elementary
elimination of the spectator raising variable used in the main local
padding proof. All its coefficients are small integers in the stipulated
characteristic.

At primitive source degree 20, again put `k=20-j`. Now the relation is
`omega_active^k`, of degree 2k. For k>=2 it lies above target degree k+1,
so the local map is ordinary exterior multiplication. The unused e_7
then convolves R7 with `1+z`. The sole exceptional degree is k=1, where
the target is `Λ²(F^8)/(omega_active)`. The script directly computes
the induced quotient rank by adjoining relation columns and subtracting
their exact rank. This local rank is 240; exact rational elimination
uses pivot numerators and denominators at most two.

The resulting active-eight profile on all used degrees is therefore

```
[30,240,840,1658,1658,840,240,30,0].
```

Its grade-zero entry is only a convenient ordinary-profile placeholder:
j=20 is outside the spectator range, so that entry is not used in the
primitive convolution. We obtain

```
X3(T) >= sum_(k=1)^8 P(38,20-k) R8(k)
       = 64253400657180,
Delta = X3_lower-3q = 3312675475200 > 0.
```

Thus the gain per primitive dimension is about 1.187645408. The larger
rank is obtained on the original maximal-rank symplectic quotient;
no nonflat degeneration leaving seven free directions is used.

## 4. The Catalan extension for an arbitrary outer matrix space

The sixth-pass Boolean spectator argument does not require the outer
space to be a central Koszul space. Let T be any fixed matrix space,
let q be its generic five-color padding rank, and suppose X3 is a proved
three-site padding lower bound. On k=2h+1 Boolean sites, retain three
coefficient blocks and give the other sites a common fourth block.
The spectator Boolean algebra has `Cat_(h-1)` one-dimensional middle
strings. They contribute `Cat_(h-1) X3`. On the complementary invariant
summand, further identify all four coefficient blocks. The central
Boolean raising map is invertible there, so this specialization gives

```
[binom(k,h)-3 Cat_(h-1)] q.
```

The two lower-rank conditions are nonempty open conditions on the same
four-block coefficient parameter space. Their intersection is nonempty.
Hence the total lower bound is

```
binom(k,h) q + Cat_(h-1)(X3-3q).
```

No twenty-vector transitivity or independence assertion is needed here.
The explicit seven-direction first-three-block witness is one valid
specialization; the all-equal optimal q witness is another. The product
of the necessary minors has degree below the field size under the matrix
cap, so the simultaneous open intersection also has a field-valued point.

## 5. Application to the complementary paired factors

For paired Koszul factors on dimension n and degree a, write

```
L = binom(n,a)binom(n,a+1),
W(n,a) = sum_(ell=0)^(a-1)
  binom(n,2a+1-2ell)binom(n-2a-1+2ell,ell)Cat_(a-ell-1).
```

The existing occupancy decomposition has this total primitive
multiplicity. For the d=6 primitive factor the new curve-independent
padding lower bound is

```
tau(T tensor paired) >= q L + 3312675475200 W(n,a).
```

Distinct occupancy blocks may use different specializations to prove
their rank opens; the shared-variable product-of-minors argument permits
adding these lower bounds. All coefficients are allowed in the full
mixed coefficient space.

The supplemental exact-arithmetic screen in `three_site_gain.py` retains
the main screen's gate bounds and strengthens only padding. It closes
all 22 previously unresolved d=6 cases. Their worst sufficient ratio is

```
538379952/466980125 = 1.1528969289645892...
```

at paired parameters `(n,a)=(25,2)`. Over all 1,337 parameter triples,
the largest sufficient ratio is the unchanged d=5 case `(n,a)=(30,1)`:

```
126511/104600 = 1.209474187380497... < 1.24437.
```

The padding improvement is independent of the marked curve. The scope
of the resulting exclusion is exactly the scope of the gate bounds in
the main proof; this supplement does not infer an all-curve claim solely
from checking the displayed pure curve.

## Reproduction

```
python3 research_log/seventh_pass/primitive_paired/three_site_seven_directions.py
python3 research_log/seventh_pass/primitive_paired/three_site_seven_directions.py --grade 1 --quotient-eight --rational
python3 research_log/seventh_pass/primitive_paired/three_site_gain.py
```

The ordinary profile and quotient certificate are retained in
`three_site_seven_seed0.json` and `three_site_seven_seed0_quotient.json`.
The gain, six-direction obstruction, and finite result are recorded in
`three_site_gain.json`. The main scanner can import `d6_certificate()`
and `paired_multiplicity()` without executing the supplemental scan.
