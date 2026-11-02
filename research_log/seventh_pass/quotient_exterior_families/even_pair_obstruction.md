# Primitive pairs need not be scalar-full: a generic symmetry obstruction

2 November 2026. The proposed shortcut through an invertible scalar
coefficient of two primitive factors fails for every pair of the same
ambient parity. In particular, it fails for every identical pair,
including the large d=4 factor. For the smallest identical pair the
generic scalar rank is exactly **169 out of 196**.

This is a generic-pairing result, not merely singularity of the canonical
diagonal pairing. No square-zero identity for an even product is used.
Mixed-parity pairs are outside this bounded investigation.

## 1. Small exact test

For d=2, the primitive vector map is

```
T(v): Λ²F^6/(omega) -> Λ³F^6/(omega wedge F^6),
dim source = dim target = 14.
```

The script `even_pair_probe.py` constructs integral quotient matrices by
eliminating the one degree-two and six degree-three relation columns.
It then forms `sum_(i,j) c_(i,j) T(e_i) tensor T(e_j)` exactly. The results
are:

| Pairing coefficients C | Exact scalar rank | Largest rational pivot numerator |
|---|---:|---:|
| identity | 112 | 1 |
| diag(1,1,2,2,3,3) | 169 | 16 |
| diag(1,2,3,4,5,6) | 169 | 158 |
| retained dense signed matrix | 169 | 792 |

The weighted-pair witness alone proves scalar rank at least 169 in every
prime characteristic greater than 16. All its rational elimination
denominators are products of earlier nonzero pivot numerators. The
generic upper bound below proves equality. The rank 112 of the identity
pairing is a special extra-symmetry defect, so it would have given the
wrong generic answer.

## 2. Generic symplectic pairing and its stabilizer

First let both defining spaces have the same even dimension 2s. Identify
their symplectic bivectors with the standard matrix J. A generic cross
coefficient C is invertible. The two alternating forms represented by J
and `C J^(-1) C^T` form a generic symplectic pencil. Equivalently,

```
S = (C J^(-1) C^T) J^(-1)
```

is self-adjoint for the symplectic form `J^(-1)`. Distinct eigenspaces are
symplectically orthogonal. The pencil determinant is a Pfaffian square;
on the nonempty generic locus its s distinct roots have nondegenerate
two-dimensional eigenspaces. Choosing symplectic bases there reduces the
pairing, over the algebraic closure, to a direct sum of nonzero weighted
two-dimensional pairings.

Its stabilizer therefore contains

```
H=SL2_1 times ... times SL2_s.
```

Each factor acts on the first two-dimensional summand and contragrediently
on its paired second summand. The standard SL2 module is self-dual, so
both modules have the same H-character. The coefficient and hence the
scalar multiplication map are H-invariant. This normal form applies to
a dense open set of cross coefficients, not only to the identity matrix.

For unequal even dimensions `2s<2t`, a generic cross coefficient embeds
the smaller defining space as a symplectic subspace of the larger one.
The same pencil reduction acts on the paired part and leaves the
symplectic complement. The stabilizer contains

```
(SL2)^s times Sp_(2t-2s).
```

All these assertions follow from the displayed alternating pencil. Its
generic root condition is nonempty, for example by taking distinct
nonzero weights on the two-dimensional blocks. They hold in the intended
characteristic, and generic ranks may be computed over the algebraic
closure.

## 3. Exact character obstruction for the smallest pair

Write U_i for the standard representation of the i-th SL2, and let P_j
be the symplectic primitive exterior module. For dimension six,

```
P_2 = 2·1 + U_1 U_2 + U_1 U_3 + U_2 U_3,
P_3 = U_1 + U_2 + U_3 + U_1 U_2 U_3.
```

Using `U_i tensor U_i = 1 + Sym²(U_i)`, their tensor squares have these
multiplicities. In the table, the specified pattern is repeated over
all distinct choices of indices.

| H-type | Source P2 tensor P2 | Target P3 tensor P3 |
|---|---:|---:|
| trivial | 7 | 4 |
| U_i U_j, i<j | 6 | 4 |
| Sym²(U_i) | 2 | 2 |
| Sym²(U_i) Sym²(U_j), i<j | 1 | 1 |
| Sym²(U_i) U_j U_k, distinct i,j,k | 2 | 2 |
| Sym²(U_1) Sym²(U_2) Sym²(U_3) | 0 | 1 |

The source excess has dimension `3+3·2·4=27`; the missing target type
also has dimension `3^3=27`. Every H-equivariant map therefore has rank
at most `196-27=169`. The exact weighted-pair witness attains that rank.
Since the pencil normal form covers the generic locus, this proves the
generic scalar rank and rules out an invertible scalar coefficient
anywhere in this full pair space.

## 4. All identical factors and unequal even pairs

Let a balanced factor have ambient dimension `2s`, primitive source
degree a, and target degree a+1. Here `a+1<=s`. Under `(SL2)^s`, the
target contains, for every subset Q of size a+1, the module

```
U_Q = tensor_(i in Q) U_i.
```

It consists of monomials with one selected vector in each of those
pairs. They survive the primitive quotient: the quadratic relation
adds a full pair and cannot produce an all-single-occupancy monomial.
The source degree a has no H-weight whose total highest-weight sum
exceeds a.

For an identical pair, the target tensor square therefore contains
`tensor_(i in Q) Sym²(U_i)`. The source cannot contain this type: a
highest weight two at each of a+1 sites requires both factors to have
one vector at every such site, exceeding each source degree a. The
distinct Q give a generic cokernel of dimension at least

```
binom(s,a+1) 3^(a+1) > 0.
```

For d=4, `s=11,a=9`, this gives a cokernel of dimension at least
`11·3^10=649539` in the square factor-pair space of size `326876²`.
It is a structural obstruction, independent of the feasibility of
constructing that large matrix.

For two different even-ambient balanced factors, write their parameters
as `(d1,2s,a)` and `(d2,2t,b)` with d1<d2. The target of the second
factor contains

```
U_Q tensor P_(b-a)(F^(2t-2s)).
```

The residual primitive module is nonzero because

```
2(t-s)=2(b-a)+(d2-d1),
```

so `0<=b-a<t-s`. Its tensor product with the first target again gives
a Sym² weight at each site of Q, absent from the source. The same
argument yields the positive generic cokernel lower bound

```
binom(s,a+1) 3^(a+1) dim P_(b-a)(F^(2t-2s)).
```

The primitive-product summand survives the total quadratic quotient:
it is annihilated by the sum of the two symplectic contraction operators
and has total degree at most the symplectic middle degree.

## 5. Odd ambient dimensions of the same parity

An odd-dimensional factor has `V=W+Fz`, with W symplectic and z radical
for the alternating bivector. The transformations fixing W and sending
`z -> z+w` preserve that bivector. For two odd-dimensional factors, the
generic cross coefficient has a nonzero z-z entry. These shears remove
the two mixed W-z blocks, leaving a generic even-dimensional rectangular
pairing plus a nonzero z-z term. This is just the block Schur-complement
operation; the remaining even pairing stays generic.

Thus the same residual `(SL2)^s` and symplectic complement act, with
both radical coordinates trivial. In degree a the quotient module is

```
P_a(W) + z P_(a-1)(W),
```

whose H-weights still have total sum at most a. Its target contains
`P_(a+1)(W)`, and `a+1<=s` for every odd-ambient balanced factor here.
The preceding missing-Sym² argument applies unchanged. For unequal
odd ambient dimensions the residual dimension identity is again
`2(t-s)=2(b-a)+(d2-d1)`.

Consequently every same-parity primitive pair is generically singular,
including all identical d=2,...,7 pairs. The mixed-parity case has a
different generic pencil and radical geometry; no conclusion is claimed
for it here.

## 6. A stronger full branching upper bound

The companion `even_pair_branching.py` evaluates the full common
H-isotypic dimension for identical factors, rather than retaining only
the missing highest-weight types. Its output is an upper bound on
generic scalar rank. Equality is established here only for d=2.

Write r=floor(N/2). For a fixed subset of s singly occupied pair sites,
the multiplicity in the even-dimensional primitive degree-j module is

```
mu_j(s)=binom(r-s,(j-s)/2)-binom(r-s,(j-s)/2-1),
```

with zero for invalid parity or range. This counts double occupancies
and subtracts their image under the quadratic raising relation. For odd
N, add the corresponding `mu_(j-1)(s)` from the radical summand.

Fix an H-type with k sites of highest weight two and l sites of highest
weight one. Let z additional sites be occupied in both tensor factors
but selected in their trivial tensor-product summand, and let x of the
l single sites belong to the first factor. Its multiplicity is

```
M_j(k,l)=sum_z sum_x binom(r-k-l,z)binom(l,x)
             mu_j(k+z+x)mu_j(k+z+l-x).
```

The remaining choices of sites and the irreducible dimension give the
generic scalar-rank upper bound

```
sum_(k,l) min(M_a(k,l),M_(a+1)(k,l))
          binom(r,k)binom(r-k,l)3^k2^l.
```

Separately summing the source and target multiplicities recovers B²,
providing an exact dimension check. The first three bounds are:

| d | Pair size B² | Generic scalar-rank upper bound |
|---:|---:|---:|
| 2 | 196 | 169, attained |
| 3 | 1,002,001 | 918,787 |
| 4 | 106,847,919,376 | 101,099,264,002 |

No larger-d equality is inferred from this common-isotypic count: an
H-equivariant multiplication map may fail to have maximal rank on its
individual multiplicity spaces.

## 7. Field and research scope

The quotient decompositions above can be obtained from pair occupancies
and ordinary Boolean Lefschetz maps. Their denominators are bounded by
the exterior degrees. The local identity `U tensor U=1+Sym²U` only needs
characteristic different from two. The stipulated prime characteristic
greater than `2^250` comfortably ensures all splittings and the generic
pencil argument. No semisimplicity theorem in unrestricted modular
characteristic is assumed.

This rules out the proposed scalar-invertible-factor shortcut for the
same-parity pairs. It does not exclude the original 24 odd products,
and it does not by itself improve their gate or padding bounds. It also
does not assert that the displayed generic cokernel lower bound is sharp
outside d=2.

Reproduce the bounded exact test with:

```
python3 research_log/seventh_pass/quotient_exterior_families/even_pair_probe.py --rational
```

The full run takes a few seconds; its matrices and pivot certificates
are recorded in `even_pair_probe.json`.
