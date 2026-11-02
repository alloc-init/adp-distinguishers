# ADP curve rank progress

Research checkpoint, 31 October 2026. Work over the complex numbers.

The general dimension-uniform gate–junk inequality remains unproved. This
checkpoint proves a quantitative result for independent chains of arbitrary
non-Hankel testers, proves two rigidity statements for exact vanishing, and
rules out several proposed shortcuts. All curve marks remain the actual
marks supplied by a spanning polynomial curve.

## Notation and objective

For a coefficient space T spanned by P(t)=sum_i t^i T_i, write

    r     = rank over C(t) of P(t),
    rho   = maximum scalar rank of T,
    b     = noncommutative rank of T,
    Delta = b-rho,
    gamma = generic rank of [[P(t),Y],[0,P(t)]], Y in T,
    tau   = maximum scalar rank of K_{2;5} tensor T.

The leading local objective, for one fixed padding ratio c, is

    4 gamma + c tau >= (4+6c)b.

An extra determinant coordinate in the finite construction still needs a
positive aggregate margin. None of the results below asserts generic full
rank for an assembled structured tensor.

At a maximum-rank mask M, choose Flanders coordinates

    M = [[I_rho,0],[0,0]],    Y = [[A_Y,B_Y],[C_Y,0]].

The q=0 branch means C_Y B_Z=0 for every pair of coefficient choices. It is
stronger than the diagonal identity C_Y B_Y=0, which always holds here.

## New proved results

### 1. All three exterior increments cannot vanish at a positive rank gap

For E=C^4, let X_j=sum_i(e_i wedge -) tensor X_{Y_i}. Define

    F = [C_1; C_2 A_1],   G = [B_2,A_2 B_1],
    eps_AB = rank(A_2 B_1 modulo im B_2),
    eps_CA = rank(C_2 A_1 restricted to ker C_1),
    eps_AA = rank(A_2 A_1 : ker F -> coker G).

Under q=0 these are exact, nonoverlapping Schur rank increments. In
particular the previously established child estimates imply

    tau >= 6b-(7/36)Delta + eps_AB+eps_CA+eps_AA.

If all three increments vanish generically, then b=rho. The proof extracts
three fixed-subspace commutation relations, symmetrizes every mixed Flanders
word, and constructs an invariant compression. It does not specialize a
moving kernel or quotient. Full proof: `nonhankel_families/rigidity.txt`, I.

This is qualitative: it proves eps_sum>=1 when Delta>0, not a positive
dimension-independent lower bound on eps_sum/Delta.

### 2. Generic q=0 can coexist with a gate deficit and arbitrary jet delay

Take the coupled-wedge base

    T_s(x_1,...,x_s): (C^{2s+1})^s -> Lambda^2 C^{2s+1},
    (v_1,...,v_s) |-> sum_i x_i wedge v_i.

It is square and has

    b0=s(2s+1),  Delta=s(s+1)/2,  rho0=b0-Delta,

and admits a spanning polynomial curve of rank r0=2s. Put a>=2 independent
copies on the diagonal, joined by invertible passive-to-passive bridges.
Use a full Hankel bridge space with a rank-one spanning curve, and disjoint
exponent ranges for all components. The combined tester satisfies

    b=a b0,   rho=a b0-Delta,   r<=2as+a-1,
    gamma<=rho+r,

while its free Schur complement starts in degree at least 2a at generic
maximum-rank centers. Every prescribed finite initial list of complete
Schur jets can therefore vanish even when gamma<b.

Example: a=2,s=8 gives b=272,rho=236,r<=33,gamma<=269. More generally s=4a
gives a deficit of at least a+1. For fixed a and increasing s,
(gamma-rho)/Delta tends to zero.

Thus adding a fixed number of complete C A...A B words cannot close the
unrestricted problem. This does not refute the full exterior residual.
Full proof: `q0_counterexamples/constructions.txt`, I.

### 3. The complete AA residual controls those chains quantitatively

More generally let the independent square base spaces have full nc ranks
b_j and equal positive scalar corank Delta. An a-chain has b=sum_j b_j
and rho=b-Delta. At its reference maximum mask,

    eps_AA >= sum_{j=1}^{a-1}
      rank(B^{j+1}_2 (I tensor J_j^{-1}) C^j_1).

These terms add by triangular minors. The two factors at an interface have
independent coefficient groups. Noncommutative Sylvester and the existing
209/72 child bounds prove

    tau >= 6b+((18a-25)/36)Delta.

Consequently

    4 gamma+c tau-(4+6c)b
      >= (c(18a-25)/36-4)Delta.

The fixed ratio c=14 works for every a>=2, with margin at least 5Delta/18.
Only gamma>=rho is used, so the theorem applies to any actual curve mark.

If full bridge freedom or an appropriate irreducible passive-cokernel
stabilizer is available, unitary averaging strengthens each transfer bound.
The resulting two-copy threshold is 124416/37633<10/3.

For the p=1 coupled-wedge bases above, the sharper formula is

    tau >= 6b+(3/2)(a-1)Delta.

Thus c=8/3 suffices for the leading two-copy budget, and c=3 works for every
a>=2 with positive margin at least Delta/2. Full proof and scope:
`coupled_rank_bounds/theorem.txt`.

Independence of the base coefficient groups is essential to the proof.
These estimates have not been extended to arbitrary correlated testers.

### 4. Exact vanishing for a shared-coefficient interface has a classification

Let B_Y:U->V2 and C_Y:V1->U share their coefficient parameter Y, dim U=Delta,
and suppose ncrk B=ncrk C=Delta. If

    B_Y C_Z = B_Z C_Y for all Y,Z,

there are fixed injective B0 and surjective C0, and a commuting linear
family A_Y containing I, such that

    B_Y=B0 A_Y,   C_Y=A_Y C0.

Every irreducible spanning coefficient curve therefore has generic
rank B(t)=rank C(t)=Delta. The key point is that det A_Y is a product of
nonzero linear forms. The proof first uses one common full blowup, then
descends to a scalar full-rank point. Full proof:
`nonhankel_families/rigidity.txt`, II.

## Other attempted obstructions

The stable 7-by-7 nested-commutator pencil in
`q0_counterexamples/constructions.txt`, II, has b=7,rho=6 and generic q=0.
Its exact balance and absence of a nontrivial tight pair show that q=0
does not force a semistable splitting. Every spanning curve nevertheless
has r=6, gamma=12, and tau=56, so this example is favorable.

The constant-curvature commutator-matrix construction has small quadratic
products, but its passive-bridge realization has eps_AA>=6Delta. Hence it
does not refute a proportional bound for the complete residual. The complete
rank argument is in `coupled_rank_bounds/curvature_check.txt`.

The chain construction has a deficit and splits; the 7-by-7 construction
is stable and has a favorable gate. Neither is a counterexample to the
desired all-tester joint inequality.

## Exact remaining gap

For arbitrary q=0 testers, the sufficient inequality is

    4(gamma-rho)+c eps_sum >= (4+7c/36)Delta.

It remains unproved for any fixed c. In particular the qualitative
compression proof does not supply eps_sum>=theta Delta. Iterated images of
nonzero commutation errors are not controlled by their initial ranks.

For a shared interface, exact vanishing is now understood. A possible next
quantitative lemma would bound Delta by the sum of the actual curve ranks
plus a fixed multiple of the exterior-product rank. This is a proposed
lemma, not a conclusion. A common-blowup reduction leads to square matrix
spaces with small commutator ranks, small ambient nc-rank defect, and a
spanning low-rank curve. See the quantitative appendix to
`nonhankel_families/rigidity.txt` for the exact constants and hypothesis.

Section IV further reduces the missing square estimate to the full-nc
case, by adding one fixed matrix of rank equal to the nc-rank defect and
one new high-degree term to the spanning curve. A sufficient unproved
statement is N<=2r+C omega for arbitrary N-by-N spaces of full nc rank,
where omega is the maximum pairwise commutator rank. It would imply the
interface estimate kappa>=2(Delta-u-v)/(8+13C). Full nc rank here does not
mean that a scalar-invertible element or I is present.

Two structural shortcuts are false. The space span{I,S,e1 e1^T}, with S a
cyclic shift, has commutator ranks at most two and exterior curvature four
but generates all matrix endomorphisms. Conversely a square-zero block
containing a large Hankel space has curve rank one and zero commutators
but large nc rank. The first rules out an invariant splitting based only
on small curvature; the second requires retaining ambient nc-rank defect
unless full nc rank is assumed. These arguments are recorded in
`coupled_rank_bounds/theorem.txt`, section 8.

No contradiction to the desired general inequality has been found. The
present techniques settle exact vanishing and independent chains; the
small but nonzero shared-coefficient case needs a new quantitative estimate.

## Verification and files

The conclusions are algebraic proofs. Finite-field calculations were used
to audit indexing, signs, and small instances, not to extrapolate universal
bounds. Scripts require Python 3 and NumPy:

    python research/q0_counterexamples/lie_probe.py
    python research/q0_counterexamples/delay_wedge.py
    python research/coupled_rank_bounds/bridge_probe.py 1 2 3

Run from the archive root, which contains this research directory. The
bridge script writes `research/coupled_rank_bounds/bridge_results.json`.
The floating-point balance routine in lie_probe.py was exploratory; the
exact balance and stability proof is in constructions.txt.

## Sources and provenance

The 209/72 child estimate and the earlier low-curve-rank results are inputs
from the user's supplied hybrid writeup and ADP conversation. The new claims
in this checkpoint have their proofs in the accompanying notes; no claim
of priority over the literature is intended.

Standard background checked against primary sources:

- Huang and Landsberg, *On linear spaces of matrices of bounded rank*,
  section 4.2, Lemma 4.4: maximum-rank normal form and C A^j B=0.
  https://people.tamu.edu/~jml/HLLbnddrk5-22-25.pdf
- Fortin and Reutenauer, *Commutative/noncommutative rank of linear matrices
  and subspaces of matrices of low rank*, Corollary 2 and the compression
  characterization: crk<=ncrk<=2crk.
  https://www.mat.univie.ac.at/~slc/wpapers/s52reut.pdf
- Omladic, Radjavi, and Sivic, *On approximate commutativity of spaces of
  matrices*, Theorem 6: spaces with all commutators of rank at most one
  are simultaneously triangularizable. The paper does not supply the
  needed general curve-rank inequality.
  https://arxiv.org/pdf/2209.08074

The archive also includes the two user-supplied source texts under
`source_context/`, so the earlier definitions and input estimates remain
available with this checkpoint.

