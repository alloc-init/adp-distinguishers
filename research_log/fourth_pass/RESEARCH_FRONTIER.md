# End-of-pass mathematical frontier

Historical checkpoint: the [fifth pass](../fifth_pass/README.md) subsequently
proved nonfree cubic-syzygy contributions and investigated new families.
Its remaining frontier is more specific than the missing-existence step
recorded below. The fourth-pass results and scope statements remain intact.

This pass resumed the active research goal with the user's matrix-size
ceiling N<=2^64. It reaches a concrete limitation of the investigated
methods, while leaving the unrestricted practical-size problem open.
The earlier formal unbounded-ratio construction remains valid and is far
outside that matrix-size range.

## What is now proved

1. For the unamplified odd-form, multigraded, and rectangular-sector
   families, the formal normalized responses converge exactly to
   rho/B=1/2, gamma/B=1/2+2^(-Q), and tau/B=55/8, under the stated field
   hypotheses. Their asymptotic threshold c_Q is exact. The same
   almost-free-module sandwich gives exact scalar and padding limits for
   the amplified families using canonical ranks in the same characteristic.
2. For the core amplified exterior families with p>=2 and odd total
   auxiliary degree Q>=3, a nonzero top product for the full free-module
   padding method forces N>=10 binom(25,12)^3>2^64. This is an algebraic
   vanishing obstruction, not a weakness of a numerical approximation.
3. The smaller exceptions were evaluated using exact finite formulas:
   70 two-vector-factor cases, 191 potentially nonzero p=1,Q=3 multigraded
   cases, and the independently checked p=1 single-block specialization.
   None of these upper-response certificates improves 1.24437.
4. Stronger explicit witnesses were constructed for unamplified odd forms
   and rectangular Schur sectors. The complete relevant finite scans have
   174 and 96 parameter cases, respectively. Their strongest retained
   certificates are about 0.38531 and 0.47458. These values bound what the
   stated proofs certify; they are not the exact thresholds of the testers.
5. A full-scalar tensor factor gives sufficient ratios for every actual
   spanning curve. For central parameter p<=7 these suffice below the known
   ratio. For product marks with at most four coefficient directions in
   the full-scalar factor, c=8/7 suffices for every p. A separate invariant
   commutative-quotient argument gives N<=r+dim W for shared interfaces.

The index and individual notes contain exact formulas, proofs, field
conditions, scripts, finite data, and independent audits. All new sparse
rank checks were small; the large mathematical testers were never built.
The curve-degree bounds in the two principal practical-size scans have
at most 142 and 40 bits, respectively, and fit the characteristic condition.

## The concrete unresolved step

The free-module argument extracts kernels from projective/free summands
of the exterior algebra on the independent coefficient forms. For the
main amplified families under the size ceiling, its socle product is zero,
so those free summands cannot exist. Improving its error estimate,
replacing base-n curve exponents, or optimizing its old parameters cannot
produce a nonzero certified padding kernel there.

One must instead control kernels arising in nonfree modules. Already in
the unamplified five-form operator, one can write universal degree-three
syzygies, but their independence after substituting generic higher exterior
forms is not supplied by coefficient-space irreducibility or by the old
product-rank lemma. A specialized tuple with a small padding rank supplies
no upper bound on the generic rank. A useful next theorem would have to
bound the generic image of these syzygies, or prove an appropriate
exactness statement for their relations. None is established here.

The rectangular sectors evade the raw dimension barrier, but the
available diagonal-product and scalar witnesses still leave their padding
upper bounds too large. Determining the missing nonfree contribution is
again the unresolved mathematical step.

The independent tensor-factor search also narrows a different route:
a full-scalar factor at p<=7 cannot help, and product marks with at most
four factor coefficient directions are excluded for all p. At p>=8 with
more complicated factors, the current lower bounds leave room but provide
neither an adverse example nor a universal exclusion. General shared
interfaces remain beyond the proved small-rank and invariant-quotient
classes.

## Scope of the stopping point

This is a mathematical wall for the concrete mechanisms investigated in
this pass. It is not a proof that no stronger practical-size family exists,
not a proof of the full ADP construction's rank, and not a claim that the
original approximately1.24437 ratio is universally sufficient. Resuming
this direction should target the nonfree-kernel problem or a new family
outside the recorded exclusion classes, rather than repeat these scans.

The delegated workers also encountered a workspace credit error near the
end. Their saved results were inspected and the outstanding pooled-block,
branching, and product-mark calculations were completed directly. The
mathematical conclusions above do not depend on treating that service
error as mathematical evidence.
