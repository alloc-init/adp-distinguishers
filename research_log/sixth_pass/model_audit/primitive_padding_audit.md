# Independent audit of the three-active-site padding extension

2 November 2026. This note audits the local mechanism proposed in the
sixth-pass padding investigation, including its use in Hankel restrictions.

Fix `k=2h+1` active paired sites. Separate three sites from the remaining
`2h-2` spectator sites. Give the three distinguished sites independent
five-vector outer coefficient blocks; give all spectator sites the same
fourth five-vector block. Twenty independent outer vectors suffice for
this specialized local operator, so `m>=20` is enough.

Let `B_s=F[z_1,...,z_s]/(z_i^2)` with commuting variables, and let its
raising operator be `L_s=sum z_i`. In characteristic greater than k,
the standard Boolean Lefschetz decomposition of `B_{2h-2}` has exactly

\[
C_{h-1}=\binom{2h-2}{h-1}-\binom{2h-2}{h-2}
\]

trivial sl2 summands, each concentrated in spectator degree `h-1`.
This is the Catalan number, with value one for h=1. Let their direct sum
be Q and let Q' be the sum of the other Lefschetz strings. Both summands
are stable under spectator multiplication L, and hence under the entire
specialized padding operator.

On `B_3 tensor Q`, total replacement degree `h -> h+1` becomes degree
`1 -> 2` on B_3. Each copy therefore gives the previously certified
three-site rank X_3(p), including the unused outer directions. These
blocks contribute `C_{h-1} X_3(p)`.

The complementary source Boolean dimension is

\[
d'=\binom{2h+1}{h}-3C_{h-1}.
\]

To certify a rank on that complement, specialize all four five-vector
blocks to the same block. The operator is then the central
`K_{2;5} tensor K_{p;2p+1}` operator tensored with the central Boolean
raising map. The latter is an isomorphism on all `B_{2h+1}`, and preserves
the Q/Q' decomposition, so its restriction to the complementary summand
is also an isomorphism. This gives rank `d' t_p` on that summand.

The two lower rank conditions are nonempty Zariski-open conditions in
the same four-block parameter space. They meet. Equivalently, the
independent twenty-column configuration is the generic GL_m orbit of
the four-block coefficient array and attains at least the ranks of
both specializations. Thus the local bound is

\[
\boxed{X_{2h+1}(p)\ge
 \binom{2h+1}{h}t_p+
 C_{h-1}\bigl(X_3(p)-3t_p\bigr).}
\]

In particular it is `X_3+7t_p` for five sites and `2X_3+29t_p` for
seven sites. This does not require `5k<=m`.

For the whole paired tester, different occupancy strata need not admit
these specializations simultaneously as assignments. Only their rank-open
conditions must hold simultaneously, and they do: each is a nonzero minor
polynomial in the unrestricted diagonal-site coefficients. The product
is nonzero. Its degree is at most the total padding matrix dimension,
`10N<2^68` under the practical size cap, so it even admits a nonzero
evaluation over the intended field. The local characteristic certificate
for X_3, and the small-integer Boolean Lefschetz factors, must be retained.

Finally, all these diagonal-site coefficients are present in the Hankel
restriction: choose n distinct points on its rank-one curve and apply the
two Vandermonde basis changes. Its outer factor is still all F^m, so
each site and padding direction has an independently chosen outer vector.
Therefore this local extension applies equally to the full paired family
and its degree-efficient Hankel restriction.

This audit concerns the validity and scope of the bound. The exact global
screen and its exclusion thresholds are recorded separately in the
sixth-pass padding investigation.
