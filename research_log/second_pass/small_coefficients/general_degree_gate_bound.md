# A general degree-sensitive lower bound on the actual gate

2 November 2026. Proved by the same fixed passive-subspace argument as
the degree-four gate theorem. The estimates hold in every characteristic
for a curve with the stated actual polynomial degree.

Let $P(t)$ have polynomial degree at most $D\ge2$, let its coefficient
space have nc rank $b$, and let $\gamma$ be its actual ordinary-gate
response. Define

\[
h=\left\lfloor\frac{D+1}{2}\right\rfloor.
\]

Then

\[
\boxed{\gamma\ge
\min\left\{\frac4{h+2},\frac6{D+2}\right\}b.}
\tag{1}
\]

For degrees zero and one the degree-factorization bound gives
$b=r$, and hence $\gamma=2b$.

## Proof

Use the notation and fixed passive zero-column/zero-row spaces of
degree_four_gate_theorem.md, after a square full-nc-rank restriction.
The actual curve rank is $r$, the passive curve rank is $v$, and
$q=b-r$. The passive curve divided by $t^2$ has degree at most $D-2$,
so its image and row conciseness dimensions satisfy

\[
a+c\le Dv.
\]

The fixed flank curves divided by $t$ have degree at most $D-1$.
Their nc ranks $q-c$ and $q-a$ are therefore at most $h$ times their
actual ranks $u,w$. The exact Schur residual factorization still gives
$u+w+v\le r$. Hence

\[
hr\ge2q-(a+c)+hv
\ge2q-(D-h)v,
\]

or

\[
\boxed{2b\le(h+2)r+(D-h)v.}
\tag{2}
\]

Moreover $0\le v\le r$, because the passive curve factors through the
rank-$r$ active space, and $\gamma\ge2r+v$.

For $r>0$, put $t=v/r\in[0,1]$. Equation (2) gives

\[
\frac{\gamma}{b}\ge
\frac{2(2+t)}{h+2+(D-h)t}.
\]

This is a fractional linear function of $t$, so its minimum on $[0,1]$
is attained at an endpoint. The two endpoint values are exactly the
two constants in (1). The zero curve is trivial.

Retaining $v\le r$ is useful: without it one obtains the weaker endpoint
constant $2/(D-h)$ in place of $6/(D+2)$.

## Small-degree values

The later strict_passive_rank_and_gate.md strengthens the degree-three
and degree-four statements to $\gamma\ge b+1$ for $b>0$ and supplies
another bound to maximize with (1). With $k=\lfloor(D+2)/2\rfloor$,
it gives

\[
\gamma\ge
\min\{b+1,\ \lceil b/k\rceil+\lceil b/2\rceil+1\}.
\]

Its leading fraction $\min\{1,1/2+1/k\}$ is stronger than (1) at
degree five, degree seven, and every degree at least eight. At degree
six it gives the same leading fraction $3/4$ with an integer margin.
The table below records the original bound (1), not the maximum of
all later refinements.

| Degree bound $D$ | Guaranteed $\gamma/b$ |
|---:|---:|
| 0 or 1 | $2$ |
| 2 | $4/3$ |
| 3 | $1$ |
| 4 | $1$ |
| 5 | $4/5$ |
| 6 | $3/4$ |
| 7 | $2/3$ |
| 8 | $3/5$ |
| 9 | $6/11$ |

The degree-two constant is sharp. Take the three-dimensional alternating
$3\times3$ space with spanning curve given by wedging with
$(1,t,t^2)$. Its nc rank is $3$, its actual and maximum scalar ranks
are both $2$, and its gate response is $4$. This example also works
in characteristic two with the usual alternating-form convention.

No optimality is asserted for the other displayed constants.

## Consequence for a bound on coefficient dimension

For coefficient dimension $m\ge3$, the affine replacement can retain
the actual gate upper bound and produce degree at most $m-1$.
Consequently, in characteristic zero or characteristic greater than
the original polynomial degree,

\[
\boxed{\gamma\ge
\min\left\{\frac4{\lfloor m/2\rfloor+2},\frac6{m+1}\right\}
\psi(\mathcal T).}
\tag{3}
\]

The constants in (1) are nonincreasing with the degree, so a replacement
whose degree drops further still satisfies this bound. For $m=1,2$,
the degree-at-most-one replacement directly gives $\gamma\ge2b$;
formula (3) is not needed for those cases.

In particular, three coefficient directions give
$\gamma\ge4b/3$, four or five give $\gamma\ge b$, six give
$\gamma\ge4b/5$, and seven give $\gamma\ge3b/4$.
The strict passive refinement improves the four/five-direction
statements to $\gamma\ge b+1$, and the six-direction leading fraction
to $5/6$, under the same characteristic/degree hypotheses.
These are gate bounds. They must be combined with separate padding
response bounds before asserting a full joint-budget result.
