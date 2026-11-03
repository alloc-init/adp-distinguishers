# Independent audit of the primitive-vector padding lower bound

2 November 2026. Reviewed the new bound in
`../small_coefficient_families/coefficient_cap_scan.py` against the exact
ordinary exterior cokernel calculation and primitive quotient argument
from the fifth pass. The inequality direction, dimension units, row
restriction, and extension to every actual spanning curve are valid.
No long parameter scan was repeated in this audit.

## Absolute dimensions and the quotient inequality

Let `N=2n`, `1<=a<n`, and `A=Lambda(V)/(omega)`, with omega symplectic.
Put

\[
P(N,j)=\binom Nj-\binom N{j-2},\quad
d_a=P(N,a),\quad d_{a+1}=P(N,a+1),\quad
b_s=\min\{s d_a,d_{a+1}\}.
\]

The full s-row vector tester maps `A_a^s` to `A_{a+1}`. Its padding map
has source dimension `10s d_a` and target dimension `10d_{a+1}`. In
particular the target does not acquire a factor s.

For `N>=5s`, choose the 5s ordinary padding coefficient vectors
independently. The exact ordinary exterior cokernel C has Hilbert series

\[
H_C(z)=\kappa_s(z)(1+z)^{N-5s}.
\]

The characteristic bound for this equality is `ell>3s+12`, as proved by
the integer cross-Casimir operator in the fifth pass. The intended field
also satisfies the independent symplectic Lefschetz assumptions.

Multiplication by omega preserves the ordinary padding image. Taking the
quotient of source and target by omega therefore gives, by right exactness,

\[
\operatorname{coker}D_A=C/\omega C.
\]

At target degree `a+1`, this immediately gives

\[
\dim(\operatorname{coker}D_A)_{a+1}\le\dim C_{a+1},
\]

and thus the valid lower certificate

\[
\boxed{\tau_s\ge
\max\{0,10d_{a+1}-[z^{a+1}]\kappa_s(z)(1+z)^{N-5s}\}.}
\]

No injectivity or maximal-rank assertion for omega on C is used. The
separate exact region `2a<=N-5s` retains its stronger exact formula from
the fifth pass. The old *upper* certificate obtained by subtracting
`dim C_{a-1}` has a different direction and is not being substituted here.

## Restricting the number of rows

If `u<=s`, set the last `s-u` rows of all five masks to zero. The resulting
matrix is the u-row padding matrix with zero columns appended. Hence

\[
\tau_s\ge\tau_u.
\]

This is an absolute rank inequality. A lower bound computed with u rows
can be compared directly against the full tester's `b_s` in its joint
inequality. There is no multiplication by `s/u`, and no replacement of
`b_s` by `b_u`. The implementation uses the correct units.

In particular, `u=min(s,floor(N/5))` makes the quotient lower certificate
available even when `5s>N`. The analogous exact-region row choice is
`t=min(s,floor((N-2a)/5))` when t is positive.

## Gate bound for every mark and every spanning curve

The coefficient representation is `V tensor (F^s)^*`. Every nonzero
tuple `(v_1,...,v_s)` degenerates, after a row basis change and row
scaling, to `(u,0,...,0)` with `u!=0`. The symplectic group acts
transitively on nonzero vectors. Both actions preserve the full tester
space and are induced by invertible changes of source/target bases.

For the pure mark, the fifth-pass computation gives

\[
r=P(N-1,a),\qquad
\rho_s=d_{a+1}-\max\{0,P(N-s,a+1)\},\qquad
\gamma_{\rm pure}=\rho_s+r.
\]

When `s>=N`, the quotient term in this scalar-rank formula is zero;
the vectors span all V. The code's binomial convention implements this.

For fixed generic-mask coordinates, the condition that a triangular gate
has generic rank at most k is closed in its marked coefficient tuple:
all coefficients of its (k+1)-minors must vanish as polynomials in the
mask. Generic-mask gate rank is group-invariant and cannot increase
at the pure-mark degeneration. Thus every nonzero mark satisfies

\[
\gamma\ge\rho_s+r.
\]

This is a lower bound for every actual spanning curve in the full
coefficient space. Equality is asserted only for the pure-mark curve.
All vectors are isotropic for an alternating form, so one may take
`v(t)=(1,t,...,t^{N-1})` and the row covector
`(1,t^N,...,t^{(s-1)N})`. Their product has exactly sN independent
coefficient directions and actual degree `sN-1`. This directly verifies
the degree labels in the finite screen.

## Further universal fallback

Besides `tau_s>=6rho_s`, the supplied hybrid writeup proves

\[
\tau_s\ge6b_s-\frac7{36}(b_s-\rho_s)
 +\frac12(2b_s-3\rho_s)_+.
\]

Taking the maximum with this already available bound can strengthen the
fallback without any new matrix computation. Since ranks are integers,
the right side may be rounded up. This suggestion was sent to the scan
author; the separate screen output records its final chosen bounds.

Finally, checking both endpoints of `[1.244,1.245]` is a valid certificate
for the entire interval, since the joint expression is affine in c. It
does not presume `tau_s>=6b_s` or extrapolate the interval certificate
to all larger c.
