# Exact weighted canonical padding-kernel moment

Status: proved formula, checked against independent graded character
enumeration for p=1,...,6. The determinant calculation and character
calculation use the already-audited cohomology identification in
[amplification_derivation.md](amplification_derivation.md). This note does
not claim a new independent proof of that identification. The resulting
finite-error bound holds in every characteristic, by reduction of the
integer canonical matrices. No new numerical optimization was performed
with this exact refinement before the user's pause request.

Write m=2p+1, s=5m, d=binom(m,p), and let theta_p denote the normalized
characteristic-zero padding response computed in the main derivation.
For the multigraded construction put

    A = sum_l q_l^2/a_l,
    f_s(J) = J(J+1)+(s-J-1)(s-J)
           = (s^2-1)/2 + 2(J-(s-1)/2)^2.

The endpoint refinement of the free-module estimate gives

    h_J >= B 2^(-s) [1-A f_s(J)].

If k_J is the characteristic-zero kernel dimension of the canonical
padding operator in fermion degree J, the nonnegative kernels on the
independent free modules therefore give

    tau/N <= theta_p + A W_p,
    W_p = sum_(J=0)^s k_J f_s(J)/(d 2^s).                 (1)

Characteristic-zero kernels are lower bounds for the corresponding
kernels after reduction modulo any prime. Consequently this deduction
also applies to positive-characteristic actual testers. It requires no
generic rank to be attained over the finite base field.

## Grading the cohomology correction

The main derivation labels a cohomology summand by a GL6 partition lambda
and its GL5 Levi partition mu, with |lambda|=|mu|+p-2. Particle-hole
duality in the s fermions makes total occupancy in the middle term
p+s-J. Thus the fermion degree belonging to this entire cohomology strand
is

    J = s+2-|mu| = |beta|-3,

where beta=(m+1-mu_5,...,m+1-mu_1) is the rectangle complement used in
the unweighted correction. Put M=p+3 and

    x_i = beta_i+5-i-M,    i=1,...,5.

Then sum_i x_i=J-(s-1)/2. The weight of that strand is exactly
(s^2-1)/2+2(sum_i x_i)^2; it is not an approximation to the grading.

At fixed middle degree J, the Euler contribution to k_J is

    5 binom(m,p-1) binom(s,J-1)
      - binom(m,p-2) binom(s,J-2),

and its cohomology correction is H0-H1+H2 in the same strand.
Summing over all integer J is legitimate: terms outside 0,...,s cancel
between the Euler and cohomology contributions. If X is Bin(s,1/2),

    E f_s(X+b) = s(s+1)/2+2b(b+1).

The normalized weighted Euler contribution is therefore

    W_E = 5p/(p+2) [s(s+1)/2+4]
          -p(p-1)/((p+2)(p+3)) [s(s+1)/2+12].           (2)

## Two exact five-particle moments

Use the probability measure on five distinct particles y_i in
{0,...,2p+6} proportional to

    Vandermonde(y)^2 product_i binom(2p+6,y_i),

and write x_i=y_i-M. Define

    E0 = E[product_i x_i * 1_{#{x_i<0}<=2}],
    E2 = E[product_i x_i * (sum_i x_i)^2
                              * 1_{#{x_i<0}<=2}],
    P = 32(p+1)/[(p+1)(p+2)(p+3)]^2.

The hook identity from the main derivation gives the unweighted rank
correction -P E0. Since the kernel correction has the opposite sign,
the exact weighted kernel moment is

    W_p = W_E + P[(s^2-1)E0/2 + 2E2].                  (3)

This is a rational number. To compute E2, apply a common exponential tilt
exp(u x) to the same five-by-five moment determinant used for E0 and
differentiate twice at u=0. The moment entries only require half-binomial
moments through degree eleven. Introduce z to count negative particles;
the entry with moment index r and derivative order b is

    A_(r+b) [1+(-1)^(r+b)z],
    A_t=sum_(y=M+1)^(2p+6) binom(2p+6,y)(y-M)^t.

Summing determinant coefficients z^0,z^1,z^2 and dividing by the ordinary
Hankel determinant gives E0 for derivative order zero and E2 for order
two. The signed product already vanishes if a particle is zero.

For comparison, using k_J<=10d binom(s,J) directly yields the simpler
audited upper bound

    W_p <= (s^2-1)(10-theta_p)/2 + 5(s+1).              (4)

The corresponding dimension-based scalar kernel moment is exactly

    W_scalar = delta_p (m+1)^2/2,
    delta_p=binom(m,p)/2^m,

so the scalar upper bound is 1-delta_p+A W_scalar. Combining this with
(1) and the actual curve rank gives the finite gate and padding bounds
without a uniform worst-degree error estimate.

## Retained checks and scope

[exact_weighted_kernel.py](exact_weighted_kernel.py) computes (3) using
integer moments and Fraction arithmetic. Its saved output is
[exact_weighted_kernel.json](exact_weighted_kernel.json). The full
calibrated run took 0.158 seconds and checked:

- Exact equality with the independently enumerated graded Kostant
  summands in [character_probe.py](character_probe.py), p=1,...,6.
- Exact agreement of theta_p with the earlier unweighted moment formula
  at p=2,...,6,20,50,100,200,300,326.
- Nonnegativity of (3) and the upper bound (4) on those cases.

At p=326, the exact moment is approximately 21,261,443.638903; (4) gives
21,271,253.615217. These decimal values are descriptive; the JSON retains
the exact rational values used for verification. The formulas are proved
for every p>=1; the finite checks corroborate the implementation.

The existing degree-admissible examples are theoretical constructions.
Their tester dimensions involve central binomial coefficients at enormous
parameters and are far beyond a 2^64 linear-algebra budget. A degree below
2^240 certifies compatibility with the stated characteristic scale; it
does not certify practical tester size. No example within the newly
stated practical budget is established by this note.
