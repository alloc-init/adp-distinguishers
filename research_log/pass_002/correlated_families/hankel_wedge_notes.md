# Hankel coefficient gluing in coupled exterior multiplication

2 November 2026. A concrete new coefficient restriction was tested and then
ruled out as a route to an improved large-degree asymptotic.

Let n=(s+1)p+s and B=s binom(n,p)=binom(n,p+1). The usual stacked exterior
map is

    T(x_0,...,x_(s-1)) : (Lambda^p V)^s -> Lambda^(p+1) V,
    (eta_i) -> sum_i x_i wedge eta_i.

Impose the coefficient identifications

    (x_i)_j = y_(k i+j),   0<=i<s, 0<=j<n.

For k=1 this is Hankel gluing. Its coefficient count is n+s-1, compared
with ns before the restriction. It admits the spanning polynomial curve
x_i(t)=t^(ki)(1,t,...,t^(n-1)), of actual rank binom(n-1,p).
Generic scalar rank is B-binom(n-s,p+1), since the Hankel input matrix
has generic column rank s. Therefore, whenever full nc rank survives,

    gamma <= B-binom(n-s,p+1)+binom(n-1,p).

This is a genuine gate deficit in several small examples.

## Calibrated computations

The scripts use the repository's existing NumPy environment. The initial
p=1,s=2 calibration took0.018 seconds; the p=2,s=2 calibration took0.47
seconds. Retained p=1 cases have s=3,...,6 and k=1,2,3, and each has a
full size-two blowup witness. At s=4,k=1:

    B=36, r=8, rho=26, gamma=34, tau>=325.

The gate equality follows from the modular rank witness and the exact
upper bound. The tau value is a lower certificate, not an upper bound.
It already gives the sufficient padding ratio8/109, far below the target.

For p=2,s=2,k=1,2,3, size-two blowups have sampled rank92/112 but size-three
blowups are full168/168. The response satisfies tau>=520, and gamma=57>B56.
For p=2,s=3,k=1, a full size-three witness has rank495/495; B=165,r=45,
rho=109,gamma=154 and tau>=1486. This case took12.6 seconds and gives the
sufficient ratio44/496. The audit agent independently reproduced this
case while investigating the transpose construction; subsequent runs
were coordinated to avoid more duplication.

All matrices and random substitutions are reproducible from the saved
scripts, primes, seeds, and JSON results. A full modular blowup proves
full nc rank over that prime and, by the same integer minor, over Q/C.
No uniform claim over all primes is inferred. The ratios named
`required_c_sample` in the diagnostic JSON are actually sufficient upper
bounds on the required ratio, because the tau samples are lower bounds.

## Why this gluing does not change the adverse asymptotic

If n>=5s, five selected Hankel coefficient vectors can produce5s linearly
independent vectors x_(a,i) in V. Explicitly, in selection a=0,...,4, put a
single coefficient y_((a+1)s-1)=1 and all others zero. The s input vectors
are the coordinate vectors in the disjoint interval[as,(a+1)s-1]. Thus
independence is generic.

GL(V)-equivariance then takes a generic five-tuple to the same canonical
5s-vector configuration used by the independent stacked family. Its
actual K_{2;5} response is therefore identical, despite the much smaller
coefficient space. In particular, for p>=5, n>=5s and the known adverse
large-degree response cannot improve through this restriction.

The argument extends beyond Hankel gluing. Suppose a linear input space
A<=Hom(F^s,V) is spanned by an irreducible rank-one curve u(t)v(t)^T, with
u(t) spanning V and v(t) spanning(F^s)*. If n>=5s, choose5s generic points
so the u-columns are independent and each of five groups of s v-rows is
independent. Summing within each group gives five members of A whose
combined image has dimension5s. Hence every such concise input restriction
has the same five-vector normal form in this range.

This is a concrete obstruction for this construction method, not a result
about arbitrary correlated testers or nonlinear extensions.
