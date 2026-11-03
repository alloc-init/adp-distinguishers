# Exact exterior row-stack padding ranks from the cross-Casimir

2 November 2026. This proves the actual canonical rank, including a simple
large-characteristic transfer. It is stronger than identifying absent
Pieri constituents alone. Root and the row-stack branch independently
identified the same cokernel polynomial; this note supplies the explicit
operator calculation needed for the primitive quotient subtraction.

Let dim E=5, dim S=s, F=E* tensor S, and give exterior powers their usual
orthonormal subset bases. Write x_(i,j)=e_i* tensor s_j. The canonical map
at variable degree h is

    D: Lambda^2 E tensor S tensor Lambda^(h-1) F
          -> Lambda^3 E tensor Lambda^h F,
    D(eta tensor s_j tensor w)=sum_i e_i wedge eta tensor x_(i,j) wedge w.

Its integer matrix has entries in {0,1,-1}. In characteristic zero, and
in every prime characteristic greater than 3s+12, its cokernel dimension
is exactly the coefficient kappa_(s,h) in

    kappa_s(z)=sum_(s>=a>=b>=0)
       dim S_(a+1,b+1)(k^5) dim S_(2^b,1^(a-b))(k^s) z^(a+b).       (1)

In particular the rank is 10 binom(5s,h)-kappa_(s,h).

## The actual operator DD^transpose

On the target, direct multiplication gives

    DD^transpose
      =sum_(i,k,j) (e_i wedge iota_k) tensor(x_(i,j) wedge iota_(k,j)).

Since F carries the dual E action,
rho_F(E_(k,i))=-sum_j x_(i,j) wedge iota_(k,j). Therefore

    DD^transpose=-sum_(i,k) rho_(Lambda^3 E)(E_(i,k)) tensor rho_F(E_(k,i)).
                                                                    (2)

This is minus the cross-Casimir, not an inferred Pieri composite.

By exterior Cauchy,

    Lambda^h(E* tensor S)
      =direct sum_(lambda subset (s^5), |lambda|=h)
         S_lambda E* tensor S_(lambda') S.

The tensor Lambda^3 E tensor S_lambda E* is multiplicity-free. Its E*
highest weights are nu=lambda-1_I, where I is a set of three distinct rows
and nu remains weakly decreasing; negative final entries are allowed as
determinant twists. For the standard quadratic Casimir write

    c(mu)=sum_(i=1)^5 mu_i(mu_i+6-2i).

Its value is unchanged by duality, and c(Lambda^3 E)=9. Equation (2) acts
on the nu constituent by

    [9+c(lambda)-c(nu)]/2
      =sum_(i in I) lambda_i +12-sum_(i in I)i.           (3)

The quantity in (3) is a nonnegative integer. It vanishes exactly when
I={3,4,5} and lambda_3=lambda_4=lambda_5=0. In that case lambda=(a,b),
nu=(a,b,-1,-1,-1), and its dimension is
dim S_(a+1,b+1) E*. These zero-eigenspaces give precisely (1).

Over the real numbers, DD^transpose and D have the same rank. Thus the
zero-eigenspace calculation proves the actual cokernel dimension, not
just a lower bound on it.

## Transfer to large prime characteristic

Every eigenvalue in (3) lies among the integers 0,...,3s+12. Consequently
the integer matrix M=DD^transpose satisfies the square-free integer
polynomial identity

    product_(j=0)^(3s+12) (M-jI)=0.

This identity holds over the integers because it holds over Q. The
characteristic polynomial of M is also an integer product of powers of
(X-j). For a prime ell>3s+12 the displayed factors remain distinct, so
the reduced M is diagonalizable with exactly the same eigenvalue
multiplicities. Thus rank(M mod ell)=rank(M over Q).

Now rank(D mod ell)>=rank(M mod ell), while integer specialization gives
rank(D mod ell)<=rank(D over Q). Since rank(M over Q)=rank(D over Q), both
inequalities are equalities. This proves the claimed field range without
assuming semisimplicity of a modular Schur decomposition.

## Explicit dimensions and spectators

The dimensions used in (1) are

    dim S_(a+1,b+1) k^5
      =(a-b+1)(a+3)(a+4)(a+5)(b+2)(b+3)(b+4)/144,

    dim S_(2^b,1^(a-b)) k^s
      =binom(s,a)binom(s,b)-binom(s,a+1)binom(s,b-1).

If the 5s coefficient vectors are independent in an N-dimensional vector
space, split off the N-5s spectator coordinates. The exact degree-h
cokernel Hilbert function becomes

    [z^h] kappa_s(z)(1+z)^(N-5s).                        (4)

For s=1, kappa_1(z)=10+40z+50z^2. Formula (4) reproduces the canonical
five-variable ranks [10,50,100,50,10] and kernel profile
[0,0,0,50,40,10]. This is an immediate consistency check; the proof above
does not depend on the check.
