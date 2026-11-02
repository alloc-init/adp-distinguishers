# Five anticommuting directions exclude practical central amplification

2 November 2026. A proved exclusion discovered while investigating spinor
and Jordan-type coefficient spaces. It applies to **every actual spanning
curve**, including curves that do not factor as products.

Let R be an L-by-L matrix space containing an invertible matrix, and set

    T = K_(p;2p+1) tensor R,  d=binom(2p+1,p),  b=dL.

As in the fourth-pass full-scalar-factor note, psi(T)=b. Suppose that,
after one fixed invertible left identification of R, the space contains
five invertible matrices A_1,...,A_5 with

    A_i A_j = -A_j A_i  for i != j.                       (1)

In characteristic greater than three, every member of this class with
b<=2^64 satisfies the local joint inequality at

    c = 5456/4651 = 1.1730810578... < 1.24437.             (2)

The same conclusion holds under the six-direction condition below.
This is a lower-response argument, not an upper bound inferred from a
specialized low-rank matrix.

## Gauge calculation

For s anticommuting invertible A_i, consider

    D_j=sum_(i=1)^s (e_i wedge -) tensor A_i
       : Lambda^j k^s tensor k^L -> Lambda^(j+1) k^s tensor k^L.

For an ordered subset I, let A_I be its ordered product. Change the basis
of the copy of k^L indexed by I by A_I. If i is not in I, the sign obtained
when moving A_i into its ordered place in A_I is exactly the exterior
insertion sign. They cancel. Thus D_j is equivalent to the unsigned
subset-incidence map tensor I_L. In particular, for s=5 its ranks are

    L times [1,5,10,5,1,0],  j=0,...,5.                  (3)

These are the full possible ranks. The only middle square incidence
matrix is the ten-by-ten two-subset/three-subset incidence matrix, whose
determinant has absolute value 48. The remaining assertions need only
odd characteristic. Thus characteristic greater than three suffices.

For m=2p+1>=5, specialize the first five coefficient matrices of the
central Koszul operator to A_i and the remainder to zero. Splitting off
the unused m-5 exterior coordinates gives the rigorous scalar lower bound

    rho(T) >= L sum_(j=0)^5 binom(m-5,p-j)[1,5,10,5,1,0]_j
           = L t_p/10,                                  (4)

where t_p=rho(K_(2;5) tensor K_(p;2p+1)). This identity uses the actual-map
formula proved in
`../../fourth_pass/small_size_families/full_scalar_factor.md`:

    x_p=t_p/d
       =5(p+1)(11p^2-20p+6)/[(2p+1)(2p-1)(2p-3)].        (5)

The invertible member of R independently gives tau(T)>=L t_p. The actual
curve theorem gamma(T)>=rho(T)+1 then yields

    4gamma+c tau-(4+6c)b
      >= b[(c+2/5)x_p-4-6c]+4.                          (6)

Consequently it suffices that

    c >= (4-(2/5)x_p)/(x_p-6).                          (7)

The size bound forces p<=33. Exact rational evaluation for p=2,...,33
gives the maximum (2), attained at p=33. The data are in
`five_direction_bounds.json`. For p=1, the existing full-scalar-factor
bound c=2/3 suffices, so it is covered as well. No large tester is built.

## Six directions can replace anticommutation

It suffices to find B_1,...,B_6 in R such that the analogous operators D_j
have ranks

    L times [1,6,15,15,6,1,0],  j=0,...,6.               (8)

Indeed, the nonzero rank polynomial in (8) is

    (1+z)(1+5z+10z^2+5z^3+z^4),

so its convolution with the remaining m-6 exterior variables is exactly
the lower bound (4). For this route m>=6, i.e. p>=3; p=1,2 are already
excluded by the old full-scalar-factor theorem.

If the B_i are symmetric, exterior duality identifies D_j with the
transpose of D_(5-j), up to harmless signs. Thus it is enough to certify
injectivity at j=0,1,2.

## Application: all full symmetric factors of size at least three

The script `six_direction_witness.py` constructs six explicit symmetric
matrices with entries in {-1,0,1} in each of Sym_3, Sym_4 and Sym_5. The
retained witnesses in `six_direction_witness.json` have injective D_j for
j=0,1,2. Their largest matrix is 100-by-75 and all three runs together
take much less than one second in the existing NumPy environment.

The ranks are obtained modulo 65521, and hence certify nonzero integer
minors, not just floating-point ranks. Each column of each displayed
matrix has squared Euclidean norm at most 6L<=30. A nonzero maximal
minor has absolute value at most

    30^(75/2) < 2^185.

It therefore remains nonzero in **every characteristic greater than
2^185**, covering the user's approximately 256-bit characteristic. This
is a rigorous characteristic-transfer argument; repeated samples are not
being used as an upper-rank or all-characteristic certificate.

Every integer L>=3 is a sum of 3s, 4s and 5s. Taking the same six positions
block diagonally in those retained witnesses gives (8) in Sym_L. Since
Sym_L contains I_L, all other hypotheses hold. Thus every

    K_(p;2p+1) tensor Sym_L, L>=3, dL<=2^64,

is excluded at (2), for every actual spanning curve and in the stated
large-characteristic range. This includes the smallest exceptional
higher-Clifford-form factor described in `clifford_forms.md`.

The earlier `symmetric_factor_probe.py` and its n=3,4 data evaluate the
entire coefficient space. They motivated the smaller certificate but are
not needed for this theorem.
