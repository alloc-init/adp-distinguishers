# Independent audit of the amplified sl2 exclusion

2 November 2026. Reviewed `README.md`, `sl2_gate_profile.py`,
`sl2_padding_profile.py`, `finite_screen.py`, and their retained data.
The all-parameter exclusion and its extension to every spanning curve are
valid. No missing family parameter or inequality-direction error was found.
This audit concerns the sl2 theorem; it does not transfer that theorem to
the full adjoint sl_n space.

## Construction and nc rank

For `ell>=1`, the displayed matrices obey the sl2 relations. The coefficient
map is injective because its kernel is a Lie ideal and the representation
is nontrivial; the large characteristic excludes the exceptional small-prime
cases. `Sym^ell F^2` is irreducible since `ell<2^64<characteristic`.
Together with irreducibility of the outer exterior powers, the usual
canonical shrunk-subspace argument proves full nc rank of the square
matrix space. Both coefficient tensor factors are injective, giving
exactly `3(2p+1)` coefficient directions.

The 2-by-2 defining matrix of `E+tH-t^2F` has trace and determinant zero
and is nonzero for every t. It is regular nilpotent, so its irreducible
ell-th symmetric-power action has rank ell in this characteristic.
The exponent intervals `3i,3i+1,3i+2` are disjoint, verifying both the
spanning claim and degree `3(2p+1)-1`. The slot count is at most 195.

## Three-direction scalar calculation

Under the invariant volume and Killing identifications on sl2, the middle
exterior operator is a nonzero scalar multiple of the cross-Casimir on
`V_2 tensor V_ell`. The Clebsch-Gordan summands give eigenvalues proportional
to `ell,-2,-ell-2`; none vanish in the stated field. The elementary endpoint
maps have ranks b and b by irreducibility. Thus `[b,3b,b,0]` is correct,
and p=1 is scalar-full. The Clebsch-Gordan denominators and the nonzero
normalization factors are all far below the characteristic.

## Four-direction gate calculation

A generic mask supplies three outer vectors independent of the marked outer
vector when p>=2. Therefore its four-direction normal form is valid on a
dense open set, and computing that normal form gives the exact pure-mark
gate rather than merely one specialization.

At outer degree zero, the lower vector lies in ker E. Its H-component in
the upper equation forces it to vanish, leaving only a one-dimensional
upper kernel. This gives rank `2b-1`.

At degree one, the outside-mark component of the upper equation is the
invertible three-direction middle operator applied to the lower triple.
That triple vanishes. The remaining equations are `E b_i=X_i c`. Membership
in im E forces precisely the last two coordinates of c to vanish: H tests
the last coordinate, and F tests the preceding one. This remains true for
ell=1, where no c coordinate survives. The nullity is `(b-2)+3+b`, giving
rank `6b-1`.

Exterior duality and contragredience transpose the gate, after swapping its
two block positions, and send local outer degree j to 3-j. Thus the full
profile is

    [2b-1,6b-1,6b-1,2b-1,0].

As a genuinely separate small consistency check, I built dense triangular
gates directly from subset exterior bases and the sl2 actions and performed
independent Fraction elimination for ell=1,2,3. The profiles were

    ell=1: [3,11,11,3],
    ell=2: [5,17,17,5],
    ell=3: [7,23,23,7].

This took about 0.02 seconds together with the arithmetic check below.
It supports the proof; it is not an extrapolation to all ell.

The generic-mask gate rank is invariant under `GL_m times SL2` and cannot
increase at a coefficient degeneration. Every nonzero tensor in
`F^m tensor Sym^2 F^2` degenerates to the nilpotent pure mark: first project
one nonzero outer component, then take a highest-weight limit of the
resulting binary quadratic. Hence the pure-mark value lower-bounds every
nonzero mark and every spanning curve. The explicit curve has equality.

## Padding certificates and finite coverage

For even b, H has no zero weight and supplies an invertible scalar factor;
for odd b its scalar rank is b-1. These give the stated absolute padding
lower bounds. The special b=3 profile is the independently audited sixth-pass
alternating-core certificate, up to the standard volume identification.

For b=5,7, the three active padding colors decompose K_(2;5) into the
three exterior stages with multiplicities 1,2,1. The code adds those actual
fixed-specialization ranks with exactly these multiplicities. Nine outer
coordinates are available precisely in the stated range p>=4.
The saved profiles are

    [50,450,1659,3570,4740,3570,1659,450,50,0],
    [70,630,2324,4998,6636,4998,2324,630,70,0].

The weight-block orbit cache is valid: color permutations act by signed
exterior basis changes; the sl2 Weyl element exchanges E and F and reverses
weights, again by invertible basis changes. Thus sorted color weights and
absolute sl2 weight identify genuinely equivalent blocks. The retained
rational certificates have maximal pivot numerators 104 and 888. Their
field transfer therefore has ample margin below 2^250. The argument uses
actual matrices and pivot bounds, not absent constituents alone.

The size condition with b>=2 forces p<=32. The exact gate formula gives
`gamma>=N` for b>=17, while the scalar padding bound gives `tau>6N` for
all odd b>=9 and every even b. Thus all dimensions not explicitly enumerated
are covered. In the enumerated range, p=2,3 need no nine-coordinate witness:
the scalar-factor padding bounds for b=5,7 suffice. Every retained padding
denominator is positive, so increasing c from its sufficient value is safe.

I independently evaluated the even-b maximum from the closed formulas and
recovered

    18239/42530 at p=32,b=2.

The saved odd-b maxima are all below it, with the b=3 and b=5 largest
values approximately 0.225005 and 0.304539. The script checks every allowed
b in 2,...,16 and every p in 2,...,32 with the matrix-size cap imposed.
Together with p=1 and the analytic large-b argument, this proves the stated
uniform sufficient ratio for the entire family and every spanning curve.
