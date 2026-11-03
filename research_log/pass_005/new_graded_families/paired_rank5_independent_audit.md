# Independent audit of the rank-five paired-site exclusion

2 November 2026. Reviewed the local operator and certificate code in
`../new_quiver_families/paired_rank3_site.py`,
`paired_rank5_site.py`, and `stacked_cubic_relations.py`, together with
the retained rank-five JSON certificates. No heavy profile computation
was repeated. The exclusion and characteristic transfer check out.

For a=1, total particle number is three. There are binom(n,3) components
with three singly occupied sites, each having Boolean degree-one dimension
three; and n(n-1) components with one single and one doubled site. These
account for the full R-source dimension 3 binom(n,3)+n(n-1)=n binom(n,2).

If X_k=sum_j profile_k(j) binom(2p+1-5k,p-j), the padding lower bound is

    tau>=binom(n,3)X_3+n(n-1)X_1.

Here X_1=t_p. Division by N=d n binom(n,2) gives precisely
(1-2/n)X_3/(3d)+(2/n)x_p. Full-spark outer coefficient columns realize
the local canonical map simultaneously on every active subset: each
three-site subset uses fifteen independent columns and m>=15 throughout
the retained windows. A field larger than 5n permits the Vandermonde
choice, well inside the stated characteristic range.

The local transpose-duality index is j ->14-j: complement identifies
Lambda^(j+1) F_15 dual with Lambda^(14-j) F_15, while Lambda^3 E_5 is
dual to Lambda^2 E_5. The Boolean degree-two piece is dual to its
degree-one piece by the top-coefficient pairing. Transposition therefore
preserves the local operator up to harmless basis signs and transfers
the lower ranks exactly as used in the profile.

For grades zero through six, the rational elimination records nonzero
pivot numerators at most 142895915 and denominators at most 32000575.
All are far below 2^250. Induction through the rational elimination
preserves every pivot in a prime characteristic greater than 2^250;
the integer specialization inequality then gives the same ranks.

At grade seven, the retained 169079 is only a lower rank. The code uses
an **integer** product of squared norms of modularly independent original
columns and retains a prefix only while that product is strictly below
2^500. Thus an integer minor nonzero modulo 1009 exists with absolute
value below 2^250. The cutoff does not use the diagnostic floating-point
logarithm.

Crucially, this is a **separate certificate in each torus-weight block**.
Each selected block minor survives in the stipulated characteristic, so
the block ranks add. No bound below 2^250 is claimed or needed for a
single determinant combining all the blocks. Independent site and color
permutations identify the cached weight orbits by signed row/column
permutations, so reusing their certificates is valid.

An independent lightweight enumeration recomputed the convolution and
joint sufficient ratios over all 33300 old a=1 cases in 16 intervals.
Every case is excluded. The exact largest sufficient ratio is

    31716119498856/40478578812871 = 0.7835284841762084,

at p=24,n=83, matching the retained window-scan JSON. Removing these
cases leaves exactly 1185 a=2,3 cases in 20 intervals from the preceding
paired-family screen. These remaining cases are not excluded by this
certificate.
