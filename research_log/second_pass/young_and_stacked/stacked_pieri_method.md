# Stacked Pieri families and character upper bounds

2 November 2026. This note records the broader search underlying the exact
area-six theorem. All representation formulas here are in characteristic
zero. Character upper bounds are kept distinct from actual-map ranks.

## A rectangular-target construction

Let ν=(a^b), D=ab, c=a-b, and let λ be ν with its unique removable corner
deleted. Set n=Ds-c and V=C^n. The tester

    T(x_1,...,x_s) : (S_λ V)^s -> S_ν V

is square because dim S_ν V / dim S_λ V = (n+c)/D=s. This follows from the
hook-content formula and f^ν=f^λ (every standard tableau of ν has its largest
entry at the same unique corner). Invariant coefficient balance proves full
noncommutative rank B=dim S_ν V.

The unique-corner argument gives

    im[L tensor S_λ V -> S_ν V]
        =ker[S_ν V -> S_ν(V/L)].

Consequently, with F_ν(n)=dim S_ν C^n,

    ρ=B-F_ν(n-s),
    r=B-F_ν(n-1),
    G=ρ+r.

An explicit actual spanning curve is x_i(t)=t^((i-1)n)(1,t,...,t^(n-1)).
The proof of the gate identity, including the first-copy kernel residual,
is written out in `area6_exact_family.md`; it uses only the unique-corner
property and applies to every rectangle.

This unifies the supplied exterior stacked family (a=1) and the symmetric
stacked family (b=1). Interior rectangles are additional natural candidates.

## Rank upper bounds without assuming nonzero scalar composites

When n>=5s, identify the 5s generic selected coefficient vectors with a
basis of E* tensor W, where dim E=5 and dim W=s, and let dim H=n-5s.
After Hodge duality the K_{2;5} map is

    Λ^3 E* tensor S_λ((E* tensor W) direct_sum H) tensor W
      -> Λ^2 E* tensor S_ν((E* tensor W) direct_sum H).

The multiplicity of S_π E* tensor S_α W tensor S_β H in each side is computed
using Littlewood–Richardson, Kronecker and exterior Pieri coefficients.
The rank is at most the sum over common types of the smaller multiplicity
multiplied by the three Schur dimensions. The true maps between repeated
irreducible summands can have further rank loss, so this is generally only
an upper bound.

`rectangular_characters.py` implements symmetric-group characters by the
Murnaghan–Nakayama rule, checks character orthogonality and hook dimensions
through degree six, and obtains LR/Kronecker coefficients by exact character
inner products. It also verifies that the complete target dimension equals
10B in the leading asymptotic calculation. All arithmetic is rational.

For fixed shape as s grows, n/s -> D. Schur dimensions have leading terms
f^α s^|α|/|α|! and f^β(D-5)^|β|s^|β|/|β|!. This gives a finite exact
character expression for the limiting normalized upper bound. Meanwhile

    (B-G)/B -> (1-1/D)^D.

The resulting necessary padding bounds were:

| Target rectangle | Area | Limiting τ/B upper bound | Necessary c lower bound |
|---|---:|---:|---:|
| (6) | 6 | 7.68025548697 | 0.797254891956 |
| (3,3) | 6 | 7.68025548697 | 0.797254891956 |
| (2,2,2) | 6 | 7.68025548697 | 0.797254891956 |
| (4,4) | 8 | 7.54281342030 | 0.890863175769 |
| (3,3,3) | 9 | 7.49921356379 | 0.924323057052 |
| (9) | 9 | 7.49921356379 | 0.924323057052 |
| (4,4,4) | 12 | 7.41497099400 | 0.995061042263 |
| (4,4,4,4) | 16 | 7.35417515087 | 1.05178161104 |

Within each tested area, these bounds agree with the row/column endpoint
value. This finite observation is not promoted to a universal identity for
all rectangles. Finite-s scans at s=2,3,4,5,6,8,10,15,20,30,50,100 gave
weaker necessary bounds. Calibration: area six took about 0.005 seconds,
area twelve about 1.1 seconds, area sixteen about 26 seconds. No larger
character calculation was started without this calibration.

For ν=(3,3), the actual-map certificate subsequently proves the upper
bound exact for every dimension. Its optimal ratio is below 1, and a
positive uniform margin at c=1 is proved in `area6_exact_family.md`.
Other rectangles remain upper-bound-only unless a separate actual-map
certificate is explicitly supplied.

## Nonrectangular selected-corner extension

Let ν be any partition of D, and λ=ν minus a specified removable corner of
content c. Put κ=D f^λ/f^ν. Whenever s makes n=κs-c an integer and n>=5s,
the same stacked tester is square and full noncommutative rank.

There need not be a unique-corner quotient formula for its scalar rank.
Instead decompose S_ν(L direct_sum H) and
L tensor S_λ(L direct_sum H), with dim L=s and dim H=n-s. Their common
isotypic multiplicities give a scalar-rank upper bound. The marked rank is
at most B/s, so the general gate estimate G<=ρ+r implies that the limiting
normalized gate is at most this normalized scalar-rank upper bound.

`general_stacked_scan.py` applies this bound jointly with the K_{2;5}
character upper bound. It scanned every selected corner with D<=9 and
κ>5: 39 candidates, in about 1.2 seconds. No bound exceeded the rectangular
endpoint at the same maximum degree; the largest was approximately 0.924323.
For example ν=(4,4,1), λ=(4,3,1) has κ=15/2 and the computed necessary bound
approximately 0.844324. These remain one-sided bounds, not exclusions of
the true families.

## A separate restriction attempt that was too weak

`restricted_pieri.py` considers unstacked higher-dimensional plateau
representations, restricts their coefficient directions to five, and uses
GL_5 times GL_(n-5) common-type rank bounds. The full reductive branching
was reconstructed from iterated GL_1 weights by the Weyl alternant formula;
complete representation dimensions were checked.

For GL_7 plateaus (2p+1,2p+1,2p+1,p,0,0,0), this upper bound leaves a
normalized surplus of order one while the scalar-rank deficit tends to
zero. It is far too weak to improve the GL_5 quadratic comparison. The
files `restriction_k3_p*.json` record this unsuccessful route; no exact
rank is inferred from those upper bounds.

## Sources

The single-cell image rules and conventions come from Wu,
arXiv:2405.05895, saved in literature. The distinction between common modules
and actual multiple-summand maps is reinforced by Sam–Weyman, *Pieri
resolutions for classical groups*, Remark 2.15, arXiv:0907.4505v5; that PDF
is saved as `literature/sam_weyman_2011_pieri_resolutions.pdf`.
No additional packages were installed.

## Additional calibrated checks, 2 November

The nonrectangular character-bound scan was extended from degree 9 to 12.
The same script completed degrees 9,10,11,12 at approximately 1.1,4.4,14.6,
49.0 seconds, respectively. It covered 194 corner choices with κ>5.
No recorded necessary-ratio lower bound improved the row/rectangle/exterior
endpoint of the same degree. The maximum was 0.9950610423 at degree 12.
These remain upper bounds on responses, so this scan does not exclude a
rank drop in a common representation multiplicity map. Complete rational
results are in `general_stacked_degree_12.json`.

As a small actual-map follow-up, `two_row_weight_probe.py --a 4 --max-length 2`
checked all 278 common natural labels whose W partition has length at most
two for S_(4,3)->S_(4,4). Every modular rank saturated its theoretical
weight-space upper bound, in 3.1 seconds; the largest block had 1292 rows
and 2036 columns. Results are in `area8_weight_length2.json`. This partial
probe supports saturation only for those labels. It is not an all-size
rank certificate for the area-eight family and is not used to claim an
exact general response. The area-six all-label certificate remains the
completed exact result.
