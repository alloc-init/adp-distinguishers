# Two checked diagonal padding masks for the noncentral paired family

2 November 2026. Independent checks requested by the parent for the
survivors in `../new_graded_families/noncentral_pair_screen.json`.
Both masks below give padding **lower** bounds. Neither improves the
existing lower bound on the surviving a=1 window.

After particle-hole identification, a site has an exterior V coordinate
and W coordinate. The even operator eta_i replaces W_i by V_i, killing
the empty and doubly occupied states. The eta_i commute and square to
zero. In the sector with a V particles and a+1 W particles, there are
k=2a+1−2ell active sites and ell double sites, with multiplicity
binom(n,k)binom(n−k,ell). The active V occupancy is (k−1)/2.

## Rank-one padding/outer coefficient at each site

Choose coefficient f_i tensor e_i at site i, with f_i in F^5 and
independent outer e_i. Let outer and V occupancies at a site be epsilon_i
and v_i. Their difference is preserved by the padding operator.
Difference +1 or −1 freezes a site. Difference zero gives an active
two-state space (0,0)→(1,1). The outer exterior sign makes the raising
operators on these remaining sites anticommute; the even eta_i introduce
no extra sign. Frozen plus sites merely rescale the f_i by fixed signs.

Thus each frozen pattern reduces to

    sum_i f_i wedge tensor z_i wedge:
       Lambda^2 F^5 tensor Lambda^u F^h
       → Lambda^3 F^5 tensor Lambda^(u+1) F^h.

For r=min(5,h), split the pairing into r paired directions and spectators.
Exterior symplectic Lefschetz gives the exact rank

    P(h,u)=sum_(a,b) binom(5−r,a)binom(h−r,b)
          min{binom(r,2−a)binom(r,u−b),
              binom(r,3−a)binom(r,u+1−b)}.

At fixed outer degree j and V occupancy v the local rank is

    R(k,j,v)=sum_u binom(k,j−u)binom(k−j+u,v−u)
                   P(k−j−v+2u,u).

Out-of-range binomials vanish. `paired_padding_audit.py` independently
builds signed integer matrices for k=1,3 and checks the formula. It also
records the k=5,7 binomial profiles. These checks agree, but the resulting
lower witness was weaker than the existing response bound.

## Three independent outer directions at each site

Restrict the padding F^5 to its first three directions. For each site i
take a separate three-dimensional outer block and choose

    D=sum_(i,c=0,1,2) (f_c wedge) tensor(e_(i,c) wedge) tensor eta_i.

The scalar fermion sign of eta_i is absorbed by the site basis; only the
padding and outer exterior insertion signs remain. Two sets of weights
are conserved:

    delta_i=outer degree in site i−V occupancy at i,
    kappa_c=padding occupancy of color c−total outer occupancy of color c.

These split the local matrices into small integral blocks. The script
`paired_rank3_site.py` computes their rational ranks and independently
checks the same ranks modulo 1009. All required nonzero minor bounds
are below 2^35, so the ranks transfer to the intended characteristic.

Padding active degrees 0,1,2 contribute with multiplicities 1,2,1 from
the two unused padding directions. The resulting profiles, indexed by
the active outer degree j, are

    k=1: [10,24,10,0],
    k=3: [30,264,996,2142,2784,2142,996,264,30,0].

The full computation takes about 0.27 seconds and never constructs a
large tester matrix. For m=2p+1 let

    X_k(p)=sum_j profile_k(j)binom(m−3k,p−j).

For a=1 this proves

    tau≥binom(n,3)X_3(p)+n(n−1)X_1(p).                 (1)

Compared with the existing lower bound t_p n binom(n,2), the ratio is

    [X_3(p)/3+(2X_1(p)−2X_3(p)/3)/n]/t_p.             (2)

It is affine in 1/n, so exact endpoint checks control every surviving
integer interval. `paired_rank3_window_comparison.json` checks all a=1
windows p=13,...,28. The maximum ratio in (2) is only 0.911241, below one.
Thus this new mask does not eliminate any additional survivor.

Reproduction:

    research_log/pass_001/audit_extensions/.venv/bin/python research_log/pass_005/new_quiver_families/paired_padding_audit.py
    python3 research_log/pass_005/new_quiver_families/paired_rank3_site.py

The second command also regenerates the exact endpoint comparison from
the retained paired-family survivor windows. These two masks alone leave
the full rank-five coefficient problem unresolved. The subsequent
`paired_rank5_exclusion.md` supplies a different certified calculation
for that mask and excludes the entire a=1 paired family.
