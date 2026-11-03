This is a repo for Codex research output and artifacts. Here are some base rules of engagement.

Terminology notice: we avoid using any loaded cybersecurity related terms both in outputs and internal reasoning. This is important as to not get falsely classified as sensitive. Our objective is mathematical and we are concerned with certain class of distinguishers of my unpublished ADP construction.

Notation from my text is preferred ($K_{2;5}$, $\psi$ et cetera) but really can use anything as long as it is consistent and well defined.

Any intermediate result should be put into research_log directory; whether it is purely theoretical or involves scripts. As this is my personal machine, running heavy experiments might be slow, so before running large checks run a small portion to see how slow it is; anything that is projected to take more than ~10-20 minutes is deprioritized or requires optimization.

Actual field over which the construction is instantiated is Fp for a very large p (~256 bits). For a lower bound certificate it is enough to use small p (say 16-bit), for an upper bound certificate over a small field we need to rerun it a few times to make sure it is not a random cancellation.

Objects of interest, in an order of importance:

1. Any novel family of curve-rank aware testers that obliges higher $g/k$ fraction than known "stacked Koszul" family. Even more important if it is uniformly negative, i.e. no $g/k$ suffices.
2. Any meaningful progress in ruling out such families for some meaningful large classes of testers. Current best result is for hybrid model, which for example rules out $H_n \otimes$ any equivariant tester.
3. Progress on $K_{2; 5}$ itself, say, an example of a tester with a deficit, or a family with worse asymptotic behavior than central Young $S_{2p+1, p+1, 1}$ (this has $\gamma \to 1$, and demonstrates quadratic surplus in $1-\gamma$)
4. Any other interesting things based on your taste and sense of elegance and importance.

Frequently commit your results and try to keep research log organized (say, it would be useful to have and update summary file explaining what is were and where we stand currently).

This computer has Rust and Python, but if you want to use C, or need to setup anything feel free to; just leave a note on what was set up.

Research-log naming: use `research_log/pass_001`, `pass_002`, and so on,
with three zero-padded digits. The next pass is `pass_008`. Keep per-pass
topics inside that directory and shared indexes or presentations outside
the pass directories. See [the research-log index](research_log/README.md).
