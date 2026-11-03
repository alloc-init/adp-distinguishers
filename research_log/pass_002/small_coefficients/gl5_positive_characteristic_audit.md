# Independent audit of the explicit GL5 characteristic bound

2 November 2026. Reviewed the complete proof in
../young_and_stacked/gl5_plateau_positive_characteristic.md and
Theorem 2 / Corollary 3 in the downloaded Schwein notes. The claim
passes: for the plateau parameter $p\ge2$, characteristic
$\ell>5p+5$ suffices for all three exact rank formulas
$\psi,\rho,\tau$, and therefore for the actual gate formula.

The main field-dependent steps check as follows.

1. For the convention that $\mathbb P(S)$ parametrizes lines,
   $\omega_\pi=\mathcal O(-3)\otimes\det S^*$.
   With $a=p+3-j$, relative Serre duality first gives
   $(\operatorname{Sym}^aS^*)^*\otimes\det S$.
   This is the divided power $\Gamma^aS\otimes\det S$ in general.
   Here $0\le a\le p+3<\ell$, so the factorial comparison with
   $\operatorname{Sym}^aS$ is invertible. Multiplication by a section
   induces a nonzero contraction; the potentially relevant integer
   scalars are nonzero in the permitted characteristic.

2. The resulting Grassmannian bundle has dominant shape
   $(2p+1,2p+1,p-2+j)$ and polynomial degree $5p+j<\ell$.
   Its global sections have the usual irreducible character.
   Global generation makes a nonzero fiber contraction visible on
   global sections. The semisimple Pieri rule then identifies the
   map uniquely up to a nonzero scalar. Thus the five-section
   exact complex computes the actual exterior response, not merely
   an alternating dimension expression for unrelated maps.

3. On the one-section divisor, with tautological line $L_0$ and
   rank-two bundle $R$, one has
   $\det S^*=L_0^*\otimes\det R^*$.
   Therefore the restriction of $B_3$ is
   $\mathcal O_{\mathbb P^3}(p-1)\otimes(\det R^*)^{2p+2}$.
   Relative dominant vanishing pushes this to
   $\mathcal O(p-1)\otimes S_{(h,h)}(Q_{\mathbb P^3}^*\oplus1)$,
   $h=2p+2$.
   Its branching has degree $2h=4p+4<\ell$, so the stated
   direct-sum decomposition remains valid.

4. For the $j$-th summand, the shifted weight is
   $(p+2,2p+4,2p+3-j,0)$.
   Its spread is $2p+4<\ell$ for every $0\le j\le2p+2$.
   Sorting puts the weight in the bottom alcove covered by Schwein's
   theorem. There are two inversions for $j<p+1$, one repeated
   coordinate for $j=p+1$, and one inversion for $j\ge p+2$.
   Exactly the latter terms contribute to $H^1$, with weights
   $(2p+1,p,2p+2-j,0)$.
   The long exact sequence of the single-section divisor identifies
   this $H^1$ with the marked-map kernel as claimed.

5. The nc-rank argument uses the unique largest source subspace
   maximizing $\dim A-\dim\mathcal T(A)$. Supermodularity makes it
   group invariant, and irreducibility of both source and target
   excludes positive deficiency. It needs no characteristic-zero
   metric argument.

The stated bound is sufficient, not claimed optimal. It applies to
the nonzero geometric Pieri map in the indicated field; it does not
protect an integral model multiplied by a scalar divisible by
$\ell$. Nor does it justify taking $p\to\infty$ with $\ell$ fixed.
No numerical modular experiments were needed for this audit.
