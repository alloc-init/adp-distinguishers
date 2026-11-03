# Commutative modulo an invariant defect: a shared-interface exclusion

2 November 2026. Proved over every characteristic, with ranks interpreted
over the algebraic closure as elsewhere in this repository.

Let R be a full-nc-rank N-by-N matrix space, and P(t) an irreducible
polynomial or rational spanning curve of actual rank r. Suppose W is a
common invariant subspace for R, of dimension w, and all induced
commutators vanish on V/W. Equivalently, the quotient matrices commute.
Then

    N<=r+w.                                               (1)

This applies to arbitrary coefficient subspaces; R need not be an
associative algebra or a Lie algebra.

Choose coordinates respecting W. Every member of R is block upper
triangular. The quotient block must have full nc rank N-w: an invertible
blowup of the full upper-triangular matrix has invertible diagonal blocks.
Commuting matrices over an algebraic closure are simultaneously triangular.
Their quotient diagonal entries are linear functions ell_i of the common
coefficient space. Every ell_i is nonzero, since a zero diagonal functional
would make every quotient blowup singular. Since P(t) spans the entire
coefficient space, each ell_i(P(t)) is a nonzero rational function. Their
finite product is nonzero, so the generic quotient mark has rank N-w.
The original mark has at least that rank, proving (1).

If w<=omega, where omega is maximum commutator rank, then

    N<=r+omega<2r+omega

for a nonzero curve. Thus this structural class cannot furnish a matrix
space with N>2r+omega. More generally the same exclusion holds when
w<=omega+r.

The important hypothesis is invariance of W. A small maximum rank of each
individual commutator does not by itself bound the dimension of their
common image span or make it invariant. No such implication is asserted.
The smallest invariant subspace containing all commutator images may be
large. This is the remaining obstruction to converting (1) into a bound
involving omega alone.

A consequence covers finite-dimensional associative coefficient algebras:
one may use their commutator-generated invariant ideal W. It also covers
nonclosed coefficient subspaces lying in an algebra whose quotient by a
small invariant defect is commutative. A curve of small rank cannot span
such a space with full nc rank unless that defect is large.
