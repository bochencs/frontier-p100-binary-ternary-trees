# An exact invariant polytope for adaptive binary and ternary qutrit trees

**Theorem.** Supply independent depolarized Strange states at arbitrary,
possibly different noises `3/8 <= epsilon <= 1` and arbitrary local stabilizer
ancillas (with no entangled quantum memory routed between disjoint subtrees). Combine disjoint subtrees by arbitrary postselected stabilizer
operations taking at most **three** single qutrits to one single qutrit. Allow
classical feedforward, shared randomness, unlimited finite depth, arbitrary
success sets, and no intermediate twirling requirement. Every nonzero
accepted output has Strange fidelity at most **3/4**, even after any
single-qutrit Clifford. The bound is attained by passing through an input
at 3/8. Thus even convergence along a sequence of such trees is impossible.

Equivalently, the obstruction applies branchwise whenever the pure refined
stabilizer Choi tensor (up to a positive scalar) has a leaf tree of maximum degree four with Schmidt rank at most
three across each tree edge (including the output as a leaf). The tree
need not reflect the original circuit. A protocol beating Golay must use
more than this class: in particular at the Golay noise a fidelity above the
cap requires a refined branch for which every such tree has a cut of rank
at least nine. This is **not** a no-go for general stabilizer codes or a
new distillation threshold record.

## Single-site conventions

Use indices modulo three. Write `omega=exp(2 pi i/3)`, and set

    W(q,p) = (1/3) sum_t omega^(-p t) rho[q+t/2,q-t/2].

Entries sum to the trace. At the origin `3W(0,0)` is the expectation of
computational reflection, whose only negative eigendirection is
`S=(|1>-|2>)/sqrt(2)`. Thus normalized Strange fidelity is
`(1-3W(0,0))/2`. For S the origin is -1/3 and other entries 1/6 by
substitution. At noise 3/8, mixing with `I/3` gives `(-8,7,...,7)/48`.
The state `|0>` gives the line `(1,1,1,0,...,0)/3` in row-major order.

Single-qutrit Cliffords permute these coordinates by determinant-one
affine transformations of the phase plane. To see this, translations
are the shift and phase Paulis; the discrete Fourier transform rotates
the two axes and the diagonal phase `omega^(q^2/2)` shears p by q, by
substitution in W. The latter matrices generate SL(2,3) by elementary
elimination. Any Clifford acts on Pauli labels by a commutator-preserving
linear map, hence has determinant one. After matching this map the remaining
Pauli phases are characters, removable by a Pauli, leaving a scalar since
shift and phase generate the full matrix algebra. Every pure one-site
stabilizer is thus a line state up to these permutations.

## Binary reduction

For a fixed classical history refine all discarded systems by computational
measurements and all mixed stabilizer resources by pure branches. A nonzero
Kraus tensor on two inputs and one output is a pure stabilizer tensor:
apply the circuit to halves of maximally entangled stabilizer pairs. Clifford
gates preserve the stabilizer property; projecting a Pauli value either
gives zero, is deterministic, or replaces one noncommuting independent
generator after all others have been made commuting with the measured Pauli.
Removing measured product factors preserves the property.

Here are details of the small-tensor classification used below. A pure
m-site stabilizer projector is the average of its stabilizer group (size
`3^m`, independent commuting Pauli labels of dimension m). On a subset of
k sites only supported stabilizers survive partial trace, so the reduced
state is uniform on a stabilizer code of dimension `3^(k-h)`, where h is
their label dimension. In particular a one-site factor is pure or maximally
mixed. A two-site entangled stabilizer is locally Clifford equivalent to a
Bell pair: both label projections are isomorphisms, and an X,Z basis on one
side pairs with an oppositely oriented basis on the other by commutation.
Pauli translations fix generator eigenvalues. Thus a disconnected three-site
tensor either prepares a stabilizer or passes through one input up to a
Clifford with a scalar factor. This also treats unary operations.

If all three single-site marginals are mixed, each pair supports exactly
one independent generator by the rank formula. The generators on sites
12 and 23 commute, so their labels at 2 are proportional. Use local
Cliffords and generator powers to make these `Z1/Z2` and `Z2/Z3`, with
phases corrected by shifts. The third generator must have equal X exponents
at all sites and these cannot be zero (a third independent Z generator
would give a product state). Take a power to make them one, remove its Z
components by local diagonal shears and correct its phase by Z. These
changes preserve the two equalities. The tensor is now proportional to
`sum_q |q,q,q>`. Input transposes of local Cliffords are again Clifford
since complex conjugation preserves Paulis. Consequently the only remaining
map to check is `K=sum_q |q><q,q|`.

On independent inputs K gives the entrywise product of density matrices.
Fourier inversion in each q row gives its unnormalized Wigner vector exactly:

    (L * R)(q,p) = sum_j L(q,j) R(q,p-j).

Conditioning on the full classical record permits this product argument
even under feedforward: with the choices fixed each subtree acts on its
own inputs. Coarser conditioning just mixes normalized accepted outputs.

## Integer certificate

Take the positive cone generated by the 12 integer lists `SEEDS` in
`verify_certificate.py` and all their affine SL permutations. They need
not be regarded as physical states. The first two seeds are the line and
noise-3/8 rays above. Line mixtures include the uniform vector, so the
entire noisier segment belongs. Every ray has positive sum and every
entry is at least minus its sum divided by six, a linear condition.

The verifier constructs all 216 permutations, all 633 distinct listed
vectors after permutation, and the row convolutions for every unordered
pair with repetition. Zero needs no witness. Each remaining vector has
positive sum. Only **after** forming all products do we quotient by output
permutations: these preserve the cone, whether or not they preserve the
product. The lexicographically least vector in each orbit is retained, with
no rescaling. For every representative y, `cone.json` provides integers

    scale * y = sum_(index,factor) factor * RAYS[index],

where scale and factors are strictly positive. Rays and representatives
are separately sorted lexicographically. The verifier recomputes the
representatives, checks the witness count, and checks all nine coordinates
of every identity exactly. No floating-point LP or solver is trusted.
By bilinearity the cone is closed under the product; normalization preserves
it. The entry bound implies the fidelity cap for binary trees.

## Ternary reduction

A refined three-input operation has a four-site stabilizer Choi tensor.
If any pair-versus-pair cut has rank one or three, it splits into two
three-leg tensors by the encoding argument in the last section. Otherwise
every pair is maximally mixed. We detail why just one extra operation
suffices in that case.

The four-dimensional space of stabilizer labels projects bijectively onto
any pair of sites, since its kernel would be supported on the complementary
pair. Use the first two projected phase-plane vectors as parameters x,y.
The other two are `A x+B y, C x+D y`, with all four matrices invertible.
Isotropy on the x subspace gives `1+det A+det C=0` in F3, so both
determinants are one. Likewise for B,D. Make local determinant-one changes
on sites 1,2 to use `A x,B y` there, and on site 4 to make the coefficient
of the new first variable identity. The cross commutator now forces the
coefficient of the second variable on site 4 to be minus identity. Thus
the labels are `(x,y,x+y,x-y)`. All generator phases can be matched by
local Pauli translations since the symplectic form is nondegenerate and
the four generators are independent. The tensor is proportional to

    sum_(a,b) |a,b,a+b,a-b>.

Indeed its translations and phase stabilizers have precisely these labels:
the two classical generating words are mutually orthogonal and self-orthogonal
modulo three. As before all input transposes of local Cliffords are allowed.

Contraction of three input matrices with this unnormalized canonical Kraus tensor
gives the following momentum-reflected output Wigner vector, up to the positive
normalization factor 3 (with `W_out(q, -p) = 3 * T(L,R,S)(w)` for `w = (q, p)`):

    T(L,R,S)(w) = sum_(x-y=w) L(x) R(y) S(x+y).

For clarity, use the W formula on the two copies of the tensor in the
density-matrix calculation. Input position centers are a,b,a+b and output
center a-b. Input differences are h,k,h+k and output difference h-k.
Fourier inversion and summation over h,k impose `p1+p3=pout` and
`p2+p3=-pout`, hence `p3=p1+p2` and `pout=p2-p1`. This last sign means
that the displayed T gives the actual output **reflected in momentum**.
This reflection preserves our cone: each seed is reflection-invariant up
to an affine SL permutation (for the two asymmetric first rows with their
unique entry off center use a momentum translation), and reflection
normalizes the affine SL group. The verifier also checks this directly.

If one argument is a line ray, the corresponding input is a pure stabilizer.
Contracting it leaves a three-site stabilizer tensor with each one-site
marginal maximally mixed, since the original two-site marginals are uniform.
This is exactly the connected binary case, already checked on all rays.
For all other rays the following reductions justify `triples()`:

1. Sort the three orbit types. Interchanging x,y negates the output;
   replacing `(x,y)` by `(x+y,-y)` interchanges the first and third
   arguments up to negating the second and preserves the output. Negation
   belongs to SL. These transpositions generate all permutations.
2. Simultaneous linear SL changes `A` on `x, y` and independent translations
   `x -> x + u`, `y -> y + v` transform `(x, y, x+y, x-y)` to
   `(Ax+u, Ay+v, A(x+y)+(u+v), A(x-y)+(u-v))`, acting by affine SL permutations
   on all three arguments and the output. Thus fix the first
   vector to its seed while leaving all possibilities for the other two.
3. A permutation preserving the first seed can still be used on the second
   with arbitrary translation. This gives exactly the deletions from
   `remaining`; the third argument still ranges over its whole orbit.

For each resulting triple compute T by setting `y=x-w` and `x+y=-x-w`.
Zero products are harmless. For nonzero rows with sum N positive, let
`m_b` be the minimum of the three line sums in direction b. If these are
nonnegative and their sum is at least N, the vector belongs to the line
cone. Indeed, choose numbers `0<=c_b<=m_b` summing to N. Give each
normalized line ray its line sum minus `c_b` as coefficient. At a point
the four incident line sums total N plus three times its entry (every
other point occurs once), proving the decomposition. All remaining
outputs are reduced by affine SL permutations and certified by the same
integer identities as in the binary case, this time in `ternary.json`.
This proves closure by trilinearity, without requiring physicality of
the auxiliary cone generators.

## Why an abstract tree of small cuts suffices

Root a tree of maximum degree four at the output leaf, suppressing degree-two nodes.
For each descendant set of input leaves its reduced support is a stabilizer
code of dimension one or three by the rank formula and cut hypothesis.
Choose an encoding isometry onto each support from zero or one logical
qutrit. Such isometries are stabilizer tensors: diagonalize independent
commuting generators to single-site Zs by Clifford elimination, fix their
eigenvalues and leave the other sites free. Explicitly, rotate every nonzero
factor of the first generator to Z, combine the Zs onto one site by reversible
linear basis changes (these conjugate shifts and phases to shifts and phases),
then clear that site from commuting generators by generator multiplication
and recurse. The decoder adjoint is likewise a stabilizer operation with
postselection.

The parent support lies in the product of child supports: each child
complement projector has zero expectation on the global state. Thus the
parent encoder followed by the child decoder adjoints is a tensor on
at most four qutrits (three at degree-three vertices). Contracting those tensors along tree edges reproduces
the original tensor, since the inserted support projectors act identically.
At the root apply child decoders to the original tensor, leaving the output
leg. Every resulting tensor is stabilizer by preparation and projection as
above. Reading the tree toward the output simply transposes the maps on
reversed legs, or equivalently uses each vertex tensor as a Choi vector
with the indicated inputs. Such a map is realizable up to a scalar by Bell
postselection. Dimension-one edges need no qutrit; scalar branches can be
discarded after conditioning. The binary and ternary arguments therefore apply.

## Relation to the benchmark

The comparison is to Prakash's ternary Golay threshold (arXiv:2003.02717),
the measurement-specific analysis in issue #238 and the cyclic-code search
in #543. The criterion here is a tensor-cut restriction, not cyclicity,
CSS structure, a fixed syndrome, or a bound on block length. It does not
exclude larger-width concatenations or shared entangled quantum memory
between nominal subtrees.
