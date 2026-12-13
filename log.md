# Discovery log — 2026-12-13

Read the Frontier statement, Golay and cyclic-code issue summaries. Tested
parity/weight-enumerator relaxations and a floating search over Clifford
rotations and binary postselections through 30 leaves. The latter approached
the input fidelity from below. Iterating convex closure suggested sequences
near zero row mass. Adding a pair of auxiliary zero-row-sum rays with first
entry +/-1/14 closed the search at noise 3/8. Used SciPy linear programming
to select sparse supports and SymPy to solve the corresponding systems
exactly. Stored all conic identities, not LP tolerances, in `cone.json`.
The independent standard-library checker enumerates every pair afresh.
Extended to the four-leg maximally entangled tensor by a separate orbit
reduction, line-mixture test and 1,338 further conic identities. The verifier
checks the additional momentum reflection required by the input convention.
