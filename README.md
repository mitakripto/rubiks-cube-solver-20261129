# Rubik's Cube Solver

A solver for make.fun's "Build the best Rubik's Cube solver" bounty
(`rubiks-cube-solver-01-run-20261129`). One self-contained program, `main.ts`
(Node 22, no dependencies), reads each `/input/<id>/cube.txt` facelet string and
writes a solution in half-turn metric to `/output/<id>/solution.txt`, for the
whole set of 10 cubes in one deterministic run.

## How it works

- **Geometric cube model.** Cubies are positions plus 3×3 rotation matrices.
  The facelet parser, the move definitions and the solution verifier are all
  derived from that single model, so they cannot disagree.
- **Two-phase search.** Herbert Kociemba's two-phase algorithm: phase 1 drives
  the cube into the subgroup ⟨U, D, R2, F2, L2, B2⟩, phase 2 finishes inside it.
  Coordinates (twist, flip, FRtoBR, URFtoDLF, URtoDF) and their move and pruning
  tables are built at startup from representative states.
- **Many viewpoints.** The same search runs from all 24 rotations of the cube
  and on the inverse cube, each with a fixed node budget; the shortest
  *verified* solution wins. Budgets are counted in search nodes, never clocks,
  so two runs write byte-identical output.
- **G1 sandwich with a meet-in-the-middle finish.** At startup the solver
  tabulates every subgroup state within 6 moves of solved (148,907 states),
  keyed by its phase-2 coordinates. The phase-1 search then finishes the
  moment it lands on one of those states, and a short phase-2 walk from each
  phase-1 leaf reaches still more of them. This is the route that finds the
  shortest solutions: it runs first, from each cube axis and the inverse cube,
  with the two-phase portfolio as backstop.

On the kit's practice set this scores **713,591 / 1,000,000** (house two-phase
baseline: 564,967), solving all 10 cubes in 16–20 moves, in about 35 seconds
of the allowed 60.

## Attribution

The two-phase algorithm is Herbert Kociemba's; the coordinate definitions
follow the classic cubejs formulation of it. The implementation here is
original: the geometric model, table construction and search were written for
this entry. MIT licensed — see `LICENSE`.
