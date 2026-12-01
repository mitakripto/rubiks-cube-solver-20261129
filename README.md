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
- **G1 sandwich with a meet-in-the-middle finish.** At startup the solver
  tabulates every subgroup state within 6 moves of solved (148,907 states),
  keyed by its phase-2 coordinates. The phase-1 search then finishes the
  moment it lands on one of those states, and a short phase-2 walk from each
  phase-1 leaf reaches still more of them.
- **Symmetry orbit lookups.** Each phase-1 arrival is also looked up under
  all 8 proper rotations that preserve the U/D axis: the arrival state is
  conjugated by each symmetry and the (shorter) tail found there is mapped
  back. The symmetries are derived from the geometric model itself, as
  active rotations of the solved cube.
- **Exact joint bounds.** Besides the classic slice/flip and slice/twist
  pruning tables, phase 1 uses a joint (twist, flip) table with the exact
  distance to the oriented state (4,478,976 entries), and a (FRtoBR, twist)
  table (25,981,560 entries) giving the exact distance to the *set* of
  states with the slice home and twist zero — built multi-source from all
  24 slice permutations, which is what makes it an admissible phase-1
  bound. Taking the max of the exact subproblem distances cuts the
  cap-13 search tree roughly three-fold on hard cubes.
- **A WebAssembly search core.** The phase-1 enumeration, the arrival
  handling and every table build (pruning BFSs and the meet-in-the-middle
  table) run in a small embedded WASM module whose tables and cubie states
  live in raw linear memory — no managed arrays in the hot path. The host
  builds only the coordinate move tables and hands them over.
- **Portfolio order.** Cap-12 sandwich stages on the cube and its inverse,
  cap-12 axis views, then a cap-13 sweep over all six axis/inverse views
  for stubborn cubes, with an early stop as soon as a stage finds a
  16-move solution. Per-cube and global node caps keep one hard cube from
  starving the rest; the classic two-phase portfolio remains as a backstop.
  If the whole portfolio finishes cheaply (<= 380M nodes), one gated
  cap-14 shot is spent on the worst remaining cube — on this practice set
  that shot is worth a further 12,422 points when it fires (823,605).
  Stage budgets were trimmed against per-stage measurements so that every
  winning call keeps its proven headroom while hopeless calls cost less:
  the practice total is 594.6M search nodes. Budgets are counted in
  search nodes, never clocks, so two runs write byte-identical output.

On the kit's practice set this scores **811,183 / 1,000,000** (house two-phase
baseline: 564,967), solving all 10 cubes in 15–20 moves. Eight cubes are
solved at their proven optimum; the deepest searches run at a phase-1 cap
of 13 instead of 12, which is where the remaining wins were hiding.

## Attribution

The two-phase algorithm is Herbert Kociemba's; the coordinate definitions
follow the classic cubejs formulation of it. The implementation here is
original: the geometric model, table construction and search were written for
this entry. MIT licensed — see `LICENSE`.

## v7c (2026-11-30)

v6 portfolio plus a two-shot cap-14 desperation stage (gate 620M nodes): shot 1 is the proven axis-1 hunt (172.7M nodes), shot 2 an inverse hunt (stopAt = best - 1). Practice: **835,615** (lengths 16,17,16,15,17,16,16,17,18,17 — i008 and i009 improved to their cap-14 results), 813.8M nodes total, deterministic.

## v8 (2026-11-30)

v6 portfolio plus ONE cap-14 desperation shot (gate 620M nodes; the two-shot v7c reached 813.8M nodes and timed out on the server dev grade). Practice: **823,605** (i008 improved 19 -> 17), 767.3M nodes, deterministic. Server ceiling is now bracketed: 594.6M passes, 813.8M times out; v8 probes 767.3M.

## v9 (2026-11-30)

v6 portfolio plus a cheap-first desperation stage: shot A is an inverse cap-14 hunt (stopAt = best - 1, 120M budget) on the longest cube >= 19 — measured 46.5M nodes for the practice i009 20 -> 18; shot B (only if the run is still <= 520M nodes) is the axis-1 cap-14 hunt. Practice: **823,193**, 641.2M nodes total (v8 at 767.3M timed out on the server; v6 at 594.6M scored), deterministic.

## v11 (2026-11-30)

Defensive hardening of v6 after the server dev grades bracketed the 60 s budget between 594.6M nodes (v6, scored) and 641.2M (v9, timeout): P2 stage ceiling 700M -> 615M nodes (v6s guard-shaped worst case was ~748M), and the desperation stage is now a single inverse cap-14 shot gated at 470M nodes (worst case 590M). Practice output is byte-identical to v6: **811,183** at 594,628,164 nodes.

## v12 (2026-11-30)

Safety-first portfolio after the identical-workload v11 timed out on a slower evening grader: P2 drops its 4th call, the sweep keeps only the ax2i (30M) and ax1 (45M) calls, P4 is removed, and the desperation shot is re-gated to cheap draws. Practice: **793,368** (i006 loses its inverse-sweep win) at 561.6M nodes — a smaller, faster workload than v6 in exchange for score, bought for final-run survival margin.

## v13 (2026-11-30)

Lightest portfolio yet, built after three straight evening-grader timeouts (v9 641M, v11 595M, v12 562M nodes): P2 and P4 removed, the sweep keeps ax2i/ax1/inv under a 320M entry guard. Practice: **746,379** at 492.0M nodes. Submitted as a ceiling probe: if it scores on the degraded evening grader it becomes the safety candidate for the final pin.

## v14 (2026-12-01)

Floor portfolio after v13 (492M nodes) also timed out on the morning grader: P1 trimmed to 14M/10M (stopAt 16), one ax2i-only sweep call under a 250M guard, no P2/P4/desperation. Practice: **718,606** at 294.5M nodes (wall 37.2 s local), deterministic, worst case guard-bounded at ~285M. Last-resort safety-pin candidate: if it scores, it is the safest scored entry we have; if it times out too, the final pin stays v6.

## v15 (2026-12-01)

v14 plus a 3-call P2 stage (the 4th P2 call never won on practice). Practice: **740,829** at 383.1M nodes (v14: 718,606 @ 294.5M). Probe: if it scores on the current grader, it replaces v14 as the pin (better score, still ~110M below the lowest workload that timed out, 492M); if it times out, v14 stays pinned.

## v16 (2026-12-01)

v15 + one gated inverse cap-14 desperation shot (120M budget, stopAt best-1, gate 470M) on the LAST longest cube >= 19. Practice: **752,839** at 429.6M nodes (i009 20 -> 18 at exactly 46.5M, as measured in v7c). Note: the first build targeted the FIRST longest cube (i007, whose 16 is only reachable via the ax2i sweep) and burned the full 120M for nothing — target rule matters. i007 stays 20 in this flow (its sweep win is starved by P2 spend past the 250M sweep guard). If it scores, pin v16 over v15; if timeout, v15 stays pinned.

## v17 (2026-12-01)

v15 + sweep guards raised 250M/280M -> 320M/320M. Practice: **762,879** at 393.2M nodes (i007 20 -> 16 via the ax2i sweep, +10.2M nodes). Diagnosis: i007 starved not by the sweep entry guard but by the in-loop GNODES >= 280M break — its sweep entry sits at 282.7M. If it scores, pin v17 over v15; if timeout, v15 stays pinned.

## v18 (2026-12-01)

v17 portfolio on solverD: the FRT pruning table is built on the C4 (UD-rotation) quotient — a canonical-key table (CANON) plus a BFS over 6.50M canonical cells instead of 25.98M. Verified: node count identical to v17 (393,243,473), practice identical (762,879), init 11.6 s -> 7.6 s (bFR 8.3 s -> 4.2 s). Same score as v17 with ~4 s more wall-clock margin. If it scores, pin v18 over v17.

## v19 (2026-12-01, probe for Wed quota)

v18 + the sweep gains a second call (axis-1 view, 45M) for early cubes only (sweep entry < 200M nodes), sweep guards raised to 400M. Practice: **793,368** at 465.0M nodes (i004 20 -> 15, i007 win preserved), deterministic, init 7.6 s. Server wall estimate ~62 s on the slow grader — a probe for Wed morning fresh quota; pin only if it scores, otherwise v18 stays.
