# Rarest-Element Branching: Exact Minimum Cover in Bitmasks

[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/chaidir63/set-cover-blitz-dec28/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/chaidir63/set-cover-blitz-dec28/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover for batches of instances (universe up to 40
elements, up to 64 subsets each), in pure Python standard library.
Answers the fewest subsets covering the universe, or `-1` when some
element is in no subset.

**How it works:** subsets become integer bitmasks; duplicates and
dominated subsets are dropped, essential subsets are forced, and
redundant elements are removed. Greedy covers (plain and seeded from
the largest subsets) give an upper bound. Lower bounds come from a
size-sum bound, a packing bound (elements no two of which share a
subset), and primal-dual water-filling: dual-feasible element weights
(every subset's weights sum to at most 1) whose ceiling over the
still-uncovered elements bounds any cover, evaluated through 8-bit
chunk tables. Iterative-deepening DFS from the lower bound branches
on the uncovered element with the fewest covering subsets, pruning
with all three bounds and a memo of proven-failed uncovered masks.

**File I/O:** reads the single `/input/<id>.in` file (or
`$MAKEFUN_INPUT_DIR`) and writes `/output/<id>.out` (or
`$MAKEFUN_OUTPUT_DIR`). Stdin/stdout fallback for local testing.

## Run

```sh
python3 -P -s main.py
```
