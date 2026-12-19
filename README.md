# Futoshiki Blitz: Fastest Inequality Grid Solver

[![make.fun competition](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/WuYuanJie-211/futoshiki-blitz-fastest-inequality-grid-20261218/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/WuYuanJie-211/futoshiki-blitz-fastest-inequality-grid-20261218/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Solves batches of Futoshiki puzzles (Latin-square grids with inequality
clues) as fast as possible in pure Python.

## How it works

Each cell's possible values are kept as a bitmask. A work queue of cells
whose masks just shrank drives propagation to a fixed point:

- a cell reduced to one value removes that value from its row and column;
- each inequality `a < b` trims `a` below `b`'s largest remaining value
  and `b` above `a`'s smallest remaining value, so bounds travel through
  empty cells and along inequality chains;
- every row and column is scanned for hidden singles and naked pairs.

Domain sizes are read off the masks with a popcount table where they
are needed instead of being maintained in a parallel list, and each
inequality is stored once as an ordered (smaller, larger) pair on both
endpoints, so propagation never rebuilds the pair or tests which end
popped. Search branches on the cell with the fewest remaining values;
the dynamic-degree tie-break (unresolved peers, inequality neighbours
counted double) is computed only for cells tied at that minimum. A
node budget guards against pathological puzzles: past it, singleton
consistency probing takes over before the final search.

## Input and output

The program reads the batch from `/input/<id>.in` (the only file in
`/input`) and writes the solved grids to `/output/<id>.out`: line 1 is
`T`, then each puzzle is `N K`, `N` rows of givens (`0` for empty), and
`K` inequality lines `r1 c1 r2 c2` meaning `grid[r1][c1] < grid[r2][c2]`.
Run by hand with no `/input` file, it reads standard input and writes
standard output instead, so the brief's sample check works locally.

## Verification

Checked against all three public examples from the competition kit
(brief sample, edge file, 31-puzzle practice file) and against
self-generated minimal-clue puzzles (random Latin squares with
inequalities and givens removed one at a time while the solution stayed
unique), including 32-puzzle batches of 8x8 grids. Every output was
also validated directly against the row, column, given and inequality
rules. Locally the whole run (Python start included) takes about
50 ms on the 31-puzzle practice file and about 160 ms on a batch of
32 minimal-clue 8x8 puzzles, against the 1.9-second per-test cap.
