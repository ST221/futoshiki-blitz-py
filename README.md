# futoshiki-blitz-py

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/ST221/futoshiki-blitz-py/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/ST221/futoshiki-blitz-py/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast Futoshiki solver in plain Python (standard library only). Futoshiki is an
N×N Latin square (every row and column holds 1..N once) with some given numbers
and `<` clues between side-by-side cells.

## Run it

```sh
mkdir -p in out && cp puzzles.in in/
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 -P -s main.py
```

Each `<id>.in` in the input folder (default `/input`) becomes `<id>.out` in the
output folder (default `/output`). Input: `T`, then per puzzle `N K`, `N` rows of
`N` numbers (0 = empty) and `K` lines `r1 c1 r2 c2` meaning
`grid[r1][c1] < grid[r2][c2]`. With no input folder it reads standard input and
prints the grids, so `python3 main.py < sample.txt` works too.

## How it works

- **Domains as bitmasks:** bit `v-1` of a cell's mask means value `v` is still possible.
- **Queue-driven propagation:** a cell that shrinks is queued; a single value leaves
  its row and column; each `<` clue keeps the larger cell above the smaller one's
  minimum and the smaller cell below the larger one's maximum, so bounds run along
  whole chains of clues.
- **Hidden singles:** a value with one place left in a row or column goes there; a
  value with no place left is a contradiction.
- **Search:** branch on the open cell with the smallest domain size divided by a
  weight that starts at the cell's clue count and grows whenever a value tried on
  that cell fails at once, so the search learns where the puzzle is tight.
