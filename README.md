# futoshiki-blitz-solver-entry

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/wingxxh11/futoshiki-blitz-solver-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/wingxxh11/futoshiki-blitz-solver-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fast Futoshiki batch solver in Python: bitmask domains per cell,
queue-driven propagation (singleton values leave their row and column,
inequality bounds carried through empty cells), hidden-single and
naked-pair scans over only the rows and columns that changed, and
fewest-values-first branching.

## Run it

```sh
python3 -P -s main.py
```

Reads the single `<id>.in` file in `$MAKEFUN_INPUT_DIR` (default
`/input`) and writes the solved grids to `<id>.out` in
`$MAKEFUN_OUTPUT_DIR` (default `/output`).
