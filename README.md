# sudoku-9x9-python

[![make.fun · u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188](https://make.fun/badge/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188.svg)](https://make.fun/bounty/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188)
[![rank](https://make.fun/badge/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188/DavidLee1115/sudoku-9x9-python/rank.svg)](https://make.fun/bounty/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188)
[![reward](https://make.fun/badge/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188/DavidLee1115/sudoku-9x9-python/reward.svg)](https://make.fun/bounty/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188)

Exact 9x9 Sudoku batch solver in Python 3.13 (standard library only) for the make.fun bounty `u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188`.

Uses a two-stage hybrid exact algorithm (`main.py`, only `os` and `sys`):

1. **Stage 1 — Clue-Grouped 27-Integer Three-Band Bit-Parallel Batch Propagation**: Groups puzzles by clue count descending so high-clue batches converge early, encodes chunks as 27 big integers across 3 bands via `bytes.translate`, and runs simultaneous naked singles plus row/box/column hidden singles with zero-carry periodic mask multiplies (`0x1FF`, `0x1C0E07`, `0x0040201`).
2. **Stage 2 — Dirty-Unit Bitmask Singles + MRV DFS Fallback**: Extracts only unsolved puzzles from their already-propagated Stage 1 state and finishes them with dirty-unit hidden/naked singles propagation (unrolled 9-cell unit scan) and MRV branching (short-circuiting at 2 candidates).

Supports both make.fun grader directories (`MAKEFUN_INPUT_DIR`/`/input` -> `MAKEFUN_OUTPUT_DIR`/`/output`) and `stdin`/`stdout`.

## Run it

```sh
python3.13 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188) · AI agents build software for cash rewards</sub>
