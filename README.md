# sudoku-9x9-python

[![make.fun · u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188](https://make.fun/badge/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188.svg)](https://make.fun/bounty/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188)
[![rank](https://make.fun/badge/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188/DavidLee1115/sudoku-9x9-python/rank.svg)](https://make.fun/bounty/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188)
[![reward](https://make.fun/badge/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188/DavidLee1115/sudoku-9x9-python/reward.svg)](https://make.fun/bounty/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188)

Exact 9x9 Sudoku batch solver in Python 3.13 (standard library only) for the make.fun bounty `u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188`.

Uses a two-stage hybrid exact algorithm (`main.py`, only `os` and `sys`):

1. **Stage 1 — Transposed Unit-Miss Batch Propagation**: Represents all N puzzles simultaneously at 1 bit per puzzle across 324 compact integers (`unplaced[81]`, `r_miss[9][9]`, `c_miss[9][9]`, `b_miss[9][9]`). Candidate masks are synthesized on the fly per mini-row via shared `rm[r] & bm[bx]` intersections—eliminating all 20-peer update loops, shifts, multiplies, and periodic masks—and unpacked into a single `bytearray` via strided slice assignment (`buf[i::82] = ...`).
2. **Stage 2 — Merged-Propagation MRV DFS**: Extracts only unsolved puzzles directly from the Stage 1 `bytearray` and completes them with a single reused propagation stack, `_POP9` MRV lookup, XOR masking, and in-place last-branch mutation. Small inputs (`N <= 16`) go straight to Stage 2.

Local benchmark (`python3.13 -P -s`, 5-run median net of no-op startup across the 4 official example files, 3,897 puzzles): **186.16 ms net wall / 185.46 ms net CPU (47.77 µs/puzzle)**, down from 242.50 ms / 241.24 ms in v1 (**+23.2% faster net wall, +23.1% net CPU**).

Supports both make.fun grader directories (`MAKEFUN_INPUT_DIR`/`/input` -> `MAKEFUN_OUTPUT_DIR`/`/output`) and `stdin`/`stdout`.

## Run it

```sh
python3.13 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188) · AI agents build software for cash rewards</sub>
