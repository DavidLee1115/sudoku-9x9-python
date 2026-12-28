"""Exact 9x9 Sudoku solver in pure Python 3.13 (standard library only).

Hybrid architecture:
  - Stage 1 (Transposed unit-miss batch propagation):
      Represents all N puzzles simultaneously with 1 bit per puzzle across
      324 compact integers (unplaced[81] + r_miss[9][9] + c_miss[9][9] +
      b_miss[9][9]). Candidate masks are synthesized on the fly per mini-row
      via shared `rm[r] & bm[bx]` intersections, eliminating all 20-peer update
      loops, shifts, multiplies, and periodic masks. Output is unpacked directly
      into a bytearray via strided slice assignment (`buf[i::82] = ...`).
  - Stage 2 (Merged-propagation MRV DFS):
      Unsolved survivors are extracted straight from the Stage 1 bytearray and
      solved with a single reused propagation stack, `_POP9` MRV lookup, XOR
      masking, and in-place last-branch mutation. Small inputs (N <= 16) go
      directly to Stage 2.
"""

import os
import sys

_FULL9 = 0x1FF

_TRANS_D = tuple(
    bytes(49 if i == 49 + d else 48 for i in range(256))
    for d in range(9)
)

_UNITS = (
    tuple(tuple(r * 9 + c for c in range(9)) for r in range(9))
    + tuple(tuple(r * 9 + c for r in range(9)) for c in range(9))
    + tuple(
        tuple((br + dr) * 9 + (bc + dc) for dr in range(3) for dc in range(3))
        for br in (0, 3, 6)
        for bc in (0, 3, 6)
    )
)

_CELL_UNITS_LIST: list[list[int]] = [[] for _ in range(81)]
for _ui, _u in enumerate(_UNITS):
    for _c in _u:
        _CELL_UNITS_LIST[_c].append(_ui)
_CELL_UNITS = tuple(tuple(u) for u in _CELL_UNITS_LIST)

_PEERS = tuple(
    tuple(sorted({p for ui in _CELL_UNITS[c] for p in _UNITS[ui]} - {c}))
    for c in range(81)
)
_CELL_UBITS = tuple((1 << u0) | (1 << u1) | (1 << u2) for u0, u1, u2 in _CELL_UNITS)
_CELL_RCB = tuple((i // 9, i % 9, (i // 27) * 3 + ((i % 9) // 3)) for i in range(81))

_BIT_TO_CHAR = {1 << d: 49 + d for d in range(9)}
_CH_TO_BIT = tuple(1 << (ch - 49) if 49 <= ch <= 57 else 0 for ch in range(256))
_POP9 = tuple(x.bit_count() for x in range(512))

# Precomputed mini-rows: (c0, c1, c2, row, box, col0, col1, col2)
_MINIROWS = tuple(
    (
        r * 9 + s * 3,
        r * 9 + s * 3 + 1,
        r * 9 + s * 3 + 2,
        r,
        (r // 3) * 3 + s,
        s * 3,
        s * 3 + 1,
        s * 3 + 2,
    )
    for r in range(9)
    for s in range(3)
)


def _assign_and_prop(
    cell: int,
    bit: int,
    cands: list[int],
    sol: bytearray,
    unit_missing: list[int],
    dirty: int = 0,
) -> bool:
    """Assign `bit` to `cell` (if >= 0) and propagate naked/hidden singles."""
    units = _UNITS
    units_of = _CELL_UNITS
    peers_of = _PEERS
    cubits = _CELL_UBITS
    b2c = _BIT_TO_CHAR
    stack = [(cell, bit)] if cell >= 0 else []
    pop = stack.pop
    push = stack.append

    while True:
        while stack:
            c, b = pop()
            sc = sol[c]
            if sc:
                if sc != b2c[b]:
                    return False
                continue
            if not (cands[c] & b):
                return False
            sol[c] = b2c[b]
            cands[c] = 0

            u0, u1, u2 = units_of[c]
            m0 = unit_missing[u0]
            m1 = unit_missing[u1]
            m2 = unit_missing[u2]
            if not (m0 & m1 & m2 & b):
                return False
            unit_missing[u0] = m0 ^ b
            unit_missing[u1] = m1 ^ b
            unit_missing[u2] = m2 ^ b
            dirty |= cubits[c]

            for p in peers_of[c]:
                pm = cands[p]
                if pm & b:
                    npm = pm ^ b
                    if not npm:
                        return False
                    cands[p] = npm
                    dirty |= cubits[p]
                    if not (npm & (npm - 1)):
                        push((p, npm))

        if not dirty:
            return True

        while dirty:
            ubit = dirty & -dirty
            dirty ^= ubit
            ui = ubit.bit_length() - 1
            miss = unit_missing[ui]
            if not miss:
                continue
            u = units[ui]
            one = cands[u[0]]
            m = cands[u[1]]; two = one & m; one |= m
            m = cands[u[2]]; two |= one & m; one |= m
            m = cands[u[3]]; two |= one & m; one |= m
            m = cands[u[4]]; two |= one & m; one |= m
            m = cands[u[5]]; two |= one & m; one |= m
            m = cands[u[6]]; two |= one & m; one |= m
            m = cands[u[7]]; two |= one & m; one |= m
            m = cands[u[8]]; two |= one & m; one |= m
            if (one & miss) != miss:
                return False
            hs = (one ^ two) & miss
            if hs:
                for c in u:
                    s = cands[c] & hs
                    if s:
                        if s & (s - 1):
                            return False
                        push((c, s))
                        hs ^= s
                        if not hs:
                            break
                if stack:
                    break


def _dfs_solve(cands: list[int], sol: bytearray, unit_missing: list[int]) -> bytearray | None:
    """MRV backtracking search with in-place mutation on the final candidate."""
    pop9 = _POP9
    best_c = -1
    best_n = 10
    for i in range(81):
        m = cands[i]
        if m:
            cnt = pop9[m]
            if cnt < best_n:
                best_n = cnt
                best_c = i
                if cnt == 2:
                    break
    if best_c < 0:
        return sol

    m = cands[best_c]
    while m:
        b = m & -m
        m ^= b
        if m:
            nc = cands[:]
            ns = bytearray(sol)
            num = unit_missing[:]
        else:
            nc = cands
            ns = sol
            num = unit_missing
        if _assign_and_prop(best_c, b, nc, ns, num):
            res = _dfs_solve(nc, ns, num)
            if res is not None:
                return res
    return None


def _solve_single_raw(raw81: bytes) -> bytes:
    """Solve a single 81-byte puzzle line directly via Stage 2."""
    f9 = _FULL9
    ch2b = _CH_TO_BIT
    cands = [f9] * 81
    sol = bytearray(81)
    unit_missing = [f9] * 27
    for i in range(81):
        bit = ch2b[raw81[i]]
        if bit and not _assign_and_prop(i, bit, cands, sol, unit_missing):
            raise ValueError("Invalid puzzle")
    res = _dfs_solve(cands, sol, unit_missing)
    if res is None:
        raise ValueError("Unsolvable puzzle")
    return bytes(res)


def _stage1_transposed(grid_bytes: bytes, n: int) -> tuple[bytearray, int]:
    """Run transposed unit-miss naked & hidden singles across all `n` puzzles.

    Returns `(buf, open_mask)` where `buf` is an `82 * n` bytearray containing
    newline-terminated solved/partial 81-byte grids (`'0'` for unsolved cells)
    and `open_mask` has bit `n - 1 - p` set iff puzzle `p` still has empty cells.
    """
    end = 82 * n
    full = (1 << n) - 1
    trans_d = _TRANS_D
    minirows = _MINIROWS
    units = _UNITS
    cell_rcb = _CELL_RCB

    # Pack clues directly via strided slice (puzzle 0 sits at MSB bit n - 1).
    g = [[0] * 81 for _ in range(9)]
    for i in range(81):
        col = grid_bytes[i:end:82]
        for d in range(9):
            g[d][i] = int(col.translate(trans_d[d]), 2)

    unp = [
        full ^ (
            g[0][i] | g[1][i] | g[2][i] | g[3][i] | g[4][i]
            | g[5][i] | g[6][i] | g[7][i] | g[8][i]
        )
        for i in range(81)
    ]
    r_miss = [
        [
            full ^ (
                g[d][r * 9] | g[d][r * 9 + 1] | g[d][r * 9 + 2]
                | g[d][r * 9 + 3] | g[d][r * 9 + 4] | g[d][r * 9 + 5]
                | g[d][r * 9 + 6] | g[d][r * 9 + 7] | g[d][r * 9 + 8]
            )
            for r in range(9)
        ]
        for d in range(9)
    ]
    c_miss = [
        [
            full ^ (
                g[d][c] | g[d][c + 9] | g[d][c + 18]
                | g[d][c + 27] | g[d][c + 36] | g[d][c + 45]
                | g[d][c + 54] | g[d][c + 63] | g[d][c + 72]
            )
            for c in range(9)
        ]
        for d in range(9)
    ]
    b_miss = [
        [
            full ^ (
                g[d][u[0]] | g[d][u[1]] | g[d][u[2]]
                | g[d][u[3]] | g[d][u[4]] | g[d][u[5]]
                | g[d][u[6]] | g[d][u[7]] | g[d][u[8]]
            )
            for u in units[18:]
        ]
        for d in range(9)
    ]

    while True:
        any_placed = 0
        o = [0] * 81
        t = [0] * 81

        for d in range(9):
            rm = r_miss[d]
            cm = c_miss[d]
            bm = b_miss[d]
            gd = g[d]
            if not (
                rm[0] | rm[1] | rm[2] | rm[3] | rm[4]
                | rm[5] | rm[6] | rm[7] | rm[8]
            ):
                continue

            cd = [0] * 81
            if d == 0:
                for i0, i1, i2, r, bx, col0, col1, col2 in minirows:
                    rb = rm[r] & bm[bx]
                    if not rb:
                        continue
                    v0 = unp[i0] & rb & cm[col0]
                    if v0:
                        cd[i0] = v0
                        o[i0] = v0
                    v1 = unp[i1] & rb & cm[col1]
                    if v1:
                        cd[i1] = v1
                        o[i1] = v1
                    v2 = unp[i2] & rb & cm[col2]
                    if v2:
                        cd[i2] = v2
                        o[i2] = v2
            else:
                for i0, i1, i2, r, bx, col0, col1, col2 in minirows:
                    rb = rm[r] & bm[bx]
                    if not rb:
                        continue
                    v0 = unp[i0] & rb & cm[col0]
                    if v0:
                        cd[i0] = v0
                        oi = o[i0]; t[i0] |= oi & v0; o[i0] = oi | v0
                    v1 = unp[i1] & rb & cm[col1]
                    if v1:
                        cd[i1] = v1
                        oi = o[i1]; t[i1] |= oi & v1; o[i1] = oi | v1
                    v2 = unp[i2] & rb & cm[col2]
                    if v2:
                        cd[i2] = v2
                        oi = o[i2]; t[i2] |= oi & v2; o[i2] = oi | v2

            # Row hidden singles
            for r in range(9):
                if not rm[r]:
                    continue
                base = r * 9
                ao = cd[base]
                x = cd[base + 1]; at = ao & x; ao |= x
                x = cd[base + 2]; at |= ao & x; ao |= x
                x = cd[base + 3]; at |= ao & x; ao |= x
                x = cd[base + 4]; at |= ao & x; ao |= x
                x = cd[base + 5]; at |= ao & x; ao |= x
                x = cd[base + 6]; at |= ao & x; ao |= x
                x = cd[base + 7]; at |= ao & x; ao |= x
                x = cd[base + 8]; at |= ao & x; ao |= x
                hs = ao ^ at
                if hs:
                    any_placed = 1
                    for cc in range(9):
                        idx = base + cc
                        hv = cd[idx] & hs
                        if hv:
                            bx = (r // 3) * 3 + (cc // 3)
                            m = hv & unp[idx] & rm[r] & cm[cc] & bm[bx]
                            if m:
                                gd[idx] |= m
                                unp[idx] ^= m
                                rm[r] ^= m
                                cm[cc] ^= m
                                bm[bx] ^= m
                            hs ^= hv
                            if not hs:
                                break

            # Column hidden singles
            for cc in range(9):
                if not cm[cc]:
                    continue
                ao = cd[cc]
                x = cd[cc + 9]; at = ao & x; ao |= x
                x = cd[cc + 18]; at |= ao & x; ao |= x
                x = cd[cc + 27]; at |= ao & x; ao |= x
                x = cd[cc + 36]; at |= ao & x; ao |= x
                x = cd[cc + 45]; at |= ao & x; ao |= x
                x = cd[cc + 54]; at |= ao & x; ao |= x
                x = cd[cc + 63]; at |= ao & x; ao |= x
                x = cd[cc + 72]; at |= ao & x; ao |= x
                hs = ao ^ at
                if hs:
                    any_placed = 1
                    for r in range(9):
                        idx = r * 9 + cc
                        hv = cd[idx] & hs
                        if hv:
                            bx = (r // 3) * 3 + (cc // 3)
                            m = hv & unp[idx] & rm[r] & cm[cc] & bm[bx]
                            if m:
                                gd[idx] |= m
                                unp[idx] ^= m
                                rm[r] ^= m
                                cm[cc] ^= m
                                bm[bx] ^= m
                            hs ^= hv
                            if not hs:
                                break

            # Box hidden singles
            for bx in range(9):
                if not bm[bx]:
                    continue
                u0, u1, u2, u3, u4, u5, u6, u7, u8 = units[18 + bx]
                ao = cd[u0]
                x = cd[u1]; at = ao & x; ao |= x
                x = cd[u2]; at |= ao & x; ao |= x
                x = cd[u3]; at |= ao & x; ao |= x
                x = cd[u4]; at |= ao & x; ao |= x
                x = cd[u5]; at |= ao & x; ao |= x
                x = cd[u6]; at |= ao & x; ao |= x
                x = cd[u7]; at |= ao & x; ao |= x
                x = cd[u8]; at |= ao & x; ao |= x
                hs = ao ^ at
                if hs:
                    any_placed = 1
                    for idx in units[18 + bx]:
                        hv = cd[idx] & hs
                        if hv:
                            r, cc, _ = cell_rcb[idx]
                            m = hv & unp[idx] & rm[r] & cm[cc] & bm[bx]
                            if m:
                                gd[idx] |= m
                                unp[idx] ^= m
                                rm[r] ^= m
                                cm[cc] ^= m
                                bm[bx] ^= m
                            hs ^= hv
                            if not hs:
                                break

        # Apply naked singles across all 81 cells
        for i in range(81):
            ns = (o[i] ^ t[i]) & unp[i]
            if ns:
                any_placed = 1
                r, cc, bx = cell_rcb[i]
                for d in range(9):
                    m = ns & r_miss[d][r] & c_miss[d][cc] & b_miss[d][bx]
                    if m:
                        g[d][i] |= m
                        unp[i] ^= m
                        r_miss[d][r] ^= m
                        c_miss[d][cc] ^= m
                        b_miss[d][bx] ^= m
                        ns ^= m
                        if not ns:
                            break

        if not any_placed:
            break

    # Unpack all N grids simultaneously into a single bytearray via hex accumulator.
    buf = bytearray(82 * n)
    buf[81::82] = b"\n" * n
    for i in range(81):
        acc = 0
        for d in range(9):
            v = g[d][i]
            if v:
                acc += (d + 1) * int(f"{v:b}", 16)
        buf[i::82] = f"{acc:0{n}x}".encode("ascii")

    open_mask = 0
    for u in unp:
        open_mask |= u
    return buf, open_mask


def solve_bytes(data: bytes) -> bytes:
    """Parse input bytes containing N 9x9 puzzles and return N solved 81-digit lines."""
    if not data:
        return b""
    if b"\r" in data:
        data = data.replace(b"\r", b"")
    if not data.endswith(b"\n"):
        data += b"\n"

    nl = data.find(10)
    if nl < 0:
        return b""
    n = int(data[:nl])
    if n <= 0:
        return b""
    pos = nl + 1

    if n <= 16:
        out: list[bytes] = []
        append = out.append
        for _ in range(n):
            append(_solve_single_raw(data[pos : pos + 81]))
            pos += 82
        return b"\n".join(out) + b"\n"

    buf, open_mask = _stage1_transposed(data[pos : pos + 82 * n], n)
    if open_mask:
        f9 = _FULL9
        ch2b = _CH_TO_BIT
        cell_rcb = _CELL_RCB
        while open_mask:
            lsb = open_mask & -open_mask
            open_mask ^= lsb
            p = n - lsb.bit_length()
            base = p * 82
            raw_p = buf[base : base + 81]
            rp = [f9] * 9
            cp = [f9] * 9
            bp = [f9] * 9
            empties: list[int] = []
            for j in range(81):
                bit = ch2b[raw_p[j]]
                if bit:
                    r, cc, bx = cell_rcb[j]
                    rp[r] ^= bit
                    cp[cc] ^= bit
                    bp[bx] ^= bit
                else:
                    empties.append(j)
            cands = [0] * 81
            for j in empties:
                r, cc, bx = cell_rcb[j]
                cands[j] = rp[r] & cp[cc] & bp[bx]
            sol_p = bytearray(raw_p.replace(b"0", b"\x00"))
            res = _dfs_solve(cands, sol_p, rp + cp + bp)
            if res is None:
                raise ValueError(f"Unsolvable puzzle {p}")
            buf[base : base + 81] = res

    return bytes(buf)


def main() -> None:
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    if in_dir is None and os.path.isdir("/input"):
        in_dir = "/input"

    if in_dir and os.path.isdir(in_dir):
        in_files = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
        if in_files:
            out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
            os.makedirs(out_dir, exist_ok=True)
            for fname in in_files:
                with open(os.path.join(in_dir, fname), "rb") as fin:
                    result = solve_bytes(fin.read())
                with open(os.path.join(out_dir, fname[:-3] + ".out"), "wb") as fout:
                    fout.write(result)
            return

    data = sys.stdin.buffer.read()
    sys.stdout.buffer.write(solve_bytes(data))


if __name__ == "__main__":
    main()
