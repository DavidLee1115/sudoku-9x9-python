"""Exact 9x9 Sudoku solver in pure Python 3.13 (standard library only).

Revision 5: Optimized 27-integer three-band bit-parallel batch solver
(Stage 1) with lazy per-digit propagation + tuned dirty-unit bitmask MRV DFS
fallback (Stage 2) starting from the already-propagated state.

Key optimizations over Rev 4:
- Eliminates redundant per-pass naked-single recomputation when a previous
  digit placement leaves candidates unchanged (only runs naked singles when
  useful, and computes `ns` once per outer pass across all 3 bands).
- Replaces `_solve_single_from_state` inner bit-extraction overhead with direct
  per-band shifts + precomputed `_CELL_UBITS` & `_BIT_TO_CHAR` locals.
- Removes disabled compact-LC branch overhead; uses tuned `_BATCH_SIZE = 128`
  for L1/L2 cache efficiency and lower worst-case iteration depth per chunk.
- Uses zero-allocation fast slice parsing and C-speed hex-nibble unpacking.
"""

import os
import sys

_FULL9 = 0x1FF
_FULL27 = 0x7FFFFFF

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
_BIT_TO_CHAR = {1 << d: 49 + d for d in range(9)}
_CELL_UBITS = tuple((1 << u0) | (1 << u1) | (1 << u2) for u0, u1, u2 in _CELL_UNITS)

_BATCH_SIZE = 128
_MASK_CACHE: dict[int, tuple[int, int, int, int, int, int]] = {}


def _get_masks(b: int) -> tuple[int, int, int, int, int, int]:
    cached = _MASK_CACHE.get(b)
    if cached is not None:
        return cached
    total = 27 * b
    full = (1 << total) - 1
    rep27 = full // 0x7FFFFFF
    val = (
        total,
        full,
        rep27 * 0x1249249,   # m_tri
        rep27 * 0x0040201,   # m_row_lsb
        rep27 * 0x0000049,   # m_box_lsb
        rep27 * 0x00001FF,   # m_col_lsb
    )
    _MASK_CACHE[b] = val
    return val


def _assign(
    cell: int,
    bit: int,
    cands: list[int],
    sol: bytearray,
    unit_missing: list[int],
    dirty: int,
) -> int:
    stack = [(cell, bit)]
    units_of = _CELL_UNITS
    peers_of = _PEERS
    cubits = _CELL_UBITS
    b2c = _BIT_TO_CHAR
    pop = stack.pop
    push = stack.append

    while stack:
        c, b = pop()
        sc = sol[c]
        if sc:
            if sc != b2c[b]:
                return -1
            continue
        if not (cands[c] & b):
            return -1
        sol[c] = b2c[b]
        cands[c] = 0

        u0, u1, u2 = units_of[c]
        m0 = unit_missing[u0]
        if not (m0 & b):
            return -1
        m1 = unit_missing[u1]
        if not (m1 & b):
            return -1
        m2 = unit_missing[u2]
        if not (m2 & b):
            return -1
        unit_missing[u0] = m0 ^ b
        unit_missing[u1] = m1 ^ b
        unit_missing[u2] = m2 ^ b
        dirty |= cubits[c]

        for p in peers_of[c]:
            pm = cands[p]
            if pm & b:
                npm = pm ^ b
                if not npm:
                    return -1
                cands[p] = npm
                dirty |= cubits[p]
                if not (npm & (npm - 1)):
                    push((p, npm))
    return dirty


def _propagate(
    cands: list[int],
    sol: bytearray,
    unit_missing: list[int],
    dirty: int,
) -> bool:
    units = _UNITS
    while dirty:
        ubit = dirty & -dirty
        dirty ^= ubit
        ui = ubit.bit_length() - 1
        miss = unit_missing[ui]
        if not miss:
            continue
        u = units[ui]
        one = 0
        two = 0
        for c in u:
            m = cands[c]
            two |= one & m
            one |= m
        if (one & miss) != miss:
            return False
        hs = one & ~two & miss
        if hs:
            for c in u:
                s = cands[c] & hs
                if s:
                    if s & (s - 1):
                        return False
                    dirty = _assign(c, s, cands, sol, unit_missing, dirty)
                    if dirty < 0:
                        return False
                    hs ^= s
                    if not hs:
                        break
    return True


def _dfs(cands: list[int], sol: bytearray, unit_missing: list[int]) -> bytearray | None:
    best_c = -1
    best_n = 10
    for i in range(81):
        m = cands[i]
        if m:
            n = m.bit_count()
            if n < best_n:
                best_n = n
                best_c = i
                if n == 2:
                    break
    if best_c < 0:
        return sol

    m = cands[best_c]
    while m:
        b = m & -m
        m ^= b
        nc = cands[:]
        ns = bytearray(sol)
        num = unit_missing[:]
        dirty = _assign(best_c, b, nc, ns, num, 0)
        if dirty >= 0 and _propagate(nc, ns, num, dirty):
            res = _dfs(nc, ns, num)
            if res is not None:
                return res
    return None


def _solve_single_raw(raw81: bytes) -> bytes:
    cands = [_FULL9] * 81
    sol = bytearray(81)
    unit_missing = [_FULL9] * 27
    dirty = 0
    for i in range(81):
        ch = raw81[i]
        if ch != 46:
            dirty = _assign(i, 1 << (ch - 49), cands, sol, unit_missing, dirty)
            if dirty < 0:
                raise ValueError("Invalid puzzle")
    if not _propagate(cands, sol, unit_missing, dirty):
        raise ValueError("Unsolvable puzzle")
    res = _dfs(cands, sol, unit_missing)
    if res is None:
        raise ValueError("Unsolvable puzzle")
    return bytes(res)


def _solve_single_from_state(
    g0: list[int], g1: list[int], g2: list[int],
    c0: list[int], c1: list[int], c2: list[int],
    sh: int,
) -> bytes:
    cands = [0] * 81
    sol = bytearray(81)
    unit_missing = [_FULL9] * 27
    units_of = _CELL_UNITS
    f27 = _FULL27

    for d in range(9):
        bit = 1 << d
        ch = 49 + d

        gm = (g0[d] >> sh) & f27
        while gm:
            lsb = gm & -gm
            gm ^= lsb
            cell = 27 - lsb.bit_length()
            sol[cell] = ch
            u0, u1, u2 = units_of[cell]
            unit_missing[u0] ^= bit
            unit_missing[u1] ^= bit
            unit_missing[u2] ^= bit
        cm = (c0[d] >> sh) & f27
        while cm:
            lsb = cm & -cm
            cm ^= lsb
            cands[27 - lsb.bit_length()] |= bit

        gm = (g1[d] >> sh) & f27
        while gm:
            lsb = gm & -gm
            gm ^= lsb
            cell = 54 - lsb.bit_length()
            sol[cell] = ch
            u0, u1, u2 = units_of[cell]
            unit_missing[u0] ^= bit
            unit_missing[u1] ^= bit
            unit_missing[u2] ^= bit
        cm = (c1[d] >> sh) & f27
        while cm:
            lsb = cm & -cm
            cm ^= lsb
            cands[54 - lsb.bit_length()] |= bit

        gm = (g2[d] >> sh) & f27
        while gm:
            lsb = gm & -gm
            gm ^= lsb
            cell = 81 - lsb.bit_length()
            sol[cell] = ch
            u0, u1, u2 = units_of[cell]
            unit_missing[u0] ^= bit
            unit_missing[u1] ^= bit
            unit_missing[u2] ^= bit
        cm = (c2[d] >> sh) & f27
        while cm:
            lsb = cm & -cm
            cm ^= lsb
            cands[81 - lsb.bit_length()] |= bit

    res = _dfs(cands, sol, unit_missing)
    if res is None:
        raise ValueError("Unsolvable puzzle")
    return bytes(res)


def _batch_solve_singles(
    g0: list[int],
    g1: list[int],
    g2: list[int],
    c0: list[int],
    c1: list[int],
    c2: list[int],
    full: int,
    m_tri: int,
    m_row_lsb: int,
    m_box_lsb: int,
    m_col_lsb: int,
) -> tuple[int, int, int]:
    """Run batch naked singles + row/box/col hidden singles to fixed point."""
    filled0 = g0[0] | g0[1] | g0[2] | g0[3] | g0[4] | g0[5] | g0[6] | g0[7] | g0[8]
    filled1 = g1[0] | g1[1] | g1[2] | g1[3] | g1[4] | g1[5] | g1[6] | g1[7] | g1[8]
    filled2 = g2[0] | g2[1] | g2[2] | g2[3] | g2[4] | g2[5] | g2[6] | g2[7] | g2[8]

    for d in range(9):
        p0 = g0[d]
        p1 = g1[d]
        p2 = g2[d]

        cu0 = (p0 | (p0 >> 9) | (p0 >> 18)) & m_col_lsb
        cu1 = (p1 | (p1 >> 9) | (p1 >> 18)) & m_col_lsb
        cu2 = (p2 | (p2 >> 9) | (p2 >> 18)) & m_col_lsb
        cu = (cu0 | cu1 | cu2) * 0x0040201

        r0 = p0 | (p0 >> 3) | (p0 >> 6)
        r0 = ((r0 | (r0 >> 1) | (r0 >> 2)) & m_row_lsb) * 0x1FF
        b0 = ((cu0 | (cu0 >> 1) | (cu0 >> 2)) & m_box_lsb) * 0x1C0E07
        c0[d] = full ^ (filled0 | r0 | b0 | cu)

        r1 = p1 | (p1 >> 3) | (p1 >> 6)
        r1 = ((r1 | (r1 >> 1) | (r1 >> 2)) & m_row_lsb) * 0x1FF
        b1 = ((cu1 | (cu1 >> 1) | (cu1 >> 2)) & m_box_lsb) * 0x1C0E07
        c1[d] = full ^ (filled1 | r1 | b1 | cu)

        r2 = p2 | (p2 >> 3) | (p2 >> 6)
        r2 = ((r2 | (r2 >> 1) | (r2 >> 2)) & m_row_lsb) * 0x1FF
        b2 = ((cu2 | (cu2 >> 1) | (cu2 >> 2)) & m_box_lsb) * 0x1C0E07
        c2[d] = full ^ (filled2 | r2 | b2 | cu)

    while True:
        any_placed = 0

        # Naked singles per band (unrolled)
        o0 = c0[0]; t0 = 0
        x = c0[1]; t0 |= o0 & x; o0 |= x
        x = c0[2]; t0 |= o0 & x; o0 |= x
        x = c0[3]; t0 |= o0 & x; o0 |= x
        x = c0[4]; t0 |= o0 & x; o0 |= x
        x = c0[5]; t0 |= o0 & x; o0 |= x
        x = c0[6]; t0 |= o0 & x; o0 |= x
        x = c0[7]; t0 |= o0 & x; o0 |= x
        x = c0[8]; t0 |= o0 & x; o0 |= x
        ns0 = o0 & ~t0

        o1 = c1[0]; t1 = 0
        x = c1[1]; t1 |= o1 & x; o1 |= x
        x = c1[2]; t1 |= o1 & x; o1 |= x
        x = c1[3]; t1 |= o1 & x; o1 |= x
        x = c1[4]; t1 |= o1 & x; o1 |= x
        x = c1[5]; t1 |= o1 & x; o1 |= x
        x = c1[6]; t1 |= o1 & x; o1 |= x
        x = c1[7]; t1 |= o1 & x; o1 |= x
        x = c1[8]; t1 |= o1 & x; o1 |= x
        ns1 = o1 & ~t1

        o2 = c2[0]; t2 = 0
        x = c2[1]; t2 |= o2 & x; o2 |= x
        x = c2[2]; t2 |= o2 & x; o2 |= x
        x = c2[3]; t2 |= o2 & x; o2 |= x
        x = c2[4]; t2 |= o2 & x; o2 |= x
        x = c2[5]; t2 |= o2 & x; o2 |= x
        x = c2[6]; t2 |= o2 & x; o2 |= x
        x = c2[7]; t2 |= o2 & x; o2 |= x
        x = c2[8]; t2 |= o2 & x; o2 |= x
        ns2 = o2 & ~t2

        inv0 = ~filled0
        inv1 = ~filled1
        inv2 = ~filled2

        for d in range(9):
            k0 = c0[d] & inv0
            k1 = c1[d] & inv1
            k2 = c2[d] & inv2

            p0 = k0 & ns0
            p1 = k1 & ns1
            p2 = k2 & ns2

            # Skip hidden-single math when a digit is already completely placed across all puzzles
            if k0 | k1 | k2:
                # Band 0
                if k0:
                    k0a = k0 >> 1
                    k0b = k0 >> 2
                    h0 = (k0 | k0a | k0b) & m_tri
                    ht0 = ((k0 & k0a) | (k0 & k0b) | (k0a & k0b)) & m_tri
                    h0_3 = h0 >> 3
                    h0_6 = h0 >> 6
                    rt0 = ((h0 & h0_3) | (h0 & h0_6) | (h0_3 & h0_6) | ht0 | (ht0 >> 3) | (ht0 >> 6)) & m_row_lsb
                    r_one0 = ((h0 | h0_3 | h0_6) & m_row_lsb) & ~rt0
                    k0_9 = k0 >> 9
                    k0_18 = k0 >> 18
                    vo0 = (k0 | k0_9 | k0_18) & m_col_lsb
                    vt0 = ((k0 & k0_9) | (k0 & k0_18) | (k0_9 & k0_18)) & m_col_lsb
                    h0_9 = h0 >> 9
                    h0_18 = h0 >> 18
                    hb0 = (h0 | h0_9 | h0_18) & m_box_lsb
                    hbt0 = (ht0 | (ht0 >> 9) | (ht0 >> 18) | (h0 & h0_9) | (h0 & h0_18) | (h0_9 & h0_18)) & m_box_lsb
                    p0 |= k0 & ((r_one0 * 0x1FF) | ((hb0 & ~hbt0) * 0x1C0E07))
                else:
                    vo0 = vt0 = 0

                # Band 1
                if k1:
                    k1a = k1 >> 1
                    k1b = k1 >> 2
                    h1 = (k1 | k1a | k1b) & m_tri
                    ht1 = ((k1 & k1a) | (k1 & k1b) | (k1a & k1b)) & m_tri
                    h1_3 = h1 >> 3
                    h1_6 = h1 >> 6
                    rt1 = ((h1 & h1_3) | (h1 & h1_6) | (h1_3 & h1_6) | ht1 | (ht1 >> 3) | (ht1 >> 6)) & m_row_lsb
                    r_one1 = ((h1 | h1_3 | h1_6) & m_row_lsb) & ~rt1
                    k1_9 = k1 >> 9
                    k1_18 = k1 >> 18
                    vo1 = (k1 | k1_9 | k1_18) & m_col_lsb
                    vt1 = ((k1 & k1_9) | (k1 & k1_18) | (k1_9 & k1_18)) & m_col_lsb
                    h1_9 = h1 >> 9
                    h1_18 = h1 >> 18
                    hb1 = (h1 | h1_9 | h1_18) & m_box_lsb
                    hbt1 = (ht1 | (ht1 >> 9) | (ht1 >> 18) | (h1 & h1_9) | (h1 & h1_18) | (h1_9 & h1_18)) & m_box_lsb
                    p1 |= k1 & ((r_one1 * 0x1FF) | ((hb1 & ~hbt1) * 0x1C0E07))
                else:
                    vo1 = vt1 = 0

                # Band 2
                if k2:
                    k2a = k2 >> 1
                    k2b = k2 >> 2
                    h2 = (k2 | k2a | k2b) & m_tri
                    ht2 = ((k2 & k2a) | (k2 & k2b) | (k2a & k2b)) & m_tri
                    h2_3 = h2 >> 3
                    h2_6 = h2 >> 6
                    rt2 = ((h2 & h2_3) | (h2 & h2_6) | (h2_3 & h2_6) | ht2 | (ht2 >> 3) | (ht2 >> 6)) & m_row_lsb
                    r_one2 = ((h2 | h2_3 | h2_6) & m_row_lsb) & ~rt2
                    k2_9 = k2 >> 9
                    k2_18 = k2 >> 18
                    vo2 = (k2 | k2_9 | k2_18) & m_col_lsb
                    vt2 = ((k2 & k2_9) | (k2 & k2_18) | (k2_9 & k2_18)) & m_col_lsb
                    h2_9 = h2 >> 9
                    h2_18 = h2 >> 18
                    hb2 = (h2 | h2_9 | h2_18) & m_box_lsb
                    hbt2 = (ht2 | (ht2 >> 9) | (ht2 >> 18) | (h2 & h2_9) | (h2 & h2_18) | (h2_9 & h2_18)) & m_box_lsb
                    p2 |= k2 & ((r_one2 * 0x1FF) | ((hb2 & ~hbt2) * 0x1C0E07))
                else:
                    vo2 = vt2 = 0

                col_two = vt0 | vt1 | vt2 | (vo0 & vo1) | (vo0 & vo2) | (vo1 & vo2)
                col_hs = ((vo0 | vo1 | vo2) & ~col_two) * 0x0040201
                p0 |= k0 & col_hs
                p1 |= k1 & col_hs
                p2 |= k2 & col_hs

            if p0 | p1 | p2:
                any_placed = 1
                g0[d] |= p0
                g1[d] |= p1
                g2[d] |= p2
                filled0 |= p0
                filled1 |= p1
                filled2 |= p2

                if p0:
                    pr0 = p0 | (p0 >> 3) | (p0 >> 6)
                    pr0 = ((pr0 | (pr0 >> 1) | (pr0 >> 2)) & m_row_lsb) * 0x1FF
                    pc0 = (p0 | (p0 >> 9) | (p0 >> 18)) & m_col_lsb
                    pb0 = ((pc0 | (pc0 >> 1) | (pc0 >> 2)) & m_box_lsb) * 0x1C0E07
                    c0[d] = k0 & ~(pr0 | pb0)
                    inv0 = ~filled0
                else:
                    c0[d] = k0
                    pc0 = 0
                if p1:
                    pr1 = p1 | (p1 >> 3) | (p1 >> 6)
                    pr1 = ((pr1 | (pr1 >> 1) | (pr1 >> 2)) & m_row_lsb) * 0x1FF
                    pc1 = (p1 | (p1 >> 9) | (p1 >> 18)) & m_col_lsb
                    pb1 = ((pc1 | (pc1 >> 1) | (pc1 >> 2)) & m_box_lsb) * 0x1C0E07
                    c1[d] = k1 & ~(pr1 | pb1)
                    inv1 = ~filled1
                else:
                    c1[d] = k1
                    pc1 = 0
                if p2:
                    pr2 = p2 | (p2 >> 3) | (p2 >> 6)
                    pr2 = ((pr2 | (pr2 >> 1) | (pr2 >> 2)) & m_row_lsb) * 0x1FF
                    pc2 = (p2 | (p2 >> 9) | (p2 >> 18)) & m_col_lsb
                    pb2 = ((pc2 | (pc2 >> 1) | (pc2 >> 2)) & m_box_lsb) * 0x1C0E07
                    c2[d] = k2 & ~(pr2 | pb2)
                    inv2 = ~filled2
                else:
                    c2[d] = k2
                    pc2 = 0
                col_elim = (pc0 | pc1 | pc2) * 0x0040201
                if col_elim:
                    c0[d] &= ~col_elim
                    c1[d] &= ~col_elim
                    c2[d] &= ~col_elim
            else:
                c0[d] = k0
                c1[d] = k1
                c2[d] = k2

        if not any_placed:
            break

    return filled0, filled1, filled2


def _solve_chunk(band0_bytes: bytes, band1_bytes: bytes, band2_bytes: bytes, b: int) -> list[bytes]:
    total, full, m_tri, m_row_lsb, m_box_lsb, m_col_lsb = _get_masks(b)
    trans_d = _TRANS_D

    g0 = [int(band0_bytes.translate(trans_d[d]), 2) for d in range(9)]
    g1 = [int(band1_bytes.translate(trans_d[d]), 2) for d in range(9)]
    g2 = [int(band2_bytes.translate(trans_d[d]), 2) for d in range(9)]
    c0 = [0] * 9
    c1 = [0] * 9
    c2 = [0] * 9

    filled0, filled1, filled2 = _batch_solve_singles(
        g0, g1, g2, c0, c1, c2, full, m_tri, m_row_lsb, m_box_lsb, m_col_lsb
    )

    rem = (full ^ filled0) | (full ^ filled1) | (full ^ filled2)
    solved_map: dict[int, bytes] = {}
    if rem:
        tmp = rem
        while tmp:
            slot = (tmp.bit_length() - 1) // 27
            idx = b - 1 - slot
            tmp &= (1 << (slot * 27)) - 1
            solved_map[idx] = _solve_single_from_state(g0, g1, g2, c0, c1, c2, slot * 27)

    acc0 = 0
    acc1 = 0
    acc2 = 0
    for d in range(9):
        w = d + 1
        v0 = g0[d]
        if v0:
            acc0 += w * int(f"{v0:b}", 16)
        v1 = g1[d]
        if v1:
            acc1 += w * int(f"{v1:b}", 16)
        v2 = g2[d]
        if v2:
            acc2 += w * int(f"{v2:b}", 16)

    s0 = f"{acc0:0{total}x}"
    s1 = f"{acc1:0{total}x}"
    s2 = f"{acc2:0{total}x}"

    out: list[bytes] = []
    append = out.append
    for i in range(b):
        sol = solved_map.get(i)
        if sol is not None:
            append(sol)
        else:
            o = i * 27
            append((s0[o : o + 27] + s1[o : o + 27] + s2[o : o + 27]).encode("ascii"))
    return out


def solve_bytes(data: bytes) -> bytes:
    """Parse input bytes containing N 9x9 puzzles and return N solved 81-digit lines."""
    if not data:
        return b""
    if b"\r" in data:
        data = data.replace(b"\r", b"")

    nl = data.find(10)
    if nl < 0:
        return b""
    n = int(data[:nl])
    pos = nl + 1

    if n <= 16:
        out: list[bytes] = []
        append = out.append
        for _ in range(n):
            append(_solve_single_raw(data[pos : pos + 81]))
            pos += 82
        return b"\n".join(out) + b"\n"

    b0_parts: list[bytes] = []
    b1_parts: list[bytes] = []
    b2_parts: list[bytes] = []
    a0 = b0_parts.append
    a1 = b1_parts.append
    a2 = b2_parts.append
    for _ in range(n):
        a0(data[pos : pos + 27])
        a1(data[pos + 27 : pos + 54])
        a2(data[pos + 54 : pos + 81])
        pos += 82

    bs = _BATCH_SIZE
    out_all: list[bytes] = []
    extend = out_all.extend
    i = 0
    while i < n:
        end = i + bs
        if end > n:
            end = n
        cur_b = end - i
        if cur_b <= 8:
            for k in range(i, end):
                extend([_solve_single_raw(b0_parts[k] + b1_parts[k] + b2_parts[k])])
        else:
            extend(
                _solve_chunk(
                    b"".join(b0_parts[i:end]),
                    b"".join(b1_parts[i:end]),
                    b"".join(b2_parts[i:end]),
                    cur_b,
                )
            )
        i = end
    return b"\n".join(out_all) + b"\n"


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
