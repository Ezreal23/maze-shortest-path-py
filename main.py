"""Fastest Python maze shortest-path solver.

Reads the only file in the input directory (MAKEFUN_INPUT_DIR, default
/input) and writes one answer per maze to the matching .out file in
the output directory (MAKEFUN_OUTPUT_DIR, default /output). Mazes in
the input are separated by exactly one empty line; there is no count
line. One integer per maze: fewest 4-directional moves S -> E, or -1.

Method, chosen per maze by wall density (measured on synthetic
open / sparse / pillar / random / serpentine / perfect mazes):

* No walls: the answer is the Manhattan distance.
* Sparse walls (< 1/3 of cells): A* with the Manhattan heuristic.
  Edge costs are 1 and the heuristic is consistent, so f = g + h is
  a non-decreasing integer and a bucket queue (Dial's algorithm)
  replaces a heap: O(1) push/pop, and popping LIFO inside a bucket
  dives depth-first along an optimal-f contour, which visits very
  few cells on open and lightly-walled grids. Two guards keep A*
  from its bad cases: a short BFS out of E first (if E sits in a
  small walled pocket that BFS either reaches S, giving the exact
  answer, or exhausts the pocket, proving -1, instead of A*
  flooding the whole open side), and an expansion budget -- if A*
  expands too many cells (a wall line with a far gap, a near-
  percolation maze), it is abandoned for bidirectional BFS.
* Dense walls: bidirectional BFS, one whole layer at a time, over
  a flat grid padded with a one-cell wall border, so neighbour
  indices are always in range and no move wraps around an edge.
  The shallower side expands next (ties: smaller frontier), keeping
  the depths within one. When a layer touches cells reached from
  the other side, the smallest meeting total in that layer is the
  shortest path; meeting at the theoretical floor
  depth_mine + depth_other + 1 returns at once. Layer-by-layer
  expansion keeps long serpentine corridors linear in their length
  (a whole-grid-per-step bitset search was measured far slower
  there and is not used).

Both searches share one state bytearray per maze: 3 = wall,
0 = open and unreached, 1/2 = reached from S / from E. Building it
is a bytes.translate of the padded grid, so the inner loops need a
single array lookup per neighbour.
"""

import os

# '#' -> 3 (wall); every other byte -> 0 (open).
_TABLE = bytes(3 if i == 35 else 0 for i in range(256))


def _bidir(sd, start, goal, w):
    """Bidirectional layer BFS on state array sd; exact answer or -1."""
    n = len(sd)
    dist = [0] * n
    sd[start] = 1
    sd[goal] = 2
    f1 = [start]
    f2 = [goal]
    d1 = 0
    d2 = 0
    dt = dist
    while f1 and f2:
        if d1 < d2 or (d1 == d2 and len(f1) <= len(f2)):
            cur, mine, other, nd, doth = f1, 1, 2, d1 + 1, d2
        else:
            cur, mine, other, nd, doth = f2, 2, 1, d2 + 1, d1
        nxt = []
        append = nxt.append
        best = -1
        floor = nd + doth  # no meeting in this layer can beat this
        for u in cur:
            v = u - 1
            sv = sd[v]
            if sv == 0:
                sd[v] = mine
                dt[v] = nd
                append(v)
            elif sv == other:
                tot = nd + dt[v]
                if best < 0 or tot < best:
                    best = tot
                    if best == floor:
                        return best
            v = u + 1
            sv = sd[v]
            if sv == 0:
                sd[v] = mine
                dt[v] = nd
                append(v)
            elif sv == other:
                tot = nd + dt[v]
                if best < 0 or tot < best:
                    best = tot
                    if best == floor:
                        return best
            v = u - w
            sv = sd[v]
            if sv == 0:
                sd[v] = mine
                dt[v] = nd
                append(v)
            elif sv == other:
                tot = nd + dt[v]
                if best < 0 or tot < best:
                    best = tot
                    if best == floor:
                        return best
            v = u + w
            sv = sd[v]
            if sv == 0:
                sd[v] = mine
                dt[v] = nd
                append(v)
            elif sv == other:
                tot = nd + dt[v]
                if best < 0 or tot < best:
                    best = tot
                    if best == floor:
                        return best
        if best >= 0:
            return best
        if not nxt:
            return -1
        if mine == 1:
            f1, d1 = nxt, nd
        else:
            f2, d2 = nxt, nd
    return -1


def _goal_pocket(sd, start, goal, w, cap):
    """BFS out of E, visiting at most cap cells.

    Returns the exact distance if S is reached, -1 if E's whole
    reachable pocket is exhausted without S, or None if the pocket
    is bigger than cap (no conclusion). Does not modify sd.
    """
    seen = bytearray(len(sd))
    seen[goal] = 1
    frontier = [goal]
    depth = 0
    visited = 1
    while frontier:
        depth += 1
        nxt = []
        append = nxt.append
        for u in frontier:
            for v in (u - 1, u + 1, u - w, u + w):
                if sd[v] != 3 and not seen[v]:
                    if v == start:
                        return depth
                    seen[v] = 1
                    append(v)
        visited += len(nxt)
        if visited > cap:
            return None
        frontier = nxt
    return -1


def _astar(sd, start, goal, w, budget):
    """Bucket-queue A* (Manhattan heuristic); answer, -1, or None
    if the expansion budget runs out (caller falls back to BFS).
    Does not modify sd."""
    n = len(sd)
    er, ec = divmod(goal, w)
    sr, sc = divmod(start, w)
    g = [-1] * n
    g[start] = 0
    shift = n.bit_length()
    mask = (1 << shift) - 1
    h0 = abs(er - sr) + abs(ec - sc)
    buckets = [[] for _ in range(h0 + 64)]
    buckets[h0].append(start)  # packed (g << shift) | cell, g = 0
    f = h0
    expansions = 0
    while True:
        while f < len(buckets) and not buckets[f]:
            f += 1
        if f >= len(buckets):
            return -1
        key = buckets[f].pop()
        u = key & mask
        gu = key >> shift
        if gu != g[u]:
            continue
        if u == goal:
            return gu
        expansions += 1
        if expansions > budget:
            return None
        ng = gu + 1
        packed = ng << shift
        r, c = divmod(u, w)
        hr = er - r
        if hr < 0:
            hr = -hr
        hc = ec - c
        if hc < 0:
            hc = -hc
        v = u - 1
        if sd[v] != 3 and (g[v] < 0 or ng < g[v]):
            g[v] = ng
            nf = ng + hr + (hc + 1 if c <= ec else hc - 1)
            if nf >= len(buckets):
                buckets.extend([] for _ in range(nf - len(buckets) + 64))
            buckets[nf].append(packed | v)
        v = u + 1
        if sd[v] != 3 and (g[v] < 0 or ng < g[v]):
            g[v] = ng
            nf = ng + hr + (hc + 1 if c >= ec else hc - 1)
            if nf >= len(buckets):
                buckets.extend([] for _ in range(nf - len(buckets) + 64))
            buckets[nf].append(packed | v)
        v = u - w
        if sd[v] != 3 and (g[v] < 0 or ng < g[v]):
            g[v] = ng
            nf = ng + hc + (hr + 1 if r <= er else hr - 1)
            if nf >= len(buckets):
                buckets.extend([] for _ in range(nf - len(buckets) + 64))
            buckets[nf].append(packed | v)
        v = u + w
        if sd[v] != 3 and (g[v] < 0 or ng < g[v]):
            g[v] = ng
            nf = ng + hc + (hr + 1 if r >= er else hr - 1)
            if nf >= len(buckets):
                buckets.extend([] for _ in range(nf - len(buckets) + 64))
            buckets[nf].append(packed | v)


def solve_block(block):
    """Answer for one maze given as bytes of LF-joined rows."""
    nl = block.find(b"\n")
    cols = len(block) if nl < 0 else nl
    si = block.find(b"S")
    ei = block.find(b"E")
    stride = cols + 1
    sr, sc = divmod(si, stride)
    er, ec = divmod(ei, stride)
    walls = block.count(b"#")
    if walls == 0:
        return abs(er - sr) + abs(ec - sc)
    w = cols + 2
    border = b"#" * w
    grid = bytearray(border + b"#" + block.replace(b"\n", b"##") + b"#" + border)
    sd = grid.translate(_TABLE)
    start = (sr + 1) * w + sc + 1
    goal = (er + 1) * w + ec + 1
    n = len(sd)
    if n > 3000 and walls * 3 < len(block):
        pocket = _goal_pocket(sd, start, goal, w, 4000)
        if pocket is not None:
            return pocket
        ans = _astar(sd, start, goal, w, max(8000, n // 8))
        if ans is not None:
            return ans
    return _bidir(sd, start, goal, w)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    answers = [
        str(solve_block(block))
        for block in data.rstrip(b"\n").split(b"\n\n")
        if block
    ]
    os.makedirs(out_dir, exist_ok=True)
    out_name = os.path.splitext(name)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as f:
        f.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
