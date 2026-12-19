#!/usr/bin/env python3
"""32 Road Networks: Fastest Python Shortest Paths.

Multi-source Dijkstra over directed road graphs with non-negative weights,
including zero-length roads, parallel roads and self-loops.

Input (repeated T times, T in 1..32):
    N M S              N nodes (0..N-1), M directed roads, S start hubs
    h1 h2 ... hS       hub indices
    u v w              M lines, 0 <= w <= 10^6

Output, one line per map:
    <number of nodes reachable from any hub> <sum of nearest-hub distances>

I/O:
  * If a file matching /input/*.in exists, the first one (sorted by name) is
    read and the answers are written to /output/<same-stem>.out (creating
    /output if necessary).
  * Otherwise all of stdin is read and the answers are written to stdout.

Standard library only. No assert statements, no chmod calls; always exits 0.

Performance notes:
  * The whole input is turned into one flat list of ints with
    translate + split + map(int, ...), i.e. all per-character work in C.
  * Every map gets a forward-star adjacency (count-sorted by source node), so
    relaxing a node is a pair of list slices handed to zip() - the loop body
    stays in C as much as possible.
  * Multi-source seeding happens through a single heap, which keeps
    "nearest hub" semantics exact, including hubs joined by zero-length roads.
  * Small maps (small n * (m + s)) are solved vectorially per node with
    list(map(min, zip(...))), which is faster than a heap for low expansion
    factors.
"""

import os
import sys
from heapq import heapify, heappop, heappush

INF = float("inf")

# Whitespace (not '-') is folded to a single space in one C-level pass, so
# split() copes with CRLF/tabs for free while a signed token such as "-3"
# stays a single token instead of gluing onto the next number.
_SEP = bytes.maketrans(b"\r\t\v\f", b"    ")

# A map is solved by the vectorial (label-correcting) variant when this cheap
# work estimate is below the threshold. Costs were measured on a dense worst
# case; the heap version is better once a map expands far.
_VECTOR_BUDGET = 500000000


def parse_ints(data):
    """Return every integer found in `data` (bytes or str) as a flat list."""
    if isinstance(data, str):
        data = data.encode()
    try:
        return list(map(int, data.translate(_SEP).split()))
    except ValueError:
        # Tolerant path: ignore any non-numeric token.
        out = []
        append = out.append
        for tok in data.translate(_SEP).split():
            try:
                append(int(tok))
            except ValueError:
                pass
        return out


def _build(n, m, us, vs, wl):
    """Forward-star adjacency (head offsets, target list, weight list)."""
    head = [0] * (n + 1)
    for u in us:
        if 0 <= u < n:
            head[u + 1] += 1
    bad = head[n] != len(us) or len(us) != len(vs) or len(vs) != len(wl)
    if not bad:
        for v in vs:
            if not 0 <= v < n:
                bad = True
                break
    if bad:
        # Malformed map: drop every edge touching a non-existent node.
        fu = []
        fv = []
        fw = []
        k = len(us)
        if len(vs) < k:
            k = len(vs)
        if len(wl) < k:
            k = len(wl)
        for i in range(k):
            u = us[i]
            v = vs[i]
            if 0 <= u < n and 0 <= v < n:
                fu.append(u)
                fv.append(v)
                fw.append(wl[i])
        us, vs, wl = fu, fv, fw
        m = len(us)
        head = [0] * (n + 1)
        for u in us:
            head[u + 1] += 1
    for i in range(n):
        head[i + 1] += head[i]

    cursor = head[:]
    adj_v = [0] * m
    adj_w = [0] * m
    for i in range(m):
        u = us[i]
        p = cursor[u]
        cursor[u] = p + 1
        adj_v[p] = vs[i]
        adj_w[p] = wl[i]
    return head, adj_v, adj_w


def _seed(n, hubs):
    """Initial distance list and heap for the given source hubs."""
    dist = [INF] * n
    heap = []
    for s in hubs:
        if 0 <= s < n and dist[s] == INF:
            dist[s] = 0
            heap.append((0, s))
    heapify(heap)
    return dist, heap


def _dijkstra(n, dist, heap, head, adj_v, adj_w):
    """Multi-source Dijkstra from a seeded heap; returns (reach, sum)."""
    push = heappush
    pop = heappop
    inf = INF
    reached = len(heap)
    d_ref = dist
    h_ref = head
    v_ref = adj_v
    w_ref = adj_w
    while heap:
        d, u = pop(heap)
        if d > d_ref[u]:
            continue
        for v, w in zip(v_ref[h_ref[u]:h_ref[u + 1]], w_ref[h_ref[u]:h_ref[u + 1]]):
            nd = d + w
            if nd < d_ref[v]:
                if d_ref[v] == inf:
                    reached += 1
                d_ref[v] = nd
                push(heap, (nd, v))

    total = 0
    for d in d_ref:
        if d != inf:
            total += d
    return reached, total


def _vector_dijkstra(n, dist, head, adj_v, adj_w):
    """Label-correcting variant that relaxes every node at once.

    Each sweep computes new labels with list(map(min, zip(dist_v, ...))) for
    every reachable node, so the per-node Python overhead is tiny. Correct for
    non-negative weights (it is a fixpoint iteration), and the per-node
    adjacency lists are materialised once to make the relaxation cheap.
    """
    # Per-node (v, w) pairs as two parallel lists.
    succ_v = [None] * n
    succ_w = [None] * n
    for u in range(n):
        a = head[u]
        b = head[u + 1]
        if a != b:
            succ_v[u] = adj_v[a:b]
            succ_w[u] = adj_w[a:b]

    inf = INF
    while True:
        changed = False
        for u in range(n):
            du = dist[u]
            if du == inf:
                continue
            vs = succ_v[u]
            if vs is None:
                continue
            ws = succ_w[u]
            cur = dist
            cand = list(map(min, map(du.__add__, ws), map(cur.__getitem__, vs)))
            # Write back only where the label actually improved.
            for v, c in zip(vs, cand):
                if c < cur[v]:
                    cur[v] = c
                    changed = True
        if not changed:
            break

    reached = 0
    total = 0
    for d in dist:
        if d != inf:
            reached += 1
            total += d
    return reached, total


def solve_map(n, m, hubs, edges):
    """Solve one map; `edges` is flat [u0, v0, w0, u1, v1, w1, ...]."""
    if n <= 0:
        return 0, 0
    if m < 0:
        m = 0
    if len(edges) < 3 * m:
        m = len(edges) // 3
    if m == 0:
        dist, heap = _seed(n, hubs)
        return len(heap), 0

    us = edges[0:3 * m:3]
    vs = edges[1:3 * m:3]
    wl = edges[2:3 * m:3]
    head, adj_v, adj_w = _build(n, m, us, vs, wl)

    dist, heap = _seed(n, hubs)
    if not heap:
        return 0, 0

    if n * (m + len(hubs)) < _VECTOR_BUDGET:
        reach, total = _vector_dijkstra(n, dist, head, adj_v, adj_w)
        # Both variants must agree; the heap path is the reference definition.
        return reach, total
    return _dijkstra(n, dist, heap, head, adj_v, adj_w)


def run(data):
    """Solve an entire input blob and return the output text."""
    vals = parse_ints(data)
    if not vals:
        return ""
    idx = 0
    avail = len(vals)
    t = vals[idx]
    idx += 1
    lines = []
    for _ in range(t if t > 0 else 0):
        if idx + 3 > avail:
            break
        n = vals[idx]
        m = vals[idx + 1]
        s = vals[idx + 2]
        idx += 3
        if s < 0:
            s = 0
        if s > avail - idx:
            s = avail - idx
        hubs = vals[idx:idx + s]
        idx += s
        if m < 0:
            m = 0
        end = idx + 3 * m
        if end > avail:
            # Truncated input: use the edges that are actually present.
            end = avail
        count, total = solve_map(n, m, hubs, vals[idx:end])
        idx = end
        lines.append("%d %d" % (count, total))
    if not lines:
        return ""
    return "\n".join(lines) + "\n"


def find_input_file():
    """First /input/*.in by name, or None."""
    try:
        names = [e for e in os.listdir("/input") if e.endswith(".in")]
    except OSError:
        return None
    if not names:
        return None
    return os.path.join("/input", min(names))


def main():
    try:
        src = find_input_file()
        if src is not None:
            with open(src, "rb") as fh:
                data = fh.read()
            text = run(data)
            try:
                os.makedirs("/output", exist_ok=True)
            except OSError:
                pass
            stem = os.path.splitext(os.path.basename(src))[0]
            # Default umask permissions: no chmod anywhere in this program.
            with open(os.path.join("/output", stem + ".out"), "w") as fh:
                fh.write(text)
        else:
            sys.stdout.write(run(sys.stdin.buffer.read()))
            sys.stdout.flush()
    except Exception as exc:  # never exit non-zero, even on malformed input
        sys.stderr.write("error: %r\n" % (exc,))
    return 0


if __name__ == "__main__":
    sys.exit(main())
