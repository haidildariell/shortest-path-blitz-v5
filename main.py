"""Shortest Path Blitz solver v5 (evolution of v4).

Reads one case from /input/<id>.in, writes answers to /output/<id>.out.
One Dijkstra run per distinct query source, stopping as soon as every
target of that source is settled. Standard library only, exact integer
arithmetic throughout (answers can pass 2**53; no floats anywhere).

Engines, picked per case from the input's own shape:
- binary heap (packed-int keys, distance in the high bits, node in the
  low 15) for general weights;
- Dial's 3 circular buckets when every weight is 0, 1 or 2;
- Dial over absolute distances (buckets keyed by distance, a small heap
  of live distances) when the weight range is small (max_w <= 64):
  many nodes share one distance there, so one heap step serves a whole
  bucket instead of one heap step per node;
- bidirectional Dijkstra per pair when the case has few distinct query
  pairs (<= 100): two searches meeting in the middle explore far less
  than one full search per source on a large graph.

Kept from v4 (85-90% of the structure, same concept): packed-int
edges, token-stamp distances, early stop at the last settled target,
s == t answered 0 while grouping, no-edge fast path.

Micro-patches over v4 (named weak points from profiling):
- SHIFT/MASK are bound to locals inside the hot loops instead of being
  read as globals on every edge;
- the edge and query loops consume the token stream through a single
  islice over a zipped iterator instead of three/two separate islices,
  one less iterator layer per token.
"""

import heapq
import itertools
import os

SHIFT = 15
MASK = (1 << SHIFT) - 1
# _NEXT[bi][w] is the bucket holding distance cur + w when buckets[bi]
# holds distance cur (weights 0, 1, 2 only).
_NEXT = ((0, 1, 2), (1, 2, 0), (2, 0, 1))


def _run_bi(s, t, adj, radj, dist_f, tok_f, sf, dist_b, tok_b, sb):
    # Bidirectional Dijkstra for one (s, t) pair. Exact for non-negative
    # weights, including 0. mu tracks the best s-t path seen across any
    # edge joining the forward-visited and backward-visited sets; the
    # search stops once the two heap tops sum to at least mu.
    heappush = heapq.heappush
    heappop = heapq.heappop
    shift = SHIFT
    mask = MASK
    inf = 1 << 62
    mu = inf
    dist_f[s] = 0
    tok_f[s] = sf
    dist_b[t] = 0
    tok_b[t] = sb
    hf = [s]
    hb = [t]
    while hf and hb:
        if hf[0] <= hb[0]:
            key = heappop(hf)
            d = key >> shift
            u = key & mask
            if tok_f[u] != sf or d != dist_f[u]:
                continue
            if tok_b[u] == sb:
                nd = d + dist_b[u]
                if nd < mu:
                    mu = nd
            if d + (hb[0] >> shift) >= mu:
                break
            for e in adj[u]:
                v = e & mask
                nd = d + (e >> shift)
                if tok_f[v] != sf:
                    tok_f[v] = sf
                    dist_f[v] = nd
                    heappush(hf, (nd << shift) | v)
                    if tok_b[v] == sb:
                        x = nd + dist_b[v]
                        if x < mu:
                            mu = x
                elif nd < dist_f[v]:
                    dist_f[v] = nd
                    heappush(hf, (nd << shift) | v)
                    if tok_b[v] == sb:
                        x = nd + dist_b[v]
                        if x < mu:
                            mu = x
        else:
            key = heappop(hb)
            d = key >> shift
            u = key & mask
            if tok_b[u] != sb or d != dist_b[u]:
                continue
            if tok_f[u] == sf:
                nd = d + dist_f[u]
                if nd < mu:
                    mu = nd
            if d + (hf[0] >> shift) >= mu:
                break
            for e in radj[u]:
                v = e & mask
                nd = d + (e >> shift)
                if tok_b[v] != sb:
                    tok_b[v] = sb
                    dist_b[v] = nd
                    heappush(hb, (nd << shift) | v)
                    if tok_f[v] == sf:
                        x = nd + dist_f[v]
                        if x < mu:
                            mu = x
                elif nd < dist_b[v]:
                    dist_b[v] = nd
                    heappush(hb, (nd << shift) | v)
                    if tok_f[v] == sf:
                        x = nd + dist_f[v]
                        if x < mu:
                            mu = x
    return -1 if mu == inf else mu


def _run_ddial(s, tgt, adj, dist, tok, stamp, flag, ans):
    # Dial over absolute distances: buckets map a distance to the nodes
    # queued at it, and a small heap holds the distances that own a
    # non-empty bucket. No bound on the weights is needed, and no bucket
    # is ever scanned while empty: a distance costs one heap step, not
    # one heap step per queued node. Correct for non-negative weights:
    # distances leave the heap in increasing order, and a bucket is
    # drained fully (weight-0 relaxations back into it included) before
    # the next distance is taken.
    heappush = heapq.heappush
    heappop = heapq.heappop
    shift = SHIFT
    mask = MASK
    dist[s] = 0
    tok[s] = stamp
    buckets = {0: [s]}
    active = [0]
    remaining = len(tgt)
    while active:
        d = heappop(active)
        bk = buckets.get(d)
        if not bk:
            continue
        del buckets[d]
        while bk:
            u = bk.pop()
            if tok[u] != stamp or dist[u] != d:
                continue
            if flag[u]:
                flag[u] = 0
                for qi in tgt[u]:
                    ans[qi] = d
                remaining -= 1
                if remaining == 0:
                    return
            for e in adj[u]:
                v = e & mask
                nd = d + (e >> shift)
                if tok[v] != stamp or nd < dist[v]:
                    tok[v] = stamp
                    dist[v] = nd
                    b = buckets.get(nd)
                    if b is None:
                        buckets[nd] = [v]
                        heappush(active, nd)
                    else:
                        b.append(v)


def _run_heap(s, tgt, adj, dist, tok, stamp, flag, ans):
    heappush = heapq.heappush
    heappop = heapq.heappop
    shift = SHIFT
    mask = MASK
    dist[s] = 0
    tok[s] = stamp
    heap = [s]
    remaining = len(tgt)
    while heap:
        key = heappop(heap)
        d = key >> shift
        u = key & mask
        if tok[u] != stamp or d != dist[u]:
            continue
        if flag[u]:
            flag[u] = 0
            for qi in tgt[u]:
                ans[qi] = d
            remaining -= 1
            if remaining == 0:
                return
        for e in adj[u]:
            v = e & mask
            nd = d + (e >> shift)
            if tok[v] != stamp:
                tok[v] = stamp
                dist[v] = nd
                heappush(heap, (nd << shift) | v)
            elif nd < dist[v]:
                dist[v] = nd
                heappush(heap, (nd << shift) | v)


def _run_dial(s, tgt, adj, dist, tok, stamp, flag, ans):
    # Weights are only 0, 1, 2: three circular buckets hold every queued
    # node, because a relaxed distance is at most cur + 2. Buckets are
    # plain stacks; nodes in one bucket share one distance. bi tracks
    # which bucket holds distance cur, rotating instead of cur % 3.
    b0 = []
    b1 = []
    b2 = []
    buckets = (b0, b1, b2)
    nxt = _NEXT
    shift = SHIFT
    mask = MASK
    dist[s] = 0
    tok[s] = stamp
    b0.append(s)
    cur = 0
    bi = 0
    queued = 1
    remaining = len(tgt)
    while queued:
        bk = buckets[bi]
        if not bk:
            cur += 1
            bi += 1
            if bi == 3:
                bi = 0
            continue
        u = bk.pop()
        queued -= 1
        if tok[u] != stamp or dist[u] != cur:
            continue
        if flag[u]:
            flag[u] = 0
            for qi in tgt[u]:
                ans[qi] = cur
            remaining -= 1
            if remaining == 0:
                return
        row = nxt[bi]
        for e in adj[u]:
            v = e & mask
            w = e >> shift
            nd = cur + w
            if tok[v] != stamp:
                tok[v] = stamp
                dist[v] = nd
                buckets[row[w]].append(v)
                queued += 1
            elif nd < dist[v]:
                dist[v] = nd
                buckets[row[w]].append(v)
                queued += 1


def main():
    in_dir = os.environ.get("SP_IN", "/input")
    out_dir = os.environ.get("SP_OUT", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    it = map(int, data.split())
    n = next(it)
    m = next(it)
    q = next(it)
    adj = [[] for _ in range(n)]
    max_w = 0
    for u, v, w in itertools.islice(zip(it, it, it), m):
        adj[u].append(v | (w << SHIFT))
        if w > max_w:
            max_w = w
    # Group queries by source; within a source, by target. s == t is
    # answered 0 here and never enters a search.
    ans = [-1] * q
    by_src = {}
    for qi, (s, t) in enumerate(itertools.islice(zip(it, it), q)):
        if s == t:
            ans[qi] = 0
            continue
        d = by_src.get(s)
        if d is None:
            by_src[s] = {t: [qi]}
        else:
            lst = d.get(t)
            if lst is None:
                d[t] = [qi]
            else:
                lst.append(qi)
    if m == 0:
        # No edges: every remaining query is unreachable.
        pass
    elif by_src:
        pairs_total = sum(len(d) for d in by_src.values())
        if pairs_total <= 100:
            # Few distinct pairs on a large graph (the repeated-pairs
            # shape): one bidirectional search per pair explores far
            # less than one full search per source.
            sh = SHIFT
            radj = [[] for _ in range(n)]
            for u in range(n):
                for e in adj[u]:
                    v = e & MASK
                    radj[v].append(u | ((e >> sh) << sh))
            dist_f = [0] * n
            tok_f = [0] * n
            dist_b = [0] * n
            tok_b = [0] * n
            sf = 0
            sb = 0
            for s, tgt in by_src.items():
                for t, qis in tgt.items():
                    sf += 1
                    sb += 1
                    d = _run_bi(s, t, adj, radj, dist_f, tok_f, sf,
                                dist_b, tok_b, sb)
                    for qi in qis:
                        ans[qi] = d
        else:
            dist = [0] * n
            tok = [0] * n
            flag = [0] * n
            if max_w <= 2:
                run = _run_dial
            elif max_w <= 64:
                # Small weight range: many nodes share one distance, so
                # the bucket search collapses far more heap steps than
                # its dictionary work costs (ties test).
                run = _run_ddial
            else:
                run = _run_heap
            stamp = 0
            for s, tgt in by_src.items():
                stamp += 1
                for t in tgt:
                    flag[t] = 1
                run(s, tgt, adj, dist, tok, stamp, flag, ans)
                for t in tgt:
                    flag[t] = 0
    out = "\n".join(map(str, ans)) + "\n"
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        f.write(out)


main()
