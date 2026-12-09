# Shortest Path Blitz v5

[![make.fun](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![rank](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/haidildariell/shortest-path-blitz-v5/rank.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![reward](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/haidildariell/shortest-path-blitz-v5/reward.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)

Entry for the [Shortest Path Blitz bounty](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6): the fastest exact single-source shortest path solver for large sparse directed graphs with non-negative integer edge weights.

## How it works

`main.py` (Python 3.13, standard library only) reads one case from `/input/<id>.in` and writes one exact integer answer per query to `/output/<id>.out` (`-1` when unreachable, `0` when `s == t`).

One Dijkstra run per distinct query source, stopping as soon as every target of that source is settled. The search engine is picked per case from the input's own shape:

- **Binary heap** (packed-int keys) for general weights.
- **Dial's 3 circular buckets** when every weight is 0, 1 or 2.
- **Dial over absolute distances** when the weight range is small (`max_w <= 64`): buckets keyed by distance with a small heap of live distances, so one heap step serves a whole bucket of nodes sharing a distance.
- **Bidirectional Dijkstra per pair** when the case has few distinct query pairs (<= 100): two searches meeting in the middle explore far less than one full search per source on a large graph.

Edges are packed into a single int, distances are versioned with a per-source token stamp (no reset pass), and all arithmetic is exact integers — answers can pass 2^53, so no floats anywhere.

## Local timing (vs v4, same machine, CPU time, best of 11, interleaved A/B)

| Test | v4 | v5 | Ratio |
| --- | --- | --- | --- |
| repeated pairs | 77.5 ms | 57.0 ms | 0.74 |
| many ties | 77.3 ms | 58.7 ms | 0.76 |
| grid | 77.1 ms | 72.2 ms | 0.94 |
| fan-out | 76.0 ms | 74.9 ms | 0.99 |
| chain | 74.4 ms | 72.8 ms | 0.98 |
| random sparse | 68.9 ms | 67.3 ms | 0.98 |
| mixed | 60.2 ms | 59.9 ms | 1.00 |
| many sources | 38.9 ms | 38.4 ms | 0.99 |
| edge graphs | 17.6 ms | 17.4 ms | 0.99 |
| no edges | 0.6 ms | 0.6 ms | 1.00 |
| practice (kit) | 72.8 ms | 72.4 ms | 1.00 |

Total across the synthetic suite: 568.5 ms (v4) vs 519.1 ms (v5), about 0.91x. The two big wins are the repeated-pairs test (bidirectional search) and the many-ties test (distance-bucket Dial); the other tests are at parity, with the heap loop already at the CPython floor (eager parsing, cached int conversion, sort-based query grouping, merged relax branches, tiny-heap fast paths and a general Dial were all measured and rejected — each was slower or a wash).

Correctness: all synthetic cases match an independent reference Dijkstra; 2,200 randomized fuzz trials (weights 0/1/2, up to 64, up to 10^9, parallel edges, self-loops, unreachable pairs) pass with zero failures on all three engines; two runs produce byte-identical outputs.

## License

MIT — see [LICENSE](LICENSE).
