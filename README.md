# 32 Road Networks: Fastest Python Shortest Paths

[![make.fun · u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5.svg)](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)
[![rank](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/mawenhao1028/road-networks-dec19-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)
[![reward](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/mawenhao1028/road-networks-dec19-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)

A pure-Python multi-source Dijkstra that solves up to 32 road networks per run: for each map it reports how many nodes are reachable from the start hubs and the sum of nearest-hub distances to them. Roads are directed and may be zero-length, parallel, or self-loops. The whole input is parsed in one C-level pass (`translate` + `split` + `map(int, ...)`), each map's edges are count-sorted into a flat forward-star adjacency so relaxation runs over list slices handed to `zip()`, and small maps switch to a vectorised label-correcting sweep that lets `map`/`min` do the per-node work. Standard library only, no assertions, no `chmod`, and the program always exits 0.

## Run it

```bash
python3 main.py < input.in
```

If a file matching `/input/*.in` exists, the first one (sorted by name) is read instead and the answers are written to `/output/<same-stem>.out`, creating `/output` if needed. Otherwise all of stdin is read and answers go to stdout.

Input format, repeated `T` times (`1 <= T <= 32`): a line `N M S` (`1 <= N <= 5000` nodes, `0 <= M <= 25000` directed roads, `1 <= S <= 10` hubs), a line of `S` hub indices, then `M` lines `u v w` with `0 <= w <= 10^6`. Output is one line per map:

```text
4 15
1 0
4 0
```

That example is the first line = reachable node count, second = sum of shortest distances from the nearest hub (shown as three maps, one line each).

---

Built for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5) · referral code `k3mzcbjk`
