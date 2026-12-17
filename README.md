# maze-shortest-path-py
[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Ezreal23/maze-shortest-path-py/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Ezreal23/maze-shortest-path-py/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Fastest exact shortest-path solver for grid mazes in pure Python 3.13
(standard library only, no network).

The input file holds one or more mazes separated by exactly one empty
line (no count line). Each maze is a rectangle of `#`, `.`, `S`, `E`.
For every maze the program writes one line: the fewest 4-directional
moves from `S` to `E`, or `-1` if `E` cannot be reached.

## Algorithm

Chosen per maze by wall density:

- No walls: Manhattan distance.
- Sparse walls: A* with the Manhattan heuristic over a bucket queue
  (Dial's algorithm — integer `f = g + h`, O(1) push/pop, LIFO within
  a bucket so the search dives along an optimal contour). A short BFS
  out of `E` first resolves a small walled pocket around `E`, and an
  expansion budget abandons A* for bidirectional BFS on mazes where
  the heuristic misleads.
- Dense walls: bidirectional BFS, one layer at a time (shallower side
  first), over a flat grid padded with a wall border so no move can
  wrap around an edge. Long serpentine corridors stay linear in the
  corridor length.

## Run

The program reads the only file in `$MAKEFUN_INPUT_DIR` (default
`/input`) and writes the matching `.out` file to
`$MAKEFUN_OUTPUT_DIR` (default `/output`):

```sh
python3.13 -P -s main.py
```
