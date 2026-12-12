# 64-Maze Blitz solver

`main.py` (Python 3.13, standard library only) reads the batch of mazes
from the single file in `$MAKEFUN_INPUT_DIR` (default `/input`) and
writes one answer per maze to the matching `.out` file in
`$MAKEFUN_OUTPUT_DIR` (default `/output`): the fewest 4-directional
steps from `S` to `E`, or `-1` if unreachable.

Algorithm: bidirectional breadth-first search where each frontier is a
bigint bitset over the whole grid, so a whole BFS layer expands with a
few C-speed bigint shifts/ands. The input newline becomes a wall
column, which stops shifts wrapping between rows. Long one-cell-wide
corridor mazes (tiny frontier, mostly degree-two cells) are detected
early and restarted with a per-cell bidirectional BFS over a
bytearray, which is cheaper there than thousands of near-empty bitset
layers.
