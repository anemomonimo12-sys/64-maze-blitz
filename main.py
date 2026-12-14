"""Fastest exact shortest-path solver for a batch of grid mazes.

Reads the single input file in $MAKEFUN_INPUT_DIR (default /input) and
writes one answer per maze to the matching .out file in
$MAKEFUN_OUTPUT_DIR (default /output): the fewest 4-directional steps
from 'S' to 'E', or -1 when unreachable.

Method: bidirectional breadth-first search, layer by layer, where each
frontier is a Python bigint bitset over the whole grid, so expanding a
layer is a handful of C-speed bigint shifts/ors/ands instead of a
Python step per cell.  The newline at the end of each input row is
translated to a wall cell, giving a padded row width of C+1 whose last
column is all walls; that stops left/right shifts wrapping between
rows with no extra masking.

Bitset layers cost the same however few cells the frontier holds, so
for long one-cell-wide corridors (serpentine / perfect mazes, where the
answer can be thousands of layers) a plain per-cell bidirectional BFS
over a bytearray is cheaper.  If the frontier is still tiny after 16
layers, and again after 48, and a large share of open cells have
degree two, the maze is restarted with the per-cell search; checking
that early bounds the discarded bitset work, and the degree-two share
keeps open or roomy mazes (where bitset layers win) on the bitset path
even when their frontier happens to start small.
"""

import os

# '.'/'S'/'E' -> open bit 1, '#' and the row-ending newline -> wall 0.
BIT_TRANS = bytes.maketrans(b".#SE\n", b"10110")
# Same layout as bytes: 0 = open, 1 = wall (newline column included).
CELL_TRANS = bytes.maketrans(b".#SE\n", bytes((0, 1, 0, 0, 1)))


def cell_solve(seg, width, start, exit_):
    """Bidirectional BFS over a bytearray grid (row width = C+1).

    Marks: 0 unvisited open, 1 wall, 2 visited from S, 3 visited from
    E.  A wall row is padded on both ends so neighbour indices p-1,
    p+1, p-width, p+width are always in range (the newline column
    absorbs left/right steps off the grid).  Expanding the smaller
    frontier one layer at a time, the first step onto a cell marked by
    the other side closes a shortest path: before the step the two
    visited sets are disjoint, which forces the two layer counts to
    sum to less than the answer, so the meeting step sums to exactly
    the answer.
    """
    grid = bytearray(b"\x01" * width + seg.translate(CELL_TRANS)
                     + b"\x01" * width)
    start += width
    exit_ += width
    grid[start] = 2
    grid[exit_] = 3
    front_a = [start]
    front_b = [exit_]
    dist = 0  # layers expanded from both sides together
    while front_a and front_b:
        if len(front_a) <= len(front_b):
            new = []
            append = new.append
            for p in front_a:
                q = p - 1
                v = grid[q]
                if v == 0:
                    grid[q] = 2
                    append(q)
                elif v == 3:
                    return dist + 1
                q = p + 1
                v = grid[q]
                if v == 0:
                    grid[q] = 2
                    append(q)
                elif v == 3:
                    return dist + 1
                q = p - width
                v = grid[q]
                if v == 0:
                    grid[q] = 2
                    append(q)
                elif v == 3:
                    return dist + 1
                q = p + width
                v = grid[q]
                if v == 0:
                    grid[q] = 2
                    append(q)
                elif v == 3:
                    return dist + 1
            front_a = new
        else:
            new = []
            append = new.append
            for p in front_b:
                q = p - 1
                v = grid[q]
                if v == 0:
                    grid[q] = 3
                    append(q)
                elif v == 2:
                    return dist + 1
                q = p + 1
                v = grid[q]
                if v == 0:
                    grid[q] = 3
                    append(q)
                elif v == 2:
                    return dist + 1
                q = p - width
                v = grid[q]
                if v == 0:
                    grid[q] = 3
                    append(q)
                elif v == 2:
                    return dist + 1
                q = p + width
                v = grid[q]
                if v == 0:
                    grid[q] = 3
                    append(q)
                elif v == 2:
                    return dist + 1
            front_b = new
        dist += 1
    return -1


def solve_maze(rows, cols, seg):
    """Shortest S->E steps for one maze, or -1.

    seg is the maze's raw input bytes: `rows` lines of `cols`
    characters, each ending in a newline, so the padded width is
    cols+1 and a cell's index in seg is its index in the padded grid.
    In the bitset the first cell is the most significant bit.
    """
    width = cols + 1
    cells = rows * width
    start = seg.find(83)  # 'S'
    exit_ = seg.find(69)  # 'E'
    open_cells = int(seg.translate(BIT_TRANS), 2)
    front_a = 1 << (cells - 1 - start)
    front_b = 1 << (cells - 1 - exit_)
    # Open cells neither side has visited yet.
    avail = open_cells ^ front_a ^ front_b
    dist = 0  # layers expanded from both sides together
    # The frontiers cannot meet before dist reaches the Manhattan
    # distance minus one, and the grid is bipartite, so the answer has
    # the Manhattan distance's parity: a meeting step is only possible
    # on layers where dist has meet_from's parity.  Skip the meeting
    # test (a full-width bigint AND) on every other layer.
    meet_from = (abs(start // width - exit_ // width)
                 + abs(start % width - exit_ % width) - 1)
    meet_parity = meet_from & 1
    # (layers done, max combined frontier, min degree-two share)
    checks = ((16, 10, 0.4), (48, 20, 0.35))
    check_i = 0
    next_check = checks[0][0]
    while front_a and front_b:
        cand = (front_a << 1) | (front_a >> 1) \
            | (front_a << width) | (front_a >> width)
        if dist >= meet_from and (dist & 1) == meet_parity \
                and cand & front_b:
            return dist + 1
        front_a = cand & avail
        avail ^= front_a
        dist += 1
        if not front_a:
            break
        cand = (front_b << 1) | (front_b >> 1) \
            | (front_b << width) | (front_b >> width)
        if dist >= meet_from and (dist & 1) == meet_parity \
                and cand & front_a:
            return dist + 1
        front_b = cand & avail
        avail ^= front_b
        dist += 1
        if dist == next_check:
            # Corridor check (see module docstring): a still-tiny
            # frontier in a degree-two-heavy maze means hundreds of
            # near-empty bitset layers ahead; per-cell BFS wins there.
            _, limit, threshold = checks[check_i]
            check_i += 1
            next_check = checks[check_i][0] if check_i < 2 else -1
            if cells >= 2500 and \
                    front_a.bit_count() + front_b.bit_count() <= limit:
                a = (open_cells << 1) & open_cells
                b = (open_cells >> 1) & open_cells
                c = (open_cells << width) & open_cells
                e = (open_cells >> width) & open_cells
                # Exactly two open neighbours: even parity, at least
                # one neighbour, and not all four.
                degree_two = open_cells & ~(a ^ b ^ c ^ e) \
                    & (a | b | c | e) & ~(a & b & c & e)
                if degree_two.bit_count() > open_cells.bit_count() * threshold:
                    return cell_solve(seg, width, start, exit_)
    return -1


def solve(data):
    """All answers for one input file, as output bytes."""
    nl = data.find(10)
    count = int(data[:nl])
    pos = nl + 1
    answers = []
    for _ in range(count):
        nl = data.find(10, pos)
        space = data.find(32, pos, nl)
        rows = int(data[pos:space])
        cols = int(data[space + 1:nl])
        seg_len = rows * (cols + 1)
        seg = data[nl + 1:nl + 1 + seg_len]
        pos = nl + 1 + seg_len
        answers.append(str(solve_maze(rows, cols, seg)))
    return ("\n".join(answers) + "\n").encode()


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(input_dir)[0]
    with open(os.path.join(input_dir, name), "rb") as f:
        data = f.read()
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    try:
        out = open(os.path.join(output_dir, out_name), "wb")
    except FileNotFoundError:
        os.makedirs(output_dir, exist_ok=True)
        out = open(os.path.join(output_dir, out_name), "wb")
    with out:
        out.write(solve(data))


if __name__ == "__main__":
    main()
