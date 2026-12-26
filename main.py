"""Exact 15-puzzle solver: A* guided by two additive pattern databases.

Each of the two tile partitions below splits the 15 tiles into three
groups of five.  For every group a pattern database was built offline
by 0-1 BFS over the abstract state (positions of the group's five
tiles plus the blank), where sliding a group tile costs 1 and sliding
any other tile costs 0.  The three group values of a partition add up
to an admissible, consistent heuristic, because every real move is
charged to exactly one group.  The search uses the maximum of the two
partition sums, which stays admissible and consistent.

The tables are stored in table.txt as base64-encoded LZMA streams.
Each table holds, in lexicographic (rank) order of the abstract
state, half the excess of the pattern-database value over the group's
Manhattan distance; that excess is always even, so the stored byte is
exact and the heuristic is Manhattan distance plus twice the stored
excesses.  Only the group containing the moved tile changes value on
a move, so each child needs two table readings, one per partition.
"""

import base64
import lzma
import os
import sys

PARTITIONS = (
    ((1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)),
    ((1, 2, 3, 4, 7), (5, 6, 9, 10, 13), (8, 11, 12, 14, 15)),
)
GROUPS = [group for partition in PARTITIONS for group in partition]


TABLE_SIZE = 5765760  # abstract states per group: P(16, 6)


def load_tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "table.txt")
    with open(path, "rb") as handle:
        blob = lzma.decompress(base64.b64decode(handle.read()))
    return [blob[i * TABLE_SIZE:(i + 1) * TABLE_SIZE] for i in range(len(GROUPS))]


TABLES = load_tables()

# For each tile: its group index, digit shift and table in each partition.
TILE_GROUPS = [None] * 16
TILE_SHIFTS = [None] * 16
TILE_TABLES = [None] * 16
for group_index, group in enumerate(GROUPS):
    for place, tile in enumerate(group):
        shift = 4 * (5 - place)
        if TILE_GROUPS[tile] is None:
            TILE_GROUPS[tile] = [group_index]
            TILE_SHIFTS[tile] = [shift]
            TILE_TABLES[tile] = [TABLES[group_index]]
        else:
            TILE_GROUPS[tile].append(group_index)
            TILE_SHIFTS[tile].append(shift)
            TILE_TABLES[tile].append(TABLES[group_index])

NEIGHBOURS = []
for cell in range(16):
    row, col = divmod(cell, 4)
    cells = []
    if row > 0:
        cells.append(cell - 4)
    if row < 3:
        cells.append(cell + 4)
    if col > 0:
        cells.append(cell - 1)
    if col < 3:
        cells.append(cell + 1)
    NEIGHBOURS.append(tuple((other, 4 * other, ~(15 << (4 * other))) for other in cells))

# One combined record per tile for the inner loop:
# (group, shift, table) in the first partition, then in the second.
TILE_INFO = [None] * 16
for tile in range(1, 16):
    TILE_INFO[tile] = (
        TILE_GROUPS[tile][0], TILE_SHIFTS[tile][0], TILE_TABLES[tile][0],
        TILE_GROUPS[tile][1], TILE_SHIFTS[tile][1], TILE_TABLES[tile][1],
    )

MANHATTAN = [[0] * 16 for _ in range(16)]
for tile in range(1, 16):
    goal = tile - 1
    for cell in range(16):
        MANHATTAN[tile][cell] = abs(cell // 4 - goal // 4) + abs(cell % 4 - goal % 4)

# Rank of an abstract state (five tile positions then the blank) in
# lexicographic order: the first three digits contribute through these
# precomputed tables, the last three through the formula in solve().
RANK_HEAD = [0] * 4096
MASK_HEAD = [0] * 4096
for index in range(4096):
    d0 = index >> 8
    d1 = (index >> 4) & 15
    d2 = index & 15
    used = 1 << d0
    c1 = d1 - (used & ((1 << d1) - 1)).bit_count()
    used |= 1 << d1
    c2 = d2 - (used & ((1 << d2) - 1)).bit_count()
    used |= 1 << d2
    RANK_HEAD[index] = d0 * 360360 + c1 * 24024 + c2 * 1716
    MASK_HEAD[index] = used


def excess(table, packed, blank):
    """Stored excess for the group whose tile positions pack to `packed`."""
    head = packed >> 12
    used = MASK_HEAD[head]
    d3 = (packed >> 8) & 15
    c3 = d3 - (used & ((1 << d3) - 1)).bit_count()
    used |= 1 << d3
    d4 = (packed >> 4) & 15
    c4 = d4 - (used & ((1 << d4) - 1)).bit_count()
    used |= 1 << d4
    c5 = blank - (used & ((1 << blank) - 1)).bit_count()
    return table[RANK_HEAD[head] + c3 * 132 + c4 * 11 + c5]


def solve(board):
    """Minimum number of slides solving one board, by bucket A*.

    Buckets are indexed by f = g + h and, inside one f, by g with the
    largest g opened first; that tie order keeps expansions close to
    the number of boards with f below the optimum.
    """
    position = [0] * 16
    for cell, tile in enumerate(board):
        position[tile] = cell
    packed = [0] * 6
    stored = [0] * 6
    excess_sum = [0, 0]
    manhattan = 0
    for tile in range(1, 16):
        manhattan += MANHATTAN[tile][position[tile]]
    for group_index, group in enumerate(GROUPS):
        value = 0
        for tile in group:
            value = (value << 4) | position[tile]
        packed[group_index] = value << 4
        stored[group_index] = excess(TABLES[group_index], packed[group_index], position[0])
        excess_sum[group_index // 3] += stored[group_index]
    state = 0
    for cell, tile in enumerate(board):
        state |= tile << (4 * cell)
    heuristic = manhattan + 2 * max(excess_sum)
    buckets = [[[] for _ in range(80)] for _ in range(160)]
    deepest = [-1] * 160
    buckets[heuristic][0].append(
        (state, position[0], packed, stored,
         excess_sum[0], excess_sum[1], manhattan, 0)
    )
    deepest[heuristic] = 0
    seen = {state: 0}
    seen_get = seen.get
    neighbours = NEIGHBOURS
    tile_info = TILE_INFO
    manhattan_table = MANHATTAN
    rank_head = RANK_HEAD
    mask_head = MASK_HEAD
    current_f = heuristic
    while True:
        while True:
            while deepest[current_f] >= 0 and not buckets[current_f][deepest[current_f]]:
                deepest[current_f] -= 1
            if deepest[current_f] >= 0:
                break
            current_f += 1
        state, blank, packed, stored, sum0, sum1, manhattan, g = \
            buckets[current_f][deepest[current_f]].pop()
        if manhattan == 0:
            return g
        if seen_get(state, 999) < g:
            continue
        next_g = g + 1
        blank_shift = 4 * blank
        blank_mask = ~(15 << blank_shift)
        for neighbour, neighbour_shift, neighbour_mask in neighbours[blank]:
            tile = (state >> neighbour_shift) & 15
            next_state = state & blank_mask & neighbour_mask | (tile << blank_shift)
            if seen_get(next_state, 999) <= next_g:
                continue
            seen[next_state] = next_g
            group0, shift0, table0, group1, shift1, table1 = tile_info[tile]
            delta = blank - neighbour
            # excess() inlined for both partitions: this is the hot loop.
            packed0 = packed[group0] + (delta << shift0)
            head = packed0 >> 12
            used = mask_head[head]
            digit = (packed0 >> 8) & 15
            rank = rank_head[head] + (digit - (used & ((1 << digit) - 1)).bit_count()) * 132
            used |= 1 << digit
            digit = (packed0 >> 4) & 15
            rank += (digit - (used & ((1 << digit) - 1)).bit_count()) * 11
            used |= 1 << digit
            stored0 = table0[rank + neighbour - (used & ((1 << neighbour) - 1)).bit_count()]
            next_sum0 = sum0 - stored[group0] + stored0
            packed1 = packed[group1] + (delta << shift1)
            head = packed1 >> 12
            used = mask_head[head]
            digit = (packed1 >> 8) & 15
            rank = rank_head[head] + (digit - (used & ((1 << digit) - 1)).bit_count()) * 132
            used |= 1 << digit
            digit = (packed1 >> 4) & 15
            rank += (digit - (used & ((1 << digit) - 1)).bit_count()) * 11
            used |= 1 << digit
            stored1 = table1[rank + neighbour - (used & ((1 << neighbour) - 1)).bit_count()]
            next_sum1 = sum1 - stored[group1] + stored1
            tile_manhattan = manhattan_table[tile]
            next_manhattan = manhattan + tile_manhattan[blank] - tile_manhattan[neighbour]
            next_heuristic = next_manhattan + 2 * (next_sum0 if next_sum0 > next_sum1 else next_sum1)
            next_packed = list(packed)
            next_packed[group0] = packed0
            next_packed[group1] = packed1
            next_stored = list(stored)
            next_stored[group0] = stored0
            next_stored[group1] = stored1
            next_f = next_g + next_heuristic
            buckets[next_f][next_g].append(
                (next_state, neighbour, next_packed, next_stored,
                 next_sum0, next_sum1, next_manhattan, next_g)
            )
            if next_g > deepest[next_f]:
                deepest[next_f] = next_g


def main():
    input_dir = "/input"
    names = []
    if os.path.isdir(input_dir):
        names = [name for name in os.listdir(input_dir) if name.endswith(".in")]
    if names:
        name = sorted(names)[0]
        with open(os.path.join(input_dir, name), "rb") as handle:
            numbers = list(map(int, handle.read().split()))
        answers = [solve(numbers[i:i + 16]) for i in range(0, len(numbers), 16)]
        output = "".join("%d\n" % answer for answer in answers)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as handle:
            handle.write(output)
    else:
        numbers = list(map(int, sys.stdin.read().split()))
        answers = [solve(numbers[i:i + 16]) for i in range(0, len(numbers), 16)]
        sys.stdout.write("".join("%d\n" % answer for answer in answers))


if __name__ == "__main__":
    main()
