# sliding15-1227-entry

[![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/tachyon0215/sliding15-1227-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/tachyon0215/sliding15-1227-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Exact solver for the [Sliding 15-Puzzle Blitz: Fastest Solver](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
bounty. For each 4x4 board in the input file it writes the minimum
number of single-tile slides that solves the board.

The search is A* guided by two additive (disjoint) pattern databases.
Each database splits the 15 tiles into three groups of five; a group's
table, built offline by 0-1 BFS over the positions of its five tiles
plus the blank, gives the fewest slides of that group's tiles needed
to bring them home. The three group values of one split add up to an
admissible, consistent heuristic, and the program uses the maximum of
the two splits. Tables live in `table.txt` as one base64-encoded LZMA
stream holding, per abstract state, half the excess of the table value
over the group's Manhattan distance.

Run as `python3 -P -s main.py`; it reads the single file in `/input`
and writes the answers to the matching file in `/output`. With no
`/input` directory it reads boards from standard input instead.
