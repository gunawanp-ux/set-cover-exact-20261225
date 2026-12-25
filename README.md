# Exact Set Cover Benchmark

[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/gunawanp-ux/set-cover-exact-20261225/rank.svg)
![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/gunawanp-ux/set-cover-exact-20261225/reward.svg)

Exact minimum set cover for a batch of instances (U <= 40, M <= 64),
least CPU time wins. Output is one integer per instance: the minimum
number of subsets covering the universe, or -1 if impossible.

Approach: single-pass branch and bound over Python-int bitmasks,
maintaining an incumbent cover and searching only for something
strictly better. The incumbent starts greedy, tightened by
redundant-set removal and seeded randomised greedy restarts while a
gap remains. The root lower bound combines an incompatible-element
packing with a fractional packing bound (a greedy feasible dual of
the LP relaxation). Search branches on the uncovered element in the
fewest subsets, prunes when chosen + packing/cardinality bound
reaches the incumbent, and memoises the cheapest visit to each
uncovered mask. Empty, duplicate and dominated subsets are dropped
before searching.

Run: `python3 main.py` with `/input/<id>.in` present; answers land
in `/output/<id>.out`. Locally, with no `/input`, it reads stdin and
writes stdout.
