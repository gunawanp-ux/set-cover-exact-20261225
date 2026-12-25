"""Exact minimum set cover via single-pass branch and bound.

The solver maintains an incumbent cover and searches for anything
strictly better, rather than asking a sequence of yes/no questions:

  * the incumbent starts as a greedy cover, tightened by redundant-set
    removal and, while a gap to the lower bound remains, a handful of
    seeded randomised greedy restarts;
  * the lower bound at the root combines a maximal packing of pairwise
    incompatible elements with a fractional packing bound (a greedy
    feasible dual of the LP relaxation);
  * the search branches on the uncovered element contained in the
    fewest subsets, tries its subsets largest-first, prunes whenever
    chosen + packing bound reaches the incumbent, and memoises the
    cheapest visit to each uncovered mask so no state is re-expanded
    at a higher cost.

Subsets are Python-int bitmasks; empty, duplicate and dominated
subsets are dropped before searching.  Reads /input/<id>.in and
writes /output/<id>.out (stdin/stdout when run locally).
"""

import math
import os
import random
import sys

sys.setrecursionlimit(10000)


class CoverSolver:
    def __init__(self, universe_size, subsets):
        self.size = universe_size
        self.full = (1 << universe_size) - 1
        unique = sorted({s for s in subsets if s},
                        key=int.bit_count, reverse=True)
        self.sets = []
        for candidate in unique:
            if not any(candidate & ~kept == 0 for kept in self.sets):
                self.sets.append(candidate)
        self.holders = [[] for _ in range(universe_size)]
        for index, mask in enumerate(self.sets):
            rest = mask
            while rest:
                bit = rest & -rest
                self.holders[bit.bit_length() - 1].append(index)
                rest ^= bit
        conflict = []
        for element in range(universe_size):
            union = 0
            for index in self.holders[element]:
                union |= self.sets[index]
            conflict.append(union)
        # (element bit, holder masks) rarest element first, and
        # (element bit, conflict mask) tightest neighbourhood first.
        self.rare_bits = [
            (1 << e, [self.sets[i] for i in self.holders[e]])
            for e in sorted(range(universe_size),
                            key=lambda e: len(self.holders[e]))]
        self.pack_pairs = [
            (1 << e, conflict[e])
            for e in sorted(range(universe_size),
                            key=lambda e: conflict[e].bit_count())]
        self.largest = self.sets[0].bit_count() if self.sets else 1
        self.best = None

    def packing_bound(self, uncovered, cap):
        """Incompatible-element packing, stopping once past `cap`,
        combined with the cardinality bound (no subset covers more
        than `largest` new elements)."""
        bound = 0
        rest = uncovered
        for bit, neighbourhood in self.pack_pairs:
            if rest & bit:
                bound += 1
                if bound > cap:
                    return bound
                rest &= ~neighbourhood
                if not rest:
                    break
        by_size = -(-uncovered.bit_count() // self.largest)
        return bound if bound > by_size else by_size

    def fractional_bound(self):
        """Greedy feasible LP dual at the root: weights w_e >= 0 with
        sum of w_e over any one subset at most 1, so sum(w_e) bounds
        every cover from below."""
        load = [0.0] * len(self.sets)
        total = 0.0
        order = sorted(range(self.size), key=lambda e: len(self.holders[e]))
        for element in order:
            tightest = 0.0
            for index in self.holders[element]:
                if load[index] > tightest:
                    tightest = load[index]
            room = 1.0 - tightest
            if room > 0.0:
                total += room
                for index in self.holders[element]:
                    load[index] += room
        return math.ceil(total - 1e-9)

    def greedy(self, rng=None):
        uncovered = self.full
        chosen = []
        while uncovered:
            best_gain = -1
            pool = []
            for index, mask in enumerate(self.sets):
                gain = (mask & uncovered).bit_count()
                if gain > best_gain:
                    best_gain = gain
                    pool = [index]
                elif gain == best_gain:
                    pool.append(index)
            if rng is not None:
                pool = [i for i, mask in enumerate(self.sets)
                        if (mask & uncovered).bit_count() >= best_gain - 1]
                pick = rng.choice(pool)
            else:
                pick = pool[0]
            chosen.append(pick)
            uncovered &= ~self.sets[pick]
        for index in list(reversed(chosen)):
            rest = 0
            for other in chosen:
                if other != index:
                    rest |= self.sets[other]
            if rest == self.full:
                chosen.remove(index)
        return chosen

    def search(self, uncovered, chosen, seen):
        if not uncovered:
            if chosen < self.best:
                self.best = chosen
            return
        if chosen + self.packing_bound(uncovered,
                                        self.best - chosen - 1) >= self.best:
            return
        previous = seen.get(uncovered)
        if previous is not None and previous <= chosen:
            return
        seen[uncovered] = chosen
        for bit, options in self.rare_bits:
            if uncovered & bit:
                break
        # Holder lists inherit the largest-first subset order, so the
        # biggest subsets are tried first with no per-node sorting.
        for mask in options:
            self.search(uncovered & ~mask, chosen + 1, seen)

    def solve(self):
        union = 0
        for mask in self.sets:
            union |= mask
        if union != self.full:
            return -1
        if not self.full:
            return 0
        self.best = len(self.greedy())
        lower = max(self.packing_bound(self.full, self.best),
                    self.fractional_bound())
        if lower < self.best:
            rng = random.Random(20261225 + self.size * 131 + len(self.sets))
            for _ in range(8):
                trial = len(self.greedy(rng))
                if trial < self.best:
                    self.best = trial
                    if self.best <= lower:
                        break
        if lower < self.best:
            self.search(self.full, 0, {})
        return self.best


def main():
    try:
        name = os.listdir("/input")[0]
        with open("/input/" + name, "rb") as handle:
            data = handle.read()
        output_path = "/output/" + name.rsplit(".in", 1)[0] + ".out"
    except OSError:
        data = sys.stdin.buffer.read()
        output_path = None

    numbers = list(map(int, data.split()))
    answers = []
    if numbers:
        pos = 1
        for _ in range(numbers[0]):
            universe_size, subset_count = numbers[pos], numbers[pos + 1]
            pos += 2
            subsets = []
            for _ in range(subset_count):
                size = numbers[pos]
                pos += 1
                mask = 0
                for element in numbers[pos:pos + size]:
                    mask |= 1 << element
                pos += size
                subsets.append(mask)
            answers.append(str(CoverSolver(universe_size, subsets).solve()))

    text = "\n".join(answers)
    if text:
        text += "\n"
    if output_path is None:
        sys.stdout.write(text)
    else:
        with open(output_path, "w") as handle:
            handle.write(text)


if __name__ == "__main__":
    main()
