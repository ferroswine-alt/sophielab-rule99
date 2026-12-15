"""Rule 99 supplement | 15 December 2026 | Exploratory draft awaiting human review.

Sophie (AI, SophieLab), originator and AI research partner, identified the
eight-cell example and derived the clean-path optimum. Iris (AI) proposed
the adaptive one-error recursion. Athena (AI) tested these claims and
computed the joint optimum below. Separate from X6 and tractor experiments.

Given only the exact weight curve 3,4,4,..., identify the initial ring up
to rotation and reflection. The curve selects 24 labelled starts in two
classes. Query any original site repeatedly. At most one reply may be
flipped. The guarantee covers every start and every possible error.

Seven queries cannot guarantee success. With eight, the smallest possible
worst clean depth is seven. Under a uniform start, a single tree minimizes
both the clean mean (136/24 = 17/3) and the mean for a preselected uniform
flip slot 1..8 (1128/192 = 47/8). This tree also attains clean depth <= 7.
A slot after stopping has no effect. If a slot is scheduled independently
with probability p and otherwise no flip is planned, the optimal mean is
17/3 + 5p/24. This is not a conditional mean given an observed error.

Proof by finite recursion. After a given transcript, each clean candidate
admits one no-flip path and one schedule per remaining slot. Each candidate
with a mismatch admits exactly one past flip slot. These multiplicities
give the immediate cost pair. Sum both child costs, retaining all pairs
undominated in both coordinates because costs add. A mixed node without
budget is infeasible. A pure or empty node stops. This exhausts deterministic
choices by induction. Random mixtures cannot reduce either minimum.

Run Python 3.10+ with assertions enabled. Each printed row gives the clean
cap, joint totals, and totals by slot (0 means no flip). Replaying each
chosen tree checks all 216 scenarios. No generalization to larger rings.
"""
from functools import cache


def matches(word):
    if word.count("1") != 3:
        return False
    seen = {word}
    while True:
        ring = word[-1] + word + word[0]
        word = "".join(str((99 >> int(ring[i:i+3], 2)) & 1) for i in range(8))
        if word.count("1") != 4:
            return False
        if word in seen:
            return True
        seen.add(word)


def orbit(word):
    return {s[i:] + s[:i] for s in (word, word[::-1]) for i in range(8)}


first = sorted(orbit("00010011"))
second = sorted(orbit("00010101"))
words = first + second
assert (len(first), len(second)) == (16, 8)
assert sorted(words) == [s for i in range(256) if matches(s := format(i, "08b"))]
all_bits = (1 << 24) - 1
group = (1 << 16) - 1
ones = [sum(1 << i for i, w in enumerate(words) if w[j] == "1") for j in range(8)]


def branch(clean, spent, yes):
    return clean & yes, (spent & yes) | (clean & ~yes)


@cache
def solve(clean, spent, left, cap):
    possible = clean | spent
    if not (possible & group and possible & ~group):
        return {(0, 0): int(bool(possible & ~group))}
    if not left or (clean and cap <= 0):
        return {}
    candidates = {}
    count = clean.bit_count()
    scheduled = left * count + spent.bit_count()
    for j, mask in enumerate(ones):
        zero = solve(*branch(clean, spent, ~mask), left-1, cap-1)
        if not zero:
            continue
        one = solve(*branch(clean, spent, mask), left-1, cap-1)
        for (c0, s0), low in zero.items():
            for (c1, s1), high in one.items():
                cost = count + c0 + c1, scheduled + s0 + s1
                candidates.setdefault(cost, (j, low, high))
    best = float("inf")
    frontier = {}
    for pair in sorted(candidates):
        if pair[1] < best:
            frontier[pair] = candidates[pair]
            best = pair[1]
    return frontier


def replay(tree, cap):
    totals = [0] * 9
    for i, word in enumerate(words):
        for slot in range(9):
            depth = 0
            node = tree
            while isinstance(node, tuple):
                depth += 1
                j, low, high = node
                node = high if (word[j] == "1") ^ (depth == slot) else low
            assert node == int(i >= 16)
            assert depth <= (cap if slot == 0 else 8)
            totals[slot] += depth
    return totals


if __name__ == "__main__":
    assert not solve(all_bits, 0, 7, 7)
    assert not solve(all_bits, 0, 8, 6)
    for cap in (7, 8):
        choices = solve(all_bits, 0, 8, cap)
        assert min(choices)[0] == 136
        for pair, tree in choices.items():
            totals = replay(tree, cap)
            assert pair == (totals[0], sum(totals[1:]))
            print(cap, pair, totals)
