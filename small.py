import math


def disc(limit):
    odd = range(-41, 42, 2)
    return [(2 * a - b, a + 2 * b) for a in odd for b in odd if a * a + b * b <= limit]


def square(side):
    steps = range(1 - side, side, 2)
    return [(2 * a - b, a + 2 * b) for a in steps for b in steps]


def precedes(p, q):
    return p[0] < q[0] and p[1] <= q[1]


def conjugate_precedes(p, q):
    return p[0] <= q[0] and p[1] > q[1]


def check_turns(points):
    assert {(y, -x) for x, y in points} == set(points)
    assert {(-x, -y) for x, y in points} == set(points)
    for p in points:
        for q in points:
            if p == q:
                continue
            related = [precedes(p, q), precedes(q, p), conjugate_precedes(p, q), conjugate_precedes(q, p)]
            assert sum(related) == 1
            assert precedes(p, q) == conjugate_precedes((p[1], -p[0]), (q[1], -q[0]))
            assert precedes(p, q) == precedes((-q[0], -q[1]), (-p[0], -p[1]))


def extensions(below):
    layer = {0: 1}
    for _ in below:
        following = {}
        for ideal, count in layer.items():
            for i, needed in enumerate(below):
                if not ideal >> i & 1 and ideal & needed == needed:
                    larger = ideal | 1 << i
                    following[larger] = following.get(larger, 0) + count
        layer = following
    return sum(layer.values())


def with_chains(relation, size, length):
    below = []
    for j in range(size):
        for k in range(length):
            needed = 0
            for i in range(size):
                if relation(i, j):
                    needed |= (2**length - 1) << i * length
            needed |= (2**k - 1) << j * length
            below.append(needed)
    return below


def count(points, length=1):
    return extensions(with_chains(lambda i, j: precedes(points[i], points[j]), len(points), length))


check_turns(disc(442))
check_turns(square(5))
print("points", len(disc(442)), "and", len(square(5)), "turns hold")

for limit in (18, 34, 50):
    print("R", limit, "points", len(disc(limit)), "e(P) =", count(disc(limit)))
for side, length in ((4, 2), (4, 3), (5, 1)):
    value = count(square(side), length)
    print("side", side, "chain", length, "e(Q[C]) =", value, "logarithm %.6f" % math.log(value))

n_shape = {(0, 2), (1, 2), (1, 3)}
for n in range(1, 7):
    value = extensions(with_chains(lambda i, j: (i, j) in n_shape, 4, n))
    assert 2 * value == math.comb(4 * n, 2 * n) + math.comb(2 * n, n) ** 2
print("formula for N holds up to n = 6")
