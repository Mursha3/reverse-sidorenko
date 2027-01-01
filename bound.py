import math
from fractions import Fraction

DISC = ("0x1.de6b0b938da8cp+222", 1032, 348)
OUTER = ("0x1.28fd34c51b39bp+20", 20138, 25)
BOUND = (1149764, 10**6)


def whole(mantissa, exponent):
    value = Fraction(float.fromhex(mantissa)) * 2**exponent
    return value.numerator // value.denominator


def logarithm(value):
    shift = max(0, value.bit_length() - 900)
    return math.log(value >> shift) + shift * math.log(2)


def psi(e, n):
    return math.exp((2 * logarithm(e) - math.lgamma(n + 1)) / n)


def four_copies(e, n):
    words = (math.comb(4 * n, 2 * n) + math.comb(2 * n, n) ** 2) // 2
    return words * e**4, 4 * n


def exceeds(e, n, bound):
    numerator, denominator = bound
    return e * e * denominator**n > math.factorial(n) * numerator**n


e = whole(DISC[0], DISC[1])
n = DISC[2]
print("P", n, "%.7f" % psi(e, n), flush=True)
e = whole(OUTER[0], OUTER[1]) * e ** OUTER[2]
n = OUTER[2] * n
print("Q[P]", n, "%.7f" % psi(e, n), flush=True)
for step in range(1, 4):
    e, n = four_copies(e, n)
    print("N step", step, n, "%.7f" % psi(e, n), flush=True)
print("C >", BOUND[0] / BOUND[1], "in whole numbers:", exceeds(e, n, BOUND), flush=True)
