#!/usr/bin/env python3
"""Exact checks for the mo-207565 research note. Python >=3.8, no I/O except stdout."""
from fractions import Fraction as F
from math import comb, isqrt


def require(ok, case):
    if not ok:
        raise ArithmeticError(case)


def primes_through(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i*i::i] = bytes((limit - i*i) // i + 1)
    return [i for i, flag in enumerate(sieve) if flag]


def column(values):
    row = list(values)
    out = []
    while row:
        out.append(row[0])
        row = [v - u for u, v in zip(row, row[1:])]
    return out


def direct(values, n):
    return sum((-1)**(n-j) * comb(n, j) * values[j] for j in range(n+1))


def height_check(d, n):
    a = -4*d[n]
    b = -4*d[n]-2*d[n+1]
    r = -4*d[n]-4*d[n+1]-d[n+2]
    require((0 < b < r and max(0, 2*b-r) < a < b)
            == (max(d[n:n+3]) < 0), ("height", n))


def local_check(p, d):
    # Includes two integer-scaled checks: the exact slope and the three-sign test.
    for n in range(1, 33):
        height_check(d, n)
        rhs = -sum((-1)**j * (2*j-n) * comb(n, j) * (p[j+1]-p[j])
                   for j in range(n+1))
        lhs = n * (-1)**(n+1) * (d[n+1] + 2*d[n])
        require(lhs == rhs, ("slope", n))


def quadratic(p, d, n, h):
    # Lower bound for d[n+1], in original integer units.
    total = sum(comb(n, v) * (p[n-v+1]-p[n-v]) * (v-h) * (v-h-1)
                for v in range(1, n+1, 2))
    return F(-2*n*h*d[n] - n*(n-1)*d[n-1] - total, h*(h+1))


def artificial(t):
    require(t >= 3 and t % 2 == 1, "t")
    a = [2, 3, 5, 8+t, 11+4*t, 11+10*t, 1+20*t]
    b = a.copy()
    b[3] -= 2
    for seq in (a, b):
        require(all(x < y for x, y in zip(seq, seq[1:])), "increasing")
        require(all(x % 2 for x in seq[1:]), "odd tail")
    da, db = column(a), column(b)
    require(da == [2, 1, 1, t, -1, -1, -1], "artificial A")
    require(db == [2, 1, 1, t-2, 7, -21, 39], "artificial B")
    height_check(da, 4)
    height_check(db, 4)
    H = a[-1] - 2
    def moment(seq, r):
        return sum(F(x-2, H)**r for x in seq)
    # Finite illustration only. The note gives a uniform proof for all r.
    errors = [abs(moment(a, r)-moment(b, r)) for r in range(65)]
    require(max(errors) == F(2, H) and errors[0] == 0, "moments")
    print(f"t={t}: d[3:7]={da[3:7]} -> {db[3:7]}, max error r=0..64: {max(errors)}")


def main():
    p = primes_through(59209)
    start_cap = 4096
    d = column(p[:start_cap+4])
    require(len(d) == 4100 and d[0] == 2, "endpoints")
    require(all(x % 2 for x in d[1:]), "oddness")
    require(d[1:17] == [1, 1, -1, 3, -9, 23, -53, 115, -237, 457, -801,
                         1213, -1389, 445, 3667, -15081], "initial differences")
    require(all(d[n] == direct(p, n) for n in range(1, 33)), "direct sum")
    local_check(p, d)
    print("d1..16:", d[1:17])
    print("Direct sum, slope and height checks: n=1..32 OK")
    counts = [0]*4
    for k in range(1, start_cap+1):
        if d[k] > 0:
            first = next((j for j in (1, 2, 3) if d[k+j] > 0), 0)
            counts[first] += 1
    require(counts == [0, 13, 2009, 22] and sum(counts) == 2044, "counts")
    print("k=1..4096, d through 4099, positive starts:", sum(counts), counts)
    k = next(k for k in range(1, start_cap+1)
             if d[k] > 0 and max(d[k+1:k+3]) < 0)
    n = k+2
    lo, h = max((quadratic(p, d, n, h), h) for h in range(1, n))
    require((k, h, lo) == (45, 23, 5571596700925) and 0 < lo <= d[n+1],
            "quadratic lower bound")
    print(f"First +-- at k={k}: d[k:k+4]={d[k:k+4]}, N={n}, h={h}, lower={lo}")
    shifted = [x for x in p if x >= 59167]
    require(shifted == [59167, 59183, 59197, 59207, 59209], "shifted primes")
    require(column(shifted)[1:] == [16, -2, -2, -2], "shifted differences")
    print("Shifted start:", shifted, column(shifted)[1:])
    for t in (3, 7, 51):
        artificial(t)
    print("PASS")


if __name__ == "__main__":
    main()
