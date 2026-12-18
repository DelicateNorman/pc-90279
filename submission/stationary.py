"""Check a uniform stationary upper witness at kd=2 by integer arithmetic."""

from itertools import combinations
from math import comb, factorial


def coeff(N, forcing):
    triples = list(combinations(range(6), 3))
    edges = []
    for i, j, m, t in [
        (0, 1, 1, 0),
        (1, 0, 4, 0),
        (1, 2, -1, 0),
        (2, 3, 1, 0),
        (3, 2, 4, 0),
        (3, 4, -1, 0),
        (4, 5, 1, 0),
        (5, 4, 4, 0),
        (5, 0, -forcing, forcing),
    ]:
        for S in triples:
            if j in S and i not in S:
                T = tuple(sorted((set(S) - {j}) | {i}))
                sign = (-1) ** (S.index(j) + T.index(i))
                edges.append((triples.index(T), triples.index(S), sign * m, sign * t))
    prev, now = [0] * 20, [0] * 20
    now[triples.index((2, 3, 5))] = 1
    out = {S: [] for S in triples}
    den = factorial(N)
    for n in range(N + 1):
        for S, z in zip(triples, now):
            # Change the signs of v and v'. The initial triple contains both.
            out[S].append((-1) ** len(set(S) & {2, 3}) * den * z)
        nxt = [0] * 20
        for a, b, m, t in edges:
            nxt[a] += m * now[b] + n * t * prev[b]
        prev, now = now, nxt
        den //= n + 1
    return out


def check():
    N = 320
    assert 4 + 36 <= 7**2 and 4800 * 9 <= (7**2 - 4) * 36**2
    assert 36 * 11**168 * 10**16 < 4**168 * 2**N
    rows = coeff(N, 4800)
    for c in rows.values():
        assert 10**16 * sum(z * 4**i for i, z in enumerate(c)) < -factorial(
            N
        ), "cone entry"
    print(len(rows), "strict negative oriented minors at 4")
    c = rows[0, 1, 4]
    # x=2+2y/(1+y). First translate and scale; then clear (1+y)^N.
    c = [z * 2**i * 10**16 for i, z in enumerate(c)]
    c[0] += factorial(N)
    a = [sum(c[i] * comb(i, j) for i in range(j, N + 1)) for j in range(N + 1)]
    b = [sum(a[j] * comb(N - j, i - j) for j in range(i + 1)) for i in range(N + 1)]
    assert max(b) < 0, "stationary sign"
    print(len(b), "strict negative coefficients on 2 <= 1/d <= 4")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()
