"""Verify an exclusion of neutral oscillations for 0 < d <= 1/2."""

from functools import lru_cache
import json
from math import comb, isqrt
from pathlib import Path
import sys

from flint import fmpq as F, fmpq_mat as Mat, fmpz_mat as ZMat
import numpy as np
from stationary import check as stationary

if not __debug__:
    raise RuntimeError("Assertions required")


def eye(n):
    A = Mat(n, n)
    for i in range(n):
        A[i, i] = 1
    return A


def sym(A):
    return (A + A.transpose()) * F(1, 2)


@lru_cache(None)
def grams(n, deep):
    # Columns i integrate P_(i+2) twice or P_(i+1) once; deep: use P_i in both.
    L = n + 6
    D, I, Z = Mat(L, L), Mat(L, L), Mat(L, L)
    V, U = Mat(L, n), Mat(L, n)
    for i in range(n):
        V[i + (0 if deep else 2), i] = U[i + (0 if deep else 1), i] = 1
    for j in range(L):
        h = F(1, 2 * j + 1)
        D[j, j] = h
        if j:
            Z[j - 1, j] = j * h / 2
            I[j - 1, j] = -h / 2
        if j + 1 < L:
            Z[j + 1, j] = (j + 1) * h / 2
            I[j + 1, j] = h / 2
    if deep:
        I[0, 0] = F(1, 2)
        Z = -Z
    C, T = I * V, I * U
    W = I * C

    def square(A):
        return A.transpose() * D * A

    H = square(U)
    if deep:
        H[0, 0] -= F(2, 3)
    return (
        square(W),
        square(C),
        square(V),
        square(T),
        H,
        T.transpose() * D * W,
        T.transpose() * D * Z * W,
    )


def positive(A):
    # Floating point only suggests a change of basis; test exactly in Z.
    M, den = A.numer_denom()
    assert M == M.transpose()
    n = M.nrows()
    G = np.array(M.tolist(), dtype=float) / float(den)
    Z = np.linalg.inv(np.linalg.cholesky(G))
    s = 10**8
    Y = ZMat(np.rint(Z * s).astype(np.int64).tolist())
    E = Y * M * Y.transpose()
    c = den * s * s
    for i in range(n):
        E[i, i] -= c
    assert sum(z * z for z in E.entries()) < c * c, "integer congruence failed"


def hull(d, m):
    # round UP the reciprocal of a tangent value
    assert 5 * d > 3 * m
    a = 4800 / (m**3 * (5 * d - 3 * m) ** 2)
    s = 10**6
    u = F(isqrt(int(a.p) * s * s // int(a.q)) + 1, s)
    assert u * u >= a
    return u


def weights(l, u):
    # i-th Bernstein ordinate of k^j over [l,u]
    return [
        [
            sum(
                F(comb(j, b) * comb(i, b), comb(6, b)) * l ** (j - b) * (u - l) ** b
                for b in range(min(i, j) + 1)
            )
            for j in range(7)
        ]
        for i in range(7)
    ]


def pad(A, n):
    r = len(A)
    assert 0 < r <= n - 10 and all(len(row) == r for row in A)
    assert all(type(x) is int for row in A for x in row)
    P = Mat(n, n)
    for i in range(r):
        for j in range(r):
            P[i, j] = F(A[i][j], 10**6)
    assert P == P.transpose()
    return P


def box(row, deep):
    a, b, x, y, N, p, r, v = row
    assert all(type(z) is int for z in (a, b, x, y, N))
    assert a == b == 25 if deep else 25 <= a < b <= 50
    assert 0 <= x < y <= 64 and N >= 15
    assert len(v) == 2 * N and all(type(z) is int for z in v)
    l, u = F(x, 2), F(y, 2)
    m = F(a + b, 200)
    eta = F(4, 3) if deep else 1 / m
    ends = [(d, hull(d, m)) for d in ((m,) if deep else (F(a, 100), F(b, 100)))]
    for d, g in ends:
        assert (u * g * (1 + eta * F(3, 4))) ** 2 <= F(81, 100) * eta * (
            2 * N + (-3 if deep else 1)
        ) ** 6, "tail coupling"
    n = N + 5
    P, Q = pad(p, n), pad(r, n)
    if deep:
        for i in range(n):
            assert P[0, i] == P[1, i] == Q[0, i] == 0
    W, C, B, T, H, Y, Z = grams(n, deep)
    L0, L1, J = eye(n) + P * C, P * W, eta * eye(n) + Q * T
    vv = Mat(2 * n, 1)
    for i in range(N):
        vv[i, 0] = F(v[i], 10**10)
        vv[i + n, 0] = F(v[i + N], 10**10)
    lift = vv * vv.transpose()
    half = F(1, 2)
    coeffs = weights(l, u)
    count = 0
    tau = 0 if deep else 9
    for s, t in [(half, 0), (0, half), (-half, -half)]:
        D0, D1, D2 = B + tau * s * C, (2 + s) * C + tau * s * W, (1 + s) * W
        mech = [
            sym(D0 * L0),
            sym(D1 * L0 + D0 * L1),
            sym(D2 * L0 + D1 * L1),
            sym(D2 * L1),
        ]
        therm = [sym((H + tau * t * T) * J), sym((1 + t) * T * J)]
        pairs = list(ends)
        if s < 0:
            pairs.append((m, 0))
        for d, g in pairs:
            E1 = -g * half * (Y * L0 + J.transpose() * (Z + (d - half) * Y))
            E3 = -g * half * Y * L1
            for h in coeffs:
                X = mech[0] + h[2] * mech[1] + h[4] * mech[2] + h[6] * mech[3]
                D = therm[0] + h[2] * therm[1]
                E = h[1] * E1 + h[3] * E3
                A = Mat(
                    [
                        i + j
                        for i, j in zip(
                            X.tolist() + E.tolist(), E.transpose().tolist() + D.tolist()
                        )
                    ]
                )
                for i in range(N, n):
                    for j in range(N, n):
                        A[i, j] = B[i, j] * half
                        A[i + n, j + n] = H[i, j] * eta * half
                        A[i + n, j] = A[j, i + n] = 0
                positive(A + lift if s < 0 and g else A)
                count += 1
    return count


def check(rows, deep):
    assert 26**4 > 1200 * 4**5 * F(1, 3)
    assert 32**4 > 1200 * 4**5 * F(3, 4)
    assert type(rows) is list and rows
    count = 0
    for row in rows:
        count += box(row, deep)
        print("verified", row[:5], flush=True)
    if deep:
        for j in range(52):
            assert any(x <= j < y for a, b, x, y, *_ in rows), "deep cover"
    else:
        for i in range(25, 50):
            for j in range(64):
                assert any(
                    a <= i < b and x <= j < y for a, b, x, y, *_ in rows
                ), "cover"
    print(len(rows), "boxes;", count, "integer congruences; cover OK")


if __name__ == "__main__":
    stationary()
    path = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).with_name("cert.json")
    )
    check(json.loads(path.read_text()), False)
    check(json.loads(path.with_name("far.json").read_text()), True)
