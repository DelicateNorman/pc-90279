"""Independent numerical audits; no input to the proof checker."""

from pathlib import Path
import json
from math import comb
from itertools import combinations

import numpy as np
from numpy.polynomial.legendre import legvander, leggauss, legint
from mpmath import mp
from stationary import coeff


def columns():
    # Direct scalar Taylor recurrences for w,v,Y; differentiate and take
    # the determinants only at evaluation, independently of exterior moves.
    mp.dps = 100
    N = 320
    rows = coeff(N, 4800)
    error = 0
    for x in [mp.mpf(2), mp.mpf("2.75"), mp.mpf(4)]:
        mat = mp.matrix(6, 3)
        for col in range(3):
            w, v, y = ([mp.mpf(0)] * (N + 2) for _ in range(3))
            [v, v, y][col][int(col != 0)] = mp.mpf(1)
            for j in range(N - 1):
                den = (j + 1) * (j + 2)
                w[j + 2] = (4 * w[j] - v[j]) / den
                v[j + 2] = (4 * v[j] - y[j]) / den
                y[j + 2] = (4 * y[j] - 4800 * (w[j] - (w[j - 1] if j else 0))) / den
            for i, p in enumerate([w, v, y]):
                val, der = mp.polyval(p[::-1], x, derivative=True)
                s = -1 if i == 1 else 1
                mat[2 * i, col] = s * val
                mat[2 * i + 1, col] = s * der
        for S in combinations(range(6), 3):
            direct = mp.det(mp.matrix([list(mat[i, :]) for i in S]))
            other = mp.polyval(rows[S][::-1], x) / mp.factorial(N)
            error = max(error, abs(direct - other))
    print("60 direct oriented minors, max absolute discrepancy", mp.nstr(error, 5))
    assert error < mp.mpf("1e-60")


def direct(row, deep):
    a, b, x, y, N, p, r, v = row
    eta = 4 / 3 if deep else 200 / (a + b)
    n = 40
    h, z = leggauss(64)
    E = legvander(h, n + 6)

    def primitive(U):
        return legint(U, lbnd=-1, axis=0)[:-1] / 2

    J = np.eye(n + 7)
    i, j = (0, 0) if deep else (2, 1)
    B = J[:, i : i + n]
    D = J[:, j : j + n]
    C = primitive(B)
    W = primitive(C)
    V = primitive(D)
    B, C, W, V, D = (E @ A for A in [B, C, W, V, D])

    def low(p):
        P = np.zeros((n, n))
        m = len(p)
        P[:m, :m] = np.array(p) * 1.0e-6
        return P

    P, Q = low(p), low(r)
    lift = np.zeros(2 * n)
    lift[:N] = v[:N]
    lift[n : n + N] = v[N:]
    lift *= 1.0e-10

    def inner(A, B):
        return (A.T * (z / 2)) @ B

    worst = 10
    count = 0
    for f in [0, 0.37, 1]:
        k = (x + f * (y - x)) / 2
        q = k * k
        M = inner(C, C) + q * inner(W, W)
        S = inner(V, V)
        W1 = np.eye(n) + P @ M
        V1 = eta * np.eye(n) + Q @ S
        Y = inner(V, W @ W1)
        for d in set([a / 100, (a + b) / 200, b / 100]):
            g = np.sqrt(1200 / d**5)
            F = inner(V @ V1, (d - 0.5 + (-1 if deep else 1) * h[:, None] / 2) * W)
            for alpha, beta in [(1, 0), (0, 1), (-1, -1)]:
                shift = (q + (0 if deep else 9)) / 2
                A = (
                    inner(B, B @ W1)
                    + 2 * q * inner(C, C @ W1)
                    + q * q * inner(W, W @ W1)
                    + alpha * shift * M @ W1
                )
                H = inner(D, D @ V1) + (q + beta * shift) * inner(V, V @ V1)
                if deep:
                    trace = (z / 2) @ D
                    H -= 2 / 3 * np.outer(trace, trace @ V1)
                for g1 in [g, 0]:
                    L = np.block([[A, -k * g1 * Y.T], [-k * g1 * F, H]])
                    if alpha < 0 and g1:
                        L += np.outer(lift, lift)
                    K = (L + L.T) / 2
                    diag = np.sqrt(K.diagonal())
                    e = np.linalg.eigvalsh(K / diag[:, None] / diag)[0]
                    assert e > 1.0e-9, (a, x, k, e)
                    worst = min(e, worst)
                    count += 1
    return worst, count


if __name__ == "__main__":
    columns()
    for deep, name in enumerate(["cert", "far"]):
        rows = json.loads(Path(__file__).with_name(name + ".json").read_text())
        tests = [direct(row, deep) for row in rows]
        print(
            name,
            sum(j for i, j in tests),
            "80 by 80 samples; min diagonally scaled eigenvalue",
            min(i for i, j in tests),
        )
