"""Optional floating search. Use an EMPTY output directory, then check independently.
base is from our original question #2711 (heatmode/galerkin.py)."""

from pathlib import Path
import numpy as np
from math import comb
import sys
from scipy.linalg import block_diag, eigh
from scipy.optimize import minimize
from functools import lru_cache
from numpy.polynomial.legendre import legint


@lru_cache(None)
def base(N):
    i = np.arange(N + 1, dtype=float)
    D = np.diag(1 / (2 * i + 1))
    X = np.zeros_like(D)
    j = np.arange(N)
    X[j + 1, j] = (j + 1) / (2 * j + 1)
    X[j, j + 1] = (j + 1) / (2 * j + 3)
    # multiplication by x projected
    J = np.eye(N + 1)

    def prim(P):
        return legint(P, axis=0, lbnd=-1)[:-1, :] / 2

    U = J[:, 1:N]
    V = prim(U)
    B = J[:, 2 : N - 1]
    C = prim(B)
    W = prim(C)
    return (
        W.T @ D @ W,
        C.T @ D @ C,
        B.T @ D @ B,
        V.T @ D @ V,
        U.T @ D @ U,
        V.T @ D @ W,
        V.T @ D @ X @ W / 2,
    )


@lru_cache(None)
def near(n):
    N = n + 4
    w, c, b, T, H, Y, Z = base(N)
    return (w[:n, :n], c[:n, :n], b[:n, :n], T[:n, :n], H[:n, :n], Y[:n, :n], Z[:n, :n])


@lru_cache(None)
def basis(n):
    L = n + 6
    D = np.diag(1 / (2 * np.arange(L) + 1))
    I = np.zeros_like(D)
    Z = np.zeros_like(D)
    I[0, 0] = 0.5
    for j in range(L - 1):
        if j:
            I[j - 1, j] = -0.5 / (2 * j + 1)
            Z[j - 1, j] = -j / 2 / (2 * j + 1)
        I[j + 1, j] = 0.5 / (2 * j + 1)
        Z[j + 1, j] = -(j + 1) / 2 / (2 * j + 1)
    E = np.eye(L)[:, :n]
    C = I @ E
    W = I @ C

    def sq(X):
        return X.T @ D @ X

    H = sq(E).copy()
    H[0, 0] -= 2 / 3
    return sq(W), sq(C), sq(E), sq(C), H, C.T @ D @ W, C.T @ D @ Z @ W


def bern(deg=6):
    return np.linalg.inv(
        [
            [comb(deg, j) * t**j * (1 - t) ** (deg - j) for j in range(deg + 1)]
            for t in np.linspace(0, 1, deg + 1)
        ]
    )


BB = bern()


def points(lo, hi):
    m = (lo + hi) / 2
    return [(d, 2 * np.sqrt(1200) / m**1.5 / (5 * d - 3 * m)) for d in (lo, hi)]


def setup(lo, hi, l, u, n=16, r=11):
    m = (lo + hi) / 2
    h = (l + u) / 2
    w, c, b, T, H, Y, Z = (basis if lo == hi else near)(n + 5)
    eta = 4 / 3 if lo == hi else 1 / m

    def normal(a, j):
        return np.pad(
            np.linalg.inv(np.linalg.cholesky(a[j:r, j:r])).T, ((j, 0), (j, 0))
        )

    V = normal(c + h * h * w, 2 if lo == hi else 0)
    U = normal(T, 1 if lo == hi else 0)

    def pre(a):
        return np.linalg.inv(np.linalg.cholesky(a[:n, :n]))

    S = pre(b + 2 * h * h * c + h**4 * w)
    L = pre(eta * (H + h * h * T))
    J = block_diag(S, L)
    # constraints: M- restriction by adding common rank one; also R=0
    K = []
    A = []
    B = []
    C = []
    for d, g in points(lo, hi):
        F = Z + (d - 0.5) * Y
        for s, t in [(0.5, 0), (0, 0.5), (-0.5, -0.5)]:
            for k in np.linspace(l, u, 7):
                q = k * k
                delta = q if lo == hi else q + 9
                M = c + q * w
                X = b + 2 * q * c + q * q * w + s * delta * M
                D = H + (q + t * delta) * T
                E = -g * k * (Y + eta * F) / 2
                # full main to tail (n,n+5)
                W = np.block([[X[:n], E.T[:n]], [E[:n], eta * D[:n]]])
                ind = np.r_[0:n, n + 5 : 2 * n + 5]
                K.append(J @ W[:, ind] @ J.T)
                tail = np.r_[n : n + 5, 2 * n + 5 : 2 * n + 10]
                cost = 0.5 * np.r_[np.diag(b)[n:], eta * np.diag(H)[n:]]
                C.append((J @ W[:, tail]) / np.sqrt(cost))
                A.append(block_diag(S @ M[:n, :r] @ V, L @ T[:n, :r] @ U * eta))
                B.append(
                    J
                    @ np.block(
                        [
                            [X[:n, :r] @ V, -g * k * F.T[:n, :r] @ U],
                            [-g * k * Y[:n, :r] @ V, D[:n, :r] @ U],
                        ]
                    )
                )

    def tf(a):
        return np.einsum(
            "ij,bjkl->bikl", BB, np.array(a).reshape(6, 7, *a[0].shape)
        ).reshape(-1, *a[0].shape)

    G = tf(C)
    return tf(K) - G @ G.transpose(0, 2, 1), np.array(A), np.array(B), V, U, J, eta


def fit(lo, hi, l, u, n=16, r=11, cap=70, target=0.005):
    K, A, B, V, U, J, eta = setup(lo, hi, l, u, n, r)
    neg = np.array([i for i in range(42) if i // 7 % 3 == 2])

    def unpack(x):
        a, b = x[: -2 * n].reshape(2, r, r)
        return block_diag((a + a.T) / 2, (b + b.T) / 2), x[-2 * n :]

    def score(x):
        P, v = unpack(x)
        Z = A @ P @ B.transpose(0, 2, 1)
        Z = np.einsum("ij,bjkl->bikl", BB, Z.reshape(6, 7, 2 * n, 2 * n)).reshape(
            -1, 2 * n, 2 * n
        )
        W = K + (Z + Z.transpose(0, 2, 1)) / 2
        H = W[neg].copy()
        H[:, :n, n:] = H[:, n:, :n] = 0
        W[neg] += np.outer(v, v)
        w, T = np.linalg.eigh(np.concatenate((W, H)))
        e = np.minimum(w - target, 0)
        D = (T * e[:, None, :]) @ T.transpose(0, 2, 1)
        gv = 2 * D[neg].sum(0) @ v
        D[neg, :n, :n] += D[42:, :n, :n]
        D[neg, n:, n:] += D[42:, n:, n:]
        D = np.einsum("ji,bjkl->bikl", BB, D[:42].reshape(6, 7, 2 * n, 2 * n)).reshape(
            -1, 2 * n, 2 * n
        )
        grad = np.sum(A.transpose(0, 2, 1) @ D @ B, axis=0)
        grad = (grad + grad.T) / 2
        return np.sum(e * e) / 2, np.r_[grad[:r, :r].ravel(), grad[r:, r:].ravel(), gv]

    val, evec = eigh(np.mean(K[neg], 0))
    x = np.r_[np.zeros(2 * r * r), evec[:, 0] * np.sqrt(max(1, -val[0] + 0.5))]
    res = minimize(
        score,
        x,
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": cap, "ftol": 1.0e-15, "maxcor": 20},
    )
    P, v = unpack(res.x)
    return (
        res.fun,
        res.nit,
        (V @ P[:r, :r] @ V.T, eta * U @ P[r:, r:] @ U.T, np.linalg.solve(J, v)),
    )


import json
from math import ceil


def main_layer(folder):
    data = []
    for left, right in [(25, 29), (29, 34), (34, 41), (41, 50)]:
        a, b = left / 100, right / 100
        for l, u in [(0, 3), (3, 4.5), (4.5, 6), (6, 9), (9, 15), (15, 22), (22, 32)]:
            n = max(
                15, ceil((max(g for d, g in points(a, b)) * u * 2.5) ** (1 / 3) / 2)
            )
            r = min(n - 5, 11)
            loss, it, (P, Q, v) = fit(a, b, l, u, n, r, cap=140)
            print(left, l, u, n, loss, it, flush=True)

            def enc(x, scale):
                return np.rint(x * scale).astype(np.int64).tolist()

            def sym(x):
                return (x + x.T) * 0.5

            data.append(
                [
                    left,
                    right,
                    int(2 * l),
                    int(2 * u),
                    n,
                    enc(sym(P), 10**6),
                    enc(sym(Q), 10**6),
                    enc(v, 10**10),
                ]
            )
    with open(folder / "cert.json", "x") as f:
        json.dump(data, f, separators=(",", ":"))


import json
from math import ceil


def deep_layer(folder):
    data = []
    for left, right in [(25, 25)]:
        a, b = left / 100, right / 100
        for l, u in [
            (0, 0.5),
            (0.5, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5.5),
            (5.5, 7),
            (7, 9),
            (9, 12),
            (12, 16),
            (16, 21),
            (21, 26),
        ]:
            n = max(17, ceil(((1110 * u * 2.05) ** (1 / 3) + 3) / 2))
            r = min(n - 5, 12)
            loss, it, (P, Q, v) = fit(a, b, l, u, n, r, cap=140)
            print(left, l, u, n, loss, it, flush=True)

            def enc(x, scale):
                return np.rint(x * scale).astype(np.int64).tolist()

            def sym(x):
                return (x + x.T) * 0.5

            data.append(
                [
                    left,
                    right,
                    int(2 * l),
                    int(2 * u),
                    n,
                    enc(sym(P), 10**6),
                    enc(sym(Q), 10**6),
                    enc(v, 10**10),
                ]
            )
    with open(folder / "far.json", "x") as f:
        json.dump(data, f, separators=(",", ":"))


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(exist_ok=False)
    main_layer(folder)
    deep_layer(folder)
