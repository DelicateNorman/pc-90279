"""Rejection tests on the actual proof objects."""

import copy
from pathlib import Path
import json
import numpy as np
import verify as z
import stationary


def reject(name, fn):
    try:
        fn()
    except (AssertionError, np.linalg.LinAlgError) as exc:
        print("rejected", name, type(exc).__name__)
        return
    raise RuntimeError("invalid witness accepted: " + name)


def get(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_text())


def damage(rows, index, deep, edit, name):
    r = copy.deepcopy(rows[index])
    edit(r)
    reject(name, lambda: z.box(r, deep))


def clear(r):
    r[-1] = [0] * len(r[-1])


if __name__ == "__main__":
    near, far = get("cert"), get("far")
    reject("indefinite", lambda: z.positive(z.Mat([[1, 2], [2, 1]])))
    damage(near, 2, False, clear, "missing lift")
    damage(far, 6, True, clear, "missing deep lift")
    damage(near, 3, False, lambda r: r[5][0].__setitem__(1, 1), "asymmetric metric")
    damage(far, 3, True, lambda r: r[6][0].__setitem__(0, 1), "nonlocal thermal trace")
    damage(far, 3, True, lambda r: r[5][1].__setitem__(1, 1), "non-clamped correction")
    damage(near, 1, False, lambda r: r.__setitem__(3, 64), "tail bound exceeded")
    reject("missing thickness rectangles", lambda: z.check(near[:1], False))
    reject("missing wave numbers", lambda: z.check(far[:1], True))
    old = stationary.coeff
    stationary.coeff = lambda n, r: old(n, 0)
    reject("unforced stationary witness", stationary.check)
    stationary.coeff = old
