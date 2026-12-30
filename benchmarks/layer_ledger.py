"""Attribute changes in the independent Cartesian clamp check between stacks."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from .layer_balance import assemble
from .layer_spatial import model_for


def snapshot():
    model, grid = model_for(2, 1, True)
    x, _, blocks, loads, u, _ = assemble(grid, model["mechanics"], model["rise_K"][:4])
    k, f = blocks.sum(axis=0), loads.sum(axis=0)
    clamp = x[:, 0] == 0
    w = np.zeros_like(x)
    w[clamp, 0] = (1-x[clamp, 1]/.01)**2
    free = np.repeat(~clamp, 3)
    # Extend the clamp weight by a transpose solve. The stored extension
    # need not be exact: its residual is included in the identity below.
    v = w.ravel().copy()
    v[free] = np.linalg.solve(k[np.ix_(free, free)].T, -(k.T @ v)[free])
    reading = w[clamp, 0] @ (k @ u-f).reshape(-1, 3)[clamp, 0]
    return dict(K_N_m=k.tolist(), force_N=f.tolist(), u_m=u.tolist(), weight=w.ravel().tolist(),
                extension=v.tolist(), reading_N=float(reading), free=free.tolist())


def ledger(first, second):
    """Telescope y = wᵀ(Ku−f) including the stored scalar evaluation error."""
    def exact(values):
        return np.vectorize(Q, otypes=[object])(values)

    if first["weight"] != second["weight"] or first["free"] != second["free"]:
        raise ValueError("different clamp or observation")
    w, v = exact(first["weight"]), exact(first["extension"])
    free = np.array(first["free"], bool)
    if np.any((v-w)[~free]) or np.any(w[free]):
        raise ValueError("invalid extension")
    def unpack(data):
        k, f, u = map(exact, (data["K_N_m"], data["force_N"], data["u_m"]))
        if np.any(u[~free]):
            raise ValueError("fixed clamp moved")
        residual = k @ u-f
        return k, f, u, residual, Q(data["reading_N"])-w @ residual

    a, b, x, r, e = unpack(first)
    c, d, y, s, g = unpack(second)
    terms = dict(stiffness_N=v @ ((c-a) @ y), load_N=v @ (b-d),
                 adjoint_residual_N=(v @ a) @ (y-x),
                 free_residual_N=(w-v) @ (s-r), evaluation_N=g-e)
    change = Q(second["reading_N"])-Q(first["reading_N"])
    if sum(terms.values()) != change:
        raise ArithmeticError("incomplete reaction ledger")
    return dict(change_N=float(change), terms={k: float(x) for k, x in terms.items()},
                exact_N={k: str(x) for k, x in terms.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("files", nargs="*")
    files = parser.parse_args().files
    if len(files) not in (0, 2):
        parser.error("supply no snapshots or two in comparison order")
    result = ledger(*(json.loads(Path(p).read_text()) for p in files)) if files else snapshot()
    print(json.dumps(result, allow_nan=False))
