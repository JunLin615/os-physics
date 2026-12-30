"""Compare scaled and unscaled frozen equations before triangular factor errors."""
import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path

from .layer_triangular import readings


def dense(matrix, load):
    """Decimal elimination with partial pivoting on a small stored operator."""
    n = len(load)
    a = [[D(x) for x in row]+[D(b)] for row, b in zip(matrix, load, strict=True)]
    if not n or any(len(row) != n+1 for row in a):
        raise ValueError("need a nonempty square matrix")
    for j in range(n):
        p = max(range(j, n), key=lambda i: abs(a[i][j]))
        a[j], a[p] = a[p], a[j]
        pivot = a[j]
        if not pivot[j]:
            raise ArithmeticError("singular frozen system")
        for row in a[j+1:]:
            if row[j]:
                scale = row[j]/pivot[j]
                for k in range(j+1, n+1):
                    row[k] -= scale*pivot[k]
    x = [D(0)]*n
    for j in reversed(range(n)):
        x[j] = (a[j][-1]-sum(a[j][k]*x[k] for k in range(j+1, n)))/a[j][j]
    return x


def reference(stage, digits=80):
    system = stage["snapshot"]
    k, f, w = (system[key] for key in ("K_N_m", "force_N", "weight"))
    free = [i for i, flag in enumerate(system["free"]) if flag]
    if digits < 32 or any(w[i] for i in free):
        raise ValueError("need at least 32 digits and a clamp-only reading")
    with localcontext() as ctx:
        ctx.prec = digits
        raw = dense([[k[i][j] for j in free] for i in free], [f[i] for i in free])
        inner = dense(stage["scaled_K"], stage["scaled_rhs"])
        scaled = [D(s)*x for s, x in zip(stage["scale"], inner, strict=True)]

        def residual(i, u):
            return sum(D(k[i][j])*x for j, x in zip(free, u, strict=True))-D(f[i])

        def reaction(u):
            return sum(D(weight)*residual(i, u) for i, weight in enumerate(w) if weight)

        first, second = reaction(raw), reaction(scaled)
        parts = readings(stage)
        total = parts["displayed_N"]-first
        return dict(unscaled_N=str(first), max_free_residual_N=float(max(abs(residual(i, raw)) for i in free)),
                    scaling_N=float(second-first), factor_N=float(parts["factor_N"]-second),
                    substitution_N=float(parts["substitution_N"]), rescale_N=float(parts["rescale_N"]),
                    evaluation_N=float(parts["evaluation_N"]), displayed_minus_unscaled_N=float(total))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", type=Path)
    parser.add_argument("--digits", type=int, default=80)
    args = parser.parse_args()
    print(json.dumps(reference(json.loads(args.stage.read_text()), args.digits), allow_nan=False))
