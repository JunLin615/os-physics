"""Separate factor, substitution, scaling and reaction evaluation on one clamp."""
import argparse
from decimal import Decimal, localcontext
import json
from pathlib import Path


def substitute(stage):
    """Pr A Pc = LU. Both permutations map original to permuted indices."""
    rows, columns = stage["rows"], stage["columns"]
    n = len(stage["scaled_rhs"])
    if any(sorted(p) != list(range(n)) for p in (rows, columns)):
        raise ValueError("invalid permutation")
    x = [None]*n
    for i, value in enumerate(stage["scaled_rhs"]):
        x[rows[i]] = Decimal(value)
    for key, order, sign in (("lower", range(n), 1), ("upper", reversed(range(n)), -1)):
        matrix = stage[key]
        if len(matrix) != n:
            raise ValueError("wrong factor size")
        for i in order:
            row = matrix[i]
            if len(row) != n or not row[i]:
                raise ValueError("invalid triangular row")
            value = x[i]
            for j, a in enumerate(row):
                if a and j != i:
                    if (i-j)*sign < 0:
                        raise ValueError("not triangular")
                    value -= Decimal(a)*x[j]
            x[i] = value/Decimal(row[i])
    return [x[j] for j in columns]


def readings(stage):
    system = stage["snapshot"]
    free = [i for i, flag in enumerate(system["free"]) if flag]
    if len(free) != len(stage["scale"]) or len(free) != len(stage["inner"]):
        raise ValueError("wrong free shape")
    if any(u for u, flag in zip(stage["u_m"], system["free"], strict=True) if not flag):
        raise ValueError("only a fixed clamp is supported")
    weights = [(i, Decimal(w)) for i, w in enumerate(system["weight"]) if w]
    # Form w^T K once, retaining the binary inputs exactly on conversion.
    k = system["K_N_m"]
    coefficients = [sum(w*Decimal(k[i][j]) for i, w in weights) for j in free]
    offset = -sum(w*Decimal(system["force_N"][i]) for i, w in weights)

    def read(u):
        return offset + sum(a*b for a, b in zip(coefficients, u, strict=True))

    def scaled(inner):
        return read(Decimal(s)*Decimal(v) for s, v in zip(stage["scale"], inner, strict=True))

    factor = scaled(substitute(stage))
    inner = scaled(stage["inner"])
    stored = read(Decimal(stage["u_m"][j]) for j in free)
    displayed = Decimal(stage["reading_N"])
    return dict(factor_N=factor, substitution_N=inner-factor, rescale_N=stored-inner,
                evaluation_N=displayed-stored, displayed_N=displayed)


def audit(first, second, digits=80):
    for key in ("snapshot", "scale", "scaled_K", "scaled_rhs", "rows", "columns"):
        if first[key] != second[key]:
            raise ValueError(f"different {key}")
    if digits < 32:
        raise ValueError("use at least 32 digits")
    with localcontext() as context:
        context.prec = digits
        a, b = readings(first), readings(second)
        delta = {key: b[key]-a[key] for key in a}
        delta["closure_N"] = sum(v for k, v in delta.items() if k != "displayed_N") - delta["displayed_N"]
        return {k: float(v) for k, v in delta.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stages", nargs=2, type=Path)
    parser.add_argument("--digits", type=int, default=80)
    args = parser.parse_args()
    data = [json.loads(path.read_text()) for path in args.stages]
    print(json.dumps(audit(*data, digits=args.digits), allow_nan=False))
