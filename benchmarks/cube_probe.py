"""Independent mixed-boundary series and finite-volume checks for a synthetic 1 nW split."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics import solve


# Coordinates relative to the lower corner (-20,-60,-20) nm, in nm.
PROBE = ((0, 40), (40, 80), (20, 40))
HOT = ((0, 10), (70, 80), (30, 40))


def sources():
    path = Path(__file__).resolve().parents[1]/"studies/cube_sources.json"
    return json.loads(path.read_text())["templates"]


def heat(share):
    if not 0 <= share <= 1:
        raise ValueError("require a share in [0,1]")
    a, b = sources()
    factors = [1e-9*w/r["mapped_W"] for r, w in zip((a, b), (share, 1-share))]
    if max(factors) > 1:
        raise ValueError("conversion exceeds absorbed power")
    q = sum(f*np.array(r["generation_W_m3"]) for f, r in zip(factors, (a, b)))
    return q.reshape(2, 4, 4), factors


def basis(count, length, low, high, vertical):
    """Orthonormal under normalized volume measure. Length inputs in nm."""
    freq = np.pi*(np.arange(count)+(.5 if vertical else 0.))/length
    center = (np.asarray(low)+np.asarray(high))/2
    width = np.asarray(high)-np.asarray(low)
    fn = np.sin if vertical else np.cos
    avg = np.sqrt(2)*fn(np.multiply.outer(freq, center))*np.sinc(
        np.multiply.outer(freq, width)/(2*np.pi))
    if not vertical:
        avg[0] = 1.
    return freq*1e9, avg


def series(q, box, counts):
    """Box average, with an L2 tail bound for the piecewise constant input."""
    if np.shape(q) != (2, 4, 4) or not np.all(np.isfinite(q)) or len(counts) != 3 or len(box) != 3:
        raise ValueError("require a finite 2x4x4 source and three spatial axes")
    matrices, vectors, waves, tails = [], [], [], []
    volume_fraction = 1.
    for axis, (length, count, (lo, hi)) in enumerate(zip((80, 80, 40), counts, box)):
        if not 0 <= lo < hi <= length or type(count) is not int or count < 1:
            raise ValueError("invalid box or mode count")
        edges = np.arange(0, length+1, 20)
        freq, avg = basis(count+1, length, edges[:-1], edges[1:], axis == 2)
        matrices.append(avg[:-1]/(len(edges)-1))
        vectors.append(basis(count, length, lo, hi, axis == 2)[1])
        waves.append(freq[:-1]**2)
        tails.append(freq[-1]**2)
        volume_fraction *= (hi-lo)/length
    x, y, z = waves
    a, b, c = vectors
    source = np.einsum("zyx,ix,jy,kz->kji", q, *matrices, optimize=True)
    eigenvalue = z[:, None, None]+y[None, :, None]+x
    mean = np.einsum("kji,i,j,k", source/eigenvalue, a, b, c, optimize=True)
    # Drop the other two nonnegative squared wave numbers on each omitted axis.
    bound = np.sqrt(np.mean(q*q)/volume_fraction)/min(tails)
    return dict(mean_K=float(mean), tail_K=float(bound))


def finite(q, scale):
    shape = (4*scale, 4*scale, 2*scale)
    fine = q.repeat(scale, 0).repeat(scale, 1).repeat(scale, 2)
    grid = dict(frame="bench", origin_m=[-2e-8, -6e-8, -2e-8], shape=list(shape),
                spacing_m=[2e-8/scale]*3, generation_W_m3=fine.ravel().tolist(),
                k_W_mK=1., faces={"z-": dict(temperature_K=300.)})
    field = solve(dict(kind="thermal", grid=grid))
    rise = np.asarray(field["temperature_K"]).reshape(shape[::-1])-300
    probe = rise[scale:, 2*scale:, :2*scale]
    return dict(probe_K=float(probe.mean()), peak_K=float(rise.max()),
                peak_zyx=list(map(int, np.unravel_index(rise.argmax(), rise.shape))),
                removed_W=sum(field["environment_W"]))


def check_exchange(directory, share):
    """Recompute optical input at the specified checkout without writing into it."""
    import subprocess

    request = json.loads((directory/"examples/cube_conversion.json").read_text())
    q, (x, y) = heat(share)
    request["optical"]["local_conversion"]["fractions"] = [[x]*4, [y]]
    rows = []
    for s in (1, 2):
        request["grid"].update(shape=[4*s, 4*s, 2*s], spacing_m=[2e-8/s]*3)
        raw = subprocess.check_output(["node", str(directory/"os_photonics/cli.cjs")],
                                      input=json.dumps(request), text=True)
        result = json.loads(raw)["result"]
        if result["status"] != "mapped":
            raise ValueError("unmapped optical input")
        grid = result["grid"]
        if any(grid[key] != request["grid"][key]
               for key in ("frame", "origin_m", "spacing_m", "shape")):
            raise ValueError("grid mismatch")
        expected = q.repeat(s, 0).repeat(s, 1).repeat(s, 2).ravel()
        actual = np.asarray(grid["generation_W_m3"])
        if actual.shape != expected.shape or not np.isfinite(actual).all():
            raise ValueError("invalid optical source")
        rows.append(dict(scale=s, mapped_W=result["mapped_W"],
                         relative_inf=float(max(abs(actual-expected))/max(expected))))
    return rows


def study(share, counts):
    q, fractions = heat(share)
    return dict(share=share, conversion=fractions, modes_xyz=counts,
                probe=series(q, PROBE, counts), hot=series(q, HOT, counts),
                grids=[finite(q, s) for s in (1, 2)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--share", type=float, default=.64)
    parser.add_argument("--counts", nargs=3, type=int, default=[64, 64, 32])
    parser.add_argument("--photonics", type=Path)
    args = parser.parse_args()
    result = study(args.share, args.counts)
    if args.photonics:
        result["exchange"] = check_exchange(args.photonics, args.share)
    print(json.dumps(result, allow_nan=False))
