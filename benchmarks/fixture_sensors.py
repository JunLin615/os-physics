"""Local complex compliance and bulk-loss sensitivity of loaded fixture subspaces."""
import argparse
import json

import numpy as np

from .fixture_damping import fit
from .fixture_live import study
from .fixture_transfer import SIZE


def response(omega, bulk, rows, frequencies, alpha, beta):
    """Mass-normalized block. Drive along sensor zero, use exp(+i wt)."""
    omega, bulk, rows, frequencies = map(
        lambda x: np.asarray(x, float), (omega, bulk, rows, frequencies))
    n = omega.size
    if (not n or omega.shape != (n,) or bulk.shape != (n, n)
            or rows.ndim != 2 or rows.shape[1] != n or not len(rows)
            or frequencies.ndim != 1 or not frequencies.size
            or not all(np.isfinite(x).all() for x in (omega, bulk, rows, frequencies))
            or np.any(omega <= 0.) or np.any(frequencies < 0.)
            or not (0. <= alpha < np.inf and 0. <= beta < np.inf)):
        raise ValueError("expected positive modes, finite sampling rows and nonnegative loss and Hz")
    identity = np.eye(n)
    drag = alpha*identity + beta*bulk
    values, derivatives = [], []
    for w in 2*np.pi*frequencies:
        pencil = np.diag(omega**2-w**2)+1j*w*drag
        try:
            q = np.linalg.solve(pencil, rows[0])
            # Columns differentiate fractional changes, including off-diagonal loss.
            rhs = -1j*w*np.column_stack((alpha*q, beta*(bulk @ q)))
            dq = np.linalg.solve(pencil, rhs)
        except np.linalg.LinAlgError:
            return dict(unresolved="singular reduced pencil", frequency_Hz=w/(2*np.pi))
        values.append(rows @ q)
        derivatives.append(rows @ dq)
    values, derivatives = np.array(values), np.array(derivatives)
    stacked = derivatives.reshape(-1, 2)
    singular = np.linalg.svd(np.vstack((stacked.real, stacked.imag)), compute_uv=False)
    return dict(real_m_N=values.real.tolist(), imag_m_N=values.imag.tolist(),
                sensitivity_real_m_N=derivatives.real.tolist(),
                sensitivity_imag_m_N=derivatives.imag.tolist(),
                sensitivity_singular_m_N=singular.tolist())


def compare(counts, frequencies, alpha, beta, reverse_z=False):
    if not counts or min(counts) < 2:
        raise ValueError("expected at least two modes per block")
    stations = np.array([[1., 0., 1.], [1., 1., 1.], [.5, .5, 1.]])*SIZE
    result = dict(points_m=stations.tolist(), frequency_Hz=list(frequencies),
                  alpha_per_s=alpha, beta_s=beta, reverse_z=reverse_z)
    for factor, name in ((1, "base"), (2, "refined")):
        run = study("P1", 2, 2, factor, factor, reverse_z=reverse_z, trilinear=True,
                    heater_W=1.e-5, include_temperature=True, cut_order=12)
        field = {}
        modes = fit(run, [1, 2], [0., 0.], max(counts), shapes=field)
        if not field:
            result[name] = modes
            continue
        ids = [np.linalg.norm(field["nodes"]-point, axis=1).argmin() for point in stations]
        if np.max(abs(np.asarray(field["nodes"])[ids]-stations)) > 1.e-14:
            raise ValueError("sensor missing from mesh")
        rows = field["vectors"][3*np.array(ids)+2]
        blocks = [dict(count=k, **response(field["omega"][:k], field["bulk_modal"][:k, :k],
                                           rows[:, :k], frequencies, alpha, beta)) for k in counts]
        result[name] = dict(blocks=blocks, modal_Hz=modes["frequency_Hz"],
                            residual=modes["relative_modal_residual"])
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=int, nargs="+", default=[6, 12])
    p.add_argument("--frequencies", type=float, nargs="+", required=True)
    p.add_argument("--alpha", type=float, required=True)
    p.add_argument("--beta", type=float, required=True)
    p.add_argument("--reverse-z", action="store_true")
    print(json.dumps(compare(**vars(p.parse_args())), allow_nan=False))
