"""Attribute joint holdout misses to patch geometry, mesh and noise separately."""
import argparse
import json

import numpy as np

if __package__:
    from .patch_registration import hex_responses, setup
    from .registration_design import fit, readings, samples
else:
    from patch_registration import hex_responses, setup
    from registration_design import fit, readings, samples


def budget(jac, shifts, p, calibration, reference, sigma, marker):
    """Fixed six readings + four marks. Refit each deterministic residual separately."""
    if not (0 < sigma < np.inf and 0 < marker < np.inf):
        raise ValueError("use positive finite standard deviations")
    change = reference[1]-p[0]
    motion = p[1]-p[0]
    parts = dict(p2_linearization=motion-jac[:, :4] @ shifts,
                 nominal_mesh=reference[0]-calibration[0],
                 mesh_position=reference[1]-reference[0]-motion)
    design = np.vstack((jac[:6]/sigma, np.eye(5)[:4]/marker))
    # Propagate independent unit errors in the whitened observations.
    gain = jac[6:] @ np.linalg.lstsq(design, np.eye(len(design)), rcond=1.e-10)[0]
    bias = {name: gain[:, :6] @ (value[:6]/sigma)-value[6:] for name, value in parts.items()}
    cov = dict(training=gain[:, :6] @ gain[:, :6].T, markers=gain[:, 6:] @ gain[:, 6:].T,
               future=sigma**2*np.eye(2))
    result = fit(jac[:6], change[:6], jac[6:], change[6:], range(4), shifts, sigma, marker)
    solution = result["solution"]
    if solution is None:
        raise ValueError("rank deficient registration design")
    prediction = solution["prediction"]
    np.testing.assert_allclose(sum(bias.values()), solution["holdout_error_nrad"], atol=1.e-10)
    np.testing.assert_allclose(sum(cov.values()), prediction["next_covariance_nrad2"], atol=1.e-13)
    return dict(noise_nrad=sigma, marker_mm=marker, estimate=solution["estimate"],
                bias_nrad={k: v.tolist() for k, v in bias.items()},
                total_bias_nrad=solution["holdout_error_nrad"],
                covariance_nrad2={k: v.tolist() for k, v in cov.items()},
                expected_joint_coverage=prediction["expected_joint_coverage"])


def audit(modes=24, refined=3):
    if refined <= 2 or modes < 1:
        raise ValueError("use a Q2 level above two and at least one mode")
    step = .1
    specs, windows, p, q = samples(step, modes)
    shifts = specs[-1]-specs[0]
    jac = np.column_stack(((p[1:5]-p[5:9]).T/(2*step), q[0]-p[0]))
    model, _ = setup(32, 128)
    other = hex_responses(model, specs[[0, -1]], .9, modes, refined)
    direct = np.array([readings(mat, windows) for mat in other])
    rows = []
    for n, reference in ((2, q), (refined, direct)):
        for sigma in (.2, .01):
            for marker in (.05, .0025):
                row = budget(jac, shifts, p[[0, -1]], q, reference, sigma, marker)
                rows.append(dict(q2_n=n, **row))
    return dict(modes=modes, nominal_mm=specs[0].tolist(), shifts_mm=shifts.tolist(),
                calibration_q2_n=2, level=.95, holdout_shift_ms=.55,
                pulse_order=["translation", "twist"], cases=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modes", type=int, default=24)
    parser.add_argument("--refined", type=int, default=3)
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
