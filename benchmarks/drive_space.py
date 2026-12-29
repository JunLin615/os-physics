"""Screen flexible support shutter predictions against independent Q2 approximations."""
import argparse
import json

import numpy as np

from os_physics import solve
if __package__:
    from .drive_clock import model, LAG, OFFSET
else:
    from drive_clock import model, LAG, OFFSET


def case(n, frequencies, spring):
    setup = model(frequencies, n)
    dofs = [i for i in setup["structure"]["fixed"] if i % 3 == 2]
    yz = np.asarray(setup["structure"]["nodes_m"])[np.array(dofs)//3, 1:]
    # Tensor trapezoid over the rectangular root, with half weight on each edge.
    edges = (yz == yz.min(axis=0)) | (yz == yz.max(axis=0))
    area = .5**edges.sum(axis=1)
    setup.update(audit_modes=4, springs=[dict(dofs=dofs, weights=(area/area.sum()).tolist(),
                                            stiffness_N_m=spring)])
    return setup


def screen(n, frequencies, spring, tolerance):
    if __package__:
        from .shutter_reference import reference
    else:
        from shutter_reference import reference
    setup = case(n, frequencies, spring)
    result = solve(setup)
    for sample, (mode, z) in zip(result["samples"], reference(n, frequencies, spring)):
        hz = sample["frequency_Hz"]
        iw = 2j*np.pi*hz
        audit = sample["audit"]
        first = audit["natural_Hz"][0]
        crossed = min(mode, first) <= hz <= max(mode, first)
        tet = (np.asarray(sample["displacement_real_m"])[:, 2]
               + 1j*np.asarray(sample["displacement_imag_m"])[:, 2])
        errors = np.abs(tet-z*np.exp(-iw*LAG))
        windows = []
        for j, window in enumerate(setup["exposure"]["windows_s"]):
            a, b = np.array(window[:2])-LAG
            c, d = np.array(window[2:])+OFFSET-LAG
            near = z[0]*(np.exp(iw*b)-np.exp(iw*a))/(iw*(b-a))
            far = z[1]*(np.exp(iw*d)-np.exp(iw*c))/(iw*(d-c))
            ref = float(np.arctan2((near-far).real, .09))
            angle = sample["exposures"][j]["reading_rad"]
            delta = audit["modal_minus_direct_rad"][j]
            reasons = []
            if max(errors) > .09*tolerance:
                reasons.append("probe_phasor_difference")
            if np.isclose(np.sinc(hz*(b-a)), 0., atol=1.e-14):
                reasons.append("cycle_cancellation")
            if crossed:
                reasons.append("straddles_first_mode")
            if angle*ref < 0:
                reasons.append("opposite_sign")
            if min(abs(angle), abs(ref)) <= tolerance:
                reasons.append("sign_within_tolerance_of_zero")
            if abs(angle-ref) > tolerance:
                reasons.append("spatial_difference")
            if abs(delta) > tolerance:
                reasons.append("modal_difference")
            windows.append(dict(tet_rad=angle, hex_rad=ref, modal_minus_direct_rad=delta,
                                tet_minus_hex_rad=angle-ref, flags=reasons))
        yield dict(n=n, drive_Hz=hz, spring_N_m=spring, tolerance_rad=tolerance,
                   tet_first_Hz=first, hex_first_Hz=mode,
                   probe_difference_m=errors.tolist(), windows=windows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--spring", type=float, default=9.e7)
    parser.add_argument("--tolerance", type=float, default=1.e-6)
    parser.add_argument("--hz", type=float, nargs="+", default=[500., 1000., 1200.])
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    values = np.array([args.spring, args.tolerance, *args.hz])
    if args.n < 1 or not np.isfinite(values).all() or np.any(values <= 0):
        parser.error("provide positive n, spring N/m, tolerance rad and frequencies Hz")
    if args.emit:
        print(json.dumps(case(args.n, args.hz, args.spring), allow_nan=False))
    else:
        for row in screen(args.n, args.hz, args.spring, args.tolerance):
            print(json.dumps(row, allow_nan=False), flush=True)
