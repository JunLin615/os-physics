"""Thermal rebalancing of the sliding partner histories on both bodies."""
import json

import numpy as np

from .shoe_partner_temperature import clipped, layout, sources, thermal
from .shoe_partner_steps import advance
from .shoe_strip_balance import stroke


def thermal_bins(rows, bins, order, share, projected, *, operators=None, duration_s=.001):
    """Time-resolved local balance on the prescribed material trajectory."""
    if (type(bins) is not int or bins < 1 or type(order) is not int or order < 1
            or type(projected) is not bool or len(rows) < 2):
        raise ValueError("positive bins and Gauss order, boolean projected and at least one leg required")
    x, y, C, K, ids = layout(rows)
    old = np.zeros(len(C))
    if not 0. < duration_s < np.inf:
        raise ValueError("positive finite mechanical interval required")
    dt = duration_s/bins
    legs = []
    for j in range(2, len(rows)+1):
        r = sources(rows[:j], share, bins=bins, projected=projected)
        platen = r["moving_platen_bins_J"] if projected else r["platen_bins_J"]
        ledger = []
        for k in range(bins):
            q = np.zeros(len(C))
            q[ids] = np.r_[r["shoe_bins_J"][k], platen[k]]
            G = np.zeros_like(K)
            G[np.ix_(ids, ids)] = .01*clipped(rows[:j], order, interval=(k/bins, (k+1)/bins))
            if operators is not None:
                operators.append((q, G))
            T, mean = advance(C, K, G, q, dt, old)
            storage = C*(T-old)
            conduction = dt*(K @ mean)
            transfer = dt*(G @ mean)
            error = storage+conduction+transfer-q
            ledger.append(dict(friction_J=q.tolist(), conduction_out_J=conduction.tolist(),
                               exchange_out_J=transfer.tolist(), storage_J=storage.tolist(),
                               residual_J=error.tolist(), end_K=T.tolist()))
            old = T
        legs.append(dict(shoe_K=T[:len(x)].tolist(), platen_K=T[len(x):].tolist(),
                         shoe_xyz_m=x.tolist(), platen_yz_m=y.tolist(), bins=ledger,
                         work_J=r["work_J"], unresolved_cap_N=r["unresolved_cap_N"],
                         edge_storage_J=r["edge_storage_J"], shear_difference_N=r["shear_difference_N"],
                         residual_J=[v for block in ledger for v in block["residual_J"]],
                         shoe_out_J=sum(sum(b["exchange_out_J"][:len(x)]) for b in ledger)))
    return legs


def _fixed_residuals(rows, check):
    """Read uncorrected force defects only on exactly replayed displacements."""
    errors = []
    for old, new in zip(rows, check, strict=True):
        if (new["iterations"] != 0 or not np.isfinite(new["residual_N"][0])
                or not np.array_equal(old["structure"]["displacement_m"],
                                      new["structure"]["displacement_m"])
                or not np.array_equal(old["platen"]["face_m"], new["platen"]["face_m"])):
            raise ArithmeticError("fixed-motion force replay failed")
        errors.append(new["residual_N"][0])
    return errors


def _motion(fractions, shoe, sheet, seed, tolerance, reentry, alpha_per_K, level=0, *, cell_path_K=None, free_residuals=None):
    """Position fractions along the coupled shift and rocking trajectory."""
    return stroke([20e-6*f for f in fractions], entry=True, ramp=True, level=0,
                  force_fronts=[[-.001, .999, -1.001, -.001]], sample_normal=True,
                  platen=dict(E_Pa=7e9, sheet_n=1, alpha_per_K=alpha_per_K),
                  rock_rad=[(2*f-1)*2e-5 for f in fractions], lifts_m=[-.5e-6]*len(fractions),
                  repartner=True, clip_partner=True, resident_level=level,
                  reentry=reentry, path_rise_K=shoe, initial_motion=seed, tolerance_N=tolerance,
                  sheet_path_K=sheet if alpha_per_K else None, cell_path_K=cell_path_K,
                  free_residuals=free_residuals)


def cycle(reentry="carried", *, share=.5, iterations=5, tolerance_K=1e-10,
          alpha_per_K=1e-5, clip_order=12, capture=None, bins=None, projected=False,
          passes=None, audit=False, tolerance_N=1e-10, require_balance=False):
    """Rebalance saved states. Optionally require equilibrium after updating both fields."""
    if type(require_balance) is not bool:
        raise ValueError("require_balance must be boolean")
    if (type(audit) is not bool or type(iterations) is not int or iterations < 1 or not 0 < tolerance_K < np.inf
            or not np.isfinite(alpha_per_K) or not 0. <= share <= 1.):
        raise ValueError("positive iteration budget, tolerance, finite expansion and valid share required")
    if (type(projected) is not bool or ((projected or passes is not None) and bins is None)
            or (bins is not None and (type(bins) is not int or bins < 1
                                      or type(clip_order) is not int or clip_order < 1))):
        raise ValueError("binned heating requires positive counts, projected weights and saved operators require bins")
    shoe = np.zeros((3, 8))
    sheet = np.zeros((3, 4))
    rows = None
    history = []

    def motion(shoe, sheet, seed, tolerance):
        return _motion([0., 1., 0.], shoe, sheet, seed, tolerance, reentry, alpha_per_K)

    for _ in range(iterations):
        rows = motion(shoe, sheet, rows, tolerance_N)
        if bins is None:
            legs = thermal(rows, share=share, clip_order=clip_order)
        else:
            bank = None if passes is None else []
            legs = thermal_bins(rows, bins, clip_order, share, projected, operators=bank)
            if passes is not None:
                passes.append(bank)
        target = np.vstack([shoe[0], *[r["shoe_K"] for r in legs]])
        updated = np.vstack([sheet[0], *[r["platen_K"] for r in legs]])
        a, b = float(abs(shoe-target).max()), float(abs(sheet-updated).max())
        history.append(dict(shoe_update_K=a, platen_update_K=b, force_N=rows[-1]["force_N"],
                            residual_N=max(r["residual_N"][-1] for r in rows),
                            heat_defect_J=max(abs(v) for r in legs for v in r["residual_J"]),
                            work_J=[r["work_J"] for r in legs],
                            pressure_margin_N=min(r["cap_margin_N"] for r in rows),
                            unresolved_cap_N=max(r["unresolved_cap_N"] for r in legs)))
        history[-1]["shoe_out_J"] = sum(r["shoe_out_J"] if bins is not None
                                         else sum(r["exchange_out_J"][:8]) for r in legs)
        history[-1]["peak_end_sheet_K"] = max(legs[-1]["platen_K"])
        if audit or require_balance:
            # Rebuild the entire traction history on the same displacements
            # with the new temperatures. Read the initial residual only.
            check = motion(target, updated, rows, np.finfo(float).max)
            history[-1]["updated_residuals_N"] = _fixed_residuals(rows, check)
            history[-1]["updated_balanced"] = max(history[-1]["updated_residuals_N"]) <= tolerance_N
        if capture is not None:
            capture.update(rows=rows, legs=legs)
        shoe, sheet = target, updated
        done = max(a, b) <= tolerance_K and (not require_balance or history[-1]["updated_balanced"])
        if done:
            break
    return dict(reentry=reentry, share=share, bins=bins, projected=projected, alpha_per_K=alpha_per_K, clip_order=clip_order,
                tolerance_K=tolerance_K, tolerance_N=tolerance_N, history=history, converged=done,
                temperature_converged=max(a, b) <= tolerance_K, require_balance=require_balance,
                delta_work_J=np.subtract(history[-1]["work_J"], history[0]["work_J"]).tolist(),
                delta_force_N=np.subtract(history[-1]["force_N"], history[0]["force_N"]).tolist())


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", type=int)
    parser.add_argument("--order", type=int, default=12)
    parser.add_argument("--projected", action="store_true")
    parser.add_argument("--reentry", choices=("reset", "carried"), default="carried")
    parser.add_argument("--share", type=float, default=.5)
    args = parser.parse_args()
    print(json.dumps(cycle(args.reentry, share=args.share, bins=args.bins,
                           clip_order=args.order, projected=args.projected),
                     allow_nan=False))
