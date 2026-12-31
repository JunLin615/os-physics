"""Advance held solid loads through sampled unilateral stop changes."""
import math
from . import solid_pulse


def solve(*, model, segments, max_step_s, tolerance_s, max_substeps,
          initial=None, restart=None):
    """Return per-command ledgers and restartable substeps, including event brackets."""
    if (not segments or not model.get("stops") or {"initial","restart","segments"} & model.keys()
            or (initial is not None and restart is not None)):
        raise ValueError("give a stop model, external initial or restart state and segments")
    if (type(max_substeps) is not int or max_substeps<=0
            or any(type(t) not in (float,int) for t in (tolerance_s,max_step_s))
            or not 0<tolerance_s<=max_step_s<math.inf):
        raise ValueError("check positive tolerance_s, max_step_s and max_substeps")
    rows = []
    for command in segments:
        duration = command["dt_s"]
        if type(duration) not in (float,int) or not 0<duration<math.inf:
            raise ValueError("give positive finite dt_s")
        if duration/max_step_s>max_substeps:
            raise ValueError("increase max_substeps for the requested schedule")
        count = max(1,math.ceil(duration/max_step_s))
        pieces,events = [],[]
        for j in range(count):
            left = duration/count
            while left>0:
                if len(pieces)>=max_substeps:
                    raise ValueError("event subdivision unresolved within max_substeps")
                start = restart["state"]["time_s"] if restart is not None else 0.
                step = solid_pulse.to_event(**model,initial=initial,restart=restart,
                    segment=dict(command,dt_s=left),tolerance_s=tolerance_s)
                result = step["result"]
                end = result["steps"][0]["time_s"]
                if not start<end<math.inf:
                    raise ValueError("unresolved event clock")
                initial,restart = None,result["restart"]
                remaining = step["remaining"]
                if step["bracket_s"] is not None:
                    lo,hi = step["bracket_s"]
                    events.append(dict(piece=len(pieces),changed=result["steps"][0]["stops"]["changed"],
                                       start_s=start,bracket_s=[start+lo,start+hi]))
                pieces.append(dict(subdivision=j,dt_s=left if remaining is None else step["bracket_s"][1],
                                   result=result,remaining=remaining))
                if remaining is None:
                    break
                if not 0<remaining["dt_s"]<left:
                    raise ValueError("unresolved duration after event")
                left = remaining["dt_s"]
        ledger = {key:math.fsum(p["result"]["steps"][0][key] for p in pieces)
                  for key in ("drive_J","switch_J","parameter_work_J","damping_J",
                              "input_J","stored_J","rejected_J","thermal_residual_J",
                              "mechanical_residual_J")}
        rows.append(dict(time_s=end,events=events,event_count=len(events),pieces=pieces,
                         subdivisions=count,**ledger))
    return dict(frame=model["structure"]["frame"],steps=rows,restart=restart)
