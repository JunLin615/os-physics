"""Advance held solid loads through sampled unilateral stop changes."""
import math
from . import solid_pulse


def solve(*, model, segments, max_step_s, tolerance_s, max_substeps,
          initial=None, restart=None, follower_samples=None, coverage_fraction=None):
    """Return per-command ledgers and restartable substeps, including event brackets."""
    rows = []
    if not segments:
        raise ValueError("give segments")
    for command in segments:
        pieces,events = [],[]
        cursor = None
        while True:
            piece,event,cursor,count = advance_piece(model=model, command=command,
                initial=initial, restart=restart, cursor=cursor, max_step_s=max_step_s,
                tolerance_s=tolerance_s, max_substeps=max_substeps,
                follower_samples=follower_samples, coverage_fraction=coverage_fraction)
            pieces.append(piece)
            if event is not None:
                events.append(event)
            initial,restart = None,piece["result"]["restart"]
            if cursor is None:
                break
        end = restart["state"]["time_s"]
        ledger = {key:math.fsum(p["result"]["steps"][0][key] for p in pieces)
                  for key in ("drive_J","switch_J","parameter_work_J","damping_J",
                              "input_J","stored_J","rejected_J","thermal_residual_J",
                              "mechanical_residual_J")}
        if "sweep_fraction" in command or follower_samples is not None or coverage_fraction is not None:
            ledger["slip_J"] = math.fsum(p["result"]["steps"][0]["slip_J"] for p in pieces)
        if command.get("sweep_curve") == "closure":
            audits = [p["result"]["steps"][0]["stops"]["closure_audit"] for p in pieces]
            ledger["any_loaded_s"] = [math.fsum(a["any_loaded_s"][i] for a in audits)
                                      for i in range(2)]
            ledger["unresolved_pair_s"] = math.fsum(a["unresolved_pair_s"] for a in audits)
        rows.append(dict(time_s=end,events=events,event_count=len(events),pieces=pieces,
                         subdivisions=count,**ledger))
    return dict(frame=model["structure"]["frame"],steps=rows,restart=restart)


def advance_piece(*, model, command, max_step_s, tolerance_s, max_substeps,
                  initial=None, restart=None, cursor=None, follower_samples=None, coverage_fraction=None):
    """Advance one accepted step. A null output cursor ends this command."""
    if (not model.get("stops") or {"initial","restart","segments"} & model.keys()
            or (initial is not None and restart is not None)):
        raise ValueError("give a stop model, external initial or restart state and segments")
    if (type(max_substeps) is not int or max_substeps<=0
            or any(type(t) not in (float,int) for t in (tolerance_s,max_step_s))
            or not 0<tolerance_s<=max_step_s<math.inf):
        raise ValueError("check positive tolerance_s, max_step_s and max_substeps")
    duration = command["dt_s"]
    if type(duration) not in (float,int) or not 0<duration<math.inf:
        raise ValueError("give positive finite dt_s")
    if duration/max_step_s>max_substeps:
        raise ValueError("increase max_substeps for the requested schedule")
    count = max(1,math.ceil(duration/max_step_s))
    j,i,left = (0,0,duration/count) if cursor is None else cursor
    if i>=max_substeps:
        raise ValueError("event subdivision unresolved within max_substeps")
    start = restart["state"]["time_s"] if restart is not None else 0.
    if follower_samples is not None or coverage_fraction is not None:
        from ._follower_events import advance
        step = advance(dict(model,initial=initial,restart=restart),dict(command,dt_s=left),
                       tolerance_s,1 if follower_samples is None else follower_samples,
                       1. if coverage_fraction is None else coverage_fraction)
    else:
        step = solid_pulse.to_event(**model,initial=initial,restart=restart,
            segment=dict(command,dt_s=left),tolerance_s=tolerance_s)
    result = step["result"]
    row = result["steps"][0]
    if not start<row["time_s"]<math.inf:
        raise ValueError("unresolved event clock")
    remaining = step["remaining"]
    event = None
    if step["bracket_s"] is not None:
        lo,hi = step["bracket_s"]
        event = dict(piece=i,changed=row["stops"]["changed"],
                     start_s=start,bracket_s=[start+lo,start+hi])
    piece = dict(subdivision=j,dt_s=step.get("advanced_s", left if event is None else step["bracket_s"][1]),
                 result=result,remaining=remaining)
    if remaining is None:
        cursor = None if j+1==count else [j+1,i+1,duration/count]
    else:
        if not 0<remaining["dt_s"]<left:
            raise ValueError("unresolved duration after event")
        cursor = [j,i+1,remaining["dt_s"]]
    return piece,event,cursor,count
