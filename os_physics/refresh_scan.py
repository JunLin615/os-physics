"""Ordered serial reads of channels sharing a periodic update."""
from fractions import Fraction as F

from .refresh_clock import _arcs, _number, _starts


def _bounds(windows, columns, step, period, error):
    # Earliest slot at row j, column c = floor((x[j,c]-phase)/period).
    starts = [_starts([v],2*error) for v in columns]
    trace = []
    for a,b in windows:
        row = []
        for c,iterator in enumerate(starts):
            s = next(iterator)
            x = a+c*step
            if s:
                x = max(x,trace[s-1][c][0]+period)
            if row:
                x = max(x,row[-1][0])
            row.append((x,b-(len(columns)-1-c)*step))
        trace.append(row)
    return trace


def solve(*,source,period_s,windows_s,channels_K,order,min_spacing_s,error_K=0,loss_check=False,history=None):
    """One window per scan. Constrain adjacent read separation within each scan."""
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe the scan and timing source")
    if (not isinstance(channels_K,dict) or not channels_K or not isinstance(order,list)
            or any(not isinstance(k,str) or not k.strip() for k in order)
            or len(order)!=len(channels_K) or set(order)!=set(channels_K)):
        raise ValueError("order must list each named channel once")
    if type(loss_check) is not bool:
        raise ValueError("loss_check must be boolean")
    period,step,error = map(_number,(period_s,min_spacing_s,error_K))
    span = step*(len(order)-1)
    if step<0 or period<=span or error<0:
        raise ValueError("need nonnegative spacing and error, minimum scan span below period")
    if not isinstance(windows_s,list) or len(windows_s)<2:
        raise ValueError("need at least two scans")
    windows = []
    for w in windows_s:
        if not isinstance(w,list) or len(w)!=2:
            raise ValueError("give closed scan windows")
        a,b = map(_number,w)
        if b-a<span or (windows and a<=windows[-1][1]):
            raise ValueError("use separated windows wide enough for the scan")
        windows.append((a,b))
    columns = []
    for key in order:
        v = channels_K[key]
        if not isinstance(v,list) or len(v)!=len(windows):
            raise ValueError("need one reading per scan")
        columns.append(list(map(_number,v)))
        if min(columns[-1])<=0:
            raise ValueError("need positive absolute temperatures")
    if history is not None:
        if loss_check:
            raise ValueError("a specified thermal history requires every scheduled refresh")
        from ._refresh_history import match
        return match(source, windows, columns, order, period, step, error, history)
    trace = _bounds(windows,columns,step,period,error)
    arcs = _arcs(period,(pair for row in trace for pair in row))
    result = dict(source=source,phase_open_closed_s=arcs,feasible=bool(arcs))
    if arcs:
        phase = F(arcs[0][1])
        reads = []
        for (a,b),row in zip(windows,trace):
            at = a
            times = []
            for x,_ in row:
                slot = (x-phase)//period
                at = max(at,phase+period*slot)
                if at>b or (at-phase)//period!=slot:
                    raise ArithmeticError("slot reconstruction failed")
                times.append(str(at))
                at += step
            reads.append(times)
        result.update(phase_s=str(phase),order=order,reads_s=reads)
        if loss_check:
            from ._refresh_loss import losses
            slots = [[(F(t)-phase)//period for t in v] for v in zip(*reads)]
            result["witness_losses"] = losses(columns, slots, error)
    return result
