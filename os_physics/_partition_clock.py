"""Align held thermal and mechanical loads with prescribed motion knots."""
import numpy as np
from scipy.spatial.transform import Rotation, Slerp

from ._partition_spin import matrix
from .overlap import _array


def events(changes, duration):
    last = 0.
    for row in changes:
        t = row["time_s"]
        fields = set(row)-{"time_s"}
        if (type(t) not in (float,int) or not last<t<duration or not fields
                or fields-{"loads_N","cell_power_W"} or any(row[k] is None for k in fields)):
            raise ValueError("give ordered interior load changes on one or both channels")
        last = t
        yield t,row


def _pose(a,b,f,spin):
    result = {}
    for name in sorted(a.keys()|b.keys()):
        if spin:
            pair = Rotation.from_matrix([matrix(table,name) for table in (a,b)])
            if (pair[0].inv()*pair[1]).magnitude()>=np.pi-1e-12:
                raise ValueError("split ambiguous half-turn at an intermediate rotation")
            result[name] = Slerp([0.,1.],pair)(f).as_matrix().tolist()
        else:
            u,v = [_array(t.get(name,[0.]*3),(3,),"translation") for t in (a,b)]
            result[name] = ((1-f)*u+f*v).tolist()
    return result


def align(duration, changes, translations, rotations, start, orientation):
    schedule = dict(events(changes,duration))
    n = len(translations)
    ticks = [k*(duration/n) for k in range(n)]+[duration]
    cuts = sorted(schedule.keys() | set(ticks))
    offsets,frames,steps = [],[],[]
    k = 0
    for left,right in zip(cuts,cuts[1:]):
        end,turn = translations[k],rotations[k]
        if right==ticks[k+1]:
            start,orientation = end,turn
            k += 1
        else:
            f = (right-ticks[k])/(ticks[k+1]-ticks[k])
            end,turn = _pose(start,end,f,False),_pose(orientation,turn,f,True)
        offsets.append(end)
        frames.append(turn)
        steps.append((right,right-left,schedule.get(left,{})))
    return offsets,frames,steps
