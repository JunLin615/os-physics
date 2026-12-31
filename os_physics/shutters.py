"""Snapshot JSONL exposure windows with constant working memory."""
from contextlib import contextmanager
from hashlib import sha256
from math import isfinite
from struct import Struct
from tempfile import TemporaryFile

from . import project

_pair = Struct("<dd")


class Schedule:
    def __init__(self, stream, rows):
        self.stream = stream
        digest = sha256()
        stop = 0.
        self.size = 0
        for row in rows:
            if (not isinstance(row,list) or len(row)!=2 or
                    any(type(t) not in (int,float) for t in row)
                    or not stop<=row[0]<row[1] or not isfinite(row[1])):
                raise ValueError("give disjoint ordered shutter pairs in seconds")
            data = _pair.pack(*row)
            if not stop<=float(row[0])<float(row[1]):
                raise ValueError("shutter below clock resolution")
            stream.write(data)
            digest.update(data)
            self.size += 1
            stop = float(row[1])
        self.identity = {"shutter_pairs_f64le":digest.hexdigest()}

    def __len__(self):
        return self.size

    def __getitem__(self,i):
        if i<0:
            i += self.size
        if not 0<=i<self.size:
            raise IndexError(i)
        self.stream.seek(i*_pair.size)
        return list(_pair.unpack(self.stream.read(_pair.size)))


@contextmanager
def schedule(lines):
    with TemporaryFile() as stream:
        yield Schedule(stream,(project.loads(line) for line in lines))


class Times:
    """A bisection view of openings, closings or interleaved edges."""
    def __init__(self, windows, side=None):
        self.windows = windows
        self.side = side

    def __len__(self):
        return len(self.windows)*(2 if self.side is None else 1)

    def __getitem__(self,i):
        if isinstance(i,slice):
            return [self[j] for j in range(*i.indices(len(self)))]
        if self.side is None:
            return self.windows[i//2][i%2]
        return self.windows[i][self.side]


class Poses:
    """Index variable length camera records without retaining the time axis."""
    _entry = Struct("<dQQ")

    def __init__(self, data, index, lines):
        self.data,self.index = data,index
        self.size = 0
        digest = sha256()
        for line in lines:
            row = project.loads(line)
            t = row["time_s"]
            if (type(t) not in (int,float) or not isfinite(t)
                    or (t!=0 if not self.size else float(t)<=last)):
                raise ValueError("give increasing pose times starting at zero")
            last = float(t)
            raw = line.encode("utf8")
            entry = self._entry.pack(last,data.tell(),len(raw))
            index.write(entry)
            data.write(raw)
            digest.update(entry)
            digest.update(raw)
            self.size += 1
        if not self.size:
            raise ValueError("empty pose schedule")
        self.identity = dict(poses_jsonl=digest.hexdigest())

    def __len__(self):
        return self.size

    def entry(self,i):
        if not 0<=i<self.size:
            raise IndexError(i)
        self.index.seek(i*self._entry.size)
        return self._entry.unpack(self.index.read(self._entry.size))

    def __getitem__(self,i):
        _,offset,size = self.entry(i)
        self.data.seek(offset)
        return project.loads(self.data.read(size))


class PoseTimes:
    def __init__(self, poses):
        self.poses = poses

    def __len__(self):
        return len(self.poses)

    def __getitem__(self,i):
        return self.poses.entry(i)[0]


@contextmanager
def pose_schedule(lines):
    with TemporaryFile() as data, TemporaryFile() as index:
        yield Poses(data,index,lines)


class HeatSteps:
    """Fixed-size records for a piecewise constant incident power history."""
    def __init__(self, stream, lines):
        self.stream = stream
        digest = sha256()
        self.size = 0
        self.duration_s = 0.
        for line in lines:
            row = project.loads(line)
            if not isinstance(row,dict) or set(row)-{"dt_s","power_factor"}:
                raise ValueError("expect a thermal step")
            dt,factor = row.get("dt_s"),row.get("power_factor",1.)
            if (any(type(a) not in (int,float) or not isfinite(a) for a in (dt,factor))
                    or factor<0 or not self.duration_s<self.duration_s+dt<float("inf")):
                raise ValueError("give increasing times and nonnegative power factors")
            data = _pair.pack(dt,factor)
            stream.write(data)
            digest.update(data)
            self.size += 1
            self.duration_s += dt
        if not self.size:
            raise ValueError("empty heat schedule")
        self.identity = dict(heat_steps_f64le=digest.hexdigest())

    def __len__(self):
        return self.size

    def __getitem__(self,i):
        if not 0<=i<self.size:
            raise IndexError(i)
        self.stream.seek(i*_pair.size)
        dt,factor = _pair.unpack(self.stream.read(_pair.size))
        return dict(dt_s=dt,power_factor=factor)


@contextmanager
def heat_schedule(lines):
    with TemporaryFile() as stream:
        yield HeatSteps(stream,lines)
