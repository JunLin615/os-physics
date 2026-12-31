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
