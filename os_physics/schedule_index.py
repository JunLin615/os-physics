"""Persist validated port_history schedules and read only requested blocks."""
import argparse
from contextlib import closing, contextmanager
from hashlib import sha256
import json
from pathlib import Path
import sqlite3

from . import project, shutters

_TYPES = {"windows": shutters.Schedule, "poses": shutters.Poses, "heat": shutters.HeatSteps}
_OPEN = {"windows": shutters.schedule, "poses": shutters.pose_schedule, "heat": shutters.heat_schedule}
_BLOCK = 65536


def _checksum(key, stream, number, data):
    return sha256(f"{key}:{stream}:{number}:".encode()+data).digest()


def build(path, kind, lines):
    """Snapshot one JSONL iterable. Publish the catalog only on commit."""
    with _OPEN[kind](lines) as source:
        meta = dict(format=1,kind=kind,size=len(source),identity=source.identity)
        if kind=="heat":
            meta["duration_s"] = source.duration_s
        raw = json.dumps(meta,sort_keys=True).encode()
        key = sha256(raw).hexdigest()
        with Path(path).open("xb"):
            pass
        with closing(sqlite3.connect(path)) as db, db:
            db.execute("BEGIN")
            db.execute("CREATE TABLE catalog(raw BLOB, key TEXT)")
            db.execute("CREATE TABLE blocks(name TEXT, n INTEGER, data BLOB, check_value BLOB,"
                       "PRIMARY KEY(name,n)) WITHOUT ROWID")
            for name in (("index","data") if kind=="poses" else ("stream",)):
                stream = getattr(source,name)
                stream.seek(0)
                for i,data in enumerate(iter(lambda: stream.read(_BLOCK),b"")):
                    db.execute("INSERT INTO blocks VALUES (?,?,?,?)",
                               (name,i,data,_checksum(key,name,i,data)))
            db.execute("INSERT INTO catalog VALUES (?,?)",(raw,key))
        return meta


class _Reader:
    def __init__(self, db, key, name):
        self.db,self.key,self.name = db,key,name
        self.cached = None

    def seek(self, offset):
        self.offset = offset

    def read(self, size):
        output = bytearray()
        while len(output)<size:
            n,start = divmod(self.offset,_BLOCK)
            if n!=self.cached:
                row = self.db.execute("SELECT data,check_value FROM blocks WHERE name=? AND n=?",
                                      (self.name,n)).fetchone()
                if not row or _checksum(self.key,self.name,n,row[0])!=row[1]:
                    raise ValueError(f"damaged schedule block {self.name} {n}")
                self.cached,self.data = n,row[0]
            piece = self.data[start:start+size-len(output)]
            if not piece:
                raise ValueError("truncated schedule")
            output.extend(piece)
            self.offset += len(piece)
        return bytes(output)


@contextmanager
def indexed(path, kind):
    """Open a pinned read transaction, checking metadata and each accessed block."""
    with closing(sqlite3.connect(Path(path).resolve().as_uri()+"?mode=ro",uri=True)) as db:
        db.execute("BEGIN")
        raw,key = db.execute("SELECT raw,key FROM catalog").fetchone()
        meta = project.loads(raw)
        if sha256(raw).hexdigest()!=key or meta["format"]!=1 or meta["kind"]!=kind:
            raise ValueError("wrong or damaged schedule catalog")
        cls = _TYPES[kind]
        result = cls.__new__(cls)
        result.size,result.identity = meta["size"],meta["identity"]
        if kind=="heat":
            result.duration_s = meta["duration_s"]
        for name in (("index","data") if kind=="poses" else ("stream",)):
            setattr(result,name,_Reader(db,key,name))
        yield result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind",choices=_TYPES)
    parser.add_argument("source",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    with args.source.open(encoding="utf8") as lines:
        print(json.dumps(build(args.output,args.kind,lines)))
