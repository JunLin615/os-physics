"""Verified steady relay fields and iteration history in a trusted single-writer cache."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from . import project, relay_blocks


def digest(value):
    h = hashlib.sha256()
    for piece in json.JSONEncoder(sort_keys=True, allow_nan=False).iterencode(value):
        h.update(piece.encode())
    return h.hexdigest()


def kernel():
    from . import instrument, quadratic_heat, solid, transfer
    return digest([relay_blocks._hash(Path(path)) for path in
                   (__file__, instrument.__file__, quadratic_heat.__file__, solid.__file__, transfer.__file__)])


def _path(root, key):
    if not isinstance(key,str) or len(key)!=64 or set(key)-set("0123456789abcdef"):
        raise ValueError("invalid relay archive digest")
    return Path(root)/(key+".archive")


def load(root, key):
    path = _path(root,key)
    if path.is_symlink() or relay_blocks._hash(path)!=key:
        raise ValueError("relay archive changed")
    return project.loads(path.read_text())


def store(root, value):
    with TemporaryDirectory(dir=root) as tmp:
        path = Path(tmp)/"part"
        with path.open("w") as stream:
            json.dump(value,stream,sort_keys=True,allow_nan=False)
        key = relay_blocks._hash(path)
        dest = _path(root,key)
        if dest.exists():
            load(root,key)
        else:
            path.rename(dest)
        return key


def cached(root, inputs, compute):
    """Publish the lookup record only after writing all referenced chunks."""
    key = digest(inputs)
    record = Path(root)/(key+".lookup")
    if not record.exists():
        ref = store(root,compute())
        with TemporaryDirectory(dir=root) as tmp:
            path = Path(tmp)/"record"
            path.write_text(json.dumps([ref,digest([key,ref])]))
            path.rename(record)
    ref,check = project.loads(record.read_text())
    if record.is_symlink() or check!=digest([key,ref]):
        raise ValueError("relay archive lookup changed")
    return ref,load(root,ref)


def pack(root, value, size):
    # Split long arrays along their first dimension. Retain small nested
    # dictionaries so callers can navigate to a single quantity by name.
    if isinstance(value,dict):
        if "$parts" in value:
            raise ValueError("reserved relay archive field")
        return {k:pack(root,v,size) for k,v in value.items()}
    if isinstance(value,list):
        if len(value)>size:
            return {"$parts":[store(root,value[i:i+size]) for i in range(0,len(value),size)]}
        return [pack(root,x,size) for x in value]
    return value


def blocks(root, key, *path):
    """Yield consecutive list chunks at e.g. ('thermal','temperature_K')."""
    value = load(root,key)
    for item in path:
        value = value[item]
    if isinstance(value,dict) and "$parts" in value:
        for ref in value["$parts"]:
            yield load(root,ref)
    elif isinstance(value,list):
        yield restore(root,value)
    else:
        raise ValueError("select a list field")


def restore(root, value):
    if isinstance(value,dict):
        if "$parts" in value:
            return [x for ref in value["$parts"] for x in load(root,ref)]
        return {k:restore(root,v) for k,v in value.items()}
    if isinstance(value,list):
        return [restore(root,x) for x in value]
    return value


def solution(root, key):
    """Reassemble one complete heated_facets result."""
    return restore(root,load(root,key))


def history(root, key):
    """Yield verified sweep records newest first, including pruned sweeps."""
    while key:
        record = load(root,key)
        yield record
        key = record["previous"]

def verify(root, manifest):
    """Check even the unrequested fields without decoding all the stresses."""
    if isinstance(manifest,dict):
        if "$parts" in manifest:
            for ref in manifest["$parts"]:
                path = _path(root,ref)
                if path.is_symlink() or relay_blocks._hash(path)!=ref:
                    raise ValueError("relay archive changed")
        else:
            for item in manifest.values():
                verify(root,item)
    elif isinstance(manifest,list):
        for item in manifest:
            verify(root,item)
