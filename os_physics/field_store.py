"""Local, row-addressable numeric field exchange for trusted results."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import project, study


_FORMAT = "os-physics/fields-1"


def write(directory, result, fields, *, frame, source, revision, block_rows=65536):
    """Export named rectangular arrays without a second full in-memory copy."""
    if not all(isinstance(v, str) and v.strip() for v in (frame, source, revision)):
        raise ValueError("name the coordinate frame, source and revision")
    if type(block_rows) is not int or block_rows < 1 or not isinstance(fields, dict) or not fields:
        raise ValueError("give named fields and a positive integer block_rows")
    root = Path(directory)
    root.mkdir()
    manifest = dict(format=_FORMAT, frame=frame, source=source, revision=revision, fields={})
    for i, (name, spec) in enumerate(fields.items()):
        if (not isinstance(name, str) or not name.strip() or set(spec) != {"path", "unit", "dtype"}
                or spec["dtype"] not in ("float64", "int64")
                or not all(isinstance(s, str) and s.strip() for s in spec.values())):
            raise ValueError("give path, unit and float64 or int64 dtype per field")
        data = study.read(result, spec["path"])
        if not isinstance(data, (list, np.ndarray)) or not len(data):
            raise ValueError(f"{name} needs nonempty rows")
        filename = f"field-{i}.npy"
        for start in range(0, len(data), block_rows):
            chunk = np.asarray(data[start:start+block_rows])
            if start == 0:
                shape = (len(data), *chunk.shape[1:])
                out = np.lib.format.open_memmap(root/filename, mode="w+", dtype=spec["dtype"], shape=shape)
            if (chunk.shape[1:] != shape[1:] or chunk.dtype.kind not in "fiu"
                    or not np.isfinite(chunk).all()
                    or (spec["dtype"] == "int64" and (chunk.dtype.kind == "f" or
                        (chunk.dtype.kind == "u" and np.any(chunk > np.iinfo(np.int64).max))))):
                raise ValueError(f"invalid numeric rows for {name} at {start}")
            out[start:start+len(chunk)] = chunk
        out.flush()
        del out
        manifest["fields"][name] = dict(**spec, shape=list(shape), file=filename)
    with (root/"manifest.json").open("x", encoding="utf8") as stream:
        json.dump(manifest, stream, allow_nan=False)
    return manifest


def catalog(directory):
    info = project.loads((Path(directory)/"manifest.json").read_text(encoding="utf8"))
    if info["format"] != _FORMAT:
        raise ValueError("unsupported field format")
    return info


def array(directory, name):
    """Return a read-only memory map, safe to slice before converting to lists."""
    root = Path(directory)
    fields = catalog(root)["fields"]
    spec = fields[name]
    file = spec["file"]
    if file not in {f"field-{i}.npy" for i in range(len(fields))} or (root/file).is_symlink():
        raise ValueError("invalid field file")
    data = np.load(root/file, mmap_mode="r", allow_pickle=False)
    if (spec["dtype"] not in ("float64", "int64") or data.dtype != spec["dtype"]
            or list(data.shape) != spec["shape"]):
        raise ValueError("field differs from manifest")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--create", type=Path, help="JSON case, optional analysis and write options")
    select.add_argument("--field")
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--count", type=int, default=1)
    args = parser.parse_args()
    if args.create:
        spec = project.loads(args.create.read_text(encoding="utf8"))
        result = project.run(spec.pop("case"), spec.pop("analysis", None))
        output = write(args.directory, result, **spec)
    elif args.field:
        if args.start < 0 or args.count < 1:
            parser.error("use nonnegative start and positive count")
        output = array(args.directory, args.field)[args.start:args.start+args.count].tolist()
    else:
        output = catalog(args.directory)
    print(json.dumps(output, allow_nan=False))


if __name__ == "__main__":
    main()
