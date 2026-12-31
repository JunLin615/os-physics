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


def _digest(path):
    import hashlib
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for part in iter(lambda: stream.read(1024*1024), b""):
            digest.update(part)
        return digest.hexdigest()


def _json(path, data):
    with path.open("x", encoding="utf8") as stream:
        json.dump(data, stream, allow_nan=False)


def _read_step(path, case_hash):
    hashes = project.loads((path/"checks.json").read_text(encoding="utf8"))
    if hashes["case"] != case_hash or hashes["step"] != path.name:
        raise ValueError("step does not belong to this case or clock")
    actual = {p.name: _digest(p) for p in path.iterdir() if p.name != "checks.json"}
    if actual != hashes["files"]:
        raise ValueError(f"field checksum mismatch in {path.name}")
    return project.loads((path/"row.json").read_text(encoding="utf8"))


def stream(directory, case, *, source, revision, stop=None, resume=False, replay_from=None):
    """Commit transient surface contact after each accepted step, or replay a range.

    stop excludes the indexed step. With replay_from, verify through stop
    without rewriting fields. Trusted local files, one writer per directory.
    """
    from tempfile import TemporaryDirectory
    from .surface_contact import _advance

    root = Path(directory)
    case = project.loads(json.dumps(case, allow_nan=False))
    if (case.get("kind") != "surface_contact" or not (case.get("thermal") or {}).get("times_s")
            or case.get("rail") is not None or case.get("checkpoint") is not None):
        raise ValueError("stream requires transient surface_contact without rail or checkpoint")
    if not all(isinstance(s, str) and s.strip() for s in (source, revision)):
        raise ValueError("name source and revision")
    count = len(case["steps"])
    end = count if stop is None else stop
    if type(end) is not int or not 0 < end <= count:
        raise ValueError("stop must be a positive step count within the case")
    replay = replay_from is not None
    if replay and (resume or type(replay_from) is not int or not 0 <= replay_from < end):
        raise ValueError("use replay_from before stop without resume")
    spec = dict(format="os-physics/contact-stream-1", case=case, revision=revision, source=source)
    record = root/"case.json"
    if resume or replay:
        if project.loads(record.read_text(encoding="utf8")) != spec:
            raise ValueError("case, revision or source changed")
    else:
        root.mkdir()
        _json(record, spec)
    case_hash = _digest(record)
    completed = sorted(p.name for p in root.glob("step-*"))
    def path(i):
        return root/f"step-{i:09d}"
    if completed != [path(i).name for i in range(len(completed))]:
        raise ValueError("missing step in stream")
    start = replay_from if replay else len(completed)
    if (replay and end > len(completed)) or start > end:
        raise ValueError("requested range inconsistent with completed steps")
    restart = _read_step(path(start-1), case_hash) if start else None
    fields = dict(temperature=dict(path="temperature_K", unit="K", dtype="float64"),
                  displacement=dict(path="structure/displacement_m", unit="m", dtype="float64"),
                  pressure=dict(path="pressure_Pa", unit="Pa", dtype="float64"))
    def accept(i, row):
        if replay:
            if row != _read_step(path(i), case_hash):
                raise ValueError(f"replay differs at step {i}")
            return
        with TemporaryDirectory(dir=root) as work:
            stage = Path(work)/"stage"
            write(stage, row, fields, frame=case["structure"]["frame"],
                  source=source, revision=revision)
            _json(stage/"row.json", row)
            hashes = {p.name: _digest(p) for p in stage.iterdir()}
            _json(stage/"checks.json", dict(case=case_hash, step=path(i).name, files=hashes))
            stage.rename(path(i))

    args = {k: v for k, v in case.items() if k not in ("kind", "metadata")}
    out = _advance(**args, start=start, stop=end, restart=restart, accept=accept)
    out.pop("history")
    return dict(start=start, stop=end, replay=replay, geometry=out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--create", type=Path, help="JSON case, optional analysis and write options")
    select.add_argument("--field")
    select.add_argument("--stream", type=Path, help="JSON case, source, revision and stream options")
    select.add_argument("--resume", action="store_true")
    select.add_argument("--replay-from", type=int)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--count", type=int, default=1)
    args = parser.parse_args()
    if args.resume or args.replay_from is not None:
        spec = project.loads((args.directory/"case.json").read_text(encoding="utf8"))
        output = stream(args.directory, spec["case"], revision=spec["revision"], source=spec["source"],
                        resume=args.resume, replay_from=args.replay_from)
    elif args.stream:
        spec = project.loads(args.stream.read_text(encoding="utf8"))
        output = stream(args.directory, **spec)
    elif args.create:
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
