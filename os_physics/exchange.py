"""Bundle a reproducible project and its VTK views for local exchange."""
import argparse
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZIP_DEFLATED

from . import export, project


def _views(record, step, indices, display_scale):
    analysis = record.get("analysis")
    case, fields = record["case"], record["fields"]
    if analysis == "workflow":
        if step not in fields["steps"]:
            raise ValueError("select a workflow step")
        row = fields["steps"][step]
        case, fields, analysis = row["case"], row["fields"], row["analysis"]
    elif step is not None:
        raise ValueError("step requires workflow")
    if analysis == "import_contact":
        case, fields = fields["case"], fields["result"]
    elif analysis is not None:
        raise ValueError("choose a solid, parts, assembly, surface_contact or import_contact")
    contact = case["kind"] == "surface_contact"
    if indices is None:
        indices = list(range(len(fields["history"]))) if contact else [None]
    elif (not isinstance(indices, list) or not indices or
          any(type(i) is not int or i < 0 for i in indices) or len(set(indices)) != len(indices)):
        raise ValueError("select unique nonnegative snapshot indices")
    with TemporaryDirectory() as root:
        for index in indices:
            suffix = "" if index is None else f"-{index}"
            path = Path(root)/f"solid{suffix}.vtk"
            export.write_vtk(path, case, fields, snapshot_index=index, display_scale=display_scale)
            yield path.name, path.read_bytes()
            if contact:
                cloud = Path(root)/f"contact{suffix}.vtk"
                export.write_contact_vtk(cloud, fields, index)
                yield cloud.name, cloud.read_bytes()


def write(path, case, *, source, revision, readings, analysis=None, step=None,
          indices=None, display_scale=0.):
    """Solve once. Store all inputs and fields with views of one selected result."""
    record = project.record(case, source=source, revision=revision, readings=readings,
                            analysis=analysis)
    options = dict(step=step, indices=indices, display_scale=display_scale)
    data = dict(format="os-physics/exchange-1", options=options, project=record)
    stream = BytesIO()
    with ZipFile(stream, "w", compression=ZIP_DEFLATED) as archive:
        archive.writestr("exchange.json", json.dumps(data, allow_nan=False, ensure_ascii=False))
        for name, raw in _views(record, **options):
            archive.writestr(name, raw)
    with Path(path).open("xb") as target:
        target.write(stream.getvalue())


def check(path):
    """Regenerate VTK from the saved fields and independently rerun selected readings."""
    with ZipFile(path) as archive:
        names = archive.namelist()
        if names.count("exchange.json") != 1 or len(names) != len(set(names)):
            raise ValueError("require one exchange.json and unique members")
        data = project.loads(archive.read("exchange.json"))
        if data["format"] != "os-physics/exchange-1":
            raise ValueError("unsupported exchange format")
        views = {name: name in names and archive.read(name) == raw
                 for name, raw in _views(data["project"], **data["options"])}
        extra = sorted(set(names)-set(views)-{"exchange.json"})
    replay = project.replay(data["project"])
    return dict(views=views, unexpected=extra, replay=replay,
                within=replay["within"] and all(views.values()) and not extra)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--create", type=Path, help="JSON arguments to write")
    args = parser.parse_args()
    if args.create:
        write(args.archive, **project.loads(args.create.read_text(encoding="utf8")))
    else:
        report = check(args.archive)
        print(json.dumps(report, allow_nan=False))
        return 0 if report["within"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
