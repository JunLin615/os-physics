import argparse
import json
import sys
from pathlib import Path
from . import capabilities
from .project import analyses, extensions, loads, run


def main():
    parser = argparse.ArgumentParser(description="Solve SI JSON cases, one output line per case")
    parser.add_argument("cases", nargs="*", help="JSON paths or - for stdin")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--list-extensions", action="store_true", help="show optional analyses and engine dependencies")
    mode.add_argument("--list-analyses", action="store_true", help="show named analysis inputs")
    mode.add_argument("--list-examples", action="store_true", help="list bundled example inputs")
    mode.add_argument("--example", help="print an editable JSON input by example ID")
    mode.add_argument("--run-example", help="solve a bundled example by ID")
    mode.add_argument("--workflow", action="store_true", help="run ordered models linked by JSON paths")
    mode.add_argument("--analysis", help="run this analysis for each JSON input")
    mode.add_argument("--list", action="store_true", help="show model inputs")
    parser.add_argument("--fields", help="comma-separated output paths, e.g. history/0/pointing_rad")
    mode.add_argument("--beam", help="Photonics beam result path or - for stdin, replaces assembly absorption")
    parser.add_argument("--inspect-input", action="store_true",
                        help="check signatures and list children of --fields input paths without solving")
    parser.add_argument("--store", nargs=2, metavar=("DIRECTORY", "SPEC"),
                        help="write selected result arrays to a new field store")
    mode.add_argument("--rows", nargs=4, metavar=("DIRECTORY", "NAME", "START", "STOP"),
                      help="read a half-open range from a stored array as JSON lines")
    args = parser.parse_args()
    if args.store and (len(args.cases) > 1 or args.inspect_input or args.rows or
                       args.list_examples or args.list_extensions or args.list or
                       args.list_analyses or args.example):
        parser.error("--store needs one solve")
    if args.rows:
        if args.cases or args.fields or args.inspect_input:
            parser.error("--rows takes no cases, --fields or --inspect-input")
        from .field_store import blocks, catalog
        folder, name, start, stop = args.rows
        try:
            info = catalog(folder)
            for i, rows in blocks(folder, name, start=int(start), stop=int(stop)):
                print(json.dumps(dict(field=name, frame=info["frame"], source=info["source"],
                                      revision=info["revision"], spec=info["fields"][name],
                                      start=i, rows=rows.tolist()), allow_nan=False))
        except (ValueError, OSError, TypeError, KeyError, EOFError) as exc:
            parser.error(str(exc))
        return
    if args.inspect_input and (args.list_examples or args.list_extensions or args.list or
                               args.list_analyses or args.beam or args.example or args.run_example):
        parser.error("--inspect-input takes model, --analysis or --workflow files")
    bundled = args.list_examples or args.example is not None or args.run_example is not None
    if bundled and args.cases:
        parser.error("bundled examples take no input files")
    if args.list_examples or args.example is not None:
        if args.fields:
            parser.error("use --run-example with --fields")
        from . import examples
        try:
            data = examples.catalog() if args.list_examples else examples.load(args.example)
            print(json.dumps(data, allow_nan=False))
        except (ValueError, OSError) as exc:
            parser.error(str(exc))
        return
    if args.beam and (len(args.cases) != 1 or args.beam == args.cases[0] == "-"):
        parser.error("--beam needs one separate assembly input")
    if args.list_extensions:
        print(json.dumps(extensions()))
        return
    if args.list or args.list_analyses:
        print(json.dumps(analyses() if args.list_analyses else capabilities()))
        return
    failed = False
    for path in args.cases or ["-"]:
        try:
            if args.run_example is not None:
                from . import examples
                path = args.run_example
                result = examples.solve(path)
            else:
                raw = sys.stdin.read() if path == "-" else Path(path).read_text(encoding="utf8")
                case = loads(raw)
                if args.beam:
                    from .photonics import with_beam
                    beam = sys.stdin.read() if args.beam == "-" else Path(args.beam).read_text(encoding="utf8")
                    case = with_beam(case, loads(beam))
                if args.inspect_input:
                    from .discovery import inspect_input
                    result = inspect_input(case, analysis=args.analysis, workflow=args.workflow,
                                           paths=args.fields.split(",") if args.fields else None)
                elif args.workflow:
                    from .workflow import solve
                    result = solve(**case)
                else:
                    result = run(case, args.analysis)
            if args.store:
                from .field_store import write
                folder, spec = args.store
                options = loads(Path(spec).read_text(encoding="utf8"))
                for key in ("frame", "source"):
                    if isinstance(result, dict) and isinstance(result.get(key), str):
                        if options.setdefault(key, result[key]) != result[key]:
                            raise ValueError(f"store {key} differs from result")
                manifest = write(folder, result, **options)
                if not args.fields:
                    result = manifest
            if args.fields and not args.inspect_input:
                from .study import read
                result = {k: read(result, k) for k in args.fields.split(",")}
            print(json.dumps(result, allow_nan=False))
        except (ValueError, TypeError, KeyError, IndexError, ArithmeticError, RuntimeError, OSError, AttributeError) as exc:
            print(json.dumps(dict(case=path, error=str(exc))), file=sys.stderr)
            failed = True
    return 2 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
