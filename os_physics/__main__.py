import argparse
import json
import sys
from pathlib import Path
from . import capabilities, solve


def main():
    parser = argparse.ArgumentParser(description="Solve SI JSON cases, one output line per case")
    parser.add_argument("cases", nargs="*", help="JSON paths or - for stdin")
    parser.add_argument("--list", action="store_true", help="show model inputs")
    parser.add_argument("--fields", help="comma-separated output keys")
    args = parser.parse_args()
    if args.list:
        print(json.dumps(capabilities()))
        return
    failed = False
    for path in args.cases or ["-"]:
        try:
            raw = sys.stdin.read() if path == "-" else Path(path).read_text(encoding="utf8")
            result = solve(json.loads(raw))
            if args.fields:
                result = {k: result[k] for k in args.fields.split(",")}
            print(json.dumps(result, allow_nan=False))
        except (ValueError, TypeError, KeyError, IndexError, ArithmeticError, RuntimeError, OSError) as exc:
            print(json.dumps(dict(case=path, error=str(exc))), file=sys.stderr)
            failed = True
    return 2 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
