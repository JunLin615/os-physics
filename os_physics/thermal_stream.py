"""Write an installed transient thermal case to a field journal."""

import argparse
import json
from pathlib import Path

from . import project, thermal


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory")
    parser.add_argument("input",type=Path)
    for key in ("source","frame","revision"):
        parser.add_argument("--"+key,required=True)
    parser.add_argument("--resume",action="store_true")
    parser.add_argument("--budget",type=int,help="maximum new intervals")
    args = parser.parse_args()
    try:
        case = project.loads(args.input.read_text(encoding="utf8"))
        result = thermal.stream(args.directory,case,source=args.source,
                                frame=args.frame,revision=args.revision,
                                resume=args.resume,budget=args.budget)
        print(json.dumps(dict(steps=result["journal_steps"],time_s=result["times_s"][-1],
                              complete=result["complete"],advanced=result["advanced"],
                              residual_W=result["residual_W"]),allow_nan=False))
    except (ValueError,TypeError,KeyError,IndexError,ArithmeticError,RuntimeError,OSError,
            AttributeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
