"""Page implicit optical heating. Read a case and optional checkpoint, write one JSON page."""
import argparse
import json
from pathlib import Path

from . import hot_etalon, project


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",type=Path)
    parser.add_argument("--budget",required=True,type=int)
    parser.add_argument("--previous",type=Path)
    parser.add_argument("--rounds",action="store_true")
    args = parser.parse_args()
    token = None
    if args.previous:
        token = project.loads(args.previous.read_text(encoding="utf8"))["checkpoint"]
        if token is None:
            parser.error("previous run is complete")
    page = hot_etalon.advance(project.loads(args.case.read_text(encoding="utf8")),
                              budget=args.budget,checkpoint=token,rounds=args.rounds)
    print(json.dumps(page,allow_nan=False))


if __name__=="__main__":
    main()
