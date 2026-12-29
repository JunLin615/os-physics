"""Record the synthetic two-engine gauge study and replay Physics without Photonics."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
import subprocess

from os_physics.feedback import iterate
from .feedback_gauge import inputs, compare


def run(request, optical, *, capture_fields=None):
    case, beam, law = request
    fields = iterate(case, beam, optical, **law)
    if capture_fields is not None:
        capture_fields.update(fields["assembly"])
    return dict(trace=fields["trace"], surface=fields["surface"],
                gauge=compare(case, fields["assembly"], optical))


def record(request, optical, provenance):
    calls = []

    def capture(query):
        saved = deepcopy(query)
        response = optical(query)
        calls.append(dict(query=saved, response=deepcopy(response)))
        return response

    archive = dict(format="feedback-gauge-1", provenance=provenance,
                   request=deepcopy(request), calls=calls)
    archive["expected"] = run(request, capture)
    return archive


def replay(archive, *, include_fields=False):
    if archive["format"] != "feedback-gauge-1":
        raise ValueError("unsupported exchange format")
    calls = iter(archive["calls"])

    def respond(query):
        call = next(calls, None)
        if call is None or query != call["query"]:
            raise ValueError(f"optical request mismatch at call {respond.index}")
        respond.index += 1
        return deepcopy(call["response"])

    respond.index = 0
    fields = {} if include_fields else None
    actual = run(archive["request"], respond, capture_fields=fields)
    if next(calls, None) is not None:
        raise ValueError("unused optical responses")
    if actual != archive["expected"]:
        raise ValueError("thermal trace, surface or gauge mismatch")
    return dict(calls=respond.index, provenance=archive["provenance"],
                last=actual["trace"][-1], gauge=actual["gauge"],
                **({"assembly": fields} if include_fields else {}))


def revision(module):
    location = Path(module.__file__).resolve().parent
    def git(*args):
        return subprocess.check_output(["git", "-C", location, *args], text=True).strip()
    return dict(head=git("rev-parse", "HEAD"), modified=bool(git("status", "--porcelain")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("record", "replay"))
    parser.add_argument("file", type=Path)
    args = parser.parse_args()
    if args.action == "record":
        import os_physics
        import os_photonics
        info = dict(physics=revision(os_physics), photonics=revision(os_photonics),
                    node=subprocess.check_output(["node", "--version"], text=True).strip())
        data = record(inputs(), os_photonics.solve, info)
        encoded = json.dumps(data, allow_nan=False)
        with args.file.open("x", encoding="utf8") as output:
            output.write(encoded)
    print(json.dumps(replay(json.loads(args.file.read_text(encoding="utf8"))), allow_nan=False))
