"""Replay converged synthetic coating hits with a sibling OS Photonics checkout."""
import json
from pathlib import Path
import subprocess

from os_physics import examples, photonics


def main():
    cli = Path(__file__).resolve().parents[2]/"os-photonics"/"os_photonics"/"cli.cjs"
    case = examples.solve("workflow/stack_scan")["steps"]["mount"]["fields"]["case"]
    results = [json.loads(subprocess.check_output(["node", str(cli)],
                          input=json.dumps(hit["request"]).encode()))
               for hit in photonics.stack_requests(case)]
    report = photonics.check_stacks(case, results)
    print(len(results), report["max_error_W"])
    if not report["within"]:
        raise ValueError("local and returned film powers disagree")


if __name__ == "__main__":
    main()
