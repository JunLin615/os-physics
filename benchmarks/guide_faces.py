"""Hold the positive stop fixed and reverse the negative stiffness pattern."""
import json

from .guide_graded import run


def study(p=8):
    for negative in (("1/2", 1, 2), (2, 1, "1/2")):
        result = run(p, [(1, k) for k in negative])
        for row in result["cases"]:
            yield dict(order=p, minus=negative, slope=row["slope"],
                       strips=[dict(area=list(map(float, s["joint"])),
                                    force_mN=[float(1000*x) for x in s["work"]["joint_N"]])
                               for s in row["strips"]])


if __name__ == "__main__":
    for case in study():
        print(json.dumps(case, allow_nan=False), flush=True)
