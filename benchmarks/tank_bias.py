"""Cross a common wall-thermometer offset with opposing heat capacity shifts."""
import argparse
import json

from benchmarks.tank_shape import case as tilted


def case(floor=2.):
    data = tilted(0.,floor)
    samples = [dict(probability=.25,fluid=tilted(a)["fluid"],wall_shift_K=d)
               for a in (-.02,.02) for d in (-.01,.01)]
    data["fluid_study"] = dict(source="synthetic independent two-point uncertainties",samples=samples)
    return data


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--floor",type=float,default=2.)
    print(json.dumps(case(parser.parse_args().floor)))
