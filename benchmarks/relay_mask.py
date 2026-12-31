"""Half-plane stop in the mechanical world frame of the two hot drums."""
import json
from thermal_relay import job


def example():
    case = job()
    case.update(follow_pose=True, normal_flux=True, history_limit=2)
    a,b,c,d = [[.0101,y,z] for y,z in [(-.001,.002),(0,.002),(0,.004),(-.001,.004)]]
    case["sheets"][0]["masks"] = [dict(triangles_m=[[a,b,c],[a,c,d]])]
    return case


if __name__ == "__main__":
    print(json.dumps(example()))
