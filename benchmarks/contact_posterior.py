"""A nonuniform four-point guide load with opposing compliant stops."""
import json
import numpy as np

from os_physics.contact_posterior import audit


def case(load=(5., -2., -4., 3.)):
    # Four nodes in a chain, plus one midpoint on each side.
    K = np.diag([3, 4, 4, 3])-np.eye(4, k=1)-np.eye(4, k=-1)
    B = np.vstack([np.eye(4), [.5, .5, 0., 0.]])
    return dict(stiffness_N_m=(2**20*K).tolist(), normals=np.vstack((B, -B)).tolist(),
                gaps_m=[2**-20]*10, springs_N_m=[2**22]*10,
                load_N=list(load))


def study(data):
    K, B, f, g, k = [np.array(data[name]) for name in
                     ("stiffness_N_m", "normals", "load_N", "gaps_m", "springs_N_m")]
    trial = np.linalg.solve(K, f)
    history = []
    for _ in range(10):
        report = audit(**data, displacement_m=trial)
        history.append(dict(displacement_m=trial.tolist(), **report))
        if not report["branch_changes"]:
            break
        A = B @ trial > g
        weighted = B[A].T*k[A]
        trial = np.linalg.solve(K+weighted @ B[A], f+weighted @ g[A])
    return history


if __name__ == "__main__":
    cases = [case(), case((5, -2, -7, 3)), case((10, 3, -8, -6))]
    print(json.dumps([dict(inputs=data, history=study(data)) for data in cases],
                     default=str, allow_nan=False))
