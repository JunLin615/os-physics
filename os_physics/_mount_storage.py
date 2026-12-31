"""Dynamic storage moduli for small vibrations on relaxed equilibria."""
import numpy as np

from .hot_modes import _law


def resolve(case, row, *, E_Pa=None, foundation_scale=None, joint_scale=None):
    if "temperature_K" not in row:
        raise ValueError("storage laws require a thermal equilibrium")
    s = case["structure"]
    x = np.asarray(s["nodes_m"])
    T = np.asarray(row["temperature_K"])
    temperatures = T[np.asarray(s["tetrahedra"])].mean(axis=1)
    E_Pa = {} if E_Pa is None else E_Pa
    names = case["metadata"]["material_names"]
    if not isinstance(E_Pa, dict) or set(E_Pa)-set(names):
        raise ValueError("use named material E_Pa laws")
    report = dict(cell_K=temperatures.tolist(), cell_E_Pa=[])
    materials = []
    for t, index in zip(temperatures, s["material_ids"], strict=True):
        m = dict(s["materials"][index])
        if names[index] in E_Pa:
            if "E_Pa" not in m:
                raise ValueError("storage E_Pa needs isotropic material")
            m["E_Pa"] = float(_law(E_Pa[names[index]], t))
        materials.append(m)
        report["cell_E_Pa"].append(m.get("E_Pa"))
    structure = dict(s, materials=materials, material_ids=list(range(len(materials))))

    def mean(faces):
        tri = np.asarray(faces)
        a, b, c = x[tri].transpose(1, 0, 2)
        weights = np.linalg.norm(np.cross(b-a, c-a), axis=1)
        return float(np.average(T[tri].mean(axis=1), weights=weights))

    output = {}
    for name, laws in (("foundations", foundation_scale), ("joints", joint_scale)):
        if laws is None:
            continue
        parts = case.get(name, ())
        if len(laws) != len(parts):
            raise ValueError(f"give a storage scale for each of {name}")
        output[name], report[name] = [], []
        for spec, table in zip(parts, laws, strict=True):
            t = (mean(spec["faces"]) if name == "foundations"
                 else .5*(mean(spec["a"])+mean(spec["b"])))
            scale = float(_law(table, t))
            if scale <= 0:
                raise ValueError("use positive storage scale")
            report[name].append(dict(temperature_K=t, scale=scale))
            output[name].append({k: v*scale if k.endswith("_N_m3") else v
                                 for k, v in spec.items()})
    return dict(case, structure=structure, **output), report
