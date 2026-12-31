"""Stress birefringence for straight parallel probes through a faceted solid."""
from itertools import combinations
import numpy as np
from .solid import _strain_matrix, _quadratic_B
from .transmission import _ray


def _height(triangles, xy):
    a, b, c = triangles.transpose(1, 0, 2)
    uv = np.linalg.solve(np.stack((b-a, c-a), axis=2)[:,:2], (xy-a[:,:2])[...,None])[...,0]
    hit = np.flatnonzero((uv.min(axis=1) >= -1e-11) & (uv.sum(axis=1) <= 1+1e-11))
    if not len(hit):
        raise ValueError(f"probe outside clear polygon at {xy.tolist()}")
    i = hit[0]
    return float(a[i,2]+uv[i] @ [b[i,2]-a[i,2], c[i,2]-a[i,2]])


def _retarder(diff, shear2, scale):
    amp = np.hypot(diff, shear2)
    angle = scale*amp
    axes = np.array([[diff, shear2], [shear2, -diff]])
    return np.eye(2)*np.cos(angle)+1j*scale*np.sinc(angle/np.pi)*axes


def evaluate(case, motion, surfaces, *, source, xy_m, wavelength_m, coefficient_per_Pa,
             max_difference_Pa, subdivisions=1):
    """Propagate in +z, omitting common phase. Cell stresses vary linearly at most."""
    material, = case["materials"]
    if set(material)-{"nu","E_Pa","rho_kg_m3","alpha_per_K"} or "nu" not in material:
        raise ValueError("stress optics requires constant isotropic elasticity and expansion")
    xy = np.asarray(xy_m, float)
    if (not isinstance(source,str) or not source.strip() or xy.ndim != 2 or xy.shape[1] != 2
            or not len(xy) or not np.isfinite(xy).all() or not 0 < wavelength_m < np.inf
            or not 0 < max_difference_Pa < np.inf or type(subdivisions) is not int
            or subdivisions < 1 or not np.isfinite(coefficient_per_Pa)):
        raise ValueError("check stress optic source, probes, wavelength, stress law and subdivisions")
    scale = np.pi*coefficient_per_Pa/wavelength_m
    mu = material["E_Pa"]/(2*(1+material["nu"]))
    x = np.array(case["nodes_m"])
    cells = np.array(case["tetrahedra"])
    vertices = x[cells]
    inverse = np.linalg.inv((vertices[:,1:]-vertices[:,:1]).transpose(0,2,1))
    grad = np.concatenate((-inverse.sum(axis=1,keepdims=True),inverse),axis=1)
    d = np.array(motion["displacement_m"])
    mids = {tuple(sorted(edge)): u for edge,u in zip(motion.get("mid_edges",()),
                                                     motion.get("mid_displacement_m",()))}
    results = []
    for point in xy:
        z0, z1 = [_height(x[surfaces[side]["triangles"]],point) for side in ("back","front")]
        segments = _ray(vertices,inverse,cells,point,z0,z1-z0,True)
        jones = np.eye(2)
        rows = []
        for ids, a, b, fraction, i in segments:
            length = fraction*(z1-z0)
            local = d[ids]
            if mids:
                local = np.vstack((local, [mids[tuple(sorted(e))] for e in combinations(ids,2)]))
                strain = _quadratic_B(grad[i],np.stack([a,b])) @ local.ravel()
            else:
                strain = np.tile(_strain_matrix(grad[i]) @ local.ravel(),(2,1))
            # Isotropic thermal strain and the hydrostatic term cancel in this difference.
            stress = 2*mu*np.stack([strain[:,0]-strain[:,1],strain[:,3]], axis=1)
            if np.linalg.norm(stress,axis=1).max() > max_difference_Pa:
                raise ValueError("ray exceeds max_difference_Pa of stress optic law")
            for k in range(subdivisions):
                v = stress[0]+(stress[1]-stress[0])*((k+.5)/subdivisions)
                jones = _retarder(*v,scale*length/subdivisions) @ jones
            rows.append(dict(cell=int(i),length_m=float(length),difference_and_twice_xy_Pa=stress.tolist()))
        results.append(dict(xy_m=point.tolist(),z_m=[z0,z1],segments=rows,
                            real=jones.real.tolist(),imag=jones.imag.tolist(),
                            crossed_fraction=float(abs(jones[1,0])**2)))
    return dict(source=source, wavelength_m=wavelength_m, coefficient_per_Pa=coefficient_per_Pa,
                max_difference_Pa=max_difference_Pa, subdivisions=subdivisions, probes=results)
