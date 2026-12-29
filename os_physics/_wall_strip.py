"""Recover wall thermal resultants from two half-wall gradients."""
import numpy as np

from . import solve


def strip(temperature, links, length, width, depth, k, *, E_Pa, rho_kg_m3,
          alpha_per_K, reference_K, anchors, source, pressure_difference_Pa=0.):
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe strip properties and support assumptions")
    if not np.isfinite(reference_K) or reference_K <= 0:
        raise ValueError("positive stress-free reference_K required")
    n = len(links)//2
    layers = np.asarray(temperature).reshape(-1,n)
    count = len(layers)
    # Positive y points toward the hot side. Both thermal links carry
    # positive heat toward decreasing y.
    slope = np.asarray(links[:2*n]).reshape(2,n)/(k*length*width/n)
    hot, cold = slope
    # Reconstruct linear segments through centres and half-cell faces.
    y = depth*np.r_[-.5, (np.arange(count)+.5)/count-.5, .5]
    values = np.vstack((layers[0]-depth*cold/(2*count), layers, layers[-1]+depth*hot/(2*count)))
    # Integrate temperature and its first moment exactly on each segment.
    dy = np.diff(y)[:,None]
    relative = values-layers[0]
    centroid = layers[0]+np.sum(dy*(relative[:-1]+relative[1:]),axis=0)/(2*depth)
    gradient = 2*np.sum(dy*((2*y[:-1]+y[1:])[:,None]*relative[:-1]
                          +(y[:-1]+2*y[1:])[:,None]*relative[1:]), axis=0)/depth**3
    nodes = [[length*i/n,0.] for i in range(n+1)]
    elements = [dict(nodes=[i,i+1], E_Pa=E_Pa, rho_kg_m3=rho_kg_m3,
                     alpha_per_K=alpha_per_K, area_m2=width*depth, I_m4=width*depth**3/12,
                     fibre_y_m=[-depth/2,depth/2], delta_K=float(centroid[i]-reference_K),
                     gradient_K_m=float(gradient[i])) for i in range(n)]
    model = dict(kind="frame", nodes_m=nodes, elements=elements, anchors=anchors,
                 metadata=dict(source=source, frame="+x hot flow, +y toward hot face"))
    if not np.isscalar(pressure_difference_Pa) or not np.isfinite(pressure_difference_Pa):
        raise ValueError("finite hot minus cold pressure_difference_Pa required")
    if pressure_difference_Pa:
        if not np.isfinite(rho_kg_m3) or rho_kg_m3 <= 0:
            raise ValueError("positive strip density required")
        # Equivalent force per unit mass produces the same uniform transverse
        # line load and permits the frame to recover exact quadratic moments.
        model["gravity_m_s2"] = [0., -pressure_difference_Pa/(rho_kg_m3*depth)]
        model["metadata"].update(pressure_difference_Pa=pressure_difference_Pa,
                                 transverse_load_N_m=-pressure_difference_Pa*width)
    result = solve(model)
    # Restore the self-equilibrated stress at every slope break.
    corrected = []
    weights = np.column_stack((.5-y/depth,.5+y/depth))
    residual = E_Pa*alpha_per_K*(centroid+y[:,None]*gradient-values)
    for i,section in enumerate(result["sections"]):
        stress = np.array(section["normal_Pa"]) @ weights.T+residual[:,i]
        corrected.append(dict(x_m=section["x_m"], y_m=y.tolist(), normal_Pa=stress.tolist()))
    return dict(model=model, solution=result, mean_K=centroid.tolist(),
                gradient_K_m=gradient.tolist(), corrected_sections=corrected,
                cold_face_K=values[0].tolist(), hot_face_K=values[-1].tolist())


def tip_reference(ref, strip_data, length, width, depth, k, spec):
    """Continuum flexibility check for a clamped root with tip restraints."""
    result = strip_data["solution"]
    last = len(result["displacement_m_rad"])-1
    root, tip = set(), set()
    spring = np.zeros(3)
    load = np.zeros(3)
    for name, anchor in spec["anchors"].items():
        node = result["anchors"][name]["node"]
        if node == 0:
            root.update(anchor.get("fixed_axes", []))
        elif node == last:
            tip.update(anchor.get("fixed_axes", []))
            spring += anchor.get("spring", [0.]*3)
            load += anchor.get("load_N_Nm", [0.]*3)
        else:
            return dict(status="unsupported_interior_anchor")
    if len(root) != 3:
        return dict(status="unsupported_root")
    alpha = spec["alpha_per_K"]
    extension = (ref["wall_average_K"]-spec["reference_K"])*length*alpha
    angle = -alpha*ref["exchanged_W"]/(width*k)
    vertical = -alpha*length*ref["tip_weighted_power_W"]/(width*k)
    free = np.array([extension, vertical, angle])
    axial = spec["E_Pa"]*width*depth
    bending = axial*depth**2/12
    line = -width*spec.get("pressure_difference_Pa",0.)
    free += [0., line*length**4/(8*bending), line*length**3/(6*bending)]
    compliance = np.array([[length/axial, 0., 0.],
                           [0., length**3/(3*bending), length**2/(2*bending)],
                           [0., length**2/(2*bending), length/bending]])
    # Solve for tip forces. Restrained DOFs require zero motion, while
    # released ones require the applied load minus spring action.
    fixed = sorted(tip)
    matrix = np.eye(3)+spring[:,None]*compliance
    rhs = load-spring*free
    matrix[fixed] = compliance[fixed]
    rhs[fixed] = -free[fixed]
    force = np.linalg.solve(matrix,rhs)
    displacement = free+compliance@force
    reaction = force-load+spring*displacement
    return dict(status="supported", free_m_rad=free.tolist(),
                displacement_m_rad=displacement.tolist(), spring_N_Nm=(-spring*displacement).tolist(),
                reaction_N_Nm=reaction.tolist(),
                error_m_rad=(result["displacement_m_rad"][-1]-displacement).tolist(),
                reaction_error_N_Nm=(result["reaction_N_Nm"][-1]-reaction).tolist())
