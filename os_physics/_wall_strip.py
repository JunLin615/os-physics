"""Recover wall thermal resultants from two half-wall gradients."""
import numpy as np

from . import solve


def strip(temperature, links, length, width, depth, k, *, E_Pa, rho_kg_m3,
          alpha_per_K, reference_K, anchors, source):
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe strip properties and support assumptions")
    if not np.isfinite(reference_K) or reference_K <= 0:
        raise ValueError("positive stress-free reference_K required")
    n = len(temperature)
    # Positive y points toward the hot side. Both thermal links carry
    # positive heat toward decreasing y.
    slope = np.asarray(links[:2*n]).reshape(2,n)/(k*length*width/n)
    hot, cold = slope
    mean_shift = depth*(hot-cold)/8
    gradient = .5*(hot+cold)
    centroid = np.asarray(temperature)+mean_shift
    nodes = [[length*i/n,0.] for i in range(n+1)]
    elements = [dict(nodes=[i,i+1], E_Pa=E_Pa, rho_kg_m3=rho_kg_m3,
                     alpha_per_K=alpha_per_K, area_m2=width*depth, I_m4=width*depth**3/12,
                     fibre_y_m=[-depth/2,depth/2], delta_K=float(centroid[i]-reference_K),
                     gradient_K_m=float(gradient[i])) for i in range(n)]
    model = dict(kind="frame", nodes_m=nodes, elements=elements, anchors=anchors,
                 metadata=dict(source=source, frame="+x hot flow, +y toward hot face"))
    result = solve(model)
    # The projection preserves axial force and bending moment. Restore
    # its self-equilibrated stress error at both faces and the slope break.
    corrected = []
    for section,offset in zip(result["sections"],mean_shift):
        face = np.array(section["normal_Pa"])
        values = np.column_stack((face[:,0],face.mean(axis=1),face[:,1]))
        values += E_Pa*alpha_per_K*offset*np.array([-1.,1.,-1.])
        corrected.append(dict(x_m=section["x_m"], normal_Pa=values.tolist()))
    return dict(model=model, solution=result, mean_K=centroid.tolist(),
                gradient_K_m=gradient.tolist(), corrected_sections=corrected,
                cold_face_K=(temperature-depth*cold/2).tolist(),
                hot_face_K=(temperature+depth*hot/2).tolist())
