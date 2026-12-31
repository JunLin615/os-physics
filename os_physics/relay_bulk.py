"""Finite-aperture propagation across an impedance-matched parallel sheet."""

import numpy as np

from . import relay_blocks


def index(law, mesh, means, reference_K):
    """Uniform effective index using the volume mean of structural cell means."""
    if (not isinstance(law,dict) or set(law)!={"index","reference_K","dn_dK"} or
            any(isinstance(x,bool) or not isinstance(x,(float,int)) or not np.isfinite(x)
                for x in law.values()) or min(law["reference_K"],law["index"])<=0):
        raise ValueError("give positive index, reference_K and finite dn_dK")
    xyz = np.asarray(mesh["nodes_m"])[mesh["tetrahedra"]]
    weights = abs(np.linalg.det(xyz[:,1:]-xyz[:,:1]))
    temperature = reference_K+float(np.average(means,weights=weights))
    n = law["index"]+law["dn_dK"]*(temperature-law["reference_K"])
    if not 0<n<np.inf:
        raise ValueError("nonpositive or invalid hot refractive index")
    return dict(mean_K=temperature,index=n)


def rear(grid, depth):
    """Positive z in the unfolded optical chart follows the forward beam."""
    frame = grid["frame"]
    shift = np.cross(frame["u"],frame["v"])*(depth*1e9)
    return dict(grid,frame=dict(frame,origin_nm=(frame["origin_nm"]+shift).tolist()))


def transmit(root, row, front, back, disk):
    """Re-emit the received tangential E on the exit skin in either direction."""
    bulk = row["matched_bulk"]
    bulk["rear_frame"] = back["frame"]
    for direction,src,dst,reverse in (("forward",front,back,False),("reverse",back,front,True)):
        plane = row[direction]
        # For matched flux-normalized ports use vacuum impedance throughout
        # and scale only the wavenumber. Outside the slab restore vacuum lambda.
        drive = dict(plane=dict(plane,wavelength_nm=plane["wavelength_nm"]/bulk["index"]),
                     frame=src["frame"])
        field,(watts,) = relay_blocks.propagate(root,drives=[drive],target=dst,reverse=reverse,**disk)
        rows = disk["block_rows"]
        parts = (field[i:i+rows,:,:2] for i in range(0,len(field),rows))
        key = relay_blocks.store(root,dst["shape"],parts)
        row[direction] = dict(plane,rows_key=key)
        name = direction+"_W"
        bulk[direction+"_input_W"] = row[name]
        bulk[direction+"_difference_W"] = row[name]-watts
        row[name] = watts
