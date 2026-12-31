"""Mechanical energy at a material edit, before the next bonded solve."""
import numpy as np

from . import cad_reshape, solid
from ._partition_relax import KEYS
from ._remap import _cells
from .field_store import _box_index
from .overlap import _array


def audit(key,old,new,previous,added,output,row,datum,*,material,relaxation_laws=None,
          base_velocity_m_s=None,rotations=None,previous_rotations=None,rotation_dt_s=None):
    body,name = key
    m = material[name]
    rho = m["rho_kg_m3"]
    if not 0<rho<np.inf:
        raise ValueError("positive density required for energy audit")
    velocity = _array((base_velocity_m_s or {}).get(body,[0.]*3),(3,),"base velocity")
    from ._partition_spin import matrix
    R = matrix(rotations or {},body)
    if previous_rotations is not None or rotation_dt_s is not None:
        if (previous_rotations is None or rotations is None or rotation_dt_s is None
                or not 0<rotation_dt_s<np.inf):
            raise ValueError("supply rotation history and interval")
        old_R = matrix(previous_rotations,body)
    else:
        old_R = R
    gradient = (R-old_R)/(rotation_dt_s or 1.)
    law = (relaxation_laws or {}).get(name)
    beta = 0.
    if law is not None:
        beta = law["fraction"]
        if not 0<beta<=1 or not 0<law["tau_s"]<np.inf or "E_Pa" not in m:
            raise ValueError("use isotropic Maxwell law")
    constitutive = solid._constitutive(m.get("E_Pa"),m.get("nu"),m.get("elasticity"))
    expansion = m.get("alpha_per_K",0.)*np.array([1,1,1,0,0,0])

    def density(state,index,strain,temp):
        memory = state["memory"]
        def read(value):
            return value if index is None else value[index]
        e = strain-(temp-datum)*expansion-read(memory["eigenstrain"])
        branch = e
        if beta:
            branch = e-np.array([read(memory["internal"][k]) for k in KEYS])
        return .5*np.array([(1-beta)*(e @ constitutive @ e),beta*(branch @ constitutive @ branch)])

    def integrate(mesh,state):
        cells,points,size = _cells(mesh)
        v = (np.asarray(state["memory"]["velocity_m_s"])[cells] @ old_R.T+velocity
             +(points+np.asarray(state["displacement_m"])[cells]) @ gradient.T)
        t = np.asarray(state["temperature_K"])[cells].mean(axis=1)
        u = np.asarray(state["displacement_m"])[cells]
        tail = np.linalg.inv(points[:,1:]-points[:,:1]).transpose(0,2,1)
        B = solid._strain_matrix(np.concatenate([-tail.sum(axis=1,keepdims=True),tail],axis=1))
        stored = np.array([density(state,i,B[i] @ x.ravel(),t[i]) for i,x in enumerate(u)])
        kinetic = .5*rho*np.sum(v*((1+np.eye(4)) @ v),axis=(1,2))/20
        return np.r_[size @ kinetic,size @ stored],points,v,stored

    before,retained,fill,after = np.zeros((4,3))
    if key in old:
        before,left,v,stored = integrate(old[key],previous[key])
    if key in new:
        after,right,_,_ = integrate(new[key],output[body][name])
        seed = added[key]
        v0 = np.asarray(seed["memory"]["velocity_m_s"]) @ old_R.T+velocity
        seed_v = v0+(right+np.asarray(seed["displacement_m"])) @ gradient.T
        fill = row["added_m3"]*np.r_[.5*rho*(v0 @ v0),
                density(seed,None,np.zeros(6),seed["temperature_K"])]
        if gradient.any():
            size = _cells(new[key])[2]
            fill[0] = .5*rho*(size @ (np.sum(seed_v*((1+np.eye(4)) @ seed_v),axis=(1,2))/20))
    if "parent_cells" in row:
        # Pure nested cut. All retained fields are restricted without a
        # projection. Use the old cell mean thermal strain for retained
        # potential, keeping the change of thermal quadrature explicit.
        retained[0] = after[0]
        retained[1:] = _cells(new[key])[2] @ stored[row["parent_cells"]]
        fill[:] = 0.
    elif key in old and key in new and not row.get("replaced"):
        candidates = _box_index(left.min(axis=1),left.max(axis=1))
        skip = set(new[key].get("replace_local",[]))
        for j,tet in enumerate(right):
            if j in skip:
                continue
            for i in candidates(tet.min(axis=0),tet.max(axis=0)):
                W = cad_reshape._weights(left[i],tet)
                if W is None:
                    continue
                # Evaluate the donor affine velocity in the receiver basis.
                tail = np.linalg.solve((left[i,1:]-left[i,0]).T,(tet-left[i,0]).T).T
                extension = v[i,0]+tail @ (v[i,1:]-v[i,0])
                retained[0] += .5*rho*np.sum(extension*(W @ v[i]))
                retained[1:] += W.sum()*stored[i]
                if gradient.any():
                    seed_left = v0+(left[i]+np.asarray(seed["displacement_m"])) @ gradient.T
                    fill[0] -= .5*rho*np.sum(seed_v[j]*(W @ seed_left))
    if not np.isfinite([before,retained,fill,after]).all():
        raise ValueError("nonfinite mechanical energy")
    return dict(chip_enthalpy_J=row["removed_J"],base_velocity_m_s=velocity.tolist(),
        **{k:dict(before_J=float(a),removed_J=float(a-b),retained_J=float(b),
                  added_J=float(c),after_J=float(d),projection_loss_J=float(b+c-d))
           for k,a,b,c,d in zip(("kinetic","equilibrium","maxwell"),before,retained,fill,after)})
