"""Check loaded drift inference with separate rod, wire and readout quadratures."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import roots_laguerre, roots_legendre

from os_physics import solve


def network(rod, frequency, n, m):
    """Cell-centred finite volumes for the two-bead fin_channels fixture."""
    if type(n) is not int or type(m) is not int or n<=0 or n%150 or m<=0:
        raise ValueError("use a positive multiple of 150 rod cells and positive lead count")
    s = 2j*np.pi*frequency
    dx = rod["length_m"]/n
    near,far = rod["probes"]
    wire = near["lead_W_K"]*m
    # Natural boundaries on the rod, unit left flux. The wire sees fixed
    # ambient at its far end. Both wire ends are half a cell from a centre.
    diag = np.concatenate([
        np.full(n,dx*(rod["side_W_m_K"]+s*rod["capacity_J_m_K"])),
        [s*near["capacity_J_K"],s*far["capacity_J_K"]],
        np.full(m,s*near["lead_capacity_J_K"]/m)])
    diag[-1] += 2*wire
    edges = np.arange(n-1)
    wires = n+2+np.arange(m-1)
    links = [(edges,edges+1,rod["axial_W_m_K"]/dx),
             (wires,wires+1,wire),(np.array([n]),np.array([n+2]),2*wire)]
    for j,probe in enumerate((near,far)):
        a,b = np.rint(np.array(probe["span_m"])/dx).astype(int)
        ids = np.arange(a,b)
        links.append((ids,np.full(len(ids),n+j),probe["contact_W_K"]/len(ids)))
    nodes = np.arange(len(diag))
    rows,cols,values = [nodes],[nodes],[diag]
    for i,j,g in links:
        w = np.full(len(i),g)
        rows.extend([i,j,i,j])
        cols.extend([i,j,j,i])
        values.extend([w,w,-w,-w])
    matrix = coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))))
    power = np.zeros(len(diag))
    power[0] = 1.
    return spsolve(matrix.tocsc(),power)[n:n+2]


def readings(model, ports, amounts, order, dc=293.15):
    """Convolve past temperatures with the exponential kernel before averaging."""
    x,w = roots_laguerre(order)
    y,v = roots_legendre(order)
    runs = deepcopy(model["runs"])
    for run,(near,far),u,d in zip(runs,ports,[.5,1.],amounts):
        s = 2j*np.pi*run["frequency_Hz"]
        for key,z,tau,rate,delay in (("span",far*(1.02+.04*u*d),1.2+.6*u*d,1.,0.),
                                     ("bead",near,.3-.2*u*d,1.00002,.12)):
            for row in run[key]:
                a,b = row[:2]
                times = rate*((a+b)/2+y*(b-a)/2)-delay
                history = .0005*(z*np.exp(s*(times[:,None]-tau*x))).real
                row[2] = float(dc+v@(history@w)/2)
    return runs


def difference(first, second):
    return max(abs(p[2]-q[2]) for a,b in zip(first,second) for k in ("bead","span")
               for p,q in zip(a[k],b[k]))


def compare(n, m, amounts=(.75,.75)):
    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    cover = model["loaded_cover"]
    rod = cover["rod"]
    frequencies = [r["frequency_Hz"] for r in model["runs"]]
    ports = [network(rod,f,n,m) for f in frequencies]
    runs = readings(model,ports,amounts,16)
    ac = readings(model,ports,amounts,16,dc=0.)
    coarse = readings(model,ports,amounts,8,dc=0.)
    continuum = solve(dict(rod,kind="fin_impedance",frequency_Hz=frequencies))
    ref = [[complex(x[j][0],y[j][0]) for j in (2,3)]
           for x,y in zip(continuum["real_K_W"],continuum["imag_K_W"])]
    reference = readings(model,ref,amounts,16)
    cover.update(delay_s=[.12]*2,rate_ppm=[20]*2,gain_ratio=[1.02]*2)

    def check(rows,progress,domain):
        drift = dict(progress=progress,changes=[.04,.6,-.2],amount=domain,resolution=.125)
        filters = dict(span_s=[1.2]*2,bead_s=[.3]*2,resolution_s=.05,drift=drift)
        data = dict(model,runs=rows,loaded_cover=dict(cover,filters=filters))
        cells = solve(data)["loaded_cover"]["cells"]
        return [dict(amount=c["filters"]["amount"],midpoint=c["midpoint"]) for c in cells]

    progress = [.5,1.]
    report = dict(rod_cells=n,lead_cells=m,amounts=amounts,
                  max_window_difference_K=difference(runs,reference),
                  ac_quadrature_change_K=difference(ac,coarse),
                  no_drift=check(runs,progress,[0,0]))
    if amounts[0]==amounts[1]:
        report["generating"] = check(runs,progress,list(amounts))
    else:
        report["separate"] = [check([row],[u],[d,d]) for row,u,d in zip(runs,progress,amounts)]
        report["joint"] = check(runs,progress,[-1.,1.])
    return report


if __name__=="__main__":
    rows = [compare(n,m) for n,m in [(150,25),(1200,25),(150,200),(1200,200),(4800,800)]]
    rows.append(compare(4800,800,(.75,-.75)))
    print(json.dumps(rows,indent=2,allow_nan=False))
