"""Within-run changes of both filter poles and the relative input gain."""
from bisect import bisect_right
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linprog

from benchmarks.fin_drift import network
from os_physics import solve
from os_physics.fin_switch import window_response


def integrate(f, windows, cuts, settings, amplitude):
    """Scalar real filter and accumulator, starting 50 time constants early."""
    start = min(windows[0][0],cuts[0])-50*settings[0][1]
    events = sorted(set(cuts + [t for window in windows for t in window]))
    integral = {}
    value,total = 0.,0.
    for end in events:
        gain,tau = settings[bisect_right(cuts,start)]

        def rhs(t,state):
            source = (amplitude*np.exp(2j*np.pi*f*t)).real
            return [(gain*source-state[0])/tau,state[0]]

        sol = solve_ivp(rhs,(start,end),[value,0.],method="DOP853",rtol=1e-12,atol=1e-14)
        if not sol.success:
            raise ArithmeticError(sol.message)
        value,area = sol.y[:,-1]
        total += area
        integral[end] = total
        start = end
    return np.array([(integral[b]-integral[a])/(b-a) for a,b in windows])


def reset(f, windows, cuts, settings):
    """Counterfactual instantaneous periodic state in each segment."""
    values = []
    for a,b in windows:
        knots = [a]+[t for t in cuts if a<t<b]+[b]
        values.append(sum((r-l)/(b-a)*window_response(
            f,[(l,r)],[],[settings[bisect_right(cuts,l)]])[0]
                          for l,r in zip(knots,knots[1:])))
    return values


def fit(response, target, span):
    # Column scaling keeps residuals in microkelvin and drive near unity.
    z = .0005*1e6*response
    design = np.column_stack([z.real,-z.imag,span,1-span])
    y = target*1e6
    rows = np.vstack([design,-design])
    opt = linprog([0,0,0,0,1],np.column_stack([rows,-np.ones(len(rows))]),
                  np.r_[y,-y],bounds=[(None,None)]*4+[(0,None)])
    if not opt.success:
        raise ArithmeticError(opt.message)
    return dict(fixed_max_uK=float(max(abs(y-z.real))),
                fitted_max_uK=float(max(abs(y-design@opt.x[:4]))),
                drive_mW=(.5*opt.x[:2]).tolist(),offsets_uK=opt.x[2:4].tolist())


def compare():
    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    rod = model["loaded_cover"]["rod"]
    frequencies = [run["frequency_Hz"] for run in model["runs"]]
    thermal = solve(dict(rod,kind="fin_impedance",frequency_Hz=frequencies))
    reports = []
    for i,run in enumerate(model["runs"]):
        f = frequencies[i]
        cuts = [sum(run["span"][k][:2])/2 for k in (0,2)]
        progress = [.5,1.][i]
        drift = [0.,.75*progress,-.75*progress]
        cells = network(rod,f,4800,800)
        target,mask,window_log = [],[],[]
        models = {k:[] for k in ("continuous","reset","constant","network")}
        for key,j in (("span",1),("bead",0)):
            port = complex(thermal["real_K_W"][i][2+j][0],thermal["imag_K_W"][i][2+j][0])
            rate,delay = (1.,0.) if j else (1.00002,.12)
            windows = [(a*rate-delay,b*rate-delay) for a,b,*_ in run[key]]
            settings = [(1.02+.04*d,1.2+.6*d) if j else (1.,.3-.2*d) for d in drift]
            target.extend(integrate(f,windows,cuts,settings,.0005*port))
            response = np.array(window_response(f,windows,cuts,settings))
            models["continuous"].extend(port*response)
            models["network"].extend(cells[j]*response)
            models["reset"].extend(port*np.array(reset(f,windows,cuts,settings)))
            models["constant"].extend(port*np.array(window_response(f,windows,[],settings[:1])))
            mask.extend([j]*len(windows))
            window_log.extend(windows)
        fits = {k:fit(np.array(v),np.array(target),np.array(mask)) for k,v in models.items()}
        reports.append(dict(frequency_Hz=f,switches_s=cuts,span_then_bead_s=window_log,
                            target_ac_K=list(target),fits=fits))
    return reports


if __name__ == "__main__":
    print(json.dumps(compare(),indent=2,allow_nan=False))
