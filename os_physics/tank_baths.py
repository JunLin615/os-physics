"""Joint stirred-tank calibration from repeated, metered bath experiments."""
import json
import sys

import numpy as np
from scipy.optimize import least_squares

from ._fluid import Fluid
from ._tank_wall import _history


_NAMES = ("inventory_kg","capacity_J_K","conductance_W_K","response_s","loss_W_K")


def solve(*,source,fluid,times_s,initial_K,inlet_K,rates_kg_s,sigma_K,training,holdout,
          bounds,bath_shifts_K,probabilities=None,rtol=1e-8,input_corrections=None):
    """Refit each joint input scenario, holding out the last run."""
    nominal = Fluid(**fluid)
    t = np.asarray(times_s,float)
    if t.ndim!=1 or len(t)<2 or not np.isfinite(t).all() or np.any(np.diff(t)<=0):
        raise ValueError("provide increasing finite times_s")
    if not isinstance(source,str) or not source.strip() or not 0<rtol<1:
        raise ValueError("specify source and fractional rank tolerance")
    if not isinstance(training,list) or not training:
        raise ValueError("provide training runs")
    inlet = np.asarray(inlet_K,float)
    rates = np.asarray(rates_kg_s,float)
    if (inlet.ndim!=1 or not inlet.size or rates.shape!=(inlet.size,len(t))
            or not np.isfinite(rates).all() or np.any(rates<0)):
        raise ValueError("provide nonnegative rates at each knot per inlet")
    streams = [(t,r) for r in rates]
    runs = training+[holdout]
    shifts = np.asarray(bath_shifts_K,float)
    if shifts.ndim!=2 or not len(shifts) or shifts.shape[1]!=len(runs):
        raise ValueError("provide bath corrections for every training run and holdout")
    if probabilities is not None:
        weights = np.asarray(probabilities,float)
        if (weights.shape!=(len(shifts),) or not np.all(weights>0)
                or not np.isclose(weights.sum(),1.,atol=1e-12,rtol=0)):
            raise ValueError("provide positive probabilities summing to one")
    baths = np.asarray([r["bath_K"] for r in runs],float)
    if baths.shape!=(len(runs),) or np.ndim(initial_K)!=0:
        raise ValueError("specify scalar bath and initial temperatures")
    corrected = baths+shifts
    if input_corrections is None:
        input_corrections = [{} for _ in corrected]
    if not isinstance(input_corrections,list) or len(input_corrections)!=len(corrected):
        raise ValueError("provide one input correction per bath scenario")

    def prepare(ambient,row):
        if not isinstance(row,dict) or set(row)-{"fluid","rate_factors","initial_shifts_K"}:
            raise ValueError("unknown input correction")
        table = Fluid(**row["fluid"]) if "fluid" in row else nominal
        gains = np.asarray(row.get("rate_factors",np.ones(inlet.size)),float)
        if gains.shape!=inlet.shape or not np.isfinite(gains).all() or np.any(gains<=0):
            raise ValueError("provide a positive finite rate factor per inlet")
        shifts0 = np.asarray(row.get("initial_shifts_K",np.zeros((len(runs),3))),float)
        if shifts0.shape!=(len(runs),3):
            raise ValueError("provide liquid, wall and probe initial shifts per run")
        starts = float(initial_K)+shifts0
        temps = np.r_[inlet,starts.ravel(),ambient]
        if not np.all((table.t[0]<=temps)&(temps<=table.t[-1])):
            raise ValueError("initial, inlet and corrected bath temperatures must lie in fluid table")
        return ambient,starts,table,gains

    inputs = [prepare(a,row) for a,row in zip(corrected,input_corrections)]
    measured = np.asarray([[r["wall_K"],r["probe_K"]] for r in runs],float)
    noise = np.asarray(sigma_K,float)
    if (measured.shape!=(len(runs),2,len(t)-1) or noise.shape!=(2,)
            or not np.isfinite(measured).all() or not np.isfinite(noise).all()
            or np.any(measured<=0) or np.any(noise<=0)):
        raise ValueError("provide positive wall and probe readings and standard deviations")
    measured = measured.transpose(0,2,1)
    if set(bounds)!=set(_NAMES):
        raise ValueError(f"bounds must cover {_NAMES}")
    limits = np.asarray([bounds[k] for k in _NAMES],float)
    if (limits.shape!=(5,2) or not np.isfinite(limits).all() or np.any(limits<=0)
            or np.any(limits[:,0]>=limits[:,1])):
        raise ValueError("require increasing positive bounds")
    lo,hi = np.log(limits.T)

    def fit(ambient,starts,table,gains):
        args = (t,streams,table.enthalpy(inlet),table)
        fixed = np.r_[gains,np.zeros(inlet.size)]
        cache = {}

        def evaluate(x):
            if not np.array_equal(x,cache.get("x")):
                residual,jac = [],[]
                for temp,start,row in zip(ambient[:-1],starts[:-1],measured[:-1]):
                    bath = dict(temperature_K=temp,conductance_W_K=np.exp(x[4]))
                    _,y,j,_ = _history(*args,start,fixed,x,bath=bath)
                    residual.append(((y-row)/noise).ravel())
                    jac.append((j/noise[None,:,None]).reshape(-1,5))
                cache.update(x=x.copy(),r=np.concatenate(residual),j=np.vstack(jac))
            return cache

        sol = least_squares(lambda x:evaluate(x)["r"],(lo+hi)/2,
                            jac=lambda x:evaluate(x)["j"],bounds=(lo,hi),max_nfev=50)
        _,s,vh = np.linalg.svd(sol.jac,full_matrices=False)
        rank = int(np.sum(s>rtol*max(1.,s[0])))
        active = {k:"lower" if a<0 else "upper" for k,a in zip(_NAMES,sol.active_mask) if a}
        params = dict(zip(_NAMES,np.exp(sol.x).tolist()))
        result = dict(bath_K=ambient.tolist(),initial_K=starts.tolist(),fluid=table.summary,
                      rate_factors=gains.tolist(),rank=rank,singular_values=s.tolist(),
                      chi_square=float(sol.fun@sol.fun),observations=int(sol.fun.size))
        if not sol.success or rank<5 or active:
            return dict(result,status="unresolved",candidate=params,active_bounds=active,
                        termination=sol.message)
        factor = vh.T/s
        audit = dict(samples=t)
        bath = dict(temperature_K=ambient[-1],conductance_W_K=params["loss_W_K"])
        fluid_K,y,_,_ = _history(*args,starts[-1],fixed,sol.x,audit=audit,bath=bath)
        # Sum across intervals before projecting through the common fit.
        gradients = np.array([audit[k].sum(axis=0) for k in ("gradient","bath_gradient")])
        heat_factor = gradients@factor
        totals = [float(audit[k].sum()) for k in ("exported_J","bath_loss_J")]
        rmse = np.sqrt(np.mean((y-measured[-1])**2,axis=0))
        return dict(result,status="fitted",parameters=params,log_covariance=(factor@factor.T).tolist(),
                    holdout=dict(total_J=totals,covariance_J2=(heat_factor@heat_factor.T).tolist(),
                                 wall_rmse_K=float(rmse[0]),probe_rmse_K=float(rmse[1]),
                                 fluid_K=fluid_K.tolist(),wall_K=y[:,0].tolist(),probe_K=y[:,1].tolist(),
                                 **{k:audit[k].tolist() for k in ("exported_J","bath_loss_J","imbalance_J")}))

    rows = [fit(*spec) for spec in inputs]
    report = dict(source=source,parameter_order=list(_NAMES),heat_order=["exported_J","bath_loss_J"],
                  scenarios=rows)
    if probabilities is not None:
        report["summary"] = _pool(rows,weights)
    return report


def _pool(rows,weights):
    failed = sum(w for w,row in zip(weights,rows) if row["status"]!="fitted")
    summary = dict(probabilities=weights.tolist(),unresolved_probability=float(failed))
    if failed:
        return dict(summary,status="unresolved")
    totals = np.array([row["holdout"]["total_J"] for row in rows])
    within = sum(w*np.array(row["holdout"]["covariance_J2"]) for w,row in zip(weights,rows))
    mean = weights@totals
    centered = totals-mean
    between = (centered.T*weights)@centered
    return dict(summary,status="pooled",mean_J=mean.tolist(),within_covariance_J2=within.tolist(),
                scenario_covariance_J2=between.tolist(),covariance_J2=(within+between).tolist())


if __name__=="__main__":
    try:
        print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
    except (ValueError,KeyError,TypeError) as exc:
        sys.exit(f"invalid bath study: {exc}")
