"""Calibrated inlet, outlet and heat capacity rate records on independent clocks."""
import numpy as np

from .sensor_log import _samples


def _channel(name, spec, variable_cp):
    data = dict(spec)
    unit = ("kg_s" if variable_cp else "W_K") if name=="rate" else "K"
    if unit+"_per_unit" not in data:
        raise ValueError(f"provide {unit}_per_unit for {name}")
    scale = data.pop(unit+"_per_unit")
    if name != "rate":
        lag = data.pop("response_s",0)
        if type(lag) not in (float,int) or not np.isfinite(lag) or lag < 0:
            raise ValueError("response_s requires a nonnegative first-order time constant")
    data.setdefault("max_gap_s",None)
    _,t,z = _samples(**data,scale=scale)
    if np.any(z < 0) or (name!="rate" and np.any(z==0)):
        raise ValueError(f"check calibrated {name} units and zero")
    return t,z


def solve(*, inlet, outlet, rate, times_s, model=None, stream_index=0, uncertainty=None,
          probe_calibration=None, clock_study=None, fluid=None):
    """Integrate capacity rate times signed outlet minus inlet temperature."""
    from . import solve as run

    edges = np.asarray(times_s,float)
    if (edges.ndim != 1 or len(edges)<2 or not np.isfinite(edges).all()
            or np.any(np.diff(edges)<=0)):
        raise ValueError("provide increasing interval boundaries in seconds")
    channels = dict(inlet=inlet,outlet=outlet,rate=rate)
    fits = {}
    if probe_calibration is not None:
        from ._probe_fit import fit
        if not probe_calibration or not set(probe_calibration) <= {"inlet","outlet"}:
            raise ValueError("select inlet or outlet for probe_calibration")
        for key,study in probe_calibration.items():
            if "response_s" in channels[key]:
                raise ValueError("choose probe_calibration or response_s for each channel")
            fits[key] = fit(**study)
            channels[key] = dict(channels[key],response_s=fits[key]["response_s"])
    table = None
    if fluid is not None:
        from ._fluid import Fluid
        if fits or uncertainty is not None:
            raise ValueError("tabulated fluid does not support fitted probes or field covariance")
        table = Fluid(**fluid)
    report = _integrate(edges,channels,fits,uncertainty,table)
    if clock_study is not None:
        report["clock_study"] = _clocks(edges,channels,fits,uncertainty,table,**clock_study)
    if model is not None:
        if (model.get("kind")!="thermal" or not np.array_equal(model.get("times_s"),edges)
                or type(stream_index) is not int or not 0 <= stream_index < len(model.get("coolant_streams",[]))):
            raise ValueError("select a coolant stream from a thermal model on identical time boundaries")
        rows = run(model)["intervals"]
        predicted = np.array([sum(row["coolant_J"][stream_index]) for row in rows])
        report.update(stream_index=stream_index, predicted_J=predicted.tolist(),
                      predicted_minus_log_J=(predicted-report["coolant_J"]).tolist())
    return report


def _integrate(edges, channels, fits, uncertainty, table, clocks=None):
    values = {}
    coverage = {}
    for name,spec in channels.items():
        t,z = _channel(name,spec,table is not None)
        if clocks is not None:
            t = _adjust(t,**clocks.get(name,{}))
        if name in fits:
            z = z-fits[name]["bias_K"]
            if np.any(z<=0):
                raise ValueError("nonpositive temperature after probe calibration")
        if edges[0]<t[0] or edges[-1]>t[-1]:
            raise ValueError(f"extend {name} coverage over all intervals")
        first = np.searchsorted(t,edges[0],side="right")-1
        last = np.searchsorted(t,edges[-1])
        gap = np.diff(t[first:last+1]).max()
        if spec.get("max_gap_s") is not None and gap > spec["max_gap_s"]:
            raise ValueError(f"{name} exceeds max_gap_s")
        values[name] = (t,z)
        coverage[name] = dict(source=spec["source"],span_s=[float(t[0]),float(t[-1])],
                              samples=len(t),largest_gap_s=float(gap))
    # Exact integral of two linear factors on the union of knots.
    knots = np.unique(np.concatenate([edges]+[t[(t>edges[0])&(t<edges[-1])] for t,_ in values.values()]))
    a,b,g = [np.interp(knots,t,z) for t,z in values.values()]
    rise = b-a
    index = np.searchsorted(knots,edges)
    lags = tuple(channels[name].get("response_s",0) for name in ("inlet","outlet"))
    def integral(response):
        if table is not None:
            energy = table.energy(knots,a,b,g,response)
        else:
            energy = np.diff(knots)*((2*g[:-1]+g[1:])*rise[:-1]+(g[:-1]+2*g[1:])*rise[1:])/6
            # T = sensor + tau*d(sensor)/dt on each segment.
            if any(response):
                for y,tau in zip((a,b),response):
                    if np.any(np.minimum(y[:-1],y[1:])+tau*np.diff(y)/np.diff(knots) <= 0):
                        raise ValueError("response_s implies nonpositive fluid temperature")
                increment = response[1]*np.diff(b)-response[0]*np.diff(a)
                energy += .5*(g[:-1]+g[1:])*increment
        return np.add.reduceat(energy,index[:-1])

    measured = integral(lags)
    probe = {}
    if any(lags):
        raw = integral((0.,0.))
        probe = dict(uncorrected_J=raw.tolist(),correction_J=(measured-raw).tolist(),
                     inlet_response_s=lags[0],outlet_response_s=lags[1])
    report = dict(coverage=coverage,times_s=edges.tolist(),coolant_J=measured.tolist(),
                  mean_W=(measured/np.diff(edges)).tolist(),total_J=float(measured.sum()))
    if table is not None:
        report["fluid"] = table.summary
    if probe:
        report["probe"] = probe
    if uncertainty is not None:
        from ._calorimeter_covariance import propagate
        report["uncertainty"] = propagate(knots,index,values,g,rise,lags,**uncertainty)
    if fits:
        # Conditional on the nominal logs. Independent step calibrations.
        cov = np.zeros((len(measured),len(measured)))
        mean_rate = .5*(g[:-1]+g[1:])
        for name,calibration in fits.items():
            direction, y = (1,b) if name=="outlet" else (-1,a)
            sensitivity = direction*np.column_stack((
                -np.add.reduceat(mean_rate*np.diff(knots),index[:-1]),
                np.add.reduceat(mean_rate*np.diff(y),index[:-1])))
            cov += sensitivity@calibration["covariance"]@sensitivity.T
        report["calibration"] = dict(fits=fits,covariance_J2=cov.tolist(),
                                     total_std_J=float(np.sqrt(max(0,cov.sum()))))
        if uncertainty is not None:
            from ._calorimeter_covariance import joint
            field_cov = np.asarray(report["uncertainty"]["covariance_J2"])
            report["joint_uncertainty"] = joint(knots,index,values,g,fits,field_cov,cov,uncertainty)
    return report


def _adjust(t, *, offset_s=0., drift_ppm=0., pivot_s=0.):
    if (any(type(x) not in (float,int) or not np.isfinite(x)
            for x in (offset_s,drift_ppm,pivot_s)) or drift_ppm<=-1e6):
        raise ValueError("invalid clock adjustment")
    adjusted = t+offset_s+(t-pivot_s)*(drift_ppm*1e-6)
    if not np.isfinite(adjusted).all() or np.any(np.diff(adjusted)<=0):
        raise ValueError("adjusted times must remain finite and increasing")
    return adjusted


def _clocks(edges, channels, fits, uncertainty, table, *, source, samples):
    from ._calorimeter_covariance import _summary
    if not isinstance(source,str) or not source.strip() or not isinstance(samples,list) or not samples:
        raise ValueError("provide a clock study source and samples")
    weights = []
    for sample in samples:
        if (not isinstance(sample,dict) or set(sample) != {"probability","clocks"}
                or not isinstance(sample["clocks"],dict) or not sample["clocks"].keys() <= channels.keys()
                or type(sample["probability"]) not in (float,int) or not 0<sample["probability"]<=1):
            raise ValueError("provide positive probability and valid clocks per sample")
        weights.append(sample["probability"])
    p = np.array(weights,float)
    if abs(p.sum()-1)>1e-12:
        raise ValueError("clock probabilities must sum to one")
    p /= p.sum()
    within = np.zeros((len(edges)-1,len(edges)-1))
    rows = []
    for i,sample in enumerate(samples):
        try:
            data = _integrate(edges,channels,fits,uncertainty,table,sample["clocks"])
        except (ValueError,TypeError) as exc:
            raise ValueError(f"clock sample {i}: {exc}") from exc
        for field in ("joint_uncertainty","uncertainty","calibration"):
            if field in data:
                within += p[i]*np.array(data[field]["covariance_J2"])
                break
        rows.append(dict(**sample,coverage=data["coverage"],coolant_J=data["coolant_J"]))
    outcomes = np.asarray([r["coolant_J"] for r in rows])
    mean = p@outcomes
    centered = outcomes-mean
    between = (centered.T*p)@centered
    return dict(source=source,samples=rows,mean_J=mean.tolist(),total_mean_J=float(mean.sum()),
                within_covariance_J2=within.tolist(),clock_covariance_J2=between.tolist(),
                **_summary(within+between))
