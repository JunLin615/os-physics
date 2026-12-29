"""Calibrated inlet, outlet and heat capacity rate records on independent clocks."""
import numpy as np

from .sensor_log import _samples


def _channel(name, spec):
    data = dict(spec)
    unit = "W_K" if name=="rate" else "K"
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
          probe_calibration=None):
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
    values = {}
    coverage = {}
    for name,spec in channels.items():
        t,z = _channel(name,spec)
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
    energy = np.diff(knots)*((2*g[:-1]+g[1:])*rise[:-1]+(g[:-1]+2*g[1:])*rise[1:])/6
    index = np.searchsorted(knots,edges)
    measured = np.add.reduceat(energy,index[:-1])
    lags = tuple(channels[name].get("response_s",0) for name in ("inlet","outlet"))
    probe = {}
    if any(lags):
        # For T = sensor + tau*d(sensor)/dt integrate the derivative term
        # against rate exactly, allowing a distinct slope on each segment.
        for y, tau in zip((a,b),lags):
            if np.any(np.minimum(y[:-1],y[1:])+tau*np.diff(y)/np.diff(knots) <= 0):
                raise ValueError("response_s implies nonpositive fluid temperature")
        increment = lags[1]*np.diff(b)-lags[0]*np.diff(a)
        correction = np.add.reduceat(.5*(g[:-1]+g[1:])*increment,index[:-1])
        probe = dict(uncorrected_J=measured.tolist(), correction_J=correction.tolist(),
                     inlet_response_s=lags[0],outlet_response_s=lags[1])
        measured = measured+correction
    report = dict(coverage=coverage,times_s=edges.tolist(),coolant_J=measured.tolist(),
                  mean_W=(measured/np.diff(edges)).tolist(),total_J=float(measured.sum()))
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
    if model is not None:
        if (model.get("kind")!="thermal" or not np.array_equal(model.get("times_s"),edges)
                or type(stream_index) is not int or not 0 <= stream_index < len(model.get("coolant_streams",[]))):
            raise ValueError("select a coolant stream from a thermal model on identical time boundaries")
        rows = run(model)["intervals"]
        predicted = np.array([sum(row["coolant_J"][stream_index]) for row in rows])
        report.update(stream_index=stream_index, predicted_J=predicted.tolist(),
                      predicted_minus_log_J=(predicted-measured).tolist())
    return report
