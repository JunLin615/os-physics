"""Calibrated inlet, outlet and heat capacity rate records on independent clocks."""
import numpy as np

from .sensor_log import _samples


def _channel(name, spec, variable_cp, clock=None):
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
    return (_adjust(t,**clock) if clock is not None else t),z


def solve(*, inlet=None, outlet, rate=None, times_s, model=None, stream_index=0, uncertainty=None,
          probe_calibration=None, clock_study=None, fluid=None,
          aggregate_model=False, fluid_study=None, feeds=None, mass_balance=None):
    """Integrate signed net enthalpy export from one or more supply logs."""
    edges = np.asarray(times_s,float)
    if (edges.ndim != 1 or len(edges)<2 or not np.isfinite(edges).all()
            or np.any(np.diff(edges)<=0)):
        raise ValueError("provide increasing interval boundaries in seconds")
    if feeds is None:
        if inlet is None or rate is None:
            raise ValueError("provide inlet and rate or feeds")
        channels = dict(inlet=inlet,outlet=outlet,rate=rate)
    else:
        if inlet is not None or rate is not None or fluid is None:
            raise ValueError("feeds replace inlet and rate and require fluid")
        if any(x is not None for x in (clock_study,uncertainty,probe_calibration)):
            raise ValueError("feeds require fixed probe parameters, use fluid_study for clocks")
        channels = dict(feeds=feeds,outlet=outlet)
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
    if feeds is None:
        report = _integrate(edges,channels,fits,uncertainty,table)
    else:
        report = _feeds(edges,feeds,outlet,table)
    if mass_balance is not None:
        from ._mass_balance import check
        if feeds is None:
            raise ValueError("mass_balance requires named feeds")
        report["mass_balance"] = check(edges,feeds,report,None,outlet,table,None,**mass_balance)
    if clock_study is not None:
        report["clock_study"] = _clocks(edges,channels,fits,uncertainty,table,**clock_study)
    _compare(report,model,stream_index,aggregate_model,feeds,edges)
    if fluid_study is not None:
        if table is None or clock_study is not None:
            raise ValueError("fluid_study requires nominal fluid, place clocks inside its samples")
        gain_fit = report.get("mass_balance",{}).get("fit",{})
        report["fluid_study"] = _tables(edges,channels,fluid,model,stream_index,
                                         aggregate_model,gain_fit,mass_balance,**fluid_study)
    return report


def _compare(report,model,stream_index,aggregate_model,feeds,edges):
    from . import solve as run
    if type(aggregate_model) is not bool or (aggregate_model and model is None):
        raise ValueError("aggregate_model requires a thermal model and a boolean")
    if model is not None:
        t = np.asarray(model.get("times_s"), float)
        if (model.get("kind")!="thermal" or t.ndim!=1 or len(t)<2
                or (not aggregate_model and not np.array_equal(t,edges))
                or type(stream_index) is not int or not 0 <= stream_index < len(model.get("coolant_streams",[]))):
            raise ValueError("select a coolant stream from a thermal model on identical time boundaries")
        cuts = np.searchsorted(t,edges)
        if (t[0]!=edges[0] or t[-1]!=edges[-1] or np.any(cuts>=len(t))
                or not np.array_equal(t[cuts],edges)):
            raise ValueError("model grid must span the same window and include each boundary")
        rows = run(model)["intervals"]
        predicted = np.add.reduceat([sum(row["coolant_J"][stream_index]) for row in rows],cuts[:-1])
        if feeds is not None:
            paths = model["coolant_streams"][stream_index].get("feeds",[])
            labels = [f["source"] for f in paths]
            if len(labels)!=len(feeds) or set(labels)!=set(feeds):
                raise ValueError("match feed names to unique model feed sources")
            gains = [next(m["feed_J"] for m in row["mixers"] if m["stream_index"]==stream_index)
                     for row in rows]
            deviations = []
            for path,branch in zip(paths,np.add.reduceat(gains,cuts[:-1],axis=0).T):
                part = report["feeds"][path["source"]]
                mass = np.add.reduceat(np.diff(t)*path["mass_rate_kg_s"],cuts[:-1])
                deviations.append(np.abs(branch-part["coolant_J"]))
                part.update(predicted_J=branch.tolist(),predicted_mass_kg=mass.tolist(),
                            predicted_minus_log_kg=(mass-part["mass_kg"]).tolist(),
                            predicted_minus_log_J=(branch-part["coolant_J"]).tolist())
            report["sum_absolute_feed_residuals_J"] = np.sum(deviations,axis=0).tolist()
        if aggregate_model:
            report["model_steps"] = np.diff(cuts).tolist()
        report.update(stream_index=stream_index, predicted_J=predicted.tolist(),
                      predicted_minus_log_J=(predicted-report["coolant_J"]).tolist())


def _feeds(edges, feeds, outlet, table, shifts=None, clocks=None):
    if not isinstance(feeds,dict) or len(feeds)<2:
        raise ValueError("supply at least two named feeds")
    parts = {}
    for name,feed in feeds.items():
        if (not isinstance(name,str) or not name.strip() or not isinstance(feed,dict)
                or set(feed)!={"inlet","rate"}):
            raise ValueError("provide inlet and rate per named feed")
        try:
            # Maintain the integration order inlet, outlet, rate on each grid.
            channels = dict(inlet=feed["inlet"],outlet=outlet,rate=feed["rate"])
            settings = None
            if clocks is not None:
                settings = dict(clocks.get("feeds",{}).get(name,{}),outlet=clocks.get("outlet",{}))
            parts[name] = _integrate(edges,channels,{},None,table,settings,shifts,feed=name)
        except (TypeError,ValueError) as exc:
            raise ValueError(f"feed {name}: {exc}") from exc
    energy = np.sum([r["coolant_J"] for r in parts.values()],axis=0)
    return dict(times_s=edges.tolist(),fluid=table.summary,feeds=parts,
                coolant_J=energy.tolist(),mean_W=(energy/np.diff(edges)).tolist(),
                total_J=float(energy.sum()))


def _validate_clocks(clocks,feeds,mass_balance):
    allowed = {"outlet","inlet","rate"} if feeds is None else {"outlet","feeds"}
    if mass_balance is not None:
        allowed.add("outlet_rate")
    if (not isinstance(clocks,dict) or not clocks.keys()<=allowed
            or not all(isinstance(c,dict) for c in clocks.values())):
        raise ValueError("check clock channels")
    for name,settings in clocks.get("feeds",{}).items():
        if (name not in feeds or not isinstance(settings,dict)
                or not settings.keys()<={"inlet","rate"}
                or not all(isinstance(c,dict) for c in settings.values())):
            raise ValueError("check feed clock names and channels")


def _tables(edges, channels, fluid, model, stream_index, aggregate_model, nominal_fit, mass_balance,
            *, source, samples,
            deadband_J=None):
    """Propagate joint cp rows through logs and the selected thermal stream."""
    from ._calorimeter_covariance import _summary
    from ._fluid import Fluid
    from ._probe_direction import direction, parse
    if not isinstance(source,str) or not source.strip() or not isinstance(samples,list) or not samples:
        raise ValueError("provide a fluid study source and samples")
    if deadband_J is not None and (type(deadband_J) not in (int,float)
                                   or not 0<=deadband_J<np.inf):
        raise ValueError("provide nonnegative deadband_J")
    if model is not None:
        streams = model["coolant_streams"]
        if streams[stream_index].get("fluid") != fluid:
            raise ValueError("selected stream needs the identical nominal fluid and source")
    weights = []
    for sample in samples:
        if (not isinstance(sample,dict) or set(sample)-{"probe_shifts","clocks","wall_shift_K"}!={"probability","fluid"}
                or type(sample["probability"]) not in (float,int) or not 0<sample["probability"]<=1):
            raise ValueError("supply fluid and positive probability per sample")
        weights.append(sample["probability"])
    p = np.array(weights,float)
    if abs(p.sum()-1)>1e-12:
        raise ValueError("fluid probabilities must sum to one")
    p /= p.sum()
    rows = []
    names = ["coolant_J"]
    if model is not None:
        names.extend(["predicted_J","predicted_minus_log_J"])
    adjusted = []
    within = np.zeros((len(edges)-1,len(edges)-1))
    variances = []
    for i,sample in enumerate(samples):
        try:
            case = None
            if model is not None:
                paths = list(streams)
                paths[stream_index] = dict(paths[stream_index],fluid=sample["fluid"])
                case = dict(model,coolant_streams=paths)
            if not isinstance(sample["fluid"],dict):
                raise ValueError("supply a fluid table")
            table = Fluid(**sample["fluid"])
            feeds = channels.get("feeds")
            shifts = parse(sample.get("probe_shifts",{}), feeds)
            clocks = sample.get("clocks",{})
            _validate_clocks(clocks,feeds,mass_balance)
            if feeds is None:
                result = _integrate(edges,channels,{},None,table,clocks,shifts)
            else:
                result = _feeds(edges,feeds,channels["outlet"],table,shifts,clocks)
            gain_fit = nominal_fit
            refit = mass_balance is not None and (clocks or
                    (mass_balance.get("fit") or {}).get("offset_bounds_s") is not None)
            options = mass_balance
            if "wall_shift_K" in sample:
                shift = sample["wall_shift_K"]
                tank = (options or {}).get("tank") or {}
                wall = tank.get("wall") or {}
                if type(shift) not in (float,int) or not np.isfinite(shift) or wall.get("wall_K") is None:
                    raise ValueError("wall_shift_K needs a finite offset and tank wall observations")
                shifted = dict(wall,wall_K=np.asarray(wall["wall_K"],float)+shift)
                options = dict(options,tank=dict(tank,wall=shifted))
            if refit:
                from ._mass_balance import check
                balance = check(edges,feeds,result,clocks,channels["outlet"],table,shifts,**options)
                gain_fit = balance.get("fit",{})
            _compare(result,case,stream_index,aggregate_model,feeds,edges)
        except (ValueError,TypeError) as exc:
            raise ValueError(f"fluid sample {i}: {exc}") from exc
        if gain_fit.get("status")=="fitted":
            # Use gain moments conditional on this scenario's time grid.
            if "offsets_s" in gain_fit:
                adjusted.append(np.asarray(gain_fit["adjusted_coolant_J"]))
                cov = np.asarray(gain_fit["parameter_uncertainty"]["covariance_J2"])
            else:
                energy = np.column_stack([r["coolant_J"] for r in result["feeds"].values()])
                adjusted.append(energy@gain_fit["gains"])
                cov = energy@gain_fit["gain_covariance"]@energy.T
            within += p[i]*cov
            variances.append(np.r_[np.diag(cov),cov.sum()])
        rows.append(dict(probability=sample["probability"],fluid=result["fluid"],
                         **{k:result[k] for k in names}))
        if "wall_shift_K" in sample:
            rows[-1]["wall_shift_K"] = shift
        if "probe_shifts" in sample:
            rows[-1]["probe_shifts"] = sample["probe_shifts"]
        if "clocks" in sample:
            rows[-1]["clocks"] = clocks
            rows[-1]["coverage"] = (result["coverage"] if feeds is None else
                                    {name:part["coverage"] for name,part in result["feeds"].items()})
        if refit:
            rows[-1]["in_minus_out_kg"] = balance["in_minus_out_kg"]
            if "tank" in balance:
                rows[-1]["tank"] = balance["tank"]
            if gain_fit:
                rows[-1]["fit_status"] = gain_fit["status"]
                if gain_fit["status"]=="multiple_starts":
                    rows[-1]["search"] = gain_fit
                if "gains" in gain_fit:
                    rows[-1]["gains"] = gain_fit["gains"]
                    rows[-1]["adjusted_coolant_J"] = adjusted[-1].tolist()
                if "offsets_s" in gain_fit:
                    rows[-1]["offsets_s"] = gain_fit["offsets_s"]
    summary = dict(source=source,samples=rows)
    tank = (mass_balance or {}).get("tank") or {}
    if (tank.get("wall") or {}).get("joint_uncertainty"):
        from ._tank_uncertainty import fluid_cases
        summary["tank_summary"] = fluid_cases(rows,p,mass_balance["fit"]["search"])
    if nominal_fit and len(adjusted)!=len(rows):
        summary["adjustment_status"] = ("multiple_starts" if nominal_fit["status"]=="multiple_starts"
                                        else "incomplete_fits")
        adjusted = []
    if deadband_J is not None:
        summary["direction"] = direction([r["coolant_J"] for r in rows],p,deadband_J)
        if adjusted:
            summary["adjusted_direction"] = direction(adjusted,p,deadband_J,variances)
    for name in names:
        outcomes = np.array([row[name] for row in rows])
        mean = p@outcomes
        centered = outcomes-mean
        summary[name[:-2]] = dict(mean_J=mean.tolist(),total_mean_J=float(mean.sum()),
                                   **_summary((centered.T*p)@centered))
    if adjusted:
        def joint(y):
            mean = p@y
            centered = y-mean
            between = (centered.T*p)@centered
            return dict(mean_J=mean.tolist(),total_mean_J=float(mean.sum()),
                        table_covariance_J2=between.tolist(),within_covariance_J2=within.tolist(),
                        **_summary(between+within))
        summary["adjusted_coolant"] = joint(np.asarray(adjusted))
        if model is not None:
            predicted = np.array([row["predicted_J"] for row in rows])
            summary["predicted_minus_adjusted"] = joint(predicted-adjusted)
    return summary


def _coverage(edges,name,spec,t):
    if edges[0]<t[0] or edges[-1]>t[-1]:
        raise ValueError(f"extend {name} coverage over all intervals")
    first = np.searchsorted(t,edges[0],side="right")-1
    last = np.searchsorted(t,edges[-1])
    gap = np.diff(t[first:last+1]).max()
    if spec.get("max_gap_s") is not None and gap > spec["max_gap_s"]:
        raise ValueError(f"{name} exceeds max_gap_s")
    return gap


def _integrate(edges, channels, fits, uncertainty, table, clocks=None, shifts=None, feed=None,
               rate_derivative=False):
    values = {}
    coverage = {}
    for name,spec in channels.items():
        t,z = _channel(name,spec,table is not None,None if clocks is None else clocks.get(name))
        if name in fits:
            z = z-fits[name]["bias_K"]
            if np.any(z<=0):
                raise ValueError("nonpositive temperature after probe calibration")
        gap = _coverage(edges,name,spec,t)
        values[name] = (t,z)
        coverage[name] = dict(source=spec["source"],span_s=[float(t[0]),float(t[-1])],
                              samples=len(t),largest_gap_s=float(gap))
    # Exact integral of two linear factors on the union of knots.
    knots = np.unique(np.concatenate([edges]+[t[(t>edges[0])&(t<edges[-1])] for t,_ in values.values()]))
    a,b,g = [np.interp(knots,t,z) for t,z in values.values()]
    if shifts:
        for name,signal in (("inlet_K",a),("outlet_K",b)):
            delta = shifts["common_K"]+shifts[name]
            if feed is not None and name=="inlet_K":
                delta = delta+shifts["feeds_K"].get(feed,0)
            signal += np.interp(knots,edges[[0,-1]],delta)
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
        if rate_derivative:
            # The shifted continuous rate has derivative -slope per segment.
            unit = table.energy(knots,a,b,np.ones_like(g),lags)
            report["offset_derivative_J_s"] = np.add.reduceat(
                -unit*np.diff(g)/np.diff(knots),index[:-1]).tolist()
        report["fluid"] = table.summary
        report["mass_kg"] = np.add.reduceat(.5*np.diff(knots)*(g[:-1]+g[1:]),index[:-1]).tolist()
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
                or not all(isinstance(clock,dict) for clock in sample["clocks"].values())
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
