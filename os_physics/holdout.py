"""Leave one complete source out of a shared positive-parameter fit."""
import numpy as np
from scipy.optimize import least_squares


def by_source(records, predict, initial, *, unit):
    """predict(inputs, parameters) returns the array measured for that source."""
    start = np.asarray(initial,float)
    if (len(records)<2 or not isinstance(unit,str) or not unit.strip() or
            start.ndim!=1 or not len(start) or not np.isfinite(start).all() or min(start)<=0):
        raise ValueError("give multiple sources, unit and positive initial parameters")
    samples = {}
    for name,row in records.items():
        y = np.asarray(row["observed"],float)
        if (not isinstance(name,str) or not name.strip() or not y.size or y.ndim<1
                or not np.isfinite(y).all()):
            raise ValueError("give named sources and finite observations")
        samples[name] = y

    def prediction(name, parameters):
        values = np.asarray(predict(records[name]["inputs"],parameters),float)
        if values.shape != samples[name].shape or not np.isfinite(values).all():
            raise ValueError("prediction must match observations")
        return values

    folds = {}
    for held,y in samples.items():
        train = [key for key in samples if key!=held]

        def objective(log_values):
            params = np.exp(log_values)
            return np.concatenate([(prediction(key,params)-samples[key]).ravel()/np.sqrt(samples[key].size)
                                   for key in train])

        fit = least_squares(objective,np.log(start))
        if not fit.success:
            raise ValueError(f"unresolved fit holding out {held}: {fit.message}")
        params = np.exp(fit.x)
        values = prediction(held,params)
        error = values-y
        folds[held] = dict(training=train,parameters=params.tolist(),
            log_parameter_singular_values=np.linalg.svd(fit.jac,compute_uv=False).tolist(),
            predicted=values.tolist(),mean_signed=error.mean(axis=0).tolist(),
            rmse=np.sqrt(np.mean(error**2,axis=0)).tolist())
    return dict(unit=unit,folds=folds)


def asynchronous(predictions, meters):
    """Score irregular point or exposure readings against piecewise linear fields."""
    reports = {}
    if not meters:
        raise ValueError("provide measurements")
    for name, meter in meters.items():
        source = predictions[meter["channel"]]
        unit = meter["unit"]
        if not unit or unit != source["unit"]:
            raise ValueError(f"{name}: unit mismatch")
        x = np.asarray(source["times_s"],float)
        y = np.asarray(source["values"],float)
        if (x.ndim != 1 or x.size < 2 or x.shape != y.shape or
                not np.isfinite([x,y]).all() or np.any(np.diff(x) <= 0)):
            raise ValueError(f"{name}: invalid prediction history")
        offset = meter.get("offset_s",0.)
        if not np.isfinite(offset):
            raise ValueError("give finite model minus meter time")
        rows, errors = [], []
        for a,b,value in meter["readings"]:
            start, end = a+offset, b+offset
            if (not np.isfinite([start,end]).all() or end < start or
                    value is not None and not np.isfinite(value)):
                raise ValueError(f"{name}: invalid reading")
            row = dict(window_s=[start,end],observed=value)
            rows.append(row)
            if start < x[0] or end > x[-1]:
                row.update(status="outside")
                continue
            if start == end:
                estimate = float(np.interp(start,x,y))
            else:
                knots = np.r_[start,x[np.searchsorted(x,start,"right"):np.searchsorted(x,end)],end]
                values = np.interp(knots,x,y)
                estimate = float(np.dot(np.diff(knots), (values[:-1]+values[1:])*.5)/(end-start))
            row.update(predicted=estimate)
            if value is None:
                row.update(status="missing")
                continue
            errors.append(estimate-value)
            row.update(status="paired", error=errors[-1])
        reports[name] = dict(unit=unit,channel=meter["channel"],rows=rows,paired=len(errors),
                             mean_signed=float(np.mean(errors)) if errors else None,
                             rmse=float(np.sqrt(np.mean(np.square(errors)))) if errors else None)
    return reports


def thermal_motion(training, evaluation, *, max_gap_s, allow_empty_runs=False):
    """Fit signed m/K coefficients on separate runs with declared external datums."""
    if not training or not evaluation or not np.isfinite(max_gap_s) or max_gap_s <= 0:
        raise ValueError("provide training and evaluation runs and a positive gap limit")
    if set(training) & set(evaluation):
        raise ValueError("keep run IDs disjoint")
    channels = sorted(next(iter(training.values()))["temperatures"])
    if not channels:
        raise ValueError("provide temperature channels")
    sources = set()

    def prepare(name, run):
        source = run["source"]
        if not isinstance(source,str) or not source.strip() or set(run["temperatures"]) != set(channels):
            raise ValueError(f"{name}: provide source and matching temperature channels")
        series = {}
        for key in channels:
            sensor = run["temperatures"][key]
            times = np.asarray(sensor["times_s"],float)
            values = np.asarray(sensor["values_K"],float)
            offset = sensor.get("offset_s",0.)
            if (times.ndim != 1 or times.size < 2 or times.shape != values.shape
                    or not np.isfinite([offset,sensor["datum_K"]]).all()
                    or not np.isfinite(times).all() or not np.all(np.diff(times)>0)
                    or np.isinf(values).any()):
                raise ValueError(f"{name}: invalid thermometer {key}")
            series[key] = times+offset, values-sensor["datum_K"]
        rows = []
        for t,observed in run["motion_m"]:
            if not np.isfinite(t) or (observed is not None and not np.isfinite(observed)):
                raise ValueError(f"{name}: invalid displacement reading")
            row = dict(time_s=t,observed_m=observed,unpaired={})
            rows.append(row)
            features = []
            for key,(x,y) in series.items():
                i = int(np.searchsorted(x,t))
                if i < len(x) and x[i] == t:
                    v = y[i]
                elif not i or i == len(x):
                    row["unpaired"][key] = "outside"
                    continue
                elif x[i]-x[i-1] > max_gap_s:
                    row["unpaired"][key] = "gap"
                    continue
                else:
                    v = np.interp(t,x,y)
                if np.isnan(v):
                    row["unpaired"][key] = "missing"
                else:
                    features.append(float(v))
            if not row["unpaired"]:
                row["delta_K"] = features
        return dict(source=source,rows=rows)

    x,y = [],[]
    calibration = {}
    for name,run in training.items():
        report = calibration[name] = prepare(name,run)

        pairs = [r for r in report["rows"] if "delta_K" in r and r["observed_m"] is not None]
        report["paired"] = len(pairs)
        if not pairs and allow_empty_runs:
            continue
        if not pairs:
            raise ValueError(f"{name}: no paired training observations")
        sources.add(report["source"])
        weight = np.sqrt(len(pairs))
        x.extend(np.asarray(r["delta_K"])/weight for r in pairs)
        y.extend(r["observed_m"]/weight for r in pairs)
    if not y:
        raise ValueError("no paired training observations")
    beta,_,rank,singular = np.linalg.lstsq(x,y,rcond=None)
    if rank != len(channels):
        raise ValueError("temperature coefficients not identifiable")
    results = {}
    for name,run in evaluation.items():
        report = results[name] = prepare(name,run)
        errors,baseline = [],[]
        for row in report["rows"]:
            if "delta_K" not in row:
                continue
            row["predicted_m"] = float(beta @ row["delta_K"])
            if row["observed_m"] is not None:
                row["error_m"] = row["predicted_m"]-row["observed_m"]
                errors.append(row["error_m"])
                baseline.append(row["observed_m"])
        report.update(source_seen=run["source"] in sources,paired=len(errors),
                      rmse_m=float(np.sqrt(np.mean(np.square(errors)))) if errors else None,
                      zero_rmse_m=float(np.sqrt(np.mean(np.square(baseline)))) if errors else None)
    return dict(channels=channels,coefficient_m_K=beta.tolist(),singular_values_K=singular.tolist(),
                training=calibration,training_pairs=len(y),evaluation=results)


def specimen_motion(runs, *, max_gap_s, frame, axis, datum):
    """Leave out all cycles of each specimen together in thermal-motion regression."""
    if not all(isinstance(v,str) and v.strip() for v in (frame,axis,datum)):
        raise ValueError("describe the common frame, signed axis and independent datum")
    groups = {}
    for name,run in runs.items():
        label = run["specimen"]
        if not isinstance(label,str) or not label.strip():
            raise ValueError("give a stable specimen ID across all cycles")
        groups.setdefault(label,[]).append(name)
    if len(groups) < 2:
        raise ValueError("provide at least two independent specimen IDs")
    folds = {}
    for label,held in groups.items():
        train = {k:v for k,v in runs.items() if k not in held}
        test = {k:runs[k] for k in held}
        fit = thermal_motion(train,test,max_gap_s=max_gap_s,allow_empty_runs=True)
        excluded = [k for k,row in fit["training"].items() if not row["paired"]]
        errors = [row for report in fit["evaluation"].values() for row in report["rows"]
                  if "error_m" in row]
        def rms(field):
            return float(np.sqrt(np.mean([r[field]**2 for r in errors]))) if errors else None

        folds[label] = dict(training_runs=[k for k in train if k not in excluded],
                            excluded_runs=excluded,evaluation=fit["evaluation"],
                            training_pairs=fit["training_pairs"],paired=len(errors),
                            coefficient_m_K=fit["coefficient_m_K"],
                            singular_values_K=fit["singular_values_K"],
                            rmse_m=rms("error_m"),zero_rmse_m=rms("observed_m"))
    complete = all(r["paired"] for r in folds.values())
    def balanced(field):
        return (float(np.sqrt(np.mean([r[field]**2 for r in folds.values()])))
                if complete else None)

    return dict(frame=frame,axis=axis,datum=datum,channels=fit["channels"],folds=folds,
                all_specimens_paired=complete,rmse_m=balanced("rmse_m"),
                zero_rmse_m=balanced("zero_rmse_m"))
