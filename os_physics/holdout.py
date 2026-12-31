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
