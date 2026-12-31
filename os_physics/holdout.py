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
