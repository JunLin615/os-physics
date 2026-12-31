"""Joint discrete archive priors with shared Gaussian discrepancy and new-specimen predictions."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import softmax

from . import project
from .mount_posterior import _summary


def predict(*, experiments, scenarios, observations, targets, noise_rad2, source):
    """Each named factor is one independent standard-normal latent variable."""
    if not isinstance(source,str) or not source.strip() or not observations or not targets or not experiments:
        raise ValueError("identify experiments, observations, targets and source")
    prior = np.array([r["probability"] for r in scenarios],float)
    if prior.ndim!=1 or not np.all(prior>0) or not abs(prior.sum()-1)<=1e-12:
        raise ValueError("give a normalized positive joint scenario prior")
    ids = [r["id"] for r in scenarios]
    if len(set(ids))!=len(ids):
        raise ValueError("duplicate scenario id")
    rows = observations+targets
    factors = sorted({k for r in rows for k in r.get("factors_rad",{})})
    B = np.zeros((2*len(rows),len(factors)))
    for j,r in enumerate(rows):
        if r["experiment"] not in experiments or type(r["window"])!=int or r["window"]<0:
            raise ValueError("select an experiment and nonnegative window index")
        for k,v in r.get("factors_rad",{}).items():
            if np.shape(v)!=(2,) or not k.strip():
                raise ValueError("name each two-axis discrepancy factor")
            B[2*j:2*j+2,factors.index(k)] = v
    y = np.asarray([r["delta_rad"] for r in observations],float)
    N = np.asarray(noise_rad2,float)
    d = y.size
    if (y.shape!=(len(observations),2) or N.shape!=(d,d)
            or not all(np.isfinite(x).all() for x in (y,N,B))
            or not np.allclose(N,N.T,atol=0,rtol=1e-12)):
        raise ValueError("check observation and noise arrays")
    try:
        np.linalg.cholesky(N)
    except np.linalg.LinAlgError as e:
        raise ValueError("give positive definite noise") from e
    A,T = B[:d],B[d:]
    L = np.linalg.cholesky(N+A@A.T)
    gain = np.linalg.solve(L.T,np.linalg.solve(L,A)).T
    # Joseph form keeps the within-scenario covariance positive semidefinite.
    residual = T@(np.eye(len(factors))-gain@A)
    G = T@gain
    within = residual@residual.T+G@N@G.T
    scores,means,selected = [],[],{k:[] for k in experiments}
    signatures = {}
    windows = None
    for s,p in zip(scenarios,prior):
        if set(s["choices"])!=set(experiments):
            raise ValueError("pair every experiment in each scenario")
        for key,study in experiments.items():
            level,index = s["choices"][key]
            draws = study["results"][level]["draws"]
            if type(index)!=int or not 0<=index<len(draws):
                raise ValueError("invalid archive draw")
            result = study["results"][level]
            signature = (result["limit_rad"],result["target_rad"],result["reference_index"],
                         {name:[g["window_s"] for g in design["exposures"]]
                          for name,design in draws[index]["designs"].items()})
            if signatures.setdefault(key,signature)!=signature:
                raise ValueError("match archive design decisions within each experiment")
            selected[key].append(draws[index])
        gates = [selected[r["experiment"]][-1]["designs"][r["design"]]["exposures"][r["window"]]
                 for r in rows]
        times = [g["window_s"] for g in gates]
        if windows is not None and times!=windows:
            raise ValueError("match windows across scenarios")
        windows = times
        values = np.asarray([g.get("delta_rad") for g in gates],float)
        if values.shape!=(len(rows),2) or not np.isfinite(values).all():
            raise ValueError("need complete predictions for selected gates")
        error = y.ravel()-values.ravel()[:d]
        z = np.linalg.solve(L,error)
        scores.append(np.log(p)-.5*(z@z))
        means.append(values.ravel()[d:]+G@error)
    if not np.isfinite(scores).all() or not np.isfinite(means).all():
        raise ValueError("check prediction and residual scales")
    weights = softmax(scores)
    mean = weights@means
    centered = means-mean
    covariance = within+centered.T@(weights[:,None]*centered)
    return dict(source=source,probabilities=dict(zip(ids,weights.tolist())),
                target_mean_rad=mean.reshape(-1,2).tolist(),target_covariance_rad2=covariance.tolist(),
                component_means_rad=np.asarray(means).reshape(len(ids),-1,2).tolist(),
                within_rad2=within.tolist(),
                archive_only={k:_summary(draws,weights,list(draws[0]["designs"]))
                              for k,draws in selected.items()})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(predict(**project.loads(parser.parse_args().job.read_text())),allow_nan=False))
