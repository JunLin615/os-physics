"""Condition paired archive designs on correlated drift observations."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import softmax

from . import project


def _summary(rows, weights, names):
    risk = {}
    settle = {}
    winners = {k:0. for k in names}
    unresolved = 0.
    for k in names:
        designs = [r["designs"][k] for r in rows]
        bounds = [[d["failed"],d["unconfirmed"]] for d in designs]
        risk[k] = (weights@np.array(bounds,float)).tolist()
        if all("settling" in d for d in designs):
            times = [[d["settling"][s] for s in ("confirmed_s","possible_s")] for d in designs]
            settle[k] = [dict(time_s=t,probability=(weights@np.array([
                [v is not None and v<=t for v in pair] for pair in times],float)).tolist())
                for t in sorted({v for pair in times for v in pair if v is not None})]
    for row,w in zip(rows,weights):
        errors = {k:[g.get("error_rad") for g in row["designs"][k]["exposures"]] for k in names}
        if any(None in v for v in errors.values()):
            unresolved += float(w)
            continue
        peaks = {k:max(v) for k,v in errors.items()}
        best = [k for k in names if peaks[k]==min(peaks.values())]
        for k in best:
            winners[k] += float(w)/len(best)
    return dict(risk=risk,settled_by=settle,minimum_peak_share=winners,unknown_share=unresolved,
                robust_minimum_risk=[k for k in names if all(
                    risk[k][1]<risk[m][0] for m in names if m!=k)])


def condition(results, *, level_prior, observations, covariance_rad2, source):
    """Use a common Gaussian likelihood over [du,dv] pairs in observation order."""
    if not isinstance(source,str) or not source.strip() or not observations or not results:
        raise ValueError("identify drift observations and source")
    prior = np.array([level_prior.get(k,-1) for k in results],float)
    if (set(level_prior)!=set(results) or not np.all(prior>0)
            or not abs(prior.sum()-1)<=1e-12):
        raise ValueError("give positive normalized level probabilities")
    y = np.asarray([o["delta_rad"] for o in observations],float)
    cov = np.asarray(covariance_rad2,float)
    if (y.shape!=(len(observations),2) or not np.isfinite(y).all()
            or cov.shape!=(y.size,y.size) or not np.isfinite(cov).all()
            or not np.allclose(cov,cov.T,rtol=1e-12,atol=0)):
        raise ValueError("check drift vectors and joint covariance")
    try:
        L = np.linalg.cholesky(cov)
    except np.linalg.LinAlgError as exc:
        raise ValueError("use positive definite observation covariance") from exc
    rows,logs,groups = [],[],{}
    reference = next(iter(results.values()))
    names = list(reference["risk"])
    def signature(result):
        return (result["limit_rad"],result["target_rad"],result["reference_index"],
                set(result["risk"]),[r["probability"] for r in result["draws"]])
    windows = [g["window_s"] for g in reference["draws"][0]["designs"][names[0]]["exposures"]]
    for level,p in zip(results,prior):
        result = results[level]
        if signature(result)!=signature(reference):
            raise ValueError("match the design study and draw order")
        start = len(rows)
        for row in result["draws"]:
            if any([g["window_s"] for g in d["exposures"]]!=windows for d in row["designs"].values()):
                raise ValueError("match exposure times")
            predicted = []
            for o in observations:
                j = o["window"]
                if type(j)!=int or not 0<=j<len(windows) or o["design"] not in names:
                    raise ValueError("select an observed design and window")
                gate = row["designs"][o["design"]]["exposures"][j]
                if "delta_rad" not in gate:
                    raise ValueError("missing calibration prediction")
                predicted.append(gate["delta_rad"])
            z = np.linalg.solve(L,(y-predicted).ravel())
            chi2 = z@z
            if not np.isfinite(chi2):
                raise ValueError("check residual scaling")
            q = row["probability"]
            logs.append(np.log(p)+np.log(q)-.5*chi2 if q else -np.inf)
            rows.append(row)
        groups[level] = slice(start,len(rows))
    weights = softmax(logs)
    conditional = {}
    for k,s in groups.items():
        w = softmax(logs[s])
        conditional[k] = dict(probability=float(weights[s].sum()),draws=w.tolist(),
                              **_summary(rows[s],w,names))
    return dict(source=source,levels=conditional,
                draws=np.sum([weights[s] for s in groups.values()],axis=0).tolist(),
                **_summary(rows,weights,names))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report",type=Path)
    parser.add_argument("data",type=Path)
    args = parser.parse_args()
    print(json.dumps(condition(project.loads(args.report.read_text())["results"],
                     **project.loads(args.data.read_text())),allow_nan=False))
