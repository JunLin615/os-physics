"""Conditional transition times for discrete sliding-contact studies."""
from math import fsum, sqrt


def validate(model, queries, parameters):
    if (model.get("kind") != "sliding" or model.get("closure_m") is None
            or not isinstance(queries, list) or not queries):
        raise ValueError("contact_events needs a sliding closure model and a nonempty list")
    if any(path.split("/")[0] == "times_s" for path in parameters):
        raise ValueError("contact_events needs a common sampling grid")
    for query in queries:
        if (not isinstance(query, dict) or set(query) != {"point", "transition", "occurrence"}
                or type(query["point"]) is not int
                or not 0 <= query["point"] < len(model["stiffness_N_m"])
                or query["transition"] not in ("release", "engage")
                or type(query["occurrence"]) is not int or query["occurrence"] < 1):
            raise ValueError("contact_events needs a valid point, transition and positive occurrence")


def extract(result, queries):
    if "thermal_feedback" in result:
        fb = result["thermal_feedback"]
        if fb["status"] != "converged":
            raise ValueError("event statistics require converged feedback")
        result = fb["replay"]
    row = []
    for query in queries:
        times = [event["time_s"] for event in result["contact_events"]
                 if event["point"] == query["point"] and event["transition"] == query["transition"]]
        n = query["occurrence"]
        row.append(times[n-1] if n <= len(times) else None)
    return row


def summarize(queries, samples, probabilities):
    output = []
    for query, times in zip(queries, zip(*samples)):
        seen = [(value, p) for value, p in zip(times, probabilities) if value is not None]
        mass = fsum(p for _, p in seen)
        mean = std = None
        if seen:
            origin = seen[0][0]
            offset = fsum((value-origin)*p for value, p in seen)/mass
            mean = origin+offset
            std = sqrt(fsum(((value-origin)-offset)**2*p for value, p in seen)/mass)
        output.append(dict(query=query, times_s=list(times), probability=mass,
                           conditional_mean_s=mean, conditional_std_s=std))
    return output
