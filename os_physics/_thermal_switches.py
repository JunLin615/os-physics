"""Resolve independent grid clocks while keeping the user's reporting intervals."""
import numpy as np

from ._generation import log_clock


class Switches:
    def __init__(self, times, grid, generation_history):
        requested = np.asarray(times, float)
        if (grid is None or requested.ndim != 1 or len(requested) < 2 or requested[0] != 0
                or not np.isfinite(requested).all() or np.any(np.diff(requested) <= 0)):
            raise ValueError("split_at_switches needs a grid and increasing times_s from zero")
        self.requested = requested
        clocks = [requested]
        self.cooling = {}
        faces = grid.get("faces") or {}
        for name, face in faces.items():
            for key, spec in face.items():
                if key in ("absorption", "external_flux"):
                    if "times_s" in spec and "law" in spec:
                        clocks.append(log_clock(requested, spec)[0])
                elif isinstance(spec, dict) and key in (
                        "temperature_K", "ambient_K", "surroundings_K", "h_W_m2K", "power_scale"):
                    if (set(spec) != {"source", "times_s", "law", "values"}
                            or not isinstance(spec["source"], str) or not spec["source"].strip()
                            or spec["law"] != "hold"):
                        raise ValueError("cooling needs source, times_s, hold law and values")
                    clock, _, count = log_clock(requested, spec)
                    values = np.asarray(spec["values"], float)
                    if (values.shape != (count,) or not np.isfinite(values).all()
                            or np.any(values < 0) or (key not in ("h_W_m2K", "power_scale") and np.any(values == 0))):
                        raise ValueError(f"expected {count} positive K or nonnegative h values for {key}")
                    clocks.append(clock)
                    self.cooling.setdefault(name, {})[key] = dict(
                        source=spec["source"], times_s=clock.tolist(), values=values.tolist(), law="hold")
        if generation_history is not None:
            if not isinstance(generation_history, dict):
                raise ValueError("generation_history requires named sources")
            for log in generation_history.values():
                if isinstance(log, dict) and {"times_s", "law"} <= log.keys():
                    clocks.append(log_clock(requested, log)[0])
        union = np.unique(np.concatenate(clocks))
        self.times = union[(union >= 0) & (union <= requested[-1])]
        self.indices = np.searchsorted(self.times, requested)
        self.parent = self.sample(requested)
        self.grid = dict(grid, faces={name: self.face(name, bc) for name, bc in faces.items()})

    def sample(self, times):
        return np.searchsorted(times, self.times[:-1], side="right")-1

    def repeat(self, value):
        if value is None or np.ndim(value) == 0:
            return value
        if len(value) != len(self.requested)-1:
            raise ValueError("supply one row per requested interval before switch splitting")
        return np.asarray(value)[self.parent]

    def face(self, name, bc):
        result = dict(bc)
        for key, value in bc.items():
            if key in self.cooling.get(name, {}):
                result[key] = np.asarray(value["values"], float)[self.sample(value["times_s"])]
            elif key in ("temperature_K", "ambient_K", "surroundings_K", "h_W_m2K", "power_scale"):
                result[key] = self.repeat(value)
            elif key in ("absorption", "external_flux") and "times_s" not in value:
                if np.ndim(value.get("flux_W_m2")) == 3:
                    result[key] = dict(value, times_s=self.requested, law="hold")
        return result

    def stream(self, row):
        result = dict(row)
        for key in ("inlet_K", "mass_rate_kg_s", "capacity_rate_W_K"):
            if key in row:
                result[key] = self.repeat(row[key])
        if "feeds" in row:
            result["feeds"] = [self.stream(feed) for feed in row["feeds"]]
        return result

    def summary(self, result):
        def energy(rows, by_face=False):
            totals = {}
            for key, value in rows[0].items():
                if isinstance(value, dict):
                    totals[key] = energy([row[key] for row in rows], key.endswith("_J"))
                elif key == "coolant_J":
                    totals[key] = [np.sum(stream, axis=0).tolist()
                                   for stream in zip(*(row[key] for row in rows))]
                elif key == "mixers":
                    totals[key] = [dict(stream_index=item["stream_index"], sources=item["sources"],
                                        feed_J=np.sum([row[key][i]["feed_J"] for row in rows], axis=0).tolist())
                                   for i, item in enumerate(value)]
                elif by_face or key.endswith("_J"):
                    totals[key] = np.sum([row[key] for row in rows], axis=0).tolist()
                elif key in ("nodes", "convection_nodes", "radiation_nodes"):
                    totals[key] = value
            return totals

        rows = result["intervals"]
        return dict(times_s=self.requested.tolist(), indices=self.indices.tolist(),
                    cooling=self.cooling, steps=len(rows),
                    intervals=[dict(energy(rows[i:j]), steps=int(j-i))
                               for i, j in zip(self.indices[:-1], self.indices[1:])],
                    total=energy(rows))
