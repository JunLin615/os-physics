"""Constrained pulse heat step, with optional affine P1 material laws."""
import numpy as np
from scipy.sparse import diags, issparse

from . import _capacity, _conductivity


class Boundary:
    def __init__(self, thermal, structure, x, count):
        from .solid_pulse import _number
        values = thermal.get("fixed_K", {})
        if not isinstance(values, dict):
            raise ValueError("give fixed_K as a map of node strings to kelvin")
        for key, temp in values.items():
            if (not isinstance(key, str) or not key.isdecimal() or str(int(key)) != key
                    or int(key) >= count):
                raise ValueError("invalid fixed_K node")
            _number(temp, "fixed_K", True)
        self.fixed = np.array(sorted(map(int, values)), dtype=int)
        self.target = [values[str(i)] for i in self.fixed]
        self.free = np.setdiff1d(np.arange(count), self.fixed)
        self.k = self.c = None
        if not {"capacity_law", "conductivity_law"} & thermal.keys():
            return
        if "partition" in thermal:
            raise ValueError("affine pulse laws require an unsplit P1 mesh")
        cells = np.array(structure["tetrahedra"])
        ids = structure["material_ids"]
        materials = structure["materials"]
        if "capacity_law" in thermal:
            cap = [m["capacity_J_m3K"] for m in materials]
            self.c = _capacity.Law(x, cells, np.asarray(ids), cap, **thermal["capacity_law"])
            self.base = np.bincount(cells.ravel(), np.repeat(self.c.weight*self.c.c, 4),
                                    minlength=count)
        if "conductivity_law" in thermal:
            values = [m["conductivity_W_mK"] for m in materials]
            if any(type(v) not in (float, int) for v in values):
                raise ValueError("affine pulse law requires scalar reference conductivity")
            self.k = _conductivity.Law(cells, ids, np.asarray(values), **thermal["conductivity_law"])
            for cell, i in zip(cells, ids):
                matrix = np.column_stack((np.ones(4), x[cell]-x[cell[0]]))
                self.k.element(i, np.linalg.inv(matrix)[1:].T, abs(np.linalg.det(matrix))/6)

    def step(self, heat, supply, previous, capacity, dt, result):
        from .solid_pulse import _linear
        fixed, free = self.fixed, self.free
        nonlinear = self.k is not None or self.c is not None
        if not nonlinear and not fixed.size:
            return _linear(heat, supply), capacity
        for law in (self.k, self.c):
            if law:
                law.check(previous)
        guess = previous.copy()
        guess[fixed] = self.target
        for iteration in range(1, 41):
            matrix, rhs, secant = heat, supply, capacity
            if self.c:
                # Exact integral of affine c between the two vertex temperatures.
                mid = .5*(previous+guess)
                extra = self.c.at(mid) - self.base
                matrix = matrix + (diags if issparse(heat) else np.diag)(extra)
                rhs = rhs + extra*previous
                secant = capacity + extra
            if self.k:
                correction = dt*self.k.correction(guess, False)
                matrix = matrix + (correction if issparse(heat) else correction.toarray())
            T = guess.copy()
            if free.size:
                demand = rhs[free] - matrix[np.ix_(free, fixed)] @ T[fixed]
                T[free] = _linear(matrix[np.ix_(free, free)], demand)
            for law in (self.k, self.c):
                if law:
                    law.check(T)
            if not nonlinear or np.max(abs(T-guess)) <= 1e-11:
                break
            guess = T
        else:
            raise ValueError("pulse heat iteration unresolved, reduce dt_s")
        if nonlinear:
            result["heat_iterations"] = iteration
        if fixed.size:
            # Positive when the thermostat extracts energy.
            out = (rhs - matrix @ T)[fixed]
            result["thermostat_out_J"] = {str(i): float(v) for i,v in zip(fixed, out)}
        return T, secant
