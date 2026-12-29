"""Voltage-driven DC heating on the thermal tetrahedra."""
import numpy as np

from . import _sparse


def project(x, cells, structure, conductivity_S_m, fixed_V, source, cell_resistivity_factor=None):
    from .assembly import _conduction

    if not isinstance(source, str) or not source.strip():
        raise ValueError("specify electrical source provenance")
    sigma = np.asarray(conductivity_S_m, float)
    if (sigma.shape != (len(structure["materials"]),) or not np.isfinite(sigma).all()
            or np.any(sigma < 0)):
        raise ValueError("need nonnegative conductivity_S_m per material")
    ids = structure["material_ids"]
    if cell_resistivity_factor is not None:
        factors = np.asarray(cell_resistivity_factor, float)
        if (factors.shape != (len(cells),) or not np.isfinite(factors).all()
                or np.any(factors <= 0)):
            raise ValueError("need positive finite cell_resistivity_factor per tetrahedron")
        sigma = sigma[ids]/factors
        ids = list(range(len(cells)))
    matrix, op, _ = _conduction(x, cells, ids, sigma)
    active = matrix.diagonal() > 0
    prescribed = np.zeros(len(x), bool)
    voltage = np.zeros(len(x))
    if not isinstance(fixed_V, dict) or not fixed_V:
        raise ValueError("give electrode potentials in fixed_V")
    for node, value in fixed_V.items():
        if isinstance(node, str) and node.isdecimal():
            node = int(node)
        if (type(node) is not int or not 0 <= node < len(x) or prescribed[node]
                or not active[node] or type(value) not in (float, int) or not np.isfinite(value)):
            raise ValueError("fixed_V requires unique conducting nodes and finite volts")
        prescribed[node] = True
        voltage[node] = value
    # Remove the electrical datum before computing small potential differences.
    offset = voltage[prescribed][0]
    voltage[prescribed] -= offset
    free = active & ~prescribed
    if free.any():
        solve = _sparse.factor(matrix[free][:, free], "supply fixed_V on every conducting component")
        voltage[free] = solve(-(matrix @ voltage)[free])
    current = matrix @ voltage
    terminal = current[prescribed] @ voltage[prescribed]
    density = np.einsum("ijk,ik->ij", op, voltage[cells])
    volume = abs(np.linalg.det(x[cells[:, 1:]]-x[cells[:, :1]]))/6
    power = volume*np.sum(density**2, axis=1)
    mask = sigma[ids] > 0
    power[mask] /= sigma[ids][mask]
    nodal = np.bincount(cells.ravel(), np.repeat(power/4, 4), minlength=len(x))
    return dict(frame=structure["frame"], source=source, total_W=float(power.sum()),
                nodal_power_W=nodal.tolist(), cell_power_W=power.tolist(),
                current_density_A_m2=density.tolist(),
                potential_V=[float(v+offset) if ok else None for v, ok in zip(voltage, active)],
                electrode_A={str(i): float(current[i]) for i in np.flatnonzero(prescribed)},
                balance_A=float(current[prescribed].sum()), terminal_W=float(terminal),
                residual_A=float(np.max(abs(current[free]), initial=0.)),
                balance_W=float(terminal-power.sum()))
