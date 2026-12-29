"""Two steady streams along a flat wall, optionally conducting along its length."""
from math import expm1, isfinite

from . import solve as run_model


def _effectiveness(ntu, ratio, arrangement):
    if arrangement == "parallel":
        return -expm1(-ntu*(1+ratio))/(1+ratio)
    if ratio == 1:
        return ntu/(1+ntu)
    drop = -expm1(-ntu*(1-ratio))
    return drop/((1-ratio)+ratio*drop)


def _continuous(hot_g, cold_g, axial_g, hot_rate, cold_rate, hot_in, cold_in, direction,
                tolerance, max_nodes, temperatures):
    """Solve for normalized hot, cold, wall temperature and axial wall flux."""
    import numpy as np
    from scipy.integrate import solve_bvp

    scale = min(hot_rate, cold_rate)
    delta = hot_in-cold_in

    def ode(x, field):
        hot, cold, wall, flux = field
        pickup = hot_g*(hot-wall)
        release = cold_g*(wall-cold)
        return np.array([-pickup/hot_rate, direction*release/cold_rate,
                         -flux*scale/axial_g, (pickup-release)/scale])

    def boundary(left, right):
        return np.array([left[0]-1., left[1] if direction == 1 else right[1],
                         left[3], right[3]])

    x = np.linspace(0, 1, 9)
    start = np.tile([[1.],[0.],[.5],[0.]], (1,len(x)))
    bvp = solve_bvp(ode, boundary, x, start, tol=tolerance, max_nodes=max_nodes)
    report = dict(status="converged" if bvp.success else "unresolved",
                  message=bvp.message, nodes=len(bvp.x), tolerance=tolerance,
                  max_rms_residual=float(np.max(bvp.rms_residuals)))
    if bvp.success:
        cold_out = bvp.y[1,-1 if direction==1 else 0]
        absorbed = cold_rate*delta*cold_out
        released = hot_rate*delta*(1-bvp.y[0,-1])
        midpoints = (np.arange(len(temperatures))+.5)/len(temperatures)
        wall = cold_in+delta*bvp.sol(midpoints)[2]
        # First moment about the tip via integration by parts of the
        # stream equations. The weight is 1-x/L on both face powers.
        hot_mean, cold_mean, wall_mean, _ = bvp.sol.integrate(0,1)
        lever = .5*delta*(hot_rate*(1-hot_mean)+direction*cold_rate*(cold_mean-bvp.y[1,0]))
        report.update(exchanged_W=float(absorbed), imbalance_W=float(released-absorbed),
                      wall_average_K=float(cold_in+delta*wall_mean),
                      tip_weighted_power_W=float(lever),
                      wall_midplane_K=wall.tolist(),
                      max_abs_wall_error_K=float(np.max(abs(temperatures-wall))))
    return report


def solve(*, source, cells, arrangement, length_m, width_m, thickness_m, wall_k_W_mK,
          hot_inlet_K, cold_inlet_K, hot_capacity_W_K, cold_capacity_W_K,
          hot_h_W_m2K, cold_h_W_m2K, axial_conduction=False,
          axial_reference_tolerance=None, reference_max_nodes=1000, wall_strip=None,
          startup=None):
    """Compare mixed cells to continuous effectiveness with zero axial conduction."""
    values = (length_m, width_m, thickness_m, wall_k_W_mK, hot_inlet_K, cold_inlet_K,
              hot_capacity_W_K, cold_capacity_W_K, hot_h_W_m2K, cold_h_W_m2K)
    if any(type(v) not in (int,float) or not isfinite(v) or v <= 0 for v in values):
        raise ValueError("positive finite dimensions, conductivity, temperatures, rates and films required")
    if hot_inlet_K <= cold_inlet_K or arrangement not in ("parallel","counter"):
        raise ValueError("choose parallel or counter flow with a warmer hot inlet")
    if type(cells) is not int or cells <= 0 or type(axial_conduction) is not bool:
        raise ValueError("positive integer cells and boolean axial_conduction required")
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe fluid, film and wall assumptions in source")
    if axial_reference_tolerance is not None:
        if (not axial_conduction or type(axial_reference_tolerance) not in (float,int)
                or not isfinite(axial_reference_tolerance) or not 3e-14 <= axial_reference_tolerance < 1
                or type(reference_max_nodes) is not int or reference_max_nodes < 9):
            raise ValueError("axial reference needs axial conduction, tolerance in [3e-14,1) and >=9 nodes")
    area = length_m*width_m
    half_wall = thickness_m/(2*wall_k_W_mK)
    hot_r = 1/hot_h_W_m2K+half_wall
    cold_r = 1/cold_h_W_m2K+half_wall
    ua = area/(hot_r+cold_r)
    small = min(hot_capacity_W_K,cold_capacity_W_K)
    ratio = small/max(hot_capacity_W_K,cold_capacity_W_K)
    ntu = ua/small
    effectiveness = _effectiveness(ntu, ratio, arrangement)
    limit = small*(hot_inlet_K-cold_inlet_K)
    reference = limit*effectiveness
    hot = list(range(cells))
    cold = list(range(cells,2*cells))
    if arrangement == "counter":
        cold.reverse()
    links = [[i,2*cells+i,area/(cells*hot_r)] for i in hot]
    links += [[2*cells+i,cells+i,area/(cells*cold_r)] for i in hot]
    streams = [dict(nodes=hot, inlet_K=hot_inlet_K, capacity_rate_W_K=hot_capacity_W_K, source=source),
               dict(nodes=cold, inlet_K=cold_inlet_K, capacity_rate_W_K=cold_capacity_W_K, source=source)]
    model = dict(kind="thermal", power_W=[0.]*(3*cells), links=links, coolant_streams=streams)
    control = run_model(model)
    mixed = cold_capacity_W_K*(control["temperature_K"][cold[-1]]-cold_inlet_K)
    if axial_conduction and cells > 1:
        g = wall_k_W_mK*width_m*thickness_m*cells/length_m
        links.extend([[i,i+1,g] for i in range(2*cells,3*cells-1)])
        solution = run_model(model)
    else:
        solution = control
    temp = solution["temperature_K"]
    hot_out, cold_out = temp[hot[-1]], temp[cold[-1]]
    released = hot_capacity_W_K*(hot_inlet_K-hot_out)
    absorbed = cold_capacity_W_K*(cold_out-cold_inlet_K)
    result = dict(source=source, arrangement=arrangement, axial_conduction=axial_conduction,
                cells=cells, through_wall_UA_W_K=ua, ntu=ntu, capacity_ratio=ratio,
                continuous_no_axial_W=reference, mixed_no_axial_W=mixed,
                mixing_error_W=mixed-reference, axial_change_W=absorbed-mixed,
                hot_outlet_K=hot_out, cold_outlet_K=cold_out, exchanged_W=absorbed,
                imbalance_W=released-absorbed, effectiveness=absorbed/limit,
                wall_midplane_K=temp[2*cells:], model=model, solution=solution)

    if axial_reference_tolerance is not None:
        ref = _continuous(area/hot_r, area/cold_r, wall_k_W_mK*width_m*thickness_m/length_m,
                          hot_capacity_W_K, cold_capacity_W_K, hot_inlet_K, cold_inlet_K,
                          1 if arrangement=="parallel" else -1, axial_reference_tolerance,
                          reference_max_nodes, result["wall_midplane_K"])
        if ref["status"] == "converged":
            ref.update(discrete_error_W=absorbed-ref["exchanged_W"],
                       axial_change_W=ref["exchanged_W"]-reference)
        result["axial_reference"] = ref
    if wall_strip is not None:
        from ._wall_strip import strip
        result["strip"] = strip(result["wall_midplane_K"], solution["link_W"][:2*cells], length_m,
                                width_m, thickness_m, wall_k_W_mK, **wall_strip)
        if axial_reference_tolerance is not None and ref["status"] == "converged":
            from ._wall_strip import tip_reference
            ref["tip"] = tip_reference(ref, result["strip"], length_m, width_m, thickness_m,
                                       wall_k_W_mK, wall_strip)
    if startup is not None:
        from ._exchanger_startup import startup as simulate
        result["startup"] = simulate(model, length_m, width_m, thickness_m, wall_k_W_mK,
                                     wall_strip, (hot_h_W_m2K,cold_h_W_m2K), **startup)
    return result
