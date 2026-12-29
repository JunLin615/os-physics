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


def solve(*, source, cells, arrangement, length_m, width_m, thickness_m, wall_k_W_mK,
          hot_inlet_K, cold_inlet_K, hot_capacity_W_K, cold_capacity_W_K,
          hot_h_W_m2K, cold_h_W_m2K, axial_conduction=False):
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
    return dict(source=source, arrangement=arrangement, axial_conduction=axial_conduction,
                cells=cells, through_wall_UA_W_K=ua, ntu=ntu, capacity_ratio=ratio,
                continuous_no_axial_W=reference, mixed_no_axial_W=mixed,
                mixing_error_W=mixed-reference, axial_change_W=absorbed-mixed,
                hot_outlet_K=hot_out, cold_outlet_K=cold_out, exchanged_W=absorbed,
                imbalance_W=released-absorbed, effectiveness=absorbed/limit,
                wall_midplane_K=temp[2*cells:], model=model, solution=solution)
