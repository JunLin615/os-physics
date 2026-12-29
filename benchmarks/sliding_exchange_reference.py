"""Separate conductance and source averaging on a synthetic two-line drive."""
import numpy as np

from sliding_exchange import exchanging
from sliding_drive import driven, increments
from os_physics import solve


def sample(n):
    """Independent series return map with left-point track interpolation."""
    data = exchanging(n)
    dt = np.diff(data["times_s"])
    heat = np.zeros((len(dt), 6))
    weights = np.zeros((len(dt), 2, 4))
    for i, (step, actual, track, loss) in enumerate(increments(data)):
        power = loss/step
        for a, x in enumerate(actual):
            j = np.searchsorted(track, x)-1
            f = (x-track[j])/(track[j+1]-track[j])
            weights[i, a, j:j+2] = 1-f, f
        heat[i, :2] = data["heat_to_a"]*power
        heat[i, 2:] = (1-data["heat_to_a"])*power @ weights[i]
    return dt, heat, weights*np.asarray(data["contact_W_K"])[:, None]


def replay(dt, heat, conductance, bins):
    """Solve six heat histories together. Temperatures are rises over 300 K."""
    width = len(dt)//(2*bins)
    if len(dt) != 2*bins*width or width == 0:
        raise ValueError("use a whole number of fine steps per bin")

    def average(values):
        return values.reshape(2*bins, width, *values.shape[1:]).mean(axis=1)

    mean_power, mean_g = average(heat), average(conductance)
    # Cases: uncoupled fine/mean source, fully resolved, source averaged,
    # conductance averaged, both averaged. All use the same fine time grid.
    rise = np.zeros((6, 6))
    net = np.zeros((6, 2, 4))
    ledger = np.zeros(6)
    result = []
    for i, step in enumerate(dt):
        j = i//width
        net[2:4] = conductance[i]
        net[4:] = mean_g[j]
        source = np.array([heat[i], mean_power[j]]*3)
        # Independent explicit midpoint propagation of pairwise energy flows.
        stage = rise
        for factor in (.5, 1.):
            power = source.copy()
            internal = np.diff(stage, axis=1)*[.02, 0., .01, .01, .01]
            power[:, :-1] += internal
            power[:, 1:] -= internal
            crossing = net*(stage[:, :2, None]-stage[:, None, 2:])
            power[:, :2] -= crossing.sum(axis=2)
            power[:, 2:] += crossing.sum(axis=1)
            stage = rise+factor*step*power/.01
        rise = stage
        ledger += step*source.sum(axis=1)
        if i+1 in (len(dt)//2, len(dt)):
            np.testing.assert_allclose(.01*rise.sum(axis=1), ledger, atol=1e-13, rtol=0)
            result.append(rise.copy())
    return np.array(result)


if __name__ == "__main__":
    print("fine/leg  bins/leg  resolved_mK  source_mean_mK  G_mean_mK  both_mean_mK"
          "  interaction_mK  max_solver_difference_uK")
    for n in (512, 2048, 8192):
        samples = sample(n)
        for bins in (1, 8, 32):
            fields = replay(*samples, bins)
            a, b, c, d, e, f = fields[0, :, -1]*1e3
            signals = np.array([c-a, d-b, e-a, f-b])
            computed = []
            for data in (driven(bins), exchanging(bins)):
                temp = np.array(solve(data)["thermal"]["history_K"])
                computed.append(temp[[bins, -1]]-300)
            error = abs(fields[:, [1, 5]]-np.stack(computed, axis=1)).max()
            print(n, bins, *signals, signals @ [1, -1, -1, 1], error*1e6)
