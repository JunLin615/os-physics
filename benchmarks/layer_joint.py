"""Common interface and arbitrary temperature errors on one hot rod."""
from fractions import Fraction as Q
import json

from os_physics.monitor_bracket import _round
from .layer_contrast import combine
from .layer_exact_work import exact_trials, root_upper
from .layer_interface import LAWS, control_hull, trial_profiles


def thermal_norm(offset_um):
    """Squared eigenstrain energy per kelvin squared at signed offset."""
    return sum((10000+(1-2*i)*Q(offset_um))*Q(3*E*(1+i)**2, 10**20)/(1-2*nu)
               for i, (E, nu) in enumerate(LAWS))


def joint(data, tolerance_um, error_mK):
    if error_mK < 0:
        raise ValueError("negative temperature tolerance")
    center, a, b, lift = control_hull(data, tolerance_um).T
    radius = root_upper(max(a)*max(b)/4)
    thermal = max(thermal_norm(x) for x in (-tolerance_um, tolerance_um))
    rate = root_upper(max(lift)*thermal)
    total = radius+rate*Q(error_mK)/1000
    return dict(interface_um=tolerance_um, error_mK=error_mK,
                sensitivity_Pa_K=_round(rate*1440000),
                limits_Pa=[_round((min(center)-total)*1440000, -1),
                           _round((max(center)+total)*1440000)])


def profiles(rates):
    def trial(single):
        return combine({s: exact_trials(True, True, s, single) for s in rates}, rates)
    return trial_profiles(*trial(False), local=trial(True)[1])


if __name__ == "__main__":
    for contrast in (False, True):
        data = profiles({(1, 1): 1, (1, 2): -1} if contrast else {(1, 1): 1})
        for u, e in ((0, 0), (0, 10), (1, 1), (10, 1), (100, 10), (1000, 10)):
            print(json.dumps(dict(contrast=contrast, **joint(data, u, e)),
                             allow_nan=False), flush=True)
