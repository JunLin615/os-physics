from fractions import Fraction as Q
import unittest


from benchmarks.base_probe_cell_mass import request
from benchmarks.base_probe_channel_rotation import request as channels
from os_physics.base_probe_bins import _partition_grid
from os_physics.project import run


class DetectorGrid(unittest.TestCase):
    def test_exact_quarters(self):
        result = run(request(0), "base_history")["density_groups"]["pair"]
        pieces = result["response_partition"]["triangles"]
        self.assertEqual(sum(Q(p["area"]) for p in pieces), 1)
        n = result["response_partition"]["subdivisions"]
        trial = result["retained"]
        self.assertEqual(list(map(Q, trial["cell_mass"])), [Q(1, 4)]*4)
        mass = list(map(Q, trial["triangle_mass"]))
        for i, piece in enumerate(pieces):
            self.assertLessEqual(max(mass[i*n*n:(i+1)*n*n]), 5*Q(piece["area"])/n**2)
        self.assertGreater(trial["minimum_peak_m"][0], 0.)

    def test_clipped_absolute_replay(self):
        data = channels(-1000.)
        group = data["density_groups"]["pair"]
        group.update(rate_knots_ppm=[-1000., 0.], channel_rotation_knots_rad=[.002, .004],
                     response_cells=dict(u=[0, .25, 1], v=[0, 1],
                                         mass_bounds=[[[.2, .3]], [[.7, .8]]]))
        result = run(data, "base_history")["density_groups"]["pair"]["retained"]
        self.assertLess(result["minimum_peak_m"][1], 1.e-17)
        self.assertEqual(list(map(Q, result["cell_mass"])), [Q(1, 4), Q(3, 4)])
        self.assertEqual(result["rate_ppm"], -1000.)

    def test_reject_bad_grid(self):
        grid = dict(u=[0, 1], v=[0, 1], mass_bounds=[[[1, 1]]])
        for change in (dict(u=[0, .4, .4, 1]), dict(v=[.1, 1]), dict(mass_bounds=[[.5, 1]]),
                       dict(mass_bounds=[[[0, .9]]])):
            with self.assertRaises(ValueError):
                _partition_grid([], dict(grid, **change), 1)
