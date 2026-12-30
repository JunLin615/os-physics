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


class AsymmetricGrid(unittest.TestCase):
    def test_nonuniform_native_fit(self):
        data = request(asymmetric=True)
        for p in data["relative_probes"].values():
            p["delay_knots_s"] = [0., 25.e-6]
        trial = run(data, "base_history")["density_groups"]["pair"]["retained"]
        self.assertEqual(list(map(Q, trial["cell_mass"])), [Q(7, 10), Q(3, 10)])
        self.assertLessEqual(sum(v*v for v in trial["centroid_offset_m"]), .001**2)

    def test_discretization_and_cap(self):
        import numpy as np
        from os_physics.base_probe_vector import _trial
        areas = [Q(1, 2)]*2
        bins = [([0], Q(3, 4), Q(3, 4)), ([1], Q(1, 4), Q(1, 4))]
        args = np.ones((2, 1, 1)), areas
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            _trial(*args, Q(1), 2, None, None, bins=bins)
        with self.assertRaisesRegex(ArithmeticError, "centroid unresolved"):
            _trial(*args, Q(2), 2, np.array([[-1.], [1.]]), .1, bins=bins)

    def test_continuous_exclusion(self):
        data = request(asymmetric=True)
        for p in data["relative_probes"].values():
            p.update(density_cap=2., density_subdivisions=1, delay_knots_s=[0., 25.e-6])
        # At cap 2, place the left mass .7 nearest the centre and
        # the right mass .3 at the far edge. Max centroid is
        # .7*(-3.5)+.3*8.5 = .1 mm. A stronger 90/10 bias
        # gives -.9*4.5+.1*9.5 = -3.1 mm, outside a 1 mm disk.
        data["density_groups"]["pair"]["response_cells"]["mass_bounds"] = [
            [["9/10", "9/10"]], [["1/10", "1/10"]]]
        with self.assertRaisesRegex(ValueError, "exclude"):
            run(data, "base_history")
