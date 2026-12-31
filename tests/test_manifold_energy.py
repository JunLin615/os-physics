"""Layer pressure, independent hydraulic heating and whole-system balance."""
import unittest
from os_physics import parallel_cycle
from test_manifold_bypass import vented


def recovery():
    job = vented()
    header = job["manifold"]
    header["reservoirs"][0].update(expansion_per_K=.001,density_reference_K=300.)
    header.update(loss_to_liner=[[.25,0,0,.25,0,0],[0,1,0,0,0,0],[0,0,0,0,.75,0]])
    return job


class Energy(unittest.TestCase):
    def test_stroke_integral(self):
        job = recovery()
        previous = job["manifold"]["reservoirs"][0]
        for row in parallel_cycle.solve(**job)["steps"]:
            tank = row["reservoirs"][0]
            def hydro(v):
                # Lower layer and feed leg, then the variable upper column.
                low = 1-.001*(previous["lower_K"]-300)
                high = 1-.001*(previous["upper_K"]-300)
                return 1e4*(low*(-.1+.05)+high*(v-5e-6)/1e-4)
            v,u = previous["liquid_m3"],tank["liquid_m3"]
            work = (v-u)*(hydro(v)+hydro(u))*.5 if previous["wet"] else 0.
            self.assertAlmostEqual(row["pressure_budget"][0]["gravity_out_J"],work,14)
            if previous["wet"]:
                pump = job["manifold"]["commands"][row["command"]]["pump_Pa"][0]
                self.assertAlmostEqual(row["head_Pa"][0],previous["gas_Pa"]+hydro(v)+pump,8)
            self.assertAlmostEqual(row["system_error_J"],0.,8)
            self.assertAlmostEqual(row["thermal_error_J"],0.,8)
            self.assertAlmostEqual(row["rejected_J"],row["header_J"]*.5+
                                   row["branches"][1]["resistance_J"]*.25,14)
            previous = tank

    def test_insulated_liners(self):
        job = recovery()
        for a in job["lines"]:
            a.update(h_W_m2K=[0.]*3)
        job["solid"]["links"] = [[0,1,1.]]
        job["solid"]["power_W"] = [[0.]*144]*2
        before = sum([a["wall_K"] for a in job["lines"]],[])
        capacities = sum([a["wall_capacity_J_K"] for a in job["lines"]],[])
        for row in parallel_cycle.solve(**job)["steps"]:
            after = [s["wall_K"] for b in row["branches"] for s in b["segments"]]
            a,b = row["branches"]
            h = row["header_J"]/4
            expected = [h,a["resistance_J"],0.,h,.75*b["resistance_J"],0.]
            for x,y,c,q in zip(before,after,capacities,expected):
                self.assertAlmostEqual((y-x)*c,q,11)
            before = after
        job["manifold"]["loss_to_liner"][0][0] = .9
        with self.assertRaisesRegex(ValueError,"loss_to_liner"):
            parallel_cycle.solve(**job)
