import json
from pathlib import Path
from unittest import TestCase

from os_physics import solve


class ElasticEnergy(TestCase):
    def test_stop(self):
        case = json.loads((Path(__file__).parents[1]/"examples/stop.json").read_text())
        for order in (1,2):
            state = solve(dict(case,order=order))["fields"]["structure"]
            report = state["elastic_energy"]
            load = 1.4e-6/(1/5e8+.36/3.5e8)
            self.assertAlmostEqual(report["solid_J"],(.6*load)**2/7e8,places=13)
            self.assertAlmostEqual(report["total_J"],.5*load*1.4e-6,places=13)
            work = report["virtual_work_J"]
            self.assertAlmostEqual(work["springs"],-load*(load/5e8+1e-6),places=13)
            self.assertLess(abs(work["imbalance"]),1e-14)

    def test_quintic_density(self):
        mat = dict(E_Pa=1e6,nu=0,alpha_per_K=0,
                   alpha_law=dict(slope_per_K2=2e-6,range_delta_K=[0,10]),
                   stiffness_law=dict(slope_per_K=.05,range_delta_K=[0,10]))
        case = dict(kind="solid",frame="bench",fixed=list(range(12)),energy_audit=True,
                    nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],materials=[mat],material_ids=[0],
                    delta_K=[0,10,0,0],tetrahedra=[[0,1,2,3]])
        # Density 3/2 E (1+.5x) (1e-4 x²)². Integrate x^n over the unit simplex.
        for order in (1,2):
            result = solve(dict(case,order=order))["elastic_energy"]
            self.assertAlmostEqual(result["solid_J"],.015*(1/210+.5/336),places=15)
            self.assertAlmostEqual(result["virtual_work_J"]["internal"],0,places=15)

    def test_body_and_surface(self):
        case = json.loads((Path(__file__).parents[1]/"examples/parts.json").read_text())
        for mat in case["materials"].values():
            mat["rho_kg_m3"] = 2000
        case["anchors"]["support"].update(fixed_axes=[],displacement_m=[1e-6,0,0])
        case["anchors"]["pull"]["foundation"] = dict(stiffness_N_m3=5e10)
        for order in (1,2):
            state = solve(dict(case,order=order,energy_audit=True,gravity_m_s2=[0,0,-10]))["fields"]
            work = state["elastic_energy"]["virtual_work_J"]
            self.assertLess(abs(work["imbalance"]),1e-14)
            self.assertNotEqual(work["constraints"],0.)
            self.assertAlmostEqual(work["springs"],-2*state["foundation_energy_J"],places=15)

    def test_work_on_release(self):
        from benchmarks.stop_cycle import cycle
        case = cycle(0,0)
        case["thermal"]["snapshot_indices"] = [2,3,1]
        loading,release = solve(case)["fields"]["mechanical_intervals"]
        # 4 K leaves 40 nm clearance. A trapezoid counts this unloaded travel.
        force = 1.4e-6/(1/5e8+.36/3.5e8)
        for sign,row in [(1,loading),(-1,release)]:
            stop = row["stops"][0]
            self.assertAlmostEqual(stop["endpoint_error_J"],-sign*.5*force*4e-8,places=13)
            self.assertAlmostEqual(stop["switched_area_m2"],1e-4,places=13)
            self.assertAlmostEqual(row["material_contribution_J"],sign*.5*force*1.4e-6,places=13)
        del case["anchors"]["right"]["stop"]["gap_m"]
        for row in solve(case)["fields"]["mechanical_intervals"]:
            self.assertAlmostEqual(row["stops"][0]["endpoint_error_J"],0,places=14)

    def test_load_work(self):
        from benchmarks.stop_cycle import cycle
        case = cycle(0,0)
        end = case["anchors"]["right"]
        del end["stop"]
        end.update(foundation=dict(normal_N_m3=1e12,tangent_N_m3=0.),traction_Pa=[1e5,0,0])
        row = solve(case)["fields"]["mechanical_intervals"][0]
        # Constant traction 10 N, bar and support in parallel at driven end.
        dx = 4*2e-5*.02*3.5/4.5
        self.assertAlmostEqual(row["applied_work_J"],10*dx,places=13)
        self.assertAlmostEqual(row["foundation_work_J"],-1e8*dx*(10/4.5e8+.5*dx),places=13)
