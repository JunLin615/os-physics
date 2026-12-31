from importlib.util import find_spec
from pathlib import Path
import sys
from unittest.mock import patch
import unittest
import numpy as np

from os_physics import facet_paths as paths, pupil_heat


class Paths(unittest.TestCase):
    def test_polarization(self):
        unitary = np.vstack([np.eye(2),1j*np.array([[0,1],[1,0]])])/np.sqrt(2)
        matrix = paths._ports(paths._pairs(unitary))
        d = np.array([.6,0,-.8])
        (_,r,a),(_,t,b) = paths._scatter(d,np.array([0.,1.,0.]),np.array([0.,0.,1.]),matrix)
        np.testing.assert_allclose(r,[.6,0,.8])
        np.testing.assert_allclose(a,[0,1/np.sqrt(2),0])
        np.testing.assert_allclose(b,1j*np.array([.8,0,.6])/np.sqrt(2))
        self.assertAlmostEqual(paths._power(a)+paths._power(b),1.)
        with self.assertRaises(ValueError):
            paths._ports(paths._pairs(unitary*1.01))

    def test_lossless(self):
        w = [.1,.15,.75]
        a = np.array([[1,1j],[-1j,2],[0,0]])
        modes = pupil_heat.change_basis(a,w)
        np.testing.assert_allclose(modes[0],np.sqrt(w)@a)
        np.testing.assert_allclose(pupil_heat.change_basis(modes,w),a,atol=1e-15)
        self.assertAlmostEqual(paths._power(a),paths._power(modes))

    @unittest.skipUnless(find_spec("shapely"),"optional geometry")
    def test_quadratic(self):
        # Mean x^2 over a unit right triangle is 1/6.
        faces = [[0,1,2]]
        probes = []
        pupil_heat.deposit([[0,0,0],[1,0,0],[0,1,0]],faces,[.5,.5,0],[[1,0,0],[0,1,0]],
                           [1,1],np.ones((1,1)),1,probes=probes)
        heat = dict(temperature_K=[300,301,300],mid_edges=[[0,1],[0,2],[1,2]],
                    mid_temperature_K=[300.25,300,300.25])
        result = pupil_heat.mean_temperature(heat,faces,probes,(1,1))
        self.assertAlmostEqual(result[0][0],300+1/6)

    @unittest.skipUnless(all(find_spec("os_"+k) for k in ("mech","render","photonics","optics")),
                         "optional assembly and optics")
    def test_branches(self):
        with patch.object(sys,"path",[str(Path(__file__).resolve().parents[1]/"benchmarks"),*sys.path]):
            from benchmarks.facet_paths import example
        job = example()
        job["max_hits"] = 2
        r = paths.solve(**job)
        self.assertEqual([v["instance"] for v in r["visits"]],["fixed","slide","fixed"])
        self.assertAlmostEqual(r["absorbed_W"],.0002*(1-.89**2),15)
        self.assertAlmostEqual(r["truncated_W"],.0002*.89**2,15)
        for solution in r["solutions"].values():
            self.assertLess(abs(solution["mapping_error_W"]),1e-15)

    @unittest.skipUnless(all(find_spec(k) for k in ("os_mech","os_render","os_photonics","os_optics","shapely")),
                         "optional pupil engines")
    def test_return_modes(self):
        with patch.object(sys,"path",[str(Path(__file__).resolve().parents[1]/"benchmarks"),*sys.path]):
            from benchmarks.pupil_train import returns
        from os_physics.pupil_train import solve
        job = returns()
        for station in (job["first"],job["following"][0]["station"]):
            station.update(coherent_cells=True,retain_modes=True)
        result = solve(**job)
        self.assertTrue(result["feedback"]["converged"])
        for stage in result["stations"]:
            screen = stage["screen"]
            for row in screen["cell_modes"]:
                y,x = row["pixel"]
                np.testing.assert_allclose(row["xy"][0],
                    [screen["plane"][k][y][x] for k in ("ex","ey")],atol=1e-14)
                self.assertGreater(screen["visible_mean_P2_K"][y][x],300)

    def test_periodic_gap(self):
        # Alternating samples form the Nyquist mode. It accumulates -pi/2
        # relative to the constant field in a gap of 2 pitch^2 / wavelength.
        grid = dict(axes=[[1,0,0],[0,1,0]],center_m=[0,0,0],pitch_m=[1,1],
                    gap_m=200,xy_sqrt_W=[[[[1,0],[1,0]],[[1,0],[-1,0]]]])
        rays,gap = paths._bundle(grid,.01)
        self.assertAlmostEqual(gap["input_W"],gap["output_W"])
        np.testing.assert_allclose(np.array(gap["xy_sqrt_W"])[0,:,1,1],[-1,1])
        np.testing.assert_allclose(rays[1]["origin_m"],[.5,0,200])
        ray = dict(direction=[0,0,1],limited=False,origin_m=[0,0,0],
                   field_sqrt_W=[[1,0],[0,0],[0,0]])
        other = dict(ray,origin_m=[0,0,.5])
        detector = dict(axes=grid["axes"],shape=[1,1],pitch_m=[1,1],center_m=[0,0,1])
        r = paths._receiver([ray,other],detector,1.)
        self.assertEqual(r["incoherent_W"],2.)
        self.assertLess(r["coherent_proxy_W"],1e-29)

    @unittest.skipUnless(all(find_spec("os_"+k) for k in ("mech","render","photonics","optics")),
                         "optional assembly and optics")
    def test_hot_bundle(self):
        with patch.object(sys,"path",[str(Path(__file__).resolve().parents[1]/"benchmarks"),*sys.path]):
            from benchmarks.hot_paths import job
            result = paths.solve(**job())
        self.assertTrue(result["feedback"]["converged"])
        history = result["feedback"]["history"]
        self.assertGreater(result["absorbed_W"],history[0]["absorbed_W"])
        self.assertAlmostEqual(result["launched_W"],.0002,15)
        self.assertLess(abs(result["balance_W"]),1e-15)
        for solution in result["solutions"].values():
            self.assertLess(abs(solution["mapping_error_W"]),1e-15)
        def slope(row):
            near,far = [row["receivers"][k]["centroid_m"][1] for k in ("near","far")]
            return (far-near)/.02
        self.assertGreater(abs(slope(result)-slope(history[0])),1e-10)

    @unittest.skipUnless(find_spec("os_photonics"),"optional vector propagation")
    def test_quadrature_gap(self):
        from os_photonics.finite_aperture import solve
        from os_physics.pupil_train import modal_gap
        plane = dict(ex=[[[1,0]]],ey=[[[0,1]]],wavelength_nm=500,
                     field_unit_v_m=10.,dx_nm=1000,dy_nm=1000)
        spec = dict(source="synthetic",origin_nm=[0,0],target_origin_nm=[-300,-100],
                    shape=[2,3],dx_nm=300,dy_nm=200,gap_nm=5000)
        direct = solve(plane=plane,subcells=2,**spec)
        cell = dict(offset_nm=[[x,y] for y in (-250,250) for x in (-250,250)],
                    weights=[.25]*4+[0.],xy=paths._pairs(np.array([[1,1j]]+[[0,0]]*4)))
        wave = modal_gap(dict(plane=plane,cell_modes=[cell]),**spec)
        np.testing.assert_allclose(wave["flux_z_W_m2"],direct["flux_z_W_m2"],rtol=1e-13)
        np.testing.assert_allclose(wave["plane"]["ex"],direct["plane"]["ex"],atol=1e-14)
        rays = paths.wave_rays(wave,[0,0,0],[[1,0,0],[0,1,0]])
        self.assertAlmostEqual(sum(paths._power(paths._complex(r["field_sqrt_W"],(3,)))
                                   for r in rays)/(np.sum(wave["flux_z_W_m2"])*6e-14),1.)
        cell["xy"][1][0][0] = .5
        mixed = modal_gap(dict(plane=plane,cell_modes=[cell]),**spec)
        self.assertFalse(np.allclose(mixed["flux_z_W_m2"],wave["flux_z_W_m2"]))

    def test_registered_overlay(self):
        # Plane wave with s polarization, S=(.6,0,.8). Half overlap
        # with an inverted copy cancels exactly on the middle strip.
        def wave(sign):
            def cell(a):
                return [[[sign*a,0]]]
            plane = dict(ex=cell(0),ey=cell(1),field_unit_v_m=2,
                         dx_nm=1e9,dy_nm=1e9,wavelength_nm=500)
            return dict(plane=plane,ez_V_m=cell(0),flux_z_W_m2=[[.8]],
                        H_A_m=dict(x=cell(-.8),y=cell(0),z=cell(.6)))
        first = dict(wave=wave(1),offset_m=[0,0])
        second = dict(wave=wave(-1),offset_m=[.5,0])
        def launch():
            return paths.coherent_launch([first,second],[0,0,0],[[1,0,0],[0,1,0]],2,5e-7,12)
        rays,r = launch()
        self.assertEqual(r["samples"],8)
        self.assertAlmostEqual(r["interference_W"],-.8)
        self.assertAlmostEqual(r["combined_W"],.8)
        x2 = 0.
        for ray in rays:
            np.testing.assert_allclose(ray["direction"],[.6,0,.8])
            x2 += ray["origin_m"][0]**2*paths._power(paths._complex(ray["field_sqrt_W"],(3,)))
        self.assertAlmostEqual(x2,.8*(.5**3+1-.5**3)/3)
        second.update(phase_rad=np.pi)
        self.assertAlmostEqual(launch()[1]["combined_W"],2.4)
        second["wave"]["flux_z_W_m2"] = [[1]]
        with self.assertRaisesRegex(ValueError,"disagree"):
            launch()

    def test_joint_budget(self):
        job = dict(coherent=dict(order=1),feedback=dict(iterations=4))
        levels = [dict(order=i,max_hits=i+1,ray_budget=100) for i in range(1,5)]
        def check(limit):
            return paths.refine(job,levels=levels,truncated_W=.1,change_W=0,
                                change_m=limit,change_K=0)["refinement"]
        def response(**data):
            n = data["coherent"]["order"]
            return dict(queries=5,solutions={},feedback=dict(converged=True),
                escaped_W=0,absorbed_W=1,truncated_W=.2 if n==1 else .05,
                receivers=dict(a=dict(centroid_m=[n,0],incoherent_pixels_W=[[1]])))
        with patch.object(paths,"solve",response):
            self.assertFalse(check(.5)["converged"])
            report = check(1)
            self.assertTrue(report["converged"])
            self.assertEqual(len(report["history"]),3)
            levels[1]["order"] = 1
            with self.assertRaises(ValueError):
                check(1)

    def test_shadow_edge(self):
        def cell(a):
            return [[[a,0]]]
        wave = dict(plane=dict(ex=cell(1),ey=cell(0),field_unit_v_m=2,
                        dx_nm=1e9,dy_nm=1e9,wavelength_nm=500),
                    ez_V_m=cell(0),flux_z_W_m2=[[1]],
                    H_A_m=dict(x=cell(0),y=cell(1),z=cell(0)))
        def run(budget):
            return paths.coherent_launch([dict(wave=wave,offset_m=[0,0])],
                [0,0,0],[[1,0,0],[0,1,0]],1,5e-7,100,
                first_hit=lambda p,d:p[0]<.13,levels=4,probe_budget=budget)
        rays,audit = run(500)
        self.assertEqual(len(rays),46)
        self.assertAlmostEqual(audit["shadow"]["mixed_W"],1/16)
        power = [paths._power(paths._complex(r["field_sqrt_W"],(3,))) for r in rays]
        self.assertAlmostEqual(sum(power),1)
        self.assertAlmostEqual(sum(w for r,w in zip(rays,power) if r["origin_m"][0]<.13),.625)
        self.assertAlmostEqual(run(5)[1]["shadow"]["unchecked_W"],1)

    def test_return_shadow(self):
        # Every incident sample meets the same splitter at z=1. Only
        # reflected rays left of x=.13 encounter a second object at z=-1.
        def intersect(x,d):
            if d[2]>0 and x[2]<1:
                return dict(id="splitter",mesh_point_mm=[1000*x[0],1000*x[1],1000],
                            normal=[0,0,1])
            if d[2]<0 and x[0]<.13:
                self.assertLess(x[2],1)
                return dict(id="return",mesh_point_mm=[1000*x[0],1000*x[1],-1000],
                            normal=[0,0,1])

        def label(p,d):
            return paths._probe_trace(p,d,["","R","T"],1e-8,intersect)

        def cell(a):
            return [[[a,0]]]
        wave = dict(plane=dict(ex=cell(1),ey=cell(0),field_unit_v_m=2,
                        dx_nm=1e9,dy_nm=1e9,wavelength_nm=500),
                    ez_V_m=cell(0),flux_z_W_m2=[[1]],
                    H_A_m=dict(x=cell(0),y=cell(1),z=cell(0)))
        args = ([dict(wave=wave,offset_m=[0,0])],[0,0,0],[[1,0,0],[0,1,0]],1,5e-7,100)
        rays,audit = paths.coherent_launch(*args,first_hit=label,levels=4,probe_budget=500)
        power = sum(paths._power(paths._complex(r["field_sqrt_W"],(3,))) for r in rays
                    if r["origin_m"][0]<.13)
        self.assertAlmostEqual(power,.625)
        self.assertAlmostEqual(audit["shadow"]["mixed_W"],.0625)
        rays,_ = paths.coherent_launch(*args,first_hit=lambda p,d:True,
                                        levels=4,min_levels=2,probe_budget=105)
        self.assertEqual(len(rays),16)
