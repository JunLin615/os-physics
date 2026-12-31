import unittest
import numpy as np
from os_physics import instrument


class Angular(unittest.TestCase):
    def test_direct_plane_wave_sum(self):
        hit = dict(incident_direction=[0,0,1],incident_W=1.,jones_xyz=[[1,0],[0,0],[0,0]])
        profiles = np.zeros((2,2,3,2))
        profiles[:,0,0,0] = 1
        kw = dict(source="synthetic",profiles=profiles,pitch_m=[.4,.5],
                  wavelength_m=1.,finite=True,optical_offsets_m=[0,0])
        stage = dict(unitary=[[[1,0],[0,0]],[[0,0],[1,0]]],angular_m=[.75,0],walkoff_m=[[.1,-.2],[0,0]],padding=2)
        mask = dict(unitary=stage["unitary"],absorptance=np.full((2,2,3),.25),
                    reflectance=np.full((2,2,3),.5))
        first,last = instrument.grid_cascade([hit,dict(hit,incident_W=0)],[stage,mask],**kw)
        # Direct sum on 4 x 6 reciprocal points for a unit impulse.
        field = np.zeros((4,6,3),complex)
        for j in range(-2,2):
            for i in range(-3,3):
                u,v = i/2.4,j/2
                if u*u+v*v >= 1:
                    continue
                w = np.sqrt(1-u*u-v*v)
                vector = np.array([1-u*u,-u*v,-u*w])
                for y,x in np.ndindex(4,6):
                    phase = u*(x*.4-.1)+v*(y*.5+.2)+(w-1)*.75
                    field[y,x] += vector*np.exp(2j*np.pi*phase)/24
        power = np.sum(abs(field)**2,axis=-1)
        kept = power[:2,:3].sum()
        np.testing.assert_allclose(first["pixel_W"][0],power[:2,:3],atol=1e-14)
        self.assertAlmostEqual(first["escaped_W"][0],power.sum()-kept)
        self.assertAlmostEqual(first["cross_xyz_W"][0][0][2][2][0],
                               np.sum(abs(field[:2,:3,2])**2))
        self.assertGreater(first["nonpropagating_W"][0],0)
        self.assertGreater(first["parallel_W"][0],0)
        self.assertAlmostEqual(last["absorbed_W"][0],kept*.25)
        self.assertAlmostEqual(last["reflected_W"][0],kept*.5)
        self.assertAlmostEqual(last["balance_error_W"],0.)
        with self.assertRaisesRegex(ValueError,"padding"):
            instrument.grid_cascade([hit,dict(hit,incident_W=0)],[dict(stage,walkoff_m=[[2,0],[0,0]])],**kw)

    def test_subpixel_peak_and_energy(self):
        hit = dict(incident_direction=[0,0,1],incident_W=1.,jones_xyz=[[0,0],[1,0],[0,0]])
        profiles = np.zeros((2,1,4,2))
        profiles[:,0,1,0] = 1
        kw = dict(source="synthetic",profiles=profiles,pitch_m=[1.,1.],
                  wavelength_m=1.,finite=True,optical_offsets_m=[0,0])
        stage = dict(unitary=[[[1,0],[0,0]],[[0,0],[1,0]]],angular_m=[0,0],
                     walkoff_m=[[.5,0],[0,0]],padding=2,absorptance=np.full((2,1,4),.25))
        hits = [hit,dict(hit,incident_W=0.)]
        row, = instrument.grid_cascade(hits,[stage],exposure_s=2.,**kw)
        audit = row["angular_audit"][0]
        # Eight Fourier terms align at x=1.5, with nearest sample half a cell away.
        self.assertAlmostEqual(audit["sampled_peak_W"], (8*np.sin(np.pi/16))**-2)
        self.assertIn(audit["sampled_peak_yx"], ([0,1],[0,2]))
        self.assertIsNone(audit["continuous_peak_W"])
        self.assertAlmostEqual(audit["continuous_upper_W"],1.)
        self.assertAlmostEqual(audit["propagating_W"],1.)
        self.assertAlmostEqual(audit["outside_guard_W"],0.)
        self.assertEqual(audit["nyquist_sine_xy"],[.5,None])
        energy = row["energy"]
        self.assertAlmostEqual(energy["cumulative_absorbed_J"],audit["cropped_W"]*.5)
        self.assertAlmostEqual(energy["cumulative_escaped_J"]+energy["cumulative_absorbed_J"]
                               +sum(energy["port_J"]),2.)
        for bad in (0,-1,True,np.inf):
            with self.assertRaisesRegex(ValueError,"exposure_s"):
                instrument.grid_cascade(hits,[stage],exposure_s=bad,**kw)

    def test_angular_guard_and_flux(self):
        hit = dict(incident_direction=[0,0,1],incident_W=1.,jones_xyz=[[0,0],[1,0],[0,0]])
        profiles = np.zeros((2,1,4,2))
        profiles[:,0,1,0] = 1
        for padding in (2,4):
            size = 4*padding
            stage = dict(unitary=[[[1,0],[0,0]],[[0,0],[1,0]]],angular_m=[5,0],padding=padding)
            row, = instrument.grid_cascade([hit,dict(hit,incident_W=0.)],[stage],
                profiles=profiles,pitch_m=[1.,1.],wavelength_m=1.,finite=True,
                source="synthetic",optical_offsets_m=[0,0])
            audit = row["angular_audit"][0]
            # A delta launches equal power in each bin, including the negative Nyquist bin.
            x = np.arange(-size//2,size//2)/size
            np.testing.assert_allclose(audit["flux_xyz_W"],
                [x.mean(),0.,np.sqrt(1-x**2).mean()],atol=1e-14)
            self.assertAlmostEqual(audit["outside_guard_W"],3/8 if padding == 2 else 0.)
            self.assertAlmostEqual(row["balance_error_W"],0.)

    def test_normal_heat(self):
        from os_physics import mesh, quadratic_heat
        hit = dict(incident_direction=[0,0,1], incident_W=1., jones_xyz=[[0,0],[1,0],[0,0]])
        profiles = np.zeros((2,1,4,2))
        profiles[:,0,1,0] = 1.
        stage = dict(unitary=[[[1,0],[0,0]],[[0,0],[1,0]]], angular_m=[0.,0.], padding=2)
        row, = instrument.grid_cascade([hit, dict(hit, incident_W=0.)], [stage],
            profiles=profiles, pitch_m=[1.,1.], wavelength_m=1., finite=True,
            source="synthetic", optical_offsets_m=[0.,0.])
        # TE delta at x=1. E vanishes elsewhere. H at that point sums all cosines.
        expected = np.sqrt(1-(np.arange(-4,4)/8)**2).mean()
        audit = row["angular_audit"][0]
        np.testing.assert_allclose(audit["normal_pixel_W"], [[0,expected,0,0]], atol=1e-15)
        block = mesh.solve([1,1,1],[4,1,1],"lab")
        inputs = dict(nodes_m=block["nodes_m"], faces=block["faces"]["z-"],
                      origin_m=[0,0], exposure_s=2.)
        result = instrument.normal_absorber(row, 0, [[0,.5,0,0]], **inputs)
        self.assertAlmostEqual(result["absorbed_J"], expected)
        self.assertAlmostEqual(result["imbalance_J"], 0.)
        heat = quadratic_heat.solve(block["nodes_m"], block["tetrahedra"], [0]*6, [1.], 300.,
            fluxes=result["fluxes"], initial_K=300., times_s=[0.,2.], capacity_J_m3K=[1.])
        self.assertAlmostEqual(heat["history"][0]["storage_W"]*2, expected)
        audit["normal_pixel_W"][0][0] = -.01
        with self.assertRaisesRegex(ValueError, "backflow"):
            instrument.normal_absorber(row, 0, .5, **inputs)
