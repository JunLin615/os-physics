"""A short return to the same partner between uniform time probes."""
import unittest

from os_physics import event_pulse,solid_pulse
from os_physics._stage_windows import audit
from test_pulse_layers import hidden


def narrow(offset=-2.347e-5):
    job = hidden()
    job["segments"][0]["loads_N"][12][2] = -21300.
    p = job["preload"]
    p["displacement_m"][12:16] = [[-2.,0.,offset]]*4
    p["effective_gap_m"][3:6] = [-.01-offset]*3
    p["pressure_Pa"][3:6] = [120.+12000*offset]*3
    return job


def command():
    job = narrow()
    segment, = job.pop("segments")
    segment.update(sweep_fraction=.5,sweep_curve="partners")
    initial = job.pop("initial")
    return dict(model=job,segments=[segment],initial=initial,max_step_s=1e-4,
                tolerance_s=1e-8,max_substeps=16)


class DepthTurns(unittest.TestCase):
    def test_interior(self):
        job = narrow()
        coarse, = solid_pulse.solve(**job)["steps"]
        self.assertEqual(coarse["stops"]["changed"],[])
        _, cut = audit(job,[coarse],1e-8,16)
        # Initial speed 1 m/s. Reconstruct the quadratic from the terminal speed.
        acceleration = (coarse["velocity_m_s"][12][2]-1.)/1e-4
        self.assertAlmostEqual(cut,-1/acceleration,14)
        def depth(t):
            return t+.5*acceleration*t*t-2.347e-5
        self.assertLess(max(depth(i*1e-4/16) for i in range(17)),0.)
        self.assertGreater(depth(cut),0.)

    def test_hidden(self):
        job = narrow(-2.36e-5)
        coarse, = solid_pulse.solve(**job)["steps"]
        self.assertIsNone(audit(job,[coarse],1e-8,16)[1])

    def test_resolved(self):
        step, = event_pulse.solve(**command())["steps"]
        first,last = step["events"]
        for event in (first,last):
            a,b = event["bracket_s"]
            self.assertLessEqual(b-a,1e-8)
        self.assertTrue(4.4e-5<first["bracket_s"][0]<4.7e-5<last["bracket_s"][1]<5e-5)
