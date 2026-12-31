import json
import unittest
from tempfile import TemporaryDirectory

from os_physics import solid_loop
from test_shell_channel import bend


def channel():
    job = bend()
    for patch in job["jackets"]:
        del patch["node"]
    job.update(shell_segments={"base":[dict(node=i,cells=cells)
                                      for i,cells in enumerate([[33,32],[31],[36,41]])]})
    job["network"].update(initial_K=[300]*3,capacity_J_K=[None]*3)
    job["cooling"]["branches"][0]["nodes"] = [0,1,2]
    return job


class Segment(unittest.TestCase):
    def test_capacity(self):
        job = channel()
        result = solid_loop.solve(**job)
        json.dumps(result,allow_nan=False)
        audit = result["jacket_audit"]["base"]
        self.assertAlmostEqual(audit["unassigned_m3"],0,18)
        for row,v,a in zip(audit["segments"],[1.5,1,1.5],[7,4,7]):
            self.assertAlmostEqual(row["volume_m3"],v*1e-6,18)
            self.assertAlmostEqual(row["capacity_J_K"],v*4,12)
            self.assertAlmostEqual(row["wall_m2"],a*1e-4,15)
        for i,step in enumerate(result["steps"]):
            rows = step["cooling"]["shell_segments"]
            self.assertEqual([r["node"] for r in rows],[0,1,2] if i==0 else [2,1,0])
            dt = step["thermal"]["times_s"][-1]
            inlet = 300 if i==0 else 299
            for row in rows:
                self.assertAlmostEqual(row["inlet_K"],inlet)
                self.assertAlmostEqual(row["flow_m3_s"],2.5e-7*(1 if i==0 else -1),16)
                self.assertAlmostEqual(row["other_net_J"],0,10)
                inlet = row["temperature_K"]
            self.assertAlmostEqual(sum(r["wall_J"] for r in rows),
                                   dt*sum(step["thermal"]["patch_W"]),12)
        with TemporaryDirectory() as d:
            args = dict(revision="test",source="synthetic")
            solid_loop.stream(d+"/data",job,budget=1,**args)
            end = solid_loop.stream(d+"/data",job,resume=True,**args)
            self.assertEqual(end["temperature_K"],result["temperature_K"])

    def test_invalid(self):
        job = channel()
        job["network"]["capacity_J_K"][0] = 1
        with self.assertRaisesRegex(ValueError,"null capacity"):
            solid_loop.solve(**job)
        job = channel()
        job["shell_segments"]["base"][0]["cells"].remove(33)
        with self.assertRaisesRegex(ValueError,"every resolved"):
            solid_loop.solve(**job)
        job = channel()
        job["cooling"]["branches"][0]["nodes"] = [0,2,1]
        with self.assertRaisesRegex(ValueError,"shared liquid opening"):
            solid_loop.solve(**job)

    def test_split_and_reverse(self):
        # Center cell feeds the two arms, then mixes both returns.
        job = channel()
        c = job["cooling"]
        c["branches"] = [dict(a=a,b=b,nodes=[i],resistance_Pa_s_m3=r*1e9)
                         for i,a,b,r in [(1,"inlet","mid",1),(0,"mid","outlet",2),
                                         (2,"mid","outlet",1)]]
        result = solid_loop.solve(**job)
        for i,step in enumerate(result["steps"]):
            rows = {r["node"]:r for r in step["cooling"]["shell_segments"]}
            for node,q in enumerate([2e-7,6e-7,4e-7]):
                self.assertAlmostEqual(rows[node]["flow_m3_s"],q*(1 if i==0 else -1),16)
                self.assertAlmostEqual(rows[node]["other_net_J"],0,10)
            if i:
                self.assertAlmostEqual(rows[1]["inlet_K"],
                    (rows[0]["temperature_K"]+2*rows[2]["temperature_K"])/3,8)
