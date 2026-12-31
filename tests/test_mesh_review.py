import unittest
from tempfile import TemporaryDirectory
from pathlib import Path

from os_physics import frontier_store, mesh_review, examples


class Review(unittest.TestCase):
    def test_affine_hole(self):
        x = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
        y = [[0,0,0],[.25,.25,.25],[0,1,0],[0,0,2]]
        def mesh(nodes):
            return mesh_review._mesh(nodes,[[0,1,2,3]],[[a+b,1-c] for a,b,c in nodes])
        row = mesh_review._sample(mesh(x),mesh(y))
        self.assertEqual(row["unmapped"],[3])
        self.assertEqual(row["peak"]["norm"],0.)

    def test_shards(self):
        job = examples.load("analysis/bracket_frontier")
        job.update(meshes={"coarse":{},"other":{"shape":[8,2]}})
        fields = ["result/case/structure/nodes_m","result/case/structure/tetrahedra",
                  "result/fields/temperature_K"]
        with TemporaryDirectory() as root:
            paths = [Path(root)/str(i) for i in range(2)]
            for i,path in enumerate(paths):
                frontier_store.advance(path,source="synthetic",revision="v",
                    capture=dict.fromkeys(fields,25),shard=[i,i+1],**job)
            row = mesh_review.compare(*paths,indices=[0,1],field=fields[2],unit="K",frame="fixture")
            for key in ("on_left","on_right"):
                self.assertFalse(row[key]["unmapped"])
                self.assertGreater(row[key]["peak"]["norm"],0)
