import unittest
import sqlite3
from itertools import combinations
from tempfile import TemporaryDirectory
from pathlib import Path

from os_physics import frontier_store, mesh_review, examples


class Review(unittest.TestCase):
    def test_affine_hole(self):
        x = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
        y = [[0,0,0],[.25,.25,.25],[0,1,0],[0,0,2]]
        def mesh(nodes):
            db = sqlite3.connect("")
            self.addCleanup(db.close)
            mesh_review._build(db,nodes,[[0,1,2,3]],[[a+b,1-c] for a,b,c in nodes],"nodes")
            return db
        row = mesh_review._sample(mesh(x),mesh(y),1)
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

    def test_quadratic(self):
        def mesh(h):
            db = sqlite3.connect("")
            self.addCleanup(db.close)
            nodes = [[0,0,0],[h,0,0],[0,h,0],[0,0,h]]
            edges = list(combinations(range(4),2))[::-1]
            mids = [((nodes[i][0]+nodes[j][0])/2)**2 for i,j in edges]
            mesh_review._build(db,nodes,[[0,1,2,3]],[0,h*h,0,0],"p2",edges,mids)
            return db
        a,b = mesh(1),mesh(.5)
        row = mesh_review._sample(a,b,0)
        self.assertEqual((row["mapped"],row["peak"]["norm"]),(10,0.))
        row = mesh_review._sample(b,a,1)
        self.assertEqual((row["unmapped_count"],len(row["unmapped"])),(6,1))

    def test_hole_between_matched_vertices(self):
        nodes = [[0,0,0],[1,0,0],[0,1,0],[0,0,1],[.25,.25,.25]]
        def mesh(t,v):
            db = sqlite3.connect("")
            self.addCleanup(db.close)
            mesh_review._build(db,nodes,t,[v]*len(t),"cells")
            return db
        cells = [[*t,4] for t in combinations(range(4),3)]
        a,b = mesh(cells[:-1],2),mesh(cells,5)
        r = mesh_review._volume(a,b,True)
        self.assertAlmostEqual(r["target_minus_overlap_m3"],1/24)
        self.assertAlmostEqual(r["mean_norm"],3)
        self.assertEqual(r["peak"]["target_minus_source"],[3])
        self.assertAlmostEqual(mesh_review._volume(b,a,True)["target_minus_overlap_m3"],0)
