import unittest
import numpy as np

from os_physics.field_store import transfer_cells


class Projection(unittest.TestCase):
    def setUp(self):
        self.mesh = dict(frame="lab", nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
                         tetrahedra=[[0,1,2,3]])
        self.split = dict(self.mesh, nodes_m=self.mesh["nodes_m"]+[[.5,0,0]],
                          tetrahedra=[[0,4,2,3],[4,1,2,3]])
        self.field = dict(mesh=self.mesh, unit="W/m3", name="heat", values=[0,12,0,0])

    def test_linear_and_reverse(self):
        r = transfer_cells(self.field, self.split, location="nodes")
        np.testing.assert_allclose(r["values"], [1.5,4.5])
        self.assertAlmostEqual(r["overlap_integral"], .5)
        back = transfer_cells(r, self.mesh, location="cells")
        np.testing.assert_allclose(back["values"], [3])
        self.assertFalse(back["incomplete_source"])

    def test_cross_cut(self):
        target = dict(self.split, nodes_m=self.mesh["nodes_m"]+[[0,.5,0]],
                      tetrahedra=[[0,1,4,3],[4,1,2,3]])
        field = dict(self.field, mesh=self.split, values=[[1,-1],[4,2]])
        r = transfer_cells(field, target, location="cells")
        # In xy the two small triangles cut at x=y=1/3. Lower target
        # receives 1/3 of its volume from the high-x source half.
        np.testing.assert_allclose(r["values"], [[2,0],[3,1]], atol=1e-14)
        np.testing.assert_allclose(r["unmapped_integral"], [0,0], atol=1e-14)

    def test_partial(self):
        half = dict(self.split, tetrahedra=self.split["tetrahedra"][:1])
        r = transfer_cells(self.field, half, location="nodes")
        self.assertEqual(r["incomplete_source"], [0])
        self.assertAlmostEqual(r["unmapped_integral"], .375)
        back = transfer_cells(r, self.mesh, location="cells")
        self.assertEqual(back["values"], [None])
        self.assertEqual(back["incomplete_target"], [0])
        self.assertAlmostEqual(back["overlap_by_cell"][0], .125)

    def test_invalid(self):
        for mesh in [dict(self.mesh, frame="part"),
                     dict(self.split, tetrahedra=self.split["tetrahedra"]+[[0,1,2,3]]),
                     dict(self.split, tetrahedra=[[0,1,2,4]])]:
            with self.assertRaises(ValueError):
                transfer_cells(self.field, mesh, location="nodes")

    def test_affine_projection_and_partial_refusal(self):
        r = transfer_cells(self.field, self.split, location="nodes", nodal=True)
        np.testing.assert_allclose(r["values"], [0,12,0,0,6], atol=1e-13)
        self.assertAlmostEqual(r["projected_integral"], .5)
        half = dict(self.split, tetrahedra=self.split["tetrahedra"][:1])
        with self.assertRaisesRegex(ValueError, "complete"):
            transfer_cells(dict(self.field, mesh=half, values=[1]), self.mesh,
                           location="cells", nodal=True)

    def test_discontinuous_load_moments(self):
        target = dict(self.split, nodes_m=self.mesh["nodes_m"]+[[0,.5,0]],
                      tetrahedra=[[0,1,4,3],[4,1,2,3]])
        field = dict(self.field, mesh=self.split, values=[[1,-1],[4,2]])
        r = transfer_cells(field, target, location="cells", nodal=True)
        centers = np.array(self.split["nodes_m"])[self.split["tetrahedra"]].mean(axis=1)
        expected = centers.T @ field["values"]/12
        np.testing.assert_allclose(np.array(target["nodes_m"]).T @ r["nodal_integrals"],
                                   expected, atol=1e-14)
        np.testing.assert_allclose(r["projected_integral"], [5/12,1/12])

    def test_tree_matches_scan(self):
        from os_physics.field_store import _box_index
        rng = np.random.default_rng(84)
        lo = rng.random((203,3))
        hi = lo+rng.random(lo.shape)/4
        query = _box_index(lo, hi)
        for low in rng.random((25,3)):
            ids = np.flatnonzero(((hi > low) & (lo < low+.2)).all(axis=1))
            self.assertEqual(query(low, low+.2), ids.tolist())

    def test_nonnegative_step(self):
        target = dict(self.split, nodes_m=self.mesh["nodes_m"]+[[0,.5,0]],
                      tetrahedra=[[0,1,4,3],[4,1,2,3]])
        field = dict(self.field, mesh=self.split, values=[[1,0],[3,0]])
        for mode in ("total", "moments"):
            r = transfer_cells(field, target, location="cells", nodal=True, nonnegative=mode)
            self.assertGreaterEqual(np.min(r["values"]), 0.)
            np.testing.assert_allclose(r["projected_integral"], [1/3,0])
            if mode == "moments":
                np.testing.assert_allclose(r["projected_first_moment"], r["overlap_first_moment"])

    def test_unrepresentable_centroid(self):
        field = dict(self.field, mesh=self.split, values=[0,1])
        with self.assertRaisesRegex(ValueError, "infeasible"):
            transfer_cells(field, self.mesh, location="cells", nodal=True, nonnegative="moments")

    def test_step_total_only(self):
        target = dict(self.split, nodes_m=self.mesh["nodes_m"]+[[0,.5,0]],
                      tetrahedra=[[0,1,4,3],[4,1,2,3]])
        field = dict(self.field, mesh=self.split, values=[1,4])
        r = transfer_cells(field, target, location="cells", nodal=True, nonnegative="total")
        self.assertGreaterEqual(min(r["values"]), 0)
        self.assertAlmostEqual(r["projected_integral"], 5/12)
        with self.assertRaisesRegex(ValueError, "infeasible"):
            transfer_cells(field, target, location="cells", nodal=True, nonnegative="moments")

    def test_direct_target_blocks(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store
        with TemporaryDirectory() as root:
            fields = dict(x=dict(path="nodes_m", unit="m", dtype="float64"),
                          t=dict(path="tetrahedra", unit="index", dtype="int64"))
            field_store.write(root+"/mesh", self.split, fields, frame="lab",
                              source="synthetic", revision="local")
            args = dict(nodes="x", cells="t", location="nodes", provenance="test",
                        revision="local", block_rows=1)
            out = field_store.transfer_to_store(self.field, root+"/mesh", root+"/out", **args)
            self.assertFalse(out["incomplete_source"])
            np.testing.assert_allclose(field_store.array(root+"/out","mean"), [1.5,4.5])
            self.assertAlmostEqual(out["overlap_integral"], .5)
            self.assertAlmostEqual(field_store.integrate_volume(
                root+"/out","x","t","mean","cells")["integral"], .5)
            double = dict(self.mesh, tetrahedra=self.mesh["tetrahedra"]*2)
            field_store.write(root+"/double", double, fields, frame="lab",
                              source="synthetic", revision="local")
            with self.assertRaisesRegex(ValueError, "excess coverage"):
                field_store.transfer_to_store(self.field, root+"/double", root+"/bad", **args)
            with self.assertRaises(FileNotFoundError):
                field_store.catalog(root+"/bad")

    def test_disk_cross_cut(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store, volume_map
        target = dict(self.split, nodes_m=self.mesh["nodes_m"]+[[0,.5,0]],
                      tetrahedra=[[0,1,4,3],[4,1,2,3]])
        with TemporaryDirectory() as root:
            def save(name, mesh):
                fields = dict(x=dict(path="nodes_m", unit="m", dtype="float64"),
                              t=dict(path="tetrahedra", unit="index", dtype="int64"),
                              q=dict(path="q", unit="W/m3", dtype="float64"),
                              p=dict(path="p", unit="K", dtype="float64"))
                field_store.write(root+name, dict(mesh, q=[[1,-1],[4,2]], p=[0,12,0,0,6]),
                                  fields, frame="lab", source=name, revision="local")
            save("/s", self.split)
            save("/d", target)
            def run(field, location, d="/d"):
                return volume_map.transfer(root+"/s", root+d, root+d+field,
                    field=field, location=location, provenance="test", revision="local", block_rows=1)
            report = run("q", "cells")
            self.assertEqual(report["block_pairs"], 4)
            np.testing.assert_allclose(report["overlap_integral"], [5/12,1/12])
            np.testing.assert_allclose(field_store.array(root+"/dq","mean"), [[2,0],[3,1]], atol=1e-14)
            self.assertAlmostEqual(run("p", "nodes")["overlap_integral"], .5)
            save("/half", dict(self.split, tetrahedra=self.split["tetrahedra"][:1]))
            self.assertEqual(run("p", "nodes", "/half")["incomplete_source_count"], 1)
            save("/bad", dict(target, tetrahedra=target["tetrahedra"][:1]*2))
            with self.assertRaisesRegex(ValueError, "excess coverage"):
                run("q", "cells", "/bad")
            with self.assertRaises(FileNotFoundError):
                field_store.catalog(root+"/badq")

    def test_disk_nodal(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store, volume_map
        with TemporaryDirectory() as root:
            for name, mesh in [("/s", self.mesh), ("/d", self.split)]:
                fields = dict(x=dict(path="nodes_m", unit="m", dtype="float64"),
                              t=dict(path="tetrahedra", unit="index", dtype="int64"),
                              q=dict(path="q", unit="W/m3", dtype="float64"))
                field_store.write(root+name, dict(mesh, q=np.array(mesh["nodes_m"])[:, :2]*12),
                                  fields, frame="lab", source=name, revision="local")
            for steps in (0, 72):
                dest = root+str(steps)
                report = volume_map.transfer(root+"/s", root+"/d", dest, field="q",
                    location="nodes", provenance="test", revision="local", block_rows=1,
                    nodal_steps=steps)
                np.testing.assert_allclose(report["projected_integral"], [.5,.5])
                q = field_store.array(dest, "nodal")
                if steps:
                    np.testing.assert_allclose(q, np.array(self.split["nodes_m"])[:, :2]*12,
                                               atol=3e-12)
                else:
                    self.assertGreater(q.min(), 0.)

    def test_disk_positive(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store, volume_map
        target = dict(self.split, nodes_m=self.mesh["nodes_m"]+[[0,.5,0]],
                      tetrahedra=[[0,1,4,3],[4,1,2,3]])
        field = dict(self.field, mesh=self.split, values=[[1,0],[4,0]])
        dense = transfer_cells(field, target, location="cells", nodal=True, nonnegative="total")
        with TemporaryDirectory() as root:
            for name, mesh in [("/s", self.split), ("/d", target)]:
                fields = dict(x=dict(path="nodes_m", unit="m", dtype="float64"),
                              t=dict(path="tetrahedra", unit="index", dtype="int64"),
                              q=dict(path="q", unit="W/m3", dtype="float64"))
                field_store.write(root+name, dict(mesh, q=field["values"]),
                                  fields, frame="lab", source=name, revision="local")
            report = volume_map.transfer(root+"/s",root+"/d",root+"/out",field="q",
                location="cells", provenance="test", revision="local", block_rows=2,
                nodal_steps=72, nonnegative=True)
            q = field_store.array(root+"/out","nodal")
            self.assertGreaterEqual(q.min(),0.)
            np.testing.assert_allclose(report["projected_integral"], [5/12,0])
            np.testing.assert_allclose(q,dense["values"],atol=1e-7)

    def test_disk_moments(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store, volume_map
        target = dict(self.split, nodes_m=self.mesh["nodes_m"]+[[0,.5,0]],
                      tetrahedra=[[0,1,4,3],[4,1,2,3]])
        field = dict(self.field, mesh=self.split, values=[[1,0],[3,0]])
        dense = transfer_cells(field, target, location="cells", nodal=True, nonnegative="moments")
        with TemporaryDirectory() as root:
            for name, mesh in [("/s", self.split), ("/d", target)]:
                fields = dict(x=dict(path="nodes_m", unit="m", dtype="float64"),
                              t=dict(path="tetrahedra", unit="index", dtype="int64"),
                              q=dict(path="q", unit="W/m3", dtype="float64"))
                field_store.write(root+name, dict(mesh, q=field["values"]),
                                  fields, frame="lab", source=name, revision="local")
            report = volume_map.transfer(root+"/s",root+"/d",root+"/out",field="q",
                location="cells", provenance="test", revision="local", block_rows=2,
                nodal_steps=72, nonnegative="moments")
            q = field_store.array(root+"/out","nodal")
            self.assertGreaterEqual(q.min(),0.)
            for key in ("projected_first_moment","overlap_first_moment"):
                np.testing.assert_allclose(report[key],dense[key],atol=1e-11)
            np.testing.assert_allclose(report["projected_integral"], [1/3,0])
            np.testing.assert_allclose(q,dense["values"],atol=1e-7)

            field_store.write(root+"/sharp", dict(self.split,q=[[1,0],[4,0]]), fields,
                              frame="lab",source="sharp",revision="local")
            with self.assertRaisesRegex(ValueError,"unresolved"):
                volume_map.transfer(root+"/sharp",root+"/d",root+"/fail",field="q",
                    location="cells", provenance="test", revision="local", block_rows=1,
                    nodal_steps=0, nonnegative="moments")

    def test_spatial_order(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store, volume_map
        with TemporaryDirectory() as root:
            x = np.vstack([np.array(self.mesh["nodes_m"])+[i*2,0,0] for i in range(6)])
            order = [5,0,4,1,3,2]
            t = np.arange(24).reshape(-1,4)[order]
            fields = {k:dict(path=k, unit=u, dtype="int64" if k=="t" else "float64")
                      for k,u in zip(("x","t","p","q"),("m","index","K","W/m3"))}
            field_store.write(root+"/s", dict(x=x,t=t,p=x[:,0],q=order), fields,
                              frame="lab", source="test", revision="local")
            kw = dict(provenance="ordered",revision="local",block_rows=2)
            volume_map.spatial_sort(root+"/s",root+"/d",cell_fields=["q"],node_fields=["p"],**kw)
            np.testing.assert_array_equal(field_store.array(root+"/d","original_cell"),np.argsort(order))
            np.testing.assert_array_equal(field_store.array(root+"/d","p"),x[:,0])
            def run(name):
                return volume_map.transfer(root+name,root+"/d",root+name+"out",field="q",
                                           location="cells",**kw)
            a,b = run("/s"), run("/d")
            self.assertLess(b["block_pairs"],a["block_pairs"])
            for name in ("/s","/d"):
                np.testing.assert_allclose(field_store.array(root+name+"out","mean"),np.arange(6))
