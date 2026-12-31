# Common curved interfaces from STEP / STEP 多体共用曲面

Install the [optional Gmsh dependencies](cad.md) and use a fresh process.
Inspect the local multi-solid STEP and assign a distinct material region name
to every solid signature. For example, with a smaller-volume core and
larger-volume sleeve along z, starting at zero and ending at 4 mm:

```python
from os_physics import cad, cad_shared, gmsh
path = "bearing.step"
catalog = sorted(cad.prepare(path)["solids"], key=lambda s:s["solid"]["volume_mm3"])
bodies = dict(core=catalog[0]["solid"], sleeve=catalog[1]["solid"])
result = cad_shared.prepare(path, frame="fixture", bodies=bodies,
                            size_mm=1, axis="z", cuts_mm=[1])
parts = {k:gmsh.read(**v["mesh"]) for k,v in result["bodies"].items()}
for label,patch in result["patches"].items():
    if len(patch["bodies"]) == 2:
        print(label,patch["cad_m2"],patch["mesh_m2"],len(patch["node_pairs"]))
```

The frame is the STEP assembly frame. OCC fragments the solids together
with optional planes perpendicular to one Cartesian axis. Supply increasing
millimetre coordinates. The solver receives one P1 MSH input per original
body in metres via length_m. A band's shared label combines all faces
of the same two owners. A single-owner label combines all exterior faces
of that owner in the band. Bands start at zero. A surface lying on a cut
is assigned by its CAD centroid using the higher band at equality.
Review the generated labels and areas after every geometry change. Check
that the desired pair and bands actually occur. Small gaps, slivers
and features near OCC tolerance can change topology.

Use faces[label] on each part for outward triangles, including with
[follower_contact](follower_contact.md). node_pairs maps local zero-based
indices in the listed body order. Each mating triangle must have a reversed
copy. Node indices remain independent. The caller chooses any constraints
or interface law. The meshes alone impose no continuity. Planar solvers
still require planar patches. No automatic transfer of old roles or
external identity, no placement transforms or independent mesh refinement.

Run `python -m unittest discover -s tests -p test_cad_shared.py` from
the checkout. In the synthetic coaxial example the 2 mm radius interface
spans 1 and 3 mm axially, giving 4π and 12π mm². Gmsh 5.0.0 gave
12.523 and 37.482 mm² on the faceted surfaces. Cutting across x=0 gives
8π mm² per side on the CAD model. The test also rejects volume overlap.

安装可选 Gmsh 依赖后在独立进程运行。使用同一 STEP 装配坐标系，
逐一核实所有实体签名并命名。按一个笛卡尔轴给递增切分位置（毫米），
可省略切分。OCC 同时分割各实体与切面，原实体内部切面不导出。
按原体分别返回一次 MSH 输入，经 length_m 换算到米。同带同一对体
的全部共面域合为一组，单体外表面也按带合并。带号从零开始，按
CAD 面质心定位，恰在切面归入高侧。须核实预期配对、分带和面积，
接近 OCC 容差的间隙及细小特征可能改变拓扑。

双方三角外法向相反，node_pairs 按所列体序给各自零基节点。
节点仍独立，约束、传热及接触律须另行指定。可用 faces[label] 组装
随动接触输入，平面模型仍限平面。未自动搬移旧角色、外部身份、
坐标变换或独立加密。每次改形须重新审核。合成同轴例中半径 2 mm，
轴向切为 1 和 3 mm 两段，解析面积分别为 4π 和 12π mm²，
三角近似分别为 12.523 和 37.482 mm²。另沿 x=0 切半并检查体积重叠拒绝。
