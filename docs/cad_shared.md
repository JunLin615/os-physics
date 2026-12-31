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

## Bind loads and restraints to CAD faces / 将载荷和支承绑定到 CAD 面

Run prepare once without ports. Inspect each patch's faces, including
the OCC type, area in mm², center of mass and bounding box in mm.
For the previous example, bind the bottom of the core and the lower
contact band by repeating prepare on the same STEP.

```python
def select(owners, band, surface):
    patch, = [p for p in result["patches"].values()
              if p["bodies"] == owners and p["band"] == band]
    face, = [f for f in patch["faces"] if f["surface"] == surface]
    return dict(bodies=owners, band=band, faces=[face],
                tolerance_mm=1e-6, tolerance_mm2=1e-6)

ports = dict(clamp=select(["core"], 0, "Plane"),
             seat=select(["core", "sleeve"], 0, "Cylinder"))
rebuilt = cad_shared.prepare(path, frame="fixture", bodies=bodies, size_mm=.7,
                             cuts_mm=[1], ports=ports)
print(rebuilt["bodies"]["core"]["patches"]["clamp"])
```

A port names a disjoint set of faces in a single owner group and band.
Each signature must match exactly one face there. Check surface type
exactly, center and box componentwise, area by absolute difference.
Choose tolerances separately for each port. Inspect mesh area, centroid,
covariance and outward area for each owner. Use clamp in fixed_axes,
seat in skin on both bodies, and analogous labels for forces_N, fixed_K
and heaters_W in [follower_solid](follower_solid.md). Automatic patch
numbers can change. Keep the original port definitions across remeshing.
For a changed STEP reidentify solids and verify intended faces independently.
Geometric signatures do not prove functional identity or preserve a load
distribution after a shape change. Regenerate solver state for a new mesh.

先不指定 ports，逐组检查 CAD 面类型、面积、质心和包围盒。例中分别
命名芯底和下带共享曲面。各端口仅在一组所属体和一个带内选面，可包含
多张面，每张须唯一匹配，不得重复。类型精确比较，质心与包围盒逐分量
按毫米核查，面积按平方毫米绝对差核查。容差按端口给出。再按体检查
三角网格面积、质心、协方差和外向面积。支承、力、恒温和加热沿用面名，
接触两侧使用同名共享面。换网保留原选择定义，自动编号可变。改形后
重新确认实体和面，几何签名不能证明功能身份或载荷分布不变。换网后
不能直接复用原网格求解断点。

## Compare rebuilt load and support regions / 改形后复核加载与支承区域

```python
from os_physics import cad_shared
rows = cad_shared.audit(original, revised, distance_m=.0001, min_cosine=.99,
    bindings=dict(load=dict(body="core", before="tip", after="tip",
                           force_N=[1,0,0], power_W=2.),
                  clamp=dict(body="core", before="base", after="base")))
print(rows["bindings"]["load"]["moment_change_Nm"])
```

Supply two prepare results in a common frame. For a changed STEP inspect
and bind each new signature independently. Explicitly pair named ports,
keeping the owner under the same body name. Inspect owners_changed on
shared surfaces. Optional uniform totals are reapplied to each mesh area.
The moment is about the frame origin. Each side samples three points per
triangle and finds the closest point on the other triangle union. Either
excess distance or an outward normal dot product below min_cosine counts
as unmatched area. Both directions matter. Inspect the peak witness
including target node indices and weights. Equal distances use the first
triangle. Cost scales with the product of face counts. This sampled check
does not establish functional identity, detect every gap, or transfer
history. Only listed bindings are checked.

两份 prepare 结果须共用坐标系。改形后独立核对新签名并具名，再按同一体名
逐对指定端口。共享面需查看伴体变化。总力、总功率按各自网格面积均布，
力矩关于坐标原点。每片三点双向找最近闭三角形，等距取首片，距离超限
或外法向点积过小都计入未匹配面积。查看最远点和目标节点权重。开销随
两侧片数乘积增长。仅检查所列绑定，不能证明功能身份、排除小缺口或迁移历史。
test_audit 用 Gmsh 合成芯套，4 毫米高时非嵌套换网，按上例限值两向加载面
未匹配面积均为零。改高至 5 毫米后底面仍匹配，顶面全部超距，1 牛横载
使 y 力矩增加 0.001 牛米。

## Re-equilibrate a bonded assembly / 完全粘结装配换网重平衡

```python
from os_physics import cad_shared, solid
def join(g):
    shared = [key for key,p in g["patches"].items() if len(p["bodies"]) == 2]
    return cad_shared.bonded(g, regions={"base":"A","cap":"B"},
                             interfaces=shared, ports=["base_end","cap_end"])
old, new = join(original), join(revised)
import numpy as np
x = np.array(old["nodes_m"])
r = cad_shared.transfer(old, new, temperature_K=300+1e4*x[:,1], displacement_m=1e-4*x,
                        capacity_J_m3K={"A":1e6,"B":2e6}, reference_K=300.)
case = cad_shared.solid_input(new, materials=dict(
    A=dict(E_Pa=1e9, nu=.2, alpha_per_K=1e-5),
    B=dict(E_Pa=2e9, nu=.25, alpha_per_K=2e-5)),
    fixed_axes={"base_end":[0,1,2]}, forces_N={"cap_end":[0,0,-1.]},
    temperature_K=r["initial_K"], reference_K=300.)
fields = solid.solve(**case)
```

Use two prepare results on a fixed domain. test_bonded in tests/test_cad_shared.py
generates stacked 1 mm cubes, assigning the bottom and top end ports by
centroid. The optional min_size_mm and size_mm bound requested Gmsh sizes
(here both 2, then both 0.8 mm). Review all shared faces before joining.
Every declared bond shares displacement and temperature exactly. Assign
one material per original STEP body. Use body_nodes to index the merged
array in each body's local order. Do not supply two independent fields at
a bond. Unpaired coincident vertices are rejected.

Transfer uses [rebuild_p1](rebuild_p1.md) with separate body labels even
for repeated materials. Inspect per-body intersection_J versus assembled_J.
Only total energy is conserved after averaging at shared nodes. Only
selected named exterior ports receive bidirectional trace checks. Do not
use for changing domains, independent curved approximations with different
facets, contact history, or a mechanical restart. Reapply thermal restraints
separately. solid_input resolves temperatures and uniformly distributed
force totals for a fresh static solve with zero fixed displacements.

两次 prepare 需保持材料域不变。先核对并确认全部共享面完全粘结，
按原 STEP 体逐一给材料名，body_nodes 可从合并场按原体局部次序取值。
共节点位移与温度连续，未配对重合点拒绝。即使同材料也按体检查双向
体积覆盖，外表面仅检查指定具名端口。共节点组装后仅守恒总热量，
分体查看交体积分与组装值。恒温约束另行恢复。不同曲面离散导致域改变
时不适用，不延续接触历史。按新端口重建零位移约束和均布总力再静力求解。

合成例为两个 1 毫米立方体。min_size_mm 与 size_mm 分别设为同值 2、
0.8 毫米控制两次 Gmsh 请求尺寸。沿 y 线性升温 0 至 10 K，换网前后
总储热均为 0.015 J。底面固定，顶面向下 1 牛，重新平衡后支承向上 1 牛。

## Cut away material and add stock / 改形增删材料

For an edit in a fixed frame use this separate thermal operation. Review
ports with audit independently. Replace the transfer call above with

```python
job = dict(reference=old, rebuilt=new, temperature_K=(300+1e4*x[:,1]).tolist(),
           capacity_J_m3K={"A":1e6,"B":2e6}, reference_K=300.,
           added_K={"base":300., "cap":305.})
r = cad_shared.reshape(**job)
print(r["bodies"], r["imbalance_J"])
```

Or save job as JSON and run `python -m os_physics.cad_reshape job.json`.
Supply a uniform fill temperature per target body and the constant capacity
of each old and new material. Only overlapping volumes with the same body
and material names retain their old P1 temperature field. Replacing a
material counts as full removal and addition. Renaming has the same effect.
Do not use for motion. Curved faceting differences count as physical edits.

Source and target arrays follow their respective tetrahedron orders.
Check removed and added volumes separately. Signed sensible heat is relative
to reference_K. Before minus removed plus added should equal after.
Integration uses second moments of convex intersections to weight incoming
heat by target basis functions, then divides by lumped capacity. This
smooths gradients even on an unchanged mesh. Inspect assembly_change_J
for heat exchanged at shared nodes. Check the global imbalance and refine.
Use valid nonoverlapping partitions. Tiny intersections can be unresolved.
No mechanical history, constraints or contact state are transferred.

固定坐标系内，按新体名给补料温度，按新旧材料名给常体积热容。
仅同名同材料体的交集保留原场，改名或换料按整块替换，曲面弦差也会
计入增删，不能用于随体运动。另查支承、载荷与面名。按各自单元顺序
检查增删体积和相对参考温度的有符号显热，原储热减删除加补料等于末储热。
用凸交集二阶矩积分目标形函数加权焓，再除以集总热容。即使原网格也会
平滑梯度。检查共节点分体热交换、总余差和细化趋势。要求各网格内部
无重叠，细小交集可能漏算。约束与力学历史需另建。

Synthetic two-cube test / 双立方体合成对照。沿 x 切去 0.25 mm，
另一端补同厚度。上述非嵌套网格初始 0.015 J，删除 0.00375 J，
补入 0.0025 J，最终 0.01375 J。
