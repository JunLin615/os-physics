# SI transfer cases

Run both independent synthetic examples with
`python -m os_physics examples/transfer_power.json examples/transfer_pose.json`.
In Python, pass each JSON dictionary to `os_physics.solve`. Use right-handed
Cartesian xyz in metres. Record the origin and axis conventions behind the
`frame` name with the project, and the generating method or data reference
in `source`. The examples use a bench frame with origin at the first node,
+x along the second node and +z out of the plate. No device data are used.

## Absorbed power

The agreed input from an optical model is `frame`, `source`, `points_m`,
one nonnegative **integrated** `power_W` per point and independent `total_W`
(relative sum tolerance 1e-10). Integrate W/m² over physical patches upstream.
Add `kind: transfer`, `operation: power`, `mesh_frame`, `nodes_m` and zero-based
`triangles` from the receiving surface. Transform coordinates before transfer.
The code checks matching frame names. The caller must verify their definitions.

For each sample the nearest valid orthogonal projection onto a face within
`tolerance_m` (default 1 nm) supplies linear shape weights. Ties use the first
face. Specify a single receiving surface without overlapping faces. The direct
search costs O(points × faces). `triangle_indices` contains null for misses.
`max_distance_m` is the maximum accepted projection error, null if none.
`point_coverage` counts mapped samples, independent of power.

Check `uncovered_indices` and `unmapped_W` before applying `nodal_power_W` in
the same node order. Misses stay unassigned. `balance_error_W` equals
mapped plus unmapped minus declared input. Even exact balance can mask
incomplete coverage or coarse source quadrature. The example deposits
[2, 1, 2] W, preserving 5 W and first moment [0.1, 0.2, 0] W m.

## Pose and surface residuals

For `operation: pose`, pair each reference xyz in `points_m` with its physical
`displacement_m`. Use at least three noncollinear points with known correspondence.
Equal-weight least squares fits a proper rotation R and translation t.
With column vectors, deformed xyz equals R (reference xyz + residual_m) + t.
The residual is expressed in reference axes. Its vector RMS is `rms_m`.
Project onto reference normals for signed sag. The fit covers supplied
samples only. Irregular sample density biases the fit toward dense regions.

An optional `datum` contains the same pair of arrays for a reference assembly.
`relative` gives inverse(datum transform) composed with the component transform
in initial bench coordinates. Apply datum once if returning to the bench.
The synthetic detector moves 2 µm in z, including 1 µm common motion, with a
1 µm RMS saddle. No display magnification enters the fit.

## Shared absorption fixture and surface fields

```sh
os-physics examples/transfer_photonics.json examples/transfer_surface.json
python -m unittest discover -s tests -p test_transfer.py
```

[Photonics #7](https://github.com/JunLin615/os-photonics/issues/7) specifies
the shared [synthetic fixture](../examples/transfer_photonics.json). In the
bench frame the coating plane is z = 0 and the samples lie along +x.
Projecting 0.25 W at x = 0 and 0.75 W at x = 1 mm onto the example triangle
gives [0.625, 0.375, 0] W. Both points map at zero distance. Power balance
error is 0 W and the x centroid remains 0.75 mm. Collapsing film absorption
to the surface loses the depth distribution. This test starts at the exchange
boundary and does not validate an optical solver.

For [surface](../examples/transfer_surface.json) set `operation` to `surface`.
Use the same mesh and projection inputs as for power, replacing wattages and
total with either or both of the following fields in mesh node order.

- `displacement_m` from a solid solve on the **reference** nodes, one xyz
  vector per node. Pass only the intended exterior faces in `triangles`.
- `temperature_K` in absolute kelvin on those same nodes. A cell-centered
  field needs a separate reconstruction before use.

By default at each covered query, the same linear basis used to distribute power
interpolates fields. `covered_indices` maps output rows to input samples,
including `projected_m`, `distance_m`, sampled fields and any pose residuals.
Only `triangle_indices` retains null rows for misses. Check `uncovered_indices`
and `point_coverage` before consuming results. `deformed_m` adds the physical
displacement once to the projected reference coordinates.

With displacement, the nested `pose` uses the covered projected geometry.
If the fit lacks spatial span, `pose_error` explains why only samples are
available. Optional `datum` follows the pose convention above. Signed
`sag_m` is the dot product of each reference-axis residual with its reference
unit normal. `sag_rms_m` and `sag_pv_m` give RMS and peak to valley. Default
normals follow triangle winding by the right-hand rule. At edges or on curved
surfaces supply one `normals` xyz unit vector per original query, including
misses, to prescribe the sign and direction. The standalone pose operation
also accepts these normals. The synthetic plate covers five of six points.
Its fitted translation along z is 3 µm, signed sag RMS 1 µm and range 2.5 µm.
Projection distance excludes interpolation, fit and mesh discretization errors.
Vary mesh and sampling density to quantify sensitivity.

## 中文说明

以上命令运行两份合成样例及测试。与 Photonics #7 约定右手 bench 坐标系，膜面
z = 0。每个 `points_m` 位置给出积分吸收功率 `power_W`（瓦），总和与
`total_W` 一致。按线性三角形权重分配后，节点为 [0.625, 0.375, 0] W，
两点均覆盖，投影距离与功率差均为零，x 质心仍为 0.75 mm。膜面等效会丢失
深度分布。此样例仅检查接口，不代表光学求解或实测验证。

`surface` 使用相同的参考网格、点坐标和投影容差。只选目标外表面三角形。
按原始节点顺序输入实体求解的 `displacement_m`（米）或 `temperature_K`
（绝对温度），也可同时输入。单元中心温度须先重构到节点。确认来源和坐标系定义，
名称匹配不保证坐标定义一致。输出各行按 `covered_indices` 对应原始采样点，
`triangle_indices` 保留未命中的空值。使用前检查未覆盖编号和覆盖率。
`deformed_m` 已含实际位移，勿重复叠加。

位姿拟合使用覆盖点的投影坐标，点数不足或共线时由 `pose_error` 说明。
在参考坐标系将扣除刚体运动后的残差投影到单位法向，得到有符号面形
`sag_m`、均方根和峰谷值。默认法向按三角形顶点右手序确定，曲面或边缘处可
在 `normals` 中为每个原始采样点指定参考单位法向。`pose` 也接受法向。
示例六点覆盖五点，z 平移 3 µm，面形均方根 1 µm，峰谷值 2.5 µm。
投影距离不包含插值、拟合和网格误差，宜分别细化网格与采样。

## Quadratic surface displacement / 二次曲面位移采样

`os-physics examples/transfer_quadratic.json` samples a synthetic 10 mm square.
For coordinates X and Y divided by the side length, its vertical motion is
4 µm × [X(1−X) + Y(1−Y)]. All four corners stay fixed. The five samples
give 1.8 µm translation, 0.1 µm RMS signed sag and 0.25 µm peak to valley.
A corner-only fit would miss the entire bow.

For a quadratic solid, pass `mid_edges` and `mid_displacement_m` from the
same solution alongside `displacement_m`. For assembly use the fields under
`structure`. The full volume edge list is accepted. Each undirected edge
of the selected triangles must appear exactly once. At barycentric weights
w, add 4 wᵢ wⱼ times the difference between the solved edge midpoint
displacement and the endpoint average for each edge ij to the linear result.
The reported `displacement_order` is 2 with midpoint inputs, 1 otherwise.
Temperature, projection and reference normals still use the planar reference
triangles. This interpolation captures curvature in the displacement field.
It assumes straight edges in the undeformed mesh.

```python
# Given a solved assembly case and a list of xyz samples in its frame
from os_physics import solve

mesh = case["structure"]
fields = result["structure"]
sample = solve(dict(
    kind="transfer", operation="surface", source="computed assembly",
    frame=mesh["frame"], mesh_frame=fields["frame"], points_m=samples,
    nodes_m=mesh["nodes_m"], triangles=case["triangles"],
    temperature_K=result["temperature_K"],
    displacement_m=fields["displacement_m"], mid_edges=fields["mid_edges"],
    mid_displacement_m=fields["mid_displacement_m"]))
```

运行 `os-physics examples/transfer_quadratic.json`。合成方板边长 10 mm，
X、Y 是坐标除以边长，竖向位移为 4 µm × [X(1−X) + Y(1−Y)]。四角位移
均为零，只用角点会漏掉全部弯曲。五个采样点给出平移 1.8 µm、法向面形
均方根 0.1 µm 和峰谷值 0.25 µm。

从同一次实体求解传入顶点位移和边中点配对数据 mid_edges、mid_displacement_m。
装配体结果取 structure 下的字段。可传完整体网格边表，所选三角形的每条无向边
必须恰好出现一次。输出 displacement_order 为 2，省略两项中点数据时为 1。
二次插值反映位移场曲率。原网格边须为直线，温度、投影和默认法向仍按原平面
三角形计算。

## Coordinate conversion / 坐标变换

Run `os-physics examples/transfer_frames.json` to convert synthetic sensor data
to bench axes. Use `operation: transform` with distinct named right-handed
Cartesian frames. `frame` names the input axes and `target_frame` the output.
Record the data origin in `source` and the drawing, fit or calibration defining
the coordinate map in `transform_source`. For column vectors, the columns of
`rotation` R give the input axes expressed in target components. The input
origin in target coordinates is `translation_m` t. The result's `frame` is
the target. It includes the forward `transform` and reusable `inverse`.

| Input arrays | Output in target frame |
| --- | --- |
| `points_m` in metres | R p + t |
| `vectors` with `vector_unit`, e.g. m for displacement, N for force, 1 for normals | R v |
| `stress_Pa` in Pa as symmetric 3×3 matrices or solid rows [xx, yy, zz, xy, yz, zx] | R σ Rᵀ, same storage |

These arrays are independent. Supply at least one. Each vector batch has a
single unit label and undergoes no unit conversion. A moment about a changing
origin requires an additional force-dependent correction outside this operation.
Transfer scalar power and temperature unchanged, in original sample order.
Carry the transform record in the next case's metadata. The example maps
the sensor point [1, 0, 0] mm to [10, 21, 30] mm and its [2, 0, 0] µm
displacement to [0, 2, 0] µm.

```python
import json
from pathlib import Path
from os_physics import solve
from os_physics.transfer import transform

case = json.loads(Path("examples/transfer_frames.json").read_text())
bench = solve(case)
sensor = transform(**bench["inverse"], source=bench["source"],
                   points_m=bench["points_m"], stress_Pa=bench["stress_Pa"])
```

The Frobenius norm of RᵀR − I and the absolute deviation of det(R) from +1
must each be at most 1e-10. These numerical checks cannot establish physical
alignment or uncertainty. Preserve full precision for rotations and test
round-trip error at the relevant length scale. Large translations can lose
small point separations through floating-point rounding.

运行 `os-physics examples/transfer_frames.json`。输入右手直角坐标系 frame，
目标坐标系 target_frame，数据来源 source 和变换依据 transform_source。
旋转矩阵各列是输入坐标轴在目标系中的分量，translation_m 为输入原点在目标系
中的坐标（米）。结果的 frame 为目标系，同时保留正变换 transform 和逆变换 inverse。

点坐标需旋转和平移，位移、力和法向只旋转。每批向量必须标注同一单位，
不做单位换算。绕不同原点的力矩另需考虑力臂。对称应力张量单位 Pa，支持
3×3 矩阵和实体求解的六分量顺序，输出保持原格式。标量功率和温度按原顺序保留，
后续工况的 metadata 可保存变换记录。例中 [1, 0, 0] mm 的点映射到
[10, 21, 30] mm，位移 [2, 0, 0] µm 变为 [0, 2, 0] µm。
正交误差的 Frobenius 范数和行列式与 +1 的绝对偏差均不得超过 1e-10。
数值检查不能验证实际装调精度，大平移可能损失微小间距，请按工程尺度核对往返误差。

## Oriented patches and forces · 定向表面与力

Run `python -m os_physics studies/oriented.json`. Supply right-handed
triangle winding, one outward unit target_normals vector per point and
max_angle_deg in [0,180] for power, force or surface. This optional pair
filters destination faces by dot product before nearest selection. The
surface normals argument still controls reported sag axes independently.
Use consistent frames and transform vectors without translation. A tree
search around face centers uses the largest bounding radius, so one large
triangle can reduce the speed benefit. Inspect normal_rejected_indices
(geometric hits all rejected by angle) and multiple_indices (several
eligible faces, including ordinary shared edges). Equal distances use
input order. Resolve unintended overlaps before accepting the result.

force distributes integrated forces_N in global axes via linear triangle
weights. Supply quadrature weights and areas upstream when converting Pa
to N. Pass loads_N to a linear solid after checking coverage, unmapped_N
and unmapped_norm_sum_N (sum before cancellation). mapped_moment_Nm is
about the frame origin. covered_moment_error_Nm subtracts the original
covered moment, including lever arm changes from projection. For power,
covered_centroid_shift_m compares mapped and original covered centroids
(null at zero covered watts). Neither statistic includes omitted samples.
No automatic force couples, shadowing, footprint integration or rescaling.
In the synthetic example the edge point selects face 1. The resultant
is [1,−6,−4] N with moment [0,1,−2.25] N m.

power、force、surface 均可成对给目标单位法向 target_normals 和最大夹角
max_angle_deg。三角形顶点按右手规则定向，角度筛选后取最近面，等距按输入
顺序。检查未覆盖点、法向拒绝点 normal_rejected_indices 和多候选点
multiple_indices，后者可能来自共边。surface 原 normals 仍单独用于面形。
force 输入同一坐标系内已积分的牛顿力，输出线性节点载荷。用前核对遗漏
合力及遗漏力模长之和，避免抵消。力矩以坐标原点为基准，已覆盖力矩误差和
已覆盖功率质心位移含投影偏差，不含遗漏点。无自动补偿、遮挡或光斑积分。

## Finite heat cells · 有限面积热源

Use operation footprints with the same power inputs plus cell_edges_m,
two full edge vectors in metres shared by all source cells. points_m
locates the centers. Their cross product must oppose receiver triangle
normals. Each nonoverlapping parallelogram carries its integrated watts
uniformly, with independent density on either side of a shared edge.
The [overlap](overlap.md) integral distributes heat to receiver nodes.
All geometry lies on one plane within tolerance_m. Check cell_coverage
(area fraction per cell), uncovered_m2, unilluminated_m2, unmapped_W and
plane_error_m. A cell is flagged in uncovered_indices when either source
triangle misses more than coverage_tolerance of its area (default 1e−10).
Partial coverage has no reported centroid shift. Assembly automatically
selects this operation for absorption with cell_edges_m and rejects
flagged cells. Unilluminated receiver area is allowed. The input describes
a piecewise constant flux, with no reconstruction of subcell variations.

在 power 的输入上增加 cell_edges_m 并选 footprints。两条完整边向量以米
表示，叉积与接收面法向相反。各点为同形平行四边形中心，逐格按均匀热流
积分，允许相邻格密度跳变。共面且源格不可重叠。检查逐格覆盖、漏覆面积、
未照面积、遗漏瓦数和共面误差。任一半格三角形遗漏面积比例超过容差即标记
该格。assembly 根据边向量自动选择此法，拒绝漏覆格，允许接收面部分未照。

## Adjacent cell stresses at surface probes / 表面测点的相邻单元应力

```sh
os-physics --workflow studies/assembly_workflow.json --fields steps/surface/fields/cell_samples/0
```

In a surface transfer supply tetrahedra and cell_stress_Pa together,
using the same undeformed mesh and frame. Use solid.stress_Pa or
assembly's structure/stress_Pa in cell order, [xx,yy,zz,xy,yz,zx] Pa
with physical shear. The workflow also transfers temperature and
displacement. The cell data may be sampled alone.

Read cell_samples by point_index and triangle_index. Every eligible
triangle is listed, even at a shared edge. An internal triangle has
both adjacent cell IDs and both stress tensors. Each record includes
the cell's outward normal and its mean stress times that normal.
Reversing triangle winding does not reverse a cell's outward normal.
The target-normal filter still uses input winding. Uncovered points
are listed separately. Keep individual sides when stress jumps.
These cell means cannot resolve boundary traction or point peaks.
For a fully clamped isotropic linear tetrahedron the three normal
components are −E α ΔT_mean/(1−2ν).

在 surface 操作中同时传入 tetrahedra 和 cell_stress_Pa，保持未变形网格
及坐标系一致。按单元顺序给出 solid 的 stress_Pa 或 assembly 的
structure/stress_Pa，顺序为 [xx,yy,zz,xy,yz,zx]，单位 Pa，采用物理
剪应力。可单独取应力或与温度和位移一同传递。

按 point_index 与 triangle_index 查 cell_samples。边缘处保留全部候选三角形，
内部面分别列出两侧单元编号、体平均应力、各自外法向及平均应力乘外法向。
反转输入三角形绕序不改变单元外法向，目标法向筛选仍按输入绕序进行。
未覆盖点另列。保留应力跳变，不将体平均值当作边界牵引或点峰。
完全夹持的各向同性线性四面体三向正应力可用上式核对。

## Surface motion across assembly snapshots / 装配面形历程

```sh
os-physics --run-example workflow/scan --fields steps/series/fields/samples/1/pose/relative,steps/series/fields/samples/1/uncovered_indices
```

Use transfer operation `surface_history` with the surface mesh and queries
above. Bind times_s, history_K and snapshots from one transient assembly
on that mesh. Request snapshot_indices in the assembly. Each samples row
pairs the snapshot with its thermal index and time, in request order.
Quadratic displacements use mid-edge values automatically. Supply tetrahedra
to include cell stress and traction candidates. Optional datum_nodes select
at least three noncollinear mesh nodes for a moving reference. Compose
pose.relative then pose.datum on projected_m + pose.residual_m, or use
deformed_m directly. Check uncovered_indices and pose_error per row.
Use this step for quadratic inputs in workflow/scan. The separate final
surface step uses only vertex displacements. All samples refer to the
undeformed mesh. No interpolation in time, remeshing or optical feedback.

transfer 的 surface_history 操作沿用 surface 的参考网格、坐标和测点。
从同一装配求解绑定 times_s、history_K 和 snapshots，按 snapshot_indices
顺序输出，核对各时刻漏点和位姿拟合状态。自动使用二次单元边中点，
给出 tetrahedra 可同时查询单元应力及牵引。datum_nodes 指定至少三个
不共线节点作随动基准。对 projected_m 加残差，依次施加 relative 和
datum 变换，或直接取 deformed_m，避免重复运动。二次位移请用 series，
单独的末时刻 surface 步只取顶点位移。无时间插值、重剖分或光学反馈。

## Instrument face exchange / 仪器面交换

```sh
os-physics --run-example workflow/instrument --fields steps/surface/fields
```

Use transfer operation instrument with source, frame, packet, instance,
face, observation and index. The example feeds a synthetic subset of
[Mech observe](https://github.com/JunLin615/os-mech/blob/4aaa65afc94c96e04954efefe855059d5789a540/docs/observation.md).
Declare the same right-handed world frame as the FE observation.
vertices_mm already includes the part transform. Select one triangle_faces
label in that packet only. The adapter takes the tagged P1 motion at
history index, preserving the original CAD vertices plus interpolated
displacements. Check mapping for distances, temperature and missing indices.
Any miss suppresses both outputs.

[Optics Pose](https://github.com/JunLin615/os-optics/blob/edf7a9e28d51be02d736c5dc08bbd1c3da8c2996/src/os_optics/math/pose.py)
takes rotation and translation_mm as arrays and applies once to local_mm.
The latter includes residual shape in reference coordinates. rms_m refers
to the original FE area fit. The separate mapping.pose fits projected
samples with equal weights. [Render scene](https://github.com/JunLin615/os-render/blob/393e3ab8674db05e403b78e44636a332b20abd12/os_render/scene.py)
receives physical world vertices directly in mm. With both engines on
the Python path run `python -m benchmarks.instrument_check`. Calling check
with those native source modules in isolation gave 7.11e-15 mm maximum
coordinate difference for five vertices and four triangles.

Optional absorbed takes points_mm on the **deformed** FE face, integrated
power_W and total_W. Check return_heat.unmapped_W and balance_error_W
before using nodal_power_W in nodes order. This maps one external update,
without CAD pick, solid meshing, optical tracing or iteration.

使用同一右手世界系，Mech 点已含装配位姿，面号仅在当前包内有效。
合成输入只含所需字段。按 index 取 P1 观测面位移，插值到原 CAD 顶点。
查看 mapping 距离、温度和漏点，缺点时不发几何。Optics 的 local_mm
已含参考系残差，只应用一次旋转和平移。rms_m 为原有限元面面积拟合，
mapping.pose 另按投影点等权拟合。Render 直接取世界系毫米坐标，
无显示放大。隔离调用两个原生源码模块，五点四三角形最大坐标差
7.11e-15 毫米。可传 absorbed 中的热态有限元面交点 points_mm、各点功率
power_W 和总功率 total_W，检查漏功率与热账后按 nodes 顺序取节点热源。
仅单次交换，未执行 CAD 拾取、体剖分、光学追迹或迭代。

## CAD pick to reflected rays and heat / 从拾取到反射与回热

```sh
os-physics --run-example analysis/instrument_heat --fields case/metadata/instrument,observations/optic/history/1/area_mean_K
# Optional native cross-check from this checkout with the installations below
python -m benchmarks.instrument_loop
```

The standalone input preserves the native observation and pick of a synthetic
10 mm cube (world frame bench, origin at the minimum corner). Rebuild with
[Mech 4aaa65af](https://github.com/JunLin615/os-mech/tree/4aaa65afc94c96e04954efefe855059d5789a540)
and compare against [Optics edf7a9e2](https://github.com/JunLin615/os-optics/tree/edf7a9e28d51be02d736c5dc08bbd1c3da8c2996).
We installed both local checkouts alongside Physics using
`uv pip install . ../os-mech ../os-optics` on Python 3.12.14.
The benchmark calls build, observe and pick, then compares hit points,
directions, nodal heat and temperatures. It needs no display.

In import_contact set instrument.packet and pick from the same pose,
observation to a named P1 face, frame to the common world frame and source
to the beam provenance. instrument.register checks the packet ID, pick
triangle, vertex coverage and full oriented coplanar overlap in metres
after converting Mech mm. The example uses the hot pad's −x face.
The two diagonals differ, so trace the actual FE triangles after registration.
Supply one schedule entry per thermal interval, null for darkness or a bundle
of origins_m, unit directions, incident power_W and one opaque absorptance.
Use beam origins upstream and away from the surface and its edges.
The physics backend uses world displacements. With backend optics, Pose
acts once on the reference points plus local residual in mm. The native
SurfaceG plane with triangular polygon aperture uses intersect and reflect.
Both take the nearest forward hit on this two-sided face, with no other
occluders, transmission, multiple reflections or finite spot model.

Each solve uses the same initial state and adds only the latest mapped
load to background heaters. At each interval end instrument.trace reports
reflected rays, misses, and projected watts on the hot P1 face. Uncovered
return hits stop the solve. residuals_W is the largest interval sum of
absolute nodal changes between the applied and freshly traced watts.
Inspect applied_nodal_W for the actual solved load. Use tolerance_W and
max_iterations to control convergence. Do not combine with retrace.
The example converged in three solves (2.1e−12 W final change). For 3 s,
1.5 W splits into 0.5 missed, 0.75 reflected and 0.25 absorbed. The two
insulated pads store 4 J electrical plus 0.75 J optical. Mean face
temperatures at 1, 3 and 10 s are 304.108, 306.685 and 303.783 K.
These are synthetic computations and a numerical cross-check. The mesh
is supplied independently. There is no CAD volume meshing or measurement.

独立输入保存原生 Mech 构建的合成 10 mm 方块观测包和拾取结果。右手 bench
世界系以最小角为原点。按上列提交本地安装后运行基准可重建两者。用
import_contact 的 instrument 指定同一姿态的 packet、pick、同系 frame、
光束来源 source 及带标签的 observation。register 将毫米转成米，核对
包号、拾取三角形、顶点和双向共面面积覆盖及方向。热端 −x 面两种剖分的
对角线不同，配准后追迹实际 P1 面。每个热区间的 schedule 给世界系起点
origins_m、单位方向 directions、各束入射 power_W 及统一吸收率 absorptance，
暗段用 null。起点应远离面，避开擦边。physics 用实际位移，optics 对参考点
加残差后只施加一次位姿，按毫米调用原生三角孔径平面求交与反射。仅考虑
一个双面不透明面，取最近前向交点，无其他遮挡、透射、多次反射或光斑积分。

每轮从相同初场重算，保留背景热源，仅叠加最新光热。末时刻交点回投热态面，
漏投即报错。residuals_W 为各区间节点功率绝对改变量之和的最大值，实际
加载见 applied_nodal_W。用 tolerance_W 和 max_iterations 控制，不与 retrace
同用。三轮收敛，末差约 2.1e−12 W。照射 3 s，1.5 W 中漏光 0.5 W、反射
0.75 W、吸收 0.25 W，总储热 4.75 J 含电热 4 J。1、3、10 秒面均温依次为
304.108、306.685、303.783 K。合成计算与独立数值核对，体网格另给，
无自动 CAD 体剖分或实测。

### Sequential mirrors and detector / 顺序反射与探测器

```sh
os-physics --run-example workflow/instrument_path --fields steps/mount/fields/case/metadata/instrument
```

Append instrument.path after the registered first mirror. Each subsequent
mirror needs a named observation and opaque absorptance. End with one
observation and nonnegative responsivity_A_W. Only the first face uses
the Mech pick. Later faces use named FE surfaces. The prescribed order
assumes clear space between separated surfaces. Missing any face ends
that ray. This does not search the assembly for unintended obstructions.

Call instrument.trace_path(observations, observation, index, bundle, path)
for a single snapshot. Original bundle ray indices persist through hops.
Reflection is internal. Incident watts equal missed, mirror absorbed and
detected watts summed together. The black detector converts all received
power to heat with ideal, non-loading current readout. centroid_m is the
power centroid in world coordinates or null without signal power.
Coupling sums heat on shared nodes. applied_nodal_W follows global node
order with path enabled. Energies and charge use interval-end values
held over each thermal step. Compare traced absorption against applied_J
within the accumulated iteration tolerance.

In this synthetic example four rays lose 0.5, 0.15 and 0.24 W at the
three apertures combined. Of 1.9 W incident, the two mirrors absorb
0.53 W and the detector receives 0.48 W. In 3 s the detector records
0.72 C and the assembly stores 3.03 J optical plus 4 J electrical.
Setting instrument.backend to optics with the Optics revision above
gave a maximum distance of 7.14e−18 m across 12 hit comparisons with
the standalone solver. Both share the same heat mapping. No measurements.

在已配准的首镜之后用 instrument.path 依次给出 observation 和吸收率
absorptance，末项改用 observation 和响应度 responsivity_A_W。后续面
直接取有限元命名面。假设各面分离，按顺序传播，漏光即终止，不搜索
其他遮挡物。各跳保留原光线编号。反射属内部传递，探测器全吸收并回热，
理想读出无功耗。centroid_m 为世界系功率质心，无光时为空。各面回热
在共节点累加，applied_nodal_W 按全局节点排列。能量和电荷按热步末值
乘时长。合成算例入射 1.9 W，三处漏光共 0.89 W，双镜吸收 0.53 W，
探测器接收 0.48 W。3 秒电荷 0.72 C，光热与电热共储存 7.03 J。
原生 Optics 与本地追迹独立核对交点，两者共用热映射，无实测。

### Nearest-hit heating / 最近交点光热

```sh
os-physics --run-example workflow/instrument_scene --fields steps/mount/fields/case/metadata/instrument
```

Set instrument.scene to `{"stops":["baffle"],"max_hits":8}` or pass scene to
trace_path. The registered face and path mirrors now form an unordered
set alongside the final detector and named black stops. At each interval
end and each coupling iteration the closest forward intersection wins,
including direct detector hits and repeated mirror visits. Only listed
two-sided surfaces participate. Use positive tolerance_m well below
surface separation, since reflected origins advance by that distance.
Avoid grazing and edge hits. Tied nearest hits and paths needing more
than max_hits intersections raise errors. Each hops entry groups accepted
rays by zero-based depth and observation. Missed rays escape, blocked
watts heat the stops. In this synthetic case ray 2 reaches the detector
directly. Rays 1 and 3 heat the baffle after one and two reflections.
In 3 s the detector absorbs 2.94 J (1.47 C), stops 1.17 J and mirrors
1.59 J. With 4 J electrical the insulated assembly stores 9.70 J.

设置以上 scene 或传给 trace_path。首镜与 path 中的镜面不分先后，
和末项探测器、stops 指定的黑挡片共同参与最近正向交点搜索。每轮迭代
在各区间末重算变形几何，允许直达探测器和多次返回同一镜面。仅含列明
的双面三角面。反射起点沿反射方向前移 tolerance_m，取远小于间距的
正值，避开擦边和掠入射。最近交点并列或超过 max_hits 即报错。
hops 按交点序号 depth（从零起）和面分组。漏光离开，遮挡功率回热。
合成例中第 2 号光束直达探测器，1、3 号分别反射一、二次后被挡。
3 秒探测吸收 2.94 J（1.47 C），挡片 1.17 J，镜面 1.59 J，加电热共储热 9.70 J。

### Hot film response / 热态膜系响应

```sh
os-physics --run-example workflow/instrument_coating --fields steps/mount/fields/case/metadata/instrument
```

In a scene, coatings keyed by mirror observation override the corresponding
scalar absorptance for powered hits. Use outward winding. Supply back_coatings for reverse incidence.
The table model linearly interpolates opaque absorptance at the hit's P1
temperature on the deformed triangle, without extrapolation. This synthetic
example gives 1.43905 C after seven solves. To recalculate a film with
[OS Photonics](https://github.com/JunLin615/os-photonics/tree/f03c4839b6824a9e2558e4ecded0681f9ab74d12)
available on the Python path and Node installed, run the following.

```python
from os_physics import examples, import_contact
job = examples.load("workflow/instrument_coating")["inputs"]["assembly"]
job["instrument"]["scene"]["coatings"]["optic"] = dict(
    model="photonics", source="Synthetic single film", temperature_K=[290,320],
    reference_K=300, wavelength_nm=600, polarization="s", substrate_n=1.5,
    layers=[dict(n=2, k=.1, dn_per_K=.0001, dk_per_K=.001,
                 thickness_nm=80, alpha_per_K=1e-5)])
audit = import_contact.solve(**job)["case"]["metadata"]["instrument"]
print(audit["transmitted_J"], audit["applied_J"], audit["charge_C"])
```

The local incidence angle and linear layer laws for n, k and fractional
thickness change are evaluated on each retrace. Each hit keeps the beam
calculation with its stack, ray, film samples and power ledger. Choose the
same wavelength throughout and a prescribed local polarization per coated
mirror. Polarization evolution is omitted. Reflected power continues,
film absorption heats the face and transmission exits the modeled system.
At the linked Photonics revision this synthetic run took five solves.
Of 5.7 J incident, 2.714199 J exited through the film and 2.985801 J
heated the assembly. Charge was 0.970069 C. No measurements.

scene.coatings 按镜面观测名覆盖原标量吸收率，用外向绕序，背面入射另给 back_coatings。
table 在热态交点取 P1 温度，分段线性插值不透明面吸收率，禁止外推。
合成安装例七轮得到 1.43905 C。上列 Python 需可导入链接版本的
OS Photonics 和 Node。每次重新追迹按热态三角面计算局部角度，
按温差线性更新 n、k 和厚度相对变化，逐点保留膜系、入射、响应与功率账。
全程选相同波长，各镜指定局部偏振，不传播偏振态。反射继续追迹，
膜吸收回热，透射离开系统。合成联算五轮，5.7 J 中透射 2.714199 J，
回热 2.985801 J，电荷 0.970069 C，无实测。

### Resume optical iterations / 光热迭代断点

```python
import json
from os_physics import examples, instrument
job = examples.load("workflow/instrument_coating")["inputs"]["assembly"]
part = instrument.advance(job, 3)
while part["status"] == "paused":
    saved = json.dumps(part["checkpoint"], allow_nan=False)
    part = instrument.advance(job, 4, json.loads(saved))
print(part["fields"]["case"]["metadata"]["instrument"]["residuals_W"])
```

Supply the same JSON import_contact job and software environment on
resume. Save the checkpoint between calls. Each call runs at most the
specified additional full contact histories. The checksum covers the
next interval-by-node watt array and residual history and binds them to
the job and compiled case. It does not check software versions. Only
converged calls return fields. The original total max_iterations still
applies and unresolved exhaustion raises an error. This resumes between
optical updates, with full thermal history rebuilt for each solve.
The synthetic 3+4 run matched every uninterrupted output field in one
environment, ending at 2.68e−10 W.

断点在光热外迭代之间。每次最多增加指定次数的整段接触历程求解，
每轮从初场重算。保存 checkpoint，恢复时使用相同的 JSON 装配输入
和软件环境。校验涵盖下轮各段节点功率和残差历史，绑定原输入与编译
工况，不查软件版本。只在收敛后返回场。仍受原 max_iterations 总限
约束，耗尽未收敛即报错。同环境合成例分 3+4 轮与连续计算全部字段
相等，末差 2.68e−10 W。

### Transmitted paths / 透射再入

Run `os-physics --run-example workflow/instrument_splitter`. A scene
coating may set `reenter: true` to follow both positive-power branches.
Table laws accept optional transmittance at every temperature, with
A + T ≤ 1. Photonics supplies T directly. Rays start in air (index 1) by default.
Use matching incident_n (default 1) and real positive substrate_n
(default incident_n for tables) at each coating. Snell refraction uses
the deformed normal. Provide all relevant interfaces explicitly, with
a law for each illuminated side. Bulk loss is optional. Scattering and interference
between branches are omitted. Trace cost can double per hit. The same
tolerance shift applies to both branches. Follow original ray ID and
route (R or T at each split) through hops and escaped exits. Per-hit
transmitted_W includes routed power. Stage transmitted_W and integrated
transmitted_J count only terminal transmission. In 3 synthetic seconds
1.8 J reaches the rear detector, .9 J the stop and .3 J the splitter.

运行上述安装例。scene 膜系设 reenter 为真后追踪正功率反射与透射分支。
表格可逐温度给 transmittance，吸收率与透射率之和至多为一。Photonics
直接提供透射率。光默认从空气出发，各膜 incident_n（默认 1）须匹配入射介质，
substrate_n 为实正数（表格默认同入射）。按变形法线折射。显式列明各界面，
各受光侧单独给膜系。体损耗可选，无散射和分支间干涉。每跳成本可翻倍，两支均按
容差前移。按原光线编号与 route 的 R、T 序列查询交点与逃逸 exits。
交点透射量含继续追迹部分，阶段与积分透射量只计直接退出部分。
合成 3 秒后端探测器吸收 1.8 J，挡片 0.9 J，分光片 0.3 J。

### Polarization along split paths / 分支偏振

`os-physics --run-example workflow/instrument_jones` illuminates the
splitter with circular polarization. Each non-null scene bundle can
give jones_xyz, one unit transverse electric vector per ray in the
world frame (x,y,z as [real,imaginary] pairs). Power stays in power_W.
Each hop stores the incident vector and outgoing states continue in
their new transverse planes. The s axis follows incident × reflected
direction, falling back at normal incidence to incident × the least
aligned Cartesian axis (first on ties). Use s × direction for incident
and transmitted p, direction × s for reflected p. This preserves the
tangential amplitude convention. Scalar mirrors preserve tangential
phase. Table channels s and p override fractions and may give constant
r_phase_rad and t_phase_rad (default zero). With Jones input Photonics
uses two 1 W probes per powered coating hit, overriding the fixed
polarization. Their complex r,t set phases and R,T set power fractions.
Keep wavelength fixed. Common propagation phase, depolarization and
coherent addition across paths are omitted.

本例圆偏振入射，3 J 中透射到探测器 1.5 J，反射到挡片 1.2 J，镜吸收
0.3 J。scene 每段可用 jones_xyz 给每条光线的世界坐标单位横向电场，
三分量逐一给实虚部对，功率另给。每跳记录入射态，输出转入新横截面。
s 取入射与反射方向叉积，正入射改用入射方向叉乘绝对投影最小的坐标轴
（并列取首）。入射和透射 p 为 s 叉乘传播方向，反射 p 反序，沿用切向
振幅符号。标量镜保留切向相位，表格 channels 的 s、p 分别覆盖功率系数，
可给常数反射和透射相位（弧度，默认零）。有偏振输入时 Photonics 改用
两次 1 W 正交探测，复振幅定相位，功率系数定能量。限单波长，无共同
传播相位、退偏和分支相干叠加。

To reproduce the live synthetic check, start from instrument_splitter
and replace the law as in the hot-film example, adding reenter=True.
Set each lit bundle's jones_xyz to [[[0,0],[0,0],[1,0]]].
[Photonics 8307a19](https://github.com/JunLin615/os-photonics/tree/8307a19c95f763af0cbdfa0e5ad122ce52d7d3ca)
gave 2.0295102 J detected, 0.5773055 J blocked and 0.3931843 J absorbed
in the film after five solves. 复算时从 instrument_splitter 出发，改用
前文热膜参数并加 reenter=True，各有光段用以上 z 线偏振。五轮联算，
数据为合成结果，无实测。

### Partially polarized illumination / 部分偏振照明

Run `os-physics --run-example workflow/instrument_mixed`. A scene
bundle can replace jones_xyz with coherency_xyz. For each ray give a
world 3×3 electric coherency matrix E[e e†] in [real, imaginary] pairs.
It must be Hermitian positive semidefinite, transverse and of unit
trace. Use power_W for total power. Unpolarized light along unit d
has matrix (I − d dᵀ)/2. The same two channel probes apply to the
entire mixture. For each outgoing path we transform by the complex
Jones operator, take the trace for its power fraction and normalize
the output matrix. Branches still add incoherently. This assumes
deterministic coatings without depolarization.

上述例子用 coherency_xyz 代替 jones_xyz。每条光线给世界坐标电场相干矩阵
E[e e†]（3×3 实虚部对），须为横向、厄米半正定、迹一，总功率另给。
沿单位向量 d 的非偏振光取 (I − d dᵀ)/2。混合态共用两次正交探测，
每个分支经复 Jones 算子变换，迹给出功率比例，归一后继续传播。无退偏，
分支间非相干。合成 3 J 入射中 z 线偏振占 75%，其余在入射面内，
热变形后探测器约 1.95 J，挡片 0.75 J，膜 0.30 J。无实测。

### Reverse incidence / 背面入射

For `instrument.trace_path` or a coupled scene, set bundle incident_n
to the real positive launch index (one value per bundle). Supply
scene.back_coatings by observation name, in the same format as
scene.coatings. The signed dot product of propagation direction and
deformed outward normal selects the side. Powered coating hits report
coating_side. The selected law must match the arriving index. Specify
layers in incidence order and indices in travel order for that side,
including any reverse table phases. Nothing is inferred from the
opposite law. Both sides deposit on the same thermal triangle. A
finite substrate needs separate interface geometry.

单次追迹与联算均可用光束 incident_n 给起始介质实正折射率。
scene.back_coatings 按观测名给背面数据，格式同正面。按变形外法线
与传播方向点积选侧，有功率的膜交点记录 coating_side。各侧按各自
入射顺序给膜层、折射率及表格相位，须匹配来光介质，不从另一侧推断。
两侧吸收都回到同一热三角面，有限厚度基底须另建界面。
例如从 1.5 介质向空气出射，背面给 incident_n=1.5、substrate_n=1、
reenter=true，入射角正弦 0.6 时透射角正弦为 0.9。

### Volume heating on split paths / 分支体吸收与回热

Run `os-physics --run-example workflow/instrument_bulk`. Give each
absorbing body a scene.bulk entry such as
`{"hot":{"source":"Synthetic","absorption_per_m":50}}`.
The scalar power absorption coefficient μ is constant per body,
independent of polarization. A length L leaves exp(−μL) of the power.
Every launched leg, including escaping rays, is clipped to the current
tetrahedra up to the nearest hit. Terminal transmission ends at the
interface. Select reenter to heat the transmitted path. Absorption
starts at the actual hit before the numerical origin shift. Each
crossed cell receives the exponential integral against its four linear
shape functions. Shared faces within one conforming mesh count once.
Use valid, nonoverlapping deformed bodies. Geometry alone selects the
absorber. Specify index changes with explicit interface laws.

The coupled solve assembles volume and surface heat together. For
standalone instrument.trace_path pass volume with frame, current
nodes_m, zero-based tetrahedra and cell_bodies (one name per cell).
Inspect bulk_segments (start_m measured from this leg's launch),
bulk_cell_tests (one scan of selected cells per leg), bulk_nodal_W,
bulk_absorbed_W and integrated bulk_absorbed_J. The synthetic 3 J run
deposits about 0.769 J in the substrate and 1.181 J in the detector.

scene.bulk 按实体名给来源和恒定功率吸收系数 μ（每米），偏振无关，
长度 L 后剩余比例 exp(−μL)。每段从真实起点到最近交点，含逃逸射线，
逐个检查指定实体的变形四面体。终端透射不再追踪，需用 reenter 才能
继续回热。按指数衰减对四个线性形函数积分，共形网格内部共享面只计一次。
请用无交叠、未翻转的实体。几何决定吸收区域，折射率变化须显式给界面。
联算时体热和面热相加。单独调用时 volume 给坐标系、当前节点米坐标、
从零编号的四面体和逐单元实体名。各段记录起点距离、长度、单元和功率，
另有检查代价、节点热源与积分能量。合成 3 J 中基底约吸收 0.769 J，
探测器 1.181 J，膜 0.30 J，挡片 0.75 J。未用实测。

### Directional absorption tables / 方向和温度相关的体吸收

Run `os-physics --run-example workflow/instrument_tensor`. An optional
increasing temperature_K vector in each body law takes one scalar or one
symmetric positive semidefinite 3×3 absorption_per_m matrix per knot.
Without knots give a constant scalar or matrix. A unit scene direction
d samples dᵀAd in the fixed scene frame. This describes directional
power loss, with no polarization selectivity or rotation of material
axes during deformation. Standalone volume needs nodal temperature_K
for tables. Coupling uses the current thermal iterate. Split the P1
temperature profile at knots without extrapolation, integrate optical
depth exactly and compute the variable-loss centroid by quadrature
through at most 60 optical depths. Segment records include endpoints.

在实体定律中给递增温度和对应标量或对称半正定矩阵，或直接给常矩阵。
单位传播方向按场景固定轴取二次型，未模拟偏振选择性或随形转轴。
单独调用传节点温度，联算采用当前热迭代场。沿线性温场在表结点切段，
拒绝外推。光学厚度解析积分，变系数热源形心数值积分至多 60 光学厚度。
合成 3 J 中基底 0.805252 J、探测器 1.144748 J，其余为膜和挡片。

### Paired film ports / 双端口膜系

Use `scene.update(instrument.filmports("sheet", s, p, source="...", temperature_K=[295,305]))`
with two archived OS Photonics filmports calculations for exactly the
same stack. Retain the original packets with the case. This replaces
both coating maps. Use polarized bundles at the packet wavelength.
Rows of S are outgoing, columns incoming, front first. The tangential
s and p amplitudes are already power-normalized. Use their squared
moduli as fractions of the ray power in W. The packet's incident and
outgoing W/m are specific to its excitation and are never ray powers.
Both ports must propagate. The two reference planes collapse onto one
thermal sheet, preserving coating phases but adding no free propagation.
The response stays fixed over the supplied temperature interval and
within angle_tolerance_deg of the respective incidence angle (default
1e-7 degrees). Recompute packets for other angles or temperatures.

With Node and [Photonics d68cd78](https://github.com/JunLin615/os-photonics/tree/d68cd788d0a1ceb46208e87af4c98bc93d5b5540)
on PYTHONPATH run `python -m benchmarks.reverse_ports`. Two independent
interface paths through the same film engine compare complex fields
and power on the back side.

同一膜系的切向 s、p 双端口计算按前后顺序给出功率归一矩阵，行出列入，
模平方乘光线瓦数。禁止把特定激励的 W/m 当瓦数。仅限同波长、双传播端口，
两参考面在热模型重合，保留膜相位，不另加传播。给定温区和角度公差内
响应固定，超出需重算。请保存原始包，调用会替换两侧膜映射。
合成 532 nm 双层膜 2 W 背面入射，探测约 1.520560 W、膜吸收
0.034551 W、反射 0.444889 W。与同一引擎反序膜层双探测的归一复场
和功率逐项差均小于 5e-16，非独立物理求解器或实测。

### Moving film ports / 变角温变双端口

Use `scene.update(instrument.filmports_grid("sheet", rows, source="...", temperature_K=[295,305]))`.
Each temperature row holds (s,p) packet pairs at the same increasing front
angles. Keep exterior indices and wavelength fixed. Use one stack per
temperature and archive the packets. Each polarized hit samples the moving
normal and P1 temperature. Bilinear weights in K and transverse momentum
n sin θ mix power fractions. Phases follow the argument of interpolated
complex amplitudes, avoiding artificial heating at phase wraps. Inspect
unit_probes for weights in row-major order and reference planes in nm.
Use a dense grid around zeros or rapid phase variation. Phase cancellation
and extrapolation are rejected. Only one incident port per ray is active.

With [Photonics a5fee07](https://github.com/JunLin615/os-photonics/tree/a5fee07a68bb93e556bf04ae2377d4b331da7dd2)
on PYTHONPATH and Node, run `python -m benchmarks.thermal_ports`.
Synthetic rotating sheet, 2 W at 532 nm. Compared with direct forward
and reversed beam calculations in the same engine, the two diagonal
knots on each side agree within 1e-14 W and 1e-14 in normalized field.
At 300 K and 30° front angle the largest differences are 2.48 µW and
0.000167. These are interpolation checks, without measured data.

温度每行按相同递增前侧角给出 s、p 包对，外界折射率和波长固定，
每温度一个膜系。按当前面法向、线性温度和切向动量在表内双线性插值，
功率取加权和，相位取加权复振幅辐角。拒绝外推与相位抵消，
过零或相位快变处应加密。单光线仅一端入射。上述合成算例以同引擎正反序
膜层直接计算对照，300 K、前侧 30° 留出最大功率差 2.48 微瓦，
归一场分量差 0.000167，无实测。

### Co-rotating dichroism / 随动二色吸收

```python
from os_physics import examples, workflow
job = examples.load("workflow/instrument_tensor")
bulk = job["inputs"]["assembly"]["instrument"]["scene"]["bulk"]
bulk["hot"] = dict(source="synthetic", electric_loss_per_m=[[0,0,0],[0,0,0],[0,0,100]])
audit = workflow.solve(**job)["steps"]["mount"]["fields"]["case"]["metadata"]["instrument"]
print(audit["bulk_absorbed_J"], audit["detected_J"])
```

Use a constant symmetric positive semidefinite power loss matrix per metre
in the reference frame, in place of directional absorption_per_m. Supply
reference_nodes_m alongside current nodes_m for standalone traces. Each
tetrahedron rotates the matrix by its deformation gradient's polar rotation.
Project onto the transverse plane and apply exp(−μL/2) to each electric
eigencomponent. Both Jones and coherency bundles pass their updated state
to subsequent cells and coatings. Heat uses the two separate exponential
centroids. Inspect bulk_segments for transverse_axes, incident_fractions,
eigen_loss_per_m and optical_depths. Straight rays, no retardance or
strain dependence of material values. Avoid grazing along interfaces
with different rotations.

参考坐标下每米功率损耗用常对称半正定矩阵描述，替换方向吸收定律。
单独追迹需给参考和当前节点。逐四面体用形变梯度极分解旋转材料轴，
投影到横向平面后按两本征分量分别衰减和积分热源形心。更新后的
Jones 或相干矩阵继续进入下一单元或膜系。直线段内无相位延迟，
不改变材料本征值，避免沿不同转角单元的分界面传播。
上例合成 3 J 输入，体热约 1.13926 J，探测约 0.81074 J。

### Co-rotating bulk retardance / 随动体双折射相位

Use electric_phase_rad_per_m for a constant real symmetric phase-rate
matrix in reference xyz at the bundle wavelength. An index perturbation
Δn gives 2πΔn/λ with vacuum λ in metres. Supply the material source and
wavelength provenance. Include electric_loss_per_m for simultaneous
dichroism, otherwise loss is zero. Both matrices rotate with the solid.
After transverse projection the Jones generator is iP − M/2 for phase
rate P and power attenuation M. Its exponential acts on a Jones vector
or on both sides of a coherency matrix with the adjoint on the right.
The two matrices need no common axes. Another matrix exponential integrates
local absorption and its first moment for P1 nodal heat. Inspect each
segment's transverse_axes, phase_matrix_rad, optical_depth_matrix and
heat_centroid_fraction (null for zero absorption).

Single wavelength, prescribed straight rays, no walk-off, mode splitting,
temperature dependence of material tensors or interference between routes.
For standalone traces supply reference_nodes_m as above. The synthetic
3 J workflow gives 0.732263 J bulk heat and 1.217737 J detected. An
analytic check in test_noncommuting_heat_moment integrates the loss
density z² exp(−z)/2 over unit length, giving 1−2.5/e total and 3−8/e
first moment for Jones and coherency input.

参考坐标中用常实对称矩阵 electric_phase_rad_per_m 给出指定波长的相位率，
折射率扰动 Δn 对应 2πΔn/λ，真空波长 λ 取米。记录来源和波长，可同时
指定 electric_loss_per_m，否则无体吸收。两矩阵随材料旋转，投影至横向
平面后联立求解，主轴可不同。按 exp[(iP−M/2)L] 更新 Jones 向量或相干
矩阵，相干矩阵右侧乘共轭转置。同步积分热源和一阶矩分配给 P1 节点。
每段可查横向基、相位矩阵、光深矩阵及热沉积形心比例。仅单波长直线
传播，无走离、分束、材料张量温变和跨路径干涉。合成 3 J 输入的体热
0.732263 J，探测 1.217737 J。非共轴解析检验见 test_noncommuting_heat_moment。

```python
from os_physics import examples, workflow
job = examples.load("workflow/instrument_tensor")
bulk = job["inputs"]["assembly"]["instrument"]["scene"]["bulk"]
bulk["hot"] = dict(source="synthetic single wavelength",
    electric_loss_per_m=[[0,0,0],[0,0,0],[0,0,100]],
    electric_phase_rad_per_m=[[0,0,0],[0,0,150],[0,150,0]])
audit = workflow.solve(**job)["steps"]["mount"]["fields"]["case"]["metadata"]["instrument"]
print(audit["bulk_absorbed_J"], audit["detected_J"], audit["balance_error_J"])
```

With Node and [Photonics 692a30e](https://github.com/JunLin615/os-photonics/tree/692a30e17b1b6cd44c374b6344bebb890e0df7b9)
on PYTHONPATH, compare a 10 mm synthetic half-wave path s → i p before
the coating to a direct i p launch. Both use the same filmports packets.
At 532 nm and 30° the 2 W input gives 1.624980 W detected, 0.033201 W
film heating and 0.341820 W escaped. The largest normalized detector
field component difference was 3.35e−16 or less. This tests composition
with one coating solver, without measurements.

用 Node 和上述 Photonics 版本复算 10 mm 合成半波片将 s 转为 i p，再进入
双层膜，与直接输入 i p 对照。两条路径共用同一膜系双端口包。532 nm、
30°、2 W 入射，探测 1.624980 W、膜热 0.033201 W、逸出 0.341820 W。
归一探测复场分量最大差小于 3.35e−16。无实测。

```python
import numpy as np
from os_physics import instrument
from os_photonics import solve

request = dict(task="filmports", wavelength_nm=532, angle_deg=30,
               incident_n=1., substrate_n=1.5,
               layers=[dict(n=[2., .01], thickness_nm=80), dict(n=[1.4, 0.], thickness_nm=45)])
packets = [solve(dict(request, polarization=pol)) for pol in ("s", "p")]
scene = dict(stops=[], max_hits=2, **instrument.filmports(
    "sheet", *packets, source="Synthetic two-layer stack", temperature_K=[295, 305]))
def plane(z):
    return dict(frame="bench", face=["window", str(z)], nodes=[0, 1, 2],
                points_m=[[0., 0., z], [.04, 0., z], [0., .04, z]],
                triangles=[[0, 1, 2]], history=[dict(time_s=1, temperature_K=[300]*3,
                displacement_m=[[0., 0., 0.]]*3)])

faces = dict(sheet=plane(0.), sensor=plane(-.01))
path = [dict(observation="sensor", responsivity_A_W=.5)]
s, p = np.array([0., 1., 0.]), np.array([np.sqrt(.75), 0., .5])
beam = dict(origins_m=[[.005, .005, .01*np.sqrt(.75)]], directions=[[.5, 0., -np.sqrt(.75)]],
            power_W=[2.], absorptance=0., jones_xyz=[[[0,0],[1,0],[0,0]]])
nodes = faces["sheet"]["points_m"] + [[0.,0.,.04]]
volume = dict(nodes_m=nodes, reference_nodes_m=nodes, tetrahedra=[[0,1,2,3]],
              cell_bodies=["plate"], frame="bench")
phase = np.pi/.02 * (np.outer(s,p)+np.outer(p,s))
law = dict(source="synthetic 532 nm", electric_phase_rad_per_m=phase.tolist())
rotated = instrument.trace_path(faces, "sheet", 0, beam, path,
                                scene=dict(scene, bulk=dict(plate=law)), volume=volume)
beam["jones_xyz"] = [[[0,x] for x in p]]
direct = instrument.trace_path(faces, "sheet", 0, beam, path, scene=scene)
for key in ("detected_W", "mirror_absorbed_W", "missed_W"):
    print(key, rotated[key], direct[key])
    np.testing.assert_allclose(rotated[key], direct[key], atol=1e-12, rtol=0)
a,b = [r["hops"][1]["hits"][0]["jones_xyz"] for r in (rotated,direct)]
print(np.max(np.abs(np.subtract(a,b))))
np.testing.assert_allclose(a,b,atol=1e-12,rtol=0)
```

### Coherent recombination / 相干合束

Continue the preceding two-path calculation, now treating the two launches
as simultaneous phase-locked inputs to a lossless coupler.

```python
inputs = [r["hops"][1]["hits"][0] for r in (rotated, direct)]
q = 2**-.5
for delta in (0., 133e-9, 266e-9):
    result = instrument.combine(inputs, source="synthetic matched paths",
        wavelength_m=532e-9, optical_offsets_m=[0, delta],
        unitary=[[[q,0],[q,0]],[[q,0],[-q,0]]])
    print([p["incident_W"] for p in result["ports"]], result["balance_error_W"])
```

Use the Jones hits as incident fields at separate matched mode ports
before detection. Do not count the original detector energies again.
Align propagation axes and spatial modes externally. Supply residual
optical path lengths in m, including propagation absent from the input
Jones phases. The convention is exp(+i 2π L/λ). The polarization-neutral
unitary matrix uses output rows and input columns of real/imaginary pairs.
The output fields use the same normalized convention. A zero-power port
has null polarization. Near a null the normalized phase is unreliable.
This operation is monochromatic and excludes feedback and partial coherence.

延用上例两条路径，假设同时相锁、空间模式匹配、传播轴对齐，取探测前入射场，
不重复计原探测能量。补充输入复场尚未计入的光程，矩阵按输出行、输入列给
实虚对，偏振无关且无损。两路各 1.624980 W，光程差 0、133、266 nm 时
首端为 3.249959、1.624980、约 0 W，次端互补，合计误差小于 1e−15 W。
零功率端无偏振，近暗端归一相位不可靠。单色，不含反馈或部分相干。

### Partial coherence / 部分相干

Scene hits accumulate optical_path_m from each launch, using each actual
leg length times incident_n. No numerical restart shift enters the length.
Bulk electric phase is additional to this baseline. Omit optical_offsets_m
in combine to use these paths. Explicit offsets replace the entire list.
Keep one wavelength and matched spatial modes. A supplied coherence matrix
gives E[a_i conj(a_j)] for unit mean-square scalar multipliers on the Jones
inputs, as real/imaginary pairs. It must be Hermitian positive semidefinite
with unit diagonal. Outputs carry normalized coherency_xyz (null at zero
power). Set cross_output=True for cross-port correlations.

场景按各段介质折射率乘真实长度累计光程，体相位张量另加，避免重复计入。
省略 optical_offsets_m 自动取各路光程，显式列表则全量替代。单波长模式
匹配下可给发射场随机复系数的相关矩阵，实虚对表示，须厄米半正定、对角为一。
各端口输出归一偏振相干矩阵，暗端为空，可设 cross_output=True 保留端口间互相关。
沿用上例，半相干同相输入使合计功率按 3 比 1 分配。

```python
partial = instrument.combine(inputs, source="synthetic equal paths",
    wavelength_m=532e-9, coherence=[[[1,0],[.5,0]],[[.5,0],[1,0]]],
    unitary=[[[q,0],[q,0]],[[q,0],[-q,0]]])
print(partial["optical_offsets_m"], [p["incident_W"] for p in partial["ports"]])
```

For an external intersection check, locally install
[OS Optics edf7a9e](https://github.com/JunLin615/os-optics/tree/edf7a9e28d51be02d736c5dc08bbd1c3da8c2996)
and use [Photonics ad9e895](https://github.com/JunLin615/os-photonics/tree/ad9e895303c9121691ed8cd34de16ace2b65b8c6)
on PYTHONPATH. In the half-wave example set backend="optics" only on the
rotated trace_path call. Keep the direct path on Physics. With displacement
alone, the adapter passes moved world points in mm with identity pose.
If supplying a pose, give rotation, translation_m and residual_m together.
The two paths gave the same detected 1.62497973 W and optical length
25.90990258 mm. Only intersection, pose and reflection geometry use Optics.
Both traces share the Physics polarization and thermal mapping code.

按上述版本本地安装 Optics，给半波片路径指定外部后端，直入路径仍用本仓。
仅有位移时按变形世界坐标转毫米，配单位位姿。分解位姿需同时给旋转、
平移与残差。两路探测功率与光程一致，半相干输出 2.437470 和 0.812490 W。
外部核对限几何求交、位姿与反射方向，共用偏振和热映射，无实测。

### Spatial overlap and cascades / 空间重叠与级联

Supply spatial_modes to combine or cascade. profiles contains one complex
scalar envelope per input as real/imaginary pairs on common transverse
samples. area_m2 gives positive quadrature weights. Use the same origin,
frame and phase reference, excluding separately supplied path phases.
mode_overlap normalizes each profile on this domain. incident_W must
already refer to that domain. Multiply the launch coherence elementwise
by the spatial Gram matrix (first field times conjugated second).
This assumes separable polarization and scalar profiles.

`instrument.cascade(inputs, [dict(unitary=U), dict(unitary=U,
path_m=[0.,266e-9])], source="test", wavelength_m=532e-9,
optical_offsets_m=[0.,0.])` returns one report per stage. U is the balanced
matrix above. Each path_m adds input optical lengths before that stage.
The reported unitary is cumulative. cross_xyz_W[i][j] is the unnormalized
3×3 output correlation E[F_i F_j†] in W as complex pairs. Each stage
acts identically on all samples with no differential spatial evolution.

输入复包络须共用横向采样点、参考系和相位基准，另给采样面积，勿重复
计入光程相位。按该域归一，功率也须对应同一域。空间重叠与发射相干矩阵
逐项相乘，假设偏振和标量包络可分。级联各级先加各路光程再混合，报告累计
矩阵和端口间未归一的三轴互相关，单位 W。所有采样点经历相同变换，
不含级间走离。test_cascade 合成单端 2 W 经两次均分，第二级前加半波光程
使输出从第一端切换到第二端。test_sampled_modes 面积比 1:3 时重叠 −0.5i，
补偿相位后首端 3 W，发射相干度减半后 2.5 W。

### Interstage walk-off / 级间走离

Use `instrument.grid_cascade(hits, stages, profiles=p, pitch_m=[dx,dy], **settings)`
with the same launch settings as cascade except spatial_modes.
Supply scalar real/imaginary pairs in port, y, x order in shared
transverse axes, one Jones vector per input. Profiles normalize to
incident_W on this grid. Each stage first applies per-input optical
carrier path_m, xy walkoff_m and vacuum paraxial envelope propagation
fresnel_m, then its unitary matrix. Distances default to zero. Include
the carrier distance in path_m yourself. Positive shifts increase the
sample index. The FFT boundary wraps. Pad the grid, resolve the phase
and check the window size. No apertures or vector diffraction.

每级先施加各路载波光程、横移和真空近轴包络衍射，再以幺正矩阵混合。
三项均按输入端口给米数，默认零。传播距离不自动加入载波光程。
复场顺序为端口、行 y、列 x、实虚对，采样间距按 x、y。
返回逐像素功率 pixel_W、端口总功率 port_W 和积分互相关 cross_xyz_W。
周期边界会绕回，需自行补零并检查窗口与间距。合成 2 W 单端均分，
错开一格再合束得各 1 W，反向移回再合束恢复 2、0 W。

### Launch calculated slab modes / 计算模式跨段走离

From the Physics checkout, set PHOTO to the OS Photonics checkout path
(tested read-only at cdd9aaf). Node produces synthetic TM mode data.

```sh
node -e 'const f=require(process.env.PHOTO+"/os_photonics/fdfdmode.cjs"); console.log(JSON.stringify(f({wavelength_nm:1550,polarization:"TM",spacing_nm:10,count:3,index_profile:[...Array(100).fill(1.45),...Array(50).fill(3.48),...Array(100).fill(1.45)]})))' > modes.json
```

```python
import json
from os_physics import instrument
with open("modes.json") as file:
    r = json.load(file)
q = 2**-.5
s = dict(unitary=[[[q,0],[q,0]],[[q,0],[-q,0]]])
shift = dict(unitary=[[[1,0],[0,0]],[[0,0],[1,0]]], walkoff_m=[[0,0],[1e-7,0]])
out = instrument.guided_cascade(r,[0,0],[2,0],[s,shift,s],source="Photonics cdd9aaf")
print(out["launch"], out["warnings"], out["stages"][-1]["port_W"])
```

Select orders from one lossless report. Verify transverse Poynting flux
per unit width, use its square root with electric phase and scale to
user-specified launch watts. lengths_m adds guide phase via effective index.
Inspect the original mesh/window diagnostics and returned warnings. The
relay is a scalar periodic one-row envelope along +z, invariant in y.
It omits facet coupling, longitudinal fields and back-reflection.

设置 PHOTO 指向只读 Photonics 检出。按单份报告选阶，核验正向单位宽度功率，
以通量平方根和电场相位组成标量包络，再按指定瓦数归一，导波段长度按有效
折射率计相位。沿 +z 传播，y 均匀，x 周期，不含端面耦合、纵场和反射。
合成基模有效折射率 3.1586128，2 W 均分后走离 100 nm，两端
1.88052944 和 0.11947056 W，与包络循环移十格的归一自相关 1±C 相符。
注意原报告扩窗、网格和截止诊断。

### Absorbing stops / 光阑吸热

Set stage absorptance by input port, y and x in grid_cascade or
guided_cascade. Apply it after propagation and before mixing. Transmitted
amplitude scales by √(1−A). No reflection or mask phase. Each masked
stage reports absorbed_pixel_W and absorbed_W. The balance subtracts
cumulative absorbed power. To drive quadratic_heat.solve use
`fluxes=instrument.absorber_flux(row, 1, nodes_m=x, faces=tri, origin_m=[0,0])`.
Supply disjoint triangles on a constant-z plane. Place the lower left
pixel corner at origin_m with increasing x then y. Assign actual physical
pixel widths, including the represented y width for a slab. The function
clips triangles against uniform pixels and averages watts over whole faces.

传播后、混合前按输入端口及 y、x 给吸收率，余量透过，无反射和附加相位。
以左下角给原点，平行 xy 且无重叠的面片需完整覆盖每个有吸热的像素。
均匀像素按交面积分摊，再在整片上平均。单行导模默认 y 宽同 x 间距，
其他宽度应另设实际 pitch_m。见 test_absorber_heat，合成 2 W 均分后
一路两像素吸收 0.5、0.25 W，透过合计 1.25 W。非对齐三角面热流密度
0.625、0.875 W/m²，绝热体两秒储热 1.5 J，错移漏映射拒绝。

### Finite ports and reflection / 有限域与反射

Use finite=True in guided_cascade or grid_cascade for integer pixel
translations with zero outside each window, no diffraction. Outside power
escapes before the input mask and cannot re-enter. Specify reflectance
like absorptance. Their sum cannot exceed one. reflected_pixel_W leaves
the forward relay without retracing. In the Node example above replace
the final call with

```python
stage = dict(s, walkoff_m=[[0,0],[1.25e-6,0]])
out = instrument.guided_cascade(r,[0,1],[1,1],[stage],source="Photonics a5346a8",finite=True)
print(out["stages"][0]["escaped_W"],out["stages"][0]["port_W"])
```

合成 TM 两个模式各 1 W，奇模移出半窗，逸出 0.5 W，合束后
0.75222781、0.74777219 W。有限窗仅整像素平移，不含衍射。
先裁剪再用逐像素反射率和吸收率，二者之和不超过一。反射功率单列，
不参与后续正向传播，不跟踪回程相位。默认仍为周期窗。

### Terminate a grid on solids / 实体截光

```python
from os_physics import instrument
stop = instrument.solid_stop(out["stages"][-1],0,nodes_m=x,faces=tri,
    absorptance=[.4]*len(tri),origin_m=[-1.25e-6,0,0],frame="lab",max_hits=4,samples=2)
print(stop["escaped_W"],stop["unresolved_W"])
```

Supply exterior triangles in a single frame and use stop["fluxes"] in
quadratic_heat.solve on the same reference mesh. The lower left corner
of the port is origin_m. Launch parallel +z rays from a samples × samples
midpoint lattice per pixel. Trace the closest two-sided opaque face and
specular reflections, optionally after adding vertex displacement_m once.
Only listed faces participate. Distribute absorbed watts uniformly over
each reference triangle. Check sensitivity to sampling, mesh and hit
budget. Avoid shared edges or coincident surfaces where the normal or
material is ambiguous. At the hit limit remaining power is unresolved.
This consumes a terminal output port without phase or coherent feedback.

给同框外表面和逐片吸收率，从端口左下角按每像素等分中点沿 +z 入射。
可加一次节点位移，按最近双面不透明三角形遮挡并镜面反射。仅列出的面参与。
按参考三角形面积均摊热源，接同网格二阶热解。达到反射预算的剩余功率
单列未决。避开法向或材料不唯一的共边与重合面，另查采样和网格。
test_solid_stop 合成两平行面间发出 3 W，逸出 1 W，首面吸热 0.5 W，
对面接收 1.5 W，两秒储热 4 J。限终端功率，未回送相干场。

### Padded vector diffraction / 补零矢量衍射

[Angular sampling and energy / 角谱采样与能量](angular_audit.md)

In the Node example above, use this stage with finite=True.

```python
stage = dict(s, angular_m=[2e-6,2e-6], walkoff_m=[[0,0],[105e-9,0]], padding=12)
row = instrument.guided_cascade(r,[0,1],[1,1],[stage],source="Photonics 8d637f3",
                                finite=True)["stages"][0]
print(row["port_W"],row["cumulative_filtered_W"],row["escaped_W"])
```

Use aligned +z ports and a nonnegative propagation distance for each.
An axis of length one stays invariant. Pad other axes by an integer factor
(default 3, minimum 2). Angular propagation replaces fresnel_m. At each
such stage Fourier transform the xyz envelopes, discard grazing and
nonpropagating bins and project onto the plane perpendicular to the forward
wavevector. Apply the relative phase (kz − k) z and the fractional translation.
Specify the on-axis phase separately via path_m. Crop before masks and mixing.
Check padding, pitch and aperture independently for wrap and sampling error.

The squared envelope norm is the relay's power convention. nonpropagating_W
and parallel_W are rejected input norms, excluded from heat. escaped_W is
propagated norm outside the crop. This omits evanescent transport, direction
dependent flux weighting, guide facet scattering and physical back coupling.
It cannot predict absolute outcoupling efficiency. test_angular uses a direct
2D plane-wave sum including the longitudinal component.

只读 Photonics 8d637f3 合成 TM 两阶各 1 W。有限窗沿 +z，单行沿 y 不变。
每段去掉掠射和非传播谱，再扣除平行于波矢的分量，两项过滤均不回热。
按相对轴向相位衍射并允许分数像素平移，载波另用 path_m。裁剪后才加掩膜。
补零 12 倍时过滤 1.470794 W、窗外 0.182010 W、输出 0.190325 和
0.156871 W。补零 3 倍输出 0.195357 和 0.159190 W，须查周期回绕。
采用包络平方范数，未含倾斜通量权重、倏逝场传输、端面散射及物理回耦，
不能据此判定绝对出光效率。
