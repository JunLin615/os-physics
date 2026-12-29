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
