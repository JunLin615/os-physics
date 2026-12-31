# Export tetrahedral fields / 导出四面体场

From an installed checkout, use fresh destination paths. Existing files are
protected from replacement.

```sh
python -m os_physics.export examples/solid.json solid.vtk
python -m os_physics.export examples/assembly.json display.vtk --display-scale 100
python -m unittest discover -s tests -p test_export.py
```

```python
import json
from pathlib import Path
from os_physics import solve
from os_physics.export import write_vtk

case = json.loads(Path("examples/assembly.json").read_text())
result = solve(case)
write_vtk("physical.vtk", case, result, display_scale=1)
```

Omit the result argument to compute it. When supplying a result, preserve
its original case, node and cell ordering. The exporter checks frame and
geometry consistency. It cannot detect every mismatched load or material.

The file is an ASCII legacy VTK unstructured grid with type 10 or 24 tetrahedra.
Coordinates in POINTS equal reference plus display_scale times displacement.
Zero (default) shows the input mesh and one shows physical deformation.
Other scales are for inspection only. Excessive scaling can invert cells.
Avoid applying a second warp to displaced geometry. All point and cell
fields keep physical values at every scale.

- Point vectors reference_m, displacement_m and deformed_m give reference
  coordinates, physical displacement and physical coordinates in metres.
- A solid with prescribed temperature changes exports delta_K. An assembly
  includes absolute temperature_K and nodal_power_W.
- Cells contain material_id (zero based) and the symmetric stress_Pa tensor
  in global axes, tension positive. Assembly cells also have flux_W_m2.
- Global FIELD metadata_utf8 contains decimal byte values of UTF-8 JSON
  recording frame, scale, kind and case metadata. Assembly includes absorption
  source and reference_K. Keep the original case with the VTK file. Some
  readers drop global fields, including meshio 5.3.5 in our readback check.

The exporter uses NumPy and buffers a full file in memory. The tests run a
further independent readback when meshio is installed in the test environment.

## 中文

运行上方命令或调用 Python 接口，目标文件必须为新路径。省略求解结果时自动计算。
自行提供结果须保留对应工况和节点、单元顺序，导出器只核对坐标系和几何一致性，
不能识别所有载荷或材料错配。

输出 ASCII 传统 VTK 非结构四面体网格。显示坐标为参考坐标加显示倍率乘真实位移。
默认零显示原网格，倍率一为真实变形，其他倍率仅用于观察。过度放大会使单元翻转，
请勿在已变形几何上再次叠加位移。节点向量 reference_m、displacement_m、
deformed_m 分别记录原坐标、真实位移和真实变形坐标，均以米计，不随显示倍率变化。
实体按输入记录温升 delta_K。装配体记录绝对温度 temperature_K 和节点功率
nodal_power_W。单元记录从零开始的材料编号和全局对称应力张量（Pa，拉为正），
装配体另含热流密度（W/m²）。

全局 metadata_utf8 存放 UTF-8 JSON 字节，包含坐标系、倍率、模型类型和工况元数据。
装配体还保留吸收来源和参考温度。请保留工况原件，部分读取器会丢弃全局字段，
本次 meshio 5.3.5 复读观察到该限制。导出过程在内存中缓存整个文件。

## Quadratic solids / 二次实体

Set `order` to 2 in a solid case or the assembly's `structure`. For example,

```python
case["structure"]["order"] = 2
write_vtk("quadratic.vtk", case, display_scale=100)
```

Each [VTK quadratic tetrahedron](https://vtk.org/doc/nightly/html/classvtkQuadraticTetra.html)
(type 24) references four vertices then six shared edge midpoints in local
order 01, 12, 20, 03, 13, 23. Midpoint displacements and reactions use the
mechanical solution. `reaction_N` includes free-equilibrium residuals at
unconstrained components. Cell stresses remain centroid samples, so the
file does not resolve their variation within an element.

Conduction still uses linear temperature interpolation. Midpoint temperatures
are endpoint averages. Integrated nodal powers stay at the thermal vertices
and are zero at the added midpoints. A transient file contains the final
snapshot with power from the final interval. Global metadata includes order
and, for transient results, time_s and power_scale.

实体工况或装配体的 structure 设置 order 为 2 时导出 VTK 24 型十节点四面体。
每条边只生成一个中点，位移和反力使用二次力学求解值。reaction_N 在自由分量上
表示平衡残差。应力仍为单元中心值，不含单元内变化。温度场沿边线性插值，
中点取两端平均。积分功率保留在原热学顶点，新增中点功率置零。瞬态导出末时刻状态，
功率取末区间的实际载荷。全局元数据记录单元阶次，瞬态另存末时刻和功率倍率。

## Named parts and snapshots / 命名装配与快照

```sh
python benchmarks/stop_cycle.py --emit 0 0 > cycle.json
python -m os_physics.export cycle.json loaded.vtk --snapshot-index 2
```

For `parts` inputs each cell carries a zero-based part_id mapped to
metadata.part_names in the embedded JSON metadata. The export uses
the compiled geometry and the original case source. A thermal time
index selects temperature, flux, motion and stress together. Power
belongs to the interval ending at that time, including additional
sources. Index zero omits nodal power because no interval precedes it.
The CLI requests the chosen snapshot directly. When passing an existing
result to `write_vtk(..., snapshot_index=2)`, first request the same
index in snapshot_indices. Index means position on the thermal time grid,
independent of snapshot list order.

With energy_audit enabled, cell elastic_energy_J integrates recoverable
solid energy. Where present, stop_nodal_N and foundation_nodal_N give
equivalent nodal forces on the solid (including P2 mids). Sum them once
with reaction_N for static balance. Cartesian reactions are also separated
for rollers. Take moments about reference_m, even for scaled displays.
Equivalent nodal forces cannot be interpreted as point pressures.

直接导出命名装配，单元 part_id 以嵌入元数据的 part_names 为零基索引。
按热时间网格编号取同一时刻的温度、热流、运动、应力和截至该时刻的区间
功率，初态无前序区间，省略功率。调用 Python 传入已有结果时需预先保存
该快照。能量核对开启后导出单元储能及限位、地基的等效节点力，包含二阶
中点。静力平衡时将这两类力与约束反力各计一次。力矩按原坐标计算，显示
比例不影响物理量。等效节点力不能直接当作点压强。

### Contact quadrature / 接触积分点

```sh
python benchmarks/free_shoe.py --emit > shoe.json
python -m os_physics.export shoe.json points.vtk --stop-interval 7
```

Use `write_stop_vtk(path, solve(case), 7)` for the same result. For a
transient parts or assembly case with local pressure feedback, each
vertex is an integration point in reference metres. The interval index
starts at zero. No display warp or nodal interpolation is applied.
The global metadata_utf8 JSON records frame, law source, start and end
seconds, bath K, pressure mismatch and totals. Keep this header when
a reader drops field data. Pressure is the final compressive magnitude,
while sample_conductance_W_K includes area and uses the last trial
pressure. sample_delta_K is end temperature minus bath evaluated
directly on thermal increments. Positive heat leaves the solid.

```python
import meshio  # optional
a = {k: v.ravel() for k, v in meshio.read("points.vtk").point_data.items()}
print(a["area_weights_m2"] @ a["pressure_Pa"], a["sample_heat_J"].sum())
```

The synthetic example gives 999.636 N and 0.175577 J. Readback checks
serialization only. The exact ramp integrates to 992.25 N. Refining
the pressure quadrature still matters.

局部压强反馈瞬态算例按从零开始的区间号导出，积分点位于参考系原坐标（米），
不放大、不向节点插值。保留文件头 metadata_utf8 的坐标系、定律来源、
起止秒数、浴温、压强残差和总量，部分读入程序会丢弃它。压强为最终受压幅值，
每点热导已含面积，取最后试算压强。温差为步末相对热浴的增量，正热量离开实体。
上述合成例读回 999.636 N 和 0.175577 J。解析斜坡积分为 992.25 N，
成功读回仍需另查积分误差。旧结果缺少逐点热导和温差时请用原输入重算。
Recompute older saved results from the original input if point conductances
and temperature differences are absent.

### Moving P1 contact / 移动一次接触面

```sh
python -c 'import json; from benchmarks.cut_shoe import case; print(json.dumps(case()))' > ../cut15.json
python -m os_physics.export ../cut15.json ../cut15.vtk --stop-interval 3
```

Use fresh paths. With `clip_P1`, `stop_surface` replaces the fixed point
cloud. Triangles index the compact point array and `node` identifies the
original vertex. Interpolate `signed_pressure_Pa` on each reference triangle
**before** taking the positive part. Its zero contour locates the front.
The last thermal trial uses `trial_signed_pressure_Pa`. Sum
`nodal_compression_N` and `nodal_heat_J` directly. These integrated shape
loads can be nonzero even at a vertex outside the pressure front. Recompute
early clipped results without `stop_surface` from their input. The export
checks both pressure integrals and thermal loads before opening the file.

请用新路径。切分模式按参考三角面导出，面索引指向紧凑点表，node 为原节点号。
先插值有符号压强再取正部，零等值线为接触前沿。热量按末次试探压强核算。
节点压紧力和热量已按形函数积分，直接求和，前沿外节点也可分到非零值。
早期切分结果若无 stop_surface 须从输入复算。写入前检查压强积分和热载荷。

## Contact steps / 接触装配分步结果

```python
from os_physics import examples
from os_physics.export import write_vtk, write_contact_vtk

mount = examples.solve("workflow/contact_scan")["steps"]["mount"]["fields"]
write_vtk("bodies.vtk", mount["case"], mount["result"], snapshot_index=1, display_scale=100)
write_contact_vtk("contact.vtk", mount["result"], 1)
```

For surface_contact, snapshot_index selects the zero-based mechanical
step, default last. Step 1 in this example ends at 3 s. For the CLI
use a resolved surface_contact input, --snapshot-index 1 for bodies or
--contact-cloud 1 for contact samples. Use separate fresh output paths.
Body fields include physical deformation, stress, reactions and available
temperature, thermal sink and foundation loads. Imported body_id indexes
body_names in metadata_utf8. Tie results also travel there. Some readers
including meshio 5.3.5 omit this global field. Retain the JSON results.

The cloud uses reference positions, even when displaying a magnified
volume. Use display_scale zero to overlay. Sample force_N and heat_out_W
are integrated quantities. Sum force_N within a patch to recover its
resultant. Keep weight_m2 for integrating densities. State codes 0, 1,
2 mean open, stick, slip. This cloud represents solver samples only.

surface_contact 的 snapshot_index 从零编号，默认末步，例中第 1 号步末为
3 s。命令行使用解析后的 surface_contact 输入，分别给 --snapshot-index 1
和 --contact-cloud 1，输出至不同新文件。实体保留真实位移、应力、反力和
可用的温度、热汇、弹性支承载荷。body_id 对应 metadata_utf8 的 body_names，
紧固件结果也在该字段。meshio 5.3.5 等读取器可能丢弃全局字段，请保留 JSON。
接触点云始终用参考坐标，叠加显示请取放大系数零。force_N 和 heat_out_W
为积分量，按面组直接累加，密度积分才需面积权重。状态 0、1、2 依次表示
张开、黏着、滑移。点云仅代表求解采样点。

### Replay a VTK exchange / 复算 VTK 交换包

Run outside the checkout after installation, with a new output filename.
Replace the revision string with your checkout SHA for traceability.

```python
from os_physics import examples, exchange

exchange.write("scan.zip", examples.load("workflow/contact_scan"),
    analysis="workflow", step="mount", source="Synthetic beam and mount",
    revision="local trial", display_scale=100,
    readings={"steps/mount/fields/result/history/1/input_J":
              dict(unit="J", absolute=1e-10)})
report = exchange.check("scan.zip")
print(report["views"], report["replay"]["readings"], report["within"])
```

Use `python -m os_physics.exchange scan.zip` to repeat the check.
With `--create request.json` the JSON object supplies all write arguments
except path. The ZIP contains exchange.json (format os-physics/exchange-1,
options and complete project) plus ordinary VTK files. Select a model
supported by write_vtk or import_contact, directly or as one workflow
step. By default export the final solid or all contact steps with their
point clouds. Set indices to a list of saved snapshots or contact steps.
Views compare bytewise with regeneration from stored JSON. A writer change
may affect that comparison. The separate solve checks only selected
scalars against user tolerances. Use trusted inputs that fit in memory.

安装后可在仓外运行，使用新文件名并将 revision 换为实际提交号。
合成例三步各有实体和接触点云，第二步输入约 0.8 J。包内 exchange.json
保存选项及完整工程。可选直接模型、import_contact 或流程中的一个步骤。
默认导出末态实体或全部接触步，indices 可选择已保存快照或接触步。
按存档字段重建 VTK 后逐字节核对，写入器变化也可能导致差异。
另行复算仅检查选定标量与指定容差，未验证全部字段的跨环境一致性。
限可放入内存的可信输入。普通 VTK 阅读器可单独打开解压后的视图。

### Mechanical pulse views / 机械脉冲场

```python
from os_physics import examples, exchange

exchange.write("pulse.zip", examples.load("workflow/pulse_monitor"),
    analysis="workflow", step="mount", pulse=True, indices=[0, 6, 7, 10],
    source="Synthetic heating and pulse", revision="local trial",
    readings={"steps/detector/fields/exposures/0/reading_rad/0":
              dict(unit="rad", absolute=1e-10)})
print(exchange.check("pulse.zip")["within"])
```

For import_contact use pulse=True to index the mechanical transient.
Read vibration/transient/i/stress_Pa in xx, yy, zz, xy, yz, zx order.
These P1 fields include frozen equilibrium stress plus the incremental
elastic tensor. Compute von Mises after adding tensors. Pulse VTK includes
total displacement in the translating base frame, total fixed reactions
and foundation loads, base-relative velocity, absolute acceleration,
temperature when available (updated with transient.heat) and the paired reference contact cloud.
Mechanical time starts at zero. The VTK metadata preserves the originating
stage and equilibrium time. Individual transient reaction_N and foundation_N
in the JSON remain increments. The complete project retains tie histories.

pulse=True 按机械瞬态索引。一次四面体应力按 xx、yy、zz、xy、yz、zx
排列，先把冻结平衡应力和弹性增量相加再求等效值。VTK 给平移基座系
总位移、总约束反力与地基力、相对速度、绝对加速度、可用时的温度（启用 transient.heat 时更新）
及配套参考接触点云。机械时钟从零起，元数据保留预紧步及平衡时刻。
JSON 瞬态 reaction_N 和 foundation_N 仍为增量，连接张力见完整工程。

## Read selected rows / 按行读取大场

```python
from os_physics import examples, field_store

result = examples.solve("workflow/blade_pulse")["steps"]["mount"]["fields"]
fields = dict(u=dict(path="vibration/transient/1/relative_m", unit="m", dtype="float64"),
              cells=dict(path="case/structure/tetrahedra", unit="index", dtype="int64"))
field_store.write("pulse-fields", result, fields, frame="mount", source="synthetic pulse step 1",
                  revision="local study", block_rows=3)
print(field_store.array("pulse-fields", "u")[2:5])
```

```sh
python -m os_physics.field_store pulse-fields
python -m os_physics.field_store pulse-fields --field u --start 2 --count 3
```

Choose a new directory. Move it as a unit. The last file, manifest.json,
lists source paths, caller-declared units, frame, revision, shapes and
NumPy files. Use --create job.json with case, optional analysis, fields,
frame, source, revision and optional block_rows to solve and export.
The solver still retains the full result. Only export conversion is
blocked and array reads are memory mapped. For trusted local results,
without integrity or replay checks. The displacement here is incremental
in the moving base, not total laboratory motion.

使用新目录，整体拷贝。最后写出的 manifest.json 保存来源路径、调用方
声明的单位与参考系、修订、形状和 NumPy 文件名。可用 --create job.json，
其中给出 case、可选 analysis、fields、frame、source、revision 和可选
block_rows。求解仍保留全结果，导出时分块转换，读取时只读映射。
限可信本地结果，不做完整性或复算验证。这里的位移是随动基座系增量。

## Solve directly to disk / 求解时逐步落盘

```sh
python - <<'PY'
from os_physics import examples, field_store
case = examples.load("surface_contact")
case["thermal"].update(initial_K=[320.]*8, capacity_J_m3K=[1e6], times_s=[0,.1,1,2])
case.update(friction_heat_to_faces=[.8], slip_substeps=3)
field_store.stream("pads", case, source="synthetic", revision="trial-1", stop=2)
PY
python -m os_physics.field_store pads --resume
python -m os_physics.field_store pads --replay-from 1
python -m os_physics.field_store pads/step-000000002 --field temperature --count 3
```

Use --stream job.json for the same keyword arguments (except directory).
Transient surface_contact only, fixed material pairs, no rail or external
checkpoint. Keep one writer on a trusted local filesystem. The solver keeps
the inputs, operators and current step, discards accepted history after writing
row.json and memory-mappable temperature (K), displacement (m) and pressure (Pa).
Each step directory becomes visible by rename after writing checksums.
A process interruption can leave ignored temporary files. This does not
guarantee durability on hardware failure. Resume checks the last step and
case identity, including caller-supplied source and revision. Keep the
same software environment. replay_from re-solves from the preceding state,
checking files and exact row equality through stop (exclusive). Start at
0 to check the entire history. No tolerance or cross-version equivalence
is implied. The geometry return includes the full prescribed clock even
when stop limits the computed interval.

限瞬态面接触固定配对，不含滑轨或外部检查点。--stream 读含 case、source、
revision 等参数的 JSON。可信本地目录单写入者，每收敛一步保存完整行与温度、
位移、压力映射文件，校验和写好后重命名提交，内存不积累结果历史。进程中断可
留下忽略的临时文件，不保证断电持久性。续算核对输入与末步，从原时钟和摩擦历史
继续。保持软件环境一致。replay_from 从前一步恢复，逐步校验文件并精确比较至
stop 前一行，索引从零起，零表示从头复算。返回几何含全计划时钟。

### Energy audit / 区间能量核对

`python -m os_physics.field_store pads --audit --start 1 --stop 3`
or `field_store.audit("pads", start=1, stop=3)` checks accepted steps
1 and 2 using their original clock. The default spans all committed steps.
Endpoint enthalpy integrates the vertex capacity law over the temperature
change, including the separate tie contribution. Compare summed_storage_J
against enthalpy_change_J. source_J sums prescribed nodal powers only.
Add friction_deposited_J and subtract rejected_J and enthalpy_change_J
to get imbalance_J. friction_external_J goes to rigid partners directly.
With friction_enabled false, slip work is recorded without heat conversion.
contact_out_J is signed from the first face, in patch order. Only rigid
patches count toward rejection along with fixed-temperature nodes and baths.
Ties and joints carry internal transfers, positive from a to b. This checks
the discrete ledger, without an independent mesh or equilibrium solve.

默认核对所有已提交步，start 含、stop 不含。按区间两端温度与节点热容律
重算焓变，含紧固件，和逐步储能之和比较。输入为指定节点功率积分加实际沉积
摩擦热。刚性对偶分走的摩擦热单列，未开启转换时仅计滑动功。接触热由第一面
流出为正，只有刚性支承、定温点和热浴计入散热。紧固件和接头按 a 到 b
记录内部传热。此项只核对离散能量账，未另作网格或平衡求解。

### Stream a named assembly and read sensors / 命名装配流式求解与观测

```sh
python - <<'PY'
from os_physics import examples, field_store
job = examples.load("analysis/import_contact")
job["thermal"].update(times_s=[0, .1, .4, 1], initial_K=dict(hot=320, cold=290),
                      capacity_J_m3K=dict(pad=1e6))
job["observations"] = dict(pad=dict(face=["hot","joint"], datum=["cold","mount"]))
field_store.stream("assembly", job, analysis="import_contact", source="synthetic",
                   revision="trial-1", stop=1)
PY
python -m os_physics.field_store assembly --resume
python -m os_physics.field_store assembly --observe --start 1 --stop 3
python -m os_physics.field_store assembly --audit
```

`import_contact.compile_case(**job)` resolves groups and prescribed loads
without solving. Stream with analysis="import_contact" to do this automatically.
The saved case contains resolved data and optional observation names. Use
`field_store.observe("assembly", observations=job["observations"], start=1, stop=3)`
to replace or add sensors after solving. Original step indices and end times
are preserved. Only requested steps' manifests and displacement and temperature
files are verified and mapped. Use replay for all fields. Vibration, instrument
coupling and iterative beam retracing still require import_contact.solve.

compile_case 只解析面组和指定载荷。流式传入 analysis="import_contact"
可自动编译并保存解析后的输入和可选观测定义。observe 可替换或新增传感器，
保留原步号和步末时刻。选取左闭右开区间，只校验该段清单和温度、位移文件，
映射后取数。全字段核验用 replay_from。振动、整机耦合和迭代再追迹需用 solve。

### Read and compare arrays in blocks / 分块读场与差异定位

```sh
python -m os_physics.field_store pulse-fields --blocks u --start 1 --stop 5 --block-rows 2
python -m os_physics.field_store pulse-fields --compare pulse-fields --block-rows 2
```

Replace the second directory with another export in **the same index
order**. In Python iterate field_store.blocks(directory, name, start=1,
stop=5, block_rows=2) for offsets and read-only views. CLI emits one
JSON object per block. field_store.compare(left, right) counts differing
scalars and returns the first and largest absolute differences with
zero-based indices and original values. Overflow of a float difference
gives null and an overflow flag. Missing or incompatible fields prevent
fields_equal. Source and revision are reported separately. No mesh
registration, tolerance or change to replay. Use trusted local arrays.
For stream steps the comparison reads only exported arrays, skipping
row JSON and checksums. Use --audit separately for stream integrity.

第二个目录可换成同索引顺序的另一份场。起行含、止行不含，命令逐块输出
JSON 行。比较按零基索引逐标量计数，同时给首个及最大绝对差和两侧原值。
浮点差溢出时最大值为空并标记。缺字段或路径、单位、类型、形状、坐标系
不同会报告，来源与修订另列。仅适用可信本地数据，不做配准、容差判定，
不改变严格回放。流式步目录只比较已导出的数组，完整性另用 --audit。

### Compare full records / 全记录差异

Run `python -m os_physics.field_store old.json --compare-json new.json --limit 8`
or call `field_store.compare_json(left, right, limit=8)` on decoded JSON.
Both records must fit in memory. Compare lists by index and objects by key.
Paths retain strings and integer indices separately. Count a missing subtree
or type change once at its root. Strings and booleans form the discrete
group. Check integer changes separately for indices and branch codes.
Each group retains the first limit examples. Float and integer groups also
retain the largest absolute change without comparing across units for a
decision. Signed zeros compare equal. Replay criteria are unchanged.

完整读入两份 JSON，按键和列表下标比较，路径区分字符串和整数。
缺失子树或类型改变只计根一次。字符串和布尔值归离散组，索引和分支
编号需另查整数组。每组保留前 limit 项，整数和浮点另列最大绝对差。
异量纲不可按大小判定影响，正负零相等。原复算判据不变。

### Verify a mesh permutation / 核实网格重编号

Use `field_store.register(left_mesh, right_mesh)` for right node and cell
indices in left order. Give frame, nodes_m and tetrahedra in both meshes.
Exact coordinates and unordered tetrahedron vertex sets must match.
At coincident nodes supply stable unique string node_ids on both sides.
Use `field_store.compare_registered(left, right, location="nodes")` or
`location="cells"` with each input containing mesh, name, unit and values.
Each value must already use the common frame and be independent of local
vertex order. This checks connectivity and alignment only. Verify material
IDs, boundary labels, loads and orientation-dependent data separately.

两侧给出相同坐标系、米制节点及四面体。按坐标精确匹配，核对无序顶点集，
重合节点须给稳定唯一字符串编号。返回按左侧顺序排列的右侧节点与单元下标。
同名同单位场按节点或单元重排后比较，限共用坐标系且不依赖单元局部顶点顺序
的值。另查材料、边界、载荷和定向数据，不含插值或近邻配准。

### Conservative field exchange / 异网格守恒传递

Run `node benchmarks/cell_transfer.mjs` after installation. This synthetic
client saves its inputs and checks the Python result with determinants
and centroid values. For 12x W/m³ on a unit right tetrahedron the two
half-volume cells average 1.5 and 4.5 W/m³ and receive 0.5 W together.

Use `python -m os_physics.field_store field.json --transfer-cells target.json`
or `field_store.transfer_cells(source, target, location="nodes")`. Supply
a field as above, with location in the CLI input. Target is a mesh.
Use continuous linear nodes or constant cells for scalar or array densities.
Integrals have field units times m³. The algorithm clips each candidate
tetrahedron pair and integrates affine functions on their intersection.
Check source_fraction and target_fraction separately. Incomplete target
averages are null. overlap_by_cell retains the partial integral. The default
relative volume tolerance is 1e-8. Use valid nonoverlapping straight meshes
in one frame, separately by material if required. No automatic registration,
unit conversion or equilibrium enforcement. Candidate search scans all
source cells for each target. Check thin intersections independently.

安装后运行上述 Node 脚本，独立用行列式和形心核对安装版 CLI。合成线性热源
分成等体积两格，均值 1.5、4.5 W/m³，合计 0.5 W。输入同前，命令行需
在源场内写 location，目标只给网格。节点线性或单元常量密度，支持多分量。
交叠多面体积分单位为场单位乘立方米。检查两侧覆盖率，目标格不全时均值为空，
部分积分仍保留。相对体积容差默认 1e-8。须共用坐标系、各网格内部无重叠、
直边四面体，必要时按材料分开。无自动配准、单位转换或平衡约束。每个目标格
扫描全部源格，薄片交叠需另查。

### Conservative nodal loads / 守恒节点载荷

Use `python -m os_physics.field_store field.json --transfer-nodes target.json`
or `transfer_cells(source, target, location=source["location"], nodal=True)`.
Both transfer modes use a median-split source bounding box tree. Nodal mode
requires complete target coverage and no unused target vertices. Check
incomplete_source separately for source loss. Integrating each target hat
function times the source field over clipped tetrahedra gives nodal_integrals
(field unit times m³). These are consistent loads, in W for W/m³ inputs.
The sparse P1 mass solve returns values in the original unit. It preserves
the overlap integral and first moments up to numerical error. It may ring
at jumps. Use the loads directly for heat input. No positivity limiter.

两种模式均按源单元包围盒树筛选。节点模式要求目标全部覆盖且无孤立点，
另查源侧缺失。交叠体上对目标形函数乘源场积分，得一致节点载荷，体热源
对应瓦。稀疏质量矩阵解给出原单位节点场，保持交叠总量及一阶矩，允许过冲。
安装后运行 `node benchmarks/cell_transfer.mjs`，交叉剖分例源强 1、4 W/m³，
按两子体解析形心独立核对五点载荷及投影回积分，总功率 5/12 W，
投影最小值 −0.625 W/m³。热源可直接使用 nodal_integrals。

### Nonnegative P1 projection / 非负节点投影

Use `--transfer-nodes target.json --nonnegative total` or pass
`nodal=True, nonnegative="total"` to field_store.transfer_cells. The
overlap integral of each nonnegative component is preserved. Compare
overlap_first_moment and projected_first_moment in field units times m⁴
along xyz. Use `moments` to require all three as well. Feasibility is
tested with linear programming before a constrained least-squares solve
(SLSQP, dense workspace for small meshes). An infeasible centroid raises
ValueError. Numerical failure raises RuntimeError. No automatic fallback.
nodal_integrals always reports the consistent input loads.

合成异向切分见 tests/test_transfer_cells.py。源强 1、4 W/m³ 的普通节点解最低
−0.625 W/m³，total 模式非负且保留 5/12 W，无法同时保持三轴一阶矩。
改为 1、3 W/m³ 后 moments 模式得到约 [0,4.5,2.5,2,0.25] W/m³，
总功率 1/3 W，一阶矩 [5/48,1/12,1/12] W·m。逐分量约束，限非负输入与
小网格。先验可行性与数值未决分别报错，不自动放松。原一致节点载荷另列。

### Integrate stored volume fields / 分块体积分

```python
from os_physics import field_store
from tempfile import TemporaryDirectory
import numpy as np
n = 100000
x = np.vstack((np.zeros(3), np.eye(3))) + np.arange(n)[:,None,None]*[2.,0.,0.]
data = dict(x=x.reshape(-1,3), t=np.arange(4*n).reshape(-1,4), q=np.tile([0.,12.,0.,0.], n))
spec = {k:dict(path=k, unit=u, dtype="int64" if k=="t" else "float64")
        for k,u in zip(data, ["m","index","W/m3"])}
with TemporaryDirectory() as root:
    folder = root+"/fields"
    field_store.write(folder, data, spec, frame="lab", source="synthetic", revision="local")
    del data, x
    print(field_store.integrate_volume(folder, "x", "t", "q", "nodes", block_rows=4096))
```

For a saved folder use `python -m os_physics.field_store FOLDER --integrate-volume x t q nodes --block-rows 4096`.
Choose nodes for continuous P1 or cells for P0. Optional start and stop
select a half-open cell range. Input fields can have trailing component
axes. The integral and xyz first moments use field units times m³ and m⁴.
Only the reader works in cell blocks with memory-mapped arrays. The example
builds the input in memory. Use valid disjoint straight cells, as overlaps
are counted repeatedly. Block order can affect floating point sums.

合成十万独立四面体，每个体积 1/6 m³、输入 0.5 W，合计 50000 W，
一阶矩 [4999970000,10000,10000] W·m。按单元区间读取，节点场按线性
形函数积分，单元场按常量积分。读侧内存映射，示例写入前构造完整输入。
重叠单元会重复计数，分块顺序可能影响浮点和。

### Generate and write in blocks / 分块生成和直接写入

```python
from os_physics import field_store
from tempfile import TemporaryDirectory
import numpy as np
n = 100000
def produce():
    for i in range(0, n, 4096):
        j = min(n, i+4096)
        x = np.vstack((np.zeros(3),np.eye(3))) + np.arange(i,j)[:,None,None]*[2.,0.,0.]
        yield "x", 4*i, x.reshape(-1,3)
        yield "t", i, np.arange(4*i,4*j).reshape(-1,4)
        yield "q", 4*i, np.tile([0.,12.,0.,0.], j-i)
fields = {k:dict(path=k, unit=u, shape=s, dtype="int64" if k=="t" else "float64")
          for k,u,s in [("x","m",[4*n,3]),("t","index",[n,4]),("q","W/m3",[4*n])]}
with TemporaryDirectory() as root:
    folder = root+"/direct"
    field_store.write_blocks(folder, fields, produce(), frame="lab", source="synthetic", revision="local")
    print(field_store.integrate_volume(folder, "x", "t", "q", "nodes", block_rows=4096))
```

Declare final shapes. Interleave fields freely but advance each field
from row zero with no gaps or rewrites. The producer chooses block sizes.
Use a new directory. An interrupted producer may leave partial arrays
without a manifest. Readers require the manifest written after completion.

预报最终形状，逐字段从第零行连续写入，字段可交错，块长自定。使用新目录。
合成十万四面体不构造完整输入，积分仍为 50000 W。生成中断可留下部分数组，
不会发布完成清单。沿用原只读接口。求解器自身的内存需求另计。

### Map into stored target cells / 向在盘目标网格分块映射

`field_store.transfer_to_store(source, target_folder, new_folder, nodes="x",
cells="t", location="nodes", provenance="synthetic source and target",
revision="local", block_rows=4096)` accepts the same in-memory source as
transfer_cells. Keep its spatial index and coverage totals in memory.
Read the target in blocks and write x, t and cell mean in target order.
Supply both inputs' provenance. Require disjoint valid meshes. Reject
incomplete target cells and excess integrated source coverage before
publishing the manifest. These checks alone cannot detect all duplicates
combined with gaps. Inspect incomplete_source and overlap_integral.
This P0 output preserves integrated input on the overlap, not its centroid.

源场和空间索引常驻内存，目标块读块写，按原序给出 x、t 和单元均值 mean。
需记录两端来源。输入须为有效无重叠网格。目标未全覆盖、跨块源覆盖过量
均不发布清单。重叠与缺口并存可能互相抵消。源未使用部分另报。
合成例见 tests/test_transfer_cells.py 的 test_direct_target_blocks，
每块一个四面体，节点线性场转为 1.5、4.5 W/m³，积分 0.5 W，
不保留原场一阶矩。

### Index source blocks / 源网格分块索引

`from os_physics import volume_map` then
`volume_map.transfer(src_folder, dst_folder, new_folder, field="q",
location="nodes", provenance="both inputs", revision="local", block_rows=4096)`.
Both stores use x and t by default. Keep a tree of source block bounds,
build a local tree for each candidate block pair and accumulate coverage
in temporary disk space (8 bytes per source cell). Order cells spatially
to reduce repeated scans. Compare block_pairs to the Cartesian product.
The same mesh validity and P0 coverage limits apply as above.

源与目标均用在盘场，默认共用字段名 x、t。常驻每个源块的包围盒树，
逐候选块对重建局部索引，另用每源单元 8 字节临时盘记录覆盖。
单元宜按空间邻近排列，无序时可退化为所有块两两扫描。
沿用上述网格和覆盖限制。test_disk_cross_cut 用两种剖分交叉映射，
每块一单元，双分量积分为 5/12、1/12，源未全覆盖计数另报。

Add `nodal_steps=0` for a lumped P1 field named nodal alongside mean.
It divides exact overlap shape loads by nodal volumes and smooths gradients.
Positive steps apply that many matrix-free consistent mass corrections.
Each sweep contracts the lumped-norm error by at most 2/3 in exact arithmetic
but may introduce negative values. Inspect last_max_change per component
and projected_integral. All target nodes must be used. Scratch arrays
require one nodal volume and up to three nodal vectors per node on disk.

设 nodal_steps=0 另写集中质量节点场 nodal，按节点体积分配交叠载荷，
保总量但会平滑梯度。正整数给出一致质量迭代遍数，每遍重读目标网格，
不组装全局质量矩阵。精确算术下集中质量范数误差每遍至多余 2/3，
可能出现负值。须使用所有目标节点，查末遍最大改变量与积分。
test_disk_nodal 的两分量线性场经 72 遍复现，集中与一致结果积分各为 0.5。

### Stream transient P2 heat / 二阶热求解逐步写盘

Use `quadratic_heat.stream(new_folder, frame="bench", source="pair",
revision="local", block_rows=4096, **case)` with transient quadratic_heat.solve
inputs. The sparse operators and current solve stay in memory. Each accepted
endpoint writes temperature in vertex then mid_edges order and absolute
cell_mean in tetrahedron order. Read with field_store.array and reshape
to (number of intervals, −1). The initial condition is excluded. Each
interval has input, stored, rejected and imbalance in J. peak is the
largest endpoint nodal temperature in K including edge nodes.

直接传入瞬态参数，保留稀疏算子和当前求解向量，分块写出每步末温度
（先顶点后边中点）和各单元绝对均温。按时间区间数重排，不含初值。
区间能量单位 J，外排为正，内界面传热不重复计入。峰温只取步末节点，
不含单元内部或步内极值。test_stream_intervals 中双棱柱加热 1 W，
两段各储热 1、2 J。按步写出，整程完成后才发布清单，不支持断点恢复。

### Live P2 heat clock / 动态二阶热时钟

Call `quadratic_heat.journal("run", frame="bench", source="pair", revision="local", times_s=clock, **case)`
with transient quadratic_heat.solve inputs excluding times_s. Supply a
one-pass iterable of absolute seconds, including the initial time.
Each completed interval publishes a step-000000000 style field store
by directory rename. Read temperature or delta with field_store.array
(vertices then sorted unique edges), cell_mean in K and row.json for
end time, nodal peak and power balance in W. Keep one writer on a
trusted local filesystem. After interruption pass resume=True and the
entire time prefix followed by new times. This checks all committed
file hashes and rebuilds operators once. It uses the final saved delta
for the next solve. Time and model data must match. No within-step
peak bound or power-loss durability guarantee.

传入包含初时刻的可迭代绝对秒数，无需预知长度。每步完成后独立发布，
中断可从最后完整步的温差续算。重传原时序前缀并追加时刻，逐步校验文件、
模型与来源。温度按顶点再按唯一边字典序排列，单元均温为 K，步末节点峰温与
功率账见 row.json。限可信本地单写者，未保证掉电持久性和步内峰温。

### Positive iterative projection / 非负迭代投影

Use `nonnegative=True` with `nodal_steps` in volume_map.transfer for
nonnegative source components. Each sweep projects onto the nonnegative
simplex in the lumped mass norm, using repeated block passes to find a
common offset per component. Total overlap is preserved even before
convergence. Inspect last_max_change and compare sweep counts. No first
moment constraint. In test_disk_positive, 72 sweeps on the 1 to 4 W/m³
jump recover the small dense constrained solution and 5/12 W.

分量非负时可逐遍约束节点值，每分量按集中质量加权，以分块扫描求共同偏移。
迭代中也保持重合域总积分，不约束一阶矩。检查末遍变化与迭代次数敏感性。
合成阶跃算例 72 遍后与小型稠密约束解相符，总功率 5/12 W。

### Order blocks by position / 按位置组织块

Before transferring scattered cells call
`volume_map.spatial_sort(src, dst, cell_fields=["q"], node_fields=["p"], provenance="trial", revision="local")`.
The copy includes x, t and only the named extra fields. Node numbering
stays fixed. original_cell maps each output cell to its zero-based source
row. A temporary SQLite index orders cell centroids by 21 bits per axis
in the mesh bounding box. Allow disk space for the index and new store.
Compare block_pairs before and after. Large or elongated elements can
still span many blocks.

显式列出需保留的额外单元场和节点场，生成新目录。节点不重排，
original_cell 指向原单元行号。按包围盒归一化单元中心，以每轴 21 位
交织码在临时 SQLite 索引排序。需额外磁盘，长单元仍可能跨多块。
可比较 transfer 返回的 block_pairs。

### Open-ended histories / 不定长历程

```python
from os_physics import field_store
spec = dict(frame="lab", source="synthetic", revision="run1", case={"mesh":"adaptive"},
            fields=dict(t=dict(path="T",unit="K",dtype="float64")))
j = field_store.Journal("run", **spec)
j.append(dict(time_s=0,T=[301]))
j = field_store.Journal("run", resume=True, **spec)
path = j.append(dict(time_s=.4,T=[300,302]))
print(j.count, j.read(0), field_store.array(path,"t"))
```

Single writer on trusted local storage. Supply JSON states including any
changing geometry and restart variables. Each strictly increasing time
commits a complete row plus selected arrays by directory rename. Resume
checks all steps and provenance. This costs one full history read. No
power-loss durability guarantee or automatic state projection.

本地单写者，逐步给出严格递增时间和可序列化状态。可变行数，变网格时自行
记录几何和重启变量。目录改名发布整步及指定数组。重启通读既有记录并核验
来源和文件，不保证断电持久性，不自动投影。示例从一节点变为两节点。

### Persist bench recovery / 台架长周期恢复

```python
from os_physics import bench, posts
job = dict(posts.periodic(), cycles=3, max_extra_cycles=4)
kw = dict(job, revision="run1", source="synthetic")
report = bench.journal("cycles", **kw)
recovered = bench.journal("cycles", resume=True, **kw)
print(recovered["continuation"])
```

Use a fresh directory and the identical job and solver revision after
interruption. Accepted seating, repeated cycles and cooling extensions
are committed stepwise with contact, tie and thermal state. Resume
rebuilds operators and reads full history into memory. Static targets,
detector fits, decisions and any simulated pulse are recomputed.

使用新目录，重启保持输入和求解版本不变。逐步保存就位、周期、冷却展期的
接触、杆芯和温场。重启重建算子并载入全部历史，重新计算稳态、探测器、判据
及模拟脉冲。此例三轮加两轮确认。另见 test_bench_continue，冷却展期中断后
恢复到 721 秒触发，完整报告与不中断求解逐项一致。

### Constrain centroid in disk projection / 分块非负投影保矩

Set `nonnegative="moments", nodal_steps=72` in volume_map.transfer to
constrain total and three first moments on every sweep, including the
initial lumped estimate. For each component the dual solve uses four
unknowns and a disk array of basis centroids (consistent mass times
coordinates divided by row sums). Inspect overlap_first_moment,
projected_first_moment and last_max_change. Check sweep convergence
separately. The normalized residual threshold is 1e−11 times the total.
Failure can mean either infeasibility or an unresolved dual iteration.

总量及三轴一阶矩按各分量约束，使用形函数质心而非顶点，坐标按目标包围盒
归一化。每次投影最多 60 次对偶迭代，未决不自动降为仅保总量。
test_disk_moments 用两种交叉剖分对照稠密解，合成 1、3 W/m³ 阶跃保持
1/3 W 及三轴矩，另一路零输入保持零。1、4 阶跃拒绝，另由稠密法判不可行。

### OS Render observation picking / 原生选面读数

Use the optional OS Render Python environment for this example (tested
read-only at 393e3ab with Pillow, trimesh, manifold3d and NumPy). From
a Physics installation expose its checkout on PYTHONPATH. Load only
the scene into Render. Retain the matching packet to query physical data.

```python
from os_physics import examples,export
import os_render
import numpy as np
mount = examples.solve("analysis/recovery_pulse")["mount"]
packet = export.render_faces(mount["observations"],-1,source="synthetic",magnification=100)
s = os_render.Session()
s.request(dict(op="load",scene=packet["scene"]))
obj = packet["scene"]["objects"][0]
a,b,c = np.array(obj["vertices"])[obj["triangles"][0]]
normal = np.cross(b-a,c-a)
normal /= np.linalg.norm(normal)
ray = dict(origin=((a+b+c)/3+normal*.01).tolist(),direction=(-normal).tolist())
hit = s.request(dict(op="query",rays=[ray]))["results"][0]["hits"][0]
print(export.render_hit(packet,hit))
```

Supply synchronized P1 observations in one frame. Coordinates convert m
to mm after applying total displacement once. No extra pose transform.
Triangle weights sample the original physical fields. Select an unambiguous
hit and keep the same scene revision, since coincident surfaces or identical
geometry cannot identify a stale field. Check visibility at physical scale.

可选只读 Render 联测。向同一场景送入同框同时刻的一阶观测面，总位移只加一次，
不再叠刚体位姿。显示坐标转毫米，返回按重心权重插值的物理量。保留同一版数据，
重合面与同形异场不能仅靠位置区分，放大后可见性可能改变。合成台架 721 秒，
显示放大 100 倍时命中 optic，原始 x 位移 0.778537 µm，温度 300.015219 K。

### Quadratic face picking / 二阶面拾取

Pass solid.solve results as solid and/or quadratic_heat.solve results as
heat on the same mesh and clock. Each face uses four planar triangles
for visibility. render_hit lifts the barycentric hit back to the parent
and evaluates quadratic physical fields there. Magnified chords may
differ from the curved surface. Without solid, displacement is zero.

同一网格、同一时刻可独立给二阶力学和热学结果，边序分别核对。
每片按中点分四个平面三角形，只用于显示与可见性。拾取后回到母片
按二阶形函数求原场，不保证显示弦面与曲面完全重合。未给力学场时
位移按零。下例只读 Render 393e3ab，合成中央子片读数 302 K。

```python
from os_physics import export,quadratic_heat
import os_render
x=[[0,0,0],[.001,0,0],[0,.001,0],[0,0,.001]]
heat=quadratic_heat.solve(x,[[0,1,2,3]],[0],[1],300,generation_W_m3=6e6,
    times_s=[0,1],initial_K=300,capacity_J_m3K=[2e6],
    capacity_law=dict(reference_K=[300],slope_J_m3K2=[1e6],range_K=[[299,310]]))
packet=export.render_quadratic(x,[[0,1,2]],frame="lab",source="synthetic",heat=heat,time_s=1)
s=os_render.Session()
s.request(dict(op="load",scene=packet["scene"]))
ray=dict(origin=[.3,.3,1],direction=[0,0,-1])
hit=s.request(dict(op="query",rays=[ray]))["results"][0]["hits"][0]
print(hit["triangle"],export.render_hit(packet,hit))
```

### Rolling bench statistics / 台架滚动统计

Use `bench.rolling("cycles", 2)` during or after a journal run. For a
specific two-cycle window ending at nominal cycle 3 use through=3.
Only selected rows are read and checksummed. A single writer and a
contiguous journal prefix are assumed. Run full resume for a complete
audit. The window includes added confirmation cycles committed in periods.json.
It excludes seating, partial periods and cooling extensions. Resume an
older journal with the same inputs and provenance to rebuild this marker. Statistics weight each cycle equally.

按最近完整的周期（含已提交的追加确认轮）或指定末轮读取，逐步核验选中窗口，假定单写者且前缀连续。
不含就位、不完整周期与冷却展期。旧日志按原参数续算可补建 periods.json。逐轮给输入、滑功、固体及杆芯
采样峰温，按轮等权统计均值、最大值和总体标准差。全历史核验仍用续算入口。

### Stream repeated loads / 周期载荷逐步落盘

~~~python
from os_physics import bench, posts
assembly = posts.periodic()["assembly"]
args = dict(assembly=assembly, cycles=100, revision="local", source="synthetic")
bench.stream_cycles("long-run", through=2, **args)
print(bench.rolling("long-run", 2))
bench.stream_cycles("long-run", resume=True, **args)
~~~

Use a new directory and one writer. Seat once (seating_steps defaults to
one), then repeat the remaining assembly stages on the same clock. Store
each accepted field and contact state immediately. Resume checks the
committed prefix and continues even from a partial period. Only the current
period's load schedule and current restart fields are needed during stepping.
Restart scans prior steps and lists their paths. Provide space for every
step. Use bench.journal separately for detector, recovery and trigger decisions.

单写新目录，首次就位后按原时钟重复后续载荷，周期总数固定。through 指
本次算到的周期号。每接受一步就保存全场与接触状态，支持周期中断点续算。
推进时无需保留历次全场，重启会列出并核验历史步。rolling 仅读完整周期。
不计算观察面、曝光、恢复与脉冲触发。合成三轮中途重启逐步对照完整台架结果。

### Online exposure and repeatability / 在线曝光与判稳

```python
from os_physics import bench, posts
job = posts.periodic()
monitor = {k: job[k] for k in ("near", "far", "detector", "phase_check")}
kw = dict(assembly=job["assembly"], cycles=12, monitor=monitor,
          revision="online1", source="synthetic")
a = bench.stream_cycles("online", through=2, **kw)
b = bench.stream_cycles("online", resume=True, stop_on_confirmation=True, **kw)
c = bench.stream_cycles("online", resume=True, **kw)
print(b["completed"], c["first_confirmed_cycle"], c["latest"]["gates"])
```

Use a new directory. Keep monitor fixed on resume, including optional
missing_s on the absolute clock. Use named face observations and a passive
spot with phase_check windows, without blockers, separate exposures or
criteria. After each complete period the solver compares adjacent fields,
including tie cores, and integrates the spot currents and first moments.
It retains only adjacent periods of fields. On restart it rereads committed
periods to reconstruct confirmation and drift runs without solving them.
Stopping is optional and cannot discard later committed steps. Inspect
latest.repeatable separately from first_confirmed_cycle. Missing endpoints
can break a later pair. This check is independent of static recovery.

新目录按绝对时钟可加 monitor["missing_s"]，续算保持监测输入不变。
按命名面与被动光斑同相位曝光，不另加遮挡、曝光或判据。每轮结束核对
相邻两轮全场与杆芯温度，积分电流和一阶矩。仅保留相邻周期场。恢复时
重读已提交周期以还原连续配对数和漂移方向，无需重求力热场。可切换
早停，不截断既有记录。合成例第 5 轮首次确认，继续至第 12 轮连续 9 对
符合。另查最新一对，后续缺测可打断确认。与静态恢复分开，不能证明
无限期稳定。

### Resume from a gate checkpoint / 从周期判稳检查点续算

Add `kw["checkpoint"] = True` before the first online call above. Each
completed period atomically replaces cycle-1.json with the latest gates,
signed drift runs, pair counters and first confirmation. Use only with
trusted, unchanged local history. Resume checks case identity, checkpoint
checksum, the anchor step and any later fields. It reads
the last period again for comparison when advancing. Earlier files and names
are trusted. Before each step rename, bench-next.json announces its
index. Resume reads from the checkpoint through the announced step,
allowing an unpublished final step, and advances the clock from the
anchor time. Older journals without the index still enumerate names.
Keep the same writer version. Use a full scan after changing writers. An interrupted checkpoint write leaves the last
complete checkpoint or none. Later accepted steps are reused. Omit
checkpoint to verify and reconstruct the entire history independently.

上例首次运行前在 kw 加 checkpoint=True。每轮结束原子替换检查点，保存
曝光、连续漂移、配对计数及首次确认。仅适用可信未改动的本地历史。恢复
核对算例、检查点校验和、锚点步和后续场，推进时另读末轮作比较。
更早文件及步名须可信。每步提交前在 bench-next.json 预告序号，恢复
仅查锚点至预告步，末步允许尚未发布。时钟从锚点继续。旧库缺预告时
仍枚举目录。保持写入程序版本一致，换版后先做全量核验。写入中断后从旧检查点
或开头恢复，复用之后的已提交步。去掉该选项可独立全量核验并重建判稳状态。
