# From absorbed power to instrument readings / 吸收功率到仪器读数

After installing this checkout, run the synthetic example from the repository root.
安装后从仓库根目录运行合成例。

```sh
os-physics --workflow studies/assembly_workflow.json --fields steps/full/fields/temperature_K,steps/half/fields/temperature_K,steps/surface/fields/temperature_K,steps/surface/fields/uncovered_indices
```

A 1 mm tetrahedron has one vertex held at 300 K. Two absorbed powers
total 1 W. The second solve halves both rays and the declared total.
The final step samples the second solution on the illuminated face.
It passes the undeformed geometry, mesh frame, **total** displacement
and temperature together. The last probe lies outside the mesh.

| Check / 核对 | Expected / 预期 |
|---|---|
| Full input / 全功率 | 360, 405, 360, 300 K |
| Half input / 半功率 | 330, 352.5, 330, 300 K |
| Interior probe / 内部测点 | 335.625 K |
| Uncovered index / 未覆盖序号 | 4 |

The surface result includes covered_indices, projected_m, deformed_m
and the fitted pose. Use deformed_m directly, or combine pose with
residuals once. Applying the pose again to deformed_m double counts motion.
Check projection.mapped_W and balance_W on each assembly result.

合成四面体边长尺度 1 mm，顶点 3 固定 300 K。首步两束吸收功率合计
1 W，第二步复用原模型，同时减半两束功率及声明总量。末步将未变形
几何、网格坐标系、总位移和温度传给受光面。末点越界，按 covered_indices
对应已覆盖结果。检查各装配的 projection 下 mapped_W 和 balance_W。
直接使用 deformed_m 时不要再次施加拟合位姿。

## Reuse the workflow / 复用流程

```python
import json
from pathlib import Path
from os_physics.workflow import solve
from os_physics.export import write_vtk

job = json.loads(Path("studies/assembly_workflow.json").read_text())
job["inputs"].update(half=[0.05, 0.15], half_W=0.2)
steps = solve(**job)["steps"]
print(steps["surface"]["fields"]["temperature_K"])
write_vtk("reduced.vtk", steps["half"]["case"], steps["half"]["fields"])
```

Use a fresh VTK path. Each ordered step has a unique name and a case.
Use an inline object or an existing path such as inputs/part or
steps/full/case. With an analysis name the case contains named analysis
arguments. For example, a step with analysis=import_loads can feed a
later model through steps/import/fields/case if that step is named import.
Each bind entry replaces an existing input (left) with a copy of an
earlier field or shared input (right). Use null placeholders for new slots.
Numeric components index lists from zero. Slash characters cannot be
escaped within keys. Only backward references are available.

Supply several workflow paths or stdin (-). Each successful workflow
produces one JSON line. Omit --fields for all resolved cases and results.
An error stops that workflow, identifies the step when available and
allows other files to run, with final exit code 2. All fields remain in
memory during a workflow. Bindings perform no unit or frame conversion.
Use explicit conversion and transfer steps. The example uses linear
tetrahedra. Include the edge data for quadratic displacement sampling.

使用新的 VTK 文件名。步骤名唯一，case 可内嵌对象或引用输入、已解析的
早先工况。指定 analysis 后 case 为该分析的命名参数。例如名为 import
的 import_loads 步骤可将 steps/import/fields/case 交给后续装配求解。
bind 左侧为已有目标路径，可预留 null，右侧为共享输入或早先输出路径。
列表从零编号，键内的斜杠无法转义。每次复制，不改原模型。支持多文件
或标准输入，成功时每个流程输出一行，省略 --fields 可取每步完整输入
和结果。某步失败时停止该流程，继续其他文件，最终退出码 2。
流程保留各步完整场，需预留内存。绑定不换算单位或坐标系。例中为线性
单元，二次位移采样还需提供中边数据。

[Read the adjacent volume stresses · 读取测点相邻单元的体平均应力](transfer.md#adjacent-cell-stresses-at-surface-probes--表面测点的相邻单元应力)
with `--fields steps/surface/fields/cell_samples`.

## From a tagged mesh to load and vibration cases / 同一网格的受力与振动工况

```sh
os-physics --analysis import_solid studies/import_solid.json --fields case/metadata/patches,case/fixed,node_sets,unlabelled_faces
os-physics --run-example workflow/coupon --fields steps/static/fields/reaction_N,steps/vibration/fields/frequency_Hz
```

The first command resolves the tags without solving. The second solves
both cases. In Python use the same input or replace mesh.text with
local ASCII MSH 2.2 text. Revise the expected patch geometry when the
design changes intentionally.

```python
from pathlib import Path
import json
from os_physics import solve
from os_physics.gmsh import import_solid

job = json.loads(Path("studies/import_solid.json").read_text())
job["mesh"]["text"] = Path("examples/coupon.msh").read_text()
cases = import_solid(**job)
print(solve(cases["case"])["reaction_N"])
print(solve(cases["unloaded"])["frequency_Hz"])
```

Name each volume material. Use fixed_axes by face group (0, 1, 2 in
target axes), pressure_Pa positive inward or one traction_Pa xyz vector
in target axes per loaded group. Gravity is also in target axes.
Check original node and cell tags in metadata. The rotated synthetic
coupon has mass 2500 × 0.01³/6 kg. Under 100 kPa the reactions sum
to [−5, 5, 5] N. Optional free_modes returns an **unloaded** linear
solid_modes case with fixed axes only. It excludes pressure, gravity,
prestress and contact effects. For quadratic statics or named roller
and stop supports omit free_modes. Import checks do not establish
structural stability. Run the resulting case to verify constraints.

第一条只解析标签，第二条同时计算受力和卸载振动工况。mesh.text 可替换为
本地 ASCII MSH 2.2 文本。按体组给材料，按面组给目标系固定轴 0、1、2。
每个受载面组使用向内为正的均匀压力或目标系三分量面力，重力也用目标系。
检查 metadata 的原始节点、单元编号与预期测区。设计有意改变时同步更新
预期几何。旋转试件质量为 2500 × 0.01³/6 kg，100 kPa 下总反力为
[−5, 5, 5] N。free_modes 只为线性单元、固定轴生成卸载振型工况，
不含预应力、重力、压力与接触效应。二次静力、导向或限位支承需省略
free_modes。导入成功后仍需求解以检验约束。

### Drive a tagged face / 驱动带标签的表面

```python
from os_physics import examples
from os_physics.workflow import solve
job = examples.load("analysis/import_solid")
job["dynamic"] = dict(times_s=[0., 1e-7, 2e-7], mass_per_s=2., stiffness_s=2e-8,
                      pressure_Pa={"loaded face": [0., 1e5, 0.]},
                      support_groups=["clamp"], stress_cells=[0], observe=[3])
study = dict(source=job["source"], inputs=dict(part=job), steps=[
    dict(name="mesh", analysis="import_solid", case="inputs/part"),
    dict(name="motion", analysis="sparse_history", case="steps/mesh/fields/dynamic")])
steps = solve(**study)["steps"]
print(steps["mesh"]["fields"]["dynamic_loads"])
print(steps["motion"]["fields"]["support_reactions"]["resultant_N"])
```

For linear elements with fixed axes, set `dynamic` to the options of
`base_history` or `sparse_history` (with `observe`). Import supplies
structure, source and nodal loads. Give a series on `times_s` for each
patch under `pressure_Pa` (scalar, positive inward) or `traction_Pa`
(target xyz vector). For `base_sweep` or `sparse_sweep`, replace
`times_s` with `drive_Hz` and each series with one peak amplitude,
optionally adding `pressure_imag_Pa` or `traction_imag_Pa`. Add
`counts` for the dense sweep. Base motion defaults to zero. Choose one
load type per patch and provide at least one loaded patch.
`support_groups` selects the union of named vertices for reaction output.

线性单元、固定轴支承下，`dynamic` 接受时程求解参数，含 `observe`
时用稀疏入口。导入生成结构、来源与节点力。对每个受载组按 `times_s`
给出正向朝内的压力序列或目标系 xyz 面力序列。扫频时换为 `drive_Hz`，
各序列换为单个峰值幅度，可加同形状的虚部。稠密扫频还要给 `counts`。
默认基座静止。至少给一组载荷，每组只选一种类型。用 `support_groups`
选取支承反力节点并集。

Loads are uniform per group. Each triangle gives one third of its
integrated force to each corner. Shared nodes accumulate contributions,
including constrained components. `dynamic_loads` records applied force
and moment about the target origin on the **input** grid or as phasors.
At 0.1 µs this synthetic pulse applies [5, −5, −5] N. Static gravity,
pressure and traction stay in the static case. Dynamics use the original
undeformed mesh. Verify time resolution separately.

组内载荷均匀，三角形积分力等分给三个角点，共用节点累加，保留约束分量。
`dynamic_loads` 按输入时间或相量给外力合计和关于目标系原点的力矩。
合成脉冲在 0.1 µs 施加 [5, −5, −5] N。静态重力、压力和面力保留在静力
工况中。动力计算使用未变形网格，时间分辨率需另行检验。

## Compare and replay whole workflows / 整体方案比较与复算

```sh
os-physics --run-example workflow/mounts --fields steps/post/fields/steady_rad,steps/direct/fields/steady_rad
os-physics --example analysis/mount_variants > mounts.json
os-physics --analysis variants mounts.json --fields rows
```

Set analysis to workflow inside a variants study. Edit shared inputs
once and measure any scalar step outputs. Each row is an independent
rerun against the unchanged base. Edit the source of a binding, since a
destination placeholder is replaced before solving. For full fields run
the edited base with --workflow. In Python use project.record with
analysis="workflow" and project.replay for selected readings with units
and absolute tolerances. A recorded workflow retains every step.

The synthetic fixed-beam comparison uses two planar mounts with different
lengths, bath conductances and heat capacities. One-sided 1 W gives
2.50 and 0.167 mrad steady drift. Both approach zero for a symmetric split.
Halving both bath conductances on each mount leaves the post outside
10 µrad at the last sample (20 s), so its sampled settling time and
delta are null. Samples are 0.25 s apart. The 20 s datum and sensor
metrics use index 80. Adjust those paths if the time grid changes.

variants 内设 analysis 为 workflow。修改绑定源，按完整步骤路径比较
标量。用 --workflow 运行修改后的 base 取全场。project.record 以
analysis="workflow" 保存流程，project.replay 按指定单位和绝对容差
复核读数。合成平面模型改变支承长度、散热热导和热容。单侧 1 W 时
接杆和直装稳态偏移分别为 2.50 和 0.167 mrad，对称加热时均接近零。
各支承两侧散热热导减半后，接杆至末次采样仍在 10 µrad 范围外，采样
稳定时间及其差值为空。间隔 0.25 s，20 s 基准角和相对位移取序号 80，
改变时钟时同步修改路径。结果仅限采样，未证明连续稳定。

## Inspect inputs before solving / 求解前查输入

```sh
os-physics --example workflow/assembly | os-physics --inspect-input --workflow --fields inputs/part/structure/materials/0
os-physics --example mesh_project | os-physics --inspect-input --fields layers/base/mesh/nodes_m,materials/alloy
os-physics --example analysis/coolant_waves | os-physics --inspect-input --analysis coolant_waves
```

In Python call os_physics.discovery.inspect_input(case, workflow=True,
paths=["steps/0"]). With inspection enabled, --fields selects input paths.
Omit it for the root. Objects list immediate members. Arrays give length
and a first-item summary. Append /0 or another actual index to drill down.
The full input is loaded. The report checks top-level call signatures
and known workflow links without solving. deferred_sources depend on
earlier outputs, deferred_signature marks an unresolved call, and missing
lists undiscoverable declared extension modules. Missing modules are
reported as data. Runtime field paths, values, units, optional branches
and native library loading still need verification.

启用 --inspect-input 后 --fields 查询输入路径，省略时查看根对象。
对象列出子键，数组报长度及首项概要，可接下标继续查。完整读入后
核对顶层调用签名和已知工作流连接，不求解。deferred_sources 需等上游输出，
deferred_signature 表示调用尚待核实，missing 列出声明的扩展模块中
无法发现者，作为数据返回。运行时路径、值、单位、按需依赖与动态库仍需实查。
