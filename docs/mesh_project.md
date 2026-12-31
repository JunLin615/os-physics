# Reuse a physical selection across meshes / 跨网格复用物理选择

```sh
os-physics --example mesh_project > bar.json
os-physics bar.json --fields layers/fine/audit,layers/fine/fields/temperature_K
```

Use a fresh file. The synthetic insulated bar has area 0.0001 m², length
0.02 m and conductivity 10 W/(m K). A 1 W surface input gives a 20 K
rise from the 300 K clamp. Delete thermal and set pressure_Pa to
{"heater":100000} for axial compression only. With order 2 and zero
Poisson ratio the end moves −2 µm. Use the returned layers/fine/case as
a standalone model or a workflow case path, with all resolved indices.

Each layer accepts either a [Gmsh](mesh.md) read input with explicit
length_m and frame, or frame, nodes_m, tetrahedra, cell_regions and faces
in SI. Native indices start at zero. Use positively oriented tetrahedra
and unique exterior triangles. Orientations of surface triangles are
resolved from adjacent cells. Optional expected uses Gmsh patch checks.
Map all local volume and surface names one to one to physical IDs through
regions and selections respectively. Assign a material to each region.
All layers use the same materials and [named thermal inputs](parts.md),
fixed_axes, gravity_m_s2, traction_Pa and pressure_Pa. Both mechanical
surface loads add if given together. Keep thermal data in SI.

The first layer is the reference. For multiple layers, each named patch
must be planar and keep its outward orientation, footprint and single
adjacent region. Inspect audit for uncovered area in both directions.
Choose tolerance_m and fractional coverage_tolerance for the geometry.
These checks cannot authenticate labels, detect all internal material
changes or verify a shared scale error. Supply independent expected areas
and coordinates. The model keeps full inputs and fields in memory.

用新文件导出合成绝热杆。截面 0.0001 平方米，长 0.02 米，导热率
10 W/(m K)，输入 1 W，从固定端 300 K 升高 20 K。去掉 thermal 并给
pressure_Pa 为 {"heater":100000}，二次元、零泊松比时端部压缩 2 微米。
每层的 case 可直接复算或作为工作流下一步输入。

各层 mesh 可用带 length_m 和 frame 的 Gmsh 输入，或给 frame、米制
nodes_m、正向 tetrahedra、逐单元 cell_regions 和外表面三角形组 faces，
下标从零起。regions 和 selections 把全部局部名分别一一映射为统一的
区域和面组身份。assignments 把区域绑定至共享材料。各层共用 SI 制
热输入、约束、重力和表面载荷，压力与牵引同时给出时相加。

多层以首层为准，逐面组检查共面、同向、双向覆盖和单一相邻区域。
按工程尺度设置长度及覆盖比例容差。请用独立 expected 校验尺寸和位置。
标签真实性、内部材料分布及所有层共用的尺度错误仍需外核，全场驻内存。

### Interior checks and split tags / 内部核查及拆分标签

Set merge_faces to true **inside a layer** to map several local face
tags to one selection. The union receives a total power once. All
triangles still have to be unique. For the bar, set these project keys

```json
{"expected_regions":{"body":{"centroid_m":[0.01,0.005,0.005],"volume_m3":0.000002}},
 "check_volume":true}
```

The optional independent values check every region in every layer
against tolerance_m and fractional coverage_tolerance. Separately,
check_volume intersects tetrahedra of each physical ID against the first
layer. region_audit reports common volume and maximum absolute fractional
coverage errors per cell in both directions. Assumes disjoint interiors,
can be expensive, and rejects intentional changes beyond tolerance.
A matching volume and centroid alone do not prove matching geometry.

在单层内设 merge_faces 为 true 可把多个局部标签合成同一物理面组，
总功率仅施加一次，三角形不得重复。上例项目级 expected_regions
独立核对各层各区质心和体积，分别用长度和覆盖比例容差。另可开
check_volume 按物理身份逐区与首层求四面体交，region_audit 给交叠
体积、双向逐单元最大覆盖比例误差。假定各层内部无重叠，计算量可大，
会拒绝超差的有意改形。单查体积和质心不足以证明形状相同。

### Unloaded vibration and field slices / 无预载振动和场切片

Run in a fresh directory. The synthetic bar's 1000 Pa peak on the end
face gives −0.1 N along x and the total mass is 5 g.

```sh
os-physics --example mesh_project > bar.json
python - <<'PY'
import json
case = json.load(open("bar.json"))
case["materials"]["alloy"]["rho_kg_m3"] = 2500
case.update(free_modes=2, check_volume=True, dynamic=dict(
    times_s=[0,1e-5,2e-5], mass_per_s=0, stiffness_s=0,
    support_groups=["mount"], pressure_Pa={"heater":[0,1000,0]}))
json.dump(case, open("pulse.json","x"))
json.dump(dict(revision="trial", fields=dict(
    u=dict(path="layers/fine/dynamic/fields/relative_m", unit="m", dtype="float64"))),
    open("spec.json","x"))
PY
os-physics pulse.json --store data spec.json --fields layers/fine/unloaded/fields/frequency_Hz,layers/fine/dynamic/loads
os-physics --rows data u 1 2
```

P1 only. Static loads, thermal strains and prestress do not enter
vibration. See [mesh dynamics](mesh.md) for patch inputs. A base drive
alone also works. Use drive_Hz with counts for a modal sweep instead of
times_s. Use observe_groups for sparse direct response without modal
counts, stress_regions for cell stresses. Inspect layer-specific indices
in dynamic/case and replay with dynamic/analysis. Check time resolution,
damping and modal truncation independently.

For any single solve, --store exports rectangular arrays from the full
result before --fields filtering. Give frame and source in the spec if
absent from the output. Supply units yourself and use int64 for indices.
Without --fields the CLI prints the manifest. --rows reads a half-open
range along axis zero from a trusted store without solving or loading
the whole array. The solve still holds the full result in memory.

新目录运行上例。合成杆端压峰值 1000 Pa 对应 x 合力 −0.1 N，总质量
5 g。振动限一次元，不继承静载、热应变和预应力。可单给基座激励。
用 drive_Hz 和 counts 替换 times_s 做模态扫频。用 observe_groups
按面组选稀疏直接响应并去掉模态数量参数，用 stress_regions 选应力区。
逐层检查 dynamic/case 下标并按 dynamic/analysis 重算。另查时间步、
阻尼及截断误差。

任一单次求解可在筛选前用 --store 存矩形数组。结果缺 frame 或 source
时在规格中补齐，单位由用户指定，下标用 int64。不带 --fields 输出目录清单。
--rows 只读可信目录中首维左闭右开区间，无须重算。求解仍需全结果内存。

### Compare an independent trace / 对照独立时序

Add a top-level gauges object to a transient project. Each channel
projects the area mean over the undeformed P1 selection onto a unit
axis in the project frame. Use relative_m, relative_velocity_m_s or
absolute_accel_m_s2. Sparse observations must cover the selection.

```python
from os_physics import solve, holdout
case["gauges"] = {"end":dict(field="relative_m", selection="heater", axis=[1,0,0])}
# Analytic comparison only for the bar above with a constant step pressure
case["dynamic"]["pressure_Pa"]["heater"] = [1000]*3
reference = -1000*1e-5/(2500*1e9)**0.5
meters = {"wave":dict(channel="end", unit="m", readings=[[0,2e-5,reference]])}
for layer, result in solve(case)["layers"].items():
    print(layer, holdout.asynchronous(result["gauges"], meters))
```

Before reflection, the zero-Poisson axial wave gives end velocity
−pressure / sqrt(density × modulus). The exposure mean equals the
midpoint value. The scorer interpolates predictions linearly, preserving
missing and out-of-range readings. For independent measurements freeze
the protocol and prediction externally before accessing targets. Verify
license, independent specimen and source, datum, frame, sign, clock,
units and gap policy separately. The scorer does not verify provenance.

在瞬态项目顶层给 gauges，按未变形面面积平均一次元场，再沿项目系单位轴
投影。可用相对位移、相对速度、绝对加速度。稀疏观测需覆盖面组。上例改为
恒定阶跃端压，零泊松比杆反射前的端速度为负压力除以密度与弹性模量乘积
的平方根，曝光均值等于中点值。预测按线性插值，缺测和越界分别保留。
独立实测须另核许可、独立试件和来源、基准、坐标、符号、时标、单位和
缺测规则，先在外部冻结协议与预测再接触目标。评分程序不认证来源。

### Cut and refill / 改形与补料

~~~sh
python benchmarks/mesh_edits.py > job.json
python -m os_physics.mesh_edits job.json > edits.json
os-physics --analysis partition_history edits.json --fields totals
python -m os_physics.segment_store start bar.db edits.json --analysis partition_history --source synthetic --revision demo --budget 1
python -m os_physics.segment_store --help
~~~

Use mesh_edits.compile_history(**job) to create a regular partition_history
input. Each layer wraps the mesh_project layer under layer, with time_s,
independent expected_regions and retained_m3 over the union of old and new
region names (zero on appearance or loss). At zero the mesh overlaps itself.
A region ID becomes the partition body ID. Distinct regions can share a
material. Supply interfaces between adjacent pairs as in partition_history,
optionally per layer. Each interval uses the **preceding** mesh, interfaces
and substeps, with total region power_W by volume and total selection force_N
by area. Supports and loaded patches must keep the original planar footprint
and adjacent region. A heated region must stay present. Other faces may move.
All new material starts at reference_K with zero displacement. No heat baths,
prestress or moving load patches. Use internally disjoint conforming meshes.
Registration records the compiler checks, not subsequent manual edits to
the compiled file. Regenerate after changing inputs.

合成绝热杆初温 300 K，每秒输入 1 J。首秒切去一半带走 0.5 J，次秒后补回
冷料，余热 1.5 J。各阶段 history 内 registration 记录源、坐标系、米制比例、
材料映射、载荷与各区域相交、切除、新增体积。每层按独立质心和体积核对，
保留量覆盖前后区域并集，首次取全体积。各物理区对应一个分区体，可共用材料。
相邻区间需指定界面热导。各时间段先按旧网格推进，再改形。力按面面积、
功率按区体积分配。支承与受力面须保持平面足迹与邻区。补料零位移，
不含热浴与预紧。编译后手改输入应重新生成，存档沿用 partition_history 接口。

## Pulse after stock removal / 改形后的热预紧振动

```sh
os-physics --example mesh_pulse > cut.json
os-physics cut.json --fields gauges,response/steps/0/frequency_Hz/0,edits/history/1/interval/bath_out_J
```

Use mesh_edits inputs under history. initial_K gives a scalar or a vector
in ascending global node ID order per original physical region. The first
identity edit preserves this field. Actual remeshing uses the existing
lumped enthalpy projection and can smooth gradients. Fill starts at
reference_K. baths maps patch IDs to K and W_m2K, lumped on exterior
triangles. Positive bath_out_J leaves the part. Give each layer's offsets_m
from the first mesh by role (support, load, bath, gauge), then by physical
patch, in frame xyz metres. Default zero. Each role must pass both coverage
directions on the translated plane with unchanged adjacent region. Local
face labels may split or merge via merge_faces and selections. By default this does
not support changing the physical footprint or rotating the patch.

Use constant isotropic materials including rho_kg_m3. After the last edit,
solve static equilibrium again using the transferred temperature and named
forces. At pulse time zero reset velocity and retain heat, baths and loads.
Each segment adds force_N and can drive base_m_s2 and angular_rad_s2 about
pivot_m. Use viscous_s by material and sparse_modes as needed. The default
geometric_stiffness adds the frozen P1 initial-stress tangent acting on
increments about equilibrium. Disable it for a linear comparison. Modes
refer to segment entry. Gauge values are P1 area averages at segment ends
including the equilibrium offset for relative_m. Replay pulse with
solid_pulse. For multiple traces see below. No contact
switches, transferred momentum, evolving stress tangent or buckling analysis.

按区给初温标量或按全局节点编号升序给数组。首层保留原值，后续投影
可能抹平梯度。热浴按外表面集总，正值表示散热。各层相对首层分别声明
支承、载荷、热浴、测区平移量，局部面标签可拆并，默认物理覆盖必须相同。
末层重算热弹平衡，速度置零，持续功率和载荷，分段力为增量。默认加入
冻结初应力几何刚度，模态取段首，测区取段末。末层分离温度迹见下节，不支持
接触切换、动量继承或屈曲分析。合成杆首阶 8730.34 Hz，前段热浴
带走 0.07316 J，脉冲后两次端面读数约 −94.99 和 −91.92 nm。

## Bonded joints with thermal resistance / 有热阻的粘结面

~~~sh
os-physics --run-example mesh_joint --fields response/thermal_order,response/steps/0/interfaces
os-physics --example mesh_joint > joint.json
os-physics joint.json --fields response/steps/1/thermal_residual_J,gauges
~~~

Use mesh_pulse with one interfaces entry per adjacent pair of physical
regions, even with the same material. Give sides as two [region, material]
pairs and W_m2K as conductance per area (zero insulates). The final layer
can override history.interfaces. Add power_W by region in each segment
on top of history.power_W. Mechanics uses entry temperatures and updates
stress and acceleration after the implicit heat step. Check step refinement.

The generated solid_pulse thermal.partition carries cell_bodies, cell_regions
and interfaces. Thermal arrays follow thermal_order, grouped by first cell
of each pair, then ascending global node. Each joint triangle reports endpoint
temperatures in nodes order, stresses in cells order, signed heat from the
first side to the second, and mean relative displacement and absolute
acceleration shared by both sides. Sum trace_stored_J and trace_rejected_J
by side against heat input, deposited_J and interface exchange.
Use conforming bonded meshes only. Split temperatures exclude links,
preload contact, stops and optical readout. Restart preserves the trace order.

各相邻物理区即使同材也逐对指定热导，零表示绝热。末层可覆盖界面表。
分段区域功率在原功率上叠加。段首温度驱动力学，隐式热步后更新应力与加速度。
温度按体和材料首次出现顺序、组内节点升序排列。逐三角形给出两侧节点温度、
相邻单元应力、由前侧流向后侧的热量及共同的平均相对位移、绝对加速度。
合成双立方体首微秒由热侧流出约 1 µJ。串联解析检查含两个热浴、两块实体
及一个界面，各 10 K/W，温差 50 K 时热流 1 W。限共形粘结，分离温度迹
不支持连接件、预紧接触开合、止挡或光学读出。

## Changing a selected face / 面区转动和增减

After the first layer use patch_changes by role then patch, like offsets_m.
For example, rotate a support by 90 degrees around z then translate by 10 mm.

~~~json
{
  "patch_changes":{"support":{"mount":{"rotation":[[0,-1,0],[1,0,0],[0,0,1]]}}},
  "offsets_m":{"support":{"mount":[0.01,0,0]}}
}
~~~

For a cut or extension add footprint_m alongside rotation (default identity).
Give the entire expected patch as outward triangles of three xyz vertices
in the final frame in metres, independently of the rebuilt mesh. Both
directions must match on the transformed plane. Inspect registration.coverage_by_role
for common_m2, reference_only_m2 and rebuilt_only_m2 against the transformed
original, and expected_coverage against the new specification.
Transforms check selections only. Material remapping stays in fixed coordinates.
Force vectors and constrained axes stay in the original frame. Total forces
are redistributed over the final patch and bath conductance scales with area.

从第二层起按职责与面名分别声明相对首层的正交旋转，再平移。若面积改变，
在 rotation 同级用 footprint_m 给出独立设计的完整目标面，按末层世界米制
坐标逐三角形给三个顶点，绕序朝外。仍须共面、相邻区不变，双向覆盖目标。
coverage_by_role 分列原面保留、切去、新增面积及目标核查。变换只核对选面，
材料投影坐标、力方向和约束轴不随动。总力按新面积重分，热浴总热导随面积变化。
