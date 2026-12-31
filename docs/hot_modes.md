# Temperature-dependent vibration / 温变振动

Run from a non-editable installation. 使用非编辑安装版。

```python
from importlib.resources import files
import json
from os_physics import hot_modes

job = json.loads(files("os_physics.study_inputs").joinpath("hot_modes.json").read_text())
print(hot_modes.solve(**job)["states"][-1]["frequency_Hz"])
del job["harmonic"]
job.update(times_s=[0,.01,.03], transient=dict(initial_m_s=[1,0]))
print(hot_modes.solve(**job)["steps"])
```

Give one position and unit axis per scalar displacement in the shared frame.
Use a constant symmetric positive definite mass matrix. Each trace row B
takes the dot product with the relative displacement vector to give an
extension in metres. Use independent rows for elastic material directions,
supports and links between bodies. Each contributes BᵀkB and BᵀcB to the
full matrices. Give constants or nonnegative piecewise linear K/values
tables at thermal node node (zero based). Unrestrained modes and extrapolation
stop the run. Modes are undamped and recomputed at every saved state.
Their order follows frequency, with arbitrary signs and bases at multiplicity.

在公共坐标系内每个平移自由度给位置与单位轴，质量矩阵恒定、对称正定。
每个单元的 trace 与相对位移向量点乘得伸长量，可分别表示材料方向、支座或
跨体连接。刚度、阻尼取常数或在 node 指定的零基温度点按 K/values 非负表
线性插值。拒绝外推与未约束模态。每步重算无阻尼模态，按频率排列，
符号与重根基底可变。

Give projected loads_N and pivot acceleration base_m_s2, angular_rad_s2
in frame axes. Base motion follows translation plus small rotation about
pivot_m. For a positive harmonic frequency give vectors and optional
_imag suffixes for imaginary parts, with exp(iωt) convention. Solve the
full complex system including off-diagonal damping. The response at each
slow time approximates independent steady cycles. For transient drives
give arrays of vectors on times_s. All drives default to zero. Absolute
motion integrates linear base acceleration from zero velocity and shift.
initial_m and initial_m_s are relative. Implicit midpoint uses left-state
operators and endpoint-averaged forcing. Compare change in energy_J with
drive_J plus stiffness_work_J minus summed loss_J. The change in stored
elastic energy at fixed displacement is external parameter work.

loads_N 按各自由度给力，base_m_s2 为支点平动加速度，angular_rad_s2 为
绕 pivot_m 的小角加速度。谐波给正频率、实部向量及可选 _imag 虚部，
按 exp(iωt) 求含非对角阻尼的完整复响应。慢时钟各点独立稳态。瞬态输入
按时刻给向量，默认零激励。基座初速与初位移零，线性插值加速度积分得
惯性系位移。初始位移及速度相对基座。隐式中点用左端系数及端点平均激励。
机械能变化为激励功加定变形下刚度变化的外部功，减去各阻尼损失。

Use a lumped thermal network with constant boundaries and optional
extra_power_W per interval. Cycle average or midpoint viscous losses feed
backward Euler heat flow at each step, defaulting to the element's node.
Optional heat_fractions by node may total less than one. Inspect external_loss_J.
Check both time scales. No thermal expansion, contact switching, centrifugal
terms or continuum discretization. The synthetic two-mass example starts
at 5.03292 and 7.11763 Hz with 0.234717 W loss, reaching 5.00451 and
7.08910 Hz at 2 s. In test_hot_modes thermostatted common free decay at 50 ms misses
50 nm accuracy with 100 steps (58.45 nm error), passing at 200 steps.

集总热网边界恒定，可按段加 extra_power_W。周期平均或中点阻尼功率送入
后向欧拉热步，默认全给单元测温节点。可按节点指定 heat_fractions，余量
外排。需复核两种时间尺度。无热膨胀、开闭切换、离心项或连续体离散。
合成双质量例初始损耗 0.234717 W，首频两秒内由 5.03292 降至 5.00451 Hz。
恒温同向自由衰减 50 ms 用 100 步误差 58.45 nm，200 步才满足 50 nm。

## Storage stiffness on a tagged assembly / 标记装配体的动态刚度

```python
from os_physics import examples, import_contact
j = examples.load("analysis/mount_heating")
v = j["vibration"]
v["storage"] = dict(E_Pa={"pad":dict(K=[250,350], values=[1.5e9,.5e9])},
                    foundation_scale=[dict(K=[250,350], values=[2.,1.]), 1.])
v["harmonic"]["drive_Hz"] = [5000]
v["harmonic"]["heat"]["rebalance"] = True
drive = import_contact.solve(**j)["vibration"]["harmonic"]["responses"][0]
for step in drive["heat"]["history"]:
    print(step["response"]["frequency_Hz"][0], step["response"]["storage"])
```

Storage laws apply to vibration increments about the relaxed preload.
Keep the static material and spring data for each slow equilibrium. A named
isotropic E_Pa replaces the dynamic modulus at each P1 cell mean temperature.
Optional foundation_scale lists positive factors in compiled foundation order
(body then face insertion order), each at the area mean temperature of the
whole tagged patch. joint_scale follows the bonded joints list and averages
both full-face means equally, even on partial overlaps. Inspect compiled
faces after edits. Use constants or K/values tables as above. With harmonic
heating require rebalance. Each interval starts with updated modes, damping,
drive response and cell stresses. Then dissipated power enters the next
thermal equilibrium. The synthetic example gives 5711.45 and 5710.69 Hz
at the two interval starts. Check branch status before using heat results.
Frozen-temperature uninterrupted pulses accept E_Pa and foundation_scale
alone. No relaxation spectrum, within-pulse storage updates or changing
Dirichlet constraints.

动态储能模量只作用于松弛预载上的增量，慢平衡沿用原始材料与弹簧。
按名称给各向同性材料的 E_Pa，逐 P1 单元按平均温度查表。foundation_scale
按编译后支承顺序（体及其面插入顺序）给正倍率，取整片面积均温。
joint_scale 按粘结接头列表取两侧整面均温的算术平均，部分重叠也用整面。
编辑后核实面号。谐振回热须开启重平衡，每个热步起点重算模态、阻尼、
受迫响应及应力，损耗送入下一热平衡。合成首频两步分别 5711.45 和
5710.69 Hz，使用前须检查分支状态。连续不中断的冻结温度脉冲只接材料
及支承倍率。未计松弛谱、脉冲步内模量变化或定值约束切换。

## Segmented P1 pulse / 分段实体脉冲

```python
from importlib.resources import files
import json
from os_physics import solid_pulse

job = json.loads(files("os_physics.study_inputs").joinpath("solid_pulse.json").read_text())
segments = job.pop("segments")
state = None
for segment in segments:
    out = solid_pulse.solve(**job, segments=[segment], restart=state)
    row = out["steps"][0]
    print(row["time_s"], row["frequency_Hz"], row["switch_J"], row["damping_J"])
    state = out["restart"]
```

Use small linear assemblies in a common frame. Assemble disjoint bodies by
concatenating nodes and offsetting cell indices. Use solid_modes P1 structure
and material indexing. Add conductivity_W_mK and capacity_J_m3K to each
isotropic material. E_Pa, conductivity and optional viscous_s (a multiplier
of elastic stiffness for viscous damping) accept constants or hot_modes
tables at the cell mean temperature. Constant alpha_per_K uses strain
α(T−reference_K) on each normal axis. Heat capacity is lumped, inertia
consistent. Give initial_K by node and optionally bath_W_K by node to
bath_K (default reference_K). Each link acts along axis on its first node
relative to its second or to ground. Use stiffness_N_m, damping_N_s_m and,
for two nodes, conductance_W_K at their mean temperature. Off-axis links
can require external moments. link_force_N is the scalar effort opposing
extension. No automatic contact pairing, slip or geometric stiffness.

小型线性实体共用坐标系，拼接节点后偏移各体单元下标。沿用 solid_modes
一次四面体与各向同性材料，另给导热率、体积热容。弹性模量、导热率与
刚度比例黏性系数可按单元均温查表。热膨胀系数恒定，相对参考温度计算
三轴热应变。集中热容、一致质量。逐点给初温和可选热浴热导、温度。
连接件沿指定单位轴，取首节点相对次节点或地基，刚度、黏性阻尼及双节点
热导按节点均温查表。非轴向连接可能需要外加力偶。连接力正值抵抗拉伸。
不含自动接触、滑移或几何刚度。

Each positive dt_s holds loads_N (xyz per node), power_W per node,
base_m_s2 and small angular_rad_s2 about pivot_m constant, default zero.
fixed replaces the structure's zero-displacement DOFs for that segment
only (3 × node + axis, zero based). Project relative position and velocity
onto the constrained space in the mass metric at entry. Inspect projection_m,
impulse_N_s and switch_J, the resulting signed change of stored plus kinetic
energy. This ideal reset can add energy. Do not infer impact heat. Give
initial.relative_m and velocity_m_s only at the first call. Supply the
previous restart thereafter with unchanged structure, thermal, links and
pivot. Preserve it as JSON with source, revision and runtime. The checksum
checks consistency only. Retain the segment sequence separately.

每段给正时长和恒定节点力、热功率、支点平动与绕支点小角加速度，默认零。
单段 fixed 替代默认零约束，编号从零按三倍节点号加轴号。段首按质量内积
投影相对位移与速度。查看规整位移、冲量与机械能变化，理想切换可加能，
不计碰撞热。初次可给相对位移和速度，后续给上次 restart 并保持结构、
热输入定义、连接和支点不变。另存段序列、来源、版本及环境，摘要仅查一致性。

frequency_Hz and optional independent harmonic response use start temperature
and current constraints. Use positive frequency_Hz and real amplitudes with
exp(iωt). Compare all coordinates with modes lowest undamped modes (default
all) retaining full projected viscous damping. Harmonics add no heat.
Midpoint dynamics uses the same frozen operators. Distribute damping_J
equally among each dissipating element's nodes. Advance backward Euler
heat with left conductivity and update elastic stress (xx,yy,zz,xy,yz,zx)
and energy at fixed motion. parameter_work_J counts that change externally.
Check energy_J = before_J + switch_J + drive_J − damping_J + parameter_work_J
and stored_J + rejected_J = input_J + damping_J. Other fields are endpoints.
support_N and absolute_accel_m_s2 use updated temperature and the current
drive before the next switch. Base shift and speed start at zero. Use
inertial_m directly in the original frame. Dense matrices and a full
eigensolve per segment. Check both step and mesh sensitivity.

频率及独立谐响应使用段首温度、当前约束。按正频率实幅值比较全坐标和前
modes 阶模态，保留投影后非对角阻尼，不另加谐波热。中点动力采用相同
冻结系数。逐单元耗散等分至节点，左端导热率下后向欧拉推进温度，再更新
弹性应力和储能，温变功单列外账。其余场取段末，反力与绝对加速度按更新温度、
切换前驱动。基座初位移初速零，惯性位移已含基座运动。逐段稠密全谱求解。

The synthetic two tetrahedra give 5.03292 and 7.11763 Hz initially.
The second step clamps one tip, removing 0.298207 mJ. The cantilever
mesh remains too stiff against beam theory (issue #2630).
合成双四面体初频如上，第二段夹紧一个端点移除约 0.298207 mJ。
悬臂梁首频仍偏高，须另查网格（#2630）。

### Continue a tagged equilibrium / 延续标记装配热预载

```python
from os_physics import examples, import_contact, solid_pulse
j = examples.load("analysis/mount_heating")
j["vibration"] = dict(stage=1, count=2)
mount = import_contact.solve(**j)
pulse = solid_pulse.from_mount(mount, 1)
pulse["structure"]["materials"][0]["viscous_s"] = 1e-7
pulse["segments"] = [dict(dt_s=1e-6, base_m_s2=[0,0,100]), dict(dt_s=1e-6)]
for step in solid_pulse.solve(**pulse)["steps"]:
    print(step["frequency_Hz"][:2], step["entry_branch"], step["branch"])
```

Select a zero-based stage from a completed transient import_contact result.
Keep all exported geometry, restraints and preload data together. Set
dynamic E_Pa or viscous_s per material separately, using case metadata
material_names. The example starts at 5503.60 and 6341.63 Hz. Original
displacements and stresses remain the reference. relative_m, stress_Pa,
inertial_m and energy_J are incremental (inertial_m includes the base).
Use total_relative_m and total_stress_Pa for fields including preload.
Thermal expansion uses the change from the selected temperature field.
Loads are incremental, and the pulse clock starts at zero. Provide pulse
power and any external bath anew. No preload beam or heater is replayed.

Use only small perturbations. Foundation and bonded joint properties,
contact pairing, active branches and contact heat conductances stay fixed.
Ties retain mass, distributed capacity and differential expansion.
Changing supports must retain original restraints. Inspect entry_branch
and branch after projection and at every endpoint for gaps, friction and
tie switches. Once outside, subsequent linear predictions are unreliable.
No check between samples or on optional harmonic amplitudes. No geometric
stiffness, separate tie cores, radial guides, thermostat constraints,
coolant circuits or cavities. For nonlinear switching use import_contact
transient with its own material and restart restrictions.

在已算瞬态装配中按零基步号选平衡态，保持导出几何、约束与预载一致。
按材料顺序另给动态模量和黏性系数。合成例初频 5503.60、6341.63 Hz。
位移、应力和能量均为增量，惯性位移含基座。带预载场取 total_relative_m
及 total_stress_Pa。按相对初场的温差膨胀。力取增量，脉冲从零计时，
热源和外部热浴另给。保持原支承，可增减附加约束。基础、粘结刚度、
接触配对、受力分支和接触热导冻结，保留拉杆质量、端部分配热容及增量
热胀。逐段核对投影后和段末分支，出现开闭、摩擦越限或拉杆松紧切换后
线性预测失效。未检查步内与独立谐振幅。无几何刚度、独立杆芯、径向导向、
恒温点、冷却回路和腔体。非线性切换另用原装配瞬态并遵守其材料及续算限制。

### Sparse pulse / 稀疏脉冲

```python
from os_physics import examples, solid_pulse
job = examples.load("analysis/solid_pulse")
job.pop("harmonic")
job["sparse_modes"] = 0
print(solid_pulse.solve(**job)["steps"][1]["switch_J"])
```

Set sparse_modes on the exported solid_pulse job and keep it across
restarts. Zero skips spectra and requires omitting harmonic. A positive
integer requests that many lowest frequencies per segment, no more than
the remaining free DOFs, and sets the default harmonic basis size.
Inspect mode_residual (relative eigenpair residual) and harmonic_residual_N
(direct complex force residual). The sparse path uses scaled pivot checks
and shift-invert modes. Its direct harmonic LU pivot guard cannot detect
all ill-conditioned responses. Check drive frequency and modal convergence.
A full spectrum, including a lookahead to check the harmonic cutoff,
requires at most 128 free coordinates on this path. Otherwise reduce the
count. Matrix fill, retained eigenvectors, elements and saved fields still
cost memory. Use segment_store for long histories. Omission keeps the
original dense solver.

导出 solid_pulse 后加 sparse_modes，续算保持一致。零表示跳过频谱，
须去掉 harmonic。正整数为每段最低频率数量和谐响应默认基底大小，
不能超过当段自由度。看特征对相对残差与直接复谐响应力残差，另查近共振
及模态截断。全谱（含谐波截断检查的额外一阶）只允许在自由度不超过
128 时回退稠密特征求解。稀疏消元填充、模态向量和场仍占内存，长程
可用 segment_store。省略选项保持原路径。合成 64×4×4 一次悬臂梁，
长 1 m、正方边长 0.1 m、杨氏模量 1 MPa、泊松比零、密度 1000 kg/m³，
夹固 x− 端，首两频约 0.532、0.561 Hz，均高于梁理论 0.511 Hz（#2630）。

### Observe a released part / 卸载件面形

Without preload, supply readout.surfaces as pairs of [body, tag] and
global node triangles, and readout.observations as named face and datum
labels. Both use the structure frame. The initial displacement and
inertial motion already include any elastic release. No preload is added.
invalid_since_s is null as there are no tagged preload branches to test.

无预载时也可给 readout，surfaces 逐项给 [体名,面名] 和全局三角节点，
observations 按名给 face 与 datum。按结构系输出入口和段末惯性位移，
含初始弹性位移，不再叠加预载。无预载分支可检查，失效时间为空。

### Change stop branches and restart near an event / 单边限位切换与事件续算

```python
from os_physics import examples, solid_pulse
job = examples.load("analysis/solid_pulse")
job.pop("segments")
job.pop("harmonic")
job["structure"]["materials"][0].update(E_Pa=6000., viscous_s=0.)
job.update(links=[], sparse_modes=0, equilibrium=True,
           stops=[dict(nodes=[1], axis=[1,0,0], gap_m=.001, stiffness_N_m=2000.)])
loads = [[0,0,0] for i in range(8)]
loads[1][0] = 3.
event = solid_pulse.to_event(**job, segment=dict(dt_s=.04, loads_N=loads), tolerance_s=1e-10)
print(event["bracket_s"])
tail = solid_pulse.solve(**job, restart=event["result"]["restart"], segments=[event["remaining"]])
print(tail["steps"][0]["equilibrium"]["stops"])
```

Use solve or the solid_pulse analysis with stops. Positive relative
displacement of the first node minus the optional second along axis closes
the signed initial gap_m. With preload, gaps refer to the preloaded state.
Normal spring energy is half stiffness_N_m times squared positive penetration.
The implicit midpoint update integrates spring force along the displacement
chord so its work equals the energy change. Inspect entry_stops after
constraint projection, stops.changed (zero-based indices), force_N
(compression positive) and closed_fraction. Optional conductance_W_K between
two nodes acts for that fraction at end temperatures. Positive transferred_J
leaves the first node. No friction, impact loss or contact search here.
Modal and harmonic checks freeze the branch after projection. Restrain
rigid modes even on opening. Existing tagged preload terms remain linearized.

equilibrium=True also solves an independent static balance with updated
temperature, current constraints, forces and base acceleration, without
velocity. Check equilibrium.branch on tagged cases. This diagnostic never
resets motion. The Python helper above bisects a change detected between
projected entry and endpoint, by repeating shorter single steps. bracket_s
is relative to segment start. Resume at the right end with the returned
restart. Skip continuation if remaining is null. With no observed change,
the full step returns and bracket_s is null. Resolve brief visits, multiple
crossings and time integration errors separately by refining the schedule.
Do not interpret the bracket as an error bound on physical contact time.

stops 按节点给单边弹簧，第一节点减第二节点（省略为对地）沿单位轴正移
使有符号间隙减小。预载时从预载态计。隐式中点按位移弦积分压簧力，使功
与弹能变化一致。投影后看 entry_stops，段末看 changed 零基序号、压缩为正
的力及闭合比例。两节点可按闭合比例与末温传热，正值从第一节点流出。
无摩擦、碰撞损失或搜索。模态和谐响应冻结段首投影后分支，开离时也需
独立约束。原装配预载分支仍冻结。equilibrium 用段末温度、当前力、约束
与基座加速度独立求静平衡，不重置运动。带预载另查该静态解的 branch。

上例对投影后到步末的限位状态变化反复缩步二分。用右端 restart 和剩余
指令接续，remaining 为空则已到末端。无变号时返回整步，区间为空。
合成单质量 1 kg，主弹簧 1000 N/m，3 N 恒力，按中点公式首次越过
1 mm 的相对时刻约 28.28427 ms，静平衡限位力 4/3 N。此为离散步对照，
不代表连续事件误差界，往返和多次切换可能漏掉，须另查时间细分。

### Slide and separate preloaded faces / 预载面动力滑移和开离

```python
import json
from os_physics import examples, import_contact, solid_pulse
case = examples.load("analysis/mount_heating")
pulse = solid_pulse.from_mount(import_contact.solve(**case), 1)
pulse.update(stops="preload_faces", sparse_modes=0)
load = dict(dt_s=1e-5, loads_N=[[-5.,5.,0.]]*8+[[0.]*3]*8)
with open("faces.json", "x") as f:
    json.dump(dict(pulse, segments=[load,load]), f)
event = solid_pulse.to_event(**pulse, segment=dict(load, dt_s=2e-5), tolerance_s=1e-8)
print(event["bracket_s"])
```

```sh
os-physics --analysis solid_pulse faces.json --fields steps/0/slip_J,steps/0/shear_discretization_J,steps/1/stops/changed
```

Use stops="preload_faces" instead of nodal stops, including in event_pulse.model.
This replaces all frozen paired contact terms. Keep the exported face order.
The small-motion quadrature, normal directions, bonds and tie branches stay
fixed. Check branch for invalid ties. The optional frequencies assume sticking
where closed and frictional. See below for harmonic and equilibrium. The incremental
balance subtracts the original tractions and their linear work. Reported
sample impulses and work use full tractions on the first side and relative
motion. Compression is positive along the inward normal. Position and area
refer to the reference mesh in the structure frame. Inspect impulse_N_s and
switch_J separately for constraint projection, which also projects shear
without heating. Preserve restart for the next step including shear_Pa.

Normal force integrates positive penetration along the step chord.
The Coulomb disk uses end pressure and implicit end shear. Mean conductance
uses chord-mean pressure, background and end gap film. transferred_J leaves
the first side at positive sign. Slip heat splits equally between sides and
adds to damping heat in deposited_J. The mechanical ledger separately debits
shear_discretization_J, area times squared shear change over twice tangential
stiffness. This numerical loss is excluded from heat. Refine the time step
especially on unloading. In the synthetic first step it is 0.405 µJ versus
0.076 µJ of sliding heat (#2660). Event search detects normal changes only
after projection and retains the timing limitations in #2655.

用上述选项整体替换冻结的成对接触面，也可传给 event_pulse.model。沿用原面
顺序和小位移积分点、法向、粘结与拉杆分支，另查 branch 中拉杆是否失效。
频谱按闭合摩擦点粘着估算，谐响应与独立静平衡见下。动力平衡扣除
预载面力及线性功，积分点冲量与功按第一侧全牵引和相对运动给出，压缩
沿内法向为正，位置面积取结构系参考网格。约束切换另查 impulse_N_s 与
switch_J，瞬间投影剪力不回热。用含剪力的 restart 续算。

法向力沿位移弦积分，库仑投影采用步末压力与剪力。传热取弦平均压力、
背景热导、步末间隙膜与末温，正值从第一侧流出。滑功两侧平分并与阻尼热
合计。剪力后向离散损失单列扣除，不回热。上例首步该损失约 0.405 微焦，
超过滑功 0.076 微焦，卸载尤其须核对时间收敛。第二步有九个积分点开离。
二分只查投影后的法向变号，20 微秒单步缩短时首次开离区间约为
11.602 至 11.611 微秒，仍有 #2655 的限制。

### Rebalance the warm contact / 热态面接触重平衡

Using pulse and load from the example above, run

```python
pulse.update(sparse_modes=3, equilibrium=True,
             harmonic=dict(frequency_Hz=500., base_m_s2=[0.,0.,1.]))
row = solid_pulse.solve(**pulse, segments=[load])["steps"][0]
print(row["frequency_Hz"], row["equilibrium"]["frequency_Hz"])
print(row["equilibrium"]["harmonic"]["faces"])
```

For the installed CLI, make the same edits to faces.json and select
steps/0/equilibrium with --fields. The step spectrum and harmonic response
use the projected entry state. equilibrium takes one static increment from
the accepted end shear under held loads, base acceleration and updated
temperature. It solves the unilateral Coulomb return by Newton iteration
with backtracking. Check stops.residual_N on free DOFs. Failure to resolve
the balance raises an error. This hypothetical path leaves the transient
restart, ledger and heat unchanged. Its own spectrum uses the new contact
set. Check branch for the frozen axial tie assumption at each center.

Both spectra assume stick at closed frictional points, even on the cone.
For the direct harmonic displacement, faces reports the distance to opening
or closing minus normal amplitude and the absolute tie extension minus axial
amplitude. At friction_samples subtract the current shear norm and an upper
bound on alternating shear (complex vector norm) from friction capacity at
minimum pressure. Nonpositive margins flag a possible switch. A false
within makes the linear result conditional. These tests exclude changing
partners, transient drift and nonlinear periodic slip. In this synthetic
mount the first frequency shifts from 5503.60 to 4844.67 Hz. The static
center flags possible slip at samples 1, 6, 7, 8 and 9.

沿用上例，也可同改 faces.json 后用安装版 CLI 选读 steps/0/equilibrium。
段首按投影后状态计算，另从已接受段末剪力按末温、所施载荷与基座加速度
做一次静力增量。用带回退的牛顿迭代求单边接触和库仑返回，检查自由度
残差 stops.residual_N，未解出则报错。此假设路径单算频谱，不回写热量、
能量账或重启。两个中心均须另查 branch 中冻结的拉杆分支。

闭合摩擦点即使在锥面上也按粘着估算。直接谐响应的 faces 给开闭距离
扣法向振幅、拉杆伸长绝对值扣轴向振幅。摩擦点按最低压力的摩擦限扣当前
剪力模和交变剪力上界（复向量模）。余量非正提示可能切换，此时线性结果
仅供条件对照。未计换伴、瞬态漂移和非线性周期滑动。合成首频从
5503.60 降至 4844.67 Hz，静平衡后第 1、6、7、8、9 点提示滑移风险。

### Re-search and change axial branches / 重搜受载面并切换拉杆松紧

```python
import json
from os_physics import examples, import_contact, solid_pulse
case = examples.load("analysis/mount_heating")
job = solid_pulse.from_mount(import_contact.solve(**case), 1)
load = dict(dt_s=1e-5, loads_N=[[-5.,5.,0.]]*8+[[0.]*3]*8)
job.update(stops=dict(preload_faces=True, search=True, supports=[]),
           sparse_modes=3, equilibrium=True, segments=[load,load])
with open("active.json", "x") as f:
    json.dump(job, f)
step = solid_pulse.solve(**job)["steps"][0]
tail = solid_pulse.solve(**job, restart=step["equilibrium"]["restart"])
print(step["remap_J"], tail["steps"][0]["frequency_Hz"])
```

```sh
os-physics --analysis solid_pulse active.json --fields steps/0/remap_J,steps/0/equilibrium/frequency_Hz,steps/0/stops/target
```

The object form activates tension-only axial ties at their bearing averages,
including expansion and the balanced preload subtraction. Optional supports
use the nodal stop format in relative increment coordinates. Their heat links
use the closed fraction. See stops.axial for tie extension and tension and
the support report. active_fraction and axial_impulse_N_s list ties then
supports, and changed numbers these after face samples. The same positive
branches supply both spectra and harmonic tangents, conditional on fixed
pairing and sticking. Zero extension means slack. The harmonic margins
omit lateral loss of coverage. For shaft guides and separate tie core nodes see below.

Optional search (default false) projects original first-side samples along
reference normals onto the closest displaced opposing triangles in each patch.
Freeze that map through each mechanical and heat step, then rebuild it for
end reactions and the next step. interval_target, interval_state, impulse,
work and heat describe the advance. target (null outside), source_m, state
and pressure describe the endpoint after shear projection. No new samples
outside the original integration domain. Axial thermal changes and signed
changes from re-pairing are itemized as axial_parameter_J and remap_J within
parameter_work_J. In #2683 one vertex leaving costs 0.102 J. Refine time
and spatial sampling, retaining #2660, #2655 and #2630. No remap heat.
Static rebalancing also iterates the trace. Its optional restart replaces
relative velocity by zero, keeps the base path, clock and temperature and
reports the mechanical energy jump reset_J separately. This is an imposed
reset, with no simulated settling time or dissipation.

对象写法启用轴向拉杆，按承压面平均位移、热胀及预载扣除量计算单向
拉力。可选 supports 沿用相对增量坐标的节点限位格式，按闭合时长导热。
stops.axial 列伸长、张力及支承。active_fraction 与 axial_impulse_N_s 先列
拉杆再列支承，changed 在原面样点之后按此顺序编号。模态及谐响应共用
正值分支，零伸长算松弛，假设粘着和配对冻结，谐响应裕量未检查横向
越界。径向导向与独立杆芯温度见下文。

可选 search 默认关闭。沿参考法向将原第一侧材料点投影到本区当前最近
对面三角形，步内力热冻结映射，步末重搜求反力并供下步使用。区间
interval_target、interval_state、冲量、功和热与末端 target（越界为空）、
source_m、剪力回投后的状态及压力分列。原积分域外不新增样点。
parameter_work_J 包含热胀变支 axial_parameter_J 和换配对 remap_J，
后者不回热。#2683 单顶点离场即损失 0.102 J，需检查时空采样并保留
#2660、#2655、#2630。静态重衡也迭代配对，可选用其 restart 续算，保留
基座、时钟与温度，相对速度置零，以 reset_J 单列机械能跳变。此人为重置
未模拟实际稳定耗时与耗散。

### Refresh both faces / 双侧面域更新

```python
from os_physics import examples, import_contact, solid_pulse
import json

m = examples.load("analysis/mount_supports")
m["ties"][0].update(core_initial_K=305., capacity_J_K=.5, conductance_W_K=.3)
s = import_contact.solve(**m)
j = solid_pulse.from_mount(s, 0)
j.update(stops=dict(preload_faces=True, search="area"),
         segments=[dict(dt_s=1e-6)], sparse_modes=3)
with open("area.json", "x") as f:
    json.dump(j, f)
```

```sh
os-physics --analysis solid_pulse area.json --fields steps/0/stops/geometry/projected_m2,steps/0/frequency_Hz,steps/0/tie_cores
```

The synthetic export carries the **saved** tie core. Object-form stops use
the existing tie radial clearance law and thermal core even without search.
Each half has twice the end-to-end conductance. Core storage is part of
stored_J. A radial secant in squared radius accounts for work through
clearance. For harmonic guide checks the complex offset norm bounds the
oscillation. The guide event indices follow supports.

Area search clips every current face pair on its normal bisector and uses
three interior points per intersection triangle. Supply initially planar,
overlapping patches, geometric gaps, small rotations and single-valued
surfaces without folds. No wear offsets. Both material traces, normals and
projected weights are frozen during each step. Inspect interval_geometry
for impulses, work and heat and geometry for endpoint pressure and shear.
entered_m2 measures new first-side material in current projected area.
The nearest old first-side sample in the patch supplies shear inside old
coverage, minimally rotated and returned to the friction disk. Newly
covered material starts without inherited shear. This approximation
can smear slip fronts. remap_J includes changes in quadrature and storage.
changed includes −1 for a change of triangle pairs. Subdivide rapidly
moving contacts. This cannot capture a full crossing between saves.
The original search=true and #2683 evidence remain available.

Use solid_pulse.settling(result, displacement_m=1e-5, speed_m_s=.001,
dwell_s=.05) after solving a held drive with equilibrium=True. It checks
the actual damped trajectory against each current static target, requiring
the final uninterrupted sample run to meet both nodal norm limits.
It cannot certify excursions between samples. Keep dynamic restart separate
from equilibrium.restart. The latter imposes zero velocity instantly.

此合成例继承存档杆芯温度。对象形式的 stops 即使不重搜，也支持原拉杆的
径向间隙和热芯。每半段热导为总热导两倍，stored_J 含杆芯储热。以径向
距离平方的割线核对跨间隙功，复幅值范数给谐响应偏移上界，导向事件接在支承后。

面积模式按当前两面法向平分线投影求交，交叠子三角形各用三个内点。
要求初始平面有交叠、几何间隙、小转角和无折叠单值面，不支持额外磨损偏置。
每步冻结双侧材料迹、法向及投影面积。冲量、功和热查 interval_geometry，
步末压力与剪力查 geometry。entered_m2 按当前投影面积计第一侧新入材料。
旧覆盖内取本区第一侧最近旧样点剪力，经最小转动回投摩擦圆盘。新入区
不继承剪力。此法可能抹平滑动前沿。remap_J 含换积分与储能差，
changed 中 −1 表示三角形配对变化。快速滑行须细分，无法检出步内完整穿越。
原 search=true 与 #2683 证据保留。

持续加载时以 equilibrium=True 求解，再按上例调用 settling，逐点对照真实
阻尼轨迹与当前静态目标，末段连续采样须同时满足节点位移误差及速度模长
上限并达到指定时长。不能担保样点间无越界。动力 restart 与瞬时清零速度的
equilibrium.restart 分开保存。

### Midpoint contact and opening / 步中接触与开离

Use the following synthetic input from the installed package with tests on
PYTHONPATH. The same stops object works in solid_pulse JSON, event_pulse
and event_stream. Keep the search choice fixed across restarts.

```python
from test_pulse_faces import blocks
from os_physics import solid_pulse
job = blocks(2,45.)
job["stops"] = dict(preload_faces=True, search="swept")
command = job.pop("segments")[0]
step = solid_pulse.to_event(**job,segment=command,tolerance_s=1e-6)
print(step["bracket_s"], step["result"]["steps"][0]["stops"]["state"])
```

The implicit midpoint geometry iteration starts every trial from accepted
spring memory. A discontinuous linear shear traction on each source
material triangle is rotated, integrated over common area and projected
in L2 with zero extension. This preserves integrated traction and first
moments in the source chart before the friction return, but can smear
a front or overshoot locally. Use uniform initial shear per nonmatching
patch. Matched patches take three nodal preloads per triangle. Inspect
midpoint_remap_J in stops and remap_J at the endpoint, both included in
parameter_work_J, neither added to heat. Work, heat, slip and interval_changed
use interval_geometry. The end report uses a fresh search and friction cap.
A changed marker of −2 indicates a change of the open/loaded classes
present on a pair. Marker −1 includes a pair seen only at midpoint.
The large travel in test_whole_crossing is a geometric stress test.
Entries away from all three samples and changes within a mixed pair
can be missed. Refine max_step_s in event_pulse separately from the
bisection tolerance, and refine the mesh. A vanishing work balance alone
does not certify timing or heat (#2683, #2660, #2655, #2630).

以上合成例每次迭代从同一接受态重建步中双侧重叠面。按第一侧材料坐标
对公共面积积分，转动后作分片线性投影，新进区按零延拓。摩擦截断前保持
合力与一阶矩，局部仍可能平滑或过冲。非匹配初始剪应力每片须均匀。
步中与末态重映射能量均计参数功，不作摩擦热。区间功热按步中网格读，
末态重新投影。−2 表示某面对的开闭类别集合变化，−1 包括仅步中出现的面对。
三次采样之间的短穿越或局部开闭迁移可能漏检，需独立加密时间步与网格。

### Travel-limited events / 按行程细分事件

With installed os-physics and tests on PYTHONPATH, try this synthetic
geometric stress test. Set `sweep_fraction` on each event_pulse command
with swept search (also accepted by solid_pulse.to_event).

```python
from test_pulse_swept import fast_pass
from os_physics import event_pulse
job = fast_pass()
job["segments"][0]["sweep_fraction"] = .25
row = event_pulse.solve(**job)["steps"][0]
print(row["events"], row["slip_J"], len(row["pieces"]))
```

A trial step bounds projected overlap along the solved chord by linear
envelopes of vertex differences along both triangles' entry edge normals.
For each candidate, limit relative vertex travel to the requested fraction
(0,1] of the smaller minimum altitude, or advance to 95% of a distant
entry bound. Retry from the original state, then bisect detected changes.
See stops.sweep_trials for pre-bisection windows in fractions of each trial.
Every accepted piece, even a travel cut without an event, advances thermal
and spring history and counts against max_substeps. Keep remaining drives.
The trial itself must converge. Large normal changes, grazing, acceleration
and subcell excursions can defeat this test. Independently refine max_step_s,
fraction and tolerance_s. trace_impulse_N_s is the actual mid-trace paired
nodal impulse before preload subtraction, excluding ties and supports.
trace_moment_N_m_s sums its moments in deformed midpoint coordinates about
pivot_m. Separated faces with shear can carry a net couple.

在扫掠搜索的事件指令中设置 sweep_fraction（大于零且不超过一）。
按已求试步弦线，在两三角形初始边法向上以顶点差包络筛查投影重叠，
候选相对行程受最小高乘该比例约束，远距离可先行至进入下界的 95%。
从原状态重算，再二分已检出事件。sweep_trials 给二分前各试步的归一化
候选窗。无事件的细分同样消耗步数，并推进热态与切簧，须续算剩余指令。
试步需先收敛。转角、加速、擦边及局部短交叠仍可能漏检，须分别加密。
节点冲量不扣预载，不含拉杆和支承。按步中变形位置取对 pivot_m 的冲量矩，
分离表面的切力可有净力偶。合成算例 40 ms 内约 1、11 ms 进出，
原规则漏检。比例 .5/.25/.125/.0625 滑功约 3.9155/4.0006/3.9880/3.9875 J，
恒速几何参照 4 J，最细例机械残差约 −12.27 µJ。保留 #2683 原结果。

### Reverse during a sweep / 步内转向与擦边

```python
from test_pulse_swept import turning, corner
from os_physics import event_pulse
for job in (turning(), corner()):
    job["segments"][0].update(sweep_fraction=1., sweep_curve="quadratic")
    r = event_pulse.solve(**job)["steps"][0]
    print(r["events"], r["slip_J"], r["mechanical_residual_J"])
```

Opt in per command alongside sweep_fraction. A quadratic Bézier trial
through both positions uses end position minus half the step times end
velocity as control. The midpoint update also matches the projected
initial velocity. On each fixed entry separating axis, the maximum
projected vertex difference at each control bounds the support polynomial
from above. Intersect its nonnegative windows, including disconnected
intervals. In sweep_trials the speed_bound_m is per unit trial fraction,
and turn marks a resolved minimum of relative centroid speed. Try interior
overlap or separation windows, shorten at turns and re-solve before
accepting any history. A point touch alone has no integrated area.

Bounds concern that interpolant and fixed projection. A shorter nonlinear
solve can move a root, and face rotation, local deformation and multiple
changes may still hide encounters. Compare slip and heat separately from
event timing. The 25 m/s synthetic turnaround at 20 ms produced 0.3544,
0.3701, 0.4073 and 0.4100 mJ at fractions 1, 1/4, 1/16 and 1/64.
The finest mechanical residual was −0.959 nJ. See #2683.

在 sweep_fraction 旁启用二次轨迹。控制点为终点减去半步末速位移，
与中点算法的投影初速一致。用各控制点的顶点差最大投影构造支撑上界，
求各初始分离轴非负区间的交，保留多段候选。在短暂重叠或分离窗内试算，
相对形心速率极小时拆步，重算后再接受。零时长相切本身没有面积时积。
speed_bound_m 按单位试步比例计，turn 为可分辨的速率极小点。
限固定投影插值，转面、局部变形和多次变化仍可能漏检。合成转向在
11.056、28.945 ms 左右进出，窄角擦边在 11.617、13.384 ms 左右进出，
原弦线规则在相同比例 1 均漏检。事件已检出不保证滑功收敛，
转向四档滑功仍有上列偏差，保留 #2683。

### Follow the rotating projection / 跟踪转动投影面

In the preceding event example set `sweep_curve="bisector"` alongside
`sweep_fraction`. Keep the same quadratic trial. This option follows the
instantaneous bisector of the two face normals. For each opposite vertex
and edge, form the scalar triple products p and q of the edge, vertex
offset and each unnormalized normal A and B. Projected incidence requires
p²|B|² − q²|A|² = 0. The polynomials have degree at most 24. Interpolate
in a Chebyshev basis, split on candidate real roots and check all six
oriented edges at interval midpoints. Include individual triple roots
for parallel faces. Squaring can introduce extra cuts, so join adjacent
overlap intervals. See `sweep_trials` before event bisection. Continued
commands retain the projection option.

Run `python -m unittest test_pulse_bisector` with tests on PYTHONPATH.
For two parallel unit triangles with slope s = 0.2 (2x² − 1), x from
−1 to 1 and horizontal offset 1.01 m, projection gives overlap for
1+s² > 1.01. Four roots separate three windows. A second case with one
turning face uses the half-angle formula independently. These are
kinematic checks. The full synthetic reversal still brackets two events.
The root computation is floating point and can miss nearly coincident
or poorly scaled roots. Require nondegenerate, mildly deformed patches
with consistent normal orientation throughout the trial. Overlap alone
cannot establish normal closure. Refine steps and check heat and work
independently. Earlier discrepancies including #2683 remain open.

上例改用 `sweep_curve="bisector"` 并保留行程比例。二次轨迹上按两面
当前法向角平分面投影。对每个边和对侧顶点，用两面未归一化法向各取
一次混合积，消去归一化分母后得至多 24 次多项式。切比雪夫插值求根，
平行面另取各混合积的根。按候选根分段，在中点核对六条有向边，合并
相邻重叠窗。续算保留此选项。上列合成几何检验中，平行面出现四个根及
三个窗口，单面转动另用半角公式核验。完整转向例仍捕获两次事件。
浮点求根可能错过近重根或尺度相差悬殊的根。限全程法向定向一致、
轻微形变且不退化的面片。投影交叠不能保证法向闭合，须分别细化步长并
核对热量和功，保留 #2683。

### Normal closure inside projected overlap / 投影交叠中的法向闭合

Use `sweep_curve="closure"` with the same swept search, sweep_fraction
and event tolerance. Each bisector window starts with 17 evenly spaced
times. Reclip both triangles, transport their inward directions and test
the same three-point rule per clipped triangle as the area solve. A pair
is loaded if any quadrature gap including gap_m − preload_Pa/kn_Pa_m
is strictly negative. Empty intersections count as unloaded.

Within each interval, restrict the quadratic Bézier path and form all
nine cross products of control edges per face. The raw moving normal
lies in their convex hull. A ball of radius R about their mean c gives
an angular chord bound 2R/|c| after normalization, provided orientation
is stable. Repeat for the bisector. Enclose signed gaps using all relative
vertex controls and the bisector error times their length. Skip uniformly
open or closed arcs when endpoint samples agree, conditional on projected
overlap throughout the window. Subdivide the remaining arcs breadth first,
until the sample count reaches 257 before switch bisection. Inspect
`uncertain_windows` for all unresolved arcs including those at tolerance.
These floating-point tests depend on the computed overlap and valid,
nondegenerate faces. They do not certify clipping topology.

Each candidate's `closure` records samples, first_loaded, max_unsampled_fraction
and switches. Multiply each bracket by that trial's dt_s for local
seconds. A switch reports the state at its right endpoint. For two or
more transitions the solver retries at a witness between the first two,
subject to the existing travel and turn limits. These are brackets on a
quadratic trial, not error bounds on time integration. A change shorter
than the sample spacing can escape detection. A change of clipping
topology can move a quadrature point. Refine max_step_s independently
of tolerance_s and inspect actual event brackets and work.

采用相同扫掠设置，指定 `sweep_curve="closure"`。在每个交叠窗等距取
17 点作为初样。局部二次曲线上以两边控制向量的九种叉积包围未归一
法向，按归一前向量的变化球估计法向及平分方向变化。用顶点差的控制值
与方向变化包围间隙。以计算的投影交叠窗连续有效、面不退化为前提，
间隙同号且端点相符时跳过，否则逐层对半细分。每窗初样与加密点合计达到 257 后停止加密，切换二分另计。uncertain_windows 含预算耗尽或达到时间容差
仍不能排除切换的区间。解析间隙 (u−0.53125)²−0.0002² 两根都在原样点
之间，62 点定位两根，各区间宽度小于 1e−8，u 为试步时间比例。
各采样点重新裁剪并按面积求解的三点规则检查含预载的法向间隙，任一点
负间隙即记承载，无交叠记卸载。候选项 closure 给出起始状态、最大未采样
间距和切换区间，区间乘本次试步 dt_s 得相对秒，loaded 是右端状态。
两次切换之间取见证点缩步重解，同时保留原行程及转向限制。区间只针对
二次试轨迹，短窗仍可漏检，裁剪拓扑也可改变积分点。分别细化步长与
时间容差，核查实际事件和能账。合成法向往返例中，投影始终重叠，
40 ms 首次试步报两次切换，重解后约 9.879 ms 闭合、30.571 ms 打开。
安装后按上节方法运行 `python -m unittest test_pulse_closure`。

Projected edge-side sign changes inside continuous overlap are saved in
candidate topology. Closure also seeds those cuts and intervening midpoints
before subdivision, so initial samples can exceed 257. first_mixed and
partial_switches track mixed versus fully compressed quadrature in addition
to any-load detection. Two mixed/full transitions can shorten the trial to
an interior witness. Edge-side changes include possible changes on extended
lines. Inspect actual clipped sets, unresolved intervals and energy after
re-solving. Run test_pulse_partial for synthetic continuous overlap and
local unloading without full separation.

连续交叠内部的投影边侧符号变化写入候选 topology。闭合搜索先加入这些
分点及段中点，初样可超过 257。first_mixed 和 partial_switches 另记
全压紧和部分压紧之间的变化。两次变化可取内部见证时刻重求。延长线也
可能产生候选，仍须核查实际裁剪集合、未决区间和重求能账。合成检验见
test_pulse_partial。
