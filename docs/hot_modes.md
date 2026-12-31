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
