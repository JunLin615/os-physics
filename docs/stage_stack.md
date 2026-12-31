# Stacked translation stages / 位移台叠装

```sh
os-physics --example stage_stack > xy.json
os-physics --run-example stage_stack --fields positions/1/static/displacement_m/tip/2
```

```python
from os_physics import examples, solve
case = examples.load("stage_stack")
case["travel_m"] = [[0, y] for y in (-.025, 0, .025)]
for row in solve(case)["positions"]:
    print(row["travel_m"], row["static"]["sight_rotation_rad"])
```

Enter stages from floor to payload. Use one right-handed world frame for
all home coordinates, including mass centres, pad contacts, point loads and
observation points. Each row gives one signed travel per stage along its unit
axis. Omit axis on a stationary table with zero travel. Stage i and its loads
and probes follow the cumulative travel through i. The compliant interface
to the previous stage (floor for the first) acts at coincident points.
Pads move with the child by default. Set rides to parent for stationary
bearings along which the child slides. Use rail below to check engagement at each position.
All rows are independent settled configurations with drives locked.

Use rigid bodies with world-aligned principal moments about the COM in xyz
order. Include attached masses in the COM and moments. Extra loads are dead
forces and supply no inertia. Each pad has bilateral diagonal stiffness in
world axes. Calibrate these inputs separately. A tensile reaction can require
preload or retention. Check small rotations, stroke and load limits externally.
The dense linear model excludes flexure within a stage, lift-off, backlash,
gyroscopic effects and geometric stiffness.

pose_m_rad gives absolute incremental COM translations and rotation vectors
in stage order. Probe motion already includes rotation. For two probes with
current unloaded baseline b, sight_rotation_rad is b × (u2−u1) / |b|²,
excluding roll about the baseline. natural_Hz lists all undamped modes.
The synthetic input predicts tip z motion −2.348 µm at home and −2.483 µm
at y = ±25 mm. A 10 N upper load at +25 mm divided into four lower supports
at y = ±48 mm gives roll −0.25 / (4 × 5e6 × .048²) = −5.425 µrad.
No measurements are involved.

按从地面到载荷的顺序列出台体。质心、导轨垫、外力和观测点都用同一右手坐标系
的零位坐标。travel_m 每行按级给出沿单位轴的有符号行程。固定平台省略轴，
行程填零。各级质心、载荷和测点叠加本级及之前的全部行程。每组垫连接本级与
上一级，首级接地，两侧在同一点传力。垫默认随本级移动，固定轴承设 rides
为 parent。可用下文 rail 核对导轨有效范围。每行都在驱动锁定后独立求解。

刚体质心主惯量沿全局 xyz 排列，附加质量计入质心和惯量。外力不附带惯量。
垫沿全局三轴独立、双向线弹性，参数需另行标定，若受拉应核实预紧与防脱。
需自行检查小转角、行程与承载限制。稠密线性模型忽略台体内部弯曲、开离、
回差、陀螺效应和几何刚度。

pose_m_rad 依次给出各级质心相对未加载位置的绝对平移和旋转向量。测点已计入
转动。两测点以当前行程下未加载连线 b 为基准，视轴偏转按 b × (u2−u1) / |b|²
计算，不含绕该轴的滚转。natural_Hz 列出全部无阻尼固有频率。合成例零位和
横移 ±25 mm 时末端 z 位移为 −2.348 和 −2.483 µm。正行程时上级总载荷
10 N 产生 −0.25 Nm 力矩，除以下级四垫转动刚度得 −5.425 µrad，未用实测。

## Optical table vibration / 光学平台振动

```sh
os-physics --run-example optical_table --fields positions/0/harmonic/1/real/sight_rotation_rad
```

Add harmonic drives to any stack. Each positive frequency requires floor_m
at every first-stage pad and accepts optional forces. Each force names a
stage, point_m at home and force_N. Both floor displacement and force are
peak phasors [real xyz, imaginary xyz] using exp(+iωt). damping_Ns_m gives
three parallel dashpot coefficients per pad (default zero). Absolute
incremental responses exclude static sag. The dense solve uses K + iωC − ω²M
and includes imposed motion through both stiffness and damping. Pad forces
act on the child. input_W includes floor work and applied forces. Compare
with mean loss_W summed over all dampers. No thermal feedback is implied.
At 5 Hz the example drives the east isolators a quarter cycle ahead of the
west. Predicted sight rotation about y is (1.252 − 2.988i) µrad and total
dissipation 4.040 µW. These are synthetic predictions.

任意叠装可加入 harmonic 列表。每个正频率需给全首级各垫的地面位移 floor_m，
可通过 forces 加载，逐项指定 stage、零位 point_m 和 force_N。位移与力采用
峰值相量 [实部三分量, 虚部三分量]，时间因子 exp(+iωt)。各垫 damping_Ns_m
为三轴并联黏性阻尼，缺省为零。输出是绝对振动增量，不含静态下垂。
稠密方程 K + iωC − ω²M 同时计入地面激励的弹簧和阻尼项。各垫力作用于本级。
输入平均功率含地面及外力做功，可与全部阻尼平均耗功比较，无热回馈。
合成例 5 Hz 下东侧支点超前西侧四分之一周期，绕 y 轴视轴偏转
(1.252 − 2.988i) µrad，总耗功 4.040 µW。

## Restart a floor pulse / 地面脉冲断点

```python
from os_physics import examples, solve
case = examples.load("table_pulse")
first = solve(case)["positions"][0]["history"]
case["history"] = dict(times_s=[.16, .20, .24], restart=first["restart"],
                       floor_m={pad: [[0, 0, 0]]*3 for pad in case["stages"][0]["pads"]})
second = solve(case)["positions"][0]["history"]
samples = first["samples"] + second["samples"][1:]
```

history interpolates each ground pad's xyz displacement linearly between
times_s knots. The dashpot sees each segment's velocity. A dense augmented
matrix exponential advances absolute vibration about the static state,
initially at rest. It retains all modes. Only knot readings are returned.
Add knots for peaks. Each position can restart independently. Save its
restart object as JSON and pass it with that single travel row. Repeat
the last time and all floor positions. Exact matching includes the frame,
body order, COMs, travel, floor mounts, static load vector and assembled
mass, stiffness and damping. Keep the original case alongside the state.
The example west-side triangular pulse gives 0.317 µrad about y at 40 ms.

history 在 times_s 各时刻间线性插值每个支点的地面 xyz 位移，阻尼采用分段速度。
从静态平衡处静止起步，以稠密增广矩阵指数推进全部模态的绝对振动增量。
仅输出节点时刻，寻找峰值需加密。按行程分别保存 restart 对象及原输入。
续算时仅传该行程，重复末时刻和所有地面位置。严格核对坐标系、台体顺序、
质心、行程、地面支点、静载向量、质量、刚度和阻尼矩阵。西侧合成三角脉冲
在 40 ms 时给出绕 y 轴 0.317 µrad 的视轴偏转。

## Eccentric payloads / 偏置载荷

```python
from os_physics import examples, solve
case = examples.load("stage_stack")
top = case["stages"][1]
del top["loads"]
top["payloads"] = [dict(mass_kg=.5, centre_m=[.04, 0, .06])]
print(solve(case)["positions"][0]["natural_Hz"][0])
```

To add a rigid payload separately, leave the bare carriage data unchanged.
Each payload follows the stage and contributes weight and coupled inertia.
Supply its home COM and mass, optionally its own xyz principal inertia about
that COM in inertia_kg_m2 (default point mass). Avoid double counting the
load. combined reports each loaded stage's mass and COM. Poses still refer
to the bare carriage COM. In the example, gravity gives the same 5 N as
the removed force, while the added inertia lowers the first frequency.

单独添加刚接载荷时，台体参数只含空台。payloads 各项给出零位质心和质量，
可选自身质心处沿 xyz 的主惯量 inertia_kg_m2，默认质点。随台移动，计入重力及
平移转动耦合惯量。请勿重复加载。combined 列出各级加载后的质量、质心，
位姿仍以空台质心为准。上例重力与删除的 5 N 力等效，附加惯量降低首频。

## Finite guide engagement / 有限导轨搭接

```python
from os_physics import examples, solve
job = examples.load("stage_stack")
for pad in job["stages"][0]["pads"].values():
    pad["rail"] = dict(length_m=.01, span_m=[-.03,.02])
print(solve(job)["positions"][1]["static"]["pads"]["X"]["0"])
```

length_m is the full pad length along the stage axis. On the opposite
body specify rail endpoints relative to the pad centre at home. At
each locked position scale full-pad stiffness and damping by the overlap
fraction and shift the point spring to the overlap midpoint. With rides
set to parent the rail travels with the carriage. Zero overlap removes
the pad's force. Check for insufficient constraints. The sampled
configuration stays fixed during vibration. This lumped approximation
ignores torsion within a pad, edge effects and transverse misalignment.

沿台体行程轴给出垫长，以零位垫中心为原点指定对侧导轨端点。若垫固定
在上一级，导轨随本级移动。合成例正移 20 mm 时各垫覆盖一半，作用点相对
垫中心移 −2.5 mm。按覆盖比例缩放全垫刚度与阻尼，脱轨后不再传力，
约束不足时报错。振动冻结锁定位置。忽略单垫内部抗扭、边缘效应和横向偏移。

## Where does vibration heat go? / 振动耗散热流向哪里？

```sh
os-physics --run-example workflow/table_heat --fields steps/drive/fields/positions/0/harmonic/0/loss_W,steps/heat/fields/fields/thermal_baths
```

Set child_fraction per pad to split mean viscous loss into child_W
and parent_W. axis_loss_W lists the same total by world axis. Each
frequency is a separate operating point. This synthetic workflow takes
the 5 Hz case with 100 µm peak floor motion, maps 60% of each pad's loss
to its own 200 mm square footprint and leaves the rest in the floor.
The top surface alone rejects 24.238 mW, for a mean rise of 2.525 mK.
The separate thermal slab is clamped on its negative x face for static
expansion. Its effective material does not determine the rigid table
inertia. No update of damping with temperature.

各垫用 child_fraction 将黏性周期平均耗功分到本级和上一级，
axis_loss_W 为同一总量按全局轴拆分，各频率为独立工况。合成 5 Hz
地面峰位移 100 微米，各垫 60% 耗功映射至各自 200 毫米方形底面，
其余传给地面。顶面排出 24.238 mW，平均温升 2.525 mK。
静态热弹板在 x 负侧夹持，有效材料与刚体惯量独立给定，温度不回改阻尼。

## Acceleration and lift-off / 加减速和开离

~~~sh
os-physics --run-example stage_drive --fields positions/2/static/pads/Y/0,positions/2/natural_Hz
~~~

For each travel row give relative axis accelerations in acceleration_m_s2.
Subtract the cumulative translation acceleration from gravity on each
carriage and its attached masses. Explicit forces remain unchanged.
Specify gap_z_m on a pad to carry only positive z normal force
kz max(0, −gap_z_m − relative_z). Independent lateral guides remain
bilateral. Resolve active sets from all engaged until the signs agree.
A singular branch or cycle needs further analysis. Frequencies freeze
the current contacts, with exact zero compression treated as open.
These are independent quasi-static load snapshots. Do not combine with
history or harmonic. No drive compliance, friction, impact or ramp dynamics.

按 travel_m 每行给逐级相对轴加速度。各台及附属质量从重力加速度中
减去累积平动加速度，指定力不变。给定 gap_z_m 时仅沿 +z 承压，
横向独立导向仍双向。从全部接触开始按压缩符号重求，奇异或循环报错。
频率冻结接触，零压缩算开离。独立准静态快照不能联用时程与谐响应，
未计驱动柔度、摩擦、碰撞和变速瞬态。

In the synthetic example the recessed Y pad carries 0.125 N at rest.
At −3 and −4 m/s² on X and Y it opens by 0.299 µm. The three other
pads carry 4.583, 2.219 and 3.198 N. The first mode is then 313.2 Hz.

合成例 Y 台首垫低 1.5 µm，静止承载 0.125 N。两轴加速度为 −3、
−4 m/s² 时开离 0.299 µm，其余三垫承载 4.583、2.219、3.198 N，
此时首频 313.2 Hz。

## Flexible stage segments / 台体柔性段

~~~sh
os-physics --run-example stage_beam --fields positions/0/static/beams,positions/0/natural_Hz
~~~

Split a carriage into consecutive rigid segments. For each extension
set pads to {}, omit axis and use zero relative travel and acceleration.
Its beam joins root_m on the preceding segment to tip_m on this one,
both specified at home in world axes. Include mass and inertia on the
segments. The massless Euler–Bernoulli span uses EA_N in tension,
equal bending rigidity EI_Nm2 in both planes and GJ_Nm2 in torsion.
Modes, floor history and harmonic response use the same stiffness.
Only static results include end loads (on the child, about tip_m).
No distributed beam inertia, transverse shear compliance or buckling.

把台体拆成相邻刚段。延伸段 pads 为空对象，无 axis，相对行程及加速度
为零。梁连接父段 root_m 与本段 tip_m，均用零行程世界坐标。
质量与惯量集中在各段。无质量梁按 EA_N 拉压、双向等 EI_Nm2 弯曲、
GJ_Nm2 扭转。模态、基座时程和谐响应共用刚度，静态另给作用于子段
端点的力及力矩。忽略分布惯量、剪切柔度与屈曲。

For 5 N at 100 mm and EI = 50 N m² the synthetic tip drops 33.33 µm
relative to a rigid continuation and rotates 0.5 mrad relative to Y.
合成例 100 mm 悬伸段端载 5 N，扣除 Y 台刚体延伸后下垂 33.33 µm，
相对转角 0.5 mrad。

## Moving guides and compliant impacts / 连续行程与弹性碰撞

~~~sh
os-physics --run-example stage_motion --fields motion/events,motion/samples/3/loss_J
~~~

~~~python
from os_physics import examples, solve
job = examples.load("stage_motion")
out = solve(job)["motion"]
job["travel_m"] = [job["travel_m"][-1]] * 2
job["motion"] = dict(times_s=[.006, .008], velocity_m_s=[[0, 0]]*2,
                     max_step_s=.00005, restart=out["restart"])
dwell = solve(job)["motion"]
~~~

Use motion instead of acceleration_m_s2, harmonic and history. Each travel_m
row has a time in times_s and one relative velocity per axis in velocity_m_s.
Check the full cubic Hermite path for overshoot. Each interval uses its own
acceleration, accumulated from floor to payload. Default start is static sag
under gravity and loads with zero perturbation velocity. For free flight
or release use motion.initial with pose_m_rad and velocity_m_rad_s, each an
array of six components per stage. Samples include sag and dynamic errors
relative to prescribed travel. Add displacement_m to moving points_m once.
Restart with the same stages, gravity, frame and shared time, travel and
velocity knot. The JSON state carries pose, velocity and cumulative integrals.
Concatenate events and omit the repeated sample.

The guide displacement is B(t)q, with q the perturbation pose. Damping uses
its total derivative including changes in the lever and rail midpoint. For
signed gap g below zero the z reaction per full pad is −k g + c max(0,−dg/dt).
Open contacts carry zero normal load. Lateral guides remain bilateral.
The overlap fraction scales both forces. Energy uses the translating reference,
including kinetic and spring energy, effective_work_J from gravity, applied
loads and inertial forces, and guide_work_J from changes of spring area and
lever at fixed q. imbalance_J is the segment change in mechanical energy
plus damping loss minus both works. This excludes nominal motor energy.

DOP853 advances each interval with relative tolerance 1e-8 and absolute
tolerance 1e-13 in SI. Choose max_step_s small enough to resolve contact
and rail transitions. Events report signed gap crossings with nonzero overlap
and normal speed. Multiple crossings within a step can be missed. Check
step sensitivity. No rigid impulse law, automatic end stops or distributed sticking.
The synthetic XY input gives first separation at 0.528 ms, renewed contact
at 2.590 ms at 2.904 mm/s closing speed, and total loss 4.367 µJ by 6 ms.

motion 替代 acceleration_m_s2、harmonic 和 history。按 travel_m 各行给出
times_s 和各轴相对速度 velocity_m_s，检查三次 Hermite 插值全程是否越限。
各段加速度自底向上累加。默认从重力和外力下的静挠度、零扰动速度起步。
自由落体或释放可给 motion.initial，每级六分量 pose_m_rad 和
velocity_m_rad_s。采样位姿含下垂，均相对规定行程。将 displacement_m
加到随动的 points_m 一次。续算保持台体、重力和坐标系，重复末时刻、
行程及轴速度。JSON 断点含位姿、速度和累积积分。拼接事件，去重交界采样。

导向变形 B(t)q 的全导数计入力臂及搭接中点变化。间隙 g 为负时全垫
法向力为 −k g + c max(0,−dg/dt)，开离为零，横向导向始终双向。力按
搭接比例缩放。平动参考系内机械能含动能及弹性能，effective_work_J 含
重力、外载及惯性力做功，guide_work_J 是固定位姿时面积及力臂变化的功。
imbalance_J 为段内机械能变化加阻尼损耗减两项功，不计名义电机耗能。

DOP853 各段相对容差 1e-8，SI 绝对容差 1e-13。用 max_step_s 解析碰撞
和搭接变化，核对步长敏感性。事件记录搭接非零且有法向速度的间隙过零，
单步多次穿越可能遗漏。未计刚性冲量、自动行程限位或分布式静摩擦。
合成 XY 算例 0.528 ms 首次开离，2.590 ms 以 2.904 mm/s 闭合，
6 ms 累计耗散 4.367 µJ。

### Running off a rail / 越出导轨

Motion splits the cubic path at changes of overlap and uses the limiting
guide work rates from inside each segment. For either pad carrier, nonzero
speed crossings of the outer limits report edge_exit or edge_entry.
An incoming unilateral pad with negative signed_gap_m gives edge_impact.
The z spring and compression dashpot build reaction from zero with growing
overlap. inward_speed_m_s is positive into the rail. Automatic sidewalls,
rigid impulse and perturbation feedback to nominal travel are excluded.
The synthetic excursion in test_edge_excursion moves 100 u(1−u) µm over
one millisecond (u from 0 to 1). Both carriers lose support at 0.25 ms and
reengage under compression at 0.75 ms despite identical endpoint travel.

行程按三次插值的搭接转折点分段，各段在端点取段内一侧的导向功率。
无论垫随哪一级运动，以非零速度越界记 edge_exit，进入记 edge_entry。
若进入时单向垫 signed_gap_m 为负则记 edge_impact，法向弹簧和压缩阻尼
随搭接面积从零开始加载。inward_speed_m_s 向内为正。无自动侧壁和刚性冲量，
扰动不改变名义搭接。合成 test_edge_excursion 在 1 ms 内按
100 u(1−u) µm 运动，u 从 0 到 1。行程端点相同，仍能分辨两种垫在
0.25 ms 失支、0.75 ms 受压再接触。

### Sliding loss / 滑移耗散

~~~python
from os_physics import examples, solve
job = examples.load("stage_motion")
for pad in job["stages"][1]["pads"].values():
    pad["sliding"] = dict(mu=.2, transition_m_s=.001)
out = solve(job)["motion"]
print(sum(p["friction_J"] for p in out["samples"][-1]["pads"]["Y"].values()))
~~~

This synthetic trajectory dissipates 36.735 µJ through Y sliding in 6 ms.
Enable sliding on individual gap_z_m pads with horizontal travel or no axis.
Independent lateral springs and dampers still guide the carriage. The default
seat precedes sliding. In the common xy frame the child's material slip s
is prescribed relative axis velocity V plus the point velocity B dq/dt.
Migration of the overlap centroid moves the evaluation point only.
For normal reaction N including damping, friction_xy_N is
−mu N s / max(|s|, transition_m_s). The positive transition speed sets a
linear low-speed regime with no static sticking. Opening clears slip_xy_m_s
to null and drops friction to zero. friction_W and cumulative friction_J
are already included in pad losses. guide_work_J includes work against drag
at V. No other nominal motor work or thermal feedback is computed.

合成轨迹在 6 ms 内 Y 级滑移耗散 36.735 µJ。在水平行程或无行程轴的
单向垫上按需添加 sliding，保留独立横向弹簧和阻尼。默认在滑动前就位。
公共 xy 系中子级材料滑速 s 等于规定相对轴速 V 加点速度 B dq/dt，
搭接中点迁移仅改变取值位置。N 为含阻尼的法向力，摩擦力 friction_xy_N
为 −mu N s / max(|s|, transition_m_s)。过渡速度为正，低速段线性，
无静摩擦锁止。开离时 slip_xy_m_s 为空，摩擦清零。friction_W 和累计
friction_J 已计入垫耗散。guide_work_J 含按 V 克服摩擦做的功，
未计其他名义电机功和热反馈。

### Axial brake / 轴向制动

~~~python
job = examples.load("stage_motion")
job["motion"]["brake"] = dict(stage="X", point_m=[0, 0, .015],
                              static_N=2.5, kinetic_N=1.)
out = solve(job)["motion"]
print(out["events"], out["samples"][-1]["brake"])
~~~

One independently preloaded brake acts between a stage and its parent,
along the travel axis through point_m at home. It remains engaged beyond
rail ends. Pad sliding can coexist. The material speed includes nominal
travel and both point velocities. A scalar constraint cancels its derivative
until the required reaction exceeds static_N. Slip opposes motion with
constant force 0 ≤ kinetic_N < static_N. Events mark breakaway, stick or
reverse. At a segment start speeds within 1e−12 m/s count as zero.
force_N acts on the child. Brake loss_J is included once in total loss_J
and guide_work_J includes nominal work against the reaction. In the synthetic
test_brake_release a locked 10 MN/m spring set under travel t² m (t in s)
reaches 2.5 N at 0.5 ms.

可在一级和父级之间设置一个独立预紧制动器，沿行程轴穿过零位 point_m。
越轨后保持夹紧，可和垫滑动并用。材料速度含名义行程速度与两级点速度差。
标量约束使材料加速度为零，直到所需反力超过 static_N。滑动阻力恒为
0 ≤ kinetic_N < static_N。breakaway、stick、reverse 分别表示起滑、锁止、
反向。段初速率不超过 1e−12 m/s 视为静止。force_N 作用于子级，制动
loss_J 已计入总耗散，guide_work_J 含按名义行程克服反力的功。合成
test_brake_release 中 10 MN/m 弹簧组在锁止时随 t² m 行程加载（t 用秒），
0.5 ms 达到 2.5 N。

### End stops and heating / 限位与回热

~~~python
job = examples.load("stage_motion")
job["motion"]["walls"] = dict(left=dict(stage="X", point_m=[0, 0, .015],
    sign=-1, gap_m=6e-6, stiffness_N_m=1e7, damping_Ns_m=2000))
job["motion"]["thermal"] = dict(capacity_J_K=.01, initial_K=300.)
out = solve(job)["motion"]
print(out["events"], out["samples"][-1]["temperature_K"])
~~~

Each named stop acts between a stage and parent along its axis at home
point_m. Set sign ±1 toward the stop. Travel plus projected relative
deflection in that direction closes gap_m independently of rail overlap.
A linear spring acts under compression, with damping only on approach while
compressed. Static initialization includes stops. force_N is signed along
the stage axis on the child. Check wall_impact and wall_exit against step
size. Optional thermal folds all accumulated pad, brake and stop losses into
one insulated constant heat capacity. It assumes uniform temperature and
no change to forces unless encoder feedback is specified. Restart retains cumulative heat.

按名称为任一级设置与父级间的轴向限位，作用点为零位 point_m，sign
取 ±1 指向限位。行程加该方向相对挠度消耗 gap_m，独立于导轨搭接。
压缩时弹簧加载，只在受压接近时产生阻尼。初始就位计入限位。force_N
沿子级轴正向计正。核对 wall_impact 和 wall_exit 的步长敏感性。
可选 thermal 按整机绝热均温、定热容计算全部垫、制动和限位累计耗散
引起的温升，续算保留热量，仅设编码器反馈时温度改变受力。

### Cooling during motion / 运动中散热

In the preceding wall example add the following before solving.

```python
job["motion"]["thermal"]["baths"] = dict(
    base=dict(temperature_K=300., conductance_W_K=1.))
```

Named reservoirs exchange heat with the common stage temperature during
integration. Positive bath_out_W and cumulative bath_out_J leave the stage.
stored_J measures change from initial_K and thermal_imbalance_J subtracts
storage and net rejection from mechanical dissipation plus any motor heat. Resume with
unchanged baths. In test_baths_and_continuation two 5 W/K reservoirs at
280 and 320 K cool a 0.01 J/K stage from 310 K to 300 + 10 exp(−2) K
after 2 ms, including a restart. Resolve the shortest thermal time as well
as contact events. No spatial gradients or mechanical feedback.

在上例求解前增加上述热浴。各恒温热浴在积分中和整台均温交换热量，向外
为正。stored_J 相对初温，热量残差为机械耗散加电机发热减去储热和净排热，续算保持
热浴不变。合成双浴 280、320 K 各 5 W/K，热容 0.01 J/K，初温 310 K，
中途重启后 2 毫秒温度按解析式为 300 + 10 exp(−2) K。步长须兼顾热时间
常数和接触事件，不含空间梯度和受力反馈。

### Coupled axial brakes / 多点轴向制动

~~~python
from os_physics import examples, solve
job = examples.load("stage_motion")
job["motion"]["brakes"] = {
    side: dict(stage="X", point_m=[0, y, .015], static_N=1.25, kinetic_N=.5)
    for side, y in (("left", -.048), ("right", .048))}
out = solve(job)["motion"]
print(out["events"], out["samples"][-1]["brakes"])
~~~

Use named brakes instead of the single brake field. They can span several
stages. Axial Jacobian rows A must be linearly independent. At rest the
solver imposes zero material acceleration simultaneously via A M⁻¹ Aᵀ.
Overloads release in descending required/static force ratio, recalculated
after each release. This is a deterministic choice for competing limits.
During slip, hold_required_N assumes the other locks stay engaged and
the other moving brakes maintain kinetic drag. Events name the brake.
Check step refinement for multiple zero crossings within a step.
In synthetic test_coupled_brakes a 10 MN/m drive under travel t² m loads
each side to 0.8 N at 0.4 ms. Both release at 0.5 ms and share heat equally.
Reducing one limit to 0.5 N with the other at 100 N gives first release
at 0.316228 ms and yaw about the remaining lock. No hardware data.

用 motion.brakes 代替单个 brake，可跨级。轴向雅可比各行须线性无关，
以 A M⁻¹ Aᵀ 联立约束静止制动点的材料加速度为零。多个点同时超限时按
所需力与静限值之比从大到小依次释放并重算。滑动时 hold_required_N
假定其他静锁保持、其他滑动点保持动摩擦。事件给出制动器名。一次步进
可能遗漏多次过零，须细化步长复核。合成对照中 10 MN/m 导轨行程为
t² m（t 取秒），0.4 ms 两侧各承载 0.8 N，0.5 ms 同时起滑，等分热量。
改成两侧限值 0.5、100 N 后，0.316228 ms 单侧起滑，绕另一侧偏航。无实测。

### Axial pad locks / 随法向力变化的逐垫轴向锁

~~~python
from os_physics import examples, solve
job = examples.load("stage_motion")
for pad in job["stages"][1]["pads"].values():
    pad["lock"] = dict(static_mu=.25, kinetic_mu=.1)
out = solve(job)["motion"]
print(out["events"][:4], out["imbalance_J"])
print(sum(p["lock"]["loss_J"] for p in out["samples"][-1]["pads"]["Y"].values()))
~~~

For a unilateral gap_z_m pad on a horizontal travel axis use lock in
place of sliding. It defaults to that axis. Independent guide springs
and dampers still act. The instantaneous compressive load including normal
damping and overlap sets each pad's static and kinetic limits (coefficients
0 ≤ kinetic_mu < static_mu). Open pads have no lock force. Coincident
axial slip rows share the static reaction in proportion to instantaneous
static limits. Other rows and any brakes must be linearly independent.
Use pad.lock for signed child force, slip and heat. These contributions
are already included in the pad totals. Check max_step_s refinement near
closely spaced switches. This rigid model omits two-axis friction cones,
creep and temperature feedback.

The synthetic example releases pads 0 and 2 at 0.304255 ms and the other
pair at 0.497067 ms. Pad 0 lifts, returns and sticks again. Together the
four locks dissipate 17.867 µJ over 6 ms. In test_load_dependent_locks
four pads bearing 2.5 N each give a combined 2.5 N static limit and
1 N kinetic drag, matching the symmetric brake calculation above.

水平轴单向 gap_z_m 垫可用 lock 替代 sliding，默认限制沿轴运动，独立导向
弹簧和阻尼仍作用。静、动限值等于当下压紧力（含法向阻尼和覆盖率）
乘对应系数，0 ≤ kinetic_mu < static_mu。开离时无锁力。轴向滑移行
相同的垫按各自当前静限值比例分担静反力，其他约束行与制动器须线性
无关。pad.lock 给出对子级的有符号力、滑速和耗散，力和热已计入垫
总量。相近事件须细化 max_step_s 复核，未计双向摩擦锥、蠕变及摩擦系数温变。
合成示例中 0、2 号垫在 0.304255 ms 起滑，另一对在 0.497067 ms 起滑。
0 号垫开离后回压再锁，四垫 6 ms 锁耗散共 17.867 µJ。另用四垫各压
2.5 N 核对总静限值 2.5 N、动阻力 1 N，复现上节对称制动结果。

### Closed-loop tracking and encoder drift / 闭环跟踪与编码器温漂

~~~python
from os_physics import examples, solve
job = examples.load("stage_motion")
job["motion"]["servos"] = dict(track=dict(stage="X", point_m=[0, 0, .015],
    kp_N_m=1e7, kd_Ns_m=1000., limit_N=2., encoder_m_K=1e-4))
job["motion"]["thermal"] = dict(initial_K=300., capacity_J_K=.01)
out = solve(job)["motion"]
for row in out["samples"]:
    print(row["time_s"], row["servos"]["track"])
~~~

Each named actuator senses and acts along the child axis at home point_m
relative to the parent. For relative deflection d, position_m is nominal
travel plus d. The loop tracks travel plus optional trim_m. The measured
error is trim_m − d − encoder_m_K × (T − initial_K). Both optional
coefficients default to zero. Encoder drift requires thermal. Continuous
force on the child is kp_N_m times error minus kd_Ns_m times the independent
relative velocity perturbation, clipped to ±limit_N. The loop engages after
passive static seating and acts before brake reactions at every evaluation.
Keep servos unchanged on restart. power_W and work_J use force times the
rate of d in the moving reference. The balance subtracts total servo_work_J
separately. By default external drives exchange work without adding motor losses to
thermal. Rail overlap still follows prescribed travel. No integral action,
sample delay or thermal expansion of the mechanism.

各具名执行器在零位 point_m 沿子台轴相对父台测量并施力。相对挠度为 d，
position_m 为名义行程加 d。跟踪目标为名义行程加 trim_m，测量误差为
trim_m − d − encoder_m_K × (T − initial_K)。两可选量默认零，温漂需要
thermal。连续控制力为 kp_N_m 乘误差减 kd_Ns_m 乘独立测得的相对速度扰动，
限幅 ±limit_N。被动静力就位后接通，每次求制动反力前施力，续算保持配置。
power_W 和 work_J 用力乘 d 的变化率及其积分，平衡式另减总 servo_work_J。
默认外部驱动器损耗不回热，搭接按名义行程，不含积分控制、采样延迟和机构热膨胀。

In this synthetic XY case the force reaches −2 N at the 2 ms sample.
At 6 ms the bias is 30.969 nm and cumulative work is −1.897 µJ.
合成 XY 算例在 2 ms 采样时为 −2 N，6 ms 温漂 30.969 nm，累计功
−1.897 µJ。test_stage_servo also checks critical damping and the analytic
brake release time −1 ms × ln(0.75) under bath heating.
另以临界阻尼解析解和热浴加热解锁时刻 −1 ms × ln(0.75) 核对。

### Motor losses and feedback / 电机损耗与反馈

Add to the tracking case before solving. 在上面的跟踪算例求解前加入以下设置。

~~~python
job["motion"]["servos"]["track"]["motor"] = dict(
    force_N_A=2., resistance_ohm=1., alpha_K_inv=.004, idle_W=1.)
~~~

With thermal enabled, each motor draws signed current_A equal to clipped
feedback force divided by force_N_A. Winding resistance at initial_K scales
by 1 + alpha_K_inv × (T − initial_K) and must stay positive. Each servo's
loss_W is idle_W + I²R, integrated as loss_J even at stall. Both idle_W
and alpha_K_inv default to zero. Total motor_loss_J heats the same thermal
mass as mechanical loss_J, affecting encoder drift immediately. Keep the
two separate for mechanical balance. This excludes nominal propulsion,
regeneration, drive voltage limits and separate winding temperatures.

需设 thermal。各电机电流 current_A 为限幅后反馈力除以 force_N_A。
初温电阻乘以 1 + alpha_K_inv × (T − initial_K)，须始终为正。各执行器
loss_W 为 idle_W + I²R，停转仍积分为 loss_J。idle_W 和 alpha_K_inv 默认
零。总 motor_loss_J 和机械 loss_J 共同加热，实时影响编码器，机械平衡
单独核算。未计名义行程驱动、能量回收、电压限制与独立绕组温度。
test_stage_servo checks a stalled 2 A motor against the bath solution
ΔT = 5(1 − exp(−984 t))/0.984 K with t in seconds. A second synthetic
case releases a brake at 0.5 ms via encoder drift.
合成对照含上述 2 A 堵转热浴解析温升（秒）及温漂引起的 0.5 ms 解锁。

### Transverse locks / 横向静锁

~~~python
from os_physics import examples, solve
job = examples.load("stage_motion")
job["motion"]["brake"] = dict(stage="Y", point_m=[0, 0, .045],
    direction=[1, 0, 0], static_N=30., kinetic_N=2.)
out = solve(job)["motion"]
print(out["samples"][-1]["brake"])
~~~

Set direction on brake, each named brake or pad lock to a bench unit
vector. Pad directions must be horizontal. Each element acts only along
its signed direction. A brake rides the child. Pads follow the overlap
centre. Project nominal velocity into the lock, add relative material
velocity A q̇ and include Ȧ q̇ in the sticking acceleration. Distinct
rows must remain independent throughout travel. Identical pad rows
share capacity only with matching arm migration. In test_stage_transverse
a child moving 15 mm across a yawing parent stays locked laterally.
For a separate synthetic 1 kg carriage moving at 1 m/s axially, lateral
speed 1 mm/s under 1 N friction and 10 MN/m stiffness falls to zero
at 0.399876 ms, matching the oscillator solution. Loss is 0.231662 µJ.

在 brake、各具名制动器或垫 lock 中设实验台坐标系单位向量 direction。
垫限水平方向。每个元件只约束一个方向，力与滑速按该方向计正。制动器
随子台，垫随搭接中心。名义速度投影加相对材料速度 A q̇ 得滑速，静锁
加速度计入 Ȧ q̇。不同约束行须全程线性无关，相同垫约束仅在力臂迁移一致
时分担静反力。合成子台在偏航父台上行进 15 mm 保持横向锁止。另一
1 kg 台轴向 1 m/s，初始横速 1 mm/s，摩擦力 1 N，刚度 10 MN/m，
横向锁止时刻 0.399876 ms 与振子解一致，耗散 0.231662 µJ。

### Shared friction cone / 共享摩擦锥

~~~python
from os_physics import examples, solve
job = examples.load("stage_motion")
for pad in job["stages"][0]["pads"].values():
    pad.update(gap_z_m=0., lock=dict(direction=[0, 1, 0], static_mu=.25,
        kinetic_mu=.1, cross_sliding=dict(mu=.06, transition_m_s=.01)))
print(solve(job)["motion"]["samples"][1]["pads"]["X"]["0"]["lock"])
~~~

Optional cross_sliding on a pad lock adds regularized sliding along the
lock direction crossed with bench +Z. For signed material speed u there,
set r = −mu × clip(u / transition_m_s, −1, 1). Use positive transition
speed and 0 ≤ mu ≤ kinetic_mu. The cross force rN consumes part of each
friction disk at normal force N. Remaining static_N and kinetic_N along
the lock are N√(μ² − r²) with the corresponding coefficient μ. This
directional law prioritizes cross drag and permits one axis to stick
during continuous sliding on the other. It assumes no static capture
along the cross axis. For isotropic regularized sliding use pad.sliding.
friction_xy_N gives both components in bench coordinates. lock.loss_W
and loss_J include both once, even when sticking is true. Simultaneous
slip stops use the initial capture tolerance of 1e−12 m/s before testing
static capacity on all locked lines.

可选 cross_sliding 沿锁止方向叉乘实验台 +Z 方向滑动。该方向材料速度
u 按上述公式给出摩擦力 rN，先占用正压力 N 下的静、动摩擦圆，
剩余锁止方向限力为 N√(μ² − r²)。过渡速度须为正，滑动系数在零与
动摩擦系数之间，含端点。此方向可持续滑动，无静锁；需各向同性
正则滑动用 pad.sliding。friction_xy_N 给出实验台平面合摩擦力，
lock.loss_W、loss_J 含两方向耗散，锁止时仍可发热。多条同时减速至
静止的约束按初始化的 1e−12 m/s 容差一同捕获，再核对全部静摩擦限值。

Synthetic test_cone_capture uses 10 N total preload and 0.6 N longitudinal
drag, leaving 0.8 N lateral kinetic resistance. With mass 1 kg and lateral
stiffness 10 MN/m, 0.8 mm/s lateral slip stops at 0.399876 ms on all four
pads. Guide work at 1 m/s after 0.5 ms is 0.3 mJ.
合成对照总预载 10 N，纵向摩擦 0.6 N 后剩余横向动阻力 0.8 N。质量
1 kg、横向刚度 10 MN/m、初横速 0.8 mm/s，四垫均在 0.399876 ms
横向锁止。纵向 1 m/s，0.5 ms 时导向功为 0.3 mJ。

### Deflected overlap audit / 挠度后的搭接核对

With finite rails in motion, inspect each pad's rail_audit and the motion
rail_events list. Project relative point displacement along the stage axis
and add it to prescribed travel_m. Rotation about the pad centre can change
transverse alignment. This axial check ignores skew and lateral clearance.
signed_margin_m is the overlap length when positive and minus the nearest
edge separation when negative. overlap_m and fraction are clipped at zero.
The separate entry and exit times follow the projected motion inside each
integration interval, including parent-mounted pads. Choose max_step_s to
resolve crossings. Grazing and paired crossings in one solver step may be
missed. By default loads and the original events retain nominal overlap. If they
disagree with the audit, reconsider the guide length or operating range
before using the nominal force prediction.

运动中有有限导轨时，查每垫 rail_audit 及整段 motion.rail_events。
相对位移沿轴投影加上名义行程得到局部 travel_m，不计偏斜与侧向间隙。
signed_margin_m 正值为搭接长度，负值为分离距离取负，overlap_m 和
fraction 下限为零。另列子台和父台随动垫在采样间的进入、退出时刻。
按过边时间尺度选择 max_step_s，擦边和单积分步多次过边可能漏报。
默认受力与原 events 仍用名义搭接；若与核对结果有出入，先复核导轨长度和
使用行程。合成 test_deflected_rail_excursion 中名义静止，挠度振幅
0.316 µm 超过 0.2 µm 搭接，核对两次过边与正弦解析解。
The synthetic check compares two crossings with a sinusoidal 0.316 µm
excursion at rest over a nominal 0.2 µm overlap.

### Load feedback from finite rails / 有限导轨的受力反馈

Set `motion.deflected_overlap = True` with at least one finite rail to
recompute overlap and patch centres during elastic seating and at each
dynamic evaluation. The axial displacement and speed at each pad now
change stiffness, damping, friction capacity and moment arms. Nominal
body origins still follow the command. Points are in that reference
geometry. The moving spring field exchanges energy through
`guide_work_J`, including changing area and centroid migration even
at zero nominal speed. This is a phenomenological support law without a
separate edge force or thermal model for discarded spring energy.
Use `rail_events` for projected entry/exit instead of nominal edge events,
which are omitted in this mode. Resolve actual crossings with max_step_s.
If fixed-point seating fails, specify a physically justified motion.initial.
In test_deflected_seating, 14 N acting against a 10 MN/m guide and
another 10 MN/m pad with 40% overlap gives 1 µm displacement and
4 N of resistance from the latter.

有有限导轨时可启用 `motion.deflected_overlap`。初始弹性平衡迭代与
运动求解均以垫点轴向相对位移和速度更新搭接面积及中心，改变刚度、
阻尼、摩擦限值和力臂。台体原点仍按指令运动，点坐标以该名义构型
表示。面积与中心迁移的能量交换归入 `guide_work_J`，即使名义速度为零。
此经验导向模型未另设边缘力或脱离时储能转热。启用后只在
`rail_events` 报告实际投影进出，步长要能分辨过边。初始不动点
未收敛可给出有依据的 motion.initial。合成对照中 14 N 加载，主导轨和
附加垫各 10 MN/m，附加垫搭接 40%，位移 1 µm，附加垫承担 4 N。

### Sampled control / 采样与时延

Add `job["motion"]["controller"] = dict(period_s=0.0002, delay_steps=2)`
to run all servos on a common clock independent of the travel knots.
Without this option feedback remains continuous. At the initial time
and every positive period, sample the PD request including thermal
encoder bias. After a nonnegative integer delay in periods, hold that
request until the next update. Earlier requests are zero. At a tick the
sample shows the new held_request_N before clipping, force_N after clipping,
and instantaneous_request_N from the current state. Servo work and motor
heating use the applied force. Restart preserves the clock and pending
commands in sorted servo order. In test_delayed_brake_and_restart a
synthetic 6 N request crosses the 3 N brake limit at 0.4 ms, including
after a restart at 0.25 ms. Fractional delays and clock jitter are omitted.

上述 controller 为所有伺服指定独立于轨迹节点的共用时钟。默认连续
反馈。初时及其后每个正周期采集含编码器温漂的 PD 请求，延迟非负
整数个周期后零阶保持，启动前请求按零处理。采样时刻输出刚更新的
限幅前请求 held_request_N、实际力 force_N 和按当前状态计算的
instantaneous_request_N。伺服功与电机发热采用实际力。重启保留
时钟和按伺服名排序的命令队列。合成算例 6 N 指令在 0.4 ms 超过
3 N 锁止限值，0.25 ms 重启也一致。未模拟分数周期延迟或时钟抖动。

### Paired planar brakes / 二维制动静锁

~~~python
from os_physics import examples, solve
job = examples.load("stage_motion")
common = dict(stage="X", point_m=[0, 0, .015], static_N=5., kinetic_N=2.)
job["motion"].update(brakes=dict(x=dict(common, direction=[1, 0, 0]),
                                 y=dict(common, direction=[0, 1, 0])),
                     brake_pairs=[["x", "y"]])
print(solve(job)["motion"]["samples"][-1]["brake_pairs"])
~~~

Each disjoint pair acts at one point on one stage along orthogonal axes.
Give both brakes the same pair capacities. Both stick within a shared
static_N disk. On overload, release the larger component first (first
listed on a tie), then solve again. Each sliding element opposes its own
motion with kinetic_N/√2, the inscribed square law. A stationary element
may still hold within the remaining static chord. This directional model
represents a two-element brake with fixed capacities. Pad normal load
does not set them. Each pair reports its resultant force_N in bench
coordinates, static_fraction and joint sticking state. Individual losses
remain under brakes. Synthetic tests hold 3 N and 4 N simultaneously with
a 5 N rating. Increasing the second load to 4.5 N releases that axis.

每对制动器在同一台同一点沿正交方向作用，不可重复配对。两者填同一
组额定力。合力在 static_N 圆盘内可同时静锁，超限先释放绝对分量较大
的一轴（相等按配对顺序），再解平衡。滑动轴按内接正方形模型以
kinetic_N/√2 反向阻滑，另一轴仍可在静力圆剩余弦长内保持。此双元件
方向性模型使用固定额定力，与垫正压力无关。brake_pairs 报实验台坐标
合力、静力额度占比和联合锁止状态。耗散仍按各 brakes 分列。合成对照
额定 5 N 时可同时承受 3 N、4 N，第二轴增至 4.5 N 时该轴释放。

### Winding storage / 绕组储热

Set `motor.winding = {"capacity_J_K": 0.001, "conductance_W_K": 1.0}`
to route all copper and idle heat into a separate lump per drive, starting at
thermal.initial_K. Resistance follows winding_K while the encoder follows
the stage. Positive to_stage_W heats the stage, zero conductance isolates
the coil. stored_J is stage storage alone. The balance also subtracts each
servo's winding_stored_J, retained on restart. Resolve the fastest thermal
time scale with the motion integrator. Without winding the shared model applies.

每个电机可按上例单设绕组热容和到平台的热导，初温与平台相同。铜损与
待机热先进入绕组，电阻随绕组温度变化，编码器仍随平台温度变化。
to_stage_W 为正表示平台吸热，零热导表示隔热。stored_J 仅为平台储热，
热平衡另计各绕组 winding_stored_J，支持续算。时间步应分辨最快热过程。
省略 winding 沿用共温模型。

### Isotropic brake disk / 各向同性圆盘制动

Replace the pair above with `brake_pairs=[dict(disk=["x", "y"])]` to
release both axes together. The kinetic force has magnitude kinetic_N
and opposes the instantaneous two-component slip. A numerical capture
layer of 1e−10 m/s smooths launch and projects both velocities to rest on
arrest, then checks static capacity. Resolve stops with max_step_s.
For a horizontal disk add `normal=dict(pads=["0","1"], reference_N=10.)`
inside the disk specification. Both ratings scale by the current summed
unilateral pad load divided by reference_N. This is a single brake at the
specified point. Its heat remains in brakes. Avoid assigning separate
friction to the same physical contact. At lift-off capacity vanishes
and static_fraction is null.

用上述 disk 写法替代列表配对可使两轴同时释放，滑动合力大小为
kinetic_N，方向与瞬时二维滑速相反。起滑采用 1e−10 m/s 数值过渡层，
降至此速度时同时投影到静止并复核静锁容量。用 max_step_s 分辨停车。
水平圆盘可在同一字典内加 normal，按同台所列单边垫当前总正压力与
reference_N 之比缩放动静容量。制动力集中作用于指定点，热量计入
brakes，避免在同一接触重复设置摩擦。全部脱开时容量为零，占比为空。

### Distributed guide braking / 多垫分布制动

~~~python
from os_physics import examples, solve
job = examples.load("stage_motion")
for pad in job["stages"][0]["pads"].values():
    pad["gap_z_m"] = 0.
job["motion"]["pad_brakes"] = dict(
    left=dict(stage="X", pads=["0", "1"], mu=.2, transition_m_s=.001,
              command=[0., .5, 1., 1.]))
print(solve(job)["motion"]["samples"][-1]["pad_brakes"]["left"])
~~~

Group distinct unilateral pads on one horizontal stage. Each command in
[0,1] scales mu linearly between motion times. The friction on each child
contact is −command × mu × normal load × local slip / max(slip speed,
transition_m_s). This allows creep near rest. Use separate groups for
independent commands. Omit sliding and lock on these pads. Each group
reports the net friction force and moment about the translating stage
centre_m in bench axes, including yaw_Nm about +z. Group loss sums the
pad friction already counted in stage heat. Match the endpoint command
on restart. In the synthetic pure yaw test four pads at 80 mm each carry
2.5 N. Full braking gives zero resultant and −0.16 N·m at 1 rad/s.

同一水平运动台上的单边垫可分组制动，各组独立。制动指令 command
与运动时刻一一对应，在 [0,1] 内线性插值，按比例缩放 mu。每垫以局部
二维滑速的反方向施力，大小为当前正压力乘缩放后的摩擦系数，滑速低于
transition_m_s 时再按速度比例衰减，允许低速蠕滑。所选垫不得重复，
也不能另设 sliding 或 lock。按组输出实验台坐标下的摩擦合力、绕随台
平移的 centre_m 的力矩及其 +z 分量 yaw_Nm。组耗散已随各垫计入热账。
续算时首个指令须与前段末值相同。合成纯偏航对照中，四垫半径均为
80 mm，各承载 2.5 N，角速度 1 rad/s 时满制动合力为零、力矩 −0.16 N·m。

### Fractional controller delay / 非整周期控制延迟

Use `motion["controller"] = dict(period_s=.0002, delay_steps=1, extra_delay_s=.000075)`
for a 200 µs clock and 275 µs total delay. The optional remainder is
nonnegative and strictly below one period. A separate solver breakpoint
delivers the queued request. Until then the previous request is held
(initially zero). The synthetic carriage in test_stage_servo releases
its 3 N brake at 275 µs under a 6 N step, including after JSON restart
at 250 µs. Keep both commands_N and held_N in fractional restarts.

上述控制器周期 200 微秒，总延迟 275 微秒。可选余量非负且小于周期。
积分在指令到达时分步，此前保持上一指令，初始为零。合成滑台在
275 微秒收到 6 N 阶跃，突破 3 N 静锁，250 微秒 JSON 续算相同。
非整周期续算保留待发队列 commands_N 和当前保持值 held_N。

### Commanded lock lines / 指令控制多垫静锁

Replace mu and transition_m_s in a pad_brakes group by
`lock=dict(static_mu=.4, kinetic_mu=.1)` to hold along the stage
axis. The same optional direction and cross_sliding as a single
pad lock apply to every member. Command scales all friction coefficients
including transverse drag. Collinear contacts share reaction by available
capacity, with independent lock lines required after grouping. Inspect
pads per member for sticking and pad_brakes for the resultant and heat.
Only the selected direction sticks. Cross slip remains regularized.
Controller delay affects servo requests only. Pad commands remain
linearly interpolated in physical time.

在 pad_brakes 组内以上述 lock 代替 mu 和 transition_m_s，沿运动轴
静锁。各垫共用与单垫相同的可选方向和横向滑动律。指令同步缩放
全部摩擦系数。共线垫按剩余容量分配静反力，合组后约束行须独立。
在 pads 逐垫查锁止，pad_brakes 查看合力及热量。仅指定方向静锁，
横向仍可蠕滑。控制器延迟只作用于伺服请求，垫指令仍按物理时间线性插值。

Synthetic test_pad_brakes holds 2 N with four pads under 10 N total
normal load. Ramping command from 1 to .25 in 10 µs releases all
at 20/3 µs. With full command, a delayed 6 N step at 12 µs instead
gives 1 N kinetic resistance. No measured friction data.

合成四垫总正压力 10 N，可静持 2 N。10 微秒内指令由 1 线性降至 .25，
在 20/3 微秒同时释放。满指令下，12 微秒到达的 6 N 阶跃使其转为
1 N 动摩擦阻力。无实测摩擦数据。

### Moving brake tracks / 制动热足迹

```sh
python -m benchmarks.stage_track | os-physics - --fields motion/samples/2/brake_tracks/plate,motion/imbalance_J
```

After installation run from the checkout. In motion.thermal.brake_tracks
name a solid for each independent brake or pair. Use legacy for brake,
or the exact keys in brakes. axes maps each signed slip speed to a local
unit xy direction, orthogonal for pairs. Integrate their sum from centre_m
on the z=0 face. Stick holds the centre. The centre must stay on the
rectangle. Integrate a Gaussian with widths sigma_m over each cell.
covered gives the retained mass before normalizing to one. This assumes
redistribution of all assigned heat at edges.

Specify positive size_m and integer shape in local xyz order. Each equal
volume stores energy relative to initial_K with constant capacity_J_m3K.
conductivity_W_mK uses harmonic means across neighbours. Side faces are
insulated. to_stage_W_m2K at the back links cell centres to the bulk stage.
Use a constant or {K, values} law for conductivity and friction_factor.
The latter multiplies static and sliding capacities together at the
weighted front cell temperature, alongside optional wear. Specify positive
factors and span the temperature range including trial steps. fraction
directs that share of each named brake loss here. Across all zones and
tracks the sum cannot exceed one. The stage keeps the remainder. Check
stored_J + to_stage_J against absorbed_J separately for each track, then
thermal_imbalance_J and mechanical imbalance_J. Restart carries cell energies,
net transfer and footprint position.

The synthetic short stroke at 20 µs reaches 301.201 K at the weighted
spot and about 301.991 K peak. The initial factor 1.1667 falls to 1.1266.
This is a local rectangular conduction approximation with prescribed slip
coordinates. No pad pressure distribution, rotation of the grid, thermal
expansion or validation of the friction law. Check grid resolution and
max_step_s against diffusion time and footprint speed. Explicit integration
can be expensive on fine grids.

安装后在检出目录运行。motion.thermal.brake_tracks 按名给独立制动器或整对
制动盘的实体。单个 brake 名为 legacy。axes 按制动器名把有符号实际滑速
映射到局部 xy 单位方向，双轴正交。中心从 centre_m 在 z=0 面随滑速积分，
不得出界。按 sigma_m 的高斯分布逐格积分，covered 为归一前覆盖率，
边缘重分配全部指定份额。size_m 和 shape 按局部 xyz 给尺寸和格数。
恒定体积热容，以初温为储热基准，相邻格用调和热导率，侧面绝热，背面
格心按 to_stage_W_m2K 接台体。热导率与摩擦倍率可按温度给表，需覆盖
试探步。以表层格加权温度更新正倍率，同步乘静动限值，可叠加磨损。
fraction 为每个制动器回热份额，与集中热区合计不超过一，其余归台体。
各实体储热加传给台体的热量应等于分得热，另核总热账和机械账。重启含
格点储热、净传热与足迹位置。合成短行程末足迹均温 301.201 K，峰温
301.991 K，摩擦倍率从 1.1667 降至 1.1266。仅矩形局部近似，无压力分布、
旋转网格或热膨胀，物性未标定。按扩散时间和移动速度核对网格及步长。

### Let pressure move the heat footprint / 用弹性压力更新热足迹

```sh
python - <<'PY' | os-physics - --fields motion/samples/2/brake_tracks/plate/elastic,motion/samples/2/brake_tracks/plate/contact_K
import json
from os_physics import examples
job = examples.load("stage_track")
plate = job["motion"]["thermal"]["brake_tracks"]["plate"]
plate["elastic"] = dict(E_Pa=2e11, nu=.25, alpha_per_K=1e-4,
                        normal_N=.002, shoe_N_m=1e6)
print(json.dumps(job))
PY
```

Optional elastic adds one trilinear brick per thermal cell with constant
temperature, isotropic expansion from initial_K, full Gauss integration
and a fixed rear face. At each motion evaluation a flat shoe moves in
+z to carry normal_N. Divide its total axial stiffness shoe_N_m among
front cells by normalized Gaussian coverage. Each spring pushes only
in compression against the cell mean displacement. Weight both slip heat
and contact temperature by the resulting forces. covered still describes
the Gaussian. Check free_warp_m (thermal alone), loaded_z_m (thermal and
pressure), approach_m, pressure_Pa and residual_N in local axes. At 20 µs
the synthetic example gives 301.307 K and peak pressure 56.90 MPa.
Check mesh refinement and small strain independently.

The normal load is an independent input. Set consistent brake limits.
Feedback to stage motion occurs through temperature and friction. Normal
work, inertia of the track, tangential deformation and any reaction moment
at the shoe holder are outside the stage balance. Use small tracks since
the condensed maps need front cell count times total cell count storage.

可选 elastic 将每个热格建成等温三线性六面体，完整高斯积分，以初温为
膨胀基准，背面固定。每次计算运动时，平制动靴沿 +z 进给使法向合力达到
normal_N。总刚度 shoe_N_m 按归一高斯覆盖分给正面格，各弹簧按格面
平均位移只受压。滑功和接触温度改用正压力权重，covered 仍为原高斯
覆盖。按局部系核对无载热翘曲、带压位移、进给量、压力与合力差。合成
算例在 20 微秒时接触温度 301.307 K，峰压 56.90 MPa，另核网格和小应变。

法向载荷独立指定，调用方核对制动力上限。通过温度和摩擦反馈台体，
法向功、轨道惯性、切向变形及靴座反力矩未计入台体平衡。凝聚矩阵
存储量随前表面格数乘总格数增长，适用小网格。

### Couple the shoe to the moving stage / 浮靴与台体耦合

```sh
os-physics --example stage_track > track.json
python - <<'PY'
import json
job = json.load(open("track.json"))
plate = job["motion"]["thermal"]["brake_tracks"]["plate"]
plate["elastic"] = dict(E_Pa=2e11, nu=.25, alpha_per_K=1e-4,
                        normal_N=.002, shoe_N_m=1e6, approach_m=5.02e-7)
json.dump(job, open("press.json","w"))
PY
os-physics press.json --fields motion/samples/2/brake_tracks/plate/elastic,motion/imbalance_J
```

Optional signed approach_m is the initial interference at zero pose. +z pushes
into the parent track. For each cell add child minus parent z motion at the
current arm to this approach, solve the unilateral springs with Q1 compliance
and thermal warp, then apply the transpose of that motion map to the negative
cell loads. generalized_N_Nm contains world forces and moments about each
stage centre, in stage order. normal_N in the input now calibrates the brake
ratings. Both ratings scale by actual/reference load and friction_factor.
Use horizontal travel and brake directions without a second pad normal link.
A single line assumes no transverse footprint travel and completes local axes by
a positive quarter turn. At separation the thermal probe uses Gaussian weights.

work_W and work_J measure power and work **on the stages** at perturbation
velocities. normal_work_J sums the ports, counted once in imbalance_J.
The shoe and clamped track are outside this mechanical balance. Their
instantaneous elastic_J includes springs and pressure compliance only.
Migration and free thermal warp can change that storage independently of
port work. No normal dissipation or normal heat is assumed. Refine the
footprint and time step to resolve opening and lever changes.

可选 approach_m 为零位姿时有符号压入量，+z 指向母台轨道。每格按当前
力臂叠加子台相对母台的 z 位移，用单向弹簧、Q1 柔度和热翘曲求压力，
按同一映射转置回传反力。generalized_N_Nm 依次列世界系各台力及绕质心
力矩。输入 normal_N 改为额定参考，静动摩擦限值均乘实际载荷比和
friction_factor。限水平运动及水平制动方向，不能叠加垫块法向关联。
单轴假设横向足迹不动，正转九十度补全平面轴。脱离时按高斯权读温。

work_W 和 work_J 按台体扰动速度计入台体，合计 normal_work_J 在
imbalance_J 中计一次。浮靴和固支轨道在此机械账之外，elastic_J 只计
当下弹簧和压力柔度储能，足迹迁移与热翘曲也会改变储能。无法向耗散与
产热。需细化网格和时间步检查开离及力臂变化。

### Modes at a moving contact / 运动接触状态的频响

Run from the checkout after installation. This synthetic motion has one
horizontal brake, a warming track and a vertical interference.

安装后在仓库根目录运行。此合成例有水平制动、升温轨道和竖向压入。

```sh
python - <<'PY'
import json
from benchmarks.stage_track import case

j = case()
j["motion"]["spectrum"] = dict(drives=[dict(frequency_Hz=100, base_m_s2=[1.,0.,0.])])
p = j["motion"]["thermal"]["brake_tracks"]["plate"]
p["elastic"] = dict(E_Pa=2e11, nu=.25, alpha_per_K=1e-4, normal_N=.002,
                    shoe_N_m=1e6, approach_m=5.1e-7, tangential_N_m=[1e5,2e5])
with open("port.json","x") as f:
    json.dump(j,f)
PY
os-physics port.json --fields motion/samples/2/spectrum/frequency_Hz,motion/samples/2/tangential_work_J
```

Optional tangential_N_m gives two local flexure rates in parallel with
the brake. The flexures oppose perturbations about commanded travel.
Distribute each rate by the Gaussian weight and release cells at zero
pressure. Condense an independent shear backing in series, with the same
material and clamped Q1 mesh as the normal track. Include xy coupling
and finite lever arms. This idealization omits normal/shear coupling and
shear thermal expansion. It models a separate elastic restraint without a
Coulomb cap. Inspect local tangential_N, world tangential_generalized_N_Nm
and backing plus flexure energy tangential_J. Signed tangential_work_J
enters the carriage balance once and does not generate heat. Footprint
changes and release can change storage independently of this work.

Set motion.spectrum to {} for modes only. Each sample uses its actual
overlap, normals in contact, compression dashpots, active walls, backing
stiffness, payloads and beams. Sticking rows constrain the perturbation.
Freeze geometry, control effort, sliding drag and thermal state. These
are local passive responses. They do not predict switching or closed-loop
stability. A zero closing speed selects the inactive compression dashpot.
Inspect unresolved indices for free or poorly resolved modes. modes gives
mass-normalized shape vectors by mode and stage. damping_per_s is the full
modal damping matrix.

Each drive takes a positive frequency_Hz, optional real_N_Nm and imag_N_Nm
arrays of six entries per stage in world axes (force, moment about the
bare centre), and optional common real base_m_s2. Use the real part with
exp(iωt). Responses give relative perturbations, including probe motion,
and cycle-mean input and damping powers. Changes to spectrum do not affect
the restart state. The final example sample gives 503.844 Hz first mode
and −43.809 nJ tangential work. See tests/test_stage_spectrum.py for mass,
bending and two-inertia torsion references.

可选 tangential_N_m 为与制动并联的两向局部弹簧，抵抗相对指令行程的
扰动。按高斯权分配，零压格释放。与独立剪切背衬串联凝聚，背衬使用同材、
同固支 Q1 网格，保留横向两轴耦合和力臂。忽略法剪交叉柔度及剪切热胀。
这组独立弹性约束无库仑上限。查局部 tangential_N、世界系广义反力
tangential_generalized_N_Nm 和背衬加弹簧储能 tangential_J。
tangential_work_J 计入台体一次，不产热。足迹变化和释放也会改变储能。

motion.spectrum 传空对象可只算模态。逐采样使用当前交叠、闭合支承、
压缩阻尼、已接触挡墙、背衬刚度、附加质量及梁。粘着行约束扰动。
冻结几何、控制力、滑动阻力与温度，局部被动响应不预测换支及闭环稳定。
零闭合速度取压缩阻尼未激活侧。unresolved 列自由或未分辨模态索引。
modes 依模态和台体列质量归一振型，damping_per_s 为完整模态阻尼矩阵。

驱动给正频率 frequency_Hz，可选 real_N_Nm 与 imag_N_Nm 每台六项
（世界系力与绕裸台质心力矩），另可给公共实基座加速度 base_m_s2。
取 exp(iωt) 实部，输出相对扰动、测点运动和周期平均输入及阻尼功率。
修改 spectrum 不影响重启状态。末样点一阶 503.844 Hz，切向功 −43.809 nJ。
独立质量块、梁弯曲和双惯量扭转参照见 tests/test_stage_spectrum.py。

### Shared hot track and base rotation / 热轨共用柔度与转动基座

To couple the flexures and shoe on one clamped substrate, add
`coupled_mu` to elastic. For example, modify the previous Python job
before writing it.

```python
p["elastic"]["coupled_mu"] = .1
j["motion"]["spectrum"]["drives"][0].update(
    angular_rad_s2=[0.,0.,1.],pivot_m=[-.1,0.,0.])
```

The reciprocal Q1 compliance now has normal, shear and cross blocks.
The moving pressure weights, cell temperature and all three free surface
displacements enter a relaxed force iteration. Each cell limits the local
flexure force norm to coupled_mu times its compressive load. Inspect
capped, loaded_xy_m, residual_N (maximum component) and backing_J
(substrate strain energy from the applied forces only). This is a
memoryless capped spring acting on carriage error. Its signed work
remains a port exchange. There is no plastic slip state or extra heat.
Keep separate brake friction only for a distinct mechanism. For local
spectra freeze the force vector of each capped spring. The uncapped
cells retain the coupled elastic tangent.

Each harmonic drive accepts a real world angular acceleration about
pivot_m (origin by default), in addition to translation there. At each
travel position the imposed acceleration includes the angular cross
product with the current lever arm. Read absolute_real_m_s2_rad_s2
and its imaginary counterpart for six components per carriage and
absolute_real_m_s2, absolute_imag_m_s2 on probes. Small rotations only.
See test_stage_coupled for a 10 K series preload and an offset rotating
base transfer check.

在 elastic 加 coupled_mu 后，法剪共用同一固支 Q1 网格，计入交叉柔度
和三向热胀。逐格按法向压力限幅，检查 capped、切向位移、最大分量残差和
载荷单独引起的背衬应变能。限幅弹簧仅按台体误差即时计算，功仍单列，
无塑性滑移记忆，不额外产热。制动摩擦仅用于另一独立机构。频谱冻结
已限幅的剪力向量。基座可绕世界系 pivot_m 施加实角加速度，按当前行程
计入力臂。查看各台体绝对六轴加速度和探头绝对加速度复幅，限小转角。

### Retain plastic shear on the hot track / 热轨塑性滑移历史

With coupled_mu positive and equal positive x,y flexure rates you can add
a rate-dependent material memory to the error springs. To reproduce a
synthetic example with the installed package and tests on PYTHONPATH,
run from a directory with the checkout benchmarks available.

```python
import json
from test_stage_plastic import plastic_case
j = plastic_case()
p = j["motion"]["thermal"]["brake_tracks"]["plate"]["elastic"]
p["plastic"] = dict(yield_fraction=.5,viscosity_Ns_m=2.)
with open("plastic.json","x") as f:
    json.dump(j,f)
```

```sh
os-physics plastic.json --fields motion/samples/2/track_plastic_J,motion/samples/2/brake_tracks/plate/elastic/plastic_m
```

The synthetic 20 µs sample gives 352.461 nJ and x offsets 1.25630 and
1.23381 µm. Each material cell carries its own vector offset p. Subtract
it from relative spring displacement before solving for the coupled
backing. For capped shear magnitude F, limit L = coupled_mu times local
normal force and Gaussian fraction w, use the following slip speed along
the force on the backing.

    max(0, F - yield_fraction * L) / (viscosity_Ns_m * w)

Use 0 ≤ yield_fraction < 1 and positive viscosity. At zero weight or
on opening the offset freezes until reentry. The active cell receives
F times slip speed as heat. Read plastic_m_s, cell_loss_W and cell_loss_J
locally. The latter sum to plastic_J. Their contribution to absorbed_J
and stored heat is separate from the brake fraction. Signed port work
already includes the force on the stage, so plastic heat does not enter
the carriage balance again. flexure_J integrates the capped force law
at fixed pressure and footprint. Changes in those parameters can also
change storage. The local harmonic spectrum freezes plastic offsets.
Check max_step_s against viscosity divided by spring rate and inspect
restart sensitivity. This finite-rate model needs independently supplied
material data. It does not give rate-independent sliding.

在耦合模型上指定正且相等的双向弹簧刚度、正摩擦上限系数，可添加黏塑性
历史。屈服比例取 [0,1)，黏度为正。逐材料格扣除残余滑移后联算法剪，
剪力超过屈服力的部分除以按足迹分配的黏度给滑移速率。脱离后保留偏移，
重入继续。剪力乘滑移速率直接加热对应表面格，已包含在端口功中，不重复
计台体机械损失。合成例 20 µs 累积热 352.461 nJ，两格滑移约 1.25630 和
1.23381 µm。频谱冻结滑移状态，按黏度与弹簧刚度之比复核时间步。材料参数
需独立给定，不能当作速率无关的滑动解。

### Local thermal and control disturbances / 热控局部扰动

Set `motion.perturbation` independently of the frozen mechanical
`spectrum`. This example uses a synthetic fixture from tests on PYTHONPATH
and the installed package.

```python
from test_stage_perturbation import heated
from os_physics import solve
job = heated()
job["motion"]["perturbation"] = dict(difference_scale=1., drives=[
    dict(frequency_Hz=100., stage_W=1., times_s=[0., .001]),
    dict(frequency_Hz=100., base_m_s2=[1.,0.,0.])])
sample = solve(job)["motion"]["samples"][0]
print(sample["perturbation"]["drives"][0])
```

For each requested motion sample the solver linearizes the actual time
derivatives, keeping reference travel, speed and brake mode local to that
sample. Continuous servos, encoder drift, motor and winding losses, track
temperatures, footprint travel, normal coupling and plastic anchors can
therefore respond simultaneously. The disturbance enters before the brake
reaction solve. Each drive accepts real `load_N_Nm` (one row of six per
carriage at its centre), `base_m_s2`, `angular_rad_s2` about `pivot_m`
(default origin) and `stage_W` (needs explicit storage such as a bath).
Supply positive frequency_Hz for exp(+iωt) real and imaginary parts, increasing
nonnegative times_s for a constant step from zero perturbation, or both.
Step times start at the sample, independently of the nominal motion schedule.
Fields are increments. Pose and velocity are relative to the base. Absolute
accelerations include support motion once. The example's 1 W drive gives
−199.203 + 237.367i nm in x and a 0.632121 K step rise after 1 ms.

A centred difference Jacobian uses 1e−10 m or rad, 1e−7 m/s or rad/s,
2^−16 K on thermal coordinates and 1e−6 of fade energies. Vary positive
difference_scale, inspect slope_mismatch (relative one-sided disagreement
per restart coordinate, zeros for skipped ledgers), and repeat on a refined
nominal trajectory. A kink, active-set change or roundoff may invalidate
the tangent. Dense complex solves and augmented matrix exponentials scale
cubically with restart width. Use small tracks. This local transfer around
a possibly drifting state gives no equilibrium or stability guarantee.
Sampled and delayed controllers require the clock option below. Use full motion for saturation, switching and finite disturbances.

每个运动样点固定当时名义行程、速度和制动模式，对实际瞬态方程作中心差分。
连续伺服、编码器偏置、电机及绕组发热、轨温、足印、法向耦合和塑性锚点
同时响应。可独立保留原冻结频谱。扰动在制动反力求解之前进入，各台质心六分量
力与力矩、基座线加速度与绕指定支点角加速度、台体功率可叠加，功率需显式
储热节点。正频率返回实虚部，递增非负时刻给出从该样点开始的零初值阶跃。
输出为增量，相对位姿与绝对加速度分列。合成示例 1 W 在 100 Hz 引起
x 向 −199.203 + 237.367i nm，阶跃 1 ms 温升 0.632121 K。
检查差分尺度、单边斜率差及名义轨迹加密。折点切换和舍入可能导致导数无效。
稠密运算适用小网格，局部响应不能证明静平衡或稳定性。采样延时控制须选下述离散处理。饱和、开闭和有限扰动仍需完整瞬态复核。

### Controller clock / 采样时钟

```python
from test_stage_perturbation import heated
from os_physics import solve
job = heated()
motion = job["motion"]
motion["controller"] = dict(period_s=1e-4, delay_steps=1, extra_delay_s=3e-5)
motion["perturbation"]["sampled_at_tick"] = True
print(solve(job)["motion"]["samples"][0]["perturbation"]["drives"][0])
```

With sampled_at_tick, use each local operating state as a new clock origin.
The local perturbation is sampled at time zero even when the nominal sample
falls between ticks. An augmented period map propagates the plant, pending
commands, held actuator request and external drive phase. The plant evolves
under the previous hold until delivery. Harmonic output is the phasor
sampled immediately after the tick, including delivery when lag is zero.
It is not a continuous sinusoid between ticks. Acceleration uses the
instantaneous derivative. Frequencies aliasing to DC are rejected. Step
output starts with zero perturbations including queue and hold. At exact
arrival it includes the new request. held_N (or held_real_N and held_imag_N)
uses servo_order and precedes saturation. Large delays increase dense matrix
width. A particular harmonic response may exist even on an unstable branch.

启用 sampled_at_tick 时，每个名义轨迹样点单独作为扰动时钟原点，即使实际
时钟在两次采样之间。周期映射同时推进台体、延迟队列、保持请求及外驱相位。
分数周期延迟内仍用旧保持值。谐响应给采样刚结束时的复幅值，零延迟时已交付
新请求，不能推断采样之间是连续正弦波。加速度由瞬时导数求得。拒绝混叠为
直流的频率。阶跃从全零扰动开始，含队列和保持值，交付时刻用新值。
保持力按 servo_order 排列，取饱和前的请求。长延迟增加稠密矩阵规模。
即使存在谐特解，也不能由此断言稳定。

### Closed-loop poles and initial offsets / 闭环极点与初始偏差

Use `motion.perturbation = {"poles": true}` in JSON, adding
`"sampled_at_tick": true` with a sampled controller. Drives are optional.
For continuous dynamics inspect `poles.real_per_s`, `imag_per_s` and
`max_real_per_s`. A positive real part implies growth on the local branch.
For sampled control inspect `real`, `imag` and `spectral_radius` of the
one-period map, including command history and held force. A multiplier
outside the unit circle implies growth. The imposed drive oscillator and
passive ledger entries are excluded. Locked directions, energy coordinates
used for thermal or fade feedback, and inactive anchors can contribute
neutral modes. A redundant hold may add a zero multiplier. Near zero growth
or unit radius, inspect the physical mode, refine difference_scale and check
the trajectory. These are local linear results. Branch changes, changing
operating conditions and nonnormal transient growth require separate checks.

On a drive with times_s, `initial` accepts per-carriage pose_m_rad and
velocity_m_rad_s perturbations compatible with sticking constraints.
The perturbation queue starts empty. A clocked harmonic drive can include
increasing `phase_s` offsets in [0, period_s) for `within_tick` samples
referenced to the phase at the start of the period. Include the delivery
offset for right-limit acceleration.

```python
from test_stage_perturbation import release
from os_physics import solve
for period, lag in [(4e-4, 1.5e-4), (5e-5, 1.5e-5)]:
    rows = solve(release(period, lag))["motion"]["samples"]
    local = rows[0]["perturbation"]
    print(local["poles"]["spectral_radius"], rows[-1]["pose_m_rad"][0][0],
          local["drives"][0]["step"][-1]["pose_m_rad"][0][0])
```

This synthetic check applies the same 1 nm initial offset in two independent
runs of the equations, the full nominal time integration and the local
homogeneous response about the initial sample. Compare their changes from
the unperturbed zero x trajectory. Do not add these two offsets. Over twelve
ticks the first case reaches −18.885 nm (radius 1.413511). The second reaches
0.28455 nm in x with other undamped modes at unit radius. The tests also
compare exact oscillator maps with fractional delay and a two-sample queue.

仅查极点可用 poles，不必指定扰动驱动。连续系统局部极点实部为正表示增长。
采样系统检查含队列与保持的周期乘子，模大于一表示增长。排除外驱振荡器及
被动分账，保留锁定方向、参与反馈的热量或衰减变量、未激活锚点等中性坐标。
多余保持坐标可能引入零乘子。临界附近需检查实际模态、加密差分并复核时域。
局部极点不能排除分支切换、运行状态改变和非正规系统瞬态放大。

阶跃驱动可加兼容静锁的初始位姿与速度偏差，扰动队列初始为空。采样谐响应
可用 phase_s 在一个周期内递增采样，相位相对周期起点，交付时刻取右极限。
合成例将同一 1 nm 初偏分别送入完整瞬态与局部齐次响应，两者均与零偏基线
比较，不可叠加。12 周期后首例 −18.885 nm，谱半径 1.413511；次例 x 向
0.28455 nm，其余无阻尼模态仍在单位圆上。另有含分数延迟和两拍队列的
解析振子周期矩阵对照。

### Follow a direction along a hot motion / 沿热轨推进初值扰动

```python
from os_physics import examples, solve
job = examples.load("stage_motion")
n = len(job["stages"])
job["motion"]["variation"] = dict(pose_m_rad=[[1e-8,0,0,0,0,0]]+[[0]*6]*(n-1))
out = solve(job)["motion"]
print(out["samples"][-1]["variation"]["pose_m_rad"], out["variation"])
```

For a scalar parameter ε, specify the initial derivative of pose, velocity
(`velocity_m_rad_s`) or stage temperature (`temperature_K`, explicit node only)
with respect to ε. Missing components are zero. A thermal seed adds initial
energy while holding reference temperature and material tables fixed. Use
`initial` separately for nominal coordinates. Each sample reports derivatives
in the same SI units per ε. Add ε times the change once to the nominal
output for a local forecast.

The variational ODE follows dense output of the nonlinear trajectory.
Its right-hand side uses centered directional differences of rates
at ±`difference_scale` (default 0.001) times the evolving direction.
Sample, queue shift and delivery use the physical clock. Derivatives of
held requests and queued requests are listed in servo_order. Tick and
phase describe the nominal clock. Pass the entire restart and set
`variation={}` to continue. Do not resupply the initial direction.

For isolated transverse unilateral pad and wall crossings the solver
splits the tangent path, records the root shift in seconds per ε, and
adds the pre- minus post-contact rate times that shift, including heat.
With independent scalar brakes the same correction covers breakaway,
capture and reversal. Seed velocities must preserve held constraints.
The incoming slip or remaining static force margin is differentiated
along the orbit with a backward three-point stencil. Two stencil sizes
must agree within 1% of the finer slope. The directional difference
includes held request changes. Capture removes residual velocity error
in the mass metric. Each sample gives cumulative brake_loss_J per ε by
name (legacy for one unnamed brake). Fixed-time controller jumps retain
their nominal time.

For deflected_overlap including pad locks, use the actual carriage motion
for all four rail corners. Each trial extends the current overlap law
to the switching instant. The crossing record identifies lo/hi and
inner/outer corners, with time shift in seconds per ε. Require resolved
transverse roots away from knots. The two axes of a disk use one
static margin and radial capture guard. The sliding unit direction is
linearized about the nominal velocity. With independent kinetic components,
the larger reaction releases first. A sliding lock leaving or returning
at an outer edge or normal gap shares that root's time shift (opening
or seating). A moving held constraint includes the change of lever arm.
Unrelated coincident roots, tied releases, capture at seating, changes of
rank or contact order and grazing are unsupported. Detected ambiguous switches
raise an error. As with ordinary integration, multiple
crossings inside a step may escape detection. Refine max_step_s and
difference_scale independently. Compare finite trajectories near grazing,
saturation, yielding or thermal law corners where a derivative can be
ambiguous. Finite-time amplification alone cannot establish stability.

给定标量 ε，指定初始位姿、速度或显式台体热节点温度对 ε 的导数，
未指定分量为零。温度扰动只改变初始储热，参考温度与物性表固定。
名义初值仍由 initial 指定。读数为每单位 ε 的变化，线性预测时只叠加一次。
沿完整非线性解的稠密插值积分变分方程，速率中心差分乘数默认 0.001。
采样、排队和交付沿用实际时钟，输出按 servo_order 排列的保持值和队列
导数，tick 和 phase_s 为名义时钟。用完整 restart 以及空 variation 对象续算。

对孤立横穿的单向垫和侧壁根，按事件前后速率差乘根时移修正状态和耗热。
独立标量制动也可静锁、释放、捕获和反向。速度初扰须满足静锁，沿来向
轨迹以两种步长三点后差分求滑速或静摩擦余量斜率，差值须在细步斜率的
1% 内。方向差分含保持指令，捕获后按质量度量消除残余速度误差。
按制动名列出累计耗散导数 brake_loss_J，单制动默认 legacy。控制器
定时跳变仍在原时刻发生。垫锁也可启用 deflected_overlap，跟踪实际
交叠四个内外拐点，沿当前分支外推至切换时刻。仅限远离结点的孤立
横穿根，制动盘两轴共用静态余量与径向捕获事件，沿名义滑速线性化方向。
独立动摩擦分量先释放反力较大的轴。滑动锁离开或重入与外缘或法向间隙
共用一次时移，静锁考虑力臂变化。无关多根、等载释放、落座同时捕获、
约束变秩、事件顺序变化和擦边不适用，识别到歧义会
报错。单步多次过零可能漏检。分别细化时间步与差分乘数，
擦边、饱和、屈服及物性拐点附近用完整有限扰动复核。有限时长放大不能
直接判定稳定性。合成例见 tests/test_stage_variation.py，其中热台初偏
10 nm 在 0.73 ms 时对应 3.7543 nm 变化，与 ±0.1 nm 完整轨迹差分核对。
另用单质量解析解核对阻尼入壁、出壁和 20 周期延迟控制。

Run `python -m unittest test_stage_switch test_stage_joint` with tests on PYTHONPATH
and benchmarks linked in the working directory. Synthetic checks include
10 nm initial offset delaying release by 10 µs, full ±0.1 nm differences
for three switch types and a four-cycle two-inertia beam under 0.1 N m
tip torque against an independent matrix exponential. For the moving rail
the final velocity change is 0.752694 µm/s vs 0.752705 from scalar RK45.
The full six-axis finite difference gives 0.725930 at 5 µs maximum step.
[Issue #2754](https://github.com/JunLin615/os-physics/issues/2754)
retains this failed check.

安装后将 tests 加入 PYTHONPATH，工作目录链接 benchmarks，执行上条命令。
合成例初偏 10 nm 令释放晚 10 µs，三类切换核对完整 ±0.1 nm 微扰。
双惯量梁端受 0.1 N m 力偶，连续四周期与独立矩阵指数对照。实际交叠
末速度变化 0.752694 µm/s，独立标量积分 0.752705，六轴完整差分在
5 µs 步上限下仅 0.725930，保留 #2754 失败。

### Repeat a forced stroke / 周期行程复算

With tests on PYTHONPATH and a regular installation / 非编辑安装并将 tests 加入 PYTHONPATH：

```python
from test_stage_servo import carriage
from os_physics.stage_cycles import stream
job = carriage()
job["motion"]["times_s"] = [0., .0005, .001]
job["travel_m"][1] = [1e-7]
for row in stream(job, limits={"pose_m_rad/0/0": 1e-13, "velocity_m_rad_s/0/0": 1e-9},
                  event_tolerance_s=1e-7, max_cycles=12, confirmations=2):
    print(row["cycle"], row["comparison"], row["confirmed"])
saved = row["result"]["motion"]["restart"]
```

Close the travel, velocity and brake commands. Sampled drives require
whole ticks per cycle and queue_tolerance_N for the boundary queue and
held requests. Each comparison takes the largest absolute change over
all corresponding knots and components of each numeric sample path in
its original units. Check event order and times as well. Use separate
paths for metres and radians. Include all fields that matter, such as
temperature_K and brake_tracks/plate/temperature_K. Cumulative meters
generally drift. Confirmed means successive comparisons passed at these
observations, without guaranteeing unsampled peaks or stability. Inspect
confirmed even on budget exhaustion. Continue with restart=saved and the
same cycle job. Physical state continues, confirmation count starts fresh.
The synthetic example confirms on cycle 8. Phase readings 390.482 and
359.518 nm agree with the exact affine oscillator period map.

行程、速度和制动指令首尾需一致。采样控制要求周期为整拍数，并给
queue_tolerance_N 检查周期末的队列和保持请求。逐路径比较同相位各点
各分量的最大绝对差，同时核对事件顺序与时移。按原单位设限，位移和转角
分开选，按需加入台温及热轨温度。累计分账通常不重复。连续通过仅适用于
选定观测，不能保证未采样峰值或稳定性。预算耗尽仍须检查 confirmed。
同一工况另传 restart=saved 延续物理状态，连续达标计数重新开始。
合成例第八周期确认，两相读数 390.482、359.518 nm 与解析振子周期映射一致。


The paired thermal example gives a release delay of 17.778 µs per
10 nm initial offset. The locked pad runs off at 195.829 µs and returns
at 797.413 µs in the separate rail test. Compare full trajectories
before using a local forecast. In particular, oblique perturbations
can miss the tiny disk capture circle, see
[issue #2766](https://github.com/JunLin615/os-physics/issues/2766).

合成热释放例初偏 10 nm 对应延迟 17.778 µs。另一带锁导轨例在
195.829 µs 离轨、797.413 µs 再入轨。必须核对完整轨迹的切换顺序，
特别是斜向扰动可错过盘的微小捕获圈，保留 #2766 差异。

### Forced variation through cycles / 跨周期受迫变分

For a single stage, replace the initial direction above with

```python
job["motion"]["variation"] = dict(harmonics=[
    dict(frequency_Hz=770., cos_N_Nm=[[.2,0,0,0,0,0]], sin_N_Nm=[[.3,0,0,0,0,0]])])
```

Supply one row per stage in model order. Each row contains force in N
and moment in N m about its centre, in the frame axes per unit ε.
Terms add as C cos(2πft) + S sin(2πft) at absolute motion time in seconds.
A zero frequency adds a constant cosine load. Combine with initial seeds
or start the derivative at zero. The nominal orbit retains its own
wrench_N_Nm. The directional load enters reactions and static release
guards as well as acceleration. The tangent integrator limits its step
to an eighth of the shortest forcing period or max_step_s, whichever
is smaller. Preserve the restart and pass variation={} on continuation.
In stage_cycles use a limit such as variation/pose_m_rad to track the
response. A noninteger number of forcing periods per cycle will shift
the forcing phase. This computes a finite history, without assuming a
steady periodic response.

按台体顺序给出参考系三向力和绕各台心的三向力矩导数，单位 N 与 N m。
各项按运动绝对秒时钟叠加，频率为零时取恒定余弦项。可同时给初始方向。
名义载荷仍用 wrench_N_Nm，变分载荷参与加速度、约束反力及静锁释放。
变分步长不超过最短激励周期的八分之一。续算保留断点，传空 variation。
跨周期比较可选 variation/pose_m_rad。激励相位不随周期重置，未假设
周期稳态。运行 `python -m unittest test_stage_harmonics`，合成 770 Hz
激励连续四周期对照解析解。恒力方向 0.1 N 令配对制动提前 11.111 µs，
另与完整 ±0.001 N 轨迹核对。

### Coupled support work and restart / 支承功与联合断点

Install this checkout. In an empty directory with the checkout's tests
directory on PYTHONPATH, run the synthetic two-inertia example.

```sh
python -c 'import json; from test_stage_reaction import job; print(json.dumps(job(2)))' > job.json
python -m os_physics.stage_reaction job.json --budget 1 > first.json
python -m os_physics.stage_reaction job.json --previous first.json > last.json
python -m unittest test_stage_exchange
```

Call `stage_reaction.coupled(**job, budget=1, checkpoint=previous["checkpoint"])`
while incomplete. Each page contains only its own accepted intervals and
two solid steps per interval. The checkpoint preserves both thermal states,
the servo queue, the last wrench guess and the clock. Keep the original
inputs and solver environment unchanged. The digest detects accidental
edits. Budget counts accepted exchanges, excluding root and event trials.

Supply `max_exchange_s` to bound the length of a held reaction independently
of the internal stage integrator. A change reported by either solid half-step
triggers bisection of the entire coupled interval from its saved entry.
`solid_bracket_s` is the last unchanged and first changed trial **end time**
in seconds under that bisection. These are numerical witnesses. Nonmonotone
or unsampled events can be missed. Swept contact's interval-only diagnostics
do not trigger bisection. Check refinement separately from `event_s`.
Supports switch at load boundaries. Their velocity reset contributes to the
held impulse, without an instantaneous collision solve.

Each interval's energy record is in joules. The stage solver already includes
the held wrench times elastic pose change (`pose_work_J`). Its work on
prescribed travel is separate. `base_work_J` is work on the solid, using
entry base speed for the mass projection and midpoint base speed for each
remaining impulse. `projection_base_work_J` is included in that number.
`interface_defect_J` sums the three signed works. A held wrench can match
impulse and still leave a work defect. Inspect it together with the two
individual residuals. Inertial mount energy change equals base plus nodal
work, relative switch and parameter work, less dissipation and shear
discretization, plus the reported mount residual. Solid thermal storage,
rejection and external input are reported separately. Stage heat remains in
the motion samples. There is no heat link between the two solvers.

非编辑安装后，在仓外按上例分段运行。每页只计已接受的新区间和每区间
两次实体子步。未完成时传回联合断点，保持输入和软件环境一致，延续两边
温场、伺服队列、上次反力和时钟。试算不占区间预算。max_exchange_s
独立限制反力保持间隔。任一实体半步报告开闭切换时，从入口联合二分重算。
solid_bracket_s 为未变与已变两次试算的末时刻，单位秒。不能保证连续解
的根在其中，步内往返和仅报告区间状态的扫面切换仍可漏过。换约束冲量
按段回送，未解瞬时碰撞。

energy 各项均为焦耳。台体按弹性位姿增量做功，名义行程功另列。实体基座
功含投影瞬间按入口速度计算的功，其余按各半步中点基座速度计。三者带符号
之和 interface_defect_J 须另核，即使冲量吻合仍可不为零。实体惯性系能量
变化应核对基座、节点、相对投影和参数功，扣耗散与剪切离散项。两边热账
各自延续，未建立台体与实体间热导。

### Coupled periodic response / 联立跨周期方向响应

Use the installed package and test path as above.

```sh
python -c 'from test_stage_cycle_response import example; import json; print(json.dumps(example()))' > variation.json
python -m os_physics.stage_cycle_response variation.json > response.json
```

`stage_cycle_response.solve` takes a fresh stage_reaction `job`, positive
integer `cycles`, scalar input paths with signed increments per unit ε
in `direction`, and numeric output paths in `fields` under stage (motion
sample), solid (last pulse step), or controller (queue restart). Close
travel, velocity and pad commands, span whole controller ticks and keep
the command time axis fixed. Change physical values only. Input paths
use slash-separated keys and zero-based indices. Initial conditions
apply once. Loads repeat each period. The three fully coupled solves at
zero and ±epsilon yield central and one-sided differences after each
command. Inspect event histories before interpreting differences.
`matched_event_history` compares detected event identities including
changed solid indices, without checking times or physical patch identity.

Optional positive `linear_step` requests a local numerical variation on
the nominal time grid. For each interval, differentiate the mismatch R
between held wrench and mean reaction. Solve (∂R/∂w) w′ = −∂R/∂ε by
six central wrench probes per sign (step 10⁻⁶ times max(1,|wᵢ|) in N
or N m). The source uses ±linear_step, including the transported changes
in prior states. Advance those states with w ± linear_step w′. Inspect
the unscaled Jacobian condition number and refine both increments.
By default a reported contact or rail event during these probes ends the implicit
series, leaving null entries. Check for unreported switches, saturation
and grazing separately. This is a finite horizon. Memory grows with the
trajectory and no periodic steady state or stability is inferred.

合成输入见上例。job 为新联立工况，cycles 为周期数，direction 以斜线
路径给各原量每单位 ε 的有符号增量。初值只改一次，载荷逐周期重复。
行程、速度、垫片指令闭合，周期跨整数个控制时钟，保持时轴和索引不变。
fields 从台体样本 stage、实体末步 solid 或队列 controller 选数值路径。
每指令末输出名义与 ±epsilon 两次完整扰动、中心及单侧差分。事件比较
只核检测到的次序和编号，时移、面片身份需另核。

给正 linear_step 后，在名义区间内用六分量反力失配雅可比求反力变分，
沿两侧扰动延续实体、热态及控制器队列。检查条件数和差分步长敏感性。
默认探测到切换后停止隐式序列，仍保留完整扰动。未处理漏检、擦边及饱和
的变分跳跃。历程占用随周期增长，不能据此保证稳定。合成双质量两周期
末 0.5 ms 处，位移对初速的隐式方向响应约 153.760769 µs，完整扰动
同精度一致，连续解析 exp(−2000t) sin(2000t)/2000 约 154.780 µs。

### Coupled heat, impulses and moving switches / 联立导热、瞬时冲量和移动切换

Use the same stage_reaction CLI or Python job. Reproduce from the
repository with the package installed and tests on PYTHONPATH.

~~~sh
python -c 'from test_stage_transfer import heated; import json; print(json.dumps(heated()))' > heated.json
python -m os_physics.stage_reaction heated.json > exchange.json
python -c 'from test_stage_transfer import crossing; import json; print(json.dumps(crossing()))' > crossing.json
python -m os_physics.stage_cycle_response crossing.json > shift.json
python -c 'from test_stage_transfer import returning; import json; print(json.dumps(returning()))' > returning.json
python -m os_physics.stage_return returning.json > return.json
~~~

An optional bridge with conductance_W_K and nonnegative unit-sum nodal
weights adds a seventh simultaneous residual. Held to_mount_W equals
conductance times the final stage temperature minus the weighted final
mount temperature, with the difference taken before multiplication.
The stage loses that power and the solid receives it in the same weights
through both half steps. Inspect residual_W against tolerance_W (default
1e−8 W). The solid input_J includes to_mount_J. Stage motion.power_W
specifies additional held power in W. Retain its key across restarts,
including at zero. Stage supplied_J integrates the net supply including
the bridge. This models one lumped port. Refine max_exchange_s for
transients. The synthetic two-capacity test checks the backward Euler
temperature difference ratio 1/(1+dt G (1/C1+1/C2)).

At each original load interval's **start**, optional loads entries
impulse_N_s (one xyz row per solid node) and impulse_Ns_Nms (xyz linear
then xyz angular at the carriage centre) apply once in the common frame,
including after checkpoint resumption. Free P1 velocities are eliminated
from the consistent mass matrix. The remaining six equations include the
carriage and attached payload inertia. Interval impulse gives the jump,
reaction, momentum defect and kinetic work at mean absolute velocities,
separately from subsequent finite-time energy. Supply an explicit initial
stage state for a first impulse. Excludes preloaded solids, simultaneous
capture of moving restraints and constrained brake velocities. These are
commanded impulses. Contact with a compliant stop still acts over time.

With track_events=true and linear_step, stage_cycle_response performs two
extra complete solves at ±linear_step. Their detected exchange boundaries
move both endpoints of each local residual evaluation, transporting state
and timing through the jump. The local Jacobian includes heat when enabled.
Read start_shift_s and end_shift_s per unit direction, and impulse for the
jump derivative. Compare against event_shift_s and the full responses at
±epsilon. A changed reported sequence, different partition or mismatched
accepted probe stops the implicit series. This is a discrete numerical
sensitivity. Timing comes from re-detection. Check both increments, branch
identity, bracket quantization, missed events and one-sided splits. A
scales map on selected output fields also gives the Euclidean norm of the
scaled direction and cycle_gain at the same phase when defined.

For a projected state transition use stage_return.solve(job=..., cycles=...,
scales=..., epsilon=...). Each scales key names an explicit scalar initial
stage pose or velocity, or solid relative displacement or velocity. Its value
gives the physical increment per unit coordinate. Select independent free
coordinates. Perturb each once by ±epsilon scaled units. Carry all other
states through the commanded cycles and sample the same coordinates at each
cycle end. The matrix maps initial perturbations to that end, with singular
gain and spectral radius suppressed on reported event mismatch. Inspect
directional_split and both one-sided matrices. The synthetic two-mass example
has first-cycle radius 0.60653 but maximum gain 1.35134 at the chosen scales.
A partial projection or nonperiodic trajectory cannot establish full
asymptotic stability.

上例均为合成。bridge 给出单个等效热端口，weights 是非负、和为一的节点
权重。以区间末台体温度减去加权实体温度，乘 conductance_W_K，作为联立的
第七个未知量 to_mount_W。实体按同一权重分热，台体等量扣减。检查
residual_W 和步长敏感性。实体 input_J 已含 to_mount_J，台体 supplied_J
累计净输入。motion.power_W 可另加恒功率，续算保持此键。

每个原载荷段起点可给各节点三向 impulse_N_s 和台心六向 impulse_Ns_Nms，
共用坐标系，断点续算也只施加一次。一致质量凝聚实体自由速度，解含偏心
载重的台体速度跳跃。impulse 单列反冲、动量余差、平均惯性速度下的功和
动能差。首段需要台体显式初态。不含实体预紧、同步捕获运动支承及约束制动。
柔性限位仍按连续力求解。

track_events=true 通过 ±linear_step 两次完整联立重检切换时刻，在移动区间
上解局部反力及热流方向变分，含指令冲量跳跃。与 ±epsilon 的 event_shift_s
和整程响应对照。分支、分段或接受状态不匹配时停给隐式序列。保留时间括区
量化误差，须另核漏检及单侧差。scales 可按输出尺度比较跨周期同相增益。
stage_return 的 scales 改为台体或实体初始自由位移、速度的路径到物理尺度
映射，逐列正负扰动一次，完整延续至每周期末，返回投影转移矩阵、奇异增益
与谱半径。切换失配只列单侧响应。有限投影和未收敛周期不能证明整体稳定。
