# Compliant point contacts / 柔性点接触

Run `os-physics examples/contact.json` or pass the [example](../examples/contact.json)
dictionary to `os_physics.solve`. Reproduce checks with
`python -m unittest discover -s tests -p test_contact.py`.

Use [frame](frame.md) geometry, members, supports and gravity. Each entry
of `load_steps` supplies **absolute** [Fx, Fy, Mz] in N, N, N·m at every node.
Gravity and thermal strains persist. Include a zero-load first step to seat
the preload separately. Each contact specifies a zero-based `node` and optional
`other` (default rigid ground), with fixed global unit `normal` n pointing
toward node. Tangent t = (ny, −nx). Use coincident connection points for paired
nodes, modeling any small initial clearance separately. No lever arms are modeled.

For relative translation u = u_node − u_other, set

- g = gap_m + n·u − preload_N / kn_N_m
- N = max(0, −kn_N_m g)
- T = clip(kt_N_m (anchor_m − t·u), −mu N, +mu N)

The contact applies N n + T t to node and its opposite to other. Both stiffnesses
are positive N/m. `gap_m` and `preload_N` default to zero. Preload is the spring
bias at zero gap before structural relaxation. Negative effective gap denotes
spring compression. The tangential anchor starts at zero, stays fixed in stick,
moves to t·u + T/kt_N_m on slip and resets to t·u when open. Each step in
`history` reports the converged anchor, contact forces, state, displacements,
support reactions and Newton iterations. `residual` is the maximum absolute
free equilibrium error, checked against `tolerance` in N or N·m by component.

This quasi-static small-motion model needs stable supports even with all stops
open. It uses one Coulomb coefficient and endpoint updates. Refine steps near
contact transitions, as motion within a step before closure can bias friction.
No impacts, surface tracking, pressure distribution or wear. A failed Newton
solve leaves equilibrium unresolved. Check sensitivity to stiffness and friction.

The synthetic example has kx = EA/L = 1 MN/m, ky = 3EI/L³ = 1 kN/m.
A 10 N spring bias relaxes to 1 N and limits friction to 0.5 N. After a 2 N
pull, unloading to 1.2 N leaves 1.1 µm axial displacement. No measurements.

## 中文

运行 `os-physics examples/contact.json`，或将示例字典交给 `os_physics.solve`。
沿用平面框架的几何、材料、约束和重力。每个载荷步 `load_steps` 给出所有节点的
**绝对**载荷 [Fx, Fy, Mz]（N、N、N·m）。重力和热应变始终保留。可先设零载荷步施加预紧。
每个接触的节点 `node` 和对侧 `other` 从零编号，省略对侧表示刚性地面。配对节点应位于
同一连接点，微小初始间隙单列，不计偏心力臂。全局单位法向 n 指向节点，切向 t 为 (ny, −nx)。

上式 u 为节点相对对侧的平移，法向与切向刚度单位为 N/m。初始间隙和预紧力默认均为零。
预紧力定义为零间隙、结构松弛前的弹簧偏置。有效间隙为负表示弹簧压缩。节点受力 N n + T t，
对侧受反力。切向锚点初始为零，粘着时保持，滑移时更新为 t·u + T/kt_N_m，分离时重置为 t·u。
结果 `history` 按步记录锚点、接触力、状态、位移、约束反力和牛顿迭代次数。
`residual` 为自由度平衡误差绝对值的最大值，各分量按 N 或 N·m 与 `tolerance` 比较。

仅适用于小位移准静态模型，接触全部打开时框架也须稳定。单一库仑摩擦系数，按步末更新，
闭合前的步内位移可影响摩擦，应细化开闭附近的载荷步，并检查刚度和摩擦敏感性。
未模拟冲击、面跟踪、压强分布或磨损。迭代失败表示平衡解尚未确定。
合成算例中 10 N 预紧偏置松弛至 1 N，摩擦极限 0.5 N，拉力由 2 N 卸至 1.2 N 后轴向位移
为 1.1 µm。未采用实测数据。

## Named supports / 命名支承

Run `os-physics examples/contact_anchors.json`. Use [frame anchors](frame.md)
for constraints, springs, persistent loads and location checks. `node` and
`other` also accept names. Coincident paired nodes still require indices.
A load step may be a map from names to [Fx,Fy,Mz] with omitted names zero.
Each step adds to the persistent anchor loads independently. The synthetic
example starts with −1 N from the tip anchor, then adds +2 N to open the stop.
`spring_N_Nm` is ground action, separate from contact forces and ideal fixed
reactions. Free reaction entries are residuals. Output `anchors` reports
geometry matches. Friction's `anchor_m` remains a history variable.

运行 `os-physics examples/contact_anchors.json`。沿用框架锚点定义约束、弹簧、
常驻载荷和位置检查。`node`、`other` 可填名称，重合节点仍需编号。
载荷步可按名称指定 [Fx,Fy,Mz]，未列项为零，每步独立叠加在常驻载荷上。
合成示例末端常驻载荷为 −1 N，第二步叠加 +2 N 使接触分离。
`spring_N_Nm` 单列接地弹簧力，接触力与固定支承反力分别输出，自由分量为残差。
`anchors` 记录几何匹配结果，`anchor_m` 仍表示摩擦历史变量。

## Moving a clamped support / 夹持支座位移加载

To impose assembly motion alongside forces, give `support_steps_m_rad`
with one entry per load step. Use either a row [ux, uy, rz] for every
node (global m, m, rad) or a map from frame anchor names to these rows.
Use only one name per node in each motion map. Prescribe only axes fixed
by `fixed` or `fixed_axes`. Free entries must be zero. Values are
absolute and omitted names return to zero at that step. An omitted
motion history leaves all supports fixed at zero.

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/contact.json").read_text())
case["anchors"] = {"root": {"point_m": [0, 0], "tolerance_m": 1e-8}}
case["load_steps"] = [{}, {}, {}, {}]
case["support_steps_m_rad"] = [
    {}, {"root": [2e-6, 0, 0]}, {"root": [1.2e-6, 0, 0]}, {}
]
for state in solve(case)["history"]:
    print(state["reaction_N_Nm"][0][0], state["displacement_m_rad"][1][0])
```

The synthetic 2 µm drive saturates friction at 0.5 N. The tip trails
the clamp by 0.5 N / (1 MN/m) = 0.5 µm. Returning the clamp to zero
leaves the tip at +0.5 µm with a −0.5 N root reaction. Output already
includes support motion. The opposite point of a paired contact follows
its own node. Ground contacts and ground springs stay at the bench.
Motion is quasi-static with fixed normal directions and the same
endpoint slip law. Refine steps at closure and reversal.

装配时可同时给力和位移。可选 `support_steps_m_rad` 与载荷步一一对应，
每步给全部节点的 [ux, uy, rz]（全局 m、m、rad），或按框架锚点名给行。
同一步中每个节点仅用一个名称指定位移。仅可驱动 `fixed` 或 `fixed_axes`
已约束的轴，自由轴必须填零。每步给相对初始位置的有符号位移，当步省略的
名称回零。省略整个序列时支座始终为零位移。

上例合成支座移动 2 µm，摩擦达 0.5 N，梁端落后支座 0.5 µm。
支座回零后梁端仍在 +0.5 µm，根部反力 −0.5 N。输出已含支座运动。
配对接触取两节点相对位移，接地接触和接地弹簧仍以实验台为基准。
沿用准静态固定法向、步末滑移更新，闭合与反向附近需细化步长。

## Member loads and stress during assembly / 装配过程中的杆件载荷与应力

Check how seating, pulling and lifting a bracket change the root stress
in [the synthetic example](../examples/contact_stress.json).

```sh
os-physics examples/contact_stress.json --fields history/1/sections/0/normal_Pa,history/2/sections/0/max_Pa
```

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/contact_stress.json").read_text())
for step in solve(case)["history"]:
    section = step["sections"][0]
    print(step["contacts"][0]["state"], section["min_Pa"], section["max_Pa"])
```

Set `member_forces: true` to report `local_end_N_Nm` and
`axial_stress_Pa` in element order at every converged step. Each end
has local [Fx, Fy, Mz]. Axial stress is the member mean, positive in
tension. For combined bending and axial stress give `fibre_y_m` and
optional `stations` on any element, following the [frame conventions](frame.md).
This enables member forces automatically. In `sections`, elements without
fibres have null entries. Gravity, pretension, thermal strain and imposed
clamp motion enter through the same equilibrium. No additional contact
loads need to be applied. Omit both requests for the original compact history.

The 20 × 50 mm rectangular beam seats at 1 N normal force. Under a 2 N
pull the sliding contact opposes 0.5 N, leaving 1.5 N axial tension and
1 N·m root bending. The lower and upper fibres carry +121.5 and −118.5 kPa.
The final 2 N upward load opens the stop and doubles the bending moment.
These are nominal beam stresses. Contact pressure, local stress concentrations
and peaks between load steps require separate evaluation.

上例依次预紧、水平拉动、向上抬起。设置 `member_forces: true` 可在每个
收敛步按单元顺序读取局部两端作用量 `local_end_N_Nm`（每端为 Fx、Fy、Mz）
和受拉为正的平均轴向应力 `axial_stress_Pa`。要合并弯曲和轴向应力，
按[平面框架约定](frame.md)在关注的单元给出 `fibre_y_m` 和可选 `stations`，
即自动开启杆端力输出。未指定边缘的单元在 `sections` 中为 null。
平衡中已有重力、预紧、热应变与夹具位移，不要重复施加接触载荷。
两项请求都省略时保留原有精简历程。

合成矩形梁截面为 20 × 50 mm，预紧后法向力 1 N。水平拉力 2 N 中，
滑动摩擦抵消 0.5 N，余下轴向拉力 1.5 N。根部弯矩 1 N·m，上下边缘
应力分别为 −118.5 和 +121.5 kPa。末步向上施加 2 N，支承脱开，
根部弯矩加倍。输出为梁的名义应力，接触压强、局部应力集中及步间峰值
需另行评估。

## Tightening and releasing clamps / 分步紧固与松开

Compare two assembly sequences using the [synthetic clamp case](../examples/contact_preload.json).
Inspect the loosened contact and then the unloaded tip.

```sh
os-physics examples/contact_preload.json --fields history/2/contacts/0,history/4/displacement_m_rad/1
```

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/contact_preload.json").read_text())
for bias in (5.9, 20.9):
    case["contacts"][0]["preload_steps_N"][2] = bias
    history = solve(case)["history"]
    print(history[2]["contacts"][0]["state"], history[4]["displacement_m_rad"][1][0])
```

Give each adjustable contact its own `preload_steps_N` with one
nonnegative spring bias in N per load step. Repeat a value to hold it.
Each value replaces the bias in the gap equation for that step.
Keep `preload_N` on constant contacts. The two fields are mutually
exclusive on one contact. Prescribed support motion and external
loads apply in the same step. The friction anchor carries over between
equilibria until opening resets it. Zero bias still allows contact
under compression. Use a separate seating step before a pull.

Read the scheduled bias as `preload_N` in that step's contact record
and the resulting force as `normal_N`. Here 0.9 N of bias takes up the
0.1 mm gap. The 9 kN/m stop and 1 kN/m beam give a normal force of
(20.9 − 0.9)/10 = 2 N. At a steady 1 N pull, reducing the bias to 5.9 N
drops the normal force to 0.5 N and causes slip. Retightening and then
removing the pull leaves a +0.25 µm tip offset. Holding 20.9 N throughout
the pull leaves zero offset. The last step releases the clamp.
This model prescribes elastic bias. A tool torque or target final force
requires a separate relation or adjustment.

上例比较两种装配顺序。每个可调接触单独给 `preload_steps_N`，每步一个
非负弹簧偏置力（N），保持时重复该值。每一步直接用给定值代入间隙公式。
恒定接触可继续用 `preload_N`，同一接触只能选一种输入。支座位移和外力
在同一步施加，摩擦锚点在各平衡步间传递，分离时重置。零偏置时仍可受压
接触。建议把预紧就位与施加拉力分成两步。

在对应接触的结果中读取当步偏置 `preload_N` 和实际夹紧力 `normal_N`。
0.1 mm 间隙占去 0.9 N 偏置。限位与梁的刚度分别为 9 和 1 kN/m，
初始夹紧力为 (20.9 − 0.9)/10 = 2 N。保持 1 N 水平拉力，将偏置降至
5.9 N，夹紧力降到 0.5 N 并出现滑移。重新紧固再卸去拉力，端部仍偏移
+0.25 µm。拉动期间始终保持 20.9 N 偏置则回零。最后一步松开夹具。
该模型给定弹簧偏置，工具扭矩换算或指定最终夹紧力需另行标定或调节。
