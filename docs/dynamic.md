# Planar vibration / 平面振动

```sh
os-physics examples/dynamic.json examples/dynamic_step.json
python -m unittest discover -s tests -p test_dynamic.py
```

```python
import json
from os_physics import solve
with open("examples/dynamic.json") as stream:
    case = json.load(stream)
r = solve(case)
j = 1  # 8.18 Hz
ay = complex(r["absolute_accel_real_m_rad_s2"][j][-1][1],
             r["absolute_accel_imag_m_rad_s2"][j][-1][1])
print(abs(ay / case["base_m_s2"][1]))  # ~40.30
```

The synthetic cantilever amplifies vertical base acceleration at its tip
near the first resonance. Refine the mesh and frequency grid before estimating
peak gains. Damping is illustrative and has no experimental calibration.

合成悬臂梁在一阶共振附近放大竖直基座加速度。上例计算末端绝对加速度与基座
加速度的幅值比。估算峰值前请加密网格和扫频点。阻尼取值仅作演示，未经实测标定。

## Inputs and results / 输入与结果

Use [frame](frame.md) geometry, supports and loads with `kind="dynamic"`.
All free modes are retained. Provide one of the following grids. Output axes
are sample, node, component (global x, y, positive counterclockwise angle).
Displacement and velocity are relative to the base, acceleration is absolute.
Use metres, radians and seconds throughout.

沿用[框架](frame.md)几何、支承与载荷，改用 `kind="dynamic"`，保留全部自由模态。
以下采样网格二选一。结果依次按采样点、节点、分量（全局 x、y、逆时针转角）
排列。位移和速度相对基座，加速度为绝对值。单位采用米、弧度、秒。

* `frequency_Hz` gives nonnegative frequencies. Read real and imaginary
  fields as peak phasors with exp(+iωt), real inputs in phase. Zero Hz gives
  the constant-acceleration limit. An undamped pole has no unique harmonic
  solution and triggers an error.
  非负频率列表。实部、虚部采用 exp(+iωt) 峰值相量约定，输入为同相实数。
  零频率给出恒加速度极限，无阻尼共振处解不唯一，会报错。
* `time_s` gives increasing times starting at zero, at least two. Initial
  relative displacement and velocity vanish. Average-acceleration Newmark
  uses β=1/4, γ=1/2. Halve the step and compare phase and amplitude for
  the modes of interest.
  时间列表从零开始严格递增，至少两点。初始相对位移和速度为零。采用平均
  加速度 Newmark 法，β=1/4、γ=1/2。请减半时间步比较关注模态的相位和振幅。

Rayleigh damping in the moving frame uses C = aM + bK, with nonnegative
`mass_damping_per_s` (a) and `stiffness_damping_s` (b), both zero by default.
`load_scale` (default 1) multiplies the **entire** assembled force, including
gravity and thermal loads. Supply a scalar or one factor per sample.
`base_m_s2` gives independent common support acceleration [ax, ay], one pair
or one per sample, default [0,0]. Base inertia is −MR times base acceleration,
where R translates all nodes including constrained ones. Independent support
motions, rotating bases and nonlinear effects are outside this linear model.

随基座移动的坐标系内采用瑞利阻尼 C = aM + bK，两项非负系数默认均为零。
`load_scale` 默认为 1，可取常量或逐点给定，缩放全部组装载荷，包括重力和热载荷。
`base_m_s2` 独立给出所有支座共同的平动加速度 [ax, ay]，默认 [0,0]，也可逐点给定。
惯性力为 −MR 乘基座加速度，R 包含约束节点的平动。模型限于线性响应，
不含各支座独立运动或基座转动。

## Moving supports / 移动支承

Run `os-physics examples/dynamic_anchors.json`. Named [frame anchors](frame.md)
follow the same translating base. `load_scale` also scales named forces and
member prestrain loads. The resolved `anchors` identify the matched nodes.
With relative displacement u and velocity v, `spring_N_Nm` gives the force
on the frame −Ks(u + b v), including stiffness-proportional support damping.
`reaction_N_Nm` gives M times absolute acceleration + C v + K u − applied
force, with springs included in K and C. Read fixed entries as forces from
ideal constraints, free entries as residuals. Mass damping acts on relative
velocity throughout the structure. Harmonic fields insert `_real` and
`_imag` before the units. In the synthetic constant-acceleration limit
the 3 kg bar needs 3 N, split between clamp (2.25 N) and spring (0.75 N).

运行 `os-physics examples/dynamic_anchors.json`。命名锚点随同一基座平动，
输出 `anchors` 记录匹配节点。`load_scale` 同时缩放锚点载荷与预应变等效力。
`spring_N_Nm` 为弹簧作用于框架的力，含刚度比例阻尼。
`reaction_N_Nm` 以绝对加速度计算惯性项，以相对位移与速度计算弹性和阻尼项，
计入弹簧后扣除外载，约束分量是理想支承反力，自由分量是平衡残差。
谐响应在单位前区分实部和虚部。合成示例在恒加速度极限下，夹具反力 2.25 N
与弹簧力 0.75 N 合计 3 N。
