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
bearings along which the child slides. Check rail engagement at each position.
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
为 parent。请逐位置核对导轨有效范围。每行都在驱动锁定后独立求解。

刚体质心主惯量沿全局 xyz 排列，附加质量计入质心和惯量。外力不附带惯量。
垫沿全局三轴独立、双向线弹性，参数需另行标定，若受拉应核实预紧与防脱。
需自行检查小转角、行程与承载限制。稠密线性模型忽略台体内部弯曲、开离、
回差、陀螺效应和几何刚度。

pose_m_rad 依次给出各级质心相对未加载位置的绝对平移和旋转向量。测点已计入
转动。两测点以当前行程下未加载连线 b 为基准，视轴偏转按 b × (u2−u1) / |b|²
计算，不含绕该轴的滚转。natural_Hz 列出全部无阻尼固有频率。合成例零位和
横移 ±25 mm 时末端 z 位移为 −2.348 和 −2.483 µm。正行程时上级总载荷
10 N 产生 −0.25 Nm 力矩，除以下级四垫转动刚度得 −5.425 µrad，未用实测。
