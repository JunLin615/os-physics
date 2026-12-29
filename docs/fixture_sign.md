# Fixture location and signed tilt · 支点位置与倾角符号

```sh
python benchmarks/fixture_sign.py --pin-mm 14 --error-K 0.06
python benchmarks/fixture_sign.py --pin-mm 16 --order 1 --layers 2
python benchmarks/fixture_sign.py --pin-mm 18 --top-K 300.3 --bottom-K 300.2
python benchmarks/fixture_sign.py --gap-nm 0 --emit | os-physics - --fields metadata/probes,structure/stop_resultants
```

The synthetic detector plate occupies [0,20] × [0,8] × [0,4] mm in
the bench frame. On the lower face hold xyz at the origin, yz at (B,0)
and z at (0,8) mm. B is 14, 16 or 18 mm. The pins remove rigid motion
and leave in-plane expansion free. Use a synthetic [material table](material_table.md)
with constant 70 GPa modulus, ν = 0.25, linear length ratio and
α = 20 ppm/K at 300 K. The upper face is 300.1 K, lower 300 K.
Sides are insulated. Conductivity is 100 W/(m K). Two fixed sample
points on top are (4,4) and (12,4) mm. Signed small tilt toward +x
is left minus right vertical displacement divided by 8 mm.

## Independent solution · 独立解

Write G for upper minus lower temperature divided by thickness, D for
lower temperature minus 300 K and W for width. Without a stop the exact
stress-free displacement in metres is

```text
ux = α [D x + G z (x − B/2)]
uy = α [D y + G z (y − W/2)]
uz = α [D z + G (z² − x² − y² + B x + W y)/2]
tilt = α G (x₁ + x₂ − B)/2
```

The symmetric gradient is α(D+Gz)I and the pin conditions hold exactly.
Quadratic tetrahedra reproduce +0.5, 0, −0.5 µrad across the three
pin positions. A common temperature shift cancels. For independent
bounded face errors ±0.06 K and B=14 mm the exact range is
[−0.1,+1.1] µrad. Use `--pin-error-mm` to add symmetric position error.
The tool checks the corners of the bilinear formula, including continuous
positions between mesh nodes. Zero inside or touching the interval gives
unresolved sign. These bounds exclude contact.

## Mesh and lower stop · 网格与底部限位

```sh
for plane in 1 2; do
    for layers in 1 2; do
        python benchmarks/fixture_sign.py --plane "$plane" --layers "$layers" --pin-mm 16 --order 1
        python benchmarks/fixture_sign.py --plane "$plane" --layers "$layers" --gap-nm 0
    done
done
```

The mesh has 10p × 2p × n bricks. The optional [unilateral stop](solid.md)
covers the last 2 mm of the lower face, acts upward with stiffness
10¹² N/m³ and uses one quadrature subdivision. For B=14 mm the exact
downward travel without the stop peaks at 30 nm. A 40 nm gap leaves it
open. Zero clearance reverses tilt on each tested mesh.

| p | n | Linear, B=16, no stop (µrad) | Quadratic, B=14, zero gap (µrad) | Stop (N) |
|---|---|---:|---:|---:|
| 1 | 1 | −0.172 | −0.134 | 0.0803 |
| 1 | 2 | −0.271 | −0.171 | 0.0746 |
| 2 | 1 | −0.073 | −0.206 | 0.0712 |
| 2 | 2 | −0.136 | −0.274 | 0.0624 |

The first column of angles should be zero. Refining thickness alone
can increase its error even with exact nodal temperatures. The loaded
point supports are singular idealizations. The table shows discrete
sensitivity only. Finite pads and further refinement are needed before
drawing conclusions for real fixtures.

合成探测器板尺寸为 20 × 8 × 4 mm，底面原点固定 xyz，(B,0) 固定 yz，
(0,8) 固定 z。三点消除刚体运动，允许面内热胀。合成材料表采用 70 GPa
常模量、泊松比 0.25，300 K 处线膨胀系数 20 ppm/K。顶底恒温 300.1、
300 K，侧面绝热，热导率 100 W/(m K)。顶面 (4,4)、(12,4) mm 处左减右
竖向位移除以 8 mm，正值表示朝 +x 倾斜。

无接触时上式中 G 为顶底温差除以厚度，D 为底温减 300 K，W 为宽度，
长度均用米。对称梯度恰为自由热应变。支点 B 从 14 到 16、18 mm，
解析和二阶单元倾角依次 +0.5、0、−0.5 µrad。温度同偏抵消，14 mm 处
上下表面各自 ±0.06 K 则倾角范围为 [−0.1,+1.1] µrad。可另给支点位置
半宽，按双线性解析式查角点，包含零时符号未定。仅适用无接触情形。

网格为 10p × 2p × n 个砖块。表中首列角度为 16 mm 处一阶解，本应为零，
只细化厚度反而可能增大偏差。后两列为 14 mm 处底面末端 2 mm 加零间隙
单边支座的二阶解及向上支承力。单位面积刚度 10¹² N/m³，积分细分一级。
自由下移最大 30 nm，40 nm 间隙不接触，零间隙在四张网格上均改变符号。
带载点支承有奇性，以上只反映离散敏感性，实际夹持仍需有限面积支座和
进一步细化。全部为合成输入。

## Finite clamping windows · 有限夹持窗口

```sh
python benchmarks/finite_fixture.py --edge-mm 14 --stiffness 1e8
python benchmarks/finite_fixture.py --gap-nm 0 --emit | os-physics - --fields metadata/patches,structure/stop_resultants
python benchmarks/finite_fixture.py --gap-nm 10 --scan-K 0.06
python benchmarks/finite_fixture.py --gap-nm 0 --plane 2 --layers 2
```

On the same plate remove all vertical point constraints. The three
remaining horizontal degrees of restraint remove only in-plane rigid
motion. The bottom has bilateral z springs on three rectangles. In mm,
their lower and upper xy corners are [0,0] to [2,4], [B−2,0] to [B,4]
and [0,4] to [2,8]. The two left windows share an edge and act as one
continuous strip. B now denotes the right pad **edge**. Each covers
8 mm². The optional unilateral stop covers [18,0] to [20,8], 16 mm².
All use the same stiffness per area. Inspect actual triangle counts,
areas and centroids in metadata. Incomplete windows fail. No node
snapping, friction, thermal conduction through pads or experimental data.

An independent check as stiffness tends to zero uses the free quadratic
shape on the bottom plus a rigid plane. Fit a + bx + cy to αG(x²+y²)/2
by area-weighted least squares on the three rectangles. The normal
equations give zero force and both moments. Integrate with 3×3 Gauss
points per rectangle. The weak open tilt is αG(8 mm) − b. At B=14 mm
it gives +0.530857 µrad, matching the 10⁸ N/m³ solution within 0.00001 µrad.
At 10¹² N/m³ the open tilts for edges 14, 16, 18 mm are +0.531,
+0.030, −0.469 µrad. With zero gap they become −0.705, −0.748, −0.865 µrad.

For B=14 mm and 10¹² N/m³, quadratic meshes give the following.
For each open case omit the gap argument. The force and moment sums
include every spring group in the same undeformed frame.

| p | n | Open / 无限位 (µrad) | Zero gap / 零隙 (µrad) | Stop / 限位力 (N) |
|---|---|---:|---:|---:|
| 1 | 1 | +0.530808 | −0.704829 | 0.053896 |
| 1 | 2 | +0.530790 | −0.701792 | 0.053623 |
| 2 | 1 | +0.530729 | −0.705258 | 0.053784 |
| 2 | 2 | +0.530756 | −0.702017 | 0.053506 |

At 10 nm clearance the scan adds δ to the upper temperature and
subtracts δ from the lower one. For δ = −0.06, −0.04, 0, +0.06 K,
tilts are −0.106, +0.106, −0.283, −1.124 µrad. The stop is released
for the first two, engaged for the others. Testing only the two endpoints
would miss the change in sign. Seven samples reveal a switch without
bounding extrema or proving mesh convergence.

同一板去掉全部竖向点约束，保留三个面内刚体约束。底面三块矩形窗口
用双向法向弹簧，上文给出各自 xy 对角点，单位 mm。左侧两块共边连成
一条，B 表示右侧窗口的右边界。各 8 mm²，可选单边限位 16 mm²，单位
面积刚度相同。按实际三角形核查面积、形心及数量，覆盖不全拒算。
忽略摩擦及夹持传热，均为合成假设。

独立复算无接触弱弹簧极限时，用每个矩形 3×3 高斯点拟合上式刚体平面，
对应合力与两方向力矩为零。B=14 mm 时极限倾角 +0.530857 µrad，
与 10⁸ N/m³ 解相差小于 0.00001 µrad。10¹² N/m³ 下 B 为 14、16、18 mm
时无限位倾角 +0.531、+0.030、−0.469 µrad，零隙限位后 −0.705、
−0.748、−0.865 µrad。表中固定 14 mm 分别细化面内和厚度。

间隙 10 nm 时令上表面温度加 δ，下表面减 δ。δ 为 −0.06、−0.04、
0、+0.06 K 时倾角 −0.106、+0.106、−0.283、−1.124 µrad，前两次
脱开、后两次接触。只查端点会漏掉正值。七点采样可揭示翻转，
无法给出极值界或证明网格收敛。
