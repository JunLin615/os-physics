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

## Matched cooling and contact feedback · 等效散热与接触反馈

```sh
python benchmarks/fixture_bath.py --slope 0
python benchmarks/fixture_bath.py --emit | os-physics - --fields intervals/0/stop_feedback
python benchmarks/fixture_bath.py --steps 2
python benchmarks/fixture_bath.py --gap-nm 17.2 --bath-K 298.94
python benchmarks/fixture_bath.py --gap-nm 17.2 --bath-K 299.06
```

Keep the finite-window fixture at B=14 mm with the same probes,
10×2×1 mesh, quadratic mechanics and 300.1 K upper thermostat. Start
from the previous linear profile ending at 300 K on the lower face.
Replace only the lower prescribed temperature by a bath at 299 K,
h₀=2500 W/(m² K). With k=100 W/(m K), k(0.1 K)/(4 mm) equals
h₀(300−299) = 2500 W/m², so with feedback disabled both profiles
match exactly. The upper thermostat supplies 0.4 W. Over 0.5 s the
16 mm² stop extracts 0.02 J and the remaining 144 mm² extracts
0.18 J. Each bottom triangle belongs to exactly one group. The three
bilateral pads and bare underside retain h₀.

Switch on [implicit feedback](joint.md) at time zero only on the stop.
Use h = h₀ + 25000 F with compression F in N, uniform over the full
stop window including any open portion. The force bracket is 0 to
0.3 N. Assume volumetric capacity 2 MJ/(m³ K). At 10 nm clearance
after one 0.5 s step, mean stop temperature is 299.987815 K, compression
0.034894 N and stop extraction 0.026650 J. The initial profile is
matched, but subsequent thermostat power can change. Check upper input
against both bath extractions plus stored energy. The test independently
integrates each triangle and repeats the solve with a fixed coefficient
computed from the resulting force.

| Clearance / 间隙 (nm) | Bath / 热浴 (K) | Slope / 斜率 (W/(m² K N)) | Steps / 步数 | Tilt / 倾角 (µrad) |
|---:|---:|---:|---:|---:|
| 10 | 299 | 0 | 1 | −0.282907 |
| 10 | 299 | 25000 | 1 | −0.289187 |
| 10 | 299 | 25000 | 2 | −0.290613 |
| 14 | 299 | 25000 | 1 | −0.126212 |
| 18 | 299 | 25000 | 1 | +0.031646 |
| 17.2 | 298.94 | 25000 | 1 | −0.028058 |
| 17.2 | 299.06 | 25000 | 1 | +0.029050 |

Bath uncertainty here shifts the entire underside sink with initial
temperatures and upper thermostat fixed. The last two loads are 0.02411
and 0.01975 N. The sign flips without release. These synthetic results
use one spatial grid and a short backward-Euler comparison. They cannot
bound time or mesh error, establish uniqueness or justify a real contact law.

固定 B=14 mm、双探针、10×2×1 网格、二阶位移与 300.1 K 上表面恒温。
沿用原线性初温，下表面 300 K。仅将底部恒温改为 299 K 热浴，基础换热
系数 2500 W/(m² K)。按上式匹配热流，关闭反馈时原温度场不变，上表面
供热 0.4 W。0.5 s 内限位取热 0.02 J，其余底面 0.18 J，每个底面三角形
只计一次。双向支承及其余底面保持基础换热系数。

初始时开启单边限位的隐式反馈，按总压力 F 在整个限位面均匀增加换热，
包括局部开离区。试探 0 到 0.3 N，体积热容 2 MJ/(m³ K)。10 nm 间隙、
单步 0.5 s 时限位均温 299.987815 K、压力 0.034894 N、取热 0.026650 J。
只匹配初态，后续恒温供热可变。核对供热等于两类取热加储热。测试另按
三角形积分，并以末态力算出的固定系数独立复算。最后两行仅整体改变下方
热浴温标，压力 0.02411、0.01975 N，均接触但倾角翻转。仅为合成单网格
及短时步对照，不能给出时空误差界、证明解唯一或代表实测换热规律。

## Matched local and uniform cooling · 等效斜率与局部换热

```sh
python benchmarks/fixture_patch.py --uniform
python benchmarks/fixture_patch.py
python benchmarks/fixture_patch.py --layers 2
python benchmarks/fixture_patch.py --uniform --emit | os-physics --analysis stop_bath - --fields compression_N,heat_W
python benchmarks/fixture_patch.py --emit | os-physics --analysis stop_patch - --fields compression_N,heat_W,conductance_W_K
```

Use the same support windows, 14 mm edge and baths as above, now at
steady state. Select 17.23 nm clearance near a tilt zero. For a given
pressure field p, F = ∫p dA and the full area A = 16×10⁻⁶ m². Multiplying
the uniform force slope by A gives the pressure slope 0.4 W/(m² K Pa).
The two laws 2500 + 25000 F and 2500 + 0.4 p have equal integrated
conductance **at the same force**. Using only the active area would
change this comparison. The converged forces can differ.

Each entry below gives uniform then local. Depth subdivides only the
stop quadrature. Layers change the volume mesh through thickness.
Power is extracted by the shoe. Coverage is the sampled fraction of
the shoe in compression.

| Layers / 厚度层数 | Depth / 积分细分 | Tilt / 倾角 (nrad) | Shoe power / 限位功率 (mW) | Coverage / 受压比例 (%) |
|---|---|---|---|---|
| 1 | 1 | −1.108 / +1.313 | 48.368 / 48.262 | 47.25 / 47.25 |
| 1 | 2 | −0.891 / +1.558 | 48.366 / 48.259 | 48.09 / 48.09 |
| 1 | 3 | −0.846 / +1.598 | 48.365 / 48.258 | 48.35 / 48.44 |
| 2 | 1 | +2.946 / +6.046 | 48.233 / 48.089 | 47.25 / 47.25 |

At default resolution the total extraction is 407.937 / 407.862 mW.
For the local solution alone, redistributing its conductance uniformly
while holding temperatures fixed would give 48.285 mW on the shoe.
At depth three the computed active-area bounds still span 41.02–55.08%.
Opposite tilt signs on the one-layer grid disappear on two layers.
The sign difference is **unresolved** with respect to mesh error.
Check additional meshes, gap, bath and equilibrium branch before use.
The tests integrate heat using triangle temperatures reconstructed
from physical sample coordinates. No hardware data or stability claim.

沿用上节窗口、14 mm 边界和热浴，改为稳态。选取倾角接近零的
17.23 nm 间隙。总力斜率乘整片面积 16 mm² 得压强斜率 0.4 W/(m² K Pa)。
相同力下两种换热定律的积分热导相同。若只乘受压面积则比较条件不同。
耦合求解后两者压力可以不同。表内依次为均匀与局部结果。--depth 仅细分
限位面积分，--layers 改变厚度网格。默认总取热 407.937、407.862 mW。
在局部解的温度场不变条件下将热导均摊，限位取热为 48.285 mW。
积分细分三级后，计算受压面积比例仍仅界定在 41.02–55.08%。
厚度由一层加至两层后，两种定律的异号现象消失，当前网格仍不能
确定符号差异。测试按采样位置和三角形温度独立积分。仍需核查网格、
间隙、热浴与平衡分支，未实测或判定稳定性。

## Does the direction survive a bath offset? · 热浴偏移后能否判断方向？

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2 4; do
    python benchmarks/fixture_patch.py --layers "$n" --scan-K .02
done
python benchmarks/fixture_patch.py --plane 2 --scan-K .02
python benchmarks/fixture_patch.py --plane 2 --layers 2
python benchmarks/fixture_patch.py --plane 2 --layers 2 --uniform
python benchmarks/fixture_patch.py --layers 2 --depth 2
python benchmarks/fixture_patch.py --layers 2 --depth 2 --uniform
python benchmarks/fixture_patch.py --plane 2 --slope 0 --emit | os-physics --analysis stop_patch - --fields heat_W
```

At 17.23 nm clearance shift the common bath of the entire underside
while holding the top at 300.1 K. Pair uniform / local results at each
temperature before subtracting. Below, depth is one, plane multiplier
p = 1, and n counts layers. The last column interpolates the adjacent
opposite samples relative to 299 K. It estimates sensitivity only.
The output retains the two temperatures, exact sampled zeros if any,
and the individual solutions' tilt, compression, coverage and heat.

| n | 298.98 K (nrad) | 299 K (nrad) | 299.02 K (nrad) | Zero offset / 零点偏移 (mK) |
|---|---|---|---|---|
| 1 | −13.558 / −10.971 | −1.108 / +1.313 | +11.254 / +13.546 | +1.79 / −2.14 |
| 2 | −9.251 / −5.953 | +2.946 / +6.046 | +15.083 / +18.017 | −4.83 / −10.08 |
| 4 | −8.551 / −4.946 | +3.602 / +6.995 | +15.701 / +18.913 | −5.93 / −11.72 |

At 299 K, p = 2 and n = 1 still give opposite signs (−0.392 / +2.066
nrad). To isolate the in-plane effect at n = 2, first refine only quadrature to depth two on
p = 1. Tilt increases to +3.162 / +6.285 nrad. Switching to p = 2
at depth one keeps the same 384 physical shoe samples and weights
and gives +4.024 / +7.213 nrad. Thus the in-plane change alone adds
+0.862 / +0.928 nrad at fixed sampling. With feedback disabled the
refined plate recovers T = 300 + 25z K (z in m) and 40 mW on the shoe.

The local tilt exceeds the uniform tilt at all nine paired samples
in the table. **Direction remains unresolved** for both laws even
on four layers. Do not infer a robust sign change between laws or
choose a fixture on that basis. These samples bound neither extrema
between offsets nor discretization error. A switch between equilibrium
branches could also invalidate interpolation.

固定间隙 17.23 nm 和顶温 300.1 K，底面两区域热浴同步偏移。表中面内
倍数 p=1，积分细分一级，n 为厚度层数，依次列出均匀与局部倾角。
末列在相邻异号样本间线性插值，给出相对 299 K 的估计零点。输出保留
温区、恰好为零的样本、受压比例、压力、热流和倾角。同一温度配对
再相减，表中九对局部倾角均较大，但两种定律各自的方向到四层时
仍无法判定，不能据标称温度下的异号选型。采样无法界定连续区间极值
或离散误差，平衡分支切换也会使插值失效。

299 K、单层 p=2 仍异号（−0.392 / +2.066 nrad）。两层时，p=1 仅将积分细分增至二级得 +3.162 / +6.285 nrad。
再改为 p=2、积分一级，保持限位 384 个积分点位置及权重不变，倾角
+4.024 / +7.213 nrad，面内细化增量 +0.862 / +0.928 nrad。关闭反馈后
加密网格恢复解析温度场 T = 300 + 25z K（z 用米）和限位取热 40 mW。

[Detector fixture limits · 探测器夹具限值](fixture_choice.md)
