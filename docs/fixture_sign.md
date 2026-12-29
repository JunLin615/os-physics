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
