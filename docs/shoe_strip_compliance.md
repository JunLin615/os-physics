# Elastic counterface · 弹性对侧平板

Use the [two-step rocking problem](shoe_strip_path.md) with four mechanical
contact nodes and a platen initially 10 K warmer. Apply the prescribed
motion at the platen rear. Solve a second 1 × 10 × 10 mm linear tetrahedral
body in that moving frame. The rear at local x=1 mm has zero incremental
displacement. The front at local x=0 receives the opposite nodal forces
on matching triangles. Subtract front displacement from the relative
motion before evaluating gap, shear and the thermal slip path. Each free
component on both bodies must balance within 1e−10 N.

沿用[两步摇摆问题](shoe_strip_path.md)，四个力学接触节点，平板初温高 10 K。
将指定位移施加到板背，在随动坐标中求解另一块 1 × 10 × 10 mm 线性四面体
实体。局部 x=1 mm 背面增量位移为零，x=0 前面的匹配三角形承受反向节点力。
先从相对运动减去板面位移，再计算间隙、剪切和传热滑移轨迹。两体自由分量
分别要求在 1e−10 N 内平衡。

Use Poisson ratio 0.25, exact normal clipping, fixed level-zero shear
and thermal quadrature, and the same two thermal bins. The platen
temperature still uses a thin sheet with four divisions per side. Its
thermal expansion is zero. The shoe retains thermal expansion. Inspect
live for front node displacement, unweighted least-squares translation
and rotation at the front centre, elastic energy and rear reaction balance.
Elastic energy stays separate from friction heat.

泊松比 0.25，法向精确裁切，切向和热积分均固定零级，沿用两个热格。
平板温度仍用每边四格的薄板，设平板热膨胀为零，保留垫块热膨胀。live 中
给出前面节点位移、前面中心等权最小二乘平移与转动、弹性储能及背面反力平衡。
弹性储能与摩擦热分开记录。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_shoe_strip_compliance
python -Werror -m benchmarks.shoe_strip_compliance
python -Werror - <<'PY'
from benchmarks.shoe_strip_compliance import compare
for a, n in ((.5, 80), (.2, 200)):
    try:
        print(compare(1e8, relaxation=a, mechanical_iterations=n))
    except RuntimeError as exc:
        print(a, n, exc)
PY
```

| E (GPa) | Layers 层 | Compression 压紧 (N) | Face mean chord 面均弦长 (nm) | Work 摩擦功 (nJ) | Shoe out 垫块流出 (µJ) |
| --- | --- | --- | --- | --- | --- |
| Rigid 刚性 | — | 2.83836 | 5.6171 | 14.3799 | −234.052 |
| 70 | 1 | 2.80072 | 5.5902 | 14.2338 | −231.593 |
| 7 | 1 | 2.50665 | 5.3747 | 13.0475 | −211.915 |
| 7 | 2 | 2.50460 | 5.3672 | 13.0144 | −211.826 |
| 0.1 retry 重试 | 1 | 0.33561 | 1.6416 | 2.1858 | −36.392 |

For 0.1 GPa the first attempt leaves 0.2593 N residual after 80 updates.
Restarting at relaxation 0.2 with a budget of 200 resolves this sampled
case. An independent uniform compression test with zero Poisson ratio
compares pressure to approach/(1/k + thickness/E) for spring stiffness
per area k. The stiff limit also matches the rigid solution. These synthetic
checks leave pairing violations, lateral refinement and temperature-dependent
platen motion unresolved. The matching small-displacement assumption does
not transfer history to a new mechanical partner.

0.1 GPa 首次 80 次更新后残差仍达 0.2593 N，改用松弛系数 0.2、预算 200
从头计算后该例收敛。零泊松比均压解析对照用压入量除以
(1/k + 厚度/E)，k 为单位面积弹簧刚度。高刚度极限也与刚性解吻合。
合成对照仍有配对超限，横向加密与平板温致运动待查。匹配小位移假设下，
未向新的力学配对传递历史。

## Both bodies expand · 双面热胀

Run with the same environment as above. Use 7 GPa, one mechanical layer
and a 4 × 4 sheet initially 10 K above the stress-free temperature even
at the two preload states. During the final 1 ms, replay both bodies
until the largest nodal update over both histories is at most 1e−12 K.
The first iterate freezes the platen at its initial temperature.
The earlier zero expansion case retains its original convergence test.

延用上面的环境。平板取 7 GPa、一层力学网格、4 × 4 热格，预载两态也
高于无应力温度 10 K。末 1 ms 的两体温场历程迭代至最大节点变化不超过
1e−12 K。首轮固定平板温度为初值。平板不热胀的旧例仍沿用原判据。

```sh
python -Werror -m benchmarks.shoe_strip_expansion
python -Werror -m unittest test_shoe_strip_expansion
```

Temperature is P1 on each fine sheet triangle and uniform through
thickness. Each coarse tetrahedron projects onto one half-square. Its
vertical section has length equal to the layer thickness times the
barycentric coordinate of the twice-projected vertex. The common diagonal
ensures each fine triangle lies in one half. Three degree-two points
integrate this length times temperature exactly for the thermal load.
For total elastic energy the squared temperature term has a common
coefficient and the lengths sum to the full thickness at every point.
This gives exact total energy for these discrete fields, without claiming
exact individual cell energies. Tests compare an affine field with volume
integration and a central hat function with its analytic square integral.

细三角形内温升线性，厚向均温。每个力学四面体投影为半个正方形，其厚度
等于层厚乘投影重合顶点的重心坐标。对角线一致使细三角形不跨界，三点二次
积分可精确求厚度与温升乘积。总弹性能中的温升平方项系数相同，各单元厚度
逐点求和为板厚，故总量对该离散场积分精确，不保证逐单元能量精确。
以仿射场体积分及内部帽函数平方解析积分核对。

| Platen α 平板 (µ/K) | Compression 压紧 (N) | Mean chord 面均弦长 (nm) | Work 摩擦功 (nJ) | Shoe out 垫块流出 (µJ) |
| --- | --- | --- | --- | --- |
| 0 | 2.50665 | 5.3747 | 13.0475 | −211.915 |
| 1 | 3.08479 | 5.2784 | 13.1387 | −271.937 |
| 10 | 10.79846 | 0.9302 | 2.5604 | −905.283 |

The larger compression at 10 µ/K accompanies shorter slip and lower
frictional work. All three synthetic paths exceed the pairing limit at
some point. This remains a small-motion sensitivity study. It excludes
through-thickness thermal gradients and reversible thermoelastic heating.

10 µ/K 工况压紧力较大，滑移较短，摩擦功反而较小。三条合成历程均曾
配对超限。仅供小位移敏感性对照，忽略厚向温差与可逆热弹性热源。

## Moving mechanical partners · 更新力学配对

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_strip_partner
python -Werror -m unittest test_shoe_strip_partner
```

In `stroke`, use `repartner=True` with an elastic platen, fixed force
points and sampled normals. At each equilibrium iterate, project shoe
material samples along x onto the current P1 platen. The function
`os_physics.contact_partner.locate` takes reference yz, counterclockwise
faces, current yz and projected points in metres. It returns interpolation
rows M and face indices on a conforming one-to-one chart. Shared edges
count once. An off-chart sample rejects the step, including during iteration.

在 stroke 中使用弹性平板、固定力积分点、采样法向及 repartner=True。
每次平衡迭代沿 x 将垫块材料点投影至变形后的线性平板。locate 输入参考
yz、逆时针三角形、现态 yz 和投影点，坐标单位米，返回一一映射相容网格
上的插值行 M 与面号。共边仅计一次，迭代中有点越界也会拒绝该步。

Let N denote the shoe row, v the platen motion including support
motion and u the shoe displacement. Compute pressure from
(Nu−Mv)ₓ minus clearance. Shear trial is −kₜ(Nu−Mv)ᵧ𝓏, equivalently
−kₜ(M−N) applied to reference yz. Accumulate increments in this
material chart. Keep the returned shear at each shoe point even across
platen triangles. Reset on separation. Apply opposite forces by N and M
respectively. The partner block stores actual sampled fields. Original
nodal pressure and trial fields and the clipping comparison remain
fixed-pair diagnostics. The force law uses fixed axes, small strain and
piecewise affine pressure and trial between endpoints. It excludes
normal rotation, chart exit and general large-strain contact.

N 为垫块插值行，v 含平板运动与支承运动，u 为垫块位移。法向压入量取
Nu−Mv 的 x 分量减间隙，切向试应力为其 yz 分量乘 −kₜ，等价于参考 yz
乘 −kₜ(M−N)。在该材料坐标系累积增量，跨平板三角形保留垫块点的
返回剪应力，开离时清零。反向载荷分别按 N、M 分配。实际采样场见
partner，旧节点压力、试应力与裁切对照仍是固定配对诊断。采用小应变、
固定轴及端点间线性压力和试应力。未处理法向转动、越界及一般大应变接触。

With 168 points, sampled normal forces and no thermal load, the final
compression changes from 2.50114 to 2.49254 N even without a triangle
change. In a separate 12-point crossing control, cut along y−z=10 µm,
advance 0.5 µm further in x toward the shoe, translate by 20 µm in y
and return. Six samples change triangles each way, three under positive
pressure at both ends. Removing the extra compression leaves zero
closed-to-closed changes. Using the original 168-point partition at
6 µm shift instead rejects six off-chart samples. These synthetic controls
retain the original offset warning. They test history transfer and force
balance, with spatial and time errors unresolved.

168 点采样法向、无热载荷下，虽无跨面，末压紧力仍从 2.50114 变成
2.49254 N。另以 12 点在 y−z=10 µm 切分，向垫块多压入 0.5 µm，
沿 y 平移 20 µm 再回程。每程 6 点跨面，其中 3 点两端均承压。去掉
附加压入则没有两端均承压的跨面点。原 168 点分区横移 6 µm 时 6 点
越界，拒绝计算。合成对照保留原配对警示，仅核对历史传递与力平衡，
时空误差未决。

## Reuse partner samples for heating · 沿用配对积分点传热

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_strip_partner_heat
python -Werror -m unittest test_shoe_partner_heat
```

Pass `repartner=True` to path with the same fronts and level for both
integrations. Replay checks every stored shoe interpolation row and
area against the requested rule. Use the sampled pressure and trial
history throughout, including entry and release. In the platen material
chart the projected position is NY−trial/kₜ, with Y the original yz.
Add returned shear divided by kₜ to obtain the slip anchor used for heat.
Between bin endpoints the active anchor path is still approximated by
chords. Both bodies expand and each node has a [local heat balance](shoe_strip_transfer.md).

在 path 中传 repartner=True，两种积分使用相同分区与层级。复算时逐步核对
保存的垫块插值行和面积，进入与开离也按采样压力及试应力历程计算。以 Y
表示原始 yz，平板材料坐标中的投影位置为 NY−试应力/kₜ，再加返回剪应力
除以 kₜ 得到传热滑移锚点。热格端点间的活动轨迹仍按弦段近似。两体均
热胀并核对各节点[局部热账](shoe_strip_transfer.md)。

With sampled normals in both runs and platen expansion 1 µ/K, refreshing
the partner changes compression from 3.07452 to 3.06574 N and work from
13.1421 to 13.1557 nJ. The coldest platen node warms by 71.38 µK relative
to the fixed pairing run. All sampled paths have thermal coverage and
maximum nodal residual below 4e−17 J. Neither result bounds errors from
unsampled contact, time stepping, or the thin sheet approximation.

两例均采样法向，平板热胀系数 1 µ/K。更新配对后压紧力由 3.07452 降至
3.06574 N，摩擦功由 13.1421 增至 13.1557 nJ，平板最低温节点比固定
配对高 71.38 µK。热轨迹采样均获覆盖，各节点残差小于 4e−17 J。
未界定漏采接触、时间步与薄板近似误差。

## Footprint after sliding · 滑移后面域

In `python -Werror -m benchmarks.shoe_strip_partner`, inspect clipped
at each equilibrium. Use `os_physics.contact_partner.normal` with current
xyz including clearance and positive yz winding on both sides. Intersect
the projected triangles, multiply common areas by reference/current
shoe area on each parent, then clip to positive x penetration. Integrate
the linear pressure times both sets of linear shapes by the consistent
triangle mass matrix. The result checks the saved states without changing
them. Run `python -Werror -m unittest test_contact_partner_normal` for
a stretched ramp with analytic load and centre of pressure.

运行上述 shoe_strip_partner，逐个平衡态查看 clipped。调用 normal 时输入
已含间隙的现态 xyz，两面在 yz 都取正向。投影三角形相交后，按垫块
母三角形参考面积与现态投影面积之比换算，再裁至 x 向压入为正的区域。
用一致三角形质量矩阵对线性压力和两边线性形函数乘积积分。仅核对已保存
状态。test_contact_partner_normal 用拉伸后斜坡压力的解析合力与压力中心验证。

All 168 points have partners at the final state, yet 0.028770 mm²
of the 100 mm² shoe lies outside. Sampled minus integrated compression
is −5.333 mN. At 672 points it is −5.359 mN on that run's own state.
The 12-point crossing control misses by +2.394 N on return. These synthetic
results leave shear, heating and the response to rebalancing unresolved.

末态 168 点均能配对，100 mm² 垫块仍有 0.028770 mm² 越界。采样压紧力减
积分值为 −5.333 mN。672 点在自身末态为 −5.359 mN。12 点跨面对照回程
误差达 +2.394 N。合成对照仍待核对剪力、热量与重新平衡的影响。

## Rebalance the overlap · 相交区重新平衡

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_clipped
python -Werror -m unittest test_shoe_strip_partner
```

For the updated-partner runs, add clip_partner=True to stroke or path.
At every iterate replace **both** normal load vectors with the projected
integrals. Keep sampled pressure for shear history and heat. Compare
the norm of total shear against µ times the integrated compression.
A negative cap_margin_N sets resultant_cap_exceeded even if the algebraic
equilibrium and thermal iteration converge. A positive margin checks
only this necessary condition. No force rescaling is applied.

在更新配对的 stroke 或 path 中增设 clip_partner=True，每次迭代将两边
法向载荷同时换为投影积分，剪力历史和传热仍用采样压力。以摩擦系数乘
积分压紧力减去剪力合量的模得 cap_margin_N。即使代数平衡与温升迭代
收敛，负值仍标记 resultant_cap_exceeded。正值只通过该必要条件。
不对力进行缩放。

For the 168-point synthetic run without thermal loads, final compression
is 2.49254 N by sampling, 2.49788 N by integrating that saved state and
2.49666 N after rebalancing. With thermal expansion it changes from
3.06574 to 3.07556 N after rebalancing and the coldest platen node gains
24.70 µK. The sparse 12-point crossing control violates the
resultant bound by **1.442 N** at maximum shift despite action and reaction
balancing. Reject this mixed rule for that control. Resolving the shear
and history over the changing active area remains open.

168 点无热合成末态压紧力采样为 2.49254 N，固定该状态积分得 2.49788 N，
重新平衡后为 2.49666 N。含热胀时重平衡使压紧力从 3.06574 变为
3.07556 N，平板最低温节点升高 24.70 µK。12 点稀疏跨面对照虽满足
作用反作用，最大横移处剪力合量却超限 **1.442 N**。该例拒用此混合
积分规则，变化承压区的剪力与历史积分仍待解。

## Recoverable shear history · 可恢复的剪切历史

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_history
python -Werror -m unittest test_shoe_partner_history
```

Freeze the 12-point failed equilibrium above. For each shoe triangle
map the platen triangles at every saved endpoint into the shoe reference
chart. Intersect those partitions successively and cut by final positive
pressure. Each remaining triangle has a known partner map per state.
Integrate its final pressure analytically. Reconstruct shear on nested
degree-two rules by playing the saved kinematics from the first state.
On the omitted area take the full final pressure integral minus that of
the common domain. Multiplication by µ bounds the norm of its unknown
shear contribution under the local Coulomb law.

冻结上面的 12 点失败解。逐个垫块三角形将各保存时刻的平板三角形反映射到
垫块参考图，依次求交，再裁出末态正压区。每个剩余三角形逐态配对映射
已知。解析积分末态压力，在嵌套细分的二次积分点上从初态回放剪切。
以完整末态压力积分减去共同域积分，再乘摩擦系数，即得局部库仑律下
历史缺失区的剪力贡献模上界。

At maximum shift the sampled y force was 9.77734 N. The common history
gives 8.33562 N with 960 points and missing cap about 0.19 µN. On return
the corresponding values are −8.26380 N and −7.72774 N with 1200 points.
Here 0.17414 mm² of active area has missing history, allowing up to
0.06139 N. The cap only covers this omission. It excludes quadrature
error, roundoff, events between endpoints and mechanical re-equilibration.
The analytic control shifts a unit square by one fifth and back.

最大横移时原采样 y 力为 9.77734 N，960 点共同历程给出 8.33562 N，
缺失贡献上界约 0.19 µN。回程分别为 −8.26380 N 和 −7.72774 N
（1200 点）。此时 0.17414 mm² 承压区缺少历史，最多贡献 0.06139 N。
该上界仅计缺失项，未计积分误差、舍入、步间事件和重新平衡。另用单位
正方形平移边长的五分之一再回程作解析核对。

## Between saved partners · 两次配对之间

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_events
python -Werror -m unittest test_partner_crossings
```

Use `os_physics.contact_partner.crossings` for one projected shoe point.
Move the point and platen vertices linearly in xyz over a positive
duration in seconds, including clearance in the platen coordinates.
Require an injective yz chart throughout. Signed barycentric numerators
are quadratic in time. Multiplying each by its vertex depth difference
and summing gives a cubic penetration numerator. Split at the real roots
in the step and report face and contact on each open interval. The
routine rejects an intermediate nonpositive orientation. Floating roots
can miss nearly multiple events. Isolated touches have zero duration.

对单个垫块投影点调用 crossings。给出以秒计的正时长，点和含间隙的
平板顶点在 xyz 中线性运动。要求 yz 图始终一一映射。重心坐标分子为
时间二次式，分别乘顶点深度差求和得到压入量的三次分子。在步内实根
处分割，给出各开区间的面号与接触状态。中间发生方向退化会拒绝。
浮点求根可能遗漏近重根，孤立相切时长为零。

Assign 1 ms per leg to the frozen 12-point failed control. Each leg
shows six face changes. Three loaded points change face on the outward
leg at about 209.60, 276.89 and 530.89 µs. The sampled contact durations
agree with affine pressure here. An analytic counterexample uses
0.2−t(0.75−0.6t) over unit normalized time, positive at both ends
and negative between the roots. The tests realize this as either chart
exit or opening. These timings do not correct the failed shear balance.

冻结 12 点失败对照，假设每程 1 ms。每程六点换面，去程三个承压点
约在 209.60、276.89 和 530.89 µs 换面。本例采样接触时长与线性
压力一致。解析反例用归一化时间上的 0.2−t(0.75−0.6t)，两端为正、
两根之间为负。测试分别构造成出界与开离。时刻核对未修复剪力失衡。

## Pressure impulse · 压力冲量

The same events command now compares impulse_N_s to affine_pressure_N_s.
Call `os_physics.contact_partner.impulse` for one point with normal
stiffness in Pa/m. Multiply the result in Pa·s by reference area in m².
Inspect outside_s separately. The two 1 ms legs above give 0.0451158424
and 0.0451018969 N·s. These are 1.0190 and 1.0215 µN·s below the endpoint
pressure estimates despite equal sampled contact durations.

同一事件命令对比 impulse_N_s 与 affine_pressure_N_s。单点调用 impulse，
输入法向刚度 Pa/m。结果 Pa·s 乘以参考面积 m²，另查越界时间 outside_s。
上述两程各 1 ms，冲量分别为 0.0451158424、0.0451018969 N·s，虽采样
接触时长相同，仍比端点压力估计低 1.0190、1.0215 µN·s。

On one active interval let depth equal P/D with cubic P ≥ 0 and
quadratic D > 0. Find extrema l,h of D at the endpoints and any
interior vertex. For c=(l+h)/2 and e=1−D/c, approximate 1/D by
(1+e+…+eⁿ⁻¹)/c. The remainder eⁿ/D is bounded in magnitude by
((h−l)/(h+l))ⁿ/l. Multiply by the integral of P and the stiffness to
obtain the reported radius. The product polynomial has degree at most
2n+1 so n+1 Gauss points suffice in exact arithmetic. Four terms here
give radii below 2e−23 N·s, smaller than ordinary rounding error.
These radii exclude rounding, event locations, space and motion
interpolation errors. Tests include a variable area giving log(2).

在承压区间将压入写为 P/D，P 为非负三次式，D 为正二次式。检查端点与
区间内顶点得 D 的最小、最大值 l、h。令 c=(l+h)/2、e=1−D/c，取
(1+e+…+eⁿ⁻¹)/c 近似倒数，余项 eⁿ/D 的绝对值不超过
((h−l)/(h+l))ⁿ/l。乘 P 的积分及刚度即得所报半径。乘积多项式至多
2n+1 次，精确算术下 n+1 点高斯求积足够。本例四项半径小于
2e−23 N·s，比普通舍入误差还小。未计舍入、事件位置、空间及运动插值
误差。测试含变面积对数积分 log(2)。

## Work between partner changes · 换面间摩擦功

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_motion
python -Werror -m unittest test_shoe_partner_motion
```

Use the same failed 12-point states. Keep the saved trials and pressures.
Within each step move all vertices linearly, split at partner changes
and opening or closure events and sample each piece in 2k equal intervals.
Reproject each new point, then replay affine pressure and trial increments
on those intervals. An interior exit rejects work reconstruction because
the release law at an edge is unspecified. An independent flat stroke
crosses the diagonal and gives cap times travel beyond the elastic limit.

沿用失败的 12 点状态，保留保存点的试应力和压力。在步内线性移动各顶点，
按换面与开闭时刻分段，各段等分为 2k 个小区间。在新增点重新投影，
按区间线性压力与试应力增量回放。步内越界因缺少边缘释放律而拒绝重算功。
平面跨对角线解析对照得摩擦上限乘超出弹性限的行程。

| k | Outward change 去程变化 (nJ) | Return change 回程变化 (nJ) |
| --- | --- | --- |
| 1 | −3.0330 | −3.0409 |
| 2 | −3.7908 | −3.8008 |
| 4 | −3.9797 | −3.9903 |
| 8 | −4.0267 | −4.0375 |

Changes are relative to the endpoint work of 174.262 and 173.963 µJ.
The return shear resultant still exceeds the limit by 0.475 N.
Temporal refinement alone leaves the spatial failure and the need for
mechanical rebalancing unresolved.

以端点功 174.262、173.963 µJ 为基准。回程剪力合量仍超限 0.475 N。
单独加密时间未解空间失效与力学重平衡。

## What leaves at the edge? · 移出边缘时的储能

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_edge
python -Werror -m unittest test_contact_edge
```

Call os_physics.contact_edge.storage with the two current xyz states
and shoe reference yz. Assume affine vertex motion and injective yz
charts. At each time use the directed platen boundary, with interior
to the left. The signed swept area rate is the 2D cross product of
the edge vector with platen velocity minus interpolated shoe velocity,
times reference/current shoe area. A positive sign marks exit.
Split by projected shoe triangle, sign and penetration. Two Gauss
points integrate the linear rate times squared positive penetration
along each piece. Time quadrature remains approximate. Count repeat
events anew. On the covered side integrate p²/(2kₙ) and the shear
storage ceiling (µp)²/(2kₜ) separately.

输入两态现时 xyz 和垫块参考 yz，假定顶点线性运动、投影一一对应。
按平板边界内侧在左的方向，边向量叉乘平板速度减垫块插值速度，
乘垫块参考与现态面积比即有符号扫面积速率，正号表示离开。按垫块投影
三角形、速率符号及压入分段，沿边两点高斯积分线性速率乘正压入平方。
时间方向仍为数值求积，重复进出逐次计数。分别积分覆盖侧法向储能
p²/(2kₙ) 和切向储能上限 (µp)²/(2kₜ)。

In the frozen 12-point failure, order eight gives 0.174204 mm² of
loaded exit outward and 0.174172 mm² of loaded entry on return.
The outgoing normal storage and shear ceiling are 60.522 and 12.104 nJ.
Each leg's signed swept area matches the change in uncovered area
within 2e−20 m². This does not establish an energy error bound.
Edge storage is unassigned. The fraction converted to heat is unknown.

冻结 12 点失败解，八阶时间规则下去程承压离开 0.174204 mm²，回程承压
进入 0.174172 mm²。去程移出法向储能与切向上限为 60.522、12.104 nJ。
每程有符号扫面积与未覆盖面积变化相差小于 2e−20 m²，不能据此推断
能量误差界。边缘储能未分配，转热比例未知。

## Can reentry explain the excess? · 重入能解释剪力超限吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_reentry
python -Werror -m unittest test_partner_reentry
```

Keep the failed 12-point geometry frozen. All twelve sampled paths stay
on the platen on both legs. At return their positive pressures times
area and µ sum to 8.263812800 N, while the clipped integral gives
7.789139246 N. The norm of their reprojected resultant falls only
0.000000148 N below the sampled cap. Thus the 0.474673406 N excess
comes from integrating shear and normal force on different rules.
On the missing-history part of the final footprint alone, the triangle
inequality limits the difference between any two admissible shear
histories to twice its cap, 0.122775529 N. This cannot span the excess
with motion and the remaining contribution fixed.

冻结失败的 12 点几何。十二条采样轨迹两程均未出界。回程末采样正压乘
面积和摩擦系数求和为 8.263812800 N，裁切积分得 7.789139246 N。
重投影剪力合量的模仅比采样上限小 0.000000148 N。故 0.474673406 N
超限来自剪力与法向力采用不同积分规则。固定运动和其余贡献，按三角
不等式，末态面域缺失历史部分任意两种可行剪力历史的合量差至多为
该区上限两倍 0.122775529 N，无法覆盖上述差距。

At shoe reference (y,z)=(10 µm,5 mm), outside the sample set, the point
leaves at 624.313 µs outward and returns at 375.686 µs into the next leg.
It leaves with shear (374308,745) Pa and 0.070054 J/m² tangential storage.
Compare resetting the spring at entry with carrying the exit shear and
projecting it onto the new Coulomb disk. With eight subdivisions on each
covered portion, both end near (−353121,−535) Pa yet the work per area
after reentry is 4.34182 versus 4.20208 J/m². The hypotheses exclude
release and reattachment heat. Neither is a measured law. A translating
unit square tests the extra unloading travel analytically.

另取非采样垫块参考点 (y,z)=(10 µm,5 mm)。去程 624.313 µs 移出，
回程 375.686 µs 重入。移出剪应力 (374308,745) Pa，切向储能
0.070054 J/m²。重入时分别清零或继承原剪力并投影到当前库仑圆盘。
覆盖段各八等分，末剪应力均近 (−353121,−535) Pa，重入后单位面积功
却分别为 4.34182、4.20208 J/m²。两种假设均未计释放与重新贴合热，
无实测依据。平移单位正方形提供额外卸载行程的解析对照。

## Rebalance shear on the common footprint · 共同覆盖区剪力重平衡

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_resident
python -Werror -m unittest test_partner_resident
```

On a clipped-partner stroke set resident_level to zero or higher. At
each equilibrium iteration rebuild the common footprint of the current
trial geometry with all previous saved states. Clip by current pressure.
Replay the shear law at each new material sample. Use the shoe and
current partner shapes to distribute equal and opposite shear. Pressure
is linear on each patch so the degree-two rule integrates its resultant
exactly for that discrete chart. The remaining area retains normal load
with zero shear as an explicit sensitivity case. Read omitted_cap_N
for the local Coulomb budget left out of this force evaluation.

在裁切配对的 stroke 设置非负 resident_level。每轮平衡以试探几何与全部
前序保存状态重建共同覆盖区，按当前正压裁切。在新材料积分点逐一回放
剪切律，两侧反向力分别按垫块与当前配对形函数分配。每片压力为线性，
二次规则精确积分该离散图上的压紧合力。其余面积保留正压、剪力取零
作为显式敏感性工况。omitted_cap_N 给出该次力计算未计入的库仑额度。

With 348 points on return the compression is 38.99759 N and y force
−7.73795 N. The resultant margin is 0.06155863 N, of which 0.06155846 N
corresponds to omitted history. Neither this margin nor the 87-point
comparison certifies accuracy. The original 12 points remain diagnostic.
Replaying their heat as if they were the new force rule is rejected.
Interior exits between covered saves and the response to actual reentry
shear remain unresolved.

回程 348 点得压紧力 38.99759 N、y 力 −7.73795 N。合量余量
0.06155863 N，其中 0.06155846 N 对应缺失历史。余量及 87 点对照均
不足以确认精度。原 12 点仅供诊断，拒绝将原采样热量当作新规则结果。
两覆盖保存点间的移出以及实际重入剪力反馈仍未决。

## Replay an interior exit and return · 回放步内移出及返回

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_contact_trace test_partner_crossings test_partner_reentry test_shoe_partner_motion
python -Werror -m benchmarks.shoe_partner_reentry
```

Use `os_physics.contact_trace.trace` with the platen's reference yz,
triangles, current xyz at all saves, current shoe point xyz at those
saves (include clearance), shoe reference yz, normal and tangential
stiffnesses (Pa/m), µ and explicit reentry="carried" or "reset".
Each affine leg splits at partner, edge and contact events. A residual
reducing Newton correction improves floating roots on stretched
polynomials. Near tangencies may still be missed. Follow the projected
initial mismatch with 2×steps chords per active span. The initial
projection is a preload and outside travel contributes no slip.
Separate edge storage per area from covered friction work. The platen
weights assign that work by mean endpoint shapes on each chord, before
any heat split. This is a quadrature approximation.

给定平板参考 yz、三角形、各态两侧现时 xyz（垫块仅一个点，含间隙）、
垫块参考 yz、法切向刚度及摩擦系数。明确选择重入时继承并投影或清零。
顶点分段线性运动，按换面、进出和开闭分段，各承压段再取 2×steps 条弦。
多项式求根用降低残差的牛顿校正，近切事件仍可能遗漏。初始错位按预载
处理，面外不累计滑移，边缘储能单列。各弦耗散按两端平板形函数平均值
近似分配，尚未指定转热比例。

In test_inside_step at steps=4, both saves are loaded but
0.2−t(0.75−0.6t) is negative between fractions 0.385643 and 0.864357.
Reset and carry give 0.0158385 and 0.0159612 J/m². Both obey work =
0.04 Pa × slip for this synthetic constant cap. No measured edge law.

该合成算例两端均承压，中间却出界。取 steps=4 时清零和继承所得单位
面积耗散见上，两者均满足恒定剪力限值乘滑移。重入规律未经实测。

### Check the last chart interval / 核对末段配对覆盖

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_grazing test_partner_work test_partner_crossings
python -Werror -m benchmarks.shoe_partner_grazing
python -Werror -m benchmarks.shoe_partner_grazing --phases 0 1
```

Freeze both elastic displacements at zero. Build the synthetic charts
separately at 0, 10 and 20 µm prescribed shift. The force replay would
raise `current interior sample outside moving chart` on the first
disagreement. The diagnostic checks **all** final active quadrature
points against the last interval of the moving chart. It retains each
shoe reference position, spatial platen shape, area, Coulomb cap and
fraction of the last step spent in the final uncovered interval.

两面弹性位移固定为零，在规定平移 0、10、20 µm 处独立建立合成坐标图。
力学回放遇到首个覆盖冲突即报错。此处对末态全部受压积分点检查运动配对
最后一段，保留冲突点的垫块参考坐标、平板形函数、面积、库仑上限及最后
一个未覆盖区间占末步的比例。

For three saves with Python 3.12.14 and NumPy 2.6.0 or 2.3.5,
21 of 84 active points disagree. They carry about 7.848e−24 m²
out of 5.999875e−5 m² and 5.492e−18 N of sampled shear capacity.
The first spatial shape has minimum −2.03e−17. With Python 3.13.5
and NumPy 2.2.4 there are 63 active points and no such disagreement.
These are different numerical stacks. The count depends on clipping
and the time partition near an edge. The cap estimates only those
sampled contributions. It does not validate dropping an area, certify
event times or constrain the response after mechanical correction.

三存点在 Python 3.12.14、NumPy 2.6.0 或 2.3.5 下均有 84 点中 21 点
冲突。总受压面积 5.999875e−5 m²，其中冲突点约占 7.848e−24 m²，
采样剪力上限合计 5.492e−18 N。首个冲突点形函数最小值 −2.03e−17。
Python 3.13.5、NumPy 2.2.4 则为 63 点且无此冲突。数值栈同时变化。
边缘处的裁切和时间分段影响计数。该上限仅针对这些采样贡献，不能据此
舍弃区域、确认事件时刻或限定重平衡后的响应。

For each conflict inspect `endpoint`. Use rational orientation tests
against every saved triangle in the binary endpoint geometry. Test
the floating query point itself (stored), then rebuild the query
from the saved shoe triangle and exact ratios of each quadrature
weight to their sum (normalized). A point on any shared edge can
read on_edge. For NumPy 2.3.5 all 21 conflicts are outside under
both tests. Omitting the intermediate save gives 9 conflicts in 48
points, also outside under both tests. Spatial clipping already
admits exterior points in this representation. Refining time roots
alone cannot turn these endpoints into interior points. This does
not establish exact geometry before clipping or earlier events.

逐个冲突点查看 endpoint。以存储的二进制末态几何为准，对所有三角形
用有理数判向。先查实际浮点查询坐标 stored，再用保存的垫块三角形、
积分点各重心权重与其总和的精确比值重建 normalized。内部共边也可能
记为 on_edge。NumPy 2.3.5 的 21 点在两种检查下都落在外部，省略
中点则 48 点中 9 点冲突，也全在外部。按此表示，空间裁切已经纳入
外点，单独细化时间求根无法让这些末态点进入内部。未证明裁切前的精确
几何或先前事件。

## Include returning shear in equilibrium · 重入剪力参与平衡

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_full
python -Werror -m unittest test_partner_full test_partner_resident test_shoe_partner_history test_contact_trace
```

Set resident_level and reentry="reset" or "carried" on the clipped
moving-partner stroke. Every iteration splits the current positive
contact triangles at previous platen boundary lines in the shoe chart.
Trace through all affine legs at each new quadrature point, with
2×trace_steps chords per active interval. entry_cap_N sums the current
µp times area at samples that entered at least once, including those
initially outside. Interior partner changes are resolved in time at
samples. Spatial quadrature can miss narrow slip or reentry bands.
The original diagnostic rule must still stay on the platen.

在裁切配对平衡中设置 resident_level 和重入规律。每轮迭代在垫块参考域
按历次平板边界直线切分现态正压三角形，重新采点，逐段回放。每个承压
时段取 2×trace_steps 条弦。entry_cap_N 汇总至少进入过一次的采样点现态
剪力额度，含初始在域外的点。换面时刻按点求解。空间求积仍可能漏掉
滑移或重入窄带。保留原诊断点不可越界的要求。

The translating unit square at kₜ=1 Pa/m and cap 0.2 Pa reaches
first yield after 0.2 m. On return, resetting gives −y Pa on the
0<y<0.2 m strip and zero elsewhere. Integrating yields −0.02 N,
with first moment −0.00266667 N m. Carrying gives zero everywhere.

平移单位正方形在平移 0.2 m 时刚好屈服。回程清零假设仅在重入条带上
有 −y Pa 剪应力，合力 −0.02 N。继承假设各点回到零剪应力。

On the synthetic rocking return both choices give 38.99045945 N
compression and −7.79808400 N y force. Of 183 active samples, 117
entered with a final combined cap of 0.06154343 N. The resultant
margin falls to 0.177 µN. Nodal free residuals stay below 1e−10 N.
This also changes path interpolation and quadrature from the
common-footprint calculation. Similar end loads leave the work open.

合成摇摆回程两种假设都得到压紧力 38.99045945 N、y 力 −7.79808400 N。
183 个承压样点中 117 个曾进入，末态合计额度 0.06154343 N。合量余量降到
0.177 µN，自由节点残差低于 1e−10 N。相较共同覆盖区，路径插值和积分
规则也改变了。末态力相近仍不能判定耗散。

## Where was work done? · 耗散发生在哪里？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_work
python -Werror -m unittest test_partner_work test_partner_full test_contact_trace
```

Call `sources(rows[:j+1], share=.5)` for leg j (first leg j=1).
Extend the force samples on the current positive overlap by the
nonpositive overlap and by the uncovered part of the shoe. Split
these regions at previous boundary lines too. Replay every path from
the preload, count only the last leg. by_end_J groups work by where
the material finished. mean_slip_m averages accumulated plastic travel
over the reference area. For unit heat conversion, shoe_J and platen_J
are nodal sources after splitting work. Each surface uses its own
material coordinates. edge_storage_J lists tangential energy carried
across edges separately. The heat from detachment is unknown.

第 j 程传入前 j+1 个状态。在当前承压积分点之外补齐当前非承压覆盖区
与域外区，也按历次边界切分。逐点从预载回放，只累计末程。按终点状态
分类汇总耗散，按参考面积平均累计塑性滑移距离。假定摩擦耗散全转热，
按分配比例分别输出两侧材料节点热源。边缘切向储能单列，脱离热未知。

On the synthetic rocking stroke, points that end open or outside
contribute 0.58017 and 0.65414 µJ of the 151.76749 µJ outward loss.
The return loss is 149.93678 µJ after reset and 149.91274 µJ after
carry, despite practically identical end forces. Mean return slip
is 8.22196 versus 8.22131 µm. The carried entry storage is 12.055 nJ.
These numbers still depend on the quadrature. unresolved_cap_N
reports any final shear budget where a clipped active sample finishes
off-chart in the temporal reconstruction. Such an inconsistency still
blocks equilibrium. This budget does not bound work errors.

合成去程共耗散 151.76749 µJ，其中末态开离、域外点贡献 0.58017 和
0.65414 µJ。尽管末力极接近，清零与继承的回程耗散分别为 149.93678、
149.91274 µJ，平均滑移 8.22196 和 8.22131 µm。继承时带入切向储能
12.055 nJ。结果依赖积分规则。若裁切承压样点按时间重建在终点出界，
单列其末态剪力额度，平衡计算仍拒绝此类冲突。该额度不能约束功误差。

## Contact exchange from moving pairs · 移动配对下的接触换热

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_temperature test_partner_work test_partner_full test_contact_trace
python -Werror -m benchmarks.shoe_partner_temperature
```

Compare two pressure-weighted temperature jump forms. With `exchange`,
follow the work samples in time, using three Gauss times per active
segment. With `clipped`, integrate on the current positive footprint at
each of twelve Gauss times per leg. The pressure times two P1 shapes
is cubic, integrated with a degree-four spatial rule. On the translating
square, the mean normal load is 90 N and the shoe first moment about
y=0 is 0.493333 N m. On the rocking example, the material samples
give 39.42615 and 39.04905 N. Clipping gives 39.84052 and 39.83993 N.
At 24 times these become 39.84047 and 39.83988 N. Neither fixes the
friction quadrature.

按压强加权温差组装换热。第一种在功积分点上按承压段各取三个高斯时刻。
第二种每程取十二个高斯时刻，各时刻现裁切正压区，用四次精度面积规则
积分压强与两个形函数的乘积。平移方块的平均压紧力和一阶矩有解析对照。
合成摇摆两程的数值见上。两法都未消除摩擦耗散求积误差。

The insulated shoe (20×10×10 mm) and 1 mm sheet both use
10 W/(m K) and 1 MJ/(m³ K). Map the face nodes by position,
including the different ordering. Start at zero rise. Split friction
equally and take one backward Euler step per 1 ms leg, using the mean
conductance at 0.01 W/(K N). Each array lists shoe nodes then sheet
nodes in their own reported order. Outward heat is positive.
Temperatures do not feed back to mechanics here.

绝热垫块及薄板的导热率与体热容见上。按位置匹配异序节点。从零温升
开始，摩擦热等分，每程 1 ms 取一个后向欧拉步，使用平均接触热导。
局部热账先列垫块再列平板，各自对应所报坐标。向外为正。温升未反馈
到本例力学求解。

After reset, the return transfer into the shoe is 0.78421 versus
0.79540 µJ. The final sheet peak changes from 3.225273 to 3.225065 mK.
Both local balances close within 1e−18 J at each node. Closure is
compatible with a 0.79 N difference in mean load.

清零时回程流入垫块 0.78421 和 0.79540 µJ。平板末态节点最高温升从
3.225273 变为 3.225065 mK。两者逐点热账残差均在 1e−18 J 以内，
平均力仍差约 0.79 N。

## Yield lines on a translating square · 平移方块的屈服线

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_partner_yield
python -Werror -m unittest test_partner_yield test_partner_work
```

At constant pressure 1 Pa and friction limit c=0.2 Pa, translate the
unit square by s=0.2 m and back. Let d=c/kₜ=0.02 m. For 0<y<s,
an exiting point travels y before exit. Its outward slip is (y−d)₊.
On return it slips (y−d)₊ after reset or (y−2d)₊ after carry.
Always-covered points use (s−d)₊ out and (s−2d)₊ back. Multiply
each by c and integrate over the reference area. The exact outward
work is 0.03204 J. Return work is 0.02884 or 0.02816 J.

恒压方块沿 y 平移再返回。移出点去程只走到边缘，行程为 y。
首次加载扣除弹性行程 d，反向时继承应力需扣除 2d，清零只扣 d。
未移出点始终走完 s。将上述各段滑移乘剪力限值并按面积积分，得到
解析去程 0.03204 J，清零与继承回程分别为 0.02884 和 0.02816 J。

The unrefined return rule underestimates these by 40 and 71.11 µJ.
Splitting at the analytic yield lines reduces both discrepancies below
1e−15 J. This uses known motion and straight yield lines. It gives
no bound for the rocking example. Preserve the tiny unresolved_cap_N
at the edge where temporal and spatial classifications differ.

粗规则回程分别低估 40 和 71.11 µJ。沿解析屈服线切分后，两者偏差
均小于 1e−15 J。此例的路径和屈服直线已知，不能约束摇摆算例误差。
边缘时空分类冲突对应的微小未决剪力额度仍保留。

## Expand both bodies after reentry · 重入后的双面热胀

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_feedback test_partner_temperature test_partner_work test_partner_full test_contact_trace test_shoe_strip_partner
python -Werror -m benchmarks.shoe_partner_feedback
```

Repeat both legs with the previous temperature history imposed on
the shoe and backing. The shoe expands along x at 20 µm/(m K).
The platen expands isotropically at 10 µm/(m K) by default, with
a single sheet through the thickness. Use `cycle(alpha_per_K=0.)`
to suppress platen expansion while retaining the thermal contact.
Use `share` for the fraction entering the shoe. Refine pressure
exchange in time with clip_order, or supply None for moving samples.

按上一轮的两侧温升历程重新求解两程。垫块沿 x 热胀系数为 20 µm/(m K)，
默认平板各向同性为 10 µm/(m K)，厚度方向温升均匀。平板热胀系数置零
可单独关闭平板热胀。share 为进入垫块的摩擦热比例。clip_order 调整逐时
裁切的时间积分阶数，None 则采用移动样点。

Only free displacements initialize each equilibrium iteration. The
current preload and all friction states are recomputed. Compare both
thermal updates with tolerance_K. The last force and work are evaluated
at the input of the last pass. Deltas are relative to the cold pass.
A small update tests iteration consistency on this discretization.

仅将自由位移用于初猜，重新计算预载和摩擦状态。两侧最大温升改变量
都要与 tolerance_K 比较。末次力和耗散对应末轮输入温升。差值相对于
冷态首轮。小改变量只检验本离散下的迭代一致性。

With carry, equal heat split and twelve Gauss times, the largest
temperature update is 3.225 mK, 0.230 µK and 14.10 pK over three
passes. Relative to the cold solve, final compression increases
by 6.67677 mN and outward and return work increase by 6.73004 and
19.32984 nJ. Spatial and thermal step errors remain open.

继承历史、等分热量、十二个高斯时刻时，三轮最大温升改变量为
3.225 mK、0.230 µK 和 14.10 pK。相比冷态，末端压紧力增加
6.67677 mN，两程耗散增加 6.73004 和 19.32984 nJ。空间和热步长
误差尚未解决。

## Freeze the heat inputs · 固定热输入

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_steps test_partner_temperature test_partner_work
python -Werror -m benchmarks.shoe_partner_steps
```

Keep the cold carried path, one nodal heat vector per leg distributed
uniformly over time and the twelve-time mean exchange matrix. Integrate
temperatures and their time means together by an augmented matrix
exponential. Including the mean gives the integrated exchange without
inverting the insulated conduction operator. The two-node test checks
the common and difference modes analytically.

固定冷态继承路径，每程节点热量按时间均匀施加，使用十二时刻平均换热矩阵。
用增广矩阵指数同时求温升与时间均值，可在绝热导热矩阵奇异时计算累计换热。
双节点解析对照分别核对同相和差分模态。

With one backward Euler step per leg the final sheet peak is
3.224726 mK versus 3.234969 mK by exponential. Cumulative transfer
into the shoe is 1.195862 versus 0.801681 µJ. With 1, 2, 4 and 8
steps per leg the maximum final nodal discrepancies are 10.243,
5.134, 2.570 and 1.286 µK. All local energy residuals stay below
1e−18 J. This comparison excludes within-leg changes in heat release,
pairing and conductance, and does not recouple expansion.

每程一个后向欧拉步，平板末态最高温升 3.224726 mK，矩阵指数为
3.234969 mK。累计流入垫块分别为 1.195862、0.801681 µJ。逐次加倍
步数的末态最大节点差见上。逐点热账残差均小于 1e−18 J。未计程内热源、
配对与热导变化，未重新耦合热胀。

## Vary the heat rate and contact independently · 独立改变热源与接触时序

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_contact_trace test_partner_work test_partner_steps test_shear_ramp test_partner_temperature
python -Werror -m benchmarks.shoe_partner_variable
```

Supply `last_bins` to trace or `bins` to sources. On the final leg,
calculate cumulative friction work at bin boundaries along each trial
chord. Subtract consecutive values. For entry from zero cap the
cumulative fraction is the square of the chord fraction. Otherwise
advance from the initial shear to the interior cut. Reject reversals
in cumulative loss larger than 1e−9 of that chord's work, clipping
smaller glitches. Keep each chord's mean platen shape fixed so the
nodal heat totals stay the same. This does not resolve motion within
each chord in the spatial source weights.

指定末程等时分段数。各试剪弦上按分段边界求累计耗散再作差。零压进入时
累计比例为弦时间比例的平方，否则从弦首剪力推进至切点。累计功逆转超过
该弦总功的 1e−9 则拒绝，更小的回落作截断。保留弦均平板形函数，维持
节点总热源。弦内移动尚未反映在热源空间权重上。

Use four Gauss times per bin to integrate the clipped exchange form.
For each bin count, compare four exponential advances with the same
integrated matrices and heat vectors. Either quantity can be replaced
by its mean over the leg. The friction limits and the
mechanical trajectory stay fixed throughout the comparison.

每个等时段取四个高斯时刻，裁切后计算换热。相同分段数下四种推进均用
矩阵指数，热源和换热矩阵分别可换为全程均值，累计量不变。摩擦限历程
与力学路径固定。

At eight bins per leg, cumulative transfer into the shoe is 801.680 nJ
for both means, 790.301 with varying friction power alone, 801.790
with varying conductance alone and 790.351 with both varying.
The last case changes from 794.799 to 791.810 to 790.351 nJ at
2, 4 and 8 bins. The largest change in total heat per node is below
3e−20 J. These are synthetic cold trajectories, without recoupling.

每程八段时，两者均取平均、只改变摩擦功率、只改变热导、两者均变化，
累计流入垫块分别为 801.680、790.301、801.790 和 790.351 nJ。
末项随 2、4、8 段从 794.799 降至 791.810 再到 790.351 nJ。
各节点累计热源改变量均低于 3e−20 J。使用合成冷态路径，未重新耦合。

## Heat location along a chord · 弦内放热位置

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_contact_trace test_partner_work test_partner_steps test_partner_temperature
python -Werror -m benchmarks.shoe_partner_source --bins 8 64 128
```

For each chord segment within a time bin keep the computed nonnegative
work W fixed. Under affine motion in the material triangle, each
shape value lies between its two segment endpoint values. Multiply
their mean and half difference in magnitude by W for the centre and
radius of that node's contribution. Sum by node after the heat split.
The centres conserve work. The radii are separate component bounds
and cannot all be added as heat. This calculation excludes rounding,
event location, computed work error, departure from the chord and
spatial quadrature.

对每个等时段中的各段弦，固定其非负耗散 W。按材料三角形内仿射运动，
形函数位于该段两端值之间。两端均值和绝对半差分别乘 W 即节点分配的
中心与半径。按热分配比例逐节点累加。中心守恒，半径逐分量有效，
不可同时作为额外发热。未计舍入、事件定位、耗散计算偏差、实际轨迹
偏离弦和空间求积误差。

In the unit-square test the returning point slides from y=0.04 to
0.1 m at z=0.5 m, dissipating 0.012 J/m². Its exact mean y is 0.07 m.
At 64 bins the previous whole-chord allocation lies outside the new
interval for node 3. See `moving_platen_bins_J` and `moving_radius_J`
on the two-body source result for a prescribed split.

方块测试中回程滑移沿 y 从 0.04 到 0.1 m，z 固定为 0.5 m，耗散
0.012 J/m²。放热平均 y 坐标为 0.07 m。64 段时旧的整弦分配已超出
节点 3 的区间。双侧热源输出含按给定热分配比例计算的中心和半径。

On the cold carried path with equal heat split at eight bins the
allocation intervals still contain the old values. At 64 bins they
exclude those values at mechanical platen nodes 0 and 1 outward,
2 and 3 on return. At 128 bins all four on both legs exclude the
whole-chord allocation. On return the node 3 shift is +1.0892
± 0.4909 nJ. Node numbers here precede the sheet permutation.

冷态继承、平分摩擦热，八段仍不能排除旧分配。64 段时去程平板力学节点
0、1 和回程 2、3 的旧分配均落在区间外。128 段时两程各四个节点均在
区间外，回程节点 3 改变 +1.0892 ± 0.4909 nJ。编号在热网格重排前。

## From allocation to final temperatures · 分配误差传至末温

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_adjoint test_partner_temperature test_partner_steps
python -Werror -m benchmarks.shoe_partner_adjoint
```

For each terminal temperature, propagate the sensitivity to injected
joules backwards across the same exponential steps. Let g be this
sensitivity row on the platen and r the per-node allocation radii in
one bin. Any feasible perturbation d has |dᵢ|≤rᵢ and sum dᵢ=0. Hence
the change is bounded by Σrᵢ|gᵢ−m| for every m. A weighted median
of g with weights r minimizes this expression. Summing over bins
discards correlations across time and among material points. This
bounds spatial redistribution at fixed work within each bin. Exclude
intra-bin timing, computed work and conductance errors, roundoff,
mesh changes and thermal expansion feedback.

按相同矩阵指数步骤逆向传递末温对各段节点热源的灵敏度。每段各平板
节点的热源偏差绝对值不超过对应半径，且偏差总和为零。故从该段灵敏度
统一减去任意常数都不改变末温偏差。取以半径为权的中位数使上述界最小。
跨段求和舍弃时间与材料点之间的相关性。只约束固定各段耗散下的空间
重分配。未计段内时序、功与换热求积误差、舍入、网格和热胀反馈。

On the same cold carried path the eight-bin bounds still include
the older allocation's terminal temperatures. At 64 bins the changes
at sheet nodes 0 and 2 are +17.95 ± 10.93 and −36.03 ± 21.50 nK.
At the hottest sheet node 1, −25.07 ± 117.28 nK still spans zero.
These are sheet indices after reordering. The changes at shoe nodes
4 and 6 are below 3e−15 K in magnitude at the centre. Do not interpret
their formal sign separation as verified beyond floating arithmetic.

冷态继承路径八段仍覆盖旧分配的末温。64 段时，平板热网格节点 0 与 2
末温改变量为 +17.95 ± 10.93、−36.03 ± 21.50 nK。最热节点 1 为
−25.07 ± 117.28 nK，仍跨零。此处编号按热网格重排后计。垫块节点
4、6 中心改变量绝对值低于 3e−15 K，形式上的换号区分未经舍入界验证。

## Cumulative work at many cuts · 密集时刻的累计耗散

`os_physics.shear_ramp.loss` takes the same five positional arguments
as `advance` and returns J/m². Use it at interior bin boundaries,
where no slip distance is required. For changing positive caps it
integrates only the weighted sliding rate on the same angular segments.
If scalar quadrature reports failure it retries the joint slip and
work rule. Full chord totals still come from the original joint
calculation. Their difference from the last interior cut gives the
last bin share.

在各段内部切点用与 advance 相同的五个位置参数调用 loss，返回 J/m²。
变正值上限时只对耗散率作标量积分，沿用相同角度分段，失败后回到滑移
与耗散联合求积。完整弦耗散仍由联合求积给出。末段直接由总耗散减去
最后切点的累计耗散得到。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_contact_trace test_partner_work test_shear_ramp test_partner_temperature test_partner_adjoint
```

On the saved cold carried trajectory, terminal outputs from the two
quadrature paths differ by less than 1e−18 K across the 8- and
64-bin cases (base, centre change and both radii). This compares
numerical implementations on identical motion.

固定冷态继承路径，八段和 64 段的末温、中心偏移、两种半径在两条积分
路径间最大差低于 1e−18 K。仅核对同一运动下的数值实现。

## Bound a projected material path · 投影材料路径包络

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_contact_trace test_partner_work test_partner_steps test_partner_temperature test_partner_adjoint
python -Werror -m benchmarks.shoe_partner_adjoint --bins 8 64 --projected
```

When vertices and the shoe point move linearly, the three projected
area numerators and their sum are quadratics in normalized time.
On each chord fragment express the quadratics in the Bernstein basis.
If the denominator coefficients are positive, each shape function is
a convex combination of the corresponding three ratios. Otherwise
subdivide, rejecting unresolved denominators. Centre the bounds on the
mean of the two endpoint shapes. Only the location weights change.
The friction work is still calculated on affine trial chords.

顶点和垫块点线性运动时，投影面积分子及其和均为时间二次式。在弦与
等时段的交集上改用 Bernstein 基。若分母的三个系数为正，形函数就是
三个对应系数比的凸组合。否则二分，未能确定正性时拒绝。以两端形函数
均值作为区间中心。仅改变空间位置权重，耗散仍由仿射试剪弦计算。

The stretching triangle test integrates the rational weight
0.3/(1+t) against two constant chord powers. On the cold carried path
the changes to the centres and radii relative to affine weights are
below 6 pK at both 8 and 64 bins. The same four indices separate at
64 bins. This does not test how curved motion changes the slip law.

伸展三角形对照按两段常功率积分 0.3/(1+t)。冷态继承路径八段和
64 段相对于仿射权重的中心及半径改变量均低于 6 pK。64 段仍有相同
四个编号的旧值在区间外。尚未检验弯曲路径对滑移规律的影响。

With 256 bins and affine weights, the change at the hottest sheet
node remains unresolved at −25.086 ± 29.322 nK. Repeating with
512 bins and projected weights gives −25.084 ± 14.662 nK. Each
interval compares to the older allocations at that same bin count.
This separation excludes changes in the work itself.

256 段仿射权重下，最热平板节点的变化 −25.086 ± 29.322 nK 仍未决。
512 段投影权重下得到 −25.084 ± 14.662 nK。各自与同段数下的旧分配
比较，未计耗散量自身变化。

```sh
python -Werror -m benchmarks.shoe_partner_adjoint --bins 256
python -Werror -m benchmarks.shoe_partner_adjoint --bins 512 --projected
```

## A curved sliding path · 弯曲滑移路径

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_curve test_contact_trace
python -Werror -m benchmarks.shoe_partner_curve
```

Keep the stretching triangle. Increase pressure from 1 to 2 Pa
in one second and preload the spring to its positive limit. The
limit is 0.2(1+t) Pa, stiffness 10 Pa/m and reference y=0.3/(1+t) m
on the platen. The sliding rate is 0.3/(1+t)²−0.02 m/s. Exact travel
is 0.13 m and exact work per area is 0.06 log(2)−0.006 J/m².
For each chord the cap increment is exact. Integrating the mean cap
times the change in y gives the trapezoidal rule for 0.06/(1+t).
The maximum second derivative is 0.12, so the work error lies between
zero and 0.01h² J/m² at uniform normalized chord length h.

保持伸展三角形，一秒内压强从 1 增到 2 Pa，预载到正向摩擦限。平板材料
坐标 y 和滑移率见上。解析滑移距离 0.13 m。弦上平均摩擦限乘 y 改变量
等价于对 0.06/(1+t) 作梯形积分，其二阶导数介于 0 与 0.12 之间。
等时弦长 h 下单位面积耗散误差界为 0 到 0.01h² J/m²。

For 2, 4 and 8 chords per active span the analytic example gives
0.036500, 0.035821 and 0.035647 J/m² versus 0.035589 J/m².
Freezing the rocking return instead gives 149.912742, 149.911779
and 149.911539 µJ. Mean slip stays at 8.221309 µm. The z shear
difference from the original balance reaches −1.337 µN. This replay
does not rebalance and the analytic bound applies only to the triangle.

承压段取 2、4、8 条弦，解析例的耗散逐次接近 0.035589 J/m²。
另固定摇摆回程，耗散分别为 149.912742、149.911779 和 149.911539 µJ，
平均滑移仍为 8.221309 µm。与原平衡相比 z 剪力改变达 −1.337 µN。
仅回放，未重平衡。上述解析界仅适用于伸展三角形。

## Bound curved trial error · 曲线试剪的误差界

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_contact_path_error test_partner_curve test_contact_trace
python -Werror -m benchmarks.shoe_partner_bound
```

`os_physics.contact_path_error.bound` compares continuous Coulomb
flow to its chord-input counterpart at a single fixed material point.
Assume the same preload, event partition and edge hypothesis. The
reference chart must stay injective. The comparison includes changes
in both pressure and tangential input along the projected motion.
It excludes rounding, numerical integration error in each chord,
event-time uncertainty, equilibrium feedback and spatial quadrature.

固定单个材料点、预载、事件划分和边缘假设，比较连续库仑流动在曲线
与弦输入下的差别，含压强及切向输入变化。要求投影始终单射。未计舍入、
逐弦数值积分误差、事件时刻误差、平衡反馈和空间求积。

On [a,b], h=b−a, each component of trial B and cap C is cubic over
positive quadratic D. Subtracting its chord leaves
(t−a)(t−b)(P+Qt)/D. Let m=min D and A=max|P+Qt|/m. The maximum
deviation is bounded by h²A/4. Integrating the absolute derivative
gives the variation bound h²A/2 + h³(|Q|+A max|D′|)/(6m).
Use g for the cap deviation bound and v,w for the variation bounds
of the trial and cap differences, summing over trial components.

每项均为三次式除以正二次式 D，扣除弦后分子可提出两个端点因子。
上式取分母最小值，并对剩余一次式取端点最大绝对值，分别约束偏差和
偏差的总变差。用 g 表示摩擦限偏差界，v 和 w 表示试剪与摩擦限的
偏差总变差界，试剪按分量累加。

Write stress rate as B′−f with outward plastic flow f normal to
the disk. Its norm is at most |B′|+|C′|. Subscript h denotes the
chord calculation. Put L=|ΔB|, R=|ΔC|. For stress difference e the
normal inequalities give
(e·e)′/2 ≤ |e| |B′−B′ₕ| + g (|f|+|fₕ|).
The integrated flow sum is at most F=2(L+R)+v+w. Adding twice g
times the *remaining* integrated flow to |e|² and differentiating
its square root bounds the stress error by √(E²+2gF)+v, with E the
incoming error.

应力速率等于试剪速率减去沿圆盘外法线的塑性流动，应力误差的平方
导数由法锥不等式约束。两条路径的流动模长积分之和不超过 F。将剩余
流动积分乘以 2g 加到误差平方中，开方后求导，即得上述直接界。

For the second comparison scale the chord stress by C/Cₕ. Both
stresses now see the same disk, so the normal terms cannot enlarge
their separation. The relative cap error is at most
r=4g/(√C(a)+√C(b))² by maximizing the endpoint factor divided by
the linear cap. If both caps vanish at the ends use the direct bound.
Otherwise differentiation of the scaled stress gives an error at
most E+v+w+r(L+R). At an interior point add g to undo scaling.
Scaling agrees at the endpoints by continuity. Reentry projection
cannot increase error. An open interval on the chart resets both.

第二种比较将弦应力乘以 C/Cₕ，放到相同圆盘上。法向流动不会增大差距。
将两个端点因子之积除以线性摩擦限并求极值得到相对偏差界 r。两端摩擦限
均为零则用直接界。对缩放应力求导可得上式，弦内还需加 g 恢复原尺度。
端点用连续极限，重入投影不增大误差，面内开离则两者均清零。

Use kₜ W = ∫s·dB − Δ|s|²/2 with shear s and dissipated work per
area W. A chord contributes at most its interior stress bound times
L plus (max Cₕ + g)v to the integral discrepancy. Only the first
and last storage terms of each active span remain, each bounded by
endpoint cap times stress error. Sum absolute bounds with positive
area weights, keeping unresolved area separate.

由试剪输入功扣除切向储能变化得到耗散。弦内积分差由应力误差乘试剪
弦长及最大应力乘输入偏差总变差控制。各承压段内储能项抵消，两端各以
摩擦限乘应力误差约束。按正面积权重求和，未决面积单列。

On 393 material samples of the frozen return, the two-chord direct
work radius is 16.474 µJ. With both comparisons the radii at 2, 4,
8 and 16 chords per active span are 953.61, 248.88, 70.31 and
22.00 nJ. The last shear resultant radius is 1.429 mN (rounded
upwards). All samples resolved under the event assumptions. The
two-chord radius still exceeds the reported reset/carry difference.

固定回程 393 个材料点，每承压段两弦直接功界 16.474 µJ。结合两法后
2、4、8、16 条弦的半径为 953.61、248.88、70.31 和 22.00 nJ。
最后剪力合量半径向上取整为 1.429 mN。给定事件假设下无未决样点。
两弦的半径仍大于清零与继承的耗散差。

## Cancel unaffected paths · 抵消不受重入影响的路径

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_paired test_contact_path_error test_contact_trace
python -Werror -m benchmarks.shoe_partner_paired
```

Freeze the carried solution's vertex paths for both laws. Compute
reset minus carried on exactly the same material samples. Until a
loaded exit followed by loaded reentry, the two histories agree.
An intervening uncovered interval retains memory only for carry.
Opening on the chart clears both springs. Exclude paths where the
laws necessarily agree, then add twice the individual work radius
for each remaining point. This cancellation requires shared motion.

两种规律都冻结在继承解的顶点路径上，同材料点求清零减继承。若没有
发生承压移出后承压进入，两条历史相同。面外阶段仅继承假设保留历史，
面内开离则两者均清零。排除两者必然一致的路径，剩余点按单点功界的
两倍加权。抵消要求两种假设共用运动。

Of 393 samples, 108 may differ, representing 0.174363 mm².
With 2, 4 and 8 chords per active span the differences are
24.04066 ± 0.737, 24.04065 ± 0.225 and 24.04064 ± 0.080 nJ.
The bounds exclude event and spatial error, roundoff, per-chord
integration error and independent rebalancing.

393 点中 108 点可能不同，面积 0.174363 mm²。承压段分别取 2、4、8
条弦，得到上述差值。界未计事件和空间误差、舍入、逐弦求积误差及
两种假设各自重平衡的变化。

Subdividing each spatial triangle into four gives 431 potentially
affected points out of 1572. At two chords the difference is
24.04879 ± 0.740 nJ, compared with 24.04066 ± 0.737 nJ before
refinement. Agreement here is not a spatial error bound.

空间三角形各四分后，1572 点中 431 点可能不同。两弦差值
24.04879 ± 0.740 nJ。两档接近不构成空间误差界。

## Rebalance with time-resolved heat · 分段热输入下的再平衡

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_feedback test_partner_temperature test_partner_steps test_partner_adjoint test_contact_trace
python -Werror -m benchmarks.shoe_partner_feedback --bins 1 --order 12
python -Werror -m benchmarks.shoe_partner_feedback --bins 4 --order 4 --projected
```

Each thermal bin now receives its integrated friction work with a
constant rate and its own clipped mean conductance. Use the augmented
exponential to compute both terminal storage and integrated conduction
and exchange. In Python pass `capture={}` as a retained dictionary
to `cycle` and inspect `legs[j]["bins"][k]` for nodal energy terms
in joules. `end_K` lists temperature rises in shoe then sheet order.
`shoe_out_J` is positive out of the shoe. Mechanical motion still uses
one affine path per leg between rebalanced endpoints. The projected
case uses the centre of the allocation intervals. The coupled solve
does not propagate the radii.

各热时段按分得的耗散匀速发热，使用本段裁切平均热导。增广指数同时
得到末态储能、累计导热与界面换热。调用 cycle 时传入留存的空字典
capture，可按程和段索引查看节点热账（焦耳）。end_K 先列垫块再列平板
温升，shoe_out_J 向垫块外为正。力学仍在每程端点重平衡，程内顶点按直线
运动。投影方案取分配区间中心，未向耦合解传递半径。

```sh
python -Werror -m benchmarks.shoe_partner_feedback --bins 4 --order 4 --projected --reentry reset
```

With four projected bins per leg and four Gauss times per bin, both
reentry models reach the requested temperature update tolerance in
three passes. With carry and reset, final compression is 38.99713509
and 38.99713564 N. Return losses are 149.932067 and 149.956112 µJ.
The difference is 24.0445 nJ after independent rebalancing. The
fixed-motion radius does not transfer to this comparison. Final sheet
peaks are 3.235442 and 3.235782 mK.

每程四段，每段四个高斯时刻，用投影分配中心，两种假设均在第三轮达到
温升改变量容差。继承和清零的末态压紧力分别为 38.99713509 和
38.99713564 N，回程耗散 149.932067 和 149.956112 µJ。独立重平衡
后的差值 24.0445 nJ 不能沿用固定运动下的半径。末态平板最高温升
分别为 3.235442 和 3.235782 mK。

With carry and a single exponential step using the twelve-time
mean conductance, transfer into the shoe is 801.809 nJ versus
791.940 nJ with four projected bins. Compression decreases by
0.0262 µN between these two calculations. Changing the bin count
also changes the release weights and conductance quadrature here.

继承时，采用十二时刻平均热导的单步矩阵指数累计流入垫块 801.809 nJ，
四段投影计算为 791.940 nJ。后者压紧力降低 0.0262 µN。本次对比也改变
了放热分配和热导求积。

## Can net transfer vanish? · 净换热为零时

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_share test_partner_feedback test_partner_adjoint
python -Werror -m benchmarks.shoe_partner_share --bins 4 8
python -Werror -m benchmarks.shoe_partner_feedback --bins 4 --order 4 --projected --share .8723134332533325
```

Let q be the fraction of frictional heat injected into the shoe.
At fixed motion, bin operators do not depend on q, so all nodal
flows are affine in q. Compute the q=0 and 1 histories using
projected heat weights and interpolate the zero crossing. Include
nodes outside the contact face. A zero interval [0,1] means all
shares give zero, null means none do. Positive local exchange is
outgoing in the discrete weak form, integrated against a nodal
shape. The sum of absolute contributions is not dissipated energy.

令 q 为进入垫块的摩擦热份额。固定运动时各段算子与 q 无关，节点换热
随 q 仿射变化。以投影分配分别计算两端点，再插值求过零位置。保留
非接触面节点，[0,1] 表示任意份额均为零，null 表示无过零点。节点
正交换量表示在该形函数下积分的向外热量。绝对值求和不是耗散。

For total transfer, the insulated shoe's injected heat minus final
storage equals net exchange. At q=0 weight the terminal sensitivities
by the shoe capacities and sum before applying the zero-sum bound.
Compare the looser sum of separately weighted nodal radii.
The joint radius scales by 1−q because
the platen receives that fraction. When the endpoint signs are
separated, the two extreme straight lines bracket the zero-share
estimate. This interval includes only the projected allocation
uncertainty at fixed motion, computed work and time bins.

绝热垫块总净换热等于注入减去末储能。把 q=0 时的末温灵敏度乘节点热容
求和再用零和界，并与各节点半径加权求和比较。任意份额时再乘 1−q。若端点符号分离，则两条极端直线的过零点
夹住所求份额。该界只覆盖固定运动、各段功和时间分段下的投影分配误差。

The synthetic carried crossing gives q ≈ 0.872313433 (4 bins per leg)
and 0.872313509 (8). Allocation-only brackets are respectively
[0.87228353, 0.87234332] and [0.87229852, 0.87232850], rounded
outwards for display. At the nominal four-bin balance, nodes 1
and 5 still exchange +13.453 and −14.032 nJ, and the absolute
bin-node sum reaches 29.413 nJ. Rebalancing motion at that same
share gives +1.588 pJ net on pass three, outside the scope of
this fixed-motion calculation.

合成带历史穿越中，每程四段和八段的过零份额约为 0.872313433 与
0.872313509。仅分配误差对应的区间如上，显示时向外取整。四段名义
平衡下节点 1、5 仍有 +13.453 与 −14.032 nJ，各节点各段的绝对值
共 29.413 nJ。以同一份额重新平衡运动，第三轮净值为 +1.588 pJ，
固定运动的界不覆盖此情形。

### Local signs at the uncertain balance / 过零份额不确定时的局部方向

For each node let sᵢ be the nominal slope versus share, S the sum
of slopes and F the total flow. When endpoint signs are separated,
replace each output Fᵢ by Fᵢ − (sᵢ/S) F. This leaves its value at
any actual zero of F unchanged and removes its nominal slope.
Add rows integrating these weighted fluxes to the exponential
and propagate their sensitivity backwards through bin boundaries.
Apply the zero-sum support per bin at q=0 and multiply its sum
by 1 minus the lower share bound. This accounts for common errors
in the local exchange and the location of the balance. It does
not bound a pointwise flux or an uncertain contact path.

设节点名义斜率为 sᵢ，斜率和为 S，总换热为 F。端点符号分离时，以
Fᵢ − (sᵢ/S) F 为输出，在任一实际总量过零点保持原节点值，又消除了
名义斜率。矩阵指数加入对应积分行，跨段反传灵敏度。在 q=0 逐段求
零和支撑值并加总，再乘以 1 减份额下界。这样共同处理局部换热与
过零份额中的同一分配误差。此界不覆盖点值通量或接触路径误差。

In the same scan, all four active signs survive (+,+,−,− at
nodes 1,3,5,7). In nJ, node 1 lies in [13.440,13.467] at four
bins and [13.421,13.435] at eight. Node 5 lies in
[−14.047,−14.016] and [−14.013,−13.997] respectively. Each pair
is disjoint. The change of discretization matters even at balance.

同一扫描中节点 1、3、5、7 的符号分别稳定为正、正、负、负。上列
节点 1 和 5 的四段与八段区间分别互不相交，说明即使总量平衡，
时间离散的改变仍不可忽略。

### Timing at balance / 净平衡时的分段影响

```sh
python -Werror -m benchmarks.shoe_partner_timing --coarse 4 8
```

Hold motion fixed. Split coarse energy equally over two steps
with unchanged contact operator. Replace heat alone, contact alone
or both with independently constructed fine bins. Also average
each fine pair back onto the coarse clock (paired). Recompute
the nominal net zero in every case. Interaction is the change
when replacing both minus the sum of individual changes.

固定运动，把粗段热量平分到两个细步并保持接触算子。分别替换热源、
接触算子或两者为独立构造的细段数据，另将细段成对平均回粗段。
每次重求名义净平衡点。交互项为同时改变的差值减两单项差值之和。

Node 1 change (pJ) / 节点 1 变化（皮焦）

| bins | heat | contact | both | paired | interaction |
|---|---:|---:|---:|---:|---:|
| 4 → 8 | −25.644 | +0.228 | −25.416 | +0.039 | −0.000247 |
| 8 → 16 | −12.773 | +0.055 | −12.718 | +0.024 | −0.000043 |

The nominal change here is mainly from resolving heat release
within bins. The balance share itself changes by +7.62e−8 then
+3.39e−7, both small compared with the allocation brackets.
These are finite differences on the synthetic path. They give
no convergence order or error bound.

此处名义变化主要来自分辨段内放热。平衡份额分别增加约 7.62e−8 和
3.39e−7，均远小于分配界。合成路径上的差值不给出收敛阶或误差界。

### Unknown heat release times / 放热时刻未知

The same command now reports `totals`, using each fine pair's summed
nodal energies uniformly in its coarse bin, with coarse contact held
fixed. Compare first to `coarse` and then to `heat`. This separates
the change in total energy **at each node in each bin** from changing
its release time. Recompute the balance share after each replacement.

上面的命令新增 totals。把每对细段各节点热量相加，在对应粗段均匀
释放，沿用粗段接触热导。coarse 到 totals 只变各段各节点总热量，
totals 到 heat 只变释放时序。每次替换都重算平衡份额。

For `release` allow arbitrary nonnegative release histories at those
same nodal totals, independently within each coarse bin. Write
z = √C T, A = Δt C⁻¹ᐟ²(K+G)C⁻¹ᐟ², H = Δt W G_shoe C⁻¹ᐟ², where G_shoe
selects the shoe rows of G. Let R map end z to subsequent weighted
exchange. For a unit impulse at node i with fraction u of the bin
remaining, use column i of

    [R exp(−uA) + H ∫₀ᵘ exp(−sA) ds] C⁻¹ᐟ².

Update R backwards with the bracket at u=1. Since A is symmetric
positive semidefinite, its decaying exponential is a contraction.
Enlarge each endpoint range by the row norm of (RA−H)A divided by
8√Cᵢ, using the linear interpolation remainder. Sum with the given
nodal heats separately on the two bodies. Use the net row to bracket
the share as above. Evaluate the projected local intervals at both
share limits and take their hull. Null bounds mean unresolved signs
at the share endpoints.

release 允许各节点在每个粗段内独立按任意非负历程放出同一总热量。
用上式求剩余时间比例 u 处单位脉冲的响应，R 为段末归一化温升对后续
加权换热的映射，按 u=1 的方括号逆序递推。A 对称半正定，衰减矩阵
指数范数不超过一。线性插值余项用 (RA−H)A 行范数除以 8√Cᵢ 包住，
在端点范围两侧加此余量。按两面各自节点热量累加，先以总换热约束
平衡份额，再在份额两端取投影局部区间的包络。空界表示端点符号未决。

| bins 分段 | node 1 totals 总量差 pJ | node 1 release 时序差 pJ | share 份额 | node 7 exchange 换热 nJ |
|---|---:|---:|---|---|
| 4 → 8 | +0.0213 | −25.665 | [0.84110, 0.89814] | [−0.906, +0.008] |
| 8 → 16 | +0.0237 | −12.796 | [0.85746, 0.88583] | [−0.665, −0.231] |

Node 7 is unresolved with four coarse bins and negative with eight.
Nodes 1, 3 and 5 retain +,+,− in both. These bounds apply only to
the fixed synthetic path and given contact and energy inputs. They
exclude allocation, mechanical feedback, spatial error and roundoff.

粗分四段时节点 7 未决，八段时为负。节点 1、3、5 均保持正、正、负。
界只适用于固定合成运动及指定热导和热量，不含分配、力学反馈、
空间误差及舍入。

### Recheck forces after the heat update / 热更新后的力平衡

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_recouple test_partner_feedback test_partner_steps test_partner_share test_partner_release
python -Werror -m benchmarks.shoe_partner_recouple --reentry carried
python -Werror -m benchmarks.shoe_partner_recouple --reentry reset
python -Werror -m benchmarks.shoe_partner_recouple --reentry carried --tolerance-K 1e-13
```

Use the carried cold four-bin balance share 0.8723134332533325 for
**every** pass and both reentry laws. Each pass updates the shoe
and sheet temperatures together. Its `residual_N` tests equilibrium
with the input temperatures. Rebuild the traction history on exactly
the same displacements with the output temperatures. Read the initial
force residual at each save without taking a correction. Compare
`updated_residuals_N` to the original force tolerance. The cycle stops
by temperature update as before. The additional `balanced` flag
requires both tests on the last pass. This checks the saved states
only.

每轮、两种再入假设均固定使用冷态继承四段的平衡份额。每轮同时更新垫块
和平板温升。原力残差针对输入温度。改用输出温度，在完全相同的位移上
重建切向历史，逐存点读出校正前力残差，以原力容差核对。循环仍按温升
改变量停止，另列 balanced 要求末轮同时满足温度和更新后力残差判据。
只检查存点。

In `passes`, replay from zero rise with both histories from the cold
pass. Replace either the projected frictional heat (`heat`), the
clipped pressure conductance (`contact`), or both by those of the
current pass. The mixed cases are diagnostic substitutions, with
no further mechanical solve. `exchange_change_J` gives signed nodal
changes on both bodies in material order. `shoe_change_J` sums the
shoe entries. Interaction is the joint change minus both individual
changes. Each case retains the integrated nodal ledger, positive
outgoing conduction and interface exchange, and maximum absolute
energy residual over all nodes and bins.

passes 每轮从零温升复算。以第一轮冷态为基准，单独或同时换入该轮
投影摩擦热、裁切压力热导。混用时不再求力学平衡。按材料节点顺序给出
两面换热变化和垫块小计。交互项取联合变化减两个单项变化。保留各情形
积分节点热账及逐段逐节点最大绝对热残差，导热与界面换热流出为正。

Change from the respective cold motion, pJ / 相对各自冷态的换热变化（皮焦）

| Reentry 再入 | Pass 轮 | Heat 热源 | Contact 热导 | Interaction 交互 | Both 联合 | Updated force defect 更新后力残差 N |
|---|---:|---:|---:|---:|---:|---:|
| carried 继承 | 2 | +0.508293 | +1.079333 | +0.000127 | +1.587753 | 1.247e−6 |
| carried 继承 | 3 | +0.508330 | +1.079425 | +0.000127 | +1.587883 | 1.438e−10 |
| reset 清零 | 3 | +0.508360 | +1.079517 | +0.000127 | +1.588003 | 1.438e−10 |
| carried 继承, 1e−13 K | 4 | +0.508330 | +1.079425 | +0.000127 | +1.587883 | 7.639e−11 |

Both third passes meet 1e−10 K, yet fail 1e−10 N after updating.
The reset cold net is −0.409829 pJ, giving +1.178175 pJ after
three passes. With carry, tightening the temperature tolerance
adds a fourth pass meeting both checks. Nodes 1 and 5 change by
+2.932600 and −1.717482 pJ there. Across these cases maximum
nodal energy defects stay below 3e−20 J. These synthetic changes
do not bound allocation, motion between saves, or mesh error.

第三轮均满足温升改变量 1e−10 K，更新后力残差却均超过 1e−10 N。
清零冷态净值为 −0.409829 pJ，第三轮净值为 +1.178175 pJ。继承时
收紧温度容差后多算一轮，两项均通过，此时节点 1、5 分别变化
+2.932600、−1.717482 pJ。以上各情形节点热残差均小于 3e−20 J。
合成差值不界定热量分配、存点间运动或网格误差。

### Continue until both checks pass / 同时满足两个判据

```sh
python -Werror -m benchmarks.shoe_partner_recouple --reentry reset --require-balance
```

Use `cycle(require_balance=True)` or the flag above to continue
when the force test fails after a temperature update. Each extra
pass solves the mechanics again, rebuilding shear from the start
of the new path. The temperature criterion is still available as
`temperature_converged`. If the pass budget runs out, `converged`
then stays false whenever either criterion fails. Preserve the
entire history to inspect the first failed stop. This changes
neither the mechanical correction tolerance nor the two limits.

上述选项要求在同一轮同时满足温升改变量和更新后力残差判据。任一项
未通过则继续，每轮重新求力学平衡，从新路径起点重建切向历史。用
temperature_converged 单独查看温度判据。预算耗尽时如仍有一项未通过，
converged 为假。保留完整历程以复核首次提前停止。力学校正容差和
两项判据的阈值均未调整。

In the synthetic reset case the first three histories and replayed
ledgers agree with the temperature-only run. Pass four reduces the
temperature update to 2.51e−16 K and the updated force defect to
7.64e−11 N. Net outgoing exchange changes by about +3.64e−9 pJ to
+1.178175 pJ. The failed force test alone does not quantify heat error.

清零合成算例前三轮历史与复算热账均与只按温度停止的计算一致。第四轮
温度改变量和更新后力残差分别降至 2.51e−16 K 和 7.64e−11 N，净流出
仅增加约 3.64e−9 pJ 至 +1.178175 pJ。力残差未通过本身不能量化热误差。

### Force balance between saves / 存点间力平衡

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_interior test_partner_recouple test_partner_feedback
python -Werror -m benchmarks.shoe_partner_interior --repair
```

Use the same synthetic four-bin carried cycle, requiring both endpoint
checks. Interpolate both elastic displacement fields and prescribed
shift and rocking angle within each leg. For each thermal bin end,
replay only the original saves through the start of its leg and
that one query state. Never insert previous queries into the path.
The shear trace therefore includes the whole outward leg for a
return query. Its last chord ends at the query. Cutting this chord
can also change the discrete shear integration. Use the actual
binned temperature (binned), linearly interpolated endpoint rises
(linear), or binned temperature and fourfold shear quadrature
(refined). Keep the clipped normal rule fixed. Compare the maximum
absolute free force component over both bodies, in N.

同一合成继承四段算例，要求端点满足双判据。两面弹性位移、外加平移与
摇角在程内线性插值。对每个热段末时刻，只回放到本程起点为止的原存点
和该查询点，不把之前的查询插入路径。回程仍有完整去程历史，最后一弦
止于查询点，截弦也能改变离散剪切积分。分别用分段实算温升、端点温升
线性插值、分段实算温升配四倍切向积分点。法向裁切不变。下列为两面
自由力分量绝对值的最大值，单位牛。

| ms | binned 分段 | linear 插温 | refined 加密切向积分 |
|---:|---:|---:|---:|
| 0.25 | 5.050100 | 5.050100 | 5.050100 |
| 0.50 | 3.346857 | 3.346857 | 3.346857 |
| 0.75 | 1.664165 | 1.664165 | 1.664165 |
| 1.00 | 7.639e−11 | 7.639e−11 | 1.197e−5 |
| 1.25 | 6.843167 | 6.843167 | 6.841700 |
| 1.50 | 4.541547 | 4.541547 | 4.541546 |
| 1.75 | 2.260969 | 2.260970 | 2.260969 |
| 2.00 | 5.188e−11 | 5.188e−11 | 7.043e−6 |

The maximum change in input temperature under interpolation is
20.80 µK. Equal displayed residuals can come from different force
vectors. Even the saved states fail the original 1e−10 N force
test under the finer shear rule. This tests spatial integration at
fixed displacement and temperature on one mesh.

插温最大改变 20.80 µK，所列残差相同不表示力向量相同。仅加密切向
积分时原存点也未通过 1e−10 N 判据。这里只检查同网格同位移同温度
的空间积分变化。

With `--repair` re-equilibrate each midpoint independently at
the original shear level and frozen binned temperatures. Earlier
saves remain fixed. The outward and return midpoint force defects
fall below 6.4e−11 N after 36 corrections each. Maximum absolute
displacement component changes on shoe and sheet are 82.77 and
68.98 nm outward, 88.42 and 50.41 nm on return. Compression changes
from 39.6294 to 40.8200 N and from 39.6306 to 38.9610 N. This does
not update downstream shear or thermal histories. No continuous
equilibrium or heat-error bound follows.

加 --repair 后，保持各程既有存点、原切向积分级别及分段温升，单独重求
各程中点平衡。各校正 36 次后力残差均小于 6.4e−11 N。垫块和平板位移
分量最大绝对变化，去程分别 82.77、68.98 nm，回程 88.42、50.41 nm。
压紧力分别从 39.6294 变至 40.8200 N、从 39.6306 变至 38.9610 N。
未向后续剪切与热历程传播，不能给出连续平衡或热量误差界。

### Carry the correction through reversal / 校正后推进至回程

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_trajectory test_partner_feedback test_partner_interior test_partner_recouple
python -Werror -m benchmarks.shoe_partner_trajectory
python -Werror -m benchmarks.shoe_partner_trajectory --reentry reset
```

The synthetic reference requires both checks above. Use the same shoe
share 0.8723134332533325 throughout. Divide each 1 ms stroke into
`--count` mechanical intervals (default two). The count must divide
`--bins` (default four). The two strokes together still have eight
0.25 ms heat steps at the defaults. Compare three calculations.

* `refined.split` fixes both displacement fields on the original
  straight chords. Rebuild the moving overlap and all tangential
  histories with the extra saves. The new exterior cuts can change
  the spatial quadrature as well as the shear time discretization.
* `refined.history[0]` equilibrates the entire longer sequence at
  temperatures from the **original** heat bins. The corrected
  outward path now participates in the return. Recompute heat from
  zero rise, including both bodies, along this new motion.
* Subsequent passes use the previous pass's recomputed rises. Only
  accept a pass when both the largest temperature update and the
  force defect at updated temperatures meet the original limits.
  Inspect `converged` before using the last pass.

合成基准要求前述双判据，垫块份额全程固定为 0.8723134332533325。
每程 1 ms 分成 count 个力学区间（默认二），须整除每程热段数 bins
（默认四）。默认往返仍为八个 0.25 ms 热步。逐级比较如下。

* split 保持两面位移沿原直线插值，插点后重建运动重叠区及全部剪切
  历史。新增的边界裁切也会改变空间求积。
* history 首轮使用原热段末温度，重平衡全部存点，回程使用修正去程的
  历史。沿新运动从零温升重算两面热历程。
* 其后采用上一轮更新的温升。最大温升改变量及更新后力残差须同时
  满足原判据。使用末轮前先检查 converged。

### Compare losses on one material rule / 同一材料求积下比较耗散

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_common
python -Werror -m benchmarks.shoe_partner_common
```

Use the synthetic reset trajectory above. Replay original, split
and corrected motions at **the same** shoe material points for all
times, including those ending open or off the platen. Repeat with
the final partition of each motion in turn. The returned per-stroke
radii sum the material chord bounds with positive spatial weights.
They assume the given piecewise affine vertex motions, correct event
partitions and the same contact law. The summed radius excludes spatial
quadrature, mechanical equilibrium and rounding errors. The area with
a loaded entry counts a material point at most once. No spatial rule
is treated as an exact reference.

采用前述清零合成路径。原路径、只插点及校正路径全程在相同垫块材料点
上回放，包括末态开离或移出平板的点。依次用每条路径的末态空间分区
进行同点对照。每程半径是材料弦误差界按正空间权重求和，假设给定分段
仿射顶点运动、事件分区正确及相同接触定律，未计空间求积、力平衡与
舍入误差。有载再入面积对每个材料点最多计一次。各空间规则均有误差。

To skip a mechanical solve use `--reentry carried --paths ../chords50.json`
with the [two saved motions](https://github.com/JunLin615/os-physics/issues/78#issuecomment-8217153078).
A JSON object from `study(paths=...)` with all three histories also works.
Check convergence before exporting. The replay takes the supplied geometry
as given. It does not recheck equilibrium or generate temperatures.

可用 `--reentry carried --paths ../chords50.json` 读取上述两条已存路径，
也可用 study 的 paths 字典保存三条轨迹。导出前先核对收敛。回放仅采用
给定几何，不重查平衡或生成温度。

As a control, unload a unit square at fixed 0.1 m lateral offset,
normal penetration falling from 1 m to zero and then recovering.
Both stiffnesses are 1 Pa/m, friction coefficient 0.2. Over 0.9 m²
the initial spring energy dissipates during unloading and no further
work occurs on reload. Both two and four legs give 0.0045 J with
either final partition.

单位正方形横向偏移固定 0.1 m，法向压入从 1 m 降至零再恢复，两刚度
均为 1 Pa/m，摩擦系数 0.2。覆盖的 0.9 m² 在卸载时耗散初始切向储能，
再压入不继续耗散。往返共两段或四段，两套末态分区均得到 0.0045 J。

For the carried cut-only case keep the original vertex motion.
With a separate end partition for each leg, inserting midpoints
changes total work from 301.708127 to 304.763542 µJ and net
outgoing shoe exchange from +1.587883 to −203.779534 pJ.
The heat clock is unchanged. Compare whole-cycle work in µJ
using one material rule throughout.

对于只插点的继承算例，保留原顶点运动。各区间按自身末态分区时，
插入中点使总耗散由 301.708127 变为 304.763542 µJ，垫块净流出由
+1.587883 变为 −203.779534 pJ，热步长不变。以下全程采用同一材料
求积规则，单位 µJ。

| Final partition 末态分区 | Points 点数 | Original 原路径 | Radius 半径 | Split 插点 | Radius 半径 |
|---|---:|---:|---:|---:|---:|
| original | 393 | 300.195162 | 1.337426 | 300.193262 | 0.343396 |
| split | 987 | 300.195032 | 1.337430 | 300.193132 | 0.343410 |

With either common partition, cutting changes the computed work by
about −1.90 nJ. This is inside the chord uncertainty. Neither common
partition reproduces the large positive change above. These two
partitions share the same final pressure map. Agreement does not
establish spatial accuracy or the direction of heat exchange.

同一分区下插点引起的计算变化均约 −1.90 nJ，处于弦误差范围内。
两种全程共用的分区均未重现前述大幅增加。二者共用末态压力图，
接近不能确认空间精度或换热方向。

### Keep the heat source points fixed / 固定热源材料点

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_common_heat
python -Werror -m benchmarks.shoe_partner_common_heat ../chords50.json
python -Werror -m benchmarks.shoe_partner_common_heat ../chords50.json --level 1
```

Use the same [two prescribed motions](https://github.com/JunLin615/os-physics/issues/78#issuecomment-8217153078).
Keep eight thermal bins. Take friction sources at fixed interior points
of the original two shoe triangles for **all** legs. Replay each prefix
with moving platen weights. Pressure-dependent conductance still uses
clipped geometry at four Gauss times per bin. The optional `--rule original`
instead uses that path's final material partition throughout. Thermal
replay here leaves mechanical motion unchanged.

采用上述两条给定运动和八个热段。所有区间的摩擦热都在原垫块两三角形的
固定内点上取样，逐段回放此前全部历史，平板分配权重随运动更新。压强
热导仍每热段在四个高斯时刻裁切积分。可用 --rule original 改成全程
采用原路径末态分区。本次热回放不再校正位移。

| Points 点数 | Path 路径 | Work 耗散 µJ | Shoe out 垫块净流出 pJ | Allocation radius 分配半径 pJ |
|---:|---|---:|---:|---:|
| 6 | original | 348.347432 | −1860.324 | 73.574 |
| 6 | split | 348.345782 | −1860.144 | 73.574 |
| 24 | original | 300.901335 | −242.422 | 63.437 |
| 24 | split | 300.899578 | −242.280 | 63.624 |

The radius propagates the projected shape envelopes to final shoe
storage by matrix exponential, enforcing zero net redistribution within
each bin. At fixed shoe input this gives the same radius for cumulative
outgoing exchange. It excludes source totals, between-bin timing, chord,
space and rounding errors. Each coarse rule can miss narrow reentry
strips. Changing the rule moves the net by far more than cutting each
leg. These negative results cannot settle a continuum sign.

矩阵指数把平板投影形函数包络传至垫块末态储能，每段要求分配变化之和为零。
固定垫块输入后，累计净流出具有相同半径。未计热源总量、跨段时序、弦、
空间与舍入误差。两档粗积分都可能漏掉再入窄条。更换规则对净流出的
影响远大于同一规则下插点，不能由此断定连续体换热为负。

### Refine the moving heat allocation / 单独细分移动热源分配

`--allocation m` cuts each thermal bin into m equal parts for projected
platen weights. It evaluates cumulative slip work on the existing shear
chords, then sums the deposits and their radii back onto the original
thermal clock. The mechanical path, material points, conductance rule and
number of heat solves stay fixed. Each pair reports path minus reference
in J. Its independent radius adds both allocation radii, allowing either
redistribution to vary freely within its bounds.

每热步用 `--allocation m` 等分为 m 段，按原剪切弦累计滑移功，更新各段
平板投影权重，再将热量及分配半径合并回原热步。机械路径、材料点、
热导求积和热步数不变。每对结果为 path 减 reference，单位 J。允许两路
在各自界内独立变动，因此分配半径相加。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_common_heat test_partner_temperature test_partner_adjoint
python -Werror - <<'PY'
import copy, json
from test_partner_temperature import PressureHeating
PressureHeating.setUpClass()
a,b = PressureHeating.rows
c = copy.deepcopy(b)
c["partner"]["platen_xyz_m"][:,1] += 1e-6
with open("../square51.json","x") as f:
    json.dump(dict(base=[a,b,a],offset=[a,c,a]),f,default=lambda a:a.tolist())
PY
for m in 1 16 64 160; do
    python -Werror -m benchmarks.shoe_partner_common_heat ../square51.json --bins 1 --share 0 --allocation "$m"
done
```

Translate the synthetic 10 mm square by 2 or 2.001 mm and back, one
thermal bin per stroke, all friction heat to the sheet. At each of the
six shoe samples the outbound slip starts after 0.2 µm, ends at the
edge or stroke limit and has constant 0.2 MPa traction. The test checks
the heat centroid against the midpoint of each sliding interval weighted
by its length. For the pair, the outgoing difference stays near −0.20814
µJ while the independent radius falls through 12.4191, 1.72514, 0.44515
and 0.17917 µJ. Only the last excludes zero **for allocation alone**.
This comparison leaves the spatial, time averaging, chord and rounding
errors unresolved.

合成 10 mm 方块平移 2 或 2.001 mm 后返回，每程一热步，摩擦热全入平板。
六个垫块样点去程移动 0.2 µm 后开始滑动，到边缘或行程末停止，切应力
恒为 0.2 MPa。测试用各滑动区间中点按滑动长度加权核对热源重心。
两路垫块净流出差约 −0.20814 µJ，独立分配半径依次为 12.4191、1.72514、
0.44515、0.17917 µJ。仅末档在只计分配误差时排除零。空间、时间平均、
弦近似及舍入误差仍未决。

### Exchange or source? / 换热还是热源？

Use the preceding commands and inspect `pairs`. Write cumulative shoe
outflow as Dq. Here q collects nodal deposits over all bins, and D is
the row of dimensionless sensitivities `shoe_out_per_input` obtained
by integrating exchange and propagating the terminal response backward.
Let A denote reference and B path. Changing conductance first gives

    (D_B − D_A) q_A + D_B (q_B − q_A).

Changing sources first gives D_A (q_B − q_A) + (D_B − D_A) q_B.
The two paths stay prescribed. Each conductance swap sees the **same**
uncertain deposit on both sides, so take the zero-sum support of the
difference row. For source changes allow independent allocations. The
component radii need not add to the direct pair radius. `closure_J`
checks both sums against forward exchange. This is a controlled swap
on matching thermal nodes and clocks, without mechanical feedback.

沿用上一节命令查看 pairs。垫块累计净流出写作 Dq。q 为各热步节点
输入，D 为积分换热并反向传播得到的无量纲灵敏度 shoe_out_per_input。
A 是 reference，B 是 path。上式先换热导，再换热源。反序则先在 A
热导下换热源，再保持 B 热源换热导。单换热导时共用同一份不确定分配，
对灵敏度差取零和约束下的界。换热源时允许两次分配独立变化。分项半径
之和未必等于直接差值半径。closure_J 核对两种顺序与正向净流出差。
两条轨迹采用相同热节点与时钟，位移给定，未反馈校正。

| Allocation cuts 分段 | Exchange first 换热先变 (nJ) | Source last 热源后变 (nJ) | Exchange last 换热后变 (nJ) |
|---:|---:|---:|---:|
| 1 | +32.607 ± 2.634 | −240.749 ± 12421.719 | +32.619 ± 2.635 |
| 160 | +32.607 ± 0.038 | −240.749 ± 179.210 | +32.619 ± 0.038 |

Rounded allocation radii only. Both orders close within 1e−18 J.
Even the coarse conductance swap has a positive effect, while the
source effect remains unresolved at one cut.
仅列舍入后的分配半径。两种顺序闭合差均小于 1e−18 J。粗档已能看出
换热项为正，单段的热源项仍未决。

### Swap the edge rule at fixed motion / 冻结轨迹换再入规则

Using square51.json above, run from the checkout with the same environment.

```sh
for m in 8 384; do
    python -Werror -m benchmarks.shoe_partner_common_heat ../square51.json --bins 2 --allocation "$m" --contrast
done
```

Inspect cases → base → reset_minus_carried. Keep both strokes, material
points, heat split (shoe fraction 0.8723134332533325) and conductance
fixed. The alternative shear history uses the same initial preload.
Until a loaded exit followed by loaded entry the two laws coincide.
Cancel those common deposits and their allocation errors. Allow independent
errors in the subinterval containing that return and thereafter. The
reported returned area counts each such point once, including returns
where the earlier stress may already have cleared. Lost or restored edge
storage is separate from sliding heat.

Two of six points leave and return. The carried spring unloads an extra
0.2 µm before reverse slip. At a cap of 0.2 MPa the reset rule adds
1.333333 µJ over the sampled area of 1/3 cm². Yet the net outgoing shoe
exchange changes by −0.252 ± 8.093 nJ at eight cuts and −0.252 ± 0.177 nJ
at 384. These radii cover allocation alone. They omit timing within heat
bins, spatial error and any mechanical change caused by the other law.

在同一环境用上节文件运行上面命令。查看 cases → base → reset_minus_carried。
固定运动、材料点、热分配（垫块份额 0.8723134332533325）、热导和初始预载。
首次受压离开再受压进入之前两路完全相同，共用的热源和分配误差均抵消。
含再入的子段及以后允许独立分配误差。再入面积对每个这样的点仅计一次，
即使此前应力可能已消失。边缘遗失或恢复的储能不计为滑移热。

六点中两点离开又返回，继承的弹簧在反向滑移前多卸载 0.2 µm。按
0.2 MPa 限值和求积面积 1/3 cm²，清零使耗散增加 1.333333 µJ。
垫块净流出变化在八段时为 −0.252 ± 8.093 nJ，384 段时为
−0.252 ± 0.177 nJ。只计分配误差，未计热步内时序、空间误差及改变
再入规则造成的力学响应。

### Integrate the returning strip / 直接积分再入条带

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_square test_partner_common_heat
for n in 1 2 4 8 16 32; do python -Werror -m benchmarks.shoe_partner_square --bins "$n"; done
```

Repeat the 2 mm square translation with the same thermal mesh. For
stroke length D, current offset u, shoe coordinate y and elastic yield
distance a = 0.2 µm, sliding on the outward stroke requires u > a and
y ≥ u. On return, resident points y ≥ D slide when D − u > 2a. Points
y < D slide after y − u exceeds a for reset or 2a for carried. Integrate
0.2 MPa times sliding distance and area against the two surfaces' P1
shape functions at y and y − u. Integrating across z leaves quadratics
in each coordinate. Two Gauss points each in y and u suffice on these
affine strips. This independent source calculation still uses the same
clipped exchange and piecewise constant thermal model.

The edge sweeps 0.2 cm². Reset adds 0.79988 µJ over carried, compared
with 1.333333 µJ from six samples representing 1/3 cm² of returned area.
At two bins per stroke reset minus carried outgoing exchange is −65.52 pJ,
outside the preceding six-point allocation interval (about −428 to −75 pJ).
At 1, 4, 8, 16 and 32 bins the integrated strip gives −83.78, −60.91,
−59.76, −59.47 and −59.40 pJ. The thermal mesh and time averaging still
limit interpretation. The strip formula assumes uniform pressure,
translation only and an initially unloaded shear spring.

保持同一热网格，重算 2 mm 平移。行程 D，当前偏移 u，垫块坐标 y，
屈服距离 a = 0.2 µm。去程在 u > a 且 y ≥ u 时滑动。回程常驻点
y ≥ D 在 D − u > 2a 时滑动。再入点 y < D 在 y − u 超过 a（清零）
或 2a（继承）后滑动。按 0.2 MPa 乘滑动距离和面积，分别用 y 与
y − u 处的两面线性形函数分配热量。沿 z 积分后形函数是二次式，
在直边条带上 y、u 各两点高斯积分已足够。热源独立计算，换热裁切与
分段恒定热模型沿用原实现。

实际扫过面积 0.2 cm²，清零多耗散 0.79988 µJ。六点积分的再入面积
为 1/3 cm²，多耗散 1.333333 µJ。每程两热步时，直接积分得到清零减
继承的垫块净流出差 −65.52 pJ，超出六点分配区间（约 −428 至
−75 pJ）。每程 1、4、8、16、32 热步时分别 −83.78、−60.91、
−59.76、−59.47、−59.40 pJ。热网格及时间平均仍待核对。条带公式
只适用于均压、纯平移和切向初始无载的合成对照。

### Continuous return on the same thermal mesh / 同热网格连续回程

```sh
python -Werror -m unittest test_partner_square_time test_partner_square
python -Werror -m benchmarks.shoe_partner_square_time
python -Werror -m benchmarks.shoe_partner_square_time --method Radau
```

Solve only the difference between the edge laws. The outgoing stroke
produces identical states. During return only the strip
u + a < y < min(D, u + 2a) slides under reset alone. Apply its heat at
the current position, splitting time integration at the two onset changes.
Integrate the instantaneous exchange matrix in three z intervals divided
by y − u and y. On each, the shape jump is affine. Its integrated square
can be quartic in offset. In the 2 mm test, two Gauss points over the
stroke miss a matrix entry by 1.48e−6 W/K. Three agree with independently
clipped polygons at four points within 1e−15 W/K.

DOP853 and Radau at relative tolerance 1e−9 both give −59.37041 pJ for
reset minus carried, with the absolute shoe balance defect below 2e−21 J.
At two bins the difference from this time reference exceeds 6 pJ. Both
integrators use the same source, exchange and thermal mesh. Agreement
does not bound continuum error.

去程两种再入规则的热场相同。回程只求差值，额外滑动条带为
u + a < y < min(D, u + 2a)，在两个起滑边界切换时分段积分。换热矩阵
按当前几何独立组装，在 z = y − u 和 z = y 处分成三段。各段形函数
跳量为仿射函数，其平方积分后对偏移可达四次。2 mm 算例沿行程两点
高斯求积的矩阵项误差达 1.48e−6 W/K，三点与四点裁切积分相差在
1e−15 W/K 内。

相对容差 1e−9 时 DOP853 与 Radau 均得清零减继承 −59.37041 pJ，
垫块热账缺口绝对值小于 2e−21 J。每程两热步与此参照相差超过 6 pJ。
两积分器共用热源、换热和热网格，结果接近不能限制连续体误差。

### Refine the shoe depth / 单独加密垫块厚度

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_square_time test_partner_square
python -Werror -m benchmarks.shoe_partner_square_time --depth 2 --method Radau
for n in 1 2 4 8 16 32 64 128 256; do
    python -Werror -m benchmarks.shoe_partner_square_time --depth "$n"
done
```

Keep the four surface nodes and the same continuous strip loads.
Refine the 20 mm shoe along x only. With diffusivity 1e−5 m²/s the
scale √(αt) over 1 ms is 0.1 mm. At one layer the deposited heat is
shared with a large lumped surface capacity. Two layers reverse the
exchange difference even though the extra work stays 0.79988 µJ.

保持表面四节点和连续条带载荷，只沿 x 加密 20 mm 垫块。热扩散率为
1e−5 m²/s，1 ms 内扩散尺度 √(αt) 为 0.1 mm。单层时表面节点分到
较大集中热容。两层已经使换热差反号，额外耗散仍为 0.79988 µJ。

| Layers 层数 | 1 | 2 | 4 | 8 | 16 | 32 | 64 | 128 | 256 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Reset minus carried 清零减继承 (nJ) | −0.05937 | +0.38715 | +1.27863 | +3.05333 | +6.55316 | +13.23225 | +24.55894 | +37.48555 | +43.02214 |

Radau also gives +0.38715 nJ at two layers. The last two depths differ by
5.54 nJ. Neither surface mesh nor sheet resolution changed. The sign for
a continuous three-dimensional shoe remains open.
两层 Radau 也得到 +0.38715 nJ。末两档仍差 5.54 nJ。接触面与平板未加密，
三维连续体的符号仍未决。

### Depth spacing and connectivity / 法向步距与连接

```sh
for n in 8 16 32 64; do
    python -Werror -m benchmarks.shoe_partner_square_time --depth "$n" --skin .0005
    python -Werror -m benchmarks.shoe_partner_square_time --depth "$n" --skin .0005 --mirror
done
python -Werror -m benchmarks.shoe_partner_square_time --depth 16 --skin .001
```

Place half of an even layer count in the last 0.5 mm. Keep the same
positions but change connectivity in the half facing contact by reflecting
the x direction of the reference tetrahedra. The x+ face diagonal stays
fixed. Values are reset minus carried outgoing heat in nJ.

将偶数层的一半放在靠接触面的最后 0.5 mm。保持位置不变，将靠近接触面
的一半参考四面体沿 x 反向连接。x+ 面对角线保持不变。数值为清零减继承
的垫块净流出差，单位 nJ。

| Layers 层数 | Surface spacing 表层步距 µm | Original 原连接 | Reflected 反向 |
|---:|---:|---:|---:|
| 8 | 125 | 40.27758 | 30.64127 |
| 16 | 62.5 | 43.37384 | 37.15313 |
| 32 | 31.25 | 43.21306 | 39.91665 |
| 64 | 15.625 | 42.73013 | 41.05856 |

With 16 layers and a 1 mm fine region, the 125 µm spacing gives
40.27758 nJ again. Extending this region has little effect here. Changing
connectivity still shifts the 64-layer result by 1.67 nJ. These tests
leave the two in-plane directions and the sheet unchanged.
16 层、细区 1 mm 时，表层步距同为 125 µm，结果仍为 40.27758 nJ。
本例单独延深细区影响很小。64 层时仅改连接仍差 1.67 nJ。两面内方向
及平板均未加密。

### Independent normal conduction / 独立法向导热

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_normal test_partner_square_time test_partner_square
for n in 32 128 512 1024; do
    python -Werror -m benchmarks.shoe_partner_normal --bins "$n"
    python -Werror -m benchmarks.shoe_partner_normal --bins "$n" --normal-only
    python -Werror -m benchmarks.shoe_partner_normal --bins "$n" --consistent
done
```

Keep the four surface nodes and sheet. Replace the 20 mm shoe by
a half space with a tensor product of continuous depth and surface P1
functions. Diagonalize surface diffusion against the area matrix.
For decay λ, the shoe surface transform per flux is
1/√(k C (s+λ)), from the decaying exponential in depth. Its impulse
response is exp(−λt)/√(π k C t), k = 10 W/(m K), C = 1 MJ/(m³ K).
For the 1 mm sheet it is exp(−λt)/(1000 J/(m² K)). Integrate each kernel
analytically over constant-flux intervals. Enforce the moving contact
law at midpoints including the current half interval and insert both
changes of slip regime. Only the normal kernel is analytic. The surface
and time discretizations remain approximations. At 1 ms the first
insulated back-face image has factor exp(−40000) relative to the direct
kernel. This is a kernel comparison, without a coupled error bound.

保留表面四节点和平板。将 20 mm 垫块换成半空间，法向连续，面内用
线性三角形。在面积矩阵下分解面内扩散，衰减率为 λ。由法向衰减指数解
得到单位热流的表面拉普拉斯响应 1/√(k C (s+λ))。垫块脉冲核为
exp(−λt)/√(π k C t)，平板为 exp(−λt)/(1000 J/(m² K))。各段净热流
取常值，核逐段解析积分，在中点隐式满足移动换热条件，两个滑动切换
时刻额外分段。解析部分仅为法向核，面内与时间仍离散。1 ms 时原垫块
背面绝热第一镜像相对直接核的因子为 exp(−40000)，并非耦合误差上界。

| Nominal bins 名义分段 | Lumped 集中 (nJ) | No shoe lateral diffusion 关闭垫块面内扩散 (nJ) | Consistent shoe area 一致面积 (nJ) |
|---:|---:|---:|---:|
| 32 | 42.01454 | 42.01434 | 37.27488 |
| 128 | 42.00590 | 42.00569 | 37.27275 |
| 512 | 42.00468 | 42.00448 | 37.27225 |
| 1024 | 42.00457 | 42.00437 | 37.27220 |

Reset minus carried outgoing heat. At 1024 bins the lumped result
lies between the preceding 64-layer values. The sheet stays lumped.
Changing the shoe area matrix affects both normal conduction and storage.
The 4.73 nJ change exceeds the effect of disabling shoe lateral diffusion
on this coarse basis. Even the lumped calculation gives a negative
terminal difference at one shoe node despite nonnegative extra input.
Neither control verifies surface accuracy or positivity.

表中为清零减继承的垫块净流出。1024 段集中结果介于上一节两种 64 层
结果之间。平板始终集中。更换垫块面积矩阵同时改变法向导热和储热，
约 4.73 nJ 的变化远大于在该粗基底上关闭垫块面内扩散的影响。尽管
额外输入非负，集中计算仍有一个垫块节点的末温差为负。表面精度和
非负性尚未验证。

### Transverse modes on both bodies / 两侧面内余弦模态

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_cosine test_partner_normal test_partner_square_time
for m in 1 2 4 8 16 32 64 128; do
    python -Werror -m benchmarks.shoe_partner_cosine --count "$m" --bins 512
done
```

For this uniform-pressure translation the continuum solution is uniform
in z. Expand both surfaces along y using the constant and normalized
insulated cosines. Integrate their products over the moving overlap
analytically, shifting the sheet basis by u. Integrate the extra sliding
strip against each basis. Keep the preceding half-space and thin sheet
kernels with decay 1e−5(jπ/L)² per second. Use one interval during the
0.1 µs startup ramp and the requested count afterward. This model requires
stroke length above twice the yield distance.

本均压平移问题沿 z 均匀。两侧表面沿 y 展开为常数与归一化绝热余弦模态。
平板坐标平移 u 后解析积分重叠区的模态乘积，窄条额外热量也逐模态积分。
沿用前节半空间和薄板核，衰减率为 1e−5(jπ/L)² 每秒。0.1 µs 起滑过渡用
一段，其后使用指定段数。行程须大于两倍屈服距离。

| Modes per body 各侧模态数 | 32 bins 段 | 128 bins 段 | 512 bins 段 |
|---:|---:|---:|---:|
| 1 | 44.90957 | 44.89677 | 44.89508 |
| 4 | 32.43545 | 32.44377 | 32.44436 |
| 16 | 39.39570 | 39.46808 | 39.47581 |
| 32 | 41.81858 | 41.98278 | 42.00050 |
| 64 | 43.37471 | 43.73824 | 43.77688 |
| 128 | 44.11531 | 44.91796 | 45.00078 |

Reset minus carried outgoing nJ. Agreement between 32 modes and four
lumped nodes at about 42 nJ disappears under refinement. At 128 modes
and 512 bins the sheet mean storage defect is below 1e−20 J. Yet 1001
uniform samples of the terminal difference include −15.54 µK on the
shoe and −0.182 µK on the sheet. These are sampled extrema, with no
positivity guarantee. The slip strip is only 0.2 µm wide. Neither modal
truncation nor time error has been bounded.

表为清零减继承的垫块净流出，单位 nJ。32 模态与集中四节点均约 42 nJ，
进一步加密后不再一致。128 模态、512 段时平板均温储能缺口小于 1e−20 J，
但末温差沿 1001 个等距点采样仍出现垫块 −15.54 µK、平板 −0.182 µK。
仅为采样极值，不保证非负。滑移窄条仅宽 0.2 µm。模态与时间误差均未定界。

### Can a missing tail restore positivity? / 补尾项就能恢复非负吗？

```sh
python -Werror -m unittest test_partner_positivity test_partner_cosine test_partner_normal
python -Werror -m benchmarks.shoe_partner_cosine --count 128 --bins 512 > ../cosine128.json
python -Werror -m benchmarks.shoe_partner_positivity --read ../cosine128.json
```

A partial sum may dip below zero even for a positive input. Check retained
moments directly. With x=y/L, choose integer v and test the nonnegative
mask |Σ vⱼ exp(iπjx)|². Its mean is r₀ and its cosine coefficients are
√2 rₖ for k>0, where rₖ = Σ vⱼ vⱼ₊ₖ. It ignores all modes above its degree.
A Toeplitz eigenvector suggests v. Recheck the dot product against the
stored binary64 coefficients with integers, fractions and an enclosure
of √2. A negative result excludes every nonnegative completion at those
moments. Dividing the deficit by the mask RMS bounds the required
coefficient correction from below in Euclidean norm. Dividing by
(Σ|vⱼ|)² bounds mean negative part from below. Failure to find a witness
leaves positivity open.

即使原场非负，部分和也可能出现负值。直接检验已保留的矩。取 x=y/L 和
整数向量 v，使用非负权 |Σ vⱼ exp(iπjx)|²。令 rₖ = Σ vⱼ vⱼ₊ₖ，权均值
为 r₀，其余余弦系数为 √2 rₖ。更高模态无法改变加权积分。由托普利茨
矩阵特征向量选取整数候选，再用分数及 √2 包络复核已存双精度系数的
加权积分。负值排除所有保留这些矩的非负延拓。缺口除以权的均方根得到
系数修正的二范数下限，除以 (Σ|vⱼ|)² 得到负部均值下限。找不到反例则未决。

At 128 modes and 512 bins, even the first 16 shoe moments and first 8
sheet moments separately exclude nonnegative completions. Using all
128 gives retained correction floors of about 2.24e−11 and 1.22e−10 K
respectively. The masks check the stored vectors only. The test says
nothing about rounding in the solver, the continuous solution or whether
the discrepancy comes from time or spatial truncation.

128 模态、512 段时，仅取垫块前 16 个矩和平板前 8 个矩便分别排除
非负延拓。用全 128 项时，保留系数修正下限约为 2.24e−11 与
1.22e−10 K。只核对存储向量，未约束求解过程舍入和连续解，也未区分
时间与空间截断的影响。

### Bound the omitted exchange / 约束截断换热

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_tail test_partner_positivity test_partner_cosine test_partner_normal
for n in 32 64 128; do
    python -Werror -m benchmarks.shoe_partner_tail --count "$n" --bins 512
done
```

Hold the midpoint clock, half-space kernel, sheet and uniform z model fixed.
Compare n modes (0 through n−1) with all y modes on **that clock**.
Write H for the binned surface response to net flux, G for exchange,
P for projection on retained modes, and F for deposited flux. For the
computed surface vector Tₙ and its omitted response r,

    Tₙ = P H (F − G Tₙ)
    r  = (I − P) H (F − G Tₙ)
    T − Tₙ = r − H G r + (H G)² r − …

Use each body's maximum over time of spatial RMS on its whole surface,
then add the two norms. Shift and restriction to overlap do not increase
either spatial norm. With h = 10⁴ W/(m² K) and duration t = 0.001 s, the
nonnegative impulse kernels give mode gains bounded by
S₀ = 2√(t/(π k Cᵥ)), P₀ = t/1000, and for j > 0 by
min(S₀,A/j), min(P₀,B/j²) with A = L/(π k), B = L²/(π² α 1000).
Here k = 10, Cᵥ = 10⁶ and α = 10⁻⁵ in SI. These upper bounds also apply
to entire mode bands starting at j since the kernels decrease pointwise
with mode index. Hence η = h(S₀ + P₀) < 0.123 bounds HG.

固定中点时钟、半空间核、薄板和 z 向均匀假设，在**同一时钟**上比较
前 n 项和全部 y 模态。H 为分段热流响应，G 为换热，P 投影至保留项，
F 为输入热流，r 是已有近似的遗漏响应。两物体分别取全表面均方根的
时间最大值，再相加。平移和限制到重叠区不会增大空间范数。利用核非负
且随模态序号逐点递减，上列增益也约束以 j 起始的整组模态。HG 的范数
不超过 η。

Let J be the peak midpoint RMS temperature jump extended by zero outside
overlap. Let q be cap times speed times yield distance divided by L, and
s the shoe fraction. Since the normalized cosine amplitude is at most √2,
the two absolute omitted coefficients at k ≥ n sum to at most c/k, where

    c = √2 [ A (s q + h J) + (B/n) ((1−s) q + h J) ].

Set d = √(1/n + 1/n²). The sum of the two tail RMS norms is at most cd.
For a retained j > 0 the normalized overlap product with omitted k has
magnitude at most 2k/[π(k²−j²)]. For two modes on the same body both
sines vanish at one end of the interval. For modes on different bodies
one sine vanishes at each end. In either case the integrated numerator
is bounded by k+j ≤ 2k. For j = 0 use √2/(πk). Thus the restricted jump
of r has low coefficients bounded by

    b₀ = c √2 d²/π
    bⱼ = c/(πj) Σ 1/i,   i = n−j,…,n+j−1.

Here the sum follows by telescoping 1/(k²−j²). Bound the high band by cd.
Apply the mode gains to h times this vector (last slot for the entire
high band) to bound z = HG r. The direct outflow bound is h L² t b₀.
For z use overlap indicator coefficients bounded by 1 for the mean,
√2/(πj) for low positive modes and √2 d/π for the high band in RMS.
The remaining terms cost at most h L² t η ‖z‖/(1−η).

J 为重叠区外补零的中点温差均方根峰值。q 为剪切限值乘速度、屈服距离
再除以 L，s 为垫块份额。遗漏第 k 项的两路绝对值和不超过 c/k，尾部
两范数和不超过 cd。同侧模态的重叠积分在一端两个正弦都为零，异侧则
各有一个正弦在一端为零。因此 k>j>0 时积的积分绝对值不超过
2k/[π(k²−j²)]。均值另用 √2/(πk)。对 1/(k²−j²) 裂项求和得到以上 b。
低阶用 b、高阶整体用 cd，乘 h 和各阶增益约束 z。直接流出项用 b₀，
第一次反馈按重叠指示函数系数约束，后续用几何级数。以上仅针对分段
模型，假设有限模态解和 J 正确，浮点计算未作外向舍入。

| Modes 模态 | Outgoing 流出 nJ | Direct 直接 | First exchange 首次反馈 | Rest 后续 | Radius 半径 nJ |
|---:|---:|---:|---:|---:|---:|
| 32 | 42.0005 | 61.084 | 34.486 | 15.458 | 111.028 |
| 64 | 43.7769 | 29.937 | 16.047 | 6.639 | 52.623 |
| 128 | 45.0008 | 14.885 | 7.748 | 3.017 | 25.651 |

Only 128 modes exclude zero for omitted y modes alone among these runs.
This assumes the finite solve and J are accurate. Values are rounded
for display, without interval arithmetic. No time, geometry, floating
point or mechanical feedback error is included. This integrated bound
does not establish local positivity.
三档中仅 128 项在只计 y 向截断时排除零。未计时间、几何、浮点及
力学反馈误差。累计读数的界不能证明局部非负。

### A continuous check on the sign / 连续时空核对符号

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_continuous test_partner_cosine test_partner_tail test_partner_normal
for n in 64 256 1024; do
    python -Werror -m benchmarks.shoe_partner_continuous --panels "$n"
done
```

Keep the synthetic uniform translation above, equal diffusivities D,
half-space shoe and thin sheet. Use reflecting edges throughout the
continuous y interval. For a unit surface impulse on either body write
Kᵢ for the map taking a future weight to its integral over later overlap
against the surface heat kernel times h. In the shoe frame the observation
interval is [u,L], on the sheet [0,L−u], where u=d−vt. Both maps are
positive. Over remaining time a their summed gain is at most

    g(a) = h (2√(a/(π k Cᵥ)) + a/1000),    g(1 ms) ≈ 0.122838.

An exchange removes heat from the shoe and adds it to the sheet. The
weight W of one joule exchanged, including its effect on future exchange,
therefore satisfies W = 1 − (Kₛ + Kₚ)W at the two coincident points.
This contraction preserves [0,1]. Hence W ≥ 1−g(a). Apply K once to
that lower bound to bound W from above. For any exchange location and
lag r the retained fraction on either surface is at least

    ½ [erf((L−d)/√(4Dr)) + erf(vr/√(4Dr))].

Indeed, unfold the insulated edge to [u,2L−u] on the shoe or
[−(L−u),L−u] on the sheet. The two distances to those endpoints are at
least L−d and vr in either order. Integrate this lower fraction over
complete lag panels with weight 1−g(1 ms) to obtain the upper W used here.

The extra deposited strip has offset from the moving edge between Y
and 2Y, with Y the yield displacement. Its shoe coordinate is at most d.
At lag r its distances to the unfolded endpoints are at least Y+vr and
2(L−d)+vt where t is the observation time. For an upper fraction discard
at least the free Gaussian mass in [0,u]. On the sheet the nearer endpoint
is at least L−u−2Y away when positive. Bound these Gaussian probabilities
over each source-time and √r rectangle. Integrate the ramp and constant
input separately, using exact normal kernel masses. Rectangles crossing
the end contribute zero to the lower integral and their full upper weight
to the upper integral. Integrate KₛW against shoe deposition and subtract
KₚW against sheet deposition. This uses no time collocation or cosine cut.

| Panels per axis 每轴分段 | Lower 下界 nJ | Upper 上界 nJ |
|---:|---:|---:|
| 64 | 44.208 | 49.445 |
| 256 | 45.868 | 47.799 |
| 1024 | 46.317 | 47.355 |

For the default 2 mm stroke and share 0.8723134332533325, the previous
128-mode, 512-bin value 45.0008 nJ is low by about 1.32–2.36 nJ including
both discretizations. The sign survives. The inequalities assume real
arithmetic. Floating evaluation lacks directed rounding. This comparison
does not separate temporal and spatial effects or cover rocking motion.

同一合成匀速平移、半空间垫块与薄板，横向绝热。K 表示单位面脉冲在未来
重叠区按换热系数和给定权重的响应积分。换热在垫块扣热、在平板加热，
故累计换热权重满足 W = 1 − (Kₛ + Kₚ)W。该映射保持 [0,1] 且收缩，
余时 a 内 W 至少为 1−g(a)。对任一换热点，滞后 r 时把绝热边展开一次，
至区间两端的距离分别至少为 L−d 和 vr。由上式高斯质量下界乘
1−g(1 ms)，仅计完整滞后格即可限制 W 上界。

新增热带至移动边缘相距 Y 至 2Y。垫块展开后两端距离至少 Y+vr 和
2(L−d)+vt，另扣自由高斯落入 [0,u] 的质量来约束保留率上界。平板用
L−u−2Y 的正部作距离下界。按源时刻和滞后平方根分格，解析积分起滑
斜坡、恒定热源及法向核，跨终点格下界不计、上界全计。两侧分别积分
KₛW 与 KₚW 后相减。默认行程与分热份额下，原 128 模态 512 段低估约
1.32 至 2.36 nJ，方向保留。此差额含两种离散影响，未分项；按实数
推导，浮点计算未作外向舍入，不外推至摇摆路径。

### Separate the clock from the cosine cut / 分离时间与余弦截断

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_clock test_partner_continuous test_partner_cosine test_partner_tail test_partner_normal
for n in 4 16 128; do
    python -Werror -m benchmarks.shoe_partner_clock --bins "$n" --splits 32
done
python -Werror -m benchmarks.shoe_partner_clock --bins 512 --splits 32 --panels 1024 --count 128
```

Use the previous reflected kernels with the cosine solver's midpoint
positions, constant bin fluxes and midpoint exchange. For a unit energy
in bin i the adjoint response in bin j ≥ i includes Δtⱼ/Δtᵢ times
the kernel integral over source bin i up to midpoint j. In particular
the current bin contributes its first half, and the startup bin has
different width. Sum the unrestricted coefficients for both bodies to
bound each row by ηᵢ. Reject an unresolved contraction. Sweep backwards,
initializing the current lower weight to 1−ηᵢ. Use lower weights including
the current one with **lower** overlap masses to bound the current weight
from above. Then use upper weights with unrestricted masses to raise
its lower bound.

For exchange at an arbitrary overlap point the unfolded interval mass
is smallest at the old moving edge, by symmetry and Gaussian decay.
For shoe deposition bound the loss inside [−uⱼ,uⱼ] at the strip ends
and allow additional loss beyond ±(2L−uⱼ). The sheet lower estimate
keeps a central interval. Split each positive-length lag interval
quadratically, using the smallest and largest Gaussian tails per piece
and exact kernel weights. This refinement leaves the midpoint clock
unchanged. The optional continuous calculation uses its own panels.

沿用反射核，位置和换热取原中点，格内热流常值。第 i 格单位热量对
第 j 格的权重含 Δtⱼ/Δtᵢ，核在源格内只积至观测中点。当格只算前半，
起滑格单独计宽。两体不限制重叠的增益和为 ηᵢ，若无法判定收缩则报错。
逆序以 1−ηᵢ 初始化当格权重下界，用含当格的下界乘保留率下界得到
权重上界，再用上界和全质量更新下界。任意换热点在展开区间的保留率
以原移动边缘最低。垫块在热带两端估计落入 [−uⱼ,uⱼ] 的损失，并允许
±(2L−uⱼ) 外全部损失。平板仅用中央区间作下界。按二次分格取各滞后
小格的高斯尾值范围和解析核权重；加密滞后格不会移动中点时钟。

| Bins after startup 起滑后分段 | All-mode midpoint heat 全空间中点流出 nJ |
|---:|---:|
| 4 | 36.143–37.543 |
| 16 | 42.271–43.110 |
| 128 | 45.953–46.414 |
| 512 | 46.494–46.869 |

At 512 bins the all-mode result minus 128 modes is +1.493 to +1.868 nJ.
Continuous minus midpoint at all modes is −0.551 to +0.860 nJ. The time
effect is unresolved. Both differences use the same intermediate result,
so compare the endpoints directly for their sum. Same synthetic scope
and floating limitations as above.
512 段全空间减 128 项为 +1.493 至 +1.868 nJ，全空间连续减中点为
−0.551 至 +0.860 nJ。时间项仍未定号。两差额共用中间结果，总差额
应直接比较两端。限同一合成模型，未作浮点外向舍入。

### Localize missing heat near the edge / 限制边缘损失的影响

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_kernel test_partner_clock test_partner_continuous test_partner_cosine test_partner_tail test_partner_normal
for n in 128 512 1024 2048 4096; do
    python -Werror -m benchmarks.shoe_partner_kernel --bins "$n" --panels 32768 --strips 128
done
```

Use all transverse modes. The preceding bounds allowed the worst
exchange location everywhere. Separate a scalar calculation covering
both entire surfaces, then bound its residual with distance from the
moving edge. Work after the startup ramp first. The backward weights
are independent of earlier deposition. Bound the omitted ramp using
its actual energy and both full gains, including the unequal first
row on the midpoint clock.

**Full weight.** Write K for the two overlap kernels added together,
K₀ for the full kernels acting on time alone and M = K₀−K on time-only
functions. F = 1−K₀F lies in [0,1]. For equal bins solve the scalar
triangular system including the current half bin. In continuous time
K₀ is the sum of half and first integrals with coefficients
A = h/√(k Cᵥ), B = h/1000. For duration t the integral of F has terms

    (−1)ⁱ binom(i,j) Aʲ Bⁱ⁻ʲ t^(1+i−j/2) / Γ(2+i−j/2),    0 ≤ j ≤ i.

Keep i through 12, allowing t η¹³/(1−η) for the tail where η = g(span)
and span excludes both startup intervals. The primitive increases,
so its lag-panel endpoint values bound the source-time integral.

在起滑斜坡后求解，未来权重不依赖先前输入。起滑贡献另按实际能量及
整面增益包围，中点法首行计入不等格宽。K 为两体重叠响应之和，K₀ 为
整面响应，仅作用于时间函数。F = 1−K₀F 取值在 [0,1]。等格时解含当格
半步的三角系统。连续时用半阶和一阶积分的二项式展开求 F 的原函数，
取至 12 阶并计上述余项，按滞后格端点约束其积分。

**Deposition with F.** The extra strip spans distances q in [Y,2Y].
With geometric retreat l and thermal lag r the free shoe loss is
½ erfc((q+l)/√(4Dr)). In continuous time bound the two lag occurrences
separately on each panel and integrate q analytically. For fixed bin
positions subdivide q monotonically and integrate in z = √r. An
antiderivative of erfc(c/z) is z erfc(c/z) − c E₁(c²/z²)/√π.
Reflection returns at most the mass below −u. Integrate
½ erfc((l+2u)/σ) over u ≥ 0 and divide by v, with σ = √(4Dr).
Dropping a negative term gives σ exp(−l²/σ²)/(4v√π).
This also dominates the midpoint sum by convexity. For the far shoe
edge allow a one-sided tail at distance L−d. For the sheet use a
two-sided tail at max(0,L−d−2Y).

新增热带离边缘 q 介于 Y 和 2Y，几何后退 l，热滞后 r。垫块直接漏出
的高斯质量见上式。连续时对滞后格分别包围分子与分母，解析积 q。
中点时固定位置，按 q 单调分格并用上述原函数积滞后平方根。反射补回
至多为落在 −u 以下的质量，其时间积分上界也因凸性约束中点和。
远端和薄板损失另按一侧与两侧高斯尾控制。

**Feedback.** Put δ = W−F, so δ = MF−Kδ. Bound M1 by
m ≤ η and locally by mₛ exp(−γx)+c, x the shoe distance to the moving
edge, γ = v/(4D). For positive geometric lag the free loss at x is
at most the edge loss times exp(−γx) by shifting the Gaussian integral
(l ≥ vr/2). For the same bin use ½ exp(Dγ²r−γx). Integrating these
coefficients gives mₛ. Charge the far shoe tail and both sheet tails
to c, since the sheet has at least l clearance at its moving edge.
Thus m = min(η,mₛ+c) works. The map preserves [−ηm,m], so

    δ ≤ mₛ exp(−γx) + c + η²m.

For a subsequent shoe impulse, bound the expected exponential on
overlap by integrating over the free coordinate y and its reflection
2L−y. On [−L,3L] their exponentials sum to at least the folded weight.
Other images cost at most erfc(L/σ). The free Gaussian moment gives

    min(1, exp(−γl+Dγ²r) (1+exp(−γ(L−d))) + erfc(L/σ)).

Denote its integral against the shoe response by R. Use the whole
sheet gain P and shoe gain S. Then Kδ ≤ mₛ(R+P)+η(c+η²m).
This bounds the negative correction via δ ≥ −Kδ. Apply the same
weighted estimate to shoe deposition and m to the sheet for the
positive correction. Keep the separate scalar caps ηm and m.

令 δ = W−F，满足 δ = MF−Kδ。用距移动边缘 x 的指数权重限制垫块
漏出，正几何滞后时平移高斯积分，当格另用指数界。余项 c 含垫块远端
及平板两端。映射保持 [−ηm,m]，代回两次得上述局部上界。再传播时，
自由坐标与镜像的指数和覆盖 [−L,3L] 内的折叠值，其余计高斯尾。
积分得 R，平板用整面增益。通过 δ ≥ −Kδ 限制负修正。初始输入同样
对垫块用指数权重、平板用 m。全程保留标量界。

| Bins 分段 | Continuous minus midpoint 连续减中点 nJ |
|---:|---:|
| 128 | +0.58449 to +0.72454 |
| 512 | +0.08967 to +0.20745 |
| 1024 | +0.01339 to +0.12707 |
| 2048 | −0.02259 to +0.08881 |
| 4096 | −0.03965 to +0.07046 |

Continuous heat lies between 46.74260 and 46.79951 nJ in this
calculation. The earlier unresolved 512-bin interval is retained above.
The final two signs remain unresolved. The ramp still uses one midpoint
for every clock. No interval rounding, rocking or measured data.
此计算连续值在 46.74260 至 46.79951 nJ 之间。上节保留原 512 段
未决结果。末两档仍未定号，起滑斜坡始终只用一个中点。未作外向
舍入，未覆盖摇摆或实测。

### Resolve the depth of both bodies / 两体厚度分别求解

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_slab test_partner_kernel test_partner_clock test_partner_continuous test_partner_cosine test_partner_tail test_partner_normal
python -Werror -m benchmarks.shoe_partner_slab
python -Werror -m benchmarks.shoe_partner_kernel --share .5
python -Werror -m benchmarks.shoe_partner_slab --share .5
for b in insulated fixed; do
    python -Werror -m benchmarks.shoe_partner_slab --plate-m .0001 --share .5 --plate-back "$b"
done
```

Keep the uniform synthetic return, diffusion and imposed heat split.
The 20 mm shoe has an insulated rear. Model the plate in depth too,
with insulated or fixed rear temperature (zero increment). A slab
of thickness H multiplies the half-space surface impulse at lag r by

    1 + 2 Σ εʲ q^(j²),    j ≥ 1,    q = exp(−H²/(D r)).

The images at ±2jH have ε = +1 for insulation or −1 for a fixed rear.
Enclose each signed term by the endpoint values on the lag panel.
After N = 24 the absolute remainder is at most
2q^((N+1)²)/(1−q^(2N+3)) at the right endpoint. The kernel is nonnegative
by its normal eigenmode expansion. The tests integrate these modes
independently, allowing for the omitted inverse-square tail.

Use equal remaining-time bins to bound the continuous adjoint. Starting
from [0,1], intersect with ten updates of 1−KW. Remaining bin i minus
lag bin j reaches bins i−j−1 and i−j. Use their extreme bounds, including
the partial final lag bin only for the upper integral. At lag r the two
unfolded endpoint distances at the old moving edge are at least vr and
2(L−d)+vr. The resulting Gaussian mass bounds apply to either surface.
Reject a summed gain upper bound ≥1. Use separate square-root lag panels
for deposition with the same strip loss and fold bounds as above.
If A and B are the positive heat magnitudes with all deposition in
the shoe and plate respectively, share s gives sA−(1−s)B. The zero is
B/(A+B), increasing with B and decreasing with A.

保持合成匀速回程、扩散率及指定分热。20 mm 垫块背面绝热，平板沿法向
独立求解，背面可绝热或固定温度增量为零。厚 H 的板在 ±2jH 处有镜像，
绝热同号，定温交错。上式按滞后格端点分别约束各项，24 项后用几何级数
控制余项。独立校验按法向特征模态积分并计平方反比尾项。

连续伴随按余时等分，从 [0,1] 起与十轮更新区间取交。余时第 i 格减去
滞后第 j 格可达 i−j−1 和 i−j 两格，末格部分积分只计入上界。原移动边
展开后两端距离至少 vr 和 2(L−d)+vr。两面总增益上界达到 1 时报告未决。
沉积另按滞后平方根分格。两体各自全分热所得的正幅值为 A、B，垫块
份额 s 时为 sA−(1−s)B，零点 B/(A+B) 按单调性包围。

| Plate 平板 | Rear 背面 | Equal share heat 均分流出 nJ | Zero share 零点份额 |
|---|---|---:|---:|
| 1 mm | insulated 绝热 | −1.203 to −0.700 | 0.50670–0.51152 |
| 0.1 mm | insulated 绝热 | −3.366 to −2.834 | 0.52613–0.53105 |
| 0.1 mm | fixed 定温 | +0.914 to +1.401 | 0.48609–0.49091 |

At equal shares the earlier half-space and 1 mm averaged sheet give
+25.175 to +25.224 nJ. Resolving both depths reverses the sign.
At the original share 0.8723134332533325 the insulated 1 mm result
remains positive at 37.686–38.212 nJ. The split is an input hypothesis.
No measured interface, rocking feedback or floating-point enclosure.
均分时原半空间与 1 mm 厚度平均模型为 +25.175 至 +25.224 nJ，两体
厚度求解后反号。原份额 0.8723134332533325 下 1 mm 绝热平板仍为
+37.686 至 +38.212 nJ。分热为输入假设，无界面实测、摇摆反馈或浮点包络。

### Pressure-independent material strips / 独立于压力的材料条带

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_stripes test_partner_common_heat test_partner_square
python -Werror - <<'PY'
import json
from benchmarks.shoe_partner_square import motion
with open('../strip52.json','x') as f:
    json.dump({'model':motion(.002,'reset')},f,default=lambda x:x.tolist())
PY
python -Werror -m benchmarks.shoe_partner_common_heat ../strip52.json --strip-order 2 --bins 1 --contrast
python -Werror -m benchmarks.shoe_partner_common_heat ../strip52.json --strip-order 2 --bins 1 --contrast --cuts-m 2e-7 4e-7 .002
```

On the original 10 mm square choose physical cuts along y (axis 0)
or z (axis 1). Place Gauss points on each strip, then split the other
coordinate at the material diagonal and integrate both pieces by Gauss.
The weights include both interval widths. The same rule is used on every
path, independently of the deformed mesh, pressure map or saved times.
This option excludes the end-partition and interior-level options.
All thermal and conductance settings remain available.

For the 2 mm synthetic motion without cuts none of the eight points
returns from outside. The apparent reset-minus-carried work is zero.
Cutting at yield, twice yield and stroke gives 32 points. The sampled
return area becomes 20 mm² and work becomes 799.88 nJ, agreeing with
the independent moving strip integral. This agreement does not verify
the moving nodal heat allocation. The paired outgoing estimate is
−82.0 pJ with an allocation radius over 24 nJ. Test an independent
axis or partition before interpreting narrow fronts.

在原 10 mm 方块上按 y（轴 0）或 z（轴 1）给出材料切点，沿另一坐标
在三角形对角线上分段，两个方向均作高斯求积，计入区间宽度。全程、
各路径共用材料点，独立于变形、压力图和保存时刻。不可同时指定末态
分区或内点加密。热步和热导设置保留。

2 mm 合成运动不切分时八点全未再入，清零减继承的耗散显示为零。按
屈服位移、两倍屈服位移和行程切分后，32 点得到再入面积 20 mm²、
耗散差 799.88 nJ，与独立移动条带积分一致。配对净流出估计 −82.0 pJ，
仅分配半径已超过 24 nJ，不能据总量验证节点分配或判定符号。

### Replay the same deposits across depths / 同一热源逐侧改变厚度离散

Use strip52.json above. This comparison uses the **whole reset cycle**
and reports µJ. It differs from the return-only contrast between laws.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_depth test_partner_stripes test_partner_common_heat test_partner_square
python -Werror -m benchmarks.shoe_partner_depth ../strip52.json --strip-order 2 --cuts-m 2e-7 4e-7 .002 --bins 1 --depth 1 0 --depth 2 0 --depth 2 2 --depth 8 2 --depth 8 8 --depth 16 8 --depth 16 16 --depth 32 16 --depth 32 32
```

Keep the same surface triangles, total 0.07198880008 J, moving heat
allocation and mean contact matrices. The shoe is 20 mm thick and
the plate 1 mm, insulated away from contact. Each pair gives layer
counts with spacing graded quadratically from the interface. Plate
count zero uses the averaged sheet. Volumes use linear tetrahedra with
lumped heat capacity. Diagonalize each bin in the capacity metric.
For rate λ and duration Δ, set z = −λΔ. A modal source contributes
φ₁(z) to the end and φ₂(z) to the time mean per projected joule,
where φ₁ and φ₂ integrate exp(zu) and (1−u) exp(zu) on [0,1].
Use confluent hypergeometric functions to keep their zero-rate limits.
Propagate sensitivities backwards. The tests compare a separate
augmented matrix exponential. With identical deposits the sensitivity
**difference** acts on the same allocation error. For distinct paths
allow independent allocation errors.

采用上述 strip52.json **清零全周期**，单位 µJ。固定两面三角形、总热量
0.07198880008 J、移动热源分配和各格平均接触矩阵。垫块厚 20 mm，
平板厚 1 mm，非接触边界绝热。从接触面起按二次规律布层，平板层数为
零时沿用平均薄板。实体用一次四面体和集中热容。每格按热容度量分解，
通过合流超几何函数求末态和均值对模态热源的响应，保留零率极限。
反传灵敏度并与另一路增广矩阵指数比较。同一热源改厚度时，灵敏度之差
作用于同一分配误差。不同路径则允许分配误差各自变化。

| Shoe / plate layers 垫块 / 平板 | Out 流出 µJ | Change from previous ± shared radius 相对上行变化与共用半径 µJ |
|---|---:|---:|
| 1 / 0 | −17.033 | — |
| 2 / 0 | +180.580 | +197.613 ± 0.002 |
| 2 / 2 | −316.063 | −496.643 ± 12.165 |
| 8 / 2 | +2721.691 | +3037.754 ± 0.333 |
| 8 / 8 | +2427.264 | −294.428 ± 8.943 |
| 16 / 8 | +3873.151 | +1445.888 ± 0.146 |
| 16 / 16 | +3847.360 | −25.791 ± 1.963 |
| 32 / 16 | +4230.083 | +382.723 ± 0.066 |
| 32 / 32 | +4221.687 | −8.396 ± 1.014 |

Both coarse reversals and large later shifts persist under allocation
uncertainty alone. This uses just one heat bin per stroke. The radii
exclude time, chord, spatial quadrature, mesh, equilibrium and rounding
errors. No measured data. Check units before comparing with pJ contrasts.
仅计分配误差，粗网格反号与后续大幅变化均保留。每程只用一个热步。
半径未含时间、弦、空间求积、网格、平衡或舍入误差。非实测。与 pJ
差值对照前需核对单位与比较对象。

### Which body's capacity changes a path contrast? / 哪一侧热容改变路径差值？

Reuse the [three reset paths](https://github.com/JunLin615/os-physics/issues/78#issuecomment-8220027358).
Use the same order of paths (original, split, corrected). The cuts are
on the material y axis, independent of end pressures. For each volume
the consistent capacity per tetrahedron is Cᵥ V (I + 11ᵀ)/20. Its row
sums give the lumped capacity. Plate count zero keeps the original sheet.
The reverse propagation uses the full capacity matrix to convert the
initial temperature functional from modal to physical coordinates.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_depth test_partner_stripes test_partner_common_heat test_partner_square
python -Werror -m benchmarks.shoe_partner_depth ../shoe51.json --strip-order 6 --cuts-m 1e-5 2e-5 3e-5 --capacities --depth 1 0 --depth 2 0 --depth 2 2 --depth 8 8 --depth 16 16 --depth 32 32
```

Read cases → corrected → depths → contrasts → split → capacity_changes.
Each path_difference_J uses the indicated consistent capacities.
change_J subtracts the lumped path difference. The interaction subtracts
the two single-body changes from the joint change. Within a path use
the same deposition error for every capacity choice. Between paths add
the two allocation radii. All table values are **nJ**.

沿用上面的三条清零路径，按原始、插点、校正排列。材料 y 切点独立
于末态压力。四面体一致热容按上式，行和为集中热容，平板层数零时
保留原薄板。反传时用完整热容矩阵将初始温度泛函转回物理坐标。
path_difference_J 为校正减插点；change_J 再减去集中热容时的路径差。
交互项为同时改变两侧的变化量减去各自单改的变化量。同一路径在各
热容方案间共用分配误差，两条路径之间半径相加。下表单位 **nJ**。

| Layers 层数 | Lumped 集中 | Consistent shoe 仅垫块一致 | Both consistent ± radius 两侧一致与半径 | Interaction ± radius 交互项与半径 |
|---|---:|---:|---:|---:|
| 2 / 2 | −1.716 | +1.504 | −1.581 ± 1.631 | +0.00141 ± 0.00284 |
| 8 / 8 | +30.347 | +57.097 | +54.864 ± 1.927 | −0.36028 ± 0.02068 |
| 16 / 16 | +54.677 | +68.112 | +65.633 ± 1.941 | −0.13408 ± 0.01232 |
| 32 / 32 | +57.941 | +68.340 | +65.928 ± 1.948 | −0.14888 ± 0.01081 |

At 2/2 the two-body result still includes zero. At 32/32 the change
from lumping both to consistent storage is +7.987 ± 0.744 nJ for
allocation alone. The 16/16 to 32/32 difference is smaller than the
change in capacity treatment. Keep the coarse in-plane mesh, 288
material samples, one-way prescribed motion and eight heat bins in mind.
No spatial, temporal, equilibrium or floating-point certificate.
2/2 时两侧一致的区间仍跨零。32/32 时两侧由集中改为一致，差值变化
+7.987 ± 0.744 nJ，仅含分配误差。16/16 到 32/32 的变化小于更换热容
处理的影响。仍用粗面网格、288 个材料点、给定运动单向回放和八个热格，
未约束空间、时间、平衡或浮点误差。

### Hold slip fixed as the thermal face changes / 固定滑移加密垫块热面

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_face test_partner_depth test_partner_stripes test_partner_common_heat test_partner_square test_partner_temperature test_partner_adjoint
python -Werror - <<'PY'
import json
with open('../shoe51.json') as f:
    paths=json.load(f)
with open('../paired52.json','x') as f:
    json.dump({k:paths[k] for k in ('split','corrected')},f,allow_nan=False)
PY
for n in 2 3 4; do
    python -Werror -m benchmarks.shoe_partner_face ../paired52.json --strip-order 6 --cuts-m 1e-5 2e-5 3e-5 --depth 8 8 --plane "$n" --consistent
done
```

Keep all 288 material samples and their original mechanical traces.
Apply each shoe deposit at the same reference point using the refined
thermal basis. Interpolate the deformed shoe onto that mesh for contact
clipping against the original two plate triangles. Let P interpolate
the coarse trace onto the refined one (identity on the plate). Check
the maximum entries of Pᵀq_f−q_c and PᵀG_fP−G_c for each bin in
restriction_J and restriction_W_K. This checks the applied loads and
the exchange law on coarse fields. The thermal solution can still move.
Compare corrected minus split in nJ with consistent capacity. The
change relative to the original mesh uses shared allocation errors
within each path and independent errors between the paths.

固定 288 个材料点和原机械轨迹。在同一材料位置按细热网格基函数分配
垫块热源，将垫块变形插到细网格后与平板原两三角形裁切积分。P 为粗至
细插值，平板侧恒等。逐热格检查源向量和接触矩阵按上式回投的最大项。
这只核对粗场上的输入和换热律，热解仍会变化。下表为一致热容下的
校正减插点，单位 nJ。相对原网格的变化在路径内共用分配误差，路径间
按独立误差相加。

| Divisions per axis 每轴格数 | Difference 差值 | Change ± allocation radius 变化与分配半径 |
|---:|---:|---:|
| 1 | +54.864 | — |
| 2 | +56.107 | +1.2434 ± 0.0443 |
| 3 | +46.280 | −8.5841 ± 0.0568 |
| 4 | +44.903 | −9.9604 ± 0.0589 |

The two restriction discrepancies stay below 7e−21 J and 2e−16 W/K.
The first change points opposite to both later changes. The plate
mesh, source sampling and prescribed motion remain fixed, with no
equilibrium correction or continuum error bound.
两项回投偏差分别小于 7e−21 J 和 2e−16 W/K。首次变化与后两档反向。
平板网格、热源采样和指定运动未变，无再平衡和连续体误差界。

### Refine the moving plate independently / 单独加密移动平板热面

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_contact_trace test_partner_face test_partner_depth test_partner_stripes test_partner_common_heat test_partner_square test_partner_temperature test_partner_adjoint
for n in 1 2 3; do
    python -Werror -m benchmarks.shoe_partner_face ../paired52.json --strip-order 6 --cuts-m 1e-5 2e-5 3e-5 --depth 8 8 --plane "$n" --plate-plane 2 --consistent
done
```

For projected work bins set allocation_pieces=True on
os_physics.contact_trace.trace to retain the positive last-leg
contributions separately. Each record gives the zero-based bin and
platen node indices, fractional leg interval, work_J_m2 and the
dimensionless barycentric centre and radius. The interval covers
the integration piece and may include sticking. The default omits
these records. Thermal subdivision does not split the shear history.

On an m by m plate let Y and Z be the two material coordinates divided
by grid spacing, relative to a node. Its weight is
max(0, 1−max(|Y|,|Z|,|Y−Z|)). On each original triangle the changes
in those three arguments equal the three barycentric changes times
m, up to sign and permutation. Expand the inner maximum by m times
the largest recorded radius and clip the resulting weight range to
[0,1]. Evaluate the trial weight at the recorded centre. For a shared
change from coarse to refined apply the refined allocation envelope
to the fine sensitivity minus the interpolated coarse sensitivity.
The same allocation realizes both because coarse hats restrict
exactly from their values at fine nodes.

在投影分格模式下给 trace 加 allocation_pieces=True，逐项保留末段正功
分配。字段为从零开始的格号、平板节点号、段内归一化区间、面耗散
work_J_m2 和无量纲重心坐标中心及半径。区间内可含黏着期。默认不输出。
热网格细分不切断原剪切历史。

相对平板节点的两方向坐标除以细网格间距后记为 Y、Z。原三角形内
Y、Z、Y−Z 的变化绝对值等于三个重心坐标变化绝对值乘 m（次序可变）。
因此以上节点形函数内层最大值可按原最大半径乘 m 扩展，权重范围与
[0,1] 取交。以原记录中心求名义权重。粗基函数能由细节点精确插值，
故共用分配变化时把细灵敏度减去插值后的粗灵敏度，再用细网格分配
包络约束差值。

| Shoe / plate divisions 垫块 / 平板格数 | Corrected minus split 校正减插点 nJ | Shift from 1/1 相对 1/1 变化 nJ |
|---|---:|---:|
| 1 / 2 | +53.926 | −0.938 ± 2.919 |
| 2 / 2 | +55.203 | +0.339 ± 2.752 |
| 3 / 2 | +45.379 | −9.485 ± 2.723 |

Only 3/2 resolves a change under these allocation bounds. All other
limitations from the previous section still apply.
仅 3/2 在上述分配包络下分辨出变化。上节其他限制不变。

### Keep each piece of work local / 逐片保留做功位置

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_contact_trace test_partner_face test_partner_depth test_partner_stripes test_partner_common_heat test_partner_square test_partner_temperature test_partner_adjoint
for n in 1 2; do
    for m in 1 $((4*n)); do
        python -Werror -m benchmarks.shoe_partner_face ../paired52.json --strip-order 6 --cuts-m 1e-5 2e-5 3e-5 --depth 8 8 --plane "$n" --plate-plane 2 --consistent --piece-bounds --allocation "$m"
    done
done
```

For each work piece, intersect the original barycentric box with
its simplex. In the refined plate coordinates all bounding lines have
constant Y, Z or Y−Z. Add the integer lines of these three families
over that box. The scalar response is affine in each resulting polygon
because the thermal basis is P1. Evaluate at all feasible intersections
of two different families. Taking the extreme values times that piece's
work bounds its integral, including work that crosses several fine faces.
Use the fine response minus the coarse interpolant for the change, then
subtract the two paths' intervals. The test includes an independent exact
integral at constant slip by splitting at all hat breakpoints.

逐片将重心坐标范围与原三角形取交。在细网格坐标里，各边分别是
Y、Z、Y−Z 为常数的直线。叠加这三组整数格线，所得每个多边形上
标量响应均为仿射函数。枚举不同线族的可行交点，取极值乘该片
耗散量，约束跨细网格三角形的热源贡献。变化量使用细响应减粗
响应插值，再将两路径的区间相减。测试另按形函数全部折点分段，
对恒速滑移独立解析积分。

| Grids 网格 | Allocation splits 分配细分 | Change from 1/1 by piece 逐片相对 1/1 变化 nJ |
|---|---:|---:|
| 1 / 2 | 1 | −3.12209 to +1.24625 |
| 1 / 2 | 4 | −1.48654 to −0.39015 |
| 2 / 2 | 1 | −1.73282 to +2.41164 |
| 2 / 2 | 8 | +0.07877 to +0.59921 |

At 2/2 and eight splits the earlier pooled interval +0.33899 ± 0.34585
nJ still includes zero. The per-piece interval excludes it for allocation
alone. These are real-arithmetic arguments for the prescribed piece
losses. Evaluation includes a small slack for accepting intersection
candidates and lacks outward rounding. No spatial, shear-chord, time
bin or equilibrium error is bounded.
2/2 分八段时原合并区间 +0.33899 ± 0.34585 nJ 仍跨零，逐片区间
仅对分配误差排除零。按给定逐片耗散的实数模型推导。浮点评估时
接纳交点留有少量余量，无外向舍入。未约束空间、剪切弦、热格或
平衡误差。

### Do the two face refinements add? / 两侧面内加密的影响可以相加吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_contact_trace test_partner_face test_partner_depth test_partner_stripes test_partner_common_heat test_partner_square test_partner_temperature test_partner_adjoint
for n in 2 3; do
    python -Werror -m benchmarks.shoe_partner_face ../paired52.json --strip-order 6 --cuts-m 1e-5 2e-5 3e-5 --depth 8 8 --plane "$n" --plate-plane 2 --consistent --piece-bounds --mixed
done
```

Read pairs → 0 → effects. For the same material points use grids
(1,1), (n,1), (1,m) and (n,m). Build the two intermediate contact
operators by restricting the finest clipped operator to the relevant
trace. Interpolate each source sensitivity to the common (n,m) grid.
For each path form the interaction g(n,m)−g(n,1)−g(1,m)+g(1,1) **before**
applying the piece envelopes. This gives the change in the shoe
refinement effect when the plate is refined, and equally the change
in the plate effect when the shoe is refined. Path intervals remain
independent. The test compares both first changes with separate clipping
and solves, including different division counts.

读取 pairs → 0 → effects。共用材料点，取 (1,1)、(n,1)、(1,m)、(n,m)
四组热网格。中间两组换热矩阵由最细的裁切矩阵回投。各组灵敏度都插值
到 (n,m)，逐路径先求交互项 g(n,m)−g(n,1)−g(1,m)+g(1,1)，再应用逐片
包络。它表示平板加密前后垫块加密效果的变化，反序也相同。路径之间
仍独立。测试另用两侧分别裁切和独立求解核对首项，并覆盖不同格数。

Repeat with `--allocation 4` added. At (2,2) this gives a shoe effect
of +1.23227 to +1.25450 nJ on the original plate and +1.24927 to
+1.30547 nJ after refining the plate. The separate intervals overlap.
Using one allocation for both resolves a positive interaction even
though the total shift at four splits still spans zero.
重复时加 `--allocation 4`。在 (2,2) 下，垫块加密引起的变化在原平板上
为 +1.23227 至 +1.25450 nJ，在加密平板上为 +1.24927 至 +1.30547 nJ。
两个区间重叠。共用同一分配后交互项为正，但四分配的总变化仍跨零。

| Grids 网格 | One split interaction 单段交互 nJ | Four splits 四段交互 nJ |
|---|---:|---:|
| 2 / 2 | −0.03370 to +0.10163 | +0.01699 to +0.05098 |
| 3 / 2 | −0.05344 to +0.12758 | +0.01438 to +0.05982 |

These changes describe discretization of a prescribed synthetic motion
with fixed input work. Only the allocation uncertainty is included.
以上为给定合成运动和固定耗散下的离散影响，仅计分配误差。

### Which thermal clock changes the reading? / 单独加密功率与热导的时钟

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_partner_heat_bins test_contact_trace test_partner_face test_partner_depth test_partner_stripes test_partner_common_heat test_partner_square test_partner_temperature test_partner_adjoint
for n in 8 16; do
    python -Werror -m benchmarks.shoe_partner_face ../paired52.json --strip-order 6 --cuts-m 1e-5 2e-5 3e-5 --depth 8 8 --plane 2 --plate-plane 2 --consistent --piece-bounds --time-group 2 --bins "$n" --allocation "$((16/n))"
done
```

Use 16 allocation intervals per stroke in both runs. For each fine
thermal clock, group equal bins within each motion leg. Denote group
averaging with repetition by P. For fine contact matrices G, let
g(G) give the sensitivity to the fine joule inputs. P is symmetric.
Hence with both power and contact coarse, the sensitivity is P g(P G).
Changing power timing only gives g(P G). Changing contact timing only
gives P g(G). Changing both gives g(G). The test checks these four
combinations by separate forward augmented exponentials including a
direct long step. The grouped contact uses the mean of the same fine
integrals. A fresh four-point quadrature over a longer bin can differ.
These comparisons neither bound quadrature error nor extrapolate
the continuous-time result.

两次均固定每程 16 个移动分配区间。在每条运动段内给等长细格分组，
P 为取组均值并复制回各细格的对称算子。细热导矩阵为 G，热量灵敏度
为 g(G)。功率与热导都取粗格时得 P g(P G)，仅功率加密得 g(P G)，
仅热导加密得 P g(G)，两者都加密得 g(G)。测试分四路用正向增广矩阵
指数核对，包含直接长步。粗热导沿用细格裁切积分的组均值，另在长格
上四点求积可能不同。未约束求积误差，也未外推连续时间。

Read pairs → 0 → effects → time_* → piece_J. These are changes in
corrected minus split heat on 2/2 thermal faces, in **pJ**. The total
uses one shared allocation within each path. The separate endpoints
need not add because they can use different assignments.
读取上述字段。下表为 2/2 热面上校正减插点的变化，单位 **pJ**。
总量在路径内共用同一分配，分项端点可能取自不同分配，不能直接相加。

| Heat bins per stroke 每程热格 | Power 功率 | Contact 热导 | Interaction 交互 | Total 总量 |
|---|---:|---:|---:|---:|
| 4 → 8 | −345.49 to −261.97 | +493.92 to +495.77 | −8.006 to −5.280 | +142.79 to +226.14 |
| 8 → 16 | −99.98 to −56.85 | +122.40 to +122.90 | −2.595 to −1.731 | +20.53 to +63.62 |

The finer power history alone moves the result opposite to the finer
conductance. These signs concern supplied motions, mesh, quadrature and
a fixed source rule with only the moving allocation allowed to vary.
仅加密功率与仅加密热导方向相反。限给定运动、网格、求积和固定材料
采样规则，误差仅计移动分配。

### Reintegrate the long contact bin / 独立重算长格接触积分

Repeat the preceding two commands for shoe_partner_face with
`--order 4`. For each long interval reuse its total nodal deposits
and clip the moving interfaces at four new Gauss times. Propagate with
one long exponential. Compare this with averaging the two short contact
integrals and keeping the same constant power. Inspect contact_gap_W_K
per path for the largest contact matrix entry difference over all bins.
In pairs → 0 → effects read time_grouped_minus_direct (averaged minus
fresh long) and time_direct_total (fine minus fresh long). Both use
shared work pieces within each path. The test compares with a separate
run on long bins using matching allocation cuts and deliberately low
quadrature order.

在上一节两次 shoe_partner_face 命令中加 `--order 4`。每个长格保持节点
总热量，在四个新高斯时刻裁切重叠区并用一个长步指数推进。对照短格
积分取均值且功率相同的结果。逐路径 contact_gap_W_K 为各格接触矩阵
逐项差值绝对值最大值。路径对中 time_grouped_minus_direct 为合并减
长格独算，time_direct_total 为细格减长格独算，两者在路径内共用做功
片段。测试还用刻意低阶的求积和相同分配切点在长格独立复算。

| Heat bins 每程热格 | Max gap 最大差 W/K | Grouped minus direct 合并减独算 pJ | Fine minus direct 细格减独算 pJ |
|---|---:|---:|---:|
| 4 → 8 | 1.339e−6 | −1.57430 to −1.56581 | +141.22 to +224.57 |
| 8 → 16 | 1.039e−7 | −0.29626 to −0.29599 | +20.24 to +63.33 |

Only the moving allocation has an uncertainty interval. The quadrature
differences are observed contrasts, with no bound on either rule.
仅移动分配带有不确定区间。求积差异为观察到的对照值，不构成任一
规则的误差上界。

### Returning the thermal field to the saved motion / 热场回传到已存位移

```
python -Werror -m benchmarks.shoe_partner_return /tmp/paired52.json --strip-order 6 --reference
python -Werror -m benchmarks.shoe_partner_return /tmp/paired52.json --strip-order 6 --lumped
```

Use the corrected reset path above, four bins per stroke, eight layers on
each side and two subdivisions along each face axis. An augmented matrix
exponential advances temperatures and their bin means on the same assembled
operators as the reverse calculation. The largest exchange discrepancy is
9e−20 J or less. At saved phases evaluate the original shoe tetrahedral
and sheet basis P on each refined grid. Average divides each row of PᵀC by
its sum. Fit solves with PᵀCP instead. Both add a uniform temperature per
body to restore stored heat on the old capacities (error ≤1.1e−19 J).
These are discrete transfers on nonnested grids. Rechecking the original
endpoint partitions gives a peak fixed force residual of 8.14e−11 N or
less. The common source on the original thermal model gives 2.2891e−5 N.

采用上文 corrected 重置轨迹，每程四格，两侧各八层，面内各轴二分。
对相同组装矩阵用增广指数独立推进温升和格内均值，与反向算法的交换量
相差至多 9e−20 J。在已存相位上，将原靴体四面体和平板薄片基函数 P
取值于细网格。平均法将 PᵀC 各行归一化，拟合法以 PᵀCP 为系数矩阵
求解。两法均逐体加均匀温差恢复原热容下的储热，误差 ≤1.1e−19 J。
这是非嵌套网格上的离散传递。复算原端点分区最大固定力残差 ≤8.14e−11 N，
在原热模型换用共同热源后为 2.2891e−5 N。

| Capacity 热容 | Fine min rise 细网格最小温升 K | Average 平均 N | Fit 拟合 N | Fit min rise 拟合最小温升 K |
|---|---:|---:|---:|---:|
| Consistent 一致 | −0.00373523 | 0.00203302 | 0.00679282 | −0.00093109 |
| Lumped 集中 | 0 | 0.00167572 | 0.00516244 | −0.00038091 |

The peaks show residuals at frozen displacements. Negative numerical
rises survive fitting even with nonnegative lumped snapshots. No clipping,
mechanical rebalance or measured validation.
表中力为固定位移下的峰值残差。集中热容快照非负时拟合仍出现数值负温升。
未截断、未重新求力平衡、无实测验证。

### Separating thermal capacity from transfer / 分离热容与回传

Use the same trajectory and friction sources. Cross both evolution
capacities with both transfer matrices, keeping the uniform energy repair
in all four runs. The two diagonals reproduce the previous procedure.

使用同一轨迹和摩擦热源，分别组合两种推进热容和两种回传权重。
四种组合均保留均匀储热补偿，对角两项即上文原算法。

```sh
for weights in consistent lumped; do
  python -Werror -m benchmarks.shoe_partner_return /tmp/paired52.json --strip-order 6 --transfer "$weights"
  python -Werror -m benchmarks.shoe_partner_return /tmp/paired52.json --strip-order 6 --transfer "$weights" --lumped
done
python -Werror -m unittest discover -s tests -p test_partner_return.py
```

Compare fine_min_K (before transfer), raw_min_K (before uniform shift)
and min_K per body. Row sums of the two capacity matrices coincide, so
only the transfer changes at fixed evolution. For a unit rise on one
fine shoe node at a time (three layers and two divisions per lateral
axis), the raw weighted average is nonnegative to roundoff. Under either
metric at least one raw fit goes below −0.01 K. A negative reconstructed
rise can therefore originate in the fit even without thermal evolution
or energy repair. Keep the signed values.

逐体比较细网格 fine_min_K、均匀补偿前 raw_min_K 与补偿后 min_K。
两种热容矩阵行和相同，固定推进时只有传递改变。靴体取三层、面内
各轴二分，逐个细节点施加单位温升。原始加权平均在舍入范围内非负，
两种权重的原始拟合均至少有一次低于 −0.01 K。即使无热演化和储热
补偿，拟合本身也可能造成负温升。保留符号。

### Integrating across nonmatching cells / 非匹配单元交叠积分

```sh
python -Werror -m unittest discover -s tests -p test_partner_moments.py
python -Werror -m benchmarks.shoe_partner_return /tmp/paired52.json --strip-order 6 --transfer overlap
python -Werror -m benchmarks.shoe_partner_return /tmp/paired52.json --strip-order 6 --transfer overlap --lumped
```

Scale each brick to the unit cube. Split each fine tetrahedron at the
two coordinate ordering planes of each target simplex. For a piece of
volume V the P1 product integral uses V (1 + δᵢⱼ) / 20. This gives the
cross matrix B and coarse Gram matrix G, divided by the brick volume.
Average uses B divided by row sums of G, fit uses G⁻¹B. Each conserves
heat without a uniform repair because each basis sums to one. Only average
has nonnegative weights by construction. Also save six exact-in-arithmetic
P1 means per body in mechanical cell order, shoe first. Check an internal
depth kink against one-dimensional integrals over ordered coordinates.
These checks concern interpolation and integration, not PDE convergence.

将两体分别归一化到单位立方体。按每个目标单元的两个坐标排序面分割
细四面体。体积 V 的子块上，P1 基函数乘积积分为 V (1 + δᵢⱼ) / 20。
将交叉矩阵 B 和粗网格格拉姆矩阵 G 除以整块体积。平均法将 B 各行除以
G 对应行和，拟合法取 G⁻¹B。因各套基函数之和恒为一，两法无需均匀
补偿即守热，仅平均法的构造保证权重非负。另按力学单元顺序保存靴体、
平板各六个 P1 体平均值，除舍入外精确。用有内部折点的深度分布与
排序坐标的一维积分核对。仅检验插值和积分，未证明热方程收敛。

### Cell thermal loads / 单元热载荷

Use the overlap commands above. With constant elasticity, thermal expansion
and strain-displacement matrices inside each mechanical tetrahedron, the
load is V Bᵀ D α times its volume-mean rise. The platen can now use the
full depth field for this load, bypassing the uniform sheet. The direct
path stores **cell-average** shoe stress and the platen energy of a field
constant per cell (mean_field_energy_J). Actual energy needs the missing
within-cell variance. For each save, direct_components_N lists the free
residuals in equation order on the shoe then platen. At the same motion,
subtract each projected residual from this vector before taking a peak.
Thus load_minus_direct_N is the projected thermal load minus the direct
one, and load_error_N is its infinity norm. This compares thermal loading
within a fixed displacement space, without bounding mechanical mesh error.
Check the affine load against the older nodal and sheet implementations
with `python -Werror -m unittest discover -s tests -p test_partner_direct.py`.

使用上文 overlap 命令。力学四面体内弹性、膨胀系数和应变位移矩阵
恒定时，热载荷为 V Bᵀ D α 乘单元体平均温升。平板可直接用全深度场
求热载荷。靴体报告单元平均应力，平板仅报告各单元取常值时的能量
mean_field_energy_J，完整能量还需要单元内温升方差。每个时刻的
direct_components_N 按自由方程顺序先列靴体再列平板。相同位移下，
先将直接法残差逐分量减去投影法残差，再取峰值。load_minus_direct_N
为投影热载减直接热载，load_error_N 为其无穷范数。只比较相同位移空间
上的热载，不能据此界定力学网格误差。上述测试用仿射温场与原节点和
薄片算法独立核对。

### Rechecking after motion changes / 更新位移后复核

```sh
python -Werror -m unittest discover -s tests -p test_partner_rebalance.py
python -Werror -m benchmarks.shoe_partner_rebalance /tmp/paired52.json --passes 1
```

Start with full-depth thermal loads. Each pass rebalances the mechanical
history, rebuilds the common sliding source and pressure-dependent exchange,
advances heat from the initial state and audits the new loads on the same
displacements. Read fixed_temperature_N before the heat update and updated_N
afterward. A pass closes only if both the largest change in fine endpoint
temperatures and the largest updated residual meet their tolerances.
The default 1e−10 K and 1e−10 N match the trajectory study. Keep
pair_exceeded flags visible. This tests a discrete fixed point, without
bounding material allocation, contact integration or mesh errors. The short
test substitutes a prescribed square and mock force checks to isolate the
stopping rule. It gives no evidence of rocking-path convergence.

先按全深度热载重求整段力学平衡，再用新位移重建共同滑移热源与压敏
换热，重新从初态求热并在相同位移上复核热载。fixed_temperature_N 是
更新前的力残差，updated_N 为更新后残差。只有细网格在各力学时刻的
最大温差和更新后最大力残差均满足容差才判收敛。默认沿用 1e−10 K、
1e−10 N。保留 pair_exceeded 标记。只检验离散不动点，不包含材料分配、
接触积分和网格误差。短测试用指定方板路径和模拟力检查单独验证终止
逻辑，不能证明摇摆路径收敛。

### Frozen corrected path / 固定修正轨迹

```sh
seed=benchmarks/data/shoe_partner_reset.json
python -Werror -m benchmarks.shoe_partner_return "$seed" --strip-order 6 --transfer overlap
python -Werror -m benchmarks.shoe_partner_rebalance "$seed" --passes 1
# Optional regeneration from the original two-path input above
python -Werror -m benchmarks.shoe_partner_seed /tmp/paired52.json | cmp - "$seed"
```

The first two commands use archived synthetic inputs, so a user need
not solve the earlier reset path before testing a different thermal model.
The small file keeps the corrected displacements, surface charts, force,
last residual per save and contact parameters from the paired52 input
identified by source_sha256. It omits the split path and iteration logs.
Replaying all five saves at fixed displacement on the reference stack
reproduces both charts and each total contact force exactly. The saved
residuals refer to the previous heat model. Audit each new thermal load
before making an equilibrium claim.

前两条命令直接使用存档合成输入，检验其他热模型时无需先重求原重置
路径。小文件从 source_sha256 对应的 paired52 输入保留修正位移、表面
坐标、力、各时刻末次残差和接触参数，省去 split 路径和迭代记录。
参考环境按固定五时刻位移重算，两面坐标和各时刻接触合力均完全相同。
原残差仅对应旧热模型，新热载须重新核对平衡。

### Irreducible sheet load error / 薄片热载不可消除的误差

```sh
seed=benchmarks/data/shoe_partner_reset.json
python -Werror -m benchmarks.shoe_partner_return "$seed" --strip-order 6 --transfer overlap > /tmp/full-depth.json
python -Werror -m benchmarks.shoe_partner_sheet_limit /tmp/full-depth.json
python -Werror -m benchmarks.shoe_partner_rebalance "$seed" --passes 4
```

For the other capacity add --lumped to the first Python command. At
fixed corrected motion, let m denote the six full-depth platen means in
K, P the sheet-to-cell average and H the eight distinct signed free-load
components in the script, scaled by 7/30 N/K. The remaining four lateral
components duplicate these up to sign. The vector W = (0,1,−1,0,0,0,20,−20)
satisfies WHP = 0. Any sheet misses at least (7/30)|WHm|/42 N in peak
component error. For nonnegative rises with equal heat, row zero of HP plus
2.5 times the column sums of P gives (−5,0,0,0). This adds a lower estimate
(7/30)[(Hm)₀ + 2.5 Σm] N. Test the identities and columns against full
assembly. A linear program minimizes the maximum absolute component subject
to equal heat, then the script recomputes each candidate's error and heat.

对照热容在第一条 Python 命令加 --lumped。固定修正位移，m 为平板六个
全深度单元均温（K），P 为薄片节点到单元均值的矩阵，H 为脚本中八个
独立列出的自由热载分量，乘 7/30 N/K 得实际单位。另四个横向分量仅
符号相反。向量 W = (0,1,−1,0,0,0,20,−20) 满足 WHP = 0，故任何薄片
的最大分量误差均不小于 (7/30)|WHm|/42 N。若温升非负且守热，HP 首行
加 P 各列和的 2.5 倍为 (−5,0,0,0)，另有下限 (7/30)[(Hm)₀ + 2.5 Σm] N。
测试按完整组装核对矩阵与恒等式。用线性规划最小化守热条件下的最大
绝对分量误差，再复算候选误差与储热。

| Final snapshot 末时刻 | Signed 可负 mN | Nonnegative 非负 mN |
|---|---:|---:|
| Consistent 一致 | 0.0951935 | 1.314804 |
| Lumped 集中 | 0.105199 | 1.519818 |

Lower estimates and candidates agree to the shown digits at this save,
with heat defects below 2e−20 J. The signed candidates have negative nodes.
The formulas apply to fixed input moments and this specific platen, with no
floating-point certification. At earlier saves the nonnegative bound need
not be sharp. No inference about motion error follows from these load bounds.

末时刻下限与候选复算在表中精度一致，热差低于 2e−20 J，可负候选均有
负节点。公式限本平板和指定温度矩，未认证舍入。较早时刻非负下限
未必可达，也不能由热载下限推断位移误差。

### Rebalanced reset history / 重置路径重平衡

On the consistent run with direct cell loads, the initial 3.640315 mN
peak free residual falls to 9.3522e−11 N or less in the first mechanical
solve. Rebuilding heat raises it to 1.56959e−8 N with a 6.68110e−7 K
update. The first pass fails. The second pass meets both original 1e−10
limits at 8.67182e−11 N and 5.67614e−12 K. Final work 306.541326 µJ and
net shoe outflow 20.475061 µJ refer to the updated path. The three
intermediate saves still exceed the old 3.05 µm pairing diagnostic. This
is convergence of the discrete feedback only, with moving partners.

一致热容配直接热载，初始最大自由残差 3.640315 mN，首轮力学求解降至
9.3522e−11 N 以内，重建热源后却升至 1.56959e−8 N，温差 6.68110e−7 K，
首轮失败。第二轮为 8.67182e−11 N 和 5.67614e−12 K，满足原两项 1e−10
限值。最终更新路径做功 306.541326 µJ，靴体净流出 20.475061 µJ。
三个中间时刻仍超过旧 3.05 µm 配对偏移诊断。只表明移动配对下离散
反馈收敛。

### Allocation ranges for the sheet bounds / 薄片下限的分配区间

```sh
seed=benchmarks/data/shoe_partner_reset.json
python -Werror -m benchmarks.shoe_partner_sheet_bounds "$seed"
python -Werror -m benchmarks.shoe_partner_sheet_bounds "$seed" --lumped
```

For each contrast above, propagate its linear functional backward through
the binned heat operators. Combine force components before ranging each
common work piece over its moving allocation envelope. Compare the centre
against a forward augmented exponential (difference below 1.61e−17 N).
Taking the distance of the first interval from zero and the lower end of
the second gives conservative floors at the final save, in mN.

将上文两个线性对照分别沿热格算子反向传播。先合并力分量，再对每段
共同做功的移动分配包络取范围。中心值与正向增广指数相差低于
1.61e−17 N。取首区间到零的距离和第二区间下端，得到末时刻保守下限，
单位 mN。

| Capacity 热容 | Signed 可负 | Nonnegative and equal heat 非负守热 |
|---|---:|---:|
| Consistent 一致 | 0.0950685 | 1.31451 |
| Lumped 集中 | 0.1051339 | 1.51970 |

Only allocation varies. Motion, work amounts, thermal discretization,
contact quadrature and material constants stay fixed. No directed
rounding or propagation through re-equilibration.
仅改变分配。固定位移、各段做功、热离散、接触求积和材料常数。
未做定向舍入，未传播到重新平衡后的位移。

### Force sensitivity after rebalance / 重平衡后的力敏感性

```sh
seed=benchmarks/data/shoe_partner_reset.json
python -Werror -m benchmarks.shoe_partner_rebalance "$seed" --passes 4 --save /tmp/live53.json
python -Werror -m benchmarks.shoe_partner_force_bound /tmp/live53.json --allocation 1
python -Werror -m benchmarks.shoe_partner_force_bound /tmp/live53.json --allocation 4
python -Werror -m benchmarks.shoe_partner_force_bound /tmp/live53.json --allocation 16
```

Use a new file for --save. It keeps the last mechanical path, including
the cell means that drove it, even when the subsequent audit fails. Read
converged separately. Hold this path fixed. Rebuild the terminal free
thermal load from four axial shoe and eight independent platen components.
The omitted shoe components vanish and the omitted platen components have
opposite signs to retained ones. Compare each component to the saved
load before taking a norm. Subtract or add the saved mechanical residual
by the triangle inequality. centre_residual_N uses the assigned centres.
possible_residual_N ranges each component over all retained moving work
pieces. These terminal checks do not establish equilibrium after motion
changes or bound the spatial and temporal discretization errors.

--save 使用新文件。保存末轮力学路径及驱动它的单元均温，即使之后的
复核失败也保存。另查 converged。固定该路径，重建末时刻四个靴体
轴向分量和八个平板自由热载分量。靴体其余分量为零，平板其余分量
为保留分量的相反数。先逐分量与已存热载求差，再取范数，按三角
不等式扣除或加上原力学残差。centre_residual_N 用分配中心，
possible_residual_N 对移动做功片段逐分量求范围。仅考察末时刻，
不保证改变运动后仍平衡，也不界定时空离散误差。

| Allocations per bin 每格分配数 | Centre 中心 nN | Envelope 包络 nN |
|---|---:|---:|
| 1 | 0–0.08503 | 0–1917 |
| 4 | 6.4485–6.6161 | 0–486.25 |
| 16 | 6.9190–7.0866 | 0–126.10 |

On the twice-rebalanced path above, terminal force centres at 4 and 16
fail the old 0.1 nN tolerance. None of these envelopes decides whether
physically distributed work passes. Forward and reverse centres differ
by less than 3.37e−16 N. This is sensitivity to allocating each chord's
work over the moving face. The thermal time grid stays fixed.
上述二轮重平衡路径上，4、16 次分配的末态中心均不满足原 0.1 nN
容差。三个包络均不能判定实际分布功是否达标。正反算中心相差低于
3.37e−16 N。只改变沿移动面分配弦段功的方式，热时间格保持不变。

### Work-weighted time inside a chord / 弦段内做功加权时刻

```sh
python -Werror -m benchmarks.shoe_partner_force_bound /tmp/live53.json --allocation 4 --work-moments
```

With allocation_pieces=True one may also request work_moments=True in
contact_trace.trace. Each positive work record keeps its original box.
An extra mean field bounds the normalized time within that piece and
the three work-weighted material coordinates. A missing bound (null)
keeps the old envelope. Use mean coordinates in test functions only on
one affine triangle. If the original box crosses a refined crease, the
benchmark ranges the whole original box.

Let C be the affine friction cap. With trial change b and cap slope s
over a unit chord, work density is Cg/k, where g vanishes before slip
and then equals b·n − s for unit traction direction n. The direction
rotates toward b, so g is nondecreasing and bounded by |b| − s during
slip. The centroid is at least the cap-weighted centroid. Among measures
of fixed work with this density limit, saturating the latest possible
interval maximizes the centroid. To transfer that time bound to a
rational barycentric coordinate N/D, interpolate the two endpoint ratios
with L and bound N−LD by its cubic Bernstein coefficients. Use the
smallest positive lower control bound on D. This assumes the computed
work amounts and chord law, without certifying quadrature or roundoff.

在 contact_trace.trace 中使用 allocation_pieces=True 时可另设
work_moments=True。每个正功片段保留原包络，另用 mean 给出片段内
归一化时刻及三个材料重心坐标的做功加权均值范围。若无法给出则为
null，沿用原范围。只有在同一仿射三角形内才能用均值坐标求测试函数，
原包络跨细网格折线时仍按原包络求范围。

设 C 为仿射摩擦上限，单位弦段试应力增量为 b，上限斜率为 s。功密度
为 Cg/k，滑动前 g 为零，之后为 b·n − s，其中 n 为单位牵引方向。
n 转向 b，因此 g 非减且滑动时不超过 |b| − s。功重心不早于仅按上限
加权的重心。固定做功时，从最末时刻反向填满允许密度令重心最晚。
对有理重心坐标 N/D，以 L 连接两端比值，用三次 Bernstein 系数约束
N−LD 并以 D 的正控制下界作分母。条件为给定弦段定律和已算功量，
不认证求积与舍入。

At four allocations per thermal bin this reduces the terminal force
envelope from 0–486.25 nN to 0–70.49 nN. The 0.1 nN question remains open.
每热格四次分配时，末态力包络由 0–486.25 nN 收紧至 0–70.49 nN，
仍不能判定是否满足 0.1 nN。

When both cap endpoints are positive, exclude the elastic prefix found
by the affine shear solver before bounding the work centroid. Continue
reporting time on the original allocation interval. Zero-cap release
still uses the full interval. A constant-cap stroke with onset at the
midpoint of the first chord puts that chord's work centroid at 0.75.
At revision 3f8d005, before excluding the prefix, sixteen allocations
already place the terminal residual in 4.11287–22.6701 nN under the
specified chord and heat model. This excludes 0.1 nN even though the
original moving boxes alone are inconclusive.

当摩擦上限两端均为正，在约束功重心时先剔除仿射剪切求解器得到的
粘着前段。仍按原分配区间报告归一化时刻。卸载到零上限时继续使用
整个区间。恒上限、首弦中点起滑时，该弦功重心为 0.75。在剔除前段
之前，3f8d005 版每格十六次分配已在指定弦段和热模型下给出末态残差
4.11287–22.6701 nN，排除 0.1 nN，原移动包络单独使用仍未决。

With the elastic prefix removed at four allocations, the revised
0–66.99 nN range is still inconclusive.
每格四次分配剔除粘着前段后为 0–66.99 nN，仍未决。

### Replacing the allocation rule / 改变热源分配规则

```sh
python -Werror -m benchmarks.shoe_partner_rebalance /tmp/live53.json --weighted --allocation 4 --passes 3 --save /tmp/weighted53.json
```

Start from the previous --save file. For each positive allocation
piece, evaluate the refined basis at the candidates enumerated for the
work-moment envelope. Use the arithmetic mean of these basis vectors
(including repeats). At refined creases keep the wider candidate set.
This selects one point in the convex hull used for ranging the load.
It need not be the true work-weighted deposit. Preserve the shoe source
and each thermal bin's total. Report the largest bin defect in joules
and half the sum of absolute changes in platen deposits across all bins.
Repeat the mechanical solve and recompute both forward and reverse heat
from the altered allocation. A new discrete fixed point would still
require a separate check against the full allocation uncertainty.

用先前 --save 文件起算。在每个正功片段的功重心包络候选点上取细网格
基函数向量，按枚举列表（含重复点）求算术平均。跨细网格折线处仍用
较宽候选集。这样选取的分配位于估计热载范围时使用的凸包内，未必是
真实做功加权分配。靴体热源与各热格总热量不变，报告最大格内热差
及各格平板节点热量改变量绝对值之和的一半，单位 J。重新求力学平衡，
正反算均用新分配。即使得到新离散不动点，也须另查分配不确定性。

### A representative independent of vertex multiplicity / 不依赖顶点重复次数的代表分配

```sh
python -Werror -m benchmarks.shoe_partner_rebalance /tmp/live53.json --weighted --cap-chord --allocation 4 --passes 4
```

The previous mean counts every intersection. On triangle [0,1,3]
with centre [.625,.25,.125], widths .125 and two subdivisions, the ten
entries average to (.775,.225) in grid units. Distinct vertices average
to (.75,.25). Even a one-ulp excess over unit work fraction makes the
late time bound fall back to 1. For caps .5 to 1.5 it was 7/12 at
saturation. Keep that conservative fallback and count such excesses
as over_capacity. An excess signals incompatible computed inputs to
the saturation formula. It does not establish a physical overload.

With --cap-chord, evaluate the refined basis once at the endpoint
chord interpolated at the early time bound (cap-weighted mean on the
retained interval). This is inside the original box by convexity and
inside the mean box by construction. A missing mean uses the original
centre. This is exact for constant sliding flow on an affine chart
inside one refined triangle. Curved paths, changing flow and creases
still require the separate envelope check. This option leaves the
computed work, force tolerance and temperature tolerance unchanged.

原平均计入每次相交。三角形 [0,1,3] 上中心 [.625,.25,.125]、各半宽
.125、二等分时，十个枚举项在格点单位下均值为 (.775,.225)，去重后
为 (.75,.25)。功量比只比 1 高一个浮点间隔，最晚时刻界也会退回 1。
例如上限从 .5 变至 1.5，饱和时该界为 7/12。保留退回规则，将超出
次数记为 over_capacity。它提示饱和公式的计算输入不相容，不证明
发生物理过载。

--cap-chord 在最早时刻界（保留区间的上限加权均值）处按端点弦线插值，
只求一次细网格基函数。由凸性该点属于原包络，按构造也在均值包络内。
缺均值时用原中心。单个细三角形内仿射路径且滑动流率恒定时精确。
曲线路径、变化流率和跨折线仍须另查包络。保留已算功量和力温容差。

### Endpoint flow restrictions / 起止流率限制

Run shoe_partner_force_bound with --work-moments as above. Compare
flow_residual_N with weighted_residual_N at the same allocation count.
On a positive-cap chord, evaluate g at yield and at the end from the
two shear directions. These enclose all sliding flow on every retained
piece. For 0 < l ≤ g ≤ h and normalized cap C from u to v, a centroid
above t would require a positive integral of (x−t)C(x)g(x). Maximize
that integral by choosing l to the left and h to the right. Its zero
satisfies

    h(1−t)²(2v+C(t)) = l t²(2u+C(t)).

Bisect for the upper time bound. Intersect it with the previous one
before mapping to mean barycentrics (mean.flow_bound). This additional
inequality uses no computed work fraction. A stroke starting at zero
cap with positive work has constant g. Unloading to zero or lacking
an ordered positive pair of flows retains the old upper bound. The
calculation still assumes computed onset and end directions, slip
onset, individual work masses and affine strokes. It omits numerical
rounding errors.

按上例加 --work-moments，在同一分配次数下比较 flow_residual_N
和 weighted_residual_N。正上限弦段用起滑和末态剪切方向计算 g，
可包住保留片段上所有滑动流率。若 0 < l ≤ g ≤ h，归一上限 C 从
u 变到 v，重心晚于 t 要求 (x−t)C(x)g(x) 的积分为正。取左侧 l、
右侧 h 令该积分最大，按上式二分其零点得到最晚时刻界。与原界
取交后映射到平均重心坐标 mean.flow_bound。新增约束不使用已算
功量比。零上限起步且做正功时 g 恒定。卸载到零或缺少有序正流率时
保留原上界。仍以已算起止方向、起滑时刻、分段功量与仿射弦段为条件，
不计舍入误差。

### Can shared deposition reach both extremes? / 共享热源能同时取到两端吗？

```sh
python -Werror -m unittest test_partner_shared_support
PYTHONPATH=.:tests python -Werror -m unittest test_partner_common_heat
```

For pairs with identical per-bin error radii inspect shared_support.
Otherwise this field is null. Starting at each lower error limit,
fill the highest gain first until the sum is zero. Use exact fractions
of the recorded binary values for independent gains and for their
difference. The returned shared_error_J gives one rounded maximizing
perturbation per bin. strict_reduction compares supports before rounding.
This check assumes the supplied thermal response rows.

The original static versus moving test cannot show strict reduction. At the two perturbed nodes
the static gain differences are positive in both bins, the moving
ones negative. Thus the same admissible perturbation maximizes moving
exchange and minimizes static exchange. The two supports coincide at
about 1.686574e−7 J. The original strict less-than comparison against a
forward replay can pass or fail from rounding alone. [Historical failure](https://github.com/JunLin615/os-physics/issues/78#issuecomment-8222487579)
at 1d0e4bd and 1655c4e on stack A, 1.6865737853915844e−7 J was
not less than 1.6865737853915756e−7 J. At 5b04d80 rerun the old test
with the same name to inspect the platform-dependent result.

The corrected test enumerates all four vertices with exact rational
arithmetic on the stored gains and requires equality. For a separate
1 mm versus 2 mm stroke both differences are negative per bin.
A joint choice must sacrifice one extremum, so strict reduction holds
(7.47615e−8 versus 2.62322e−7 J). Check strict inequality both exactly
and in forward replay. All previous replay tolerances remain in force.

逐格误差半径相同的轨迹对可查 shared_support，否则为空。从各误差
下限起按增益降序填至总和为零。对已算二进制数值及其差使用精确分数，
shared_error_J 给出各格舍入后的一个极值扰动，strict_reduction 在舍入前
比较支持值。结论以给定热响应行为条件。

原静止与移动对照的严格缩减不成立。两个受扰节点的增益之差在静止轨迹两格全正，
移动轨迹两格全负，同一扰动能让移动换热最大、静止换热最小。
两种半径相等，约 1.686574e−7 J。原正向复算的严格小于判断可仅因
舍入而通过或失败。历史失败 1d0e4bd、1655c4e 的 A 栈正向极差
1.6865737853915844e−7 J 不小于独立半径 1.6865737853915756e−7 J。
5b04d80 可按原名复算。现用已存增益的精确分数枚举四顶点，要求相等。
另取行程 1 和 2 mm，两轨迹每格列差均负，共享扰动不能同时取相反
极值，精确枚举及正向复算均须严格缩减（约 7.47615e−8 对
2.62322e−7 J）。原复算容差不变。

### Does excess work explain the force width? / 超额功能解释力范围吗？

Inspect allocation_audit in the same --work-moments command.
For each computed ratio r above one, count the excess fraction
1 − 1/r of that piece's work. Recover the two-body excess_J in each
thermal bin from its platen share. For each free load component,
multiply each body's excess by the largest absolute sensitivity on
that body in that bin and sum. Nonnegative unit-sum shapes give this
excess_effect_N bound for removing that much energy at fixed motion,
contact, placement rule and thermal solve. No work is actually removed.
This diagnostic does not bound other work errors or the effect of
switching the placement rule.

width_N sums the full force interval widths by how the allocation was
bounded. Mean boxes (mean) and boxes straddling refined creases (crease)
are separated from unavailable moments (missing) and inconsistent
intersections (empty). On the synthetic rebalanced cap-chord path in
[#78](https://github.com/JunLin615/os-physics/issues/78#issuecomment-8222524259)
at four allocations, 1309 excesses sum to 3.845e−20 J with largest
load effect 2.421e−18 N. The largest width contributions are 0.55947 nN
from 6766 mean boxes and 0.02342 nN from 216 crease boxes. These are
componentwise widths before adding saved equilibrium error.

同一 --work-moments 命令查看 allocation_audit。功量比 r 超过 1 时，
将该段功量的 1 − 1/r 计为超额。根据平板份额还原每热格两体超额
excess_J。对各自由载荷分量，分格分体乘以各自绝对灵敏度最大值后
相加。因形函数非负且和为一，excess_effect_N 界定固定运动、接触、
分配规则和热算子时移除这部分热量的影响。实际不扣除，不界定其他功量
误差或切换分配规则的影响。

width_N 按分配约束分组累加力区间全宽。区分均值包络 mean、跨细网格
折线 crease、缺少均值 missing、交集不相容 empty。上述合成重平衡
路径四次分配时，1309 段超额共 3.845e−20 J，最大载荷影响
2.421e−18 N。6766 个均值包络和 216 个折线包络贡献的最大分量全宽
分别为 0.55947 和 0.02342 nN，尚未加入已存平衡误差。

### Nearly aligned slip / 近同向滑动

In --work-moments compare direction_residual_N to flow_residual_N.
Even a tiny reversal of two computed endpoint rates causes the
ordered-rate test to drop its bound. A separate calculation uses the
theoretical peak p = |b| − s and the initial direction n at slip.
For e = b/|b|, the ratio of initial rate to peak is

    1 − |b| ||e−n||² / (2p).

Use this as a lower bound during sliding and one as the upper bound.
For zero trial change and positive slip the rate is constant. Recover
the active interval on release to zero cap by the same ray exit as
the release work calculation. Apply the two-rate centroid inequality
to the active suffix, then express time on the original piece. The
direction_bound calculation uses neither the final direction nor
the computed work fraction. Absolute loads still use the computed
work. For trial t and shrinking cap 2(1−t) in Pa, slip starts at
t = 2/3 and the work centroid is 7/9. The last half of that step
reports 5/9 locally.

若计算起止流率末位反序，原有序流率检查会放弃该限制。另用理论
峰值 p = |b| − s 和起滑方向 n，令 e = b/|b|，按上式计算初始
流率与峰值之比。滑动时以该比值为下界，以一为上界。试应力增量
为零而有正滑移时流率恒定。卸载到零上限时沿用卸载功求解的射线
出口，剔除粘着前段后用双流率重心界，再换回片段坐标。该约束不需
末态方向和已算功量比，绝对热载仍依赖已算功。试应力 t、上限
2(1−t) Pa 时，从 2/3 起滑，功重心 7/9，对末半步为 5/9。

### Check all saved force balances / 检查所有保存时刻的力平衡

```sh
python -Werror -m benchmarks.shoe_partner_rebalance /tmp/live53.json --weighted --cap-chord --allocation 4 --passes 4 --save /tmp/cap54.json
python -Werror -m benchmarks.shoe_partner_path_bound /tmp/cap54.json --allocation 4
python -Werror -m benchmarks.shoe_partner_path_bound /tmp/cap54.json --allocation 16
```

Use a fresh output path. On the original direct-load rocking pair,
replay all saved displacements and thermal loads to obtain signed
force residuals. At each save restore every omitted component in
free DOF order, including the lateral platen pairs with opposite
signs. Subtract the change of thermal load, using every earlier bin.
The time prefix ends at the save. A later deposit cannot affect it.
Use the direction bound above to constrain platen shares, retaining
the original geometric box across a crease. Read components_N for the
24 component ranges, norm_N for the infinity norm enclosure and
maximum_N for the maximum over the saves.

centre_N independently rebuilds forces with temperatures from the
forward matrix exponential and the original geometric centre deposits.
These centres may lie outside the direction bound. Compare
forward_difference_N to check the signed load reconstruction for the
same deposits. At four cuts per bin, the synthetic cap-chord example
has a terminal upper bound of 0.07015 nN, but save 2 (zero based)
reaches an upper bound of 0.11968 nN. The 0.1 nN comparison remains
unresolved across saves. This calculation assumes fixed paths, discrete
piece work and thermal operators. It omits motion feedback, temperature
convergence, behavior between saves, rounding and spatial error.

用新路径保存。对原直接热载摇摆算例，按已存位移和热载复算带符号力
残差。各时刻按自由度顺序补齐所有省略分量，包括平板反号切向载荷。
减去截至该时刻所有热格引起的热载变化，后续功量不参与。用上述方向界
限制平板分配，跨折线时保留原几何范围。components_N 为 24 个分量
区间，norm_N 为无穷范数范围，maximum_N 为各保存时刻最大值范围。

centre_N 用原几何中心分配和正向矩阵指数温场重新组装力，该中心未必
在方向界内。forward_difference_N 核查相同分配下的带符号重建。每格
四次分配的合成例末态上界 0.07015 nN，第三个保存时刻上界却达
0.11968 nN，所有保存时刻能否满足 0.1 nN 仍未决。假定路径、离散
分段功量和热算子固定，未计运动反馈、温度收敛、两保存时刻之间的
行为、舍入和空间误差。

### Does the temperature distribution also agree? / 温度分布也一致吗？

```sh
python -Werror -m benchmarks.shoe_partner_temperature_bound /tmp/cap54.json --reference 4 --allocation 4
python -Werror -m benchmarks.shoe_partner_temperature_bound /tmp/cap54.json --reference 4 --allocation 16
```

At fixed motion, recompute the cap-chord representative at reference
cuts per thermal bin. Compare every saved thermal node against this
baseline, with the direction bounds evaluated at allocation cuts.
Use a separate sensitivity row for each node and save, ranging each
piece over the common candidate basis vectors before summing the
pieces. The temperatures use the current path's recomputed sources.
This compares assignments within one mechanical history. It does
not measure the change across mechanical iterations.

Read maximum_K for the range of the largest absolute difference over
all saved nodes. Within each save, node identifies an upper extremum
and lower_node identifies a strictly positive lower bound if available.
Use zero-based slab_grid indices, shoe first, then plate with offset
shoe_nodes. The associated intervals are signed in K. Compare the
cap-chord centre at the two cut counts via reference_change_K.
forward_difference_K compares modal propagation to a matrix exponential
for the same representative. Fixed piece work and linear thermal
operators are assumed. Moment agreement alone cannot verify local
temperatures. The calculation omits rounding and mesh error.

固定运动，每热格按 reference 次分配复算上限弦代表值。按 allocation
次分配求方向界，逐保存时刻逐热节点同基准比较。每节点每时刻使用
单独灵敏度行，逐片段对共同候选基函数向量求范围后累加。热源按
当前运动路径重算，仅比较同一力学路径的分配，不能替代两轮力学
迭代的温度变化。

maximum_K 给所有保存节点最大绝对差范围。各时刻 node 标出上界
对应节点，lower_node 在存在正下界时标出对应节点。按 slab_grid
从零编号，先靴体后平板，平板编号偏移 shoe_nodes。对应区间为
有符号温差，单位 K。reference_change_K 比较两种分配数的代表值。
forward_difference_K 比较同一代表值下的模态传播与矩阵指数结果。
假定既定分段功量与线性热算子，温度矩一致不足以验证局部温度。
未计舍入与网格误差。

### Changing the thermal clock / 改变热时钟

```sh
python -Werror -m benchmarks.shoe_partner_clock_bound /tmp/cap54.json --bins 4 --group 2 --allocation 2
python -Werror -m benchmarks.shoe_partner_rebalance /tmp/cap54.json --weighted --cap-chord --bins 8 --allocation 2 --passes 4 --save /tmp/cap8shoe54.json
```

Keep the same work pieces on a fixed path. Each coarse thermal bin
contains group equal fine bins, each with allocation cuts. The study
checks the pieces agree and sums fine energies into the coarse bins.
source_gap_J measures disagreement with separate coarse assembly.
Use F for the fine load, H for the fine load with coarse contact held
through each group, C for the coarse load. A distributes each coarse
energy equally across the fine bins at each node. Evaluate these four
signed contrasts before ranging over the shared work locations.

* power = H(q) − H(Aq)
* contact = F(Aq) − H(Aq)
* interaction = F(q) − H(q) − contact
* consistency = H(Aq) − C(q), zero for exact constant-input propagation

Together these give total = F(q) − C(q). Each maximum_N encloses
the largest absolute component over all saves. Do not add the maxima.
centre_N uses the cap chord. forward_gap_N compares its total with
direct propagation by matrix exponential. These are two discrete
clock choices. Neither is a continuous time reference. Rebalance
separately after changing clocks and retain all pairing warnings.

固定运动路径和分段功。每粗热格分成 group 个等长细热格，细格再做
allocation 次功分配。核查片段一致后将细格热量求和用于粗格，
source_gap_J 记录独立粗格组装的差异。F 表示细格热载，H 为细格中
保持粗格接触的热载，C 为粗格热载。A 将各节点粗格总能量均分到
对应细格。先按上式取有符号差，再对共同功位置求界。依次得到功率、
接触、交互与恒定输入传播一致性四项，最后一项理论上为零。
四项之和为总变化。maximum_N 包围所有保存时刻的最大绝对分量，
分项最大值不能直接相加。centre_N 用上限弦代表值，forward_gap_N
将其总变化与矩阵指数直接传播对照。两种离散时钟都不能当作连续时间
真值。改时钟后另做重平衡，保留全部配对警告。

### Can a power pulse move the saved load? / 格内功率峰能改变保存点热载吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -m benchmarks.shoe_partner_rebalance benchmarks/data/shoe_partner_reset.json --passes 4 --save /tmp/live55.json
python -m benchmarks.shoe_partner_rebalance /tmp/live55.json --weighted --cap-chord --allocation 4 --passes 4 --save /tmp/cap55.json
python -m benchmarks.shoe_partner_rebalance /tmp/cap55.json --weighted --cap-chord --bins 8 --allocation 2 --passes 4 --save /tmp/cap855.json
python -Werror -m benchmarks.shoe_partner_power /tmp/cap855.json --cap 2 --panels 32
```

Keep the saved motion, bin conductance and nodal joules fixed, using
the cap-weighted chord placement. Inside each bin multiply **all**
nodal powers by the same nonnegative function, with unit mean and
upper bound cap. Different bins can use different functions. A cap of
one recovers uniform power. This is a sensitivity study. A cap of two
has no assumed experimental or friction-law basis.

For each signed load component at each save propagate its adjoint
backwards. Contract each bin's source vector before optimizing. In
remaining bin fraction x the resulting impulse gain relative to uniform
power is a sum of exponentials minus their means. On equal panels,
fill the highest exact mean gains up to the cap until the total
integral is one. This feasible history gives the lower bound. For
any threshold t an upper bound is t plus cap times the integral of
the positive part of gain minus t. Bound the gain by each panel chord
plus its squared width times a second derivative bound divided by
eight, then integrate the clipped line. This covers off-grid extrema.

maximum_N encloses the largest possible infinity norm of the load
change relative to uniform power at that save, ignoring rounding.
power_ratios lists one lower-bound witness in forward time, from the
first bin to that save. component is zero-based in free DOF order,
sign chooses its direction. forward_N independently replays this
component using augmented matrix exponentials. Witnesses for different
saves need not coincide. The calculation excludes changes to motion,
contact timing, spatial allocation and the bin totals. Prior capacity
and pairing warnings still apply.

固定保存的运动、每格热导和节点热量，按上限加权弦分配。格内各节点
功率同乘一个非负函数，均值为一、上限 cap，各格可不同。cap 为一
恢复匀功率。二倍仅为灵敏度假设，未据实测或摩擦律确定。
逐保存点和有符号载荷分量反传，先与整格热源向量相乘。冲量增益按
格内剩余时间表示为指数之和，再扣除均值。按等分小段精确均值从高
到低分配给出可行下界。上界取门槛加 cap 乘超出门槛部分的积分，
逐段用弦加二阶导数余项包围，再积分截断直线，覆盖格点间极值。

maximum_N 夹住该保存点相对匀功率的最大热载变化无穷范数，未计舍入。
power_ratios 从首格到该点按正向时间给出一组下界见证，各保存点
可能不同。component 从零计，按自由度顺序，sign 为方向。forward_N
用增广矩阵指数独立重放。未计运动、接触时序、空间分配与分格热量
变化。原功量比与配对警告保留。

### Keep a power witness through rebalancing / 重平衡时保留功率见证

```sh
python -Werror -m benchmarks.shoe_partner_power /tmp/cap855.json --cap 2 --panels 32 > /tmp/pulse55.json
python -Werror -m benchmarks.shoe_partner_rebalance /tmp/cap855.json --weighted --cap-chord --bins 8 --allocation 2 --passes 4 --power-witness /tmp/pulse55.json --save /tmp/moved55.json
```

Use the final save's feasible profile, keeping normalized panel powers
fixed through all iterations. Recompute work totals, placements and
contact conductance with the updated motion. Within each thermal bin
hold its new conductance fixed while subdividing the energy according
to the profile. Merge equal consecutive panels only on a common
divisor of all run lengths. Check stored heat and exchange again.
Use the same path and settings when testing the original witness.
The reader checks bins, allocation and nonnegative unit-mean profiles
(exact floating sum equal to panel count). A fractional profile that
fails this check is rejected. It does not authenticate the input motion.
After the first update the witness need no longer maximize any change.
Check both temperature and force criteria and retain pairing warnings.

从末次保存点取可行剖面，各轮保持相对功率时序，按更新运动重算
各格热量、分配与接触热导。每格固定新热导，仅按剖面分配时段能量。
按所有等值段长度的公约数合并重复小段，再核对储热与换热。复算原
见证时沿用相同路径和设置。入口核对格数、分配次数、非负和单位
均值（浮点求和须恰等于段数，未满足的分数剖面拒收），不验证路径
身份。运动更新后不再保证极值。保留温差和力双判据以及配对警告。

### Is the witness optimal between panels? / 分段见证能达到连续极值吗？

For the power command, bound the derivative by its chord plus a
third-derivative remainder. On monotone panels the endpoint values
enclose the gain. Else retain the gain chord error. A panel entirely
above the threshold contributes its exact mean excess, one entirely
below contributes zero. If every full and empty panel lies on its
respective side and none is partial, moving power cannot improve
this component. component_attained requires this separation in
every contributing bin (or cap one). global_attained also checks all
other signed upper bounds for that save. These tests ignore roundoff.

In the synthetic eight-bin-per-stroke replay above (NumPy 2.3.5,
SciPy 1.17.0), one history attains all four maxima. Turn off the
first half of each bin and double the second. Component +18 gives
28.638, 41.781, 46.759, 52.925 µN respectively. After coupling
motion back in, the first update still leaves 0.523 nN residual
and 28.37 nK temperature change. The second reaches 0.0835 nN
and 0.00017 nK or less. Three pairing warnings and 1284 pieces
above the capacity ratio remain on that run. Recheck the counts
on other machines. The result concerns fixed per-bin contact and
an assumed power family, excluding any physical slip-rate constraint.

以导数的弦与三阶导数余项检查各段单调性，单调段可直接用端点包围
增益。若整段在门槛以上则用精确均值差，以下则贡献零。全功率段
均在上侧、零功率段均在下侧且无部分填充时，重排功率无法增益。
component_attained 要求所有相关格均通过（或 cap 为一），
global_attained 还核对同一保存点全部其他方向的上界。未计舍入。

上述合成例每程八格，前半格零、后半格双倍，同一历程同时达到四处
最大值，正向第 18 分量从约 28.638 增至 52.925 微牛。运动回代首轮
仍有 0.523 纳牛残差及 28.37 纳开温差，次轮分别不超过 0.0835 纳牛
及 0.00017 纳开。该次保留三处配对警告与 1284 个功量比超限片段，
跨机应复核计数。给定格内固定热导和假设功率族，未计实际滑移速率约束。

### Change contact during a pulse / 功率脉冲内改变接触

```sh
for n in 1 2 4; do
  python -Werror -m benchmarks.shoe_partner_power /tmp/cap855.json --contact-steps "$n"
done
```

Keep eight energy bins per stroke and reuse their nodal energy vectors.
Within one bin recompute the clipped conductance at contact_steps
equal subintervals using four Gauss times each. Require a divisor of
panels. Propagate each subinterval's adjoint through all later
operators. Use a single threshold and one normalization for the entire
energy bin. The impulse gain is continuous at a switch because the
capacity and source vector are unchanged. Use one shared endpoint to
avoid resolving roundoff differences as physical jumps.

The final load maxima relative to corresponding uniform timing are
52.924605, 52.912102 and 52.912028 µN. All three late-half profiles
attain the optima under the given arithmetic assumptions. The last
difference is about 0.074 nN. This is a discretization comparison,
without an error bound for continuously changing contact.

每程八格热量不变，在每格内按 contact_steps 等分重算裁切热导，
每段四个高斯时刻，段数须整除 panels。伴随传过后续所有算子，
整格只用一个功率归一化与门槛。热容、脉冲向量均不变，界面增益
连续，切换点共用同一数值。末次最大热载变化见上，均由后半格双倍
达到，后两档相差约 0.074 纳牛。未界定连续接触时序的离散误差。

### Update motion with varying contact / 接触变化下更新运动

```sh
for n in 2 4; do
  python -Werror -m benchmarks.shoe_partner_power /tmp/cap855.json --contact-steps "$n" > "/tmp/steps55$n.json"
  python -Werror -m benchmarks.shoe_partner_rebalance /tmp/cap855.json --weighted --cap-chord --bins 8 --allocation 2 --passes 4 --power-witness "/tmp/steps55$n.json" --save "/tmp/move${n}55.json"
done
```

The last-save profile fixes both relative powers and contact subdivision
count. After every motion update recompute the clipped contact operators
on the new path. The mean power is constrained only over each energy
bin. A contact subinterval can receive no heat or the entire bin's
energy. Run with --contact-steps and omit --power-witness for a uniform
control. The calculation does not enforce when slip can produce heat.

末次保存的见证指定相对功率和接触细分数，每次运动更新后沿新路径
重算分段接触算子。只按整格限制功率均值，接触子段可不受热或接受
整格热量。指定 --contact-steps 而省去 --power-witness 可作匀功率
对照。仍未按滑移发热条件限制功率时序。

### Respect work segment times / 按滑移功片段限制发热时刻

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 2 8 16; do
  python -Werror -m benchmarks.shoe_partner_chronology /tmp/cap855.json --allocation "$n" --panels 8
done
```

Return to a fixed saved motion with one contact operator per energy
bin. Keep each computed positive work segment's own leg interval,
energy, shoe material point and moving platen region. Normalize the
segment time to [0,1]. Both fractions of its heat are applied together.
Allow any nonnegative time measure with unit mass on that interval,
optionally imposing the mean time from direction_bound (use [0,1] if
missing). No common power profile or assumed factor of two is used.
The reference for each allocation count is *its own* uniform bin
replay using cap-chord placement.

Read a signed load component at a save by backward propagation. For
each segment use all vertices from overlaying its platen box with the
refined grid. For fixed position the response to a paired impulse is
a sum of exponentials g(t). Bound its absolute second derivative by
summing the largest absolute modal contributions, then use
|g(t)−chord(t)| ≤ M t(1−t)/2. Bound the chord using the endpoint
vertex extrema and allowed mean time μ. By concavity, the mean of
t(1−t) cannot exceed μ(1−μ). For panels > 1, subtract a linear
function with slope equal to the average endpoint change over
vertices. Bound the remainder separately on each panel by chord
bounds, then restore the slope times μ. Also use a zero-slope control
and intersect. The moving point may switch vertices at any instant.
without_moment_N omits only the first moment requirement.

changes_N is a signed load difference interval per free component.
norm_N encloses the maximum absolute component at each save. Bounds
are conditional on computed masses, geometry, slip and direction
model. Report over_capacity even where the direction bound is
available. Neither feasibility of every friction history nor floating
error, continuous contact, motion feedback or mesh error is certified.

回到固定保存运动和每热格一个接触算子。每个正功片保留本段时域、
热量、靴体材料点和对面移动区域，两体按同一时刻受热。段内归一化为
[0,1]，允许任意非负单位质量测度，均值受方向界限制，缺失时取整段。
不假定各点共用功率曲线，也不用二倍峰值限制。每档对照为同档分配的
上限弦、格内匀功率结果。

按保存点有符号热载反传，取对面区域与细网格叠加顶点，计入两体同一
脉冲。逐模态限制响应二阶导数，用上式弦差和均值约束夹住积分。
细分时另减去顶点平均弦斜率乘时刻，逐段包围余项后加回斜率乘均值，
再与零斜率界取交。允许任意时刻切换顶点。without_moment_N 仅撤去
时间一阶矩约束。changes_N 为各自由分量有符号变化，norm_N 为每个
保存点最大绝对分量范围。仍报告功量比超限数。结果依赖所算热量、
几何、滑移与方向模型，不保证摩擦历程可实现性，也未包舍入、连续
接触变化、运动反馈与网格误差。

### Joint work moments / 联合功矩

Append `--joint` to the chronology command. For each segment subtract
the response at its middle time evaluated at the **moving** position.
The subtracted term is constant in time for each vertex, so the same
panel curvature bound applies to the residual. Restore its expectation
using the direction-weighted mean position box only on a single P1
triangle. Across a crease keep the entire spatial envelope. Intersect
with the time-only control (`time_only_N`). Correlation remains possible
even with exact mean time and position, as in the two-capacity test
where swapping the order of heating changes both final temperatures.

在时序命令附加 `--joint`。逐片从响应中减去同一移动位置在片段中点
时刻的响应，固定顶点时减项为常数，余项仍适用原曲率界。在同一细
三角形内用方向约束的平均位置范围加回减项的期望，跨折线则退回
整个空间包络。与仅约束时间的 time_only_N 取交。即便两种均值均
已知，时空仍可相关，如两热容单测中对调加热次序会改变末温。

Use `--allocation 8 --joint --contact-steps 4 --panels 8` to integrate
contact over four substeps per energy bin. The substep count must divide
the allocation count so no work segment crosses an operator change.
Route whole segments by integer index. The control still spreads the
original cap-chord joules uniformly over the **whole** energy bin,
with the same sequence of conductances as the moving impulses.

以上选项每能量格更新四次热导。子步数须整除分配数，以免功片跨越
算子切换，按整型序号整片归属。对照仍将原弦分配热量摊匀到整个
能量格，热导序列与移动脉冲相同。

### Recompute paired pulse times after motion / 运动更新后重算配对脉冲

```sh
python -m benchmarks.shoe_partner_rebalance benchmarks/data/shoe_partner_reset.json --weighted --segment-pulses --bins 8 --allocation 2 --contact-steps 2 --passes 4
```

Use the midpoint of the direction time interval and the corresponding
barycentric centre (project negative components to zero and normalize).
Deposit each pair at that one instant with its separate body energies.
Rebuild pulses from the new slip after each motion update. This synthetic
representative is neither a continuous work rate nor proof of a feasible
trajectory. Missing direction data stops the replay. Inspect over_capacity
and pair_exceeded even if the fixed-force and temperature checks pass.
outflow_defect_J compares integrated shoe contact flux with shoe input
less storage. Use the chronology study for uncertainty at fixed motion.

每段用方向时间区间中点及对应重心坐标中心值（负数置零，重新归一），
两体按各自热量同刻输入，运动更新后按新滑移重建。该合成代表点不能
说明连续功率或历程可行性。缺方向数据即停止。即使力温残差通过，
仍需核对功量比超限与配对警告。outflow_defect_J 比较靴体接触流出
积分与输入减储热。固定运动的不确定性另用时序工具估计。

### Recheck capacity flags / 复核功量上限

Run `python -m benchmarks.shoe_segment_capacity /tmp/live55.json` with
the saved path above. To retain the same data in Python, request
chord_inputs=True with work_moments in contact_trace.trace. For each
positive piece take the stored affine cap C(t)=a+(b−a)t, trial change d,
tangential stiffness k and assigned work density W. Let S be the
integral of C over the piece starting no earlier than the reported onset.
Compare kW + (b−a)S with S ‖d‖ by sign and rational squaring on the
binary inputs. Repeat including the entire piece. A full_over flag
cannot be explained by choosing an earlier onset alone. During release
the recorded onset for this test remains zero, so this is a loose check.

Compare original, active_over and full_over counts and inspect a raw
example in each group. original_excess_J uses the old floating ratio.
No flags are deleted. The new comparison excludes rounding *within the
comparison* only. It does not remove uncertainty in the chord, computed
work, cut locations, shear transfer or physical friction law.

按上方命令复算，或在材料点追踪的功矩选项上加 chord_inputs=True。
对正功片积分原始线性上限，从所报起滑点与片首较晚者起算。按输入
浮点数的精确有理值，先判符号再平方比较上式。另从整片起点重算。
若 full_over 为真，单独提前起滑也不能解释超限。卸载所报起点仍取零，
检查偏宽。逐组保留原警告、原比例所得超限焦耳数及原始例。
只消除比较内部的舍入，不消除弦、功、切点、应力传递或模型误差。

To distinguish rounding a small piece from differencing two large
cumulative values, the same audit retains both cumulative endpoints
in J/m². over_after_work_rounding retests the lower midpoint of the
reported piece and its predecessor. over_after_cumulative_rounding
instead subtracts the largest starting value from the smallest ending
value in their closed round-to-nearest cells, clipping below zero.
These are separate necessary checks. The endpoints are those used
after any monotonicity clipping. Neither test includes quadrature error.

excess_full_J bounds the sum of positive full-span excess fractions
times the two deposited energies. Bound the trial norm by adjacent
multiples of 2⁻¹⁶⁰ Pa using an integer square root. Round each nonzero
contribution outward to a 2⁻¹⁸⁰ J grid and add integers. This quantifies
an inconsistency of the recorded numbers only. No energy is removed.

记录作差前两个累计值（已施加原单调裁剪）。分别用片功向下舍入
中点、累计末值下中点减初值上中点并截到非负，复查整片超限。
两项均假设各自仅经一次最近舍入，不含求积误差。整片超限比例
乘两体所获热量，用整数平方根将试应力模夹在相邻的 2⁻¹⁶⁰ 帕格点，
逐片按 2⁻¹⁸⁰ 焦耳向外取整后累加。结果量化记录内部偏差，未扣除热量。

### Do the warnings affect the loaded surface? / 配对警告涉及承压区吗？

`python -m benchmarks.shoe_loaded_offset /tmp/cap55.json --depth 12`
retains the original same-index warning at each save. In addition,
`os_physics.contact_partner.normal` accepts platen_reference_yz_m in
the same undeformed datum as the shoe and pair_limit_m. It intersects
current projected triangles, clips positive penetration, then maps
each current point back to **both** reference charts. The norm of the
reference position difference is convex per clipped triangle, so its
supremum occurs at vertices of the closure. With no active surface the
supremum is null.

For the area and compression above the limit, discard a triangle
inside the disk. Accept it if all vertices lie beyond a common tangent
line. Otherwise bisect along the edge of largest offset variation
until pair_depth (default 12). Charge unresolved triangles only to
the upper bound, integrating affine pressure on the shoe reference
area. In the synthetic cap55 replay the three middle states carry
40.82, 41.53 and 38.96 N, all above the 3.05 µm pairing limit.
Neither endpoint carries load above that offset. These are saved
states only. No error bound for friction transfer or roundoff follows.

保留原同编号节点警告，另在当前投影重叠区裁剪正压，映回同一基准的
两个参考材料坐标。逐三角形材料偏移范数凸，上确界在闭包顶点，
无受压区时返回空值。圆盘内整片排除，位于同一切线外则整片计入；
其余沿偏移变化最大的边二分，到指定深度后只计入上界。按靴体参考
面积积分仿射压力。合成例中间三帧法向载荷约 40.82、41.53、38.96 N，
全部在 3.05 微米限值外，首末两帧超限载荷为零。仅限保存时刻，
不保证摩擦传递误差或舍入。

### Continuous point tracks / 连续材料点轨迹

```sh
os-physics examples/pair_impulse.json
python -m benchmarks.shoe_pair_time /tmp/cap55.json --depth 12
```

`pair_impulse` takes two endpoint arrays for current platen vertices
and two positions of one shoe material point, all xyz in metres, with
affine time interpolation. Use a conforming injective positively oriented
platen chart in yz, fixed triangle indices and both undeformed material
labels in one reference yz frame. Clearance is included in x. Count
time and integrate normal pressure only on covered intervals with
positive x penetration and material distance strictly above pair_limit_m.
Multiply penetration by kn_Pa_m. The result is in Pa s, prior to area
integration. The first example gives 1 s and 500 Pa s in two intervals.

In normalized time, barycentric numerators and oriented double area D
are quadratic. Penetration has cubic numerator P. The distance test uses
the quartic squared norm of the material offset numerator less limit² D².
Build Bernstein coefficients in rational arithmetic from parsed numbers.
Bisect intervals of uncertain sign. On proved intervals integrate P
exactly and divide by bounds on D. At depth (0–30) unresolved intervals
add only to the upper bound using the maximum possible pressure.
Unresolved orientation raises an error. Round the resulting endpoints
outward. No event list, independent injectivity test, or accuracy claim
for supplied coordinates follows. For the second rounded triangle centre
in cap55 the four spans give 1.44030–1.44056 ms above the limit under
compression and 510.54–510.66 Pa s. The first centre gives zero.

输入对面三角网格和靴体单点的两端 xyz 坐标，按时间仿射插值，间隙
计入 x。要求 yz 投影网格共形、正向、无重叠，双方参考材料坐标
共基准。仅累计有覆盖、正压且材料距离严格超过限值的时长和压力
积分，未乘面积。重心坐标分子与投影倍面积 D 为二次式，压入量分子
P 为三次式，距离平方清分母后为四次式。按解析输入用有理 Bernstein
系数二分，确定段精确积分 P 再按 D 上下界相除。未决段只计上界，
定向未决报错。端点向外舍入，不检验全局单射或坐标来源。首例 1 秒、
500 帕秒。第二条命令按保存轨迹的舍入重心复算，第一点为零，
第二点约 1.44030 至 1.44056 毫秒、510.54 至 510.66 帕秒。

### How much impulse lies outside the offset limit? / 超限区冲量有多大？

```sh
for n in 4 16 64; do
  python -m benchmarks.shoe_loaded_history /tmp/cap55.json --panels "$n"
done
```

Use the entire shoe area and all motion legs. Assume conforming
injective P1 charts throughout each affine motion span. Fix a shoe
and platen triangle. The raw projected barycentrics, the penetration
numerator P and the reference offset numerator are affine in shoe
barycentric coordinates. They have time degrees 2, 3 and 2 respectively.
For each time panel, at every shoe vertex take minimum and maximum
Bernstein coefficients. Interpolating those bounds across the triangle
gives linear half-space tests. For offset use the norm of each numerator
control minus the limit times its area control for the upper test,
and replace the norm with projection along one common unit vector
for the lower test. Convexity makes the upper test necessary.

Clip against all coverage, penetration and distance tests. On the
inner polygon integrate the mean P exactly and divide by the largest
area denominator. On the outer polygon integrate the upper P envelope
and divide by the smallest denominator. Outer polygons may double
count across partner changes. Multiply by normal stiffness, duration
and shoe reference area. The synthetic 2 ms cap55 result at 64 panels
per leg gives 0.058248–0.059211 N s beyond 3.05 µm. This floating
calculation excludes rounding and trajectory errors. It integrates
normal load, without inferring dissipated energy.

遍历全部参考靴面和运动段，假定仿射运动期间两面 P1 投影共形且单射。
固定一对三角形，未归一重心、压入分子和材料偏移分子关于靴体坐标
仿射，关于时间次数依次为二、三、二。各顶点取时间 Bernstein 系数
上下界，再在面内线性插值。偏移上界用向量系数的范数减门限乘面积
系数，下界用同一方向投影代替范数。按覆盖、正压及超限条件裁剪。
内域积分时间平均压入分子除以最大分母，外域积分分子上包络除以
最小分母。跨面时外域可重复计入。每段 64 格，合成全程超限区法向
冲量约 0.058248 至 0.059211 牛秒。未包舍入和轨迹误差，不能推断耗散。

### Where did sliding work occur? / 滑移功发生在哪里？

```sh
os-physics examples/pair_work.json --fields above_J_m2,work_J_m2,bins
python -m benchmarks.shoe_pair_work benchmarks/data/shoe_partner_reset.json
```

pair_work replays a shoe material point through affine xyz legs against
an injective P1 platen chart with positive yz winding. Include clearance
in x. Inputs are SI, normal and tangential stiffnesses in Pa/m.
Choose reset or carried reentry as for contact_trace. Each covered active
span uses 2 × steps shear chords. Equal bins subdivide the last leg
only. Loss excludes edge storage. The example slides at 1 Pa after
1/8 m of spring loading, giving 5/8 J/m² total. The final 3/8 J/m²
occurs beyond the 3/8 m material offset.

For each recorded positive work segment, test actual projected coverage,
positive penetration and strictly greater reference yz distance on the
whole stored interval using the rational Bernstein controls of pair_impulse.
Above contributes to both endpoints, other to neither and unresolved only
to the upper endpoint of above_J_m2. This treats work as an absolutely
continuous nonnegative measure of the recorded mass. Isolated equalities
carry no mass. More bins can separate crossings. Depth subdivides geometry
alone and cannot split mass. The bounds condition on floating event times,
chord losses and geometry inputs. They cannot certify the friction model.

Keep the original over_capacity count and missing moments separate.
full_span_over independently checks the necessary bound on the **whole**
segment, even before slip. For normalized chord time, integrate the affine
Coulomb cap, multiply by the trial change norm minus the cap increment,
and divide by tangential stiffness (use zero for negative flow). Compare
squared quantities as rationals when the sign permits. A failure precludes
a source satisfying that bound for the stored inputs. Passing does not
establish feasibility. The rocking benchmark uses fixed quadrature, two
allocation intervals per thermal bin, and floating sums across shoe points.

pair_work 在保持正向、无重叠的 P1 压板 yz 投影上，沿逐段仿射 xyz 运动跟踪
滑块材料点。间隙含在 x 中，两刚度单位 Pa/m。再进入选 reset 或 carried。
每个承压段分 2 × steps 条剪切弦，仅末段运动分等时窗，边缘储能另计。
例中弹簧加载 1/8 m 后按 1 Pa 滑移，总功 5/8 J/m²，材料错位严格超过
3/8 m 时耗散 3/8 J/m²。

逐片用 pair_impulse 的有理 Bernstein 控制量核对覆盖、正压及两材料参考
坐标间距。整片满足计入上下界，不满足不计，未决仅计入上界。假设片内
功非负、绝对连续且总量取已记录值，孤立等号无质量。加密时间窗可分离
跨界片，单纯几何细分不能拆分功。浮点事件、弦功与几何输入均固定。
保留原超限及缺项，另用 full_span_over 将整片线性摩擦上限积分乘以试应力
增量模减上限增量的非负部分再除切向刚度，按符号和有理平方独立比较。
超出则储存输入不相容，通过仍不足以证明可行。摇摆例按固定空间求积，
每热窗分两段，跨点采用浮点合计。

### Which platen node heats on reversal? / 回程时压板哪一处升温？

```sh
os-physics examples/pair_heat.json --fields history
```

pair_heat uses one shoe quadrature point with area_m2 of reference area
and an input path as for pair_work. Supply one duration_s entry per leg.
Node zero is the shoe, followed by the platen nodes in reference order.
Specify the full constant capacity and conductance matrices including any
exchange or bath paths. The shoe gets shoe_share of friction work, the
projected material triangle gets the rest. Matrix entries use J/K and
W/K. Temperature rises refer to one fixed datum. Optional probes are
signed linear combinations of nodal rises at each leg end.

Replay the entire spring history through each leg. Keep area, work and
power-limit warnings separate. Within each piece, put each modal response
on the same shoe and platen pair. Optimize its three barycentric weights
within their projected bounds and unit sum. Bound modal decay over the
piece before summing its recorded mass. Keep intervals in modal space
throughout. deposited_J bounds each node separately. The bounds depend on
recorded chord masses, chart events and fixed motion. They omit rounding,
unresolved contact paths and thermal feedback. They apply to a nonnegative
work measure even when the stored mass fails a rate test.

The synthetic 1 Pa slider travels 0.75 m in each direction. Slip starts
after 1/6 and 1/3 of the respective legs. Work is 0.625 and 0.5 J.
With 32 bins the right minus left end temperature changes from positive
to negative. Direct integration of moving shape functions with matrix
exponentials checks both legs. Original and whole-span capacity tests
each flagged one and two pieces on stack A. These failures remain visible.

pair_heat 输入单个滑块材料点、参考面积及 pair_work 路径，每段运动给一个
时长。节点零代表滑块，其后为参考顺序的压板节点。给定完整恒定热容及
热导矩阵（J/K、W/K，含换热与热浴）。摩擦功按 shoe_share 分给滑块，
其余按运动配对位置分给压板。可选 probes 为各段末相对同一基准温升的
有符号线性组合。逐段重放全部弹簧历史，每片按同一材料对合并模态响应，
在投影范围与和为一约束下优化重心权重，再包住片内模态衰减。持续传递
模态区间，deposited_J 逐节点独立包络。依赖已记录的弦功与配对事件，
不含舍入、漏检路径和热反馈，质量超限时也只表示给定非负功测度的条件界。

合成例往返各走 0.75 m，摩擦上限 1 Pa，各段的 1/6 和 1/3 后滑移，做功
0.625 和 0.5 J。32 格下右减左末温由正转负。用移动形函数和矩阵指数
独立积分核对。A 栈原上限及整片上限均在去程标记一片、回程标记两片。

### Independent slip-work check / 独立核对滑移功

```sh
os-physics examples/slip_work.json
```

slip_work takes the initial two-component shear s, total trial increment
v (Pa), affine cap endpoints a,b (Pa), positive tangential stiffness k
(Pa/m), and subinterval within unit chord time. Optional work_J_m2
is compared before display rounding. An initial vector outside the
stored disk gives outside_initial_disk. A compatible interval is only
a necessary check. pair_work retains this stroke_check alongside its
existing capacity flags. Zero-mass pieces are absent from that ledger.

The first outward crossing solves |s+tv|²−c(t)²=At²+2Bt+C=0, c=a+t(b−a).
If the end is inside, convexity precludes an earlier outward exit.
At exit the positive square root of B²−AC is the cap times the sliding
flow z−(b−a), where z is v dotted into the rim normal. Relative to unit
chord time, z′=(|v|²−z²)/c ≥ 0. Use the onset flow and |v|−(b−a) as
lower and upper multipliers of the integrated sliding cap divided by k.
Starting from zero cap, the normal aligns with v on exit. Integer square
root brackets and rational arithmetic retain sub-ulp comparisons.

Set panels above one to propagate enclosures of z after onset. Bound
the step first by |v|²/min c, then bound z² throughout that step and
integrate the derivative bounds. At a zero final cap use |v| for the
upper endpoint. Round intermediate z ranges outward. The oblique
example gives 0.36074–0.37327 J/m² at 128 panels, excluding the proposed
0.6. This assumes one affine trial with its own stored initial state.
It does not correct inherited rounding or certify the complete path.

输入两分量初剪应力、总试增量、线性摩擦上限两端值（Pa）、正切向刚度
（Pa/m）与单位弦时段内的积分区间。可给 work_J_m2，在显示舍入前比较。
初态已在圆盘外则单独报告。pair_work 每个正功片保留原警告并另给
stroke_check。通过区间只是必要条件。

取上式外向根，判别量平方根为起滑上限乘流率。试增量沿圆周法向的
投影 z 单调不减，以初始流率和最大流率分别乘线性上限积分再除刚度。
零初始上限滑动时方向与试增量一致。用整数平方根和有理数核对。
panels 大于一时逐步传播 z 区间，先用最小上限粗估段内投影范围，
再由投影平方界积分导数；末端上限为零时投影上界取增量模。中间
投影区间向外取整。斜滑例 128 格排除 0.6 J/m²。仅检查单条给定弦，
未校正上游舍入或认证整条路径。

### Storing a projected stress / 存储投影后的剪应力

For the unit disk, hypot(0.6,0.8) returns 1. The squared norm of the
stored binary numbers exceeds 1 by about 4.44×10⁻¹⁷. A subsequent
slip_work audit must report that inadmissible start. Retain the default
replay for comparison. To study a different storage rule set disk_storage
to true on pair_work, the path of pair_heat, or contact_trace.trace.
After the ordinary return, check the squared norm as a rational. Only
when outside despite passing the floating norm test, round the largest
magnitude component toward zero one representable step at a time.
Fail if four steps do not suffice. The next stroke uses that stored
vector. Inspect storage_changes for the original and stored vectors,
cap, leg and fraction. removed_storage_J_m2 reports the decrease in
spring energy per area, separately from sliding heat. These changes
can affect later slip. Neither rule certifies the work integral or the
physical transfer of history between material pairs.

```sh
python -m benchmarks.shoe_pair_work benchmarks/data/shoe_partner_reset.json --strip-order 2 --disk-storage
```

单位圆盘中 0.6、0.8 的浮点模为 1，储存数值的平方和却大约多
4.44×10⁻¹⁷。默认重放保留这一失效。在 pair_work、pair_heat 的 path 或
contact_trace.trace 中另设 disk_storage 为真，可研究不同存储方法。
普通返回后按有理数核对平方和，仅在浮点模通过但精确越界时把绝对值最大
分量向零逐个浮点数移动，四步仍不满足即报错。下一条弦用新储存值。
storage_changes 保留原向量、新向量、上限、段和时刻，弹簧储能减少量
removed_storage_J_m2 单列，不加入滑移热。此操作可能影响后续滑移，
也不能证明功积分或跨材料对传递历史的物理有效性。

### Independent heating from every stroke / 逐弦独立复算热源

```sh
python -c 'import json,sys;print(json.dumps(dict(json.load(sys.stdin),stroke_divisions=64)))' < examples/pair_heat.json |
  os-physics - --fields history/0/stroke_replay,history/1/stroke_replay
```

On pair_heat, stroke_divisions splits each active chord independently
of the original work bins. Replay the same return with work disabled,
retaining even chords originally assigned zero. Use slip_work bounds
on each subinterval, optionally refined with stroke_panels. Restrict
each projected support to possible sliding. Carry mass uncertainty
through the signed responses without imposing a nominal rate profile.
The separate stroke_replay requires admissible starting stresses.
If necessary compare a path with disk_storage enabled and inspect
storage_changes. The temporal partition and stored stresses still
come from floating operations. This does not enclose their accumulated
error. The mechanical work ranges use rational sums and outward bounds,
while material and thermal projections use floating arithmetic.

In the round trip, totals are 0.625 and 0.5 J again. Four subdivisions
leave the first right-minus-left sign unresolved. At 64 the two end
ranges are about [16.22,20.16] and [−74.21,−69.38] mK. The original
bin failures remain in history.

另设 stroke_divisions 将每条承压弦等分，关掉原功积分独立重放返回过程，
包括原先零功弦。逐段用 slip_work 积分界，可加 stroke_panels 细化。
按可能滑移区间限制投影，传播功的不确定性，不指定代表功率曲线。
初应力必须可行，必要时另用 disk_storage 比较并查看存储变化。机械功
有理累加、向外取整，配对投影和热响应仍用浮点，未包事件及储存应力
累积误差。往返例总功仍为 0.625 和 0.5 J。四等分去程末温差方向未决，
64 等分右减左约 [16.22,20.16]、[−74.21,−69.38] mK，原超限标记保留。

### Local readings on a rocking pair / 摇摆接触对的局部读数

```sh
python -m benchmarks.shoe_partner_local_history benchmarks/data/shoe_partner_reset.json --resolution 8
```

Supply the corrected synthetic path or a five-frame motion replay.
Hold the geometry history fixed. Apply the same strip quadrature to
four half-millisecond legs and retain every active chord, with the
audited disk storage rule. --divisions splits each chord, --panels
controls its slip-work integration. Work bounds sum rationally with
the stored reference areas. Report removed spring storage separately.

Here each slab uses one square face split on the mechanical diagonal,
eight graded layers by default, consistent heat capacity, and one
four-point time average of the contact matrix per leg. Reverse every
end observation to each earlier deposition. Combine the shoe and platen
modal responses at the same time with equal shares. Optimize with the
moving barycentric bounds. Geometric time panels resolve fast modes
near each observation. --resolution controls this subdivision independently
of work. For a panel of width h use h²/8 times an absolute modal second
derivative bound as the interpolation allowance. Compare the total
stored joules with cumulative_J. Both bodies report corner means and
change_y_K, the mean on the high-y edge minus the mean on the low-y edge.
These are corner readings, not face integrals. This control excludes
rounding in thermal and geometric calculations, grid and quadrature
error, and mechanical feedback. It does not replace finer contact models
or resolve the original material pairing and rate warnings.

输入合成修正运动或五帧重放。固定运动，四段各半毫秒，共用条带求积，
以圆盘储存审计规则保留全部承压弦。divisions 分弦，panels 控制滑移功
积分。有理累加储存参考面积加权的功，另报弹簧储能减少量。

两体表面各一方格，按力学对角线剖分，默认厚度八层加密、一致热容，
每段以四点求积平均接触矩阵。由各段末观测反传至先前热源，同一时刻
合并两体等分热响应，再按移动重心界优化。观测前用几何时间格分辨快
模态，resolution 独立控制格数。以格长平方乘模态二阶导绝对界除八估计
插值误差。总储热对照累计功。均值与 y 向差值分别为四角均值、高 y 边
两角均值减低 y 边两角均值。未包热学与几何舍入、网格及求积误差、运动
反馈。保留原配对及热源上限警告。

### Refine the face and contact clock / 加密热面与接触时钟

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.shoe_partner_local_history benchmarks/data/shoe_partner_reset.json --plane 2 --contact-steps 2 --depth 2 --order 1 --divisions 2
```

Each side has plane by plane thermal squares. Keep the original mechanical
triangles and evaluate the same four corners on each body. Split each
leg into contact-steps equal intervals, recomputing the clipped pressure
matrix with four time nodes in each. Propagate the observation backward
through the successive matrices. For each sliding piece, intersect the
partner's barycentric box with the refined mesh and evaluate the response
at overlay vertices. On each triangle the spatial response is affine.
If a deposition interval straddles a contact change, take the range over
the union of eligible substeps before summation. Its mass is counted once.

For an independent motion update, run the following with a new output
path. Check update_K, updated_N, pair_exceeded and over_capacity separately.
The local audit freezes the saved motion. It rebuilds work and allows
distributed heating, while the motion update uses representative pulses.
Even a balanced iteration cannot certify that all heat sources are feasible.

```sh
python -m benchmarks.shoe_partner_rebalance benchmarks/data/shoe_partner_reset.json --weighted --segment-pulses --bins 8 --allocation 4 --contact-steps 4 --plane 3 --plate-plane 3 --passes 4 --save ../plane58.json > ../balance58.json
python -m benchmarks.shoe_partner_local_history ../plane58.json --match-rebalance ../balance58.json --resolution 8
```

两体热面各按 plane × plane 方格加密，保留原力学三角形与四角读数。
每段均分 contact-steps 次，各用四个时间节点重算裁剪压力矩阵。观测按
相反顺序传过各段。每片滑移的配对重心盒与细网格叠加，片内响应为空间
仿射函数，可在交叠顶点取值。跨接触子步时，先对所有可能子步取范围，
每片功只累加一次。

后两条命令先用代表脉冲更新运动，另在保存运动上重算功并允许分布发热。
输出文件须为新路径。分别检查温升更新、力残差、配对及热源超限。即使
迭代平衡也不证明所有热源物理可行。

### Time centroid of heat / 发热时间重心

```sh
os-physics examples/slip_timing.json
```

Request timing on slip_work. Time here is the dimensionless fraction of
the original stroke, including when interval selects a smaller window.
Integrate t dW with the affine cap and the panel limits on flow.
For the centroid, split each panel at a trial x and integrate (t−x) dW.
Apply opposite flow limits on the two sides. Bisect both sign tests
54 times using rational arithmetic. Report null for zero upper work.
Otherwise centroid bounds apply conditional on positive work. They use
the computed flow bounds and do not condition on the recorded work.

For the synthetic oblique stroke the reported 0.6 J/m² remains above
the work range. Predicted centroid is between 0.52231 and 0.52665.
The time origin and duration of a physical stroke must be supplied
separately to convert to seconds.

在 slip_work 中启用 timing。时间取整条弦的无量纲进度，即使 interval
只选其中一段也沿用原坐标。逐板用线性上限和流动率界积分 t dW。计算
重心时在候选 x 处分板，两侧选相反流动率端点，对 (t−x) dW 积分。
用有理数分别二分 54 次。功上界为零则重心为空，其余范围以正功为条件，
未用输入功记录收紧。合成斜滑例的 0.6 焦每平方米仍然超限，预测重心
在 0.52231 至 0.52665 之间，换算到秒须另给起点和时长。

### Keep travel and cooling together / 联合移动与冷却

```sh
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),stroke_divisions=4,stroke_timing=True)))' < examples/pair_heat.json | os-physics - --fields history/0/stroke_replay/probes_K,history/1/stroke_replay/probes_K
```

For pair_heat with stroke_divisions, enable stroke_timing to keep the
work centroid and partner motion on the same clock. On each piece let
v₀ and v₁ be the paired modal weights at the two ends, z the decay rate
times piece duration. Replace the moving weight by its secant. Bound the
error using the two interior cubic Bernstein coefficients of the shape
numerator minus the secant times its denominator, divided by the minimum
quadratic denominator coefficient when positive. Multiply this error by
the largest thermal factor. The product of the secant with the exponential
has second derivative bounded in normalized time by

```text
max(decay) × (2 |z| |v₁−v₀| + z² max(|v₀|,|v₁|)).
```

Allow one eighth of this for linear interpolation, then average the line
at both limits of the heat centroid. Intersect with the original range,
keeping that original range if the denominator test fails or numerical
intervals disagree. This refines only the independent stroke temperatures.
Thermal arithmetic, chart reconstruction, the mechanical path and the
discretization remain conditional. Recorded work warnings are unchanged.

在 pair_heat 中同时给出 stroke_divisions 和 stroke_timing=true 可共用功
重心和配对位置的时间坐标。逐片用两端直线代替配对模态权重。形函数
分子减去直线乘分母，取三次 Bernstein 中间两项的绝对最大值除以分母
二次系数正下界，再乘最大衰减因子。直线乘指数的二阶导数上界见上式，
z 为衰减率乘片时长。取八分之一作为插值误差，在线性插值上代入发热
重心两端。与原范围取交集，分母检验失败或数值区间冲突则保留原范围。
只改独立弦重算的温度；未认证热学舍入、几何重建、运动及离散误差。
保留原功记录的警告。

For four divisions the synthetic first right-minus-left range changes
from [−12.98,48.63] to [17.33,20.71] mK. The return gives [−74.35,−70.21]
mK with timing enabled. 四分弦合成例中首次右减左由 [−12.98,48.63] 收窄到
[17.33,20.71] 毫开，回程为 [−74.35,−70.21] 毫开。

### Compare under the same heat split / 核对相同分热与接触时钟

Use --match-rebalance with the segment pulse report from the same
five-frame path. It sets the plane, depth, strip order, share and contact
steps from that model, overriding separate CLI values. The shoe fraction
is 0.8723134332533325. The example uses eight bins per outward stroke
of two legs and four contact steps per bin, hence **16 per leg**.
The local command alone counts steps per leg and defaults to share 0.5.
Keep that earlier control distinct. Compare the saved motion and report
from the same run. The loader checks settings and frame count only.
It accepts equal meshes, consistent capacity and the original strip cuts.
A successful match of settings leaves the recorded work, representative
pulse and independent distributed-heat estimates distinct. Check the
original balance and pairing flags even if the temperatures agree.

上例使用同一次五帧运动的代表脉冲报告，自动设置面内网格、深度、条带
阶数、分热和接触步数，覆盖对应命令行值。鞋侧分热为 0.8723134332533325。
去程两段共八格，每格四步，故每段十六步。独立运行局部命令时按每段
计步，默认各半分热。原各半算例单列。读取器核对设置及帧数，要求两体
同网格计数、一致热容和原条带切分，不校验运动文件来源。仍需分别检查
原功、代表脉冲、独立分布热史与配对，温度一致也不能消除既有警告。

### Compare actual pulse deposits by leg / 逐段核对实际注入热量

Run with one BLAS thread. Use a new output path for each solve.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.shoe_partner_rebalance benchmarks/data/shoe_partner_reset.json \
  --weighted --segment-pulses --bins 4 --allocation 2 --contact-steps 1 \
  --passes 4 --save ../motion59.json >../balance59.json
python -Werror -m benchmarks.shoe_partner_comparison ../motion59.json ../balance59.json
```

The comparison checks saved forces, rotations, pairing flags and reentry
against the last iteration. These checks cannot prove file identity.
It reconstructs the representative pulses on the supplied motion even
for older reports without pulse_history. Compare replay_minus_recorded_J
before using the result. The history sums the actual source vectors by
body over each leg, before interbody exchange. The four corner averages
and positive-y minus negative-y corner differences in K and cumulative
storage in J come from the forward state at each leg end.

The separate stroke replay gives intervals on the same motion. Scale its
work interval by each heat share for comparison with the deposited joules.
In comparison, outside is negative below, positive above and zero inside
the closed interval. No tolerance is added. The corner average is not an
area integral. Inspect converged, distributed.pair_flags and
pulses.over_capacity separately. Agreement does not validate a pairing,
bound feedback error or establish spatial convergence.

两条命令使用同一次保存的运动及末次迭代报告。比较前核对五帧的力、转角、
配对标志及再次进入规则，这些量不能唯一确定文件。即使旧报告缺少
pulse_history，也在给定运动上重建代表脉冲，先核对 replay_minus_recorded_J。
按段对两体实际注入向量分别求和，尚未扣除接触换热。段末前向温场给出
四角均值、正 y 侧减负 y 侧角点平均温差（K）及累计储能（J）。四角均值
不等于面积平均。独立配对重放的功区间按分热比例分别换算到两体。
outside 低于闭区间取负差，高于取正差，区间内为零，不加容差。
仍须检查迭代收敛、配对标志与容量超限。局部一致不能认证配对、反馈误差
或网格收敛。

### Same moving heat, two thermal grids / 同一移动热源的两网格差

After the previous cycle (five saves), use the same path
and report. The three trial integers are layers per body, plane divisions
per side and contact steps **per leg**. The baseline comes from the report.

```sh
python -Werror -m benchmarks.shoe_partner_local_history ../motion59.json \
  --match-rebalance ../balance59.json --resolution 8 --trial 8 3 2
```

Repeat with 12 2 2 or 8 2 4. Read trial_minus_baseline at each leg end.
The paired stroke, work, time and deposition point are common. Each
model retains its own contact matrices. Interpolate the surface response
onto a uniform grid whose count is the least common multiple of the two
counts. The common diagonal orientation preserves piecewise linear hats.
Use the analogous common time grid. In substep j of g (zero-based),
replace the original exponent z by z/g and multiply the output map by
exp(z (g−1−j)/g). Stack both banks with opposite output signs before
bounding the response to a stroke. Large coprime counts can be costly.

In exact arithmetic each insulated system stores the same total input,
so its difference is zero. storage_zero_included checks each **numerical**
interval without slack. False flags reveal that modal arithmetic and
integration errors are not enclosed. Keep these raw intervals even if
the differences are tiny. This is a conditional numerical comparison
on one frozen path, with no bound on feedback or discretization error.

沿用五帧同一路径及报告。trial 依次为两体各自的厚度层数、每边网格数、
每段接触步数，另可试 12 2 2 或 8 2 4。取试验减基准。每个配对滑移片
共用功、时刻及位置。两侧各保留原接触矩阵，按面内及时间计数各自的
最小公倍数细分。三角形对角线同向，故两套分片线性响应均能在公共
网格表示。时间子段需计入到原段末的剩余衰减，见上式。先把两套输出
反号拼合，再对每片响应求界。互质大计数成本可能很高。

绝热两体的累计总储能差解析为零。storage_zero_included 逐段检查数值
区间是否包含零，不加容差。漏零表示未包住模态运算和积分误差，保留
原区间。此处仅对冻结运动作条件数值比较，未认证反馈或离散误差。

### Check unit heat storage / 核对单位注热储能

```sh
python -Werror -m benchmarks.shoe_partner_local_history ../motion59.json \
  --match-rebalance ../balance59.json --resolution 8 >../local59.json
python -Werror -m benchmarks.shoe_partner_storage ../motion59.json ../local59.json --grid 8 2 2
```

Use the same path and stroke settings. Only pairing flags and counts
are checked across files. Repeat with grids 8 3 2, 12 2 2 and 8 2 4.
The model is insulated. For one joule at a surface node, every subsequent
total storage should be one joule. Let c be the products of the stored
surface and storage response coefficients, z the scaled modal exponents
and t the fraction remaining in the source step. The gain is
Σ c exp(t z). Later steps are already included in the coefficients.
At t=0 its error is Σ c − 1. Bound the change from there by summing
|c| times min(1,−z) for z≤0, or z/(1−z) for 0<z<1.

The audit uses rational arithmetic on stored inputs and rounds upper
bounds up to binary64. For each target it takes the worst node and
substep per source leg and multiplies by that leg's work upper bound
once. This assumes normalized nonnegative nodal deposits. It bounds
only the represented modal map in exact arithmetic. It cannot certify
subsequent floating evaluation, work bounds, temperatures or feedback.
It leaves the original zero-inclusion failures unchanged.

使用同一运动和功重放设置，跨文件仅检查配对标志和数量。绝热体系向
任一表面节点注入一焦耳，以后各段末累计储能都应为一焦耳。按上述公式
分开源子步剩余时间为零时的偏差与子步内漂移，后续各步已经计入响应系数。
用有理数处理存储系数，上界向上舍入。对每个目标段先取各源段内节点和
子步最坏值，再乘该段功上限一次。仅适用于非负且归一的节点分配和存储
模态映射的精确运算，不认证后续浮点运算、功区间、温度和反馈，也不
修改原储能差漏零记录。

### Isolate the insulated mode / 分离绝热守恒模态

Use the same motion and local history as in the storage test above.

```sh
python -Werror -m benchmarks.shoe_partner_conserved ../motion59.json ../local59.json --grid 8 2 2
```

Repeat on the other three grids. In responses(..., conserved=True)
restrict the evolving modes to a basis of the kernel of 1ᵀC, with C
the consistent capacity. At every switch only this part needs spectral
propagation. A unit deposit also adds the uniform temperature 1/(1ᵀC1)
to either mean, zero to either contrast and exactly one to storage,
independently of age and later switches. This uses the insulated model
even if assembled row sums differ slightly from zero. Local temperatures
retain floating projection and solve errors.

For every source node and target, subtract the original response from
the projected response. Sort the combined exponents z in increasing
order and form partial sums P of the signed products of input and output
coefficients. For remaining age fraction t in [0,1], summation by parts
gives a last term Pₙ exp(t zₙ) and differences of consecutive exponentials
multiplied by the earlier partial sums. Bound their magnitudes by
|Pᵢ| min(1,zᵢ₊₁−zᵢ) / (1−max(0,zₙ)), using just |Pₙ| in the final
numerator. This retains cancellation at repeated rates. Integer arithmetic
on common binary denominators precedes outward conversion. Maximize per
source leg before multiplying by its supplied work upper bound. Output
columns are shoe mean, shoe y contrast, platen mean and platen y contrast.
As above the bounds compare represented maps for normalized nonnegative
deposits, excluding floating evaluation, feedback and spatial error.

沿用上文路径、功上限和四种网格。将演化部分投影到容量加权零均值
子空间，在每次接触切换单独传递。每焦耳另给两体均值增加 1/(1ᵀC1)，
温差增加零，储能增加一焦耳。采用绝热模型，即使原组装行和稍偏离零。
局部温度仍有浮点投影和求解误差。

两套响应相减，把指数升序排列，对有符号系数乘积求部分和，用上述分部
求和公式包住任意源步剩余时间的变化。同率项保留相消。按共同二进制
分母用整数运算，每源段取最大后乘该段功上限，最后向外舍入。四列依次
为鞋均值、鞋 y 温差、底板均值、底板 y 温差。只比较给定非负归一分配
下的存储映射，不包括浮点评估、反馈和空间误差。

### Recompute after changing heat timing / 更改注热时刻后重算

```sh
python -Werror -m benchmarks.shoe_partner_rebalance benchmarks/data/shoe_partner_reset.json \
  --weighted --segment-pulses --depth 2 2 --plane 1 --plate-plane 1 --bins 2 \
  --strip-order 2 --allocation 1 --passes 4 --insulated --midpoint
```

Repeat without --midpoint and again without either final flag.
--insulated uses [separate uniform evolution](thermal.md#insulated-pulse-evolution--绝热脉冲演化).
--midpoint moves each deposit to the midpoint of its segment support
instead of the center of the estimated mean-time interval. This timing
perturbation need not match the first moment. Both options require
segment pulses. The motion, work and sources are solved again for each
run. Compare convergence, updated_N, pulse_history and over_capacity,
including failed cases. The coarse run supplies no mesh certificate.

去掉 --midpoint 和再去掉 --insulated 各复算一次。后者分离均温模态。
前者把各片注热从估计重心区间中心移至该片时间支持中点，这种扰动未必
保持一阶矩。两个选项均须用分片脉冲。每次重新求解运动、功及热源，
对比收敛、更新后力残差、各段局部读数与容量告警，保留失败。
粗网格对照不能确定离散误差。

### Separate seed and final differences / 区分初始与重平衡差

Save stdout from the three preceding runs as raw.json (neither flag),
insulated.json (--insulated) and shifted.json (both). Use the **same**
starting motion. Run from the checkout:

```sh
python -Werror -m benchmarks.shoe_partner_contrast ../raw.json ../insulated.json
python -Werror -m benchmarks.shoe_partner_contrast ../insulated.json ../shifted.json
```

All changes are second minus first. For work, shoe outflow and each
leg reading, seed compares the common starting path and final compares
the two last iterates. rebalance is final minus seed, using rational
differences of stored numbers before display rounding. This includes
both paths' changes and any residual iteration errors. Check convergence,
pairing and capacity flags first. Matching settings cannot establish
seed identity. An unconverged last iterate is not a fixed point.

上述三次标准输出依次按无开关、仅分离守恒模态、再改时刻保存，须来自
同一初始运动。均取后减前。总功、鞋流出热和各段读数分别比较初始路径
与两次末迭代。rebalance 取末差减初差，先按所存数值作有理运算再输出。
包含两条路径的变化及剩余迭代误差。先看收敛、配对和容量告警，
设置一致不能证明初始文件相同，未收敛末次结果不代表不动点。

### How much local heating comes from the capacity excess? / 容量超额会影响多少局部温升？

Run `python -Werror -m benchmarks.shoe_partner_excess ../motion59.json` on
the five-frame path above. Defaults use four bins per half cycle, two
allocation cuts per bin, strip order six and the 8 2 2 conserved map.
The hypothetical change removes only the positive excess over the
**full** chord-piece capacity, scaling both bodies' deposits together
at unchanged nodes and times. It neither fixes the reported work nor
enforces slip onset or the actual traction direction.

The capacity audit keeps original flags and compares stored work to the
integrated cap times maximum flow divided by stiffness using exact
squared comparisons. The full test includes any sticking portion.
active_over instead starts at the later of the piece start and the
stored onset. Their counts need not agree. For each bin add the upper
ends from excess_box. For each future readout take the largest over
source nodes of the sum of absolute modal coefficient products, times
1/(1−max(0,max z)) for scaled exponents z below one. This bounds
arbitrary nonnegative normalized deposits in that bin. Multiply by its
removed energy once and sum over bins. local_upper_K follows the four
columns above. The estimate covers represented response maps, excluding
floating evaluation, other work errors, changed pairing and feedback.

在上述五帧运动上运行命令。每半程四个时间格，每格两份分配，条带六阶，
采用 8 2 2 守恒映射。假定只移除超过整片容量的热量，两体同比例缩减，
沉积位置和时刻不变。保留原标志。用有理平方比较所存功与容量积分乘最大
流率除以刚度。整片包含可能的黏着部分，active_over 从片起点和记录的
滑移起点中较晚者开始。两者均未强制实际切应力方向。

每格汇总移除热量上界，对每个后续读数按上述公式取源节点最坏增益，
乘该格热量一次再跨格相加。四列顺序同上。限非负归一分配及存储映射，
不改原功，不包括浮点评估、其他功误差、配对变化或反馈。

### Which deposited pieces exceed capacity? / 哪些沉积片超过容量？

Append --capacity-audit to the segment-pulse rebalancing commands.
Inspect baseline/capacity_audit and each history entry's capacity_audit.
The records array retains the material point, face nodes, normalized
time interval, work, chord and split energies for each positive piece.
source_bin counts heat bins across the path from zero, before any
contact subdivision. allocation_bin counts finer allocation bins
within a leg. piece is only the local enumeration within a replay.
Match geometry and time explicitly before comparing different paths.
A change of pairing or partition may prevent a match.

For an already saved motion use
`python -Werror -m benchmarks.shoe_segment_capacity ../motion59.json --bins 4 --allocation 2 --strip-order 6 --details`.
The two rounding checks ask whether full-span capacity is still exceeded
after allowing a single rounding of piece work or of both cumulative
endpoints. Neither covers earlier arithmetic. Records can be large.

给分片脉冲重平衡命令增加 --capacity-audit，在初始及每轮结果的
capacity_audit 下查 records。逐正功片保存材料点、面节点、相对时段、
功、原弦输入与两体热量。source_bin 是全路径接触细分前从零开始的热格
编号，allocation_bin 是段内细分编号。piece 只在本次重放内编号。
跨路径须另按几何与时间配对，重新配对或分片改变时可能无法对应。
已有运动可用上文 --details 命令。两项舍入检查仅分别允许单次功或两端
累计值各舍入一次，不包括更早运算误差。逐片记录可能较大。

When both reports include capacity audits, shoe_partner_contrast also
returns capacity_changes on the seed and final paths. Match only unique
keys with exactly equal source and allocation bins, shoe material
coordinates, face node order and normalized time endpoints. Report all
unmatched piece numbers on each side, including ambiguous duplicates.
Changes refer only to this matched subset. Matching a face does not
prove equality of the moving partner's barycentric position.

两份报告都有容量明细时，差分工具另给初始和末路径的 capacity_changes。
只匹配两侧均唯一且源格、分配格、鞋材料坐标、面节点顺序、相对时间端点
全部相等的片。分别列出其余编号，包括重复键。变化只针对已配对部分。
面相同不保证运动配对点的重心坐标相同。

### Compare different segment partitions / 对齐不同分片

Save the JSON output of the three coarse rebalancing commands above
with --capacity-audit as raw.json, insulated.json and shifted.json in
the parent directory. Keep the same seed, source grid and quadrature.

```sh
python -Werror -m benchmarks.shoe_work_domain ../raw.json ../insulated.json
python -Werror -m benchmarks.shoe_work_domain ../insulated.json ../shifted.json
```

On the seed and final paths group by exact shoe material coordinate
and source bin. Cut each group at the union of recorded leg fractions.
Cell indices refer to adjacent entries of fraction. Keep both lists of
piece IDs, including changes of ordered face nodes and multiple coverage.
Point supports have their own lists. No deposit in a cell means no
recorded positive heat there. Matching nodes does not fix a platen point.

delta_J sums the two stored heat shares once per piece, trial minus
reference. Compare sum_abs_group_J with its magnitude for cancellation.
moment_J_s bounds the difference of first time moments since startup
(two milliseconds total). after_cut_J_s uses max(t−cut,0) at each knot.
Place each signed mass at its most favorable or unfavorable endpoint for
each reading. Use exact rational arithmetic on stored numbers and round
intervals outwards. Scalar sums are nearest floats. The relaxation allows
any independent nonnegative measure on each closed support, even for
identical records. Different cuts need not attain extrema together.
No slip law, capacity feasibility, temporal distribution or physical
work accuracy follows from these enclosures. Retain all previous flags.

将上述三组粗格命令加 --capacity-audit 的标准输出按顺序保存为上级目录下
raw.json、insulated.json、shifted.json。固定初态、热源格和求积点。
初始与末次分别按鞋材料坐标和源格精确分组，用两侧段内相对时间端点并集
切分。每格保留两边片号列表，区分节点顺序变化、单侧与多重覆盖，点支持
单列。无记录仅表示未记正热量。同面不保证压板材料位置相同。

两体热量各片只计一次，取试验减参照。对照逐组绝对差之和与净差。
一阶矩自两毫秒往返起点计，各切点另给正部函数 max(t−切点,0) 的功积分差。
每片质量按符号取最不利端点，用所存数的有理值计算，区间向外舍入，标量取
最近浮点。即使记录相同也允许独立非负分布，各切点极值未必同时达到。
不保证滑移律、容量可行、实际功或注热时序正确，保留原告警。

### Where did each representative pulse land? / 各代表脉冲落在哪里？

Use the same report pairs, adding --save for each final motion.

```sh
python -Werror -m benchmarks.shoe_deposit_moments ../raw.json ../insulated.json ../raw-motion.json ../insulated-motion.json
python -Werror -m benchmarks.shoe_deposit_moments ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

Rebuild the last path and require equality of the capacity audit,
pulse observations and work with the report. capture follows record
order. Use the actual step offset and normalized platen point before
nodal interpolation. Weight time and both platen coordinates by the
sum of the two stored heat shares, to follow where the work occurred
on the pair. Compare signed totals and sums of absolute changes by
source bin and shoe point. Time starts at zero using the stored step
duration. Differences use rational arithmetic before float display.

outside_time compares the offset with the stored direction interval
mapped exactly from the piece to the step. no_float_offset lists pieces
without a binary64 offset in that closed interval and step. max_distance_s
and sum_distance_J_s use distances to the interval before intersecting
with the step, the latter weighted by heat. time_defect_J_s encloses
the signed representative moment minus any moment in those intervals.
These diagnostics retain full_over pieces. They condition on floating
inputs, without proving the direction model, work or pairing. They
exclude nodal allocation rounding, thermal propagation and sensor errors.

同一组报告生成时另加 --save 保存末路径。重算末路径，要求容量明细、
脉冲观测和功与报告相同。按原顺序保存步内实际时刻和节点分配前归一化
压板材料点。以两体所存热量之和加权，比较自零时起的时间和压板两坐标
一阶矩。分别给出净差及按源格与鞋材料点分组的绝对差之和。

把所存方向时间区间精确换到步内，列出代表时刻在区间外、以及区间与该步
交集不含双精度数的片号。取与步求交前到区间的最大距离和热量加权距离和，
另给代表时间矩减区间允许时间矩的有符号范围。保留容量超限片。仅以所存
浮点数为条件，不证明方向模型、真实功、材料配对、节点分配或温度精度。

### Heat timing at fixed motion / 固定运动的注热时刻

```sh
python -Werror -m benchmarks.shoe_timing_budget ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

Use the coarse four-leg comparison above. Rebuild each final path
before forming its conserved modal response. Move only the pulse time
within its step. nearest moves to the closest point of the stored
direction interval, even when no binary64 offset is available. any
allows the entire interval. For each step sum heat times displacement
in step fractions. The derivative of exp(z a) with respect to relative
age a in [0,1] is bounded in magnitude by |z|/(1−max(0,max z)) for
max z below one. Multiply each absolute modal product by this bound,
sum over modes and take the maximum over surface nodes. Apply to all
future leg observations in the order shoe mean, shoe y difference,
platen mean, platen y difference. The explicit uniform storage mode has
zero derivative. Bounds use rational arithmetic on stored response maps
and nonnegative normalized allocation. They exclude floating evaluation,
pairing, work and feedback errors. All over-capacity records are retained.

Separately changes compares midpoint and direction pulses on the
direction motion, then switches to the rebalanced midpoint motion.
fixed_K and feedback_K sum to final_K before conversion to floats.

沿用上文粗格四段对照。分别重建末路径，用显式守恒响应，只在步内平移
脉冲时刻。nearest 移至所存方向区间的最近实数点，即使没有可表示的双精度
时刻。any 允许整个区间。按步累计热量乘相对时间差。用上式约束指数导数，
对各模态乘积取绝对值加权求和，再取最坏表面节点。输出逐段依次为鞋均值、
鞋沿 y 差、压板均值、压板沿 y 差。均温储能项导数为零。按所存响应和
非负归一分配作有理计算，保留超限片，未计浮点评估、配对、功或反馈误差。

另在原方向运动上只改中点注热，再切至中点重平衡运动。转浮点前两项有符号
温差之和等于总温差。

### Signed modal time sensitivity / 有符号模态时刻灵敏度

```sh
for name in insulated shifted; do
  python -Werror -m benchmarks.shoe_signed_timing "../$name.json" "../$name-motion.json"
done
```

Compare any in normalized_worst_node with local_change_K. The latter
holds each actual represented nodal deposit fixed and moves its pulse
from the recorded step offset to an arbitrary time in its direction
interval. It uses the same four columns as above. Combine equal rates
before bounding the signed derivative over each pulse's own age range.
For relative offset x, the derivative of exp(z(1−x)) is −z exp(z(1−x)).
Enclose exponentials with 96 squarings from 1−y and 1/(1+y), where
y is the nonnegative exponent magnitude divided by 2^96. Round fixed
point products outwards at 224 fractional bits. For magnitudes at least
224 use [0,2^−224]. Sum per-pulse mean-value bounds.

For the midpoint report independently switch back to direction times
on the same motion. outside lists (leg,column) differences beyond
the calculated interval. The comparison includes floating arithmetic
and may use offsets just outside the direction range. The bounds refer
only to the stored modal maps, without those effects or rebalancing.

比较 normalized_worst_node 下的 any 与 local_change_K。后者固定每片
实际浮点节点注热向量，将脉冲从记录时刻移到方向区间任意时刻。四列同前。
先合并重复衰减率，再按各片时龄区间包围有符号导数。按上式缩放指数，
用 224 位小数向外舍入并平方 96 次，逐片按中值定理累加。中点报告另在
同一运动上换回方向时刻，outside 列出超界的段与列。重放含浮点评估和可能
略出方向区间的时刻。界只针对所存模态映射，不计这些影响及重平衡。

### Work in a moving material frame / 运动材料坐标下的功矩

Use the two coarse insulated reports and their last paths saved above.

```sh
python -Werror -m benchmarks.shoe_joint_moment ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

For speeds −0.01, 0 and +0.01 m/s, integrate the signed length
platen y minus shoe y minus speed times time since startup against
both heat shares together. Use the same work distribution for position
and time within each piece. With chord_inputs, each allocation piece
now retains bary, the three unnormalized barycentric polynomials
in ascending powers of leg fraction. Form the material offset N/D
on the recorded face, including the shoe offset. For its endpoint
line L, divide each cubic Bernstein coefficient of N−LD by the
corresponding degree-elevated coefficient of D. Positive denominator
controls make the ratio a convex combination of these values.

Add this defect range to the extrema of L−vt at the two limits of
the direction mean time. separate_J_m instead takes the extrema of
L and −vt independently. Arithmetic uses rationals on stored inputs,
rounding bounds outwards and representative values to nearest.
outside lists representative deposits beyond their own joint bounds.
Keep all time and capacity flags. These conditional bounds assume
the recorded mass, mean interval, face and support even when the
capacity check fails. They do not establish that such slip exists.

timing freezes the direction motion and switches to midpoint time.
feedback then switches to the rebalanced midpoint motion. total
compares the original and final representatives directly. For each
common source bin and shoe point split the change in W times mean
length into mean length across runs times ΔW, and mean W across runs
times change in mean length. Assign one-sided groups to unmatched.
sum_abs_group_J_m follows this same order. The centroid term includes
changes in the distribution within a group. The decomposition cannot
isolate errors in inherited traction, true work or face selection.
These are synthetic coarse runs without a spatial error bound.

使用上文两份粗格绝热报告和末路径。输出两体热量之和加权的有符号长度矩
（焦耳米），长度为压板 y 减鞋 y 再减速度乘自起动时的时间。每片位置与
时间共用功分布。chord_inputs 另存按段内时间升幂排列的三组未归一重心
系数 bary。把面上相对材料位置写成 N/D，取端点连线 L。三次 Bernstein
形式下 N−LD 与 D 对应系数之比的范围包围位置余项，要求分母系数为正。
在方向均时区间两端取 L−vt 极值再加余项范围，另与分开取极值比较。
按所存数值有理计算，界向外舍入。outside 列出各自越界片，保留时刻和
容量告警。即使容量超限也按所存功、面、时段和均时条件计算，不保证滑移可行。

先在方向运动上切换到中点时刻，再换成中点重平衡运动。另直接比较首末。
同一源格和鞋点的变化拆为两次平均长度乘功差、两次平均功乘长度差，
单侧组另列，分组绝对值和依此顺序。重心项含组内分布变化。未分离继承
切应力、真实功或配对误差，也不能据此判断高分辨率精度。

In the analytic return check (`PYTHONPATH=.:tests python -Werror -m unittest test_shoe_joint_moment`),
the partner reenters halfway through a one-second return. The 0.25 Pa
cap and 8 Pa/m spring require sticking for 1/32 m after reset and
2/32 m with carried stress. Over the remaining slip of 3/32 or 2/32 m,
the moving offset at 0.25 m/s is exactly −0.25 m. Thus the two work
moments per area are −3/512 and −2/512 J/m.

解析例在一秒回程中途恢复配对。限值 0.25 Pa，刚度 8 Pa/m，重置和继承
应力分别先黏着 1/32 和 2/32 米，再滑移 3/32 和 2/32 米。以 0.25 m/s
跟随，偏移恒为 −0.25 米，单位面积功矩分别为 −3/512 和 −2/512 J/m。

### Time at a specified work / 指定功下的重心

```sh
os-physics examples/slip_timing.json
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),work_J_m2=0.36766283202775957)))' < examples/slip_timing.json | os-physics -
```

The first input's 0.6 J/m² still exceeds the range. With timing
enabled, a positive work W inside the unrounded range also returns
fixed_work_centroid. It conditions on that exact input W. For each
trial x, add xW to the extreme integral of (t−x) dW described above.
Divide by W to bound the centroid. The derivative of this moment
bound is W minus the mass selected by the two flow limits. Bisect
that difference up to 54 times, retaining the strongest bound.
At either total capacity endpoint integrate the corresponding
density directly. The original centroid remains unconditional on W.

In the second synthetic input W approximates the integral of tanh(2t)
from 0.25 to 0.75. Independent quadrature gives centroid 0.52460874.
With 128 panels the conditional range is inside [0.5226639, 0.5265693].
The calculation treats W as given without a rounding allowance. It
cannot certify that an admissible physical trajectory produces W.
See `PYTHONPATH=.:tests python -Werror -m unittest test_slip_work`.

首例的 0.6 J/m² 仍超限。启用 timing 且正功 W 在未舍入范围内时，另报
fixed_work_centroid。对候选时刻 x，把上述 (t−x) dW 极值积分加上
xW 再除以 W，得到同一功下的时间重心界。矩界对 x 的导数是 W 减去
两侧流率端点给出的功。对此差二分至多 54 次，取最紧界。若功正好等于
某端容量，则直接积分该端密度。原有 centroid 不变。

第二个合成例的功近似 tanh(2t) 在 0.25 到 0.75 上的积分。独立求积重心约
0.52460874，128 片条件范围落在 [0.5226639, 0.5265693] 内。输入功按所存值
精确处理，未计舍入，不证明存在满足此功的物理轨迹。

### Does the saved coordinate fit? / 存储坐标能否落入区间？

From the four-leg reports and motions used by shoe_joint_moment run
each pair separately.

```sh
python -Werror -m benchmarks.shoe_position ../insulated.json ../insulated-motion.json
python -Werror -m benchmarks.shoe_position ../shifted.json ../shifted-motion.json
```

For the zero-speed y projection, keep one common bound per piece.
Evaluate the rational path at the midpoint of the admissible time
means. This diagnostic point need not equal the actual mean.
Replace it by the stored barycentric box center projected in the
platen frame, clip negative weights, normalize, then compare with
the actual floating deposit. The last step includes rounding in
normalization and dot product. Each change is relative to the preceding
stage, weighted by the combined work for the moment in J m. The raw
center and clipped weights need not sum to one.

Counts outside in that order were 0/19/19/17/24 and 0/19/19/22/29.
Each interval contained some binary64 y. nearest_change_m gives the
signed shortest change to enter the interval, at most 4.34e−19 m in
magnitude here. It is a diagnostic only. It does not guarantee a
simultaneous y, z and time realization or change any stored pulse.
The 35 pieces without a representable offset in each run remain.

沿用四段报告和对应运动，固定零速 y 投影的逐片联合界。依次检查允许
平均时刻区间中值处的有理轨迹点、平板坐标系中方向盒中心的直接投影、
裁去负权、归一化和实际浮点存储。第一点未必等于实际均值。末步包含
归一和点积的浮点误差。各步相对上一步给出变化，功矩按两体合计功加权。
方向与中点两组越界片数依次如上。每片都有可表示的 y，最短有符号改变量
绝对值最大约 4.34e−19 m。不修改原脉冲，也不保证 y、z 与时间能联合
实现。每组仍有 35 片没有可表示的步内时刻。

### Can one distribution give all three means? / 三个均值能否共用分布？

```sh
python -Werror -m benchmarks.shoe_joint_hull ../insulated.json ../insulated-motion.json
python -Werror -m benchmarks.shoe_joint_hull ../shifted.json ../shifted-motion.json
```

Use the preceding four-leg histories. Let s run from 0 to 1 on each
piece, with platen coordinates Ny/D, Nz/D given by the stored quadratic
barycentric chart. The cubic Bernstein controls of (sD, Ny, Nz, D)
have positive last entries. Divide through by those entries. The
resulting hull contains every joint mean. Slice it at the saved y,z
by enumerating mixtures of at most three vertices, sufficient at a
linear extremum with three equalities. Classify by first exclusion
in the order position, direction-time interval, saved offset.
The counts including unresolved were 93/56/79/10 for direction
and 98/55/85/0 for midpoint.

Independently solve the four homogeneous equations for the cubic
Bernstein moments of dμ/D, where μ is a probability measure. For
monomial moments m, the two matrices with entries m(i+j+1) and
m(i+j)−m(i+j+1), i,j=0,1, must be positive semidefinite since
they integrate squares against s and 1−s. Check the time interval
first. Keep deficient systems unresolved. For rounded, allow each
stored y,z and step offset its own closed half-spacing interval,
keeping the chart, duration and direction bounds fixed. Take extrema
of the linear entries on the corners, then test the determinant by
intervals. This only assesses a final rounding of the triple.

For direction, exact excludes 38 by time and 194 by moments, leaving
6. With final rounding the counts are 9, 83 and 146. Midpoint still
excludes all 238 by time. These tests concern representative triples,
without any inference of actual slip history from an exclusion.

片内参数 s 从 0 到 1。把二次分式坐标与时间写成上式齐次三次 Bernstein
形式，除以正的末分量得联合均值外包。在所存 y,z 处固定位置，按三个
等式的线性极值至多需三个顶点。依次排除位置、方向时刻范围、所存时刻，
两组计数含末项未决如上。

另解四个齐次矩方程，检查一次多项式平方分别乘 s 与 1−s 后积分非负。
先验时刻，秩亏保留未决。rounded 给 y,z 和步内时刻各自相邻浮点中点
组成的闭区间，其他输入不变，按角点求矩阵元素范围再验行列式。方向组
精确存储值按时刻与矩分别排除 38 和 194 片，余 6。仅计末次舍入后
分别排除 9 与 83 片，余 146。中点组仍全部 238 片时刻越界。这里仅查
代表点，不能据此反推真实滑移历程。

### Which computation moved the triple? / 哪步计算改变了三个均值？

Reuse the four-leg files above, one step per leg.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for name in insulated shifted; do
  python -Werror -m benchmarks.shoe_pulse_roundoff "../$name.json" "../$name-motion.json"
done
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_pulse_roundoff test_shoe_joint_hull test_deposit_moments
```

Start with the saved direction box. For each pulse, ledger returns
exact signed changes from the raw projected centre in metres and
the ideal offset in seconds. Propagate the time sum and halving
through the exact piece width, then account for the rounded width
times the computed mean, product rounding, addition, clipping and
step scaling. The midpoint control starts at 1/2. For position,
separate negative-weight clipping, exact normalization, rounding
of the mass sum, component division and the final dot product as
a whole. Clipping and exact normalization can change a result even
without rounding. The command reports peak absolute changes.

Around each saved value arithmetic allows the sum of the absolute
observed changes. with_box adds the projected coordinate radii and,
for direction timing only, the mapped half-width in time. Both
intersect the resulting times with the saved direction interval and
repeat the cubic moment test. This diagnostic loses correlations and
uses the actual arithmetic on this replay. It neither certifies the
upstream direction box nor bounds errors for different inputs.

沿用前述四段合成输入。ledger 按有理数记录每片相对原方向盒中心直接
投影（米）和理想步内时刻（秒）的有符号变化。时间依次计入求和、折半、
区间宽度、乘法、加法、裁剪与步长换算。中点组从 1/2 起算。位置分开
负权裁剪、精确归一、权重和舍入、分量除法和整个点积。前两步本身也
可能改变读数。命令输出各步绝对值峰值。

arithmetic 在所存值两侧各放宽实际各步变化绝对值之和。with_box 再加入
各方向投影半径，仅方向组时间另加映射后半窗宽。两者均与所存方向时间
区间求交后检验三阶矩。该诊断丢失相关性，仅描述此次复算，未证明上游
方向盒有效，也不估计其他输入的舍入。

### Can the direction box itself hold a joint mean? / 方向盒本身能容纳联合均值吗？

```sh
for name in insulated shifted; do
  python -Werror -m benchmarks.shoe_direction_simplex "../$name.json" "../$name-motion.json"
done
```

Before clipping, check the three saved barycentric intervals against the
sum-one plane. Vertices lie on two independent box faces, even for a point
or line segment. Keep negative weights if the box permits them. For each
coordinate intersect with the rational chord enclosure over the saved
mean-time interval. Check the sum again. Use the remaining polygon's
vertices crossed with the two time endpoints to bound the cubic moments.
Two weights and the sum fix the third. Report only the first exclusion
per piece, keeping singular systems and inconclusive tests separate.
All stored coefficients are treated as exact. This checks compatibility
of the box and chart, independent of the chosen deposit or work magnitude.

裁剪前先检查三个重心区间与和为一平面是否相交。交集顶点至少落在两个
独立盒面上，线段与单点也适用。不排除盒内负权。按所存平均时刻区间和
分式轨迹的弦外包逐分量取交，再验总和。取交多边形顶点与两个时间端点
组合，以前两权和总和确定第三权，检验三阶矩。每片只报首次排除，单列
秩亏和未决。所存系数视为精确值，只核对方向盒与轨迹是否兼容，未约束
实际沉积点或功的大小。

### How much work can the histories share? / 两条历程最多能共有多少功？

```sh
python -Werror -m benchmarks.shoe_work_overlap ../insulated.json ../shifted.json
```

Use the same four-leg reports. Read seed_overlap and final_overlap.
Within each source bin and shoe material point, let each piece divide its
combined shoe and platen heat arbitrarily among compatible pieces on the
other run. Compare closed interval intersection, positive-length overlap,
and positive overlap with identical ordered face nodes. A bipartite
maximum flow limits each piece to its own energy even when many cuts
cross it. Every allowed pair can carry more than the full reference
total. Check the result against the capacity of the residual reachable
cut in exact arithmetic. Pairs give one allocation, which need not be
unique. The two unmatched amounts in joules are computed before rounding
for display. This relaxation ignores rates, direction, and inherited
state. Equal face nodes do not imply equal positions or valid pairing.

同一四段报告，分别看初始与最终历程。只在同源格、同鞋材点内允许
任意拆分两体合计热量。两片依次要求时段闭交、正长交、正长交且面
节点顺序相同。二分图最大流限制每片总分配量，任意一对的边容量均
超过参考总功。按残余网络可达割的容量有理复核。输出一组分配与
两侧各自的剩余焦耳数，先算差再转浮点。分配可以不唯一。放松了
流率、方向及继承状态，面节点相同也不能推出位置相同或配对有效。

### Can common work occur at the same time? / 共同功可以同时发生吗？

```sh
python -Werror -m benchmarks.shoe_work_cuts ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

Use the final four-leg histories with their saved direction time bounds.
For a piece on [a,b] with mean in [l,h], the fraction after an interior
cut c is at least max(0,(l−c)/(b−c)) and at most min(1,(h−a)/(c−a)).
These follow by placing the two portions as late or as early as possible.
Check both open and closed tails and handle endpoint atoms separately.

Try every support and mean endpoint within each shoe point and source
bin. The excess of one side's lower tail mass over the other side's
upper tail mass cannot be shared. Subtract that excess from the first
side's total to bound common work. Use only the strongest bound per
group, including the closed-intersection flow limit. A tightening
witness gives the exact leg fraction as a rational string. The output
is conditional on the saved intervals. It neither optimizes over all
cuts nor constructs a compatible history.

只用最终四段历程。片支撑 [a,b]，均值范围 [l,h]。在内部切点 c，
分别把切点两侧的功尽量往后或往前放，得上式尾部比例界。切点本身
计入和不计入各算一次，另处理端点集中的功。按鞋材点和源格，把所有
支撑及平均时刻的端点逐一作为切点。一方尾部功下界超出另一方尾部功
上界的部分不能共有。从前者总功扣除超出量，给出共有功上界。与闭交
最大流一起每组只取最紧界。收紧时用有理数字符串报告腿内切点。假设
所存时间区间有效，未遍历所有切点，也未构造可行轨迹。

### Which shared work survives a rate limit? / 流率约束下还能共有多少功？

```sh
python -Werror -m benchmarks.shoe_work_rates ../insulated.json ../shifted.json
```

In seed_rates and final_rates compare positive_J with each common_J.
Treat each piece's combined heat divided by its recorded area-specific
work as its effective area. Map the local stroke interval affinely onto
the saved leg interval, conserving integrated work. In free, multiply the
linear cap by the positive part of (trial stress increment norm minus
cap increment) divided by tangential stiffness. In incoming and refined
use the saved initial shear and slip_work's upper sliding projections
with one and eight panels respectively, including onset uncertainty.
For an initial stress outside its disk keep the free limit and flag the
piece. Also flag work below or above the calculated bounds.

Integrate the smaller of the two upper rates on every intersecting
panel pair, splitting at a crossing. Round this edge capacity upwards
once before the rational flow and cut comparison. Subtract from the
positive-overlap limit before display rounding to get tightening_J.
All totals refer to recorded energies. If a capacity check fails, the
flow still bounds a match of subamounts under the stated upper limits.
It does not construct two feasible trajectories, propagate uncertainty
in inherited stresses or establish valid face pairing.

在相同的源格与鞋材点，初始与末态分别比较正长交上限和限流后的
共同功。用两体热量之和除以单位面积功估计每片有效面积；局部行程
区间仿射映到腿内时段，保持功不变。free 的上限为线性摩擦限值乘
试应力增量范数减限值增量的正部，再除以切向刚度。另按所存初应力
用一段和八段滑动投影上界，保留起滑区间。初值在盘外时回退到 free
并标记，另列功偏低与偏高的片号。

每对子段按两侧流率上界交点分割，积分逐点较小者。边容量向上舍入
一次后按有理数核对最大流与割。显示前先算相对正长交的收紧量。
即使容量检验不合也保留原功，仅约束在给定上限内可匹配的部分。
未构造可行轨迹，未传递继承应力误差，亦不能确认面配对。

### Is the same platen material involved? / 压板材料位置是否吻合？

```sh
python -Werror -m benchmarks.shoe_work_locations ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

Replay the final four legs on the original 10 mm square platen to recover
the saved face charts. Compare same_nodes (identical ordered node lists)
with tolerances on both absolute differences in y and z, measured at
the same leg fraction. Both use the eight-panel upper rates above.
A different face can pass the position test, while the same face can
fail it. Coordinates describe undeformed platen material.

For a coordinate N/D on one face and M/E on the other, require
τDE ± (NE − MD) ≥ 0. Check positive quadratic denominator controls
and use degree-four Bernstein products of the stored polynomials in
exact rational arithmetic. A nonpositive control vector with any
negative entry excludes the open interval. Nonnegative controls for
all four inequalities admit the interval. Bisect mixed cases to depth
zero or six. Include unresolved spans in upper_J (rounded up), with
their summed edge capacities before flow constraints shown separately.
At zero tolerance a nonzero difference polynomial has at most isolated
zeros and admits no finite-rate mass. This test can distinguish tiny
arithmetic changes at zero tolerance. It cannot select a physical
tolerance, eliminate the recorded pair_exceeded flags or prove contact.

复放原 10 毫米方压板末四段，取所存面的材料坐标轨迹。对比有序面
节点一致与同时刻 y、z 两个方向的位置差绝对值均不超过给定容差。
两者都用上节八段上界。同一面上位置可能不合，跨面位置也可能吻合。
比较的是压板未变形材料坐标。

每个坐标按上式消去分母。先检查二次分母控制值为正，再按所存系数
有理计算四次 Bernstein 乘积。某组控制值非正且至少一个为负时排除
开区间，四组均非负时保留。其余二分到深度零或六。向上舍入的
upper_J 包括未决段，另列其施加网络约束前的边容量和。零容差下非零
差多项式只有孤立零点，不能承载有限流率下的功。此时极小算术差异
也会影响结果。不能据此选物理容差、撤销配对超限或认定接触成立。

For each comparison, within_upper_J repeats the flow with the same
capacities using only edges with two within flags. At any optimum of
the original relaxed flow, its restriction to these edges cannot exceed
that second maximum. The difference, rounded down, gives
flagged_at_optimum_lower_J. It concerns that graph optimum only.
Passing a stroke check is a necessary condition under the model.

每项另以相同边容量，仅保留两端均为 within 的边求最大流。原放松
最优流在这些边上的部分不超过第二个最大值。两者之差向下舍入，
给出原图达到最优时至少一端异常的功下界。仅针对图上最优值，
通过单片检验只表示满足模型的必要条件。

### Can two partners use the same half of a stroke? / 两个配对能共用前半程吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.shoe_work_shared ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

Use the four synthetic files above. Compare the final paths at 1000 and
1 fm per coordinate, with six bisections and eight rate panels. At each
shoe point and source bin split at every support, rate and retained
position interval boundary. Keep unresolved position intervals. Each
piece has a total energy cap and one additional cap per slot, the integral
of its upper rate. All simultaneous partners share this latter cap.
Limit each pair in the slot by the integral of the smaller rate, including
interior crossings. Compare rational max flows with and without slot
vertices, checking each against a cut. Both keep exact pair capacities
until output, avoiding the earlier upward rounding per edge.
A 1 J uniform stroke facing two 0.5 J first-half strokes can share at
most 0.5 J even though pair limits alone admit 1 J. Complementary halves
restore 1 J. The graph still relaxes variation within slots and imposes
no inherited state continuity.

Arrays list reference then trial. For piece energy E and integrated upper
rate U over its support, let C count only times covered by any opposite
support in the group. Sum U−C in missing_time_capacity_J. Sum the positive
part of E−U in rate_deficit_lower_J. Restricting to covered times increases
that deficit by max(0,E−C)−max(0,E−U), summed in extra_time_deficit_lower_J.
These diagnostics ignore opposite rates and positions. unmatched_lower_J
already includes their effect through the shared flow. Do not add these
figures together. For off-disk starts, disk.excluded lists pieces whose
smallest possible stress norm exceeds the largest initial limit in
independent closed last-rounding cells. The rest remain unresolved.
Neither case changes the fallback free rate or models earlier error.

按上节四份合成文件，比较末态每坐标 1000 和 1 飞米容差、六次二分和八段
流率。同鞋材点同源格，按所有时间支撑、流率和保留的位置区间端点分段，
未决区间也保留。各片受总能量限制，另让同时配对共享该片每段流率上界
积分。每条配对边按两流率较小者积分，含段内交点。有无分段共享约束都
用有理数核对最大流与割，边容量不提前舍入。1 J 匀速整片对两个各
0.5 J 的前半片，单独限边允许 1 J，共享后至多 0.5 J。互补两半恢复
1 J。仍放松段内变化，未施加继承状态连续性。

双侧数组依次为参照和试算。每片热量 E，全程流率上界积分 U，其中仅计
同组对侧任一片覆盖时段为 C。上文三项依次累加缺时容量 U−C、原流率缺口
max(0,E−U)、限制到共同时段后增加的缺口 max(0,E−C)−max(0,E−U)。
这三项忽略对侧流率与位置，不能另加到共享图未匹配量下界。对盘外初态，
用独立末次舍入闭盒检查最小应力模是否仍大于最大初限值，列出排除与未决
片号。均沿用自由流率，未计更早算术误差。

### How much rounding could account for an off-disk start? / 盘外初态需要多大舍入量？

```sh
python -Werror -m benchmarks.shoe_disk_margin ../insulated.json
```

Use the saved direction report directly. For each off-disk start write
x,y for the absolute shear components and a for the initial cap in Pa.
Take half the spacing toward zero for x,y and toward +∞ for a. Scale
these widths by λ and test
max(0,x−λdx)² + max(0,y−λdy)² ≤ (a+λda)².
Set the omitted widths to zero for stress_only and cap_only. At λ=1
an integer comparison determines excluded exactly. Bisection on a
2⁻⁴⁸ grid encloses the least scale before outward conversion to floats.
Closed midpoint cells include ties. Non-exclusion cannot identify which
input changed or establish admissibility of the recorded start.
excess_storage_J_m2 brackets (x²+y²−a²)/(2k) at recorded stiffness k.
This radial excess is separate from frictional heat and the energy
change from any particular storage correction.

直接读取方向组报告。逐片取初剪应力绝对分量 x、y 和初限值 a（Pa）。
应力向零，限值向正无穷取相邻浮点间隔的一半，乘 λ 代入上式。仅变应力
或仅变限值时，其余半宽置零。λ=1 处用整数直接判别排除，在 2⁻⁴⁸
网格二分夹住最小倍数，再向外转换为浮点数。闭盒包括中点相切。未排除
不能确定误差来源，也不能认定所存初态合格。按所存刚度 k 报盘外径向
超额储能密度 (x²+y²−a²)/(2k)，单位 J/m²，和滑移热、具体储存校正
造成的能量变化分别记账。

### Can adjacent strokes share their shear? / 相邻弦能否继承应力？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.shoe_continuity benchmarks/data/shoe_partner_reset.json
```

Replay the synthetic corrected motion on order-two strips. Include active
strokes with zero reported heat. Compare consecutive strokes of one shoe
material point only at a common time and equal positive Coulomb cap.
The target shear components always have closed binary64 midpoint cells.
For the preceding stroke, fixed holds all inputs exact, stress varies
only its initial shear and all varies both shear vectors and both caps
in such cells. Restrict to admissible starts. All modes share the same
physical end and next start cap. Gaps and changed caps are separate.

For affine trial increment v and cap a+(b−a)t, bracket the outward exit by
the quadratic disk equation. After exit the signed half-angle tangent
relative to v decays by exp(−|v|∫dt/cap). Bound that integral by monotonicity
in both caps and exit time. Use 192-bit mpmath interval arithmetic.
Test the target radius first, then the two components. In the all case,
of 152 equal-cap connected links, 35 fail the radius test and one more
fails a component. None of the 46 such links with stored next shear
outside the disk fail these tests. Overlap leaves the link unresolved.
Earlier arithmetic, chart errors, release, reset and consistency over
multiple links are outside this test. No heat accounting is changed.

按二阶条带重放合成 corrected 位移，包括未报热的活动弦。只核对同鞋材点、
时间相接、限值相等且为正的相邻弦。后弦初剪应力取双精度末次舍入闭盒。
前弦 fixed 固定输入，stress 仅放宽初应力，all 放宽初应力、试增量和
两端限值。仅考虑盘内起点，交界处共用限值。断时、变限值另列。

用二次式夹住出盘时刻。此后相对试增量方向的有符号半角正切按上式衰减，
用积分对两端限值及出盘时刻的单调性取界，采用 192 位 mpmath 区间计算。
all 下 152 个同限值相接点中，35 个半径不合，另有 1 个分量不合；
其中后弦初应力盘外的 46 个均未排除。相交仍未决，未覆盖更早算术、
图面误差、释放、重置及多次继承一致性。未修改热账。

### How much work is attached to conflicting records? / 矛盾记录涉及多少功？

```sh
python -Werror -m benchmarks.shoe_chain_heat benchmarks/data/shoe_partner_reset.json
```

Use the same replay and all-input rounding model. Intersect each
stroke's final shear box with the next initial box. Propagate this
intersection and constrain the shared cap by the norm interval
(equality on the rim, upper envelope for stick). Stop each search at a
gap, changed cap, indeterminate step or contradiction. Keep minimal
detected conflict intervals per material point, with inclusive stroke
indices. Two sticking increments of 0.75 ulp at a recorded 1 Pa can
each preserve this reading under midpoint rounding, yet cannot do so
in succession. The corrected replay adds no longer exclusions to
the 36 adjacent ones. Other links remain unresolved.

Charge each stroke its recorded-law loss density times strip area.
For each interval require at least one selected record. For the
earliest ending interval, try every member i and add the optimal cost
over intervals starting after i. Nonnegative weights allow omitting
earlier selections. Use rational arithmetic on binary64 inputs and
outward rounding for reporting. Solve separately for fewest records
(34) and least attached work (102.988 µJ, including 89.837 µJ assigned
to the shoe by the fixed share). Counting each involved stroke once
gives 219.859 µJ out of 363.489 µJ. These are diagnostic exposure
totals. They do not bound heat error or identify which record is wrong.
They cannot be added to unmatched work in other audits.

沿用全部输入末次舍入模型。将弦末剪应力区间与下弦初态盒相交，结合模长
约束共用限值（盘缘取等，粘着取不等），继续向前传播。遇断时、变限值、
无法判定步骤或矛盾即停。逐材点保留检出的最小矛盾区间，弦号含两端。
记录 1 Pa 时两次各 0.75 个浮点间距的粘着增量，单次都可能仍报 1 Pa，
连续两次则不行。合成 corrected 位移仍只排除 36 对相邻弦，其他未决。

每弦按原算法耗散密度乘条带面积计价，每个矛盾区间至少选一弦。从最早
结束的区间逐个试选 i，再求起点晚于 i 的区间最小代价。按二进制浮点值
做有理计算，输出向外舍入。分别优化记录数和涉及的功，最少 34 条，最小
102.988 µJ（按固定比例鞋侧 89.837 µJ）。涉及各弦只计一次共 219.859 µJ，
重放总量 363.489 µJ。仅说明需排查的记录涉及多少功，不界定热误差，
不能定位哪条记录出错，也不能与别处的未匹配功相加。

### Does a change in cap require projection? / 限值变化需要投影吗？

```sh
python -Werror -m benchmarks.shoe_cap_jump benchmarks/data/shoe_partner_reset.json
```

Check the 48 time-adjacent synthetic transitions with unequal saved
radii b and c in Pa. All preceding strokes here end sliding under the
all-input boxes. A common ideal cap requires the two closed cells to
intersect. Fifteen are disjoint. The other 33 only touch at a tie.
Recompute the endpoint with that common cap. Nineteen target radii
are excluded, 14 remain unresolved. A deterministic tie rule cannot
give both distinct reported values from one exact input.

Separately, allow two physical caps and project the sliding end onto
the new disk, keeping direction and using radius min(b,c). Four
target radii remain excluded, 44 links unresolved. Sum the possible
radial storage drop max(0,b²−c²)/(2k) times strip area over all
preceding sliding exits before testing the next shear. This conditional
sum is about [1.2867,4.5349] × 10⁻²² J. It includes inconsistent links.
Neither a realizable history nor conversion to heat is implied. Other
exit types are flagged and excluded from the sum.

合成重放有 48 个时间相接但所存限值 b、c（Pa）不等的接点。按全部输入
闭盒，前弦末均滑动。若共用一个理想限值，15 组盒分离，33 组仅在舍入
中点相切。用交点重算末态后，19 组半径排除，14 组未决。若中点取舍
规则一致，同一个精确输入无法产生两个不同的结果。

另设两个物理限值，将滑动末态按原方向投到新盘，半径取 min(b,c)。
4 组半径仍排除，44 组未决。核对后弦初态前，按上式对所有前弦滑动出口
累加可能的径向储能下降，约 [1.2867,4.5349] × 10⁻²² J，含矛盾接点。
未证明历程可行或储能转为热。其他出口单列，不计入该和。

### Is one relaxation rate consistent with all reentries? / 再入能共用松弛率吗？

```sh
os-physics examples/pair_memory.json
python -Werror -m benchmarks.shoe_memory benchmarks/data/shoe_partner_reset.json | os-physics - --fields status,outer_per_s,witness
python -Werror -m benchmarks.shoe_memory benchmarks/data/shoe_partner_reset.json --recorded | os-physics - --fields status,reset_possible,reset,carried
```

Use pair_memory with independent departures at known shear magnitudes
exit_norm_Pa E, absence durations gap_s t, reentry bounds entry_norm_Pa
[L,U] and contact limits entry_cap_Pa C. Assume stress decays isotropically
at a shared rate r from 0 to maximum_rate_per_s during absence.
Check L ≤ min(C,E exp(−rt)) ≤ U. A positive L gives an upper rate
log(E/L)/t when L ≤ min(C,E). Only U below min(C,E) constrains the
lower rate, and exact zero then excludes every finite rate.

Use 192-bit mpmath intervals on fixed binary64 inputs. outer_per_s
encloses remaining possibilities. A witness includes a rate inside
inner_per_s, where every rate satisfies all readings. A nearly exact
tie may remain unresolved. An excluded finite range still permits a
separate full reset when every interval includes zero. For reset,
carried (r=0) and the witness, use area_m2 A and stiffness_Pa_m k.
Split A E²/(2k) into storage lost during absence, further loss under
radial projection, and retained storage. The first two are energy
differences with unspecified destination. No friction heat is added.
Later exits are fixed inputs, with no mechanical feedback.

The generator uses four synthetic 0.5 ms legs and 14 exit/entry pairs.
It assumes ±1 Pa around a fabricated 500/s response or the stored
reset magnitudes with --recorded. The former admits approximately
499.99631–500.00369/s. The latter excludes 0–10000/s but allows
reset. Total departing storage is about 10.652 nJ. A purely carried
state would lose 0.815 nJ on projection. No field measurements enter.

安装版 pair_memory 把各次离面剪应力模 E、离面时长 t、再入限值 C 和
再入模长区间 [L,U] 作为独立输入，单位 Pa、s。假定离面后各方向以
同一速率 r 衰减，再入做径向投影，按上式求交。速率限制在零到
maximum_rate_per_s。outer_per_s 包含所有剩余可能，inner_per_s
内各值都符合读数，witness 给出一例。固定双精度输入采用 192 位区间
计算，极窄情形可能未决。完全重置单独判断，需要所有区间含零。

按面积 A 和刚度 k 计算离面弹簧储能 A E²/(2k)，分为离面期间下降量、
再入投影下降量和保留量，单位 J。分别列出完全重置、无衰减和可行例。
去向未定，未作滑移热，未反馈到后续离面。合成位移四段各 0.5 ms，
14 对记录。对假设 500/s 的再入示值取 ±1 Pa，得到约
499.99631–500.00369/s。换成原重置模长同容差，排除 0–10000/s，
允许完全重置。离面总储能约 10.652 nJ，若无衰减，投影下降约
0.815 nJ。无实测。

### Can simultaneous assignments be realized under rate ceilings? / 多配对能满足瞬时流率上限吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_transport
python -Werror -m benchmarks.shoe_transport ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

Use the four reports from the shared-capacity study. Keep whole-piece
budgets, material groups, chart tests and affine rate ceilings. For an
upper bound split each common span into equal subslots, allowing all
unresolved chart edges. For a lower bound use only inside edges.
Give each end of a subslot half the duration times its own rate limit.
Interpolate assigned edge rates linearly within the open subslot and
set values at cuts to zero. Thus the sums stay below every affine
ceiling and the integral equals the two endpoint allocations. Pass
witness=[] to transport and inspect that list for exact rational
fraction endpoints and one-sided rates in J per leg fraction.

For one unit supply against two demands each rising as t on [0,1],
integrating each edge and piece allows 1 J. The true relaxed maximum
is the integral of min(1,2t), or 0.75 J. One slot brackets it by
[0.5,1] J and two close the gap. matched_J brackets this relaxed
optimum. unresolved_upper_J bounds the difference before rounding
and unmatched_lower_J lists deficits by input side. With share f,
limit each matched amount M by f M ≤ shoe_J and (1−f) M ≤ platen_J.
The two reported body amounts split common matched work. Omit share
to pool both bodies. No rate lower limit, realized slip history,
allocation of leftover heat or continuity of inherited shear is
required by this relaxation. Keep all flagged records visible.

沿用共享容量的四份报告。保留整片预算、材料分组、位置筛查和仿射流率
上限。上界在每个公共时段等分后积分，保留位置未决边。下界只取位置
合格边，每个小段两端各给半段时长乘端点流率上限的容量。分配后在开
区间线性插值，切点置零，逐时满足上限，积分等于两端分配之和。传入
空列表 witness 可取得有理数端点及单侧流率（每段时间分数的焦耳数）。

单位供给同时对两条随 t 递增的需求，单段积分允许 1 J，实际放松模型
上限为 0.75 J，一段给 [0.5,1] J，两段相合。matched_J 夹住放松最优值，
unresolved_upper_J 是舍入前差距上界，unmatched_lower_J 分列两组缺口。
可合并两体或按固定鞋侧比例 f 同时约束两体预算。未要求流率下限、
实际滑移历史、余热分配或继承连续性，须保留各类异常片。

### Must high matches involve suspect records? / 高匹配量必须涉及异常片吗？

```sh
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_unmatched
python -Werror -m benchmarks.shoe_unmatched ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

Use the same pooled transport problem at two subdivisions. A flag
means an incoming-disk or work check did not return within. Give unit
cost to any matched edge involving at least one flag. Compute the
minimum cost on the outer graph at the interpolated lower match L.
Every relaxed optimum has at least this much flow, so removing excess
cannot raise its cost. For an upper bound subtract the analogous
minimum on complementary edges from the outer match U. Use exact
rational flow, reverse arcs and a final negative-cycle check. Repeat
for each side's flags alone to bound unmatched flagged work by side.
The separate extrema in these intervals need not occur together.

In a synthetic example each side has two 1 J records. The two unflagged
records can match each other or either can match the opposite flag.
The flagged pair is incompatible. An unflagged-only maximum of 1 J
suggests at least 1 J involving flags at the 2 J optimum. Both matches
actually require a flag, giving 2 J. All limits concern relaxed
assignments, retaining the historical discrepancies.

沿用两等分、两体合并的放松问题。初态盘或功检查未报 within 的片打标。
任一侧带标，配对边单位费用取一。在外图按插值下界 L 求最小费用。
任一放松最优流均可减至 L，费用不会增加，故得下界。用外图上限 U
减去补集的对应最小费用给上界。流量按有理数计算，可走反向边改配，
末尾查负环。再按单侧标记分别求未匹配带标功范围。各极值不必同时出现。

合成例两侧各两片，每片 1 J，各带一个标。仅两带标片彼此不能配。
只配无标片可达 1 J，直接相减只得至少 1 J 涉标。要达到 2 J 则必须
两次配对都涉标，所涉功为 2 J。仅对放松问题成立，保留历史差异。

### Can two rounded deposits share one fraction? / 两体舍入后还能共用一个分账比例吗？

```sh
python -Werror -m benchmarks.shoe_share_rounding benchmarks/data/shoe_partner_reset.json
```

Use the order-two four-leg seed. Optionally add --report ../insulated.json
to read both saved states. Hold binary64 strip area A fixed. Let x and y
be shoe and platen deposits in closed midpoint cells [a,b], [c,d].
For ideal one-step multiplication, x+y=z=A W for work density W.
Intersect the total interval with [a+c,b+d]. At fixed z the share is
between max(a/z,1−d/z) and min(b/z,1−c/z). The extremes occur at a+d
and b+c respectively, clipped to the allowed z interval.

For fixed W, 52 of 238 records have no share even individually.
Letting W vary in its own midpoint cell, every record admits some
share. Records 93 and 11 still conflict by about 8.25 × 10⁻¹⁸.
The actual implementation rounds A f and A(1−f) first. With those
two factors all deposits replay exactly. Intersect the work cell
with the two deposit cells divided by their respective factors.
Of 20 work values above the integrated rate ceiling, 8 remain
excluded with just the work cell and 13 with all three cells.
Two of those 13 use the free ceiling for off-disk starts. This
assumes fixed chord inputs and factors. No conclusion about earlier
rounding or physical history follows.

固定二阶条带的双精度面积 A。可加 --report ../insulated.json 读取两态。
鞋、压板沉积量 x、y 各取末次舍入闭盒 [a,b]、[c,d]。若理想乘法只在
最后舍入，两者之和 z 等于面积乘耗散密度 W。将 z 与 [a+c,b+d] 求交，
按上式取分账比例范围，极值分别在 a+d、b+c 截至可行区间处取得。

固定 W 时初态 238 片中 52 片连单独比例也不存在。W 也放宽至末次舍入
后各片都能单独满足，片 93 和 11 的比例仍差约 8.25 × 10⁻¹⁸。按实际
先舍入两个面积因子再乘的次序，全部沉积量都能复算。用两侧沉积盒分别
除以对应因子，与 W 盒求交。超过流率上限积分的 20 片中，只计 W 盒仍
排除 8 片，三盒共同排除 13 片，含 2 片初态盘外沿用自由上限。仅在固定
弦输入和面积因子下成立，未覆盖更早舍入和完整物理历史。

### Can an uncertain work reading constrain time? / 功读数有误差还能约束时刻吗？

```sh
echo '{"kind":"slip_work","initial_Pa":[0,1],"change_Pa":[2,0],"cap_Pa":[1,1],"stiffness_Pa_m":2,"interval":[0,1],"observed_J_m2":[0.25,0.75],"timing":true}' | os-physics - --fields status,observed_work_centroid
python -Werror -m benchmarks.shoe_centroid_meter benchmarks/data/shoe_partner_reset.json
```

Supply a positive ordered observed_J_m2 interval instead of work_J_m2.
Intersect with the stroke work bounds. For overlap and timing=true,
observed_work_centroid encloses the centroid in whole-stroke fractions.
At each cut x, bound the signed integral of t−x against dissipated work.
Divide by the positive total work, taking the weaker bound over both
ends of the intersection, and add x. The single-panel example returns
[0.125,0.875]. Unconditional timing fields retain their original meaning.
Overlap does not establish physical feasibility.

The replay uses the three staged cells above and eight panel lower
and upper rates. Test the full stored direction interval, its exact
centre and the piece midpoint independently before pulse arithmetic.
Off-disk starts stay separate. See the preceding free-ceiling audit
for these starts. Counts concern fixed binary64 input chords.

用正且有序的 observed_J_m2 区间替代单值 work_J_m2，与弦功界求交。
相交且启用 timing 时，observed_work_centroid 用整弦时间分数表示质心界。
每个切点 x 处对 t−x 乘耗散功求积分界，再除以正总功，取交集两端较宽
的界，加回 x。单段示例得到 [0.125,0.875]。原无条件字段含义不变。
相交未证明物理可行。合成重放结合上节三盒与八段流率上下界，分别检查
原方向时刻区间、其精确中心、片中点，未加后续脉冲算术。盘外初态单列，
其自由流率见上节。只针对固定双精度输入弦。

### Can one bounded rate explain a pulse triple? / 一个有界流率能解释脉冲三元组吗？

Generate the four files in a fresh parent directory as above, then run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for name in insulated shifted; do
  opt=
  if [ "$name" = shifted ]; then opt=--midpoint; fi
  python -Werror -m benchmarks.shoe_partner_rebalance benchmarks/data/shoe_partner_reset.json \
    --weighted --segment-pulses --depth 2 2 --plane 1 --plate-plane 1 --bins 2 \
    --strip-order 2 --allocation 1 --passes 4 --insulated $opt --capacity-audit \
    --save "../$name-motion.json" > "../$name.json"
done
python -Werror -m benchmarks.shoe_rate_moments ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

Replay both synthetic final motions, requiring equality of saved work,
pulse history and capacity audit. Keep the original offset checks and
pairing flags. Hold the chord inputs fixed. First check the initial disk
and the three staged work cells against the eight-panel work interval.
Intersect the conditioned centroid with the direction interval and step
offset in local piece time s. Test both exact and final-rounding cells
for the offset and both platen coordinates. In free_offset allow any
continuous offset, keeping the two coordinate cells. Apply the earlier cubic
moment conditions to the intersection.

For probability measure μ proportional to dissipated work, also bound
the density of dμ/D from below and above. Divide panel rates per unit s
by total work and the positive chart denominator D, using extrema of
the work intersection and Bernstein bounds on D. Integrate each affine
envelope against 1,s,s²,s³. Both the candidate moments minus the lower
moments and the upper moments minus the candidate must pass the same
two positive semidefinite tests. For instance a unit atom can have
valid moments yet fail a finite upper rate. Report the first exclusion.
Rank deficiency and surviving rows remain unresolved. Exclusions concern
the joint representation under these assumptions, without estimating
thermal error or proving that a mechanical history exists.

按上述命令在新目录重建四份合成记录。两组末态均须重现功、脉冲历程和
容量审计，保留原时刻与配对告警。固定弦输入，先验初态盘和三盒功对
八段积分界，再在片内时间 s 上求条件质心、方向区间和步内时刻交集。
对时刻和压板两坐标分别用精确值及末次舍入闭盒作三次矩检查。另在
free_offset 中保留坐标闭盒，允许任选连续时刻。

以耗散功归一化为概率测度 μ。对 dμ/D 的密度，用每单位 s 的分段
流率上下界除以总功和正的坐标分母 D，后两者分别用交集端点和 Bernstein
界。把仿射包络对零至三次幂积分。候选矩减下包络矩、上包络矩减候选矩，
都必须通过原来两项半正定检查。例如单点质量可能通过原矩检查却不满足
有限流率。仅报首项排除，秩亏与余项均未决。针对指定联合表示，不估算
温度误差，也不证明力学历程可行。

### Can shear rounding change the moment check? / 剪应力舍入会改变矩判断吗？

```sh
python -Werror -m benchmarks.shoe_rate_moments ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --rounded-shear
```

Give both incoming shear and the trial increment independent closed
binary64 midpoint cells componentwise. Keep the affine radius C,
stiffness k, chart and interval [l,h] fixed. Release the stored direction
interval in this mode. Use nominal initial shear when admissible and
otherwise the point of its box closest to zero. If even that point lies
outside the disk, report outside_initial_cell.

Let e and r bound distances from the reference shear and trial increment
v to their respective boxes, in Pa. For solutions with these same moving
disks, the difference of normal reactions dotted into the difference of
shears is nonnegative. Differentiating the squared distance therefore
bounds the shear discrepancy through h by R = e + hr, even across a
change of slip onset. Apply integration by parts to the work identity
k dW = σ·v dt − d(|σ|²/2), where t is whole-stroke fraction.
For any smooth weight F the error of its work integral is bounded by

```
[ (h−l)(R|v| + r(C(l)+C(h))/2) + R(C(l)+C(h)) ] sup|F| / k
+ R max(C(l),C(h)) variation(F) / k.
```

Apply this to unit weight and local time s, then to sʲ/D, j = 0…3.
With d the smallest cubic denominator control, variation is bounded
by 1/d + max|D′|/d², using three times the largest absolute adjacent
control difference for the derivative. Divide both reference and
perturbed measures by the **perturbed** work. Enlarge the moments
only for comparisons with reference rate envelopes. This is a local
necessity check. Independent incoming boxes do not enforce inheritance
from the preceding stroke.

初始剪应力和试增量各分量取独立的双精度末次舍入闭盒。固定仿射限值 C、
刚度 k、坐标和整弦时间段 [l,h]，不再要求原方向区间。若标称初态盘外，
取盒中最靠近原点的向量作参照。若仍在盘外，报 outside_initial_cell。

设初态与试增量 v 各自相对参照的偏差上限为 e、r，单位 Pa。相同移动盘上，
两法向反力之差与剪应力之差的内积非负，对距离平方求导可得 h 以前剪应力
偏差不超过 R = e + hr，允许滑移起点改变。按上式将功恒等式分部积分，
分别取常数、片内时间 s、sʲ/D（j 为零至三）作权重。分母最小三次控制值
为 d，后三次幂及零次幂的比值总变差都不超过 1/d + max|D′|/d²，导数以
相邻分母控制值最大绝对差的三倍为界。两套测度均除以扰动后的总功，
只在对照参照流率包络时放宽矩。各弦初态独立放宽，未强制上弦末态继承。

### Can a pulse inherit its incoming stress? / 脉冲能继承上一步剪应力吗？

```sh
python -Werror -m benchmarks.shoe_inherited benchmarks/data/shoe_partner_reset.json
python -Werror -m benchmarks.shoe_rate_moments ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --inherit
```

Use the same fixed caps and rounded shears as above. Include active
strokes with zero reported loss. For time-adjacent strokes at one shoe
point, intersect each next initial box with the previous exit after
radial projection onto the next disk. Propagate the intersection using
192-bit mpmath intervals. On a sliding exit the projected radius is the
smaller of the two caps. Use it to contract each component from the
other. At a closing stroke with zero incoming cap, project the trial
increment. At a zero final cap the exit is zero.

Break the chain at a time gap, an undecided branch or a conflict.
Restart locally, retaining earlier conflicts. Indices first and last
span each tested chain prefix, without claiming a minimal conflict.
On the synthetic seed 242 strokes give 34 radius and 20 component
conflicts. Twenty-four of these prefixes span at least three strokes.
These counts depend on forward traversal and fixed caps. The earlier
common uncertain cap model remains separate.

With --inherit, match each positive work piece uniquely by material
point, leg, platen face, shears, caps and stiffness on the order-two
default strips. Use the contracted box in the weighted work bounds.
Report conflicting arrivals separately. Failure of a pulse observation
does not remove later strokes from the mechanics check. An unresolved
piece gives no proof that a complete chain can fit the observations.

固定限值，沿用上节两类剪应力闭盒。计入记录耗散为零的活动弦。鞋侧同一
材料点上时间相邻的弦，将上一末态径向投影到新盘，与下一初态盒相交，
按 192 位区间传播。滑动出口取两限值最小值为投影半径，用一分量约束
另一分量。初始限值为零的闭合弦直接投影试增量，末限值为零则清零。

遇时间间隔、分支未决或冲突则分段，保留冲突后局部重启。first、last
给出受检前缀，未求最短冲突。合成初态 242 弦，半径冲突 34、分量冲突 20，
其中 24 个前缀至少三弦。计数取决于前推次序和固定限值，保留原共用
不确定限值模型结果。--inherit 要求默认二阶测带上按材料点、时间段、
压板面、剪应力、限值和刚度唯一配回正功片，用收紧的初态盒复算加权功界。
单列继承冲突。脉冲观测不合不会删除后续力学检查，未决不证明全链可行。

### Which exclusions involve the same stroke? / 哪些排除项涉及同一条弦？

```sh
python -Werror -m benchmarks.shoe_pulse_ledger ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json
```

Run the preceding fixed, local rounded-shear and inherited tests on one
replay per final motion. Keep fixed as a separate comparison. For each
offset policy, combine the two rounded-shear tests at the same fixed
caps. A local exclusion requires revisiting the stroke itself. A linked
exclusion implicates a prefix through that stroke. Include mechanical
conflicts even without a positive pulse. Keep rank-deficient and other
unresolved results outside the set of detected exclusions.

Use the preceding interval cover algorithm. Charge each stroke the sum
of the two recorded deposits over all its pieces, possibly zero. Report
total_J, the deduplicated union_J of implicated strokes, and minimum_J
over all ways of hitting the intervals. Optimize minimum_strokes
separately. This accounts for work associated with records to revisit,
assuming corrections are made to individual stroke records at fixed
geometry and time partitions. It gives neither a cost to restore
consistency nor an error in heat. Never add the different offset
policies, replays or earlier work flags together.

每组末态重放一次，固定输入对照另列。对每种时刻假设，合并相同固定
限值下两项剪应力闭盒检查。局部冲突指向本弦，继承冲突指向截至该弦
的整个前缀。加入无正功片的力学冲突。秩亏与未决均不计作冲突。
每弦按所属各片两侧所存沉积之和计价，可为零。按前述区间覆盖算法，
给出全量、冲突所涉弦去重并集、覆盖全部冲突的最小涉及功，另求最少
弦数。仅在固定几何与时间分片、逐弦排查记录的假设下计功，不能估算
恢复一致的代价或热量误差。不同假设、不同重放与旧异常金额不相加。

### How much matched work touches a conflicting prefix? / 匹配功中有多少涉及冲突前缀？

```sh
python -Werror -m benchmarks.shoe_prefix_flow ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --tolerance-fm 1000 1
```

Use the same four synthetic files. For each final motion replay the preceding ledger.
Keep the original two-subslot pooled transport model with its eight-panel ceilings,
including the free ceiling for off-disk starts, and depth-six chart tests. Tolerance
is per platen coordinate in femtometres. Change only which edges cost one unit in
the minimum-cost comparison. Mark the original rate flags first, then every piece
in the union of conflicting prefixes under rounded and free_offset respectively.
A marked piece on either side counts once per matched amount. Verify that each
union reproduces its ledger and all three scenarios preserve matched_J.

involved_J bounds work touching marked records among optimal relaxed matches.
flagged_unmatched_J bounds marked work left unmatched on each side. Marking
an earlier stroke of a prefix does not locate the faulty record. The flow uses
the original nominal ceilings throughout. The uncertain shear boxes inform the
marks alone. No single realizable shear, timing or heat history is asserted.

沿用四份合成记录和原两等分、两体合并的放松运输模型。固定八段流率上限
及盘外起点的自由上限，位置判据深度六，容差为压板各坐标的飞米数。只改变
最小费用比较中哪些边计费。先按原流率告警，再分别按末次舍入或任选连续
时刻下全部冲突前缀的并集标记。任一侧带标的匹配量只计一次。核对标记功
与各自并集一致，三组 matched_J 相同。involved_J 为最优放松匹配所涉
带标功范围，flagged_unmatched_J 为各侧未匹配带标功范围。不能据此定位
错误。剪应力盒仅影响标记，未替换原标称流率上限，未证明联合物理历史。

### When does the limiting rate change? / 限流瓶颈何时切换？

```sh
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_rate_cuts test_shoe_transport
```

Call benchmarks.shoe_transport.transport with rate_cuts=True to retain
the requested uniform subdivisions and insert extra time cuts. Within
each span of unchanged compatibility and affine rate limits, consider
the instantaneous bipartite graph without whole-piece budgets. Its
maximum flow is the minimum of affine vertex-cover costs. Compute one
active cut at either end. A common minimizing line stays optimal over
the span. Otherwise query the crossing of the two endpoint lines.
A tie with their value gives a true corner. A lower line splits the
search. Apply separately to inside and possible edges using rational
rates and times.

Restore whole-piece budgets in both original transport graphs. For
one constant unit supply against three demands each rising as t on
[0,1], two equal slots leave a gap. Inserting the switch at 1/3 gives
exactly 5/6 J before display rounding. Reducing the supply budget to
0.5 J makes it binding. Additional constraints and uncertain material
spans can still leave a gap. The number of distinct cuts can be large.

调用 transport 时设 rate_cuts=True，保留原等分，另插入流率切换点。在配对
关系不变且各上限仿射的时段，暂去掉整片预算。瞬时二分图最大流是各顶点
覆盖的仿射费用下包络。两端有共同最优直线则全段最优，否则在两线交点
求解。若此处仍最优则找到切换点，若有更低的直线则分两段继续。分别对
确定边和可能边按有理数计算。原运输上下界图仍使用整片预算。

单位恒供给对三条随 t 上升的需求，在 [0,1] 两等分时仍有间隙。加入
1/3 切点后显示舍入前为 5/6 J，供给整片预算降至 0.5 J 后由预算限流。
其他约束和位置未决仍可留下间隙，切点数量可能很大。

When several cuts tie, a sampled minimizing line can touch the minimum
only at the queried time. Keep every queried value until the partition
is complete and remove only collinear samples. With four independent
pairs and rates min(c,t) and min(c,1−t) for c = 1/4 and 1/2, the three
switches are 1/4, 1/2 and 3/4. Omitting the tie at 1/2 can loosen the
bounds. 多割并列时，选中的直线可能仅在求值时刻最优。保留全部求值点
到分段完成，再仅删共线点。上述四对在 1/4、1/2、3/4 切换，漏掉中间
并列点可能使界偏宽。

### Which time slots can be combined? / 哪些时段可合并计算？

```sh
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_compact test_shoe_transport test_shoe_unmatched test_shoe_prefix_flow
```

When a slot on each side has just one possible partner, its path
between two pieces has capacity equal to the smallest of the three
arc capacities. Sum these capacities over private paths for the same
pair. Any allowed sum can be split back by filling the paths in order.
Keep the original arcs wherever either side competes. Whole-piece
budgets and costs based on piece IDs therefore remain valid. When
requesting a time-resolved witness the lower graph stays uncompressed.
The synthetic mixed graph matches 7/4 J before and after compression.
All eight ways to mark its three pairs give equal minimum costs.

两侧时段都只有一个搭档时，两片之间该路径容量等于三段弧容量的最小值。
同一配对的这类独占路径容量相加，容许总量可依次回填到原路径。任一侧
存在竞争则保留原弧。整片预算及按片编号的费用不变。要求恢复时间明细
时不压缩下界图。混合合成例压缩前后均匹配 7/4 J，三个配对的八种标记
方式各自最小费用相同。

### Is the remaining gap due to position or time? / 剩余间隙来自位置还是时间？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.shoe_disjoint_flow ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --tolerance-fm 1 --depths 6 12 18
python -Werror -m benchmarks.shoe_disjoint_flow ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --tolerance-fm 1 --depths 30 42
```

For each shoe point and leg, verify that the interiors of all piece
supports on the same side are disjoint. Even a narrow overlap requires
the general transport calculation. Shared endpoints carry no work at
finite rates. Each piece then has at most one partner at a time.
Integrate the pointwise minimum of both affine rate ceilings, splitting
exactly at their crossings. For an inner edge capacity keep only certain
chart intervals. For an outer capacity also include unresolved ones.
Use whole-piece budgets in each bipartite flow. Any inner flow can be
realized in the relaxed model by scaling the pointwise minimum on each
edge by its assigned amount divided by its capacity. No slot interpolation
error remains. This argument assumes arbitrary partial matching without
additional constraints on the unmatched work.

In the synthetic four files there are 99 groups. At a 1 fm tolerance
per coordinate, 47 intervals with positive rate capacity remain uncertain
at all five depths. At depth 6 the gap is about 1.003 µJ. Depth 42 gives
[250.88906766316,250.88906766319] µJ and a pre-display gap below
1.46 × 10⁻¹⁷ J. This reflects chart subdivision alone at fixed binary64
inputs, nominal ceilings and pooled deposits. Retain earlier shear,
timing and pairing conflicts. No physical accuracy at this scale follows.

每个鞋侧材料点和时间段内，精确检查同一侧各片时间支持的内部互不相交。
哪怕极窄重叠也须改用通用运输图。有限流率下公共端点不携带功，故每片每时刻
至多一个搭档。对双方仿射流率上限的逐点最小值按交点精确分段积分。内图
只计位置确定相容的时段，外图另计位置未决时段。保留整片预算。每条内图
边按分配量与容量之比缩放该最小值，即可实现其放松流量，消除时段插值误差。
假定可任意部分匹配，不另约束剩余功。

合成四文件共有 99 组。每坐标容差 1 fm，五种深度均有 47 段正容量的位置
未决时段。深度 6 的间隙约 1.003 µJ，深度 42 为上列范围，显示舍入前间隙
小于 1.46 × 10⁻¹⁷ J。仅反映固定双精度输入、标称上限、两侧合计下的坐标
分段误差。保留原剪应力、时刻和配对冲突，不能据此推断物理精度。

### Which matches involve an earlier conflicting stroke? / 哪些匹配涉及先前的冲突弦？

```sh
python -Werror -m benchmarks.shoe_prefix_flow ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --tolerance-fm 1000 1 --direct-depth 42
```

Use the direct integral graph with the preceding three markings. For
each material group let L and U be the inner and outer flow optima.
Every optimal relaxed flow can be reduced to an outer flow of size L.
The minimum marked cost at L bounds marked work from below. Subtract
the corresponding minimum unmarked cost from U for the upper bound.
Disjointness is still required. The direct branch reports involved_J
by marking alongside the single matched_J interval.

At 1 fm the matched work of about 250.889068 µJ includes about
145.716096 µJ touching the original flags and 250.887426 µJ touching
a free-offset conflict prefix. These two tallies overlap. The fact that
a prefix is marked cannot identify the faulty stroke or the heat error.

直接积分图采用前述三组标记。每组内外图最优值为 L、U，任一最优放松流
都能减为流量 L 的外图可行流。以 L 下最小带标费用为下界，用 U 减去 L 下
最小无标费用为上界。仍须同侧内部不相交。direct 中每个容差给一个
matched_J 区间及各标记的 involved_J。1 fm 下匹配约 250.889068 µJ，
涉及原标记约 145.716096 µJ，涉及任选时刻冲突前缀约 250.887426 µJ。
两者有重叠，不能定位错误弦或估计热误差。

### Can the two platen charts share one registration? / 压板坐标能否共用一次配准？

```sh
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_registration_flow test_shoe_disjoint_flow
python -Werror -m benchmarks.shoe_registration_flow ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --offset-fm -1 1 --tolerance-fm 1 --divisions 2 --depth 6
```

Translate all trial platen y coordinates by one offset x in metres.
Retain the original z test and the fixed nominal rates. At tolerance e,
the reference minus trial y difference before translation must lie in
[x−e,x+e]. Over a closed offset box [l,r] the common interval [r−e,l+e]
gives edges valid for every offset. An empty common interval gives a zero
lower bound. The union [l−e,r+e] admits all possible edges. Use the
corresponding inner and outer disjoint graphs and compare with individual
offset samples at the box endpoints. Report bounds on both the minimum
and maximum matched work. Points use exact rational strings for offsets.
independent_J lets each material pair and instant select its own offset.

Two synthetic 1 J records have y differences +d and −d, with d a quarter
of the 10 mm width. At tolerance d/2 and offsets in [−d,d] independent
choices match 2 J. With a single offset, only 1 J can match at best,
and zero offset matches neither. The registration is a readout test,
with no change to mechanical pairing or loads.

将试验组压板 y 坐标整体平移 x 米，保留原 z 判据和标称流率。容差 e 下，
平移前基准减试验的 y 差应位于 [x−e,x+e]。在偏移盒 [l,r] 上，用全部偏移
的允许区间交集 [r−e,l+e] 求内图，用并集 [l−e,r+e] 求外图。交集为空时
下界取零。结合各端点单值计算，分别包住最少和最多匹配功。采样偏移以
有理数字符串表示。independent_J 允许每个配对和时刻各自选择偏移。

两个合成记录各 1 J，y 差为 ±d，d 为 10 mm 宽度的四分之一。容差 d/2，
偏移范围 [−d,d]。各自选可匹配 2 J，共用偏移最多 1 J，零偏移两者均不配。
只核验读数配准，不改变力学配对和载荷。

### Adaptive maximum / 自适应最大匹配功

Use `--splits 12 --depth 36` in place of the uniform division
option for `benchmarks.shoe_registration_flow`. At each split,
bisect the interval with the highest upper bound. Evaluate the
midpoint as a feasible common shift and cap both child bounds by
the parent's bound. Keep every sibling and return exact rational
interval endpoints. This mode computes only the maximum.

For the four synthetic files with ±1 fm y offset and 1 fm tolerance,
the 13 intervals give [306.535324,306.546583] µJ. One sample
at +603/1024 fm supplies the lower bound. Independent shifts
can achieve at least 310.940914 µJ. This gap concerns matched
work under nominal rates. It does not measure heat error.

在原四文件命令中改用 `--splits 12 --depth 36`，每次二分上界最大的
区间，用中点作可行见证，子区间上界再取父上界限制。保留所有兄弟区间
并输出有理端点。此模式只求最大值。合成资料共用 y 平移 ±1 fm，
容差 1 fm，13 个区间给出 [306.535324,306.546583] µJ，
下界见证 +603/1024 fm。独立平移至少可匹配 310.940914 µJ。
差值仅针对标称流率下的匹配功，不能当作热量误差。

### Independent power ceiling with rounded friction limits / 摩擦限值舍入下的独立功率上限

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_power_flow
python -Werror -m benchmarks.shoe_power_flow ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --offset-fm 603/1024 --tolerance-fm 1 --depth 6
```

For a fixed shared trial y shift, compare the old nominal profile and
two independent ceilings. Treat the recorded incoming shear, trial
increment v and both affine friction radius endpoints as exact or
allow each one final binary64 rounding, intersecting radii with the
nonnegative half-line. Keep stiffness k, recorded work-to-energy scale,
time supports and platen charts fixed. For stroke fraction t, shear s
and radius r, set F = s·v − rr′. Sliding gives k dW/dt = F per unit area,
with F′ = |v|² − (r′)² − z(z−r′), where z is v projected on the outward
normal. Sticking gives zero power and omits the final term in F′.
Completing the square bounds F′ above by |v|² − 3(r′)²/4 throughout.
Integrate this ceiling from the incoming box. Clip its affine result
below at zero and above at r max(0, |v|−r′), using outer limits and
exact rational intersections. Use the direct graph on these rates.

With unit stiffness and radius, initial shear (−1,0) and v=(4,0),
the independent ceiling excludes the first quarter of the stroke.
A synthetic partner traversing the platen in y matches only that
quarter at zero registration and 2.5 mm tolerance, hence matches
0 J. A −7.5 mm registration selects the last half and permits 2 J.
For excluded initial disks retain the free-direction bound and flag
the piece. Insufficient capacity is a separate, possibly overlapping
flag. Each interval bounds a relaxed matching optimum. Its lower
endpoint does not guarantee physical feasibility. No inter-stroke
propagation, clock uncertainty or heat-error estimate is included.

固定共用 y 平移，保留标称结果。独立对照分别将传入剪应力、试算增量 v
和摩擦半径 r 两端视作精确值或各允许一次双精度舍入，半径非负。
刚度 k、功到能量的比例、时间支持与压板坐标保持不变。按弦分数 t，
令 F = s·v − rr′，s 为剪应力。滑动时单位面积 k dW/dt = F，
F′ = |v|² − (r′)² − z(z−r′)，z 为 v 沿外法向的投影。粘着时功率为零，
F′ 去掉末项。配方得两态均有 F′ ≤ |v|² − 3(r′)²/4。从传入盒积分，
下限截零，上限取 r max(0, |v|−r′) 的外界，按有理交点分段送入直接积分图。

单位刚度和半径，初始剪应力 (−1,0)，v=(4,0)，独立上限排除前四分之一弦。
合成搭档沿 y 横跨压板，容差 2.5 mm，零平移只允许前四分之一弦，匹配为
0 J。平移 −7.5 mm 后允许后半弦，可匹配 2 J。初始盘外保留自由方向
上界并标记。容量不足另列，标记可重叠。区间只包住放松匹配最优值，
下端不能证明物理可行。尚未传播跨弦历史或时钟不确定性，不能推断热误差。

### Can timing and position agree separately? / 时间与位置能分别吻合吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_clock_flow test_shoe_inherited test_shoe_power_flow
python -Werror -m benchmarks.shoe_clock_flow ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --offset-fm 603/1024 --tolerance-fm 1 --depth 6 --lag 1/1024
```

Use the inherited shear boxes from the four-leg replay, including
stick and release. This comparison fixes the friction radii, as
required by the inherited boxes. It retains one rounding on each
trial and incoming shear component. At a failed link, flag that
stroke's pieces and revert to local shear boxes for their rates.
Keep the full chain history, including resets, in histories. Disk
and capacity flags can overlap chain failures. Compare the separate
rounded-radius experiment above.

A positive lag delays every trial leg by the given fraction of one
leg duration. For lag d, common time is (leg + local fraction +
side × d − min(0,d))/(4 + |d|), with trial side 1 and reference 0.
Transform the full quadratic chart and scale rates by 4 + |d| to
preserve joules. Pieces may match across leg boundaries. The time-only
graph ignores the platen chart. The position-only upper bound drops
simultaneity, rejecting pairs whose rational Bernstein coordinate boxes
are too far apart. It keeps integrated rate and energy limits. All
three graphs require the same shoe point. A fixed lag and translation
test one hypothesis. They do not bound a range of clock drift.

Two synthetic paths each carry 1 J at constant rate over the same leg.
They traverse the 10 mm width in opposite directions. Both single tests
allow 1 J. At zero tolerance the joint test allows only the midpoint,
hence 0 J. At 5 mm it allows half the leg and 0.5 J. This concerns
relaxed work matching only.

沿用四段历程含粘着和释放的继承剪应力盒，固定摩擦半径，试算与传入剪应力
各分量允许一次舍入。继承冲突时标记该弦各片，改用局部剪应力盒计算流率，
保留历程及重启。盘外与容量标记可能和链冲突重叠。半径舍入另见上一节。

正 d 表示试验历程整体延后 d 个等长段。公共时间为
(段号 + 局部分数 + 侧号 × d − min(0,d))/(4 + |d|)，试验侧为 1，
基准侧为 0。变换完整二次坐标多项式，流率乘以 4 + |d| 保持能量，
允许跨段匹配。仅时间图忽略压板坐标。仅位置上界取消同时要求，
用有理 Bernstein 坐标盒排除过远配对，保留片内流率积分和能量上限。
三图始终要求同一鞋侧材料点。一次平移和时延只检验指定假设，未包住时钟漂移。

两条合成轨迹同段匀速反向横跨 10 mm，各携带 1 J，单项均允许 1 J。
零容差下联合判据只允许中点，匹配为 0 J。容差 5 mm 时允许半段，
可匹配 0.5 J。仅适用于放松匹配模型。

### One continuous delay for all shoe points / 所有鞋点共用一个连续时延

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_lag_interval test_shoe_clock_flow
python -Werror -m benchmarks.shoe_lag_interval ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --offset-fm 603/1024 --tolerance-fm 1 --depth 6 --lags -0.0009765625 1/1024 --divisions 2
```

The interval study uses the same fixed friction radii, inherited shear
and conflict flags as the fixed delay study. Split the continuous delay
range in leg durations into closed cells. Each endpoint and midpoint
gives a lower witness for the maximum of the relaxed matching problem.
For an upper bound, project each pair of rate panels onto reference
time over the whole delay cell. Extend the trial rate line to its most
favorable delay at each time and cap the integral by the panel energy
capacity. After clearing positive chart denominators each position
inequality has degree at most four in time and two in delay. Bound it
above by taking the largest delay Bernstein control for each time
coefficient. This allows different favorable delays within a cell.
Keep unresolved time spans in the upper flow. Sum over all shoe
points **before** maximizing across cells.

Synthetic constant rates of 1 J per leg, with trajectories over
successive legs, require +1 and −1 legs respectively for two shoe
points to align at zero tolerance. Splitting [−1,1] at zero reduces
the ceiling from 2 J to the attainable 1 J. For two same-leg paths
with half-width travel and opposite quarter-width offsets the only
delays allowing positive work are ±1/2. The exact maximum is 0.5 J
and eight cells enclose it in [0.5,0.75] J. The gap remains open.
This measures compatibility of work envelopes. It neither determines
actual heat error nor accounts for unknown position rounding or clock drift.

沿用定时延试验的固定摩擦半径、继承剪应力和冲突标记。以等长段为时间
单位，将连续时延范围分成闭区间。在端点与中点求放松匹配最大值的下界
见证。上界对每对流率片投影出所有可能基准时刻，按最有利时延延拓试验侧
流率直线，并限制在该片流率积分容量内。坐标约束消去正分母后对时间至多
四次，对时延至多二次。逐个时间系数取时延 Bernstein 控制值最大项，
允许同区间内各用有利时延，保留时间未决段。先加总所有鞋点再取区间最大。

合成恒流率每段 1 J，两点轨迹各跨邻段、零容差各需 +1 和 −1 段时延。
将 [−1,1] 从零切开，上界从 2 J 降到可达的 1 J。同段半宽行程、
相反四分之一宽偏置时，只有 ±1/2 段时延允许正匹配，精确最大值 0.5 J，
八区间包络 [0.5,0.75] J，仍有未决差。仅检验功包络相容性，实际热误差、
位置舍入与时钟漂移待查。

### Rounded friction limits and reported heat / 摩擦半径舍入与报告热账

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_source_balance test_shoe_inherited test_shoe_lag_interval
python -Werror -m benchmarks.shoe_lag_interval ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --offset-fm 603/1024 --tolerance-fm 1 --depth 6 --lags 0 0 --rounded-caps
```

Add `--rounded-caps` to either delay interval experiment to enclose
one independent binary64 rounding per Coulomb radius endpoint in
both the shear chain and the power envelopes. Trim negative radii.
The projected sliding rim ranges over the minimum of the outgoing
and incoming radii. Equal saved values need not mean equal true
values. When a radius can be zero or positive, record
`uncertain_zero` and restart locally. Histories retain unresolved
links. A surviving interval gives a necessary condition only.
In a synthetic slip along (1, 2⁻²⁶), the radius √(1 + 2⁻⁵²) rounds
to 1 Pa. Fixed 1 Pa excludes the two recorded components even with
their rounding cells. The rounded-radius chain retains the exact pair.

For each final report `balance` compares assigned piece heat with
the recorded shoe and platen pulse sources per leg, then the change
of total stored heat with their sum. Initial excess storage is zero.
It also compares the cumulative storage defect with the saved one.
All differences use exact ratios of saved numbers and round outward.
`marked_union_J` counts assignments touching one or more piece flags
once. It omits uncertain links without a piece flag. In a synthetic
1 J run, 0.5 J can be flagged while storage closes exactly. Opposite
source changes of 2⁻⁵⁴ J in different legs also cancel in the final
balance. These accounting checks cannot identify local temperature
error or validate the physical friction law.

加 `--rounded-caps` 后，跨弦继承与功率上界均对每个摩擦半径端点
独立容许一次 binary64 舍入，裁去负半径。投影后滑动圆周半径取出弦
与入弦半径之较小值的区间。记录值相等仍允许真值不同。零与正值无法
区分时记录 `uncertain_zero`，局部重启，保留未决链。通过仅为必要
条件。沿 (1, 2⁻²⁶) 的合成滑移，半径 √(1 + 2⁻⁵²) 舍入为 1 Pa，
固定 1 Pa 时两分量计入舍入仍被排除，放开半径后保留精确分量。

两份末次报告的 `balance` 分段比较分片分配与鞋侧、压板记录脉冲源，
再对照总储热增量与两侧输入和。初始增量储热为零，另核累计储热差
与原存值。按保存数值的精确有理数作差，向外舍入。`marked_union_J`
对命中至少一个片标记的分配热量去重，未标片的未决链另见历程。
合成 1 J 中即使标记 0.5 J，储热仍可精确闭合。不同段相反的
2⁻⁵⁴ J 入热变化也会在末账相消。不能据此确定局部温差误差或验证摩擦定律。

### Rounding along a moving face / 运动面内的位置舍入

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH=.:tests python -Werror -m unittest test_shoe_chart_error test_shoe_lag_interval test_shoe_clock_flow test_shoe_work_locations
python -Werror -m benchmarks.shoe_lag_interval ../insulated.json ../shifted.json ../insulated-motion.json ../shifted-motion.json --rounded-caps --lags 0 0 --depth 24 --offset-fm 603/1024 --tolerance-fm 1 --rebuild-positions
```

Repeat without `--rebuild-positions` for the original floating chart.
The option keeps the saved binary64 vertices and computed strip
weights. It rebuilds the trajectory in two steps using exact ratios.
First use the ordinary floating shoe point and recompute the three
signed double areas from endpoint and mixed cross products. Then
also compute the shoe point exactly from the same weighted vertices.
Only the latter chart feeds the new matching graph. In
`position_errors`, each side lists signed [lower, upper] bounds
in metres for y and z per piece. `determinant_yz_m` gives first
minus original, `interpolation_yz_m` gives second minus first and
`total_yz_m` directly bounds second minus original. The quartic
numerator of a difference and the product denominator share one
Bernstein basis on the whole piece. Positive denominator controls
make the ratio a convex combination of corresponding coefficient
ratios. Round the extremes outward. This preserves cancellation.

The original face and times are frozen. If any exact area weight
goes negative, even between endpoints, `inside_exact_face` is false.
Treat that result as a conditional extrapolation. Reassigning a
partner requires revisiting contact, slip, power and heat histories.
This experiment holds them fixed. It excludes errors in saved vertices,
strip quadrature and material coordinates, and uses the original
position tolerance. For a synthetic edge starting at 1 m, a point
at 1 + 2⁻⁵³ m rounds to 1 m. In a 10 mm material chart on a 1 m
edge this loses 0.01 × 2⁻⁵³ m. The two static paths with equal
1 J capacity match 0 J at zero tolerance and 1 J at that distance.

省略 `--rebuild-positions` 可复算原浮点轨迹。以保存的二进制顶点和
条带权重为准，先保留鞋点浮点插值，用端点及交叉项的精确叉积重建
三项有向二倍面积，再把鞋点插值也改为同一组输入的精确有理运算。
后者用于匹配。输出 `position_errors` 分两侧逐片列 y、z 的有符号
[下界, 上界]，单位 m。`determinant_yz_m` 为第一步减原值，
`interpolation_yz_m` 为第二步减第一步，`total_yz_m` 直接算第二步
减原值。差值的四次分子与分母积在整片上共用 Bernstein 基。分母控制值
均正，差值即对应系数比的凸组合，取极值向外舍入，保留抵消。

固定原面和时段。若精确面积权重在片内任一点为负，含端点之间的极小值，
`inside_exact_face` 为假，匹配仅供原面条件外推。改配对需重解接触、
滑移、功率与热史，本实验冻结这些量。不包保存顶点、条带求积和材料坐标
的输入误差，不改变原位置判据。合成边长 1 m，起点 1 m，点坐标
1 + 2⁻⁵³ m 舍入到 1 m，映至 10 mm 材料边时少了 0.01 × 2⁻⁵³ m。
两条各 1 J 的静止路径在零容差匹配 0 J，容差等于上述偏差时匹配 1 J。

### Narrow delay bands / 零附近窄时延带

Pass extra interior delays in leg durations to the preceding
`shoe_lag_interval` command with a nonzero range. For example,
replace `--lags 0 0` with the following options.

```sh
--lags -0.0009765625 1/1024 --divisions 2 --rebuild-positions \
--knots -0.0000002384185791015625 -0.0000000000582076609134674072265625 1/17179869184 1/4194304
```

Merge these exact cuts with the uniform grid before evaluating each
closed cell and sampling its ends and midpoint. Every point must
use the same lag. For two parallel half-width paths with zero tolerance
and relative offset 2⁻³⁷ of a width, only a lag of 2⁻³⁶ legs permits
positive overlap. On [−1,1] a sign split alone samples zero matched
work, but its upper bound still includes the exact 1−2⁻³⁶ J for a
constant 1 J per leg. Cutting at the required lag finds this witness.
Nonuniform spacing alone gives no guarantee of locating the maximum.

非零时延区间可按上式加入用段长表示的内部分点，精确合并均分点后逐格
取界，另取两端和中点作证。各点共用一个时延。零容差、平行半宽轨迹、
相对偏移 2⁻³⁷ 倍面宽时，仅时延 2⁻³⁶ 段有正重叠。恒功率每段 1 J，
[−1,1] 按符号分两格的样点均为零，上界仍覆盖精确值 1−2⁻³⁶ J。
加入该分点能取到这一读数。非均匀采样本身不保证找到最大值。
