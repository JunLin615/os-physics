# Quadratic stop face / 二次限位面

```sh
os-physics examples/stop_bounds.json --fields active_area_m2,compression_N,energy_J
```

[Example](../examples/stop_bounds.json) · [Moving fixture](fixture_layer_split.md#initial-cut-integration--初始裁切积分) · [Solid](solid.md)

Use `kind: stop_bounds` or call `os_physics.stop_bounds.solve` for a
single flat triangle with straight sides and known reference area
`area_m2`. Supply signed normal penetration in metres at vertices 0,
1, 2, then edge midpoints 01, 12, 20. For a stationary plane use normal
displacement **toward** the stop minus the initial gap. Pressure is
`stiffness_N_m3` times positive penetration. No force balance, slip,
change of normal or deformed area is computed.

Each scalar result gives lower and upper integration estimates. Area
counts strictly positive penetration. Compression is a positive force
magnitude. Energy integrates half the spring density times squared
positive penetration. For any six-vector v the true tangent quadratic
form lies between vᵀ lower v and vᵀ upper v from `tangent_N_m`.
Entries need not be ordered. With six exact zero penetrations the
entire face is at the kink and there is no unique two-sided tangent.

Increase `depth` (default 4) to bisect each mixed triangle's sides
again. Bernstein coefficients screen fully active or open regions.
On remaining pieces, shift the linear vertex interpolant by bounds on
the quadratic defect and clip. Integrate the quadratic shape products
on these two polygons. The lower cut omits at most the intervening
strip, where penetration is bounded by twice the defect allowance.
The estimates assume the specified P2 field and exclude roundoff,
measurement and interpolation errors.

For the synthetic right triangle use local coordinates x,y in units of
10 mm. Penetration in µm is 0.01 − (x−0.3)² − (y−0.3)². All six nodes
are open but an interior disk is active. Radial integration gives
π mm², 5π mN and π/6 × 10⁻¹⁰ J. At depth 7 the force interval is
15.7073–15.7095 mN (rounded outward).

用 `kind: stop_bounds` 或 `os_physics.stop_bounds.solve` 计算一个
直边平三角形。给出参考面积 `area_m2` 及以米为单位的有符号法向穿透，
按顶点 0、1、2，再边中点 01、12、20 排列。固定平面时用朝向限位的
法向位移减初始间隙。压力等于 `stiffness_N_m3` 乘穿透正部。不求解力
平衡、滑移、法向变化或变形后面积。

标量结果依次为积分下、上界。面积只计严格正穿透，压力合力报正值。
储能对弹簧刚度密度乘穿透正部平方的一半积分。`tangent_N_m` 中对
任意六维向量 v，真实切线二次型位于 vᵀ lower v 与 vᵀ upper v 之间，
矩阵元素不一定逐项有序。六点穿透全零时整个面处于折点，双侧切线
不唯一。

加大 `depth`（默认 4）以继续对混合三角形各边二分。以伯恩斯坦系数
筛出全闭或全开区域，对其余区域按二次偏差界平移顶点线性插值后
裁切，在两个多边形上积分二次形函数乘积。下裁切遗漏区域位于两者间
的窄带内，穿透至多为两倍偏差界。估计针对给定 P2 场，不含舍入、
测量及插值误差。

合成直角三角形局部坐标 x、y 以 10 mm 为单位，穿透为
0.01 − (x−0.3)² − (y−0.3)² µm。六点全开而内部圆盘接触。径向积分
得 π mm²、5π mN 和 π/6 × 10⁻¹⁰ J。深度 7 合力区间向外取整为
15.7073–15.7095 mN。

## Shared gap or six nodal errors? / 共同间隙误差与六点误差

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path('examples/stop_bounds.json').read_text())
for kw in (dict(gap_error_m=7e-9), dict(node_error_m=[7e-9]*6)):
    print(solve(dict(case, **kw))["uncertainty"])
```

The optional `gap_error_m` is one symmetric error limit shared by
the whole face. Each of the six nonnegative `node_error_m` values
allows a separate signed error in the input order. Both may coexist.
These are deterministic limits. The additional `uncertainty` ranges
cover area, compression and energy. The tangent still refers to the
nominal trace.

The pointwise half-width is the common limit plus the sum of absolute
shape values times nodal limits. Vertex shapes change sign on the
midpoint lines. Split there before applying the requested refinement
to the lower and upper quadratic fields. Their integrals are conservative
because different points may require incompatible nodal errors.

At an assumed 7 nm, the common gap case still requires 1.4136–45.3962 mN.
With six separate limits the envelope is 0–69.5000 mN. Adding 7 nm
at each vertex and subtracting it at each midpoint yields a fully
detached witness. These synthetic limits have no calibration basis.

可选 `gap_error_m` 为整面共享的对称误差限。`node_error_m` 按输入
顺序给出六个非负限值，各点可分别取正负误差。两者可同时存在。此为
确定性限值。新增 `uncertainty` 包围面积、合力和储能，切线仍针对
名义穿透场。

逐点半宽等于共同限值加各形函数绝对值乘对应节点限值之和。顶点形
函数在三条中位线上变号。先沿中位线分割，再按给定深度细分上、下
二次场。各点可能要求互不相容的节点误差，故积分界可能保守。

假设限值 7 nm，共同间隙误差时合力仍在 1.4136–45.3962 mN 内。
分别给六点限值则包络为 0–69.5000 mN。各顶点加 7 nm、各边中点
减 7 nm 可使整面脱开。合成限值没有实测校准依据。

## Audit a solved solid / 复算实体限位

```sh
python -c 'import json;from benchmarks.stop_strip import strip;print(json.dumps(dict(strip(0),stop_bounds_depth=1)))' | os-physics - --fields stop_resultants/0/normal_force_N,stop_resultants/0/bounds
```

For a [solid](solid.md#unresolved-contact-strips--未分辨的接触窄带)
set `stop_bounds_depth` to a nonnegative integer. The result adds
`bounds` to each unilateral stop. It uses the original triangles,
the normalized stop direction and the computed vertex and midpoint
displacements. For P1 it inserts linear midpoints. Bilateral springs
are unchanged. Bounds use the solid convention, with negative
`normal_force_N` for compression. Vector intervals list componentwise
lower then upper values in the solid frame. Moments are about the
frame origin. On each unresolved strip bound the moment from the
omitted compression by the extrema of the affine lever arm at the
three vertices, also allowing zero omitted load.

The installed solver can consume a solid case directly. The command
above uses the source tree only to generate a prescribed strip.
Its original sampled force is zero. The bounds recover −4 N and
[0, −0.02, 0.0394667] N m within rounding on this prescribed field.
This diagnostic leaves the solve, sampled quantities and reactions
unchanged. With free displacement unknowns it cannot bound how much
the equilibrium would change under a different contact integration.

在实体输入中给出非负整数 `stop_bounds_depth`。各单边限位的结果
新增 `bounds`。使用原三角形、归一化的限位方向以及计算得到的顶点和
中点位移，一次元用线性中点。双边弹簧不变。沿用实体符号，受压时
`normal_force_N` 为负。向量区间依次给实体坐标系内各分量下、上界，
力矩相对该系原点。未决窄带内，遗漏压力所产生的力矩由仿射力臂在
三顶点的极值包围，同时允许遗漏合力为零。

安装后的求解器可直接读实体输入。上方命令只在生成指定位移窄带
时用源码树。原采样力为零，复算在舍入范围内恢复 −4 N 和
[0, −0.02, 0.0394667] N m。不改变原求解、采样量和反力。有自由
位移未知量时，这项诊断不界定更换接触积分后静平衡位置的变化。

## Bound a change in equilibrium / 静平衡变化界

```sh
os-physics examples/stop_shift.json --fields stop_shift
```

For a fixed solid mesh add `stop_observations` alongside
`stop_bounds_depth`. Each named displacement combines [dof, weight]
pairs with dimensionless weights. Number xyz from zero, vertices first,
then the order of `mid_edges` for P2. Subtract a reference using a
negative weight. The interval in metres concerns the equilibrium with
continuous stop integration for these same displacement unknowns.

On admissible variations let H include elasticity, foundations and
bilateral guides. It must be positive definite without unilateral
stops. At the computed position form the residual with only the
lower cut on each unilateral face. The dual H norm of the neglected
load is at most the missed compression times the largest dual H norm
of the face's normal Bernstein rows. Add these allowances to the
residual norm. Monotonicity of the exact unilateral force then bounds
the H norm of the equilibrium change by that sum (√J). Multiply by
the dual H norm of the projected observation to get `radius_m`.
The two estimates reuse detached and fully closed factorizations. This does not bound
mesh, constitutive, measurement or floating-point errors.

In the [synthetic example](../examples/stop_shift.json) one free
vertex has computed extension 10 µm with radius 1.584 µm rounded
up. The continuous-cut value 9.607667 µm solves
10⁴ u + 5×10⁶ u (1−a)³(1+a)/6 = 0.1 N with a = 9 µm/u.
The independent [quadratic edge test](../tests/test_stop_shift.py)
retains a 7.653 µm radius above its 6 µm check even at audit depth
six. With one subdivision during equilibrium the radius falls to
0.675 µm. Further sample refinement need not improve it monotonically.

固定实体网格，同时给出 `stop_observations` 和 `stop_bounds_depth`。
各位移读数由 [自由度, 无量纲权重] 项相加，负权重可扣除基准。xyz 从
零编号，先顶点，二次元再按 `mid_edges` 顺序。区间单位为米，针对
同一批位移未知量采用连续接触积分后的静平衡。

允许变分上的 H 包含弹性、地基与双边支承，去除单边限位后仍须正定。
在计算位形上用各单边面下裁切组装残差。遗漏载荷的 H 对偶范数至多
为遗漏合力乘面上法向伯恩斯坦行的最大 H 对偶范数。将各面额度加到
残差范数，由精确单边力的单调性可知该和界定静平衡变化的 H 范数
（√J）。乘投影读数的 H 对偶范数得到 `radius_m`。两项估计复用
脱开及全闭刚度分解。未计网格、本构、测量或浮点误差。

合成示例仅一自由顶点，计算伸长 10 µm，半径向上取整 1.584 µm。
连续裁切结果 9.607667 µm 满足上式。独立二次边检验中，复算深度六时
半径仍为 7.653 µm，超过 6 µm 检验值。求平衡时细分一次则降至
0.675 µm。再增加采样不保证单调改善。

### Direction of the equilibrium change / 平衡位移变化方向

For the same command, `secant_m` includes the sign of the residual.
The extension is enclosed by 8.41666–9.98123 µm, entirely below
the sampled 10 µm. The original symmetric interval is retained.

Write F for the fully closed unilateral stiffness. The true equilibrium
correction is −C(r+δ) with lower-cut gradient r and omitted strip term δ.
The secant spring stiffness lies between zero and F in quadratic form,
so C is between A = (H+F)⁻¹ and B = H⁻¹. For projected observation g,
center the interval on the computed reading minus gᵀ(A+B)r/2.
The half-width is

    √(gᵀ D g) √(rᵀ D r) / 2 + ‖g‖_B strip_allowance_sqrtJ,    D = B − A.

Indeed −D ≤ 2C−A−B ≤ D, so on the range of D the normalized
symmetric operator has norm at most one. No inverse of D is needed.
This controls the correction for the specified discretization only.

同一命令的 `secant_m` 利用残差方向，伸长范围为 8.41666–9.98123 µm，
整体低于采样值 10 µm。原对称区间保留。设单边限位全闭刚度为 F，
下裁切梯度为 r，遗漏窄带项为 δ。真实平衡修正为 −C(r+δ)，其中割线
弹簧刚度的二次型介于零和 F 之间，故 C 介于 A = (H+F)⁻¹ 与 B = H⁻¹
之间。对投影读数 g，中心取计算值减 gᵀ(A+B)r/2，半宽见上式。
由 −D ≤ 2C−A−B ≤ D，在 D 的值域上归一化对称算子范数至多为一，
实际计算无需对 D 求逆。此界仅针对给定离散。

## Contact after rebalancing / 重新平衡后的接触

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/stop_shift.json").read_text())
for i in range(4):
    case["stops"][0]["subdivisions"] = i
    out = solve(case)
    r = out["stop_resultants"][0]
    print(i, r["active_area_m2"], r["bounds"]["active_area_m2"],
          out["stop_shift"]["equilibrium"][0])
```

With named observations, `stop_shift/equilibrium` bounds the continuous
equilibrium's area, signed normal force and energy on each unilateral
stop, identified by zero-based input index. Apply the secant estimate to
all six Bernstein coefficients of normal motion and interpolate their
limits with the nonnegative Bernstein basis. Reintegrate the two resulting
quadratic fields by monotonicity. The bounds can be conservative because
not all extremal coefficients need occur together.

At zero subdivisions the sampled active area is zero. At the **same**
computed position the integral is 0.5 mm². After allowing the equilibrium
position to change, the area is unresolved between 0 and 0.48322 mm².
Two subdivisions give 0.17779–0.24263 mm² and normal force −5.450
to −3.382 mN. Three give a wider area interval, 0.15823–0.22242 mm².
An additional solve or mesh refinement can change the estimates.

使用具名读数时，`stop_shift/equilibrium` 给出各单边限位在连续积分
平衡位形的面积、有符号法向力和储能界，stop 为从零起的输入序号。
对法向运动的六个伯恩斯坦系数分别应用割线估计，用非负伯恩斯坦基
插值各自上下界。由单调性重新积分所得两个二次场。各系数极值可能
无法同时达到，区间可能保守。

不细分时，采样活动面积为零，同一计算位形复算为 0.5 mm²，允许
重平衡后面积为 0 至 0.48322 mm²，仍未决。细分两次后面积为
0.17779–0.24263 mm²，法向力 −5.450 至 −3.382 mN。细分三次的
面积区间更宽，为 0.15823–0.22242 mm²。重新求解或加密网格均可能
改变估计。

## Tangent along a displacement segment / 位移线段上的切线

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/stop_bounds.json").read_text())
for n in (2, 8, 32):
    result = solve(dict(case, end_m=[1e-8]*6, depth=3, segments=n))
    print(n, result["secant"]["force_change_dot_motion_J"])
```

Supply a nominal final penetration vector `end_m` in the same order.
The straight interpolation in nodal penetration has a mean tangent
whose product with the nodal change equals the change in the **positive
compression** load vector. Use `stop_bounds.secant` directly or inspect
`secant` in the model result. Its lower and upper matrices again order
quadratic forms. The scalar range in joules is the force change dotted
with the displacement change. It is neither stored energy nor work
integrated along the path. The optional metrology errors apply only to
the initial scalar results.

Divide the interpolation into `segments` equal parts (default eight).
Each spatial Bernstein coefficient is affine in path fraction, so its
two endpoint values bound it throughout each part. Integrate the
enclosing active sets then average. In the example the initial disk
grows to full contact. At depth three the two- and eight-part lower
bounds vanish. With 32 parts the interval is 14.119–94.373 nJ,
containing the radial and polynomial reference of about 56.614 nJ.

按同一顺序提供名义末态穿透 `end_m`。节点穿透直线插值的平均切线
乘节点变化量，得到正压缩载荷向量的变化。可直接调用
`stop_bounds.secant` 或读取模型结果的 `secant`。上下矩阵仍按二次型
排序。焦耳量是力变化与位移变化的点积，不代表储能或路径积分功。
可选测量误差仅用于初态标量结果。

将路径等分为 `segments` 段（默认八段）。空间伯恩斯坦系数沿路径
仿射变化，每段两端值界定整段。对包围活动区积分后取平均。示例中
初始圆盘扩展到全闭。深度三，二段和八段的下界均为零。32 段区间为
14.119–94.373 nJ，包含径向及多项式积分参考约 56.614 nJ。

### Local secant enclosure / 局部割线包围

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/stop_shift.json").read_text())
for n in (1, 2, 4, 8, 16):
    print(n, solve(dict(case, stop_secant_segments=n))["stop_shift"]["local"])
```

With `stop_observations`, request a second estimate by choosing
`stop_secant_segments`. Use the first pass to bound every endpoint
Bernstein coefficient. Now apply the segment construction above from
the sampled position to **all** admissible equilibrium endpoints.
Project each lower and upper matrix onto the allowed variations, sum
and add H. Inverting these two matrices in reverse order bounds the
actual secant compliance. Reuse the same strip allowance. This costs
two more factorizations. Inspect `local` for the new `secant_m` and
equilibrium intervals or an unresolved diagnostic. The symmetric radius
and the first pass remain available.

In the one-vertex example one, two and four segments leave the minimum
active area at zero. Eight give extension 9.09129–9.70119 µm and area
0.00504–0.26121 mm² despite zero sampled contact. The displacement field
used by the underlying solver is unchanged. The conclusion concerns the
continuous spring integral on that mesh only.

设置 `stop_observations` 后可用 `stop_secant_segments` 请求第二次估计。
第一遍给出平衡端点各伯恩斯坦系数范围。再沿采样位形至全部允许平衡
端点的线段，按上文分段处理。将各面上下矩阵投影到允许变分上，求和
加 H，逆序取逆即包围真实割线柔度。沿用遗漏窄带额度，另需两次分解。
`local` 给出新的 `secant_m` 和平衡区间或未决诊断。原对称半径和
第一遍结果保留。

单顶点示例一、二、四段时活动面积下界仍为零。八段时伸长为
9.09129–9.70119 µm，面积为 0.00504–0.26121 mm²，尽管采样接触为零。
原求解器使用的位移场不变，结论只针对该网格上的连续弹簧积分。

### Gap calibration in equilibrium / 间隙校准与平衡

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/stop_shift.json").read_text())
for e in (1e-8, 5e-8):
    result = solve(dict(case, stop_gap_errors_m=[e], stop_secant_segments=8))
    print(e, result["stop_shift"]["local"])
```

With `stop_observations`, pass one symmetric absolute limit in metres
per stop in input order. Each uncertain stop has one offset shared over
its faces. Separate stops may vary independently. Use zero for bilateral
guides and limits no larger than the nominal unilateral gaps. The sampled
solve and its fixed-position audit retain nominal gaps.

For a realized secant J, a gap perturbation d contributes a displacement
w satisfying (H + Tᵀ J T)w = Tᵀ J d. Completing the square gives
‖w‖²_H + ‖Tw−d/2‖²_J = ‖d‖²_J / 4. Use the fully closed stiffness
for the initial upper bound on the right and the upper path matrix in
the second pass. Add the gap limit itself to the penetration uncertainty
as well. This allows feedback on equilibrium without differentiating
the active area.

On the synthetic single-vertex example at eight segments, ±10 nm
gives an equilibrium area lower bound above 0.000610 mm². At ±50 nm
the lower bound vanishes. This does not establish detachment or
identify a sensor tolerance. No measured calibration was used.

设置 `stop_observations` 后可按限位输入顺序给出以米为单位的对称绝对
误差限。每组限位各面共享一个偏移量，组间可独立变化。双边支承填零，
单边误差限不超过名义间隙。采样求解和固定位形复算仍用名义间隙。

给定实际割线 J，间隙扰动 d 的位移贡献 w 满足 (H + Tᵀ J T)w = Tᵀ J d。
配方得 ‖w‖²_H + ‖Tw−d/2‖²_J = ‖d‖²_J / 4。右侧第一遍用全闭刚度
界定，第二遍用路径上矩阵。穿透不确定性另加间隙误差限本身。无需对
活动面积求导即可考虑平衡反馈。

合成单顶点八段示例，±10 nm 时平衡面积下界超过 0.000610 mm²。
±50 nm 时下界为零，不能据此断定脱开或识别传感器容差。未用实测校准。

### Shared offsets across faces / 多面片共同偏移

With nonzero gap limits and `stop_secant_segments`, compare
`stop_shift/shared` with `stop_shift/local`. The extra estimate keeps
the sign of the response to each stop's shared offset until all its
faces are combined. The original energy estimate remains available.

For contact matrix J consider twice the minimum over displacements v
of the potential with elastic term vᵀHv/2, contact term
(Tv−d)ᵀJ(Tv−d)/2 and load term −gᵀv. It is a quadratic form in
(g,d), increasing with J even after minimization. The cross block is
minus the gap-to-displacement map. At the midpoint of the lower and
upper forms, the cross response error is bounded by half the geometric
mean of their differences on (g,0) and (0,d). For penetration subtract
the direct gap contribution **before** taking absolute values. Sum the
resulting bounds across independent stops. Each uncertain stop adds two
solves with existing factorizations.

Replay the gap example with `stop_gap_errors_m=[1e-7]` and eight segments.
The local extension upper bound is 10.035 µm, the shared upper bound
9.960 µm, below the computed 10 µm. Both area lower bounds are still
zero. Neither estimate identifies the true gap.

非零间隙限值与 `stop_secant_segments` 同用时，可比较
`stop_shift/shared` 与 `stop_shift/local`。新增估计先将同组各面片对
共同间隙的有符号响应相加。原能量估计保留。

接触矩阵为 J，位移 v 的势能含弹性项 vᵀHv/2、接触项
(Tv−d)ᵀJ(Tv−d)/2 和载荷项 −gᵀv。对 v 取最小值再乘二，得到随 J
单调递增的 (g,d) 二次型，交叉块是间隙到位移映射的负值。以上下
二次型的中点估算交叉响应，误差至多为两者分别作用于 (g,0) 和
(0,d) 的差值几何平均的一半。计算穿透时先扣除间隙直接影响再取
绝对值。不同组误差界相加。每组非零间隙限值复用已有分解再解两次。

将上例改为 `stop_gap_errors_m=[1e-7]`，八段时局部伸长上界为
10.035 µm，共同偏移上界 9.960 µm，低于计算值 10 µm。两种估计的
面积下界仍为零，均未识别真实间隙。

### Common clearance from displacement readings / 位移读数约束共同间隙

Run `os-physics examples/stop_gap_range.json --fields inside_m,possible_m,solves`.
Each experiment selects a zero-based stop index in a solid input and closed
bands in metres for named stop observations. The chosen gaps share one
unknown value. All other inputs are fixed. Each bisection box uses the
intersection of available energy and secant bounds over the **whole** box.
One disjoint prediction excludes it. Full containment of every prediction
gives `inside_m`. Numerical failure alone or partial overlap at maximum
depth stays unresolved in `possible_m`. Work may grow as 2^depth.
The synthetic 9.59–9.62 µm reading leaves 8.9375–9.03125 µm possible at
depth six with no box fully inside. This is a conditional discrete-model
comparison, without floating-point certification, mesh or calibration errors.

各实验用从零起的编号选择一个止挡，所有选中止挡共用未知间隙，其余输入固定。
对每段间隙取能量与割线预测界的交集。任一读数与预测严格分离才排除该段，
全部预测落在指定闭区间（米）内才纳入 inside_m。单独的数值失败及达到深度上限
仍无法判定的段均保留在 possible_m。计算量可能随深度指数增长。合成读数
9.59–9.62 µm 在六层后仅能把可能间隙缩至 8.9375–9.03125 µm，尚无整段确认。
本例只针对离散模型，未认证舍入、网格或标定误差。

### Uncertain stiffness at equilibrium / 平衡时的刚度误差

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/stop_shift.json").read_text())
case["stops"][0]["clip_P1"] = True
result = solve(dict(case, stop_stiffness_relative_errors=[.1],
                    stop_gap_errors_m=[1e-8], stop_secant_segments=8))
print(result["stop_shift"]["shared"]["readings"]["extension"]["secant_m"])
```

Use one relative half-width in [0,1) per stop, zero for bilateral supports.
Each unilateral stop has a uniform stiffness multiplier over its faces.
First rescale its integrated load at the computed penetration. Bound that
extra residual with the elastic dual norm or the secant compliance range.
Scale the missed strip by the largest multiplier. Then change penetration
including the gap shift, scaling the lower and upper path matrices with
the respective stiffness limits. The equilibrium force and energy also
use the stiffness limits. The computed field remains nominal. For this
synthetic patch ±10% and ±10 nm give 9.5824–9.6329 µm after rebalancing.
No mesh or roundoff allowance is included.

按止挡输入顺序指定 [0,1) 内的相对误差限，双边支承填零。同一单边
止挡各面共用刚度倍率。先在计算穿透量处缩放积分载荷，用弹性对偶范数
或割线柔度范围约束新增残差，遗漏窄带采用最大倍率。再考虑包括间隙变化在内
的穿透量变化，路径矩阵上下界分别采用刚度上下限。平衡力与能量也计入
刚度变化。原计算场保持标称值。合成示例在 ±10% 和 ±10 nm 下重平衡后
伸长范围为 9.5824–9.6329 µm，未计网格及舍入误差。

### Share stiffness and gauge zero across loads / 多载荷共用刚度和测表零偏

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_calibration --depth 8
python -m benchmarks.stop_calibration --depth 8 --mismatch
python -m benchmarks.stop_calibration --emit | os-physics - --fields possible_m,possible_stiffness_N_m3,possible_zero_m
```

Any of three optional inputs switches `stop_gap_range` to joint boxes.
`stiffness_N_m3` sets a common positive range on the selected stops in
place of their fixed values. `zero_m` gives one additive instrument
offset shared by **all** named readings, default zero. `holdouts`
has the same format as experiments with distinct experiment names.
Only training data drive the alternating bisection of gap and stiffness.
Depth counts total cuts on a path. Projections can lose correlations,
so inspect `boxes` before combining parameters.

For a predicted displacement [a,b] and an observation [l,h], intersect
the offset range with [l−b,h−a] for possible overlap and [l−a,h−b]
for guaranteed containment. A box marked inside has some common offset
that works throughout it. An empty outer intersection excludes the box.
A failed solve cannot on its own exclude or confirm a box. Each retained
box has a separate holdout check if requested. Its `predicted_m` uses
the training outer offset. Its status compares **all** held readings
simultaneously, requiring a common inner offset with training to confirm.
Holdout results never change the training projections. A physical support
translation changing boundary conditions must be modeled separately.

The [synthetic protocol](https://github.com/JunLin615/os-physics/issues/67#issuecomment-8222235078)
uses one free vertex, independently integrates pressure in the barycentric
coordinate, and fits 0.08, 0.10 and 0.14 N before checking 0.12 and 0.18 N.
At depth eight, training leaves 8.925–9.075 µm, 8.125–12.25 × 10¹⁰ N/m³
and 15–25 nm possible. None of the 20 retained boxes is fully confirmed.
The nominal holdout excludes seven of them. Adding 100 nm to both held
readings excludes all twenty. This tests consistency on
one mesh, without independent measurements or rounding certification.

以下任一可选输入启用联合分箱。stiffness_N_m3 用共同正区间代替选中止挡的
固定刚度，zero_m 指定所有读数共用的加性仪表零偏，默认零。holdouts 格式与
experiments 相同，实验名不得重复。仅训练数据驱动间隙和刚度的交替二分，
深度为每条路径的总切分次数。各投影丢失关联，联合取值需查看 boxes。

位移预测 [a,b] 与观测 [l,h] 可能相交要求零偏位于 [l−b,h−a]，保证覆盖
预测则需位于 [l−a,h−b]。各表取交，外交集空则排除，内交集非空则存在同一
零偏使全箱通过。单独的数值失败不能排除或确认。每个保留箱另算留出，
predicted_m 只用训练零偏外界，确认时要求所有留出与训练共用同一内界零偏。
留出不改变训练投影。实际支点移动改变边界时须另建模型。

合成单自由顶点用重心坐标独立积分压力。训练载荷 0.08、0.10、0.14 N，
留出 0.12、0.18 N。八层后可能间隙 8.925–9.075 µm，刚度 8.125–12.25
× 10¹⁰ N/m³，零偏 15–25 nm，保留的 20 箱均未整箱确认，标称留出排除其中
7 箱。两次留出都另加 100 nm 后全部 20 箱排除。仅为同一网格的一致性检查，未实测或认证舍入。

### Can force rise while stored energy falls? / 合力增加时储能会下降吗？

```sh
os-physics examples/stop_rates.json --fields rates
```

Set `velocity_m_s` to the six signed **penetration rates** in the same
order as penetration. Include any moving plane in this relative speed.
Optional `velocity_error_m_s` gives six nonnegative absolute error limits.
The `rates` intervals include these plus the requested gap and nodal
penetration errors. Use fixed geometry, normal and stiffness. Power is the
rate of energy stored in the springs, positive on net loading. Friction
and dissipation are absent.

For penetration p and rate v, integrate k v over p > 0 for the right
derivative of compression. On an exactly touching face integrate k max(v,0)
instead. For stored power integrate k max(p,0) v throughout. Split along
the midpoint lines as for penetration errors. Integrate velocity limits
on the guaranteed lower cut with the lower pressure for power. Multiply
remaining possible area or compression by the signed velocity extremes,
including zero. The estimates exclude roundoff.

The synthetic example has p = (x−0.25) µm and v = 10(0.56−x) µm/s for
barycentric coordinate x at vertex 1. On the active triangle, the mean
x is 0.5 but the pressure-weighted mean is 0.625. Thus force grows by
16.875 N/s while stored power is −4.5703125 µW.

velocity_m_s 按穿透量顺序给出六个带符号穿透速率，计入平面运动后的相对
速度。可选 velocity_error_m_s 逐点给出六个非负绝对误差限。rates 区间同时
计入指定间隙和节点穿透误差。几何、法向及刚度固定。功率指弹簧储能变化率，
净加载为正，不计摩擦及耗散。

以 p 表示穿透，v 表示其速率。压缩合力右导数为正穿透区内 k v 的积分，
整面恰好接触时改积 k max(v,0)。储能功率为全域 k max(p,0) v 的积分。
沿三条中位线分割，在保证接触的下裁切区积分速度上下限，求功率时乘压力
下界。剩余可能面积或压力合力乘各自包含零的速度极值。未认证舍入。

合成例以顶点 1 重心坐标 x 定义 p = (x−0.25) µm、v = 10(0.56−x) µm/s。
活动三角形上 x 均值 0.5，压力加权均值却是 0.625，因此合力以
16.875 N/s 增加，储能功率为 −4.5703125 µW。

### A moving support datum / 支座零位移动

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/stop_shift.json").read_text())
case["stop_observations"]["absolute"] = [[3, 1]]
case["stops"][0]["clip_P1"] = True
out = solve(dict(case, stop_support_error_m=[[i, 1e-8] for i in (0, 6, 9)],
                 stop_secant_segments=8))
print(out["stop_shift"]["shared"]["readings"])
```

Each [vertex DOF, signed metres] entry in `stop_support_error_m` adds to
one shared mode of fixed or prescribed coordinates. A single unknown
factor in [−1,1] multiplies the mode. Constrained edge midpoints inherit
the average of their endpoints. Rollers are unsupported. Stops retain
their original reference planes. The sampled solution is nominal.

Extend the mode to free coordinates by detached elastic equilibrium,
including foundations and bilateral guides. Its penetration trace then
acts like a spatially varying **negative** gap increment. Bound the free
correction as for gap errors, keeping this mode independent of other
stop errors. In shared, add the direct displacement to the signed
response before taking absolute values. When this input is used,
bound_sqrtJ bounds only the correction after subtracting the detached
extension. The displacement and area intervals include both terms.

A synthetic ±10 nm shift gives 9.6038–9.6115 µm absolute and
9.6004–9.6150 µm relative travel. The stop opposes the translation.
Changing a gauge zero alone would leave actual compression unchanged.

stop_support_error_m 的每项为顶点自由度编号及带符号米数，累加到一个
共用模式。所有固定或指定分量的该模式同乘一个 [−1,1] 未知系数。受限
边中点沿用端点平均值。暂不支持滚动约束。止挡基准面固定，采样解仍为
名义值。

先按脱开时弹性平衡将模式延拓至自由坐标，计入地基和双边支承。延拓的
穿透迹等效为空间变化的负间隙增量。与其他止挡误差独立估计自由修正，
shared 中先将带符号响应与直接位移相加再取绝对值。此时 bound_sqrtJ
仅约束扣除脱开延拓后的修正，位移和面积区间包含两者。

合成支座 ±10 nm 平移时，绝对位移 9.6038–9.6115 µm，相对伸长
9.6004–9.6150 µm。止挡抵抗平移。单改仪表零偏不会改变实际压缩量。

### Which datum identifies a shifted support? / 哪种基准能识别支座移动？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_datum
python -m benchmarks.stop_datum --shifted
python -m benchmarks.stop_datum --shifted --relative
python -m benchmarks.stop_datum --shifted --relative --neighborhood --depth 3
python -m benchmarks.stop_datum --shifted --relative --emit | os-physics - --fields possible_support_m,holdouts/0/status
```

In stop_gap_range, `support_m` adds one physical support displacement
coordinate to the cyclic subdivision. Give `support_weights` in each job
as unique [fixed vertex DOF, dimensionless signed weight] pairs. Prescribe
the midpoint displacement times each weight and propagate the remaining
half-width with stop_support_error_m. This requires fixed coordinates
without separate prescriptions and excludes rollers. The one amplitude
is common across all experiments. Readout zero still acts after equilibrium.

In the [synthetic study](https://github.com/JunLin615/os-physics/issues/67#issuecomment-8222544581),
translating the supports and the gap by s translates the solution by s.
Strain and penetration stay unchanged. Reducing the instrument zero by s
then preserves **every** absolute reading, including both new loads.
But the relative extension is unchanged mechanically, so its indication
decreases by s. This assumes the same instrument zero in both setups.

The original and shifted (s = 40 nm) centers fit all absolute bands.
With independent pressure integration and 5 nm half-widths, the relative
holdout excludes the shifted center and its whole ±2 nm neighborhood
in support, gap and instrument zero with ±1% stiffness. The unsubdivided
neighborhood remains unresolved on training alone. This distinguishes
these alternatives without establishing uniqueness.

stop_gap_range 用 support_m 增加一维共同支座位移，参与轮换切分。每个工况
提供 support_weights，即不重复的 [固定顶点自由度、无量纲带符号权重]。
将中点位移乘权重作为指定位移，余下半宽经 stop_support_error_m 传播。
所选坐标必须固定且无其他指定位移，不支持滚动约束。仪表零偏在求平衡后
才加入读数。

合成例中支座和间隙都增加 s，平衡解整体平移 s，应变和穿透不变。再将
仪表零偏减小 s，则所有对台架绝对读数均不变，包括两个新载荷。相对伸长
在力学上不变，其示值则减小 s。两种设置假设仪表零偏相同。

原始中心和 s = 40 nm 的平移中心均满足所有绝对读数。以独立压力积分、
5 nm 半宽的相对读数留出，可排除平移中心及其支座、间隙、零偏均 ±2 nm，
刚度 ±1% 的整个邻域。仅训练时未经切分的邻域仍未决。区分这两组不代表
唯一辨识。

### Two open snapshots, nonzero impulse / 两端开离仍有冲量

```sh
os-physics examples/stop_motion.json --fields mean_active_m2,mean_advancing_m2,impulse_N_s,integrated_power_J,stored_change_J
```

Use `kind: stop_motion` for a single flat P2 face. Give increasing
`times_s` and one row of six signed penetrations and penetration
velocities per time, in the stop_bounds order. Positive velocity closes
the gap. Use fixed normal, area and stiffness. Between knots, interpolate
each penetration by the cubic matching both values and velocities.
Use the derivative of that cubic for power and force rate. This is a
prescribed motion. It does not solve dynamics or estimate the error
between the interpolant and the physical path.

Optional `node_error_m` and `velocity_error_m_s` have the same row shapes
as the corresponding data and supply nonnegative absolute error limits.
A constant `gap_error_m` affects penetration only. Each interval uses
`panels` equal time pieces. Convert restricted cubic values and quadratic
velocities to Bernstein coefficients. Propagate the input limits through
the absolute coefficients of the linear maps. Subdivide the spatial
triangle once, then refine ambiguous regions by up to `depth` more levels.
In the worst case the work grows as panels times 4^depth per interval.
Increasing panels or depth can reduce integration uncertainty. Neither
identifies the true motion. Roundoff is excluded.

Active means positive penetration. Advancing also requires positive
velocity at the same place and time. Read the time means, normal impulse
and integrated rates for the whole history or individual intervals.
Compare integrated force rate and power against the independently
evaluated endpoint changes in force and stored energy. The bounds can
be wider because each time piece allows different extreme input errors.

The synthetic motion is p = t(1−t) − 3/16 in µm, with t in seconds.
The 50 mm² patch is open at both ends, active for 0.5 s and advancing
for 0.25 s. Exact mean areas are 25 and 12.5 mm². At 64 panels, impulse
lies in 0.9918–1.0895 N s, containing the analytic 25/24 N s. Replacing
both endpoint velocities by zero gives zero impulse at the same positions.

stop_motion 用于单个平直 P2 面。times_s 严格递增，每个时刻按 stop_bounds
的六点顺序给出一行带符号穿透量及一行穿透速率，正速率表示压入。固定法向、
面积与刚度。每段用同时匹配两端穿透量与速度的三次多项式插值，求功率及
合力变化率时取该多项式导数。此处给定运动，不解动力学，也不估计插值与
真实轨迹的偏差。

可选 node_error_m 和 velocity_error_m_s 与各自输入同形，逐项给出非负
绝对误差限。恒定 gap_error_m 仅影响穿透量。每段时间等分为 panels 份，
在各小段上转为三次穿透、二次速度 Bernstein 系数，按线性映射系数绝对值
传递误差。空间三角形先细分一次，未决区域再细分至多 depth 层。每段最坏
计算量随 panels × 4^depth 增长。增加分段或层数可降低积分误差，无法确认
实际运动。未计舍入。

接触要求穿透为正，继续压入还要求同一时空点速度为正。全程及分段均给出
时间均值、法向冲量和速率积分。可与从端点另求的力和储能变化比对。
各时间片允许不同极端误差，故结果可能偏宽。

合成运动按秒取 t，穿透量为 t(1−t) − 3/16 µm。50 mm² 面两端开离，
接触 0.5 秒，继续压入 0.25 秒，平均面积分别为 25 和 12.5 mm²。
64 等分的冲量区间 0.9918–1.0895 N s 包含解析值 25/24 N s。
保持位置不变，两端速度改为零则冲量为零。

### How much can motion between knots change the answer? / 节点间运动能改变结论吗？

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/stop_motion.json").read_text())
for limit in (0., 6e-6, 12e-6, 24e-6):
    out = solve(dict(case, fourth_derivative_m_s4=[[limit]*6]))
    print(limit, out["impulse_N_s"], out["mean_advancing_m2"])
```

For an interpolation error allowance, give six absolute fourth time
derivative limits **per interval** in m/s⁴. Require C⁴ penetration
histories on each interval and P2 variation in space. The limits
refer to the underlying nodal histories. They need independent support.
A discontinuity inside an interval can invalidate this assumption.
Omission keeps the cubic-only calculation.

For duration h and normalized time t, divide position error by the
derivative limit. Its bound is h⁴ t²(1−t)²/24. For velocity, reflect
to x = min(t,1−t). Differentiate the error of interpolating the truncated
power (x−r)₊³/6. This derivative kernel is negative only for
0 < r < R = max(0,(3x−1)/(2x)), with R = 0 at x = 0. The integral of
its absolute value is x(1−x)(1−2x)/12 + x(1−x)R⁴/6. Maximize the two
terms separately on each panel and multiply by h³. Apply these error
limits in addition to the measured knot error limits.

With 12 µm/s⁴ the synthetic impulse is 0.1966–2.0779 N s. With
24 µm/s⁴ it is 0–3.1212 N s. There is a physical ambiguity within
the assumed trajectory class. Add ±t²(1−t)² µm to the original
parabola. Both quartics have identical knot data. The minus choice
only touches, giving zero impulse. The plus choice gives 2.448828 N s.

若需插值误差额度，按每个时间区间提供六个节点的穿透量四阶时间导数绝对上限，
单位 m/s⁴。假设各段内节点历程四次连续可微，空间仍为 P2。限值须另有依据，
段内不光滑时可能失效。省略后仍仅算三次插值。

段长 h，归一化时间 t。位移误差除以导数上限后不超过 h⁴ t²(1−t)²/24。
速度用对称性取 x = min(t,1−t)，对截断幂 (x−r)₊³/6 的插值误差求导。
该核仅在 0 < r < R = max(0,(3x−1)/(2x)) 为负，x 为零时 R 取零。
其绝对值积分为 x(1−x)(1−2x)/12 + x(1−x)R⁴/6。每个小段分别取两项
最大值后乘 h³，再叠加原节点数据误差。

合成例取 12 µm/s⁴ 时冲量为 0.1966–2.0779 N s，取 24 µm/s⁴ 时为
0–3.1212 N s。原抛物线加减 t²(1−t)² µm 得两条节点位置及速度完全
相同的四次曲线，减号仅擦触，冲量为零，加号冲量为 2.448828 N s。

### Is bounded acceleration enough to force contact? / 加速度受限能保证接触吗？

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/stop_motion.json").read_text())
for a in (2., 2.6, 8/3, 4.):
    print(a, solve(dict(case, acceleration_m_s2=[[a*1e-6]*6]))["impulse_N_s"])
```

As a separate motion assumption, specify six nonnegative absolute
acceleration limits per interval in m/s². Each nodal velocity is
Lipschitz with the stated limit A. This permits acceleration jumps,
but excludes velocity jumps. The solver drops the cubic assumption.
Omit fourth_derivative_m_s4 in this mode.

Between endpoints with upper velocities u and v, the upper velocity
is bounded by min(u+A t, v+A(h−t)), with elapsed time t in [0,h].
Apply the same construction to negative velocity. Integrate these
piecewise lines forward and backward to bound position. Check the
velocity zeros as well as panel endpoints for position extrema.
Incompatible single-interval bands raise an error. A successful
calculation does not prove a feasible joint history when knots have
uncertainty. The area mean of P2 penetration equals the average
at the three edge midpoints. Use this fact before applying convexity
to strengthen lower bounds on compression and stored energy.

In the uniform example, A below 2 µm/s² cannot match the two velocities.
For A between 2 and 8/3 µm/s² (upper endpoint excluded), at t = 1/A
in these numerical units, the penetration at every node is at least
−3/16+1/(2A) µm. Its positive spatial mean guarantees positive impulse.
At 2.6 the 64-panel interval is 0.0317–6.4693 N s. At 8/3 it includes
zero. Indeed, brake to zero speed in 3/8 s, stay at zero penetration
until 5/8 s and depart symmetrically. The original parabola is still
allowed. These acceleration limits are synthetic.

另一种运动假设是逐段给出六个节点的加速度绝对上限 A，单位 m/s²。
节点速度满足利普希茨条件，允许加速度跳变，不含速度跳变。此模式不用
三次插值，不同时填写 fourth_derivative_m_s4。

两端速度上限为 u、v 时，以段内时间 t 计，速度不超过
min(u+A t, v+A(h−t))。对负速度同理。正反向积分折线夹住位置，
求极值时检查小段端点及速度零点。单段条件不相容会报错。节点带误差时，
通过单段检查不能证明全程有共同可行解。P2 穿透量的面积平均值恰为
三边中点值的算术平均，先用这条恒等式再由凸性加强合力与储能下界。

均匀示例以 µm、s 计。A < 2 时两端速度不相容。2 ≤ A < 8/3 时，
t = 1/A 处各节点穿透至少 −3/16+1/(2A) µm，正的空间均值保证冲量为正。
A = 2.6 时 64 等分给出 0.0317–6.4693 N s。A = 8/3 时允许零冲量，
例如前 3/8 秒匀减速至静止，零穿透停留至 5/8 秒，再对称离开。
原抛物线仍满足条件。限值为合成假设。

### Do adjacent intervals require opposite velocities? / 相邻两段要求相反速度吗？

```python
from os_physics.stop_motion import solve
d = 2.**-18
for common in (False, True):
    report = solve(5e-5, 1e12, [0., 1., 2.],
                   [[-d/8]*6, [d/8]*6, [-d/8]*6], [[0.]*6]*3,
                   velocity_error_m_s=[[0.]*6, [d]*6, [0.]*6],
                   acceleration_m_s2=[[d]*6]*2, shared_velocity=common, panels=32)
    print(report["impulse_N_s"], report.get("shared_velocity_m_s"))
```

Enable shared_velocity with acceleration limits to contract the velocity
bands in both directions before integrating. The output lists [low,high]
per node at each knot. With jump limit J = A h and a candidate velocity
u at one end, the largest mean velocity under upper bound w at the
other end is u + J/2 if u ≤ w−J. For w−J < u ≤ w+J it is
w+J/2−(w+J−u)²/(4J). This follows by integrating the two straight
velocity limits up to their intersection. Invert against the required
mean from the displacement bands. Repeat for negative speeds and
intersect with the direct velocity limits. The projection uses rational
input arithmetic, rounding square roots outward. Subsequent integration
still uses floating point. Independent use of uncertain **positions** on
two adjacent intervals can still leave infeasible histories unresolved.

At the stated synthetic inputs the middle velocity must be zero.
Each one-second interval uses the maximum possible signed travel
between rest states. The velocity is triangular. Exact impulse is
5×10⁷ d/12 ≈ 15.895 N s. The separate estimate is 2.4097–37.4303 N s,
the contracted one 15.1339–16.9374 N s. Change only the middle position
to d/4. Each segment separately permits this. Together they require a
positive and a negative middle velocity, so shared_velocity raises an error.

设置加速度限值并启用 shared_velocity 后，先正反向收紧节点速度区间，
再积分。输出按时刻、节点列出上下限。令 J = A h，给定一端速度 u，
另一端速度至多 w。积分两端速度限折线，得最大平均速度。u ≤ w−J 时为
u+J/2；w−J < u ≤ w+J 时为 w+J/2−(w+J−u)²/(4J)。通过位移带要求的
平均速度反解 u 的范围。负速度同理，再与速度直接约束取交。投影用有理数
处理输入，平方根向外取整，后续积分仍为浮点。若位置也有误差，相邻段仍
可能采用不相容的位置，通过检查不能证明存在全程可行轨迹。

本例中间速度必须为零，各一秒段都在两端静止条件下达到最大单向行程，
速度呈三角形。解析冲量为 5×10⁷ d/12 ≈ 15.895 N s。分别估计给出
2.4097–37.4303 N s，收紧后为 15.1339–16.9374 N s。若仅把中间位置
改为 d/4，两段单独均可行，但要求中间速度同时为正和负，共用速度时会报错。

### A common change in gauge zero on re-registration / 更换基准时的仪表零偏变化

```sh
python -m benchmarks.stop_datum --shifted --relative --zero-shift-nm 36
python -m benchmarks.stop_datum --shifted --relative --neighborhood --depth 3 --zero-shift-nm 30
```

Supply `holdout_zero_shift_m` as a signed interval D in stop_gap_range.
One shift applies to **all** held readings. A training zero b becomes
b + d for d in D, with no change to training. Within each box, add D
to the training interval B before comparing to the held readings.
If their common effective zero interval is H, possible shifts lie in
D ∩ (H − B). Repeat with inner intervals for guaranteed containment.
Each `inside_zero_shift_m` value works with some training zero on at
least one entire box. A possible shift alone does not guarantee a fit.
The held `predicted_m` includes the original D before comparison.

Under the [synthetic shift study](https://github.com/JunLin615/os-physics/issues/67#issuecomment-8223017842)
the 40 nm translated center still fails at ±34 nm but fits at ±36 nm.
The analytic boundary is +35 nm, with no allowance for numerical
roundoff in classification. At subdivision depth three, ±20 nm excludes
all four shifted boxes. At ±30 nm one is excluded and three are unresolved.
At ±34, ±36 and ±40 nm all four are unresolved. The original common-zero
result remains unchanged.

在 stop_gap_range 中用带符号区间 holdout_zero_shift_m 指定 D，所有留出
读数共用同一次变化 d。训练零偏 b 在留出时变为 b+d，训练结果不变。
逐箱将 D 加到训练零偏区间 B。若留出共用的有效零偏区间为 H，可能变化
在 D ∩ (H − B) 内。对内界重复计算得到 inside_zero_shift_m，其中每个值
都可配某个训练零偏使至少一个整箱通过。仅有可能值不能保证通过。留出
预测 predicted_m 使用比较前的完整 D。

平移 40 nm 组中心在 ±34 nm 时仍失败，±36 nm 时通过。解析临界为
+35 nm，数值分类未计舍入。深度三时 ±20 nm 排除平移组全部四箱，
±30 nm 排除一箱、三箱未决，±34、±36 和 ±40 nm 均四箱未决。
原共零偏结论保留。

### Where does the impulse act under uncertain velocity? / 速度有误差时冲量作用在哪里？

```sh
os-physics examples/stop_motion_center.json --fields impulse_center_barycentric,vertex_impulse_N_s,impulse_N_s
```

In stop_motion, enable impulse_center for a fixed triangle with one
normal. Integrate pressure times each of the three nonnegative vertex
barycentric coordinates over area and time. These first moments in N s
sum to the impulse. They are distinct from the six P2 nodal reactions.
At unresolved spatial cuts the lower calculation clips each local
integrated moment at zero, the upper clips the pressure coefficients
before integration. Use the existing position bands including velocity
error and any stated interpolation or acceleration limits.

For each interval and the full record, divide each moment by its sum
with the other two, using opposite box extrema for the other moments.
A zero impulse lower bound gives a null center. The three coordinate
ranges need not attain their extremes together. Arithmetic roundoff,
changing geometry and force feedback are excluded.

In the example, vertex 1 has x = 1 m, the other two have x = 0.
With x in metres and t in seconds, two allowed penetrations in µm
are 1 ± 3 x t(1−t). Their time integrals are 1 ± x/2 in µm s.
The x centers are (1/3 ± 1/12)/(1 ± 1/6), or 5/14 and 3/10 m.
Both fit the wider computed range 0.21867–0.45664 m. Uniform endpoint
pressures alone would suggest 1/3 m.

在 stop_motion 中启用 impulse_center，假设三角形及法向固定。
将压力乘三个非负顶点重心坐标，按面积和时间积分，得到三个和为总冲量
的矩，单位 N s，区别于六个 P2 节点反力。空间切割未决时，下界将
各局部积分矩与零取大，上界先把负压力系数置零再积分。沿用位移带，
包括速度误差和指定的插值或加速度限值。

逐段及全程用各矩除以三矩之和，另两项取相反端点。冲量下界为零时
中心留空。各坐标极值未必同时可达，未计浮点舍入、几何变化或反力反馈。
合成例中顶点 1 横坐标 1 m，另两点为零。以米、秒计 x、t，穿透量
1 ± 3 x t(1−t) µm 都满足误差条件，时间积分为 1 ± x/2 µm s。
中心横坐标分别为 5/14、3/10 m，均在计算范围 0.21867–0.45664 m 内。
只看端点均匀压力会得到 1/3 m。

### Can one trajectory fit all positions and speeds? / 一条轨迹能符合所有位置与速度吗？

```sh
os-physics examples/stop_reach.json --fields status,nodes/0
```

Use stop_reach before interpreting a stop_motion acceleration study.
Pass the same times, six nodal penetration and velocity histories, error
radii and acceleration limits. A constant gap offset cancels. Independent
node boxes are assumed. A feasible result gives one set of common knots
at each node. Infeasible means at least one node has a contradiction.
Otherwise the result is unresolved. The example has resting knots and
a 4 µm/s² acceleration bound. In each second the largest travel is
1 µm, obtained with a triangular velocity. Both intervals individually
fit the middle position band 0.5–2.5 µm, yet together they cannot
account for 3 µm of total travel.

For time step h, J = A h, knot velocities u,w and mean velocity m from
the position difference, exact conditions are |w−u| ≤ J and

    |m − (u+w)/2| ≤ J/4 − (w−u)²/(4J).

For J = 0 require m = u = w. Integrate the upper and lower velocity
roofs from the two endpoints. Any intermediate mean follows by a convex
mixture of these profiles. Join at the common knots to construct the
history. These conditions allow acceleration jumps and exclude speed
jumps. They impose no force balance or additional spatial correlation.

The search minimizes the maximum residual of linear relaxations.
Use a sign of ±1 for the jump or mean difference. For mean rows replace
the right side by J(1+r²)/4 − r(w−u)/2, with r from slope. Start at zero
and add tight tangents at candidate velocities. Substitute each variable
as nominal + radius × z, |z| ≤ 1. Divide each residual by the largest
absolute coefficient including the constant. Skip identically zero rows.
For an infeasible node, combine these rows using the returned nonnegative
weights. The constant minus the sum of absolute linear coefficients is
normalized_margin, strictly positive. Fractions encode exact results
for binary64 input values. Numerical optimizer proposals are checked
with rational arithmetic. Failure to certify either result, including at
the rounds limit, leaves the node unresolved.

在解释 stop_motion 加速度算例前，可用 stop_reach 核对同一组时刻、
六个节点的穿透量与速度、误差半宽及加速度限值。常值间隙偏差抵消，
各节点误差箱独立。可行时返回每个节点的共同位置、速度。任一节点矛盾
即不可行，证据不足则未决。合成例各时刻静止，加速度限 4 µm/s²，
每秒走三角速度曲线最多前进 1 µm。两段各自能符合中间位置
0.5–2.5 µm，却不能共同前进 3 µm。

段长 h，J = A h，两端速度 u,w，位置差除段长为 m。速度差绝对值
不得超过 J，平均速度须满足上式。J 为零时要求三速度相同。
两端速度折线上下限积分后按比例混合即可得到任意允许均速，再按共同
节点拼接。允许加速度跳变，不含速度跳变，未加力平衡或额外空间关联。

线性松弛搜索最大残差最小的候选。速度差及均速差分别乘 sign，均速行
右端取 J(1+r²)/4 − r(w−u)/2，其中 r 为 slope，从零开始逐次补切线。
每个未知数代入标称值加误差半宽乘 z，|z| ≤ 1。各行残差除以含常数项
在内的最大绝对系数，略去恒零行。不可行时以输出的非负权重合并这些行，
常数项减去各线性系数绝对值之和即严格正的 normalized_margin。
对双精度输入用有理数核验，分数字符串保存证据。达到 rounds 上限仍无
证据则未决。

### How strongly do joint knots constrain impulse? / 共用位置速度能把冲量收紧多少？

```python
from os_physics.stop_motion import solve
d = 2.**-18
for joint in (False, True):
    out = solve(5.e-5, 1.e12, [0, 1, 2], [[-d/4]*6, [0]*6, [d/4]*6],
                [[0]*6, [-d/8]*6, [0]*6], node_error_m=[[0]*6, [d/4]*6, [0]*6],
                velocity_error_m_s=[[0]*6, [d/8]*6, [0]*6], acceleration_m_s2=[[d]*6]*2,
                panels=32, shared_velocity=True, joint_knots=joint, impulse_center=True)
    print(out["impulse_N_s"], out["impulse_center_barycentric"])
```

Enable project in stop_reach for outer knot ranges. For each uncertain
coordinate and its negative, add a nonnegative combination of the
normalized constraint residuals to that objective. Minimizing this sum
over the unit box gives a lower bound on the objective for every feasible
history. Choose the weights by linear programming, re-evaluate exactly,
then convert the ranges outward to floats. A failed optimization can
leave the original bounds. The rounds limit applies separately to each
objective. Tight ranges alone do not prove feasibility.

Set joint_knots in stop_motion to use these ranges with acceleration
limits. With shared_velocity, intersect the two velocity projections.
Read joint_status before using the integrals. Infeasibility raises an
error, unresolved results are conditional. The force and energy endpoint
checks still use the original position boxes. Spatial and temporal
integration uses floating point and may combine incompatible extrema.

In the synthetic example the middle velocity is nonpositive. Each step
can travel at most d/4 m, so both must attain it and share zero velocity
and zero penetration in the middle. Only the second interval contributes.
By symmetry the impulse is 5×10⁷ d/8 ≈ 23.842 N s. With 32 time panels the
velocity-only estimate is 23.096–64.761 N s, the joint one 23.096–24.867 N s.
Each barycentric coordinate is 1/3, enclosed by 0.3145–0.3528.

在 stop_reach 启用 project 可得共同节点范围。对每个有误差的变量及其负值，
在目标中加入归一化约束残差的非负组合，再在单位箱内求最小值，得到所有可行
轨迹的目标下界。用线性规划选权重、有理数复核、向外取整为浮点。优化失败
时可能只得原范围。rounds 对每个目标分别生效，范围窄本身不能保证可行。

在 stop_motion 加速度模式下启用 joint_knots 会使用这些范围，同时启用
shared_velocity 时取两种速度投影的交集。先看 joint_status，不相容时报错，
未决时积分仅为条件结论。端点力与储能核对仍用原位置箱。时空积分采用
浮点数，可能组合不相容的极值。

合成例中间速度非正，每段最多走 d/4 m，故都须走满，中点速度和穿透都为零。
只有后段贡献冲量，由对称性得 5×10⁷ d/8 ≈ 23.842 N s。32 等分时，
仅共用速度得 23.096–64.761 N s，联合得 23.096–24.867 N s。三个重心
坐标均为 1/3，落在 0.3145–0.3528 内。

### Does the impulse land above the midplane? / 冲量作用点在中面上方吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_line --skew-nm -.25 --shape 2 1 1 --order 8 16 32
python -m benchmarks.stop_line --skew-nm -.25 --shape 2 1 2 --order 8 16 32
python -m benchmarks.stop_line --skew-nm -.25 --emit | os-physics - --fields stop_resultants/0/moment_Nm
```

The synthetic reversing coupon carries 0.5 N distributed as a bilinear
traction rising toward y = z = 10 mm. At x = 20 mm prescribe transverse
guide motion u_y = skew × (z/10 mm − 1/2). Keep the stop fixed in the bench
frame. The detached projection at every end vertex has curvature −48 nm/s²
and peaks at 4.375 s. The largest peak excess determines the symmetric
interval outside which no affine face can contact. Integrate over half
this interval with Gauss nodes and double. At each node solve mechanical
equilibrium with clipped affine pressure, or use sampled springs with
`--depth 0`. Intersect the line of action from the integrated force and
moment with the undeformed end plane. The emit option gives the crest
case alone. Omit the load with `--load-N 0` and set zero skew for the
uniform analytic pulse.

For −0.25 nm skew, 32 temporal points on the half interval give the
following results. Shape counts are x, y, z. The offset is center z
minus 5 mm. The total impulse barely changes between the first two
meshes, yet its offset reverses sign. With 16 points these two offsets
were −50.059 and +7.313 µm. Neither mesh nor time differences bound the
error. The continuum sign remains unresolved.

| Shape / 网格 | Impulse / 冲量 (N s) | Offset / 偏移 (µm) |
|---|---:|---:|
| 2 × 1 × 1 | 0.3255383 | −50.120 |
| 2 × 1 × 2 | 0.3255517 | +7.298 |
| 2 × 2 × 1 | 0.3259430 | −42.976 |
| 2 × 2 × 2 | 0.3259495 | +5.279 |
| 3 × 2 × 2 | 0.3265373 | +38.998 |
| 4 × 3 × 3 | 0.3276279 | +113.377 |

合成热反转试件受 0.5 N 双线性面载荷，向 y = z = 10 mm 处增大。在
x = 20 mm 端施加导向位移 u_y = skew × (z/10 mm − 1/2)，限位固定在台架上。
脱开时各端面顶点法向位移曲率均为 −48 nm/s²，峰值时刻为 4.375 s。
按顶点最大超出量确定对称时间窗，窗外仿射面无接触。半窗高斯积分后加倍，
各点重算力学平衡，默认按仿射压力裁切面域，可用 --depth 0 改成采样弹簧。
由积分力和矩求作用线与未变形端面的交点。--emit 只导出峰值工况。
零偏差配 --load-N 0 可复算均匀解析脉冲。

表中偏差 −0.25 nm，半窗取 32 点，网格按 x、y、z 排列，偏移为中心 z
减 5 mm。前两组冲量相近而偏移反号。16 点时两组分别为 −50.059、
+7.313 µm。网格和时间差异均非误差界，连续体方向仍未决。

### Can time integration explain a change of sign? / 时间积分能解释反号吗？

```sh
os-physics examples/stop_chord.json --fields impulse_N_s,impulse_center_m
```

Use stop_chord for rebalanced contact on a fixed P1 mesh. Give reference
vertices, triangles, a common linear spring density k, and signed nodal
penetrations d at each time, positive in compression. Pressure p = k d₊
uses continuous face clipping. All triangles share a fixed normal. Use
a linear elastic bulk with constant positive definite free stiffness K.
Write d = B u + b for fixed trace B. On each interval loads and b must
interpolate with the same fraction s = x + β x(x−1), where x runs linearly
from zero to one. Supply one time_curvature β in [−1,1] per interval,
default zero. This allows a quadratic load path on either side of a turn.
Split at the turn. No inertia, sliding friction or changing stiffness.

Supply an upper bound R on rᵀ K⁻¹ r in joules per saved state as
residual_compliance_J, with free residual r = K u + Bᵀ p − f using
area integration for the transpose. Zero assumes exact equilibrium.
The caller must justify R and the load path. The result is conditional
on these assumptions and excludes arithmetic and mesh errors.

Interpolate the two endpoint displacements and **pressures** with s.
The interpolated pressure and slack z = p/k − d are nonnegative.
Their integrated product is k s(1−s) C, where C is the face integral of
d₀₊(−d₁)₊ + d₁₊(−d₀)₊. Clip both triangles of positivity in barycentric
coordinates to evaluate this product. Subtract the true equilibrium and
denote differences by Δ. Complementarity gives

    ‖Δp‖²/k + Δuᵀ K Δu − Δuᵀ r = ∫ Δp Δz ≤ k s(1−s) C.

Complete the square to bound the pressure term by the right side plus
rᵀ K⁻¹ r / 4. Average in time using mean s = 1/2 − β/6, mean s(1−s)
= 1/6 − β²/30 and convexity for the residual term. Cauchy–Schwarz in
space and time bounds errors in impulse and first moments about the
area centroid. A zero lower impulse leaves the center undefined.

The synthetic platen has prescribed d = (t²−1/4) µm for t in seconds.
Splitting
at 0.5 s gives 1/6 N s with zero temporal radius. Using only endpoints
and β = 1 gives a chord estimate 1/4 N s with a range including 1/6.

stop_chord 适用于固定 P1 网格上的重平衡接触。给定参考顶点、三角面、
共同线性弹簧密度 k 和各时刻的节点穿透量 d，正值受压。各面法向相同，
压力 p = k d₊ 按连续面裁切。要求线弹性体自由刚度 K 恒定正定。
令 d = B u + b，迹算子 B 固定。每段外载与 b 按同一比例
s = x + β x(x−1) 插值，x 从零线性增至一。time_curvature 逐段提供
[−1,1] 内的 β，默认零。二次载荷在转折点分段。不含惯性、滑动摩擦
和刚度变化。

对每个保存状态，以焦耳提供 residual_compliance_J，即 rᵀ K⁻¹ r 上界，
自由残差 r = K u + Bᵀ p − f，转置含面积积分。零表示假设精确平衡。
使用者需另证上界和载荷路径。结果不计舍入和空间网格误差。

按 s 插值两端位移和压力，所得压力与余隙 z = p/k − d 均非负。
二者乘积面积积分为 k s(1−s) C，其中 C 为 d₀₊(−d₁)₊ + d₁₊(−d₀)₊
在两次裁切面域的积分。减去真实平衡解，以 Δ 表示差，互补性给出上式。
配方后压力误差项不超过右侧加 rᵀ K⁻¹ r / 4。由 s 和 s(1−s) 均值、
残差项凸性及柯西不等式，求冲量及相对面积中心的一阶矩误差。
冲量下界为零则中心未定。合成例穿透量 (t²−1/4) µm，按秒计时，在
0.5 s 切段得 1/6 N s，时间半径为零。仅用两端并取 β = 1 时弦线估计
为 1/4 N s，范围仍包含 1/6。

### Opposite offsets after time error / 计入时间误差后仍反号

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_line_time --shape 2 1 1 --panels 128
python -m benchmarks.stop_line_time --shape 2 1 2 --panels 128
python -m benchmarks.stop_line_time --shape 2 1 2 --emit | os-physics - --fields impulse_center_m
```

Repeat the −0.25 nm skew comparison above. From the 4.375 s crest take
0.5 s and check all detached vertex penetrations at its end. Outside the
symmetric window they only decrease. The emitted case covers the positive
half alone. The study doubles the impulse by symmetry. Time offset squared
sets the thermal load, giving β = 1/(2i+1) on equal panel i starting at
zero. Use the maximum absolute free residual squared times the sum of
absolute entries of the inverse free stiffness for R. This small-mesh
diagnostic uses a dense inverse. It excludes numerical roundoff.

| Half panels / 半窗等分 | 2 × 1 × 1 offset (µm) | 2 × 1 × 2 offset (µm) |
|---|---:|---:|
| 16 | [−74.505, −25.753] | [−16.941, +31.905] |
| 32 | [−57.141, −43.194] | [+0.618, +13.954] |
| 64 | [−52.510, −47.770] | [+4.996, +9.601] |
| 128 | [−50.926, −49.324] | [+6.517, +8.078] |

The conditional time ranges separate the two signs. The continuum
direction is still unknown. At zero traction and zero skew, two panels
place a knot at the analytic release. A floating penetration as small
as −5.83×10⁻²² m there produced a full impulse radius 6.27×10⁻⁸ N s,
despite the chord estimate differing by less than 2×10⁻¹⁴ N s from the
analytic value. Keep this numerical sensitivity when comparing widths.

对上述 −0.25 nm 偏差，从 4.375 s 峰值起取半秒，检查末端脱开解的
顶点穿透量，对称窗外继续减小。导出例只有后半窗，研究脚本按对称性
将冲量加倍。热载荷随时间偏移平方变化，等分段从零编号，第 i 段取
β = 1/(2i+1)。用自由残差最大绝对值的平方乘自由刚度逆矩阵各元素
绝对值之和作为 R。稠密求逆仅用于小网格，未计舍入。表中偏移为中心
z 减 5 mm，时间误差范围分居零点两侧，连续体方向仍未决。
零牵引、零偏差时两等分恰落在解析开离时刻，浮点穿透量仅约
−5.83×10⁻²² m 就给出全程冲量半径 6.27×10⁻⁸ N s，此时弦线值与
解析值之差不足 2×10⁻¹⁴ N s。比较宽度时应保留此数值敏感性。

### How much guide error can change the sign? / 多大导向误差可能改变方向？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_line_time --shape 2 1 2 --panels 64 --skew-error-nm .005
python -m benchmarks.stop_line_time --shape 2 1 2 --panels 64 --skew-error-nm .02 --emit | os-physics - --fields impulse_center_m
python -m benchmarks.stop_line_time --shape 2 1 2 --panels 64 --skew-nm -.27
python -m benchmarks.stop_line_time --shape 2 1 2 --panels 64 --skew-nm -.23
```

In stop_chord give detached_change_m, a signed nodal change E of
penetration **with the stop removed**, and change_range, the two ends
of the dimensionless interval for a common multiplier a. The perturbation
a E is constant over the record. Keep bulk stiffness, constrained degrees,
trace operator, geometry and stop stiffness fixed. Changes in loads or
prescribed displacements enter through the detached solution. The example
uses zero traction and zero temperature rise in a separate linear solve
for the added guide skew. This includes induced axial motion as well as
the prescribed transverse change.

Subtract the detached displacement change from the perturbed solution
before comparing free displacements. The extra penetration a E then
appears only in the slack equation. For pressure change from nominal
chord to perturbed equilibrium, complete the square in the previous
inequality. The pressure error ball shifts by a k E/2, with its squared
radius increasing by the squared area norm of this shift. Integrate the
shift against each observation and combine radii per interval. The upper
bound is convex in a and the lower concave, so their outer extrema occur
at endpoints. impulse_error_N_s includes the shift from the nominal chord.

On the synthetic two-layer mesh at 64 panels, ±0.005 nm about −0.25 nm
gives a positive offset [0.117,14.499] µm. ±0.010 nm leaves the sign
unresolved. For ±0.020 nm the two separate rebalanced histories at −0.27
and −0.23 nm already give opposite offsets [−6.800,−2.157] and
[16.772,21.368] µm. This compares hypothetical inputs on one mesh.

在 stop_chord 中输入移除限位时的节点穿透量有符号变化 E
(detached_change_m)，以及共用无量纲系数 a 的区间 change_range。
全程扰动 a E 恒定。保持体刚度、约束自由度、迹算子、几何和弹簧刚度
不变。载荷或指定位移变化通过脱开解计入。示例另用零牵引零温升求导向
偏差引起的增量，除指定横移外还包含诱发的轴向运动。

先从受扰解中扣除脱开位移变化再比较自由位移，余隙方程额外出现 a E。
对从标称弦线到受扰平衡的压力变化配方，误差球中心平移 a k E/2，
半径平方增加该平移的面积范数平方。对各观测积分平移项，逐段合并半径。
上界对 a 为凸、下界为凹，只需取两端的外极值。impulse_error_N_s
包括相对标称弦线的平移。

合成两层网格、64 等分、标称 −0.25 nm，±0.005 nm 时偏移
[0.117,14.499] µm 仍为正，±0.010 nm 未决。±0.020 nm 时单独重算
−0.27 和 −0.23 nm 已得相反偏移 [−6.800,−2.157] 和
[16.772,21.368] µm。仅比较同一网格下的假设输入。

### An independent global displacement basis / 独立的全域位移基

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_ritz --degree 1 2 3 4 5 6 7 8
python -m benchmarks.stop_ritz --degree 4 6 8 --face-order 48 --time-order 96
python -m benchmarks.stop_ritz --degree 1 3 --load-N 0 --skew-nm 0
```

Use one tensor polynomial space of degree p in each coordinate of the
same synthetic coupon. Endpoint functions and Legendre differences
Pᵢ − Pᵢ₋₂ span each line. Enforce uₓ = 0 at x = 0, u_z = 0 at z = 0
and the prescribed transverse guide at x = L. For zero Poisson ratio
the stiffness form integrates E times the strain inner product. Assemble
it from one-dimensional value and derivative products. Add the exact
uniform thermal extension separately. Condense to the axial end trace.
Evaluate clipped pressure at product Gauss points and iterate from
zero pressure. The report lists y then z offsets from 5 mm.

For a displacement variation v the end integral of vₓ² is bounded by
L times the volume integral of (∂ₓvₓ)². The latter integral times E is
at most the elastic quadratic form. Face order above p integrates the
trace norm exactly. Only axial motion varies along the normal at the
end. By virtual work and Cauchy–Schwarz the pressure iteration contracts
in the weighted norm by at most ρ = (3/5)² k L/E = 18/35. The last step
norm times ρ/(1−ρ) bounds remaining pressure error at fixed quadrature.
The reported iteration errors exclude arithmetic, quadrature and
displacement approximation.

With −0.25 nm skew and 0.5 N traction, 16 face points per axis and
32 half-window times give z offsets +23.53, +193.35 and +285.90 µm at
p = 1,2,3. With 48 and 96 points the p = 4,6,8 results are +298.464,
+300.664 and +300.792 µm. At p = 8, 32 and 64 points give +300.792 µm
as well. These positive results differ substantially from the two P1
meshes above. Order differences alone do not bound the continuum error.

在同一合成试件上各方向采用 p 次全域张量多项式，一维基含端点函数
和勒让德差 Pᵢ − Pᵢ₋₂。x = 0 限制轴向位移，z = 0 限制竖向位移，
x = L 指定横向导向。泊松比为零，刚度双线性型为 E 乘应变内积积分。
按一维值及导数乘积组装，单独加入均匀热胀解析量，凝聚到端面轴向迹。
张量高斯点计算正部压力，从零迭代。输出偏移依次为 y、z 相对 5 mm。

位移变化 v 的端面 vₓ² 积分不大于 L 倍体内 (∂ₓvₓ)² 积分，后者乘 E
不超过弹性二次型。面阶数大于 p 时迹范数积分精确。端面法向运动增量
只来自轴向，虚功与柯西不等式给加权压力迭代收缩率上界 ρ = 18/35。
末次变化范数乘 ρ/(1−ρ) 界定固定积分点下的迭代余项，不计舍入、积分和
位移近似误差。偏斜 −0.25 nm、面载荷 0.5 N 时，每方向 48 个面点、
半窗 96 个时点，p = 4、6、8 的 z 偏移为 +298.464、+300.664、
+300.792 µm，均与上述两套 P1 网格明显不同，阶次差不能界定连续体误差。

[Equilibrated-stress comparison with the continuum, including both tails ·
用平衡应力核对连续体及窗外贡献](stop_stress.md)

### Between observations / 观测之间

```python
from os_physics.stop_motion import solve
for n in (1, 2):
    out = solve(1., 1., [0, 1], [[0]*6]*2, [[0]*6]*2,
                acceleration_m_s2=[[1]*6], joint_knots=True,
                panels=32, subdivisions=n)
    print(out["impulse_N_s"])
```

Set subdivisions in stop_reach to divide **each** record step into
equal intervals. Additional positions and velocities are unknown.
At delay s from the left record, use center p + sv, v and error radii
δp + sδv + As²/2, δv + As. These redundant boxes contain every admissible
trajectory. Use the original acceleration limit A for each child. Joint
feasibility is unchanged because the child trajectories join with common
positions and velocities. The LP search may still stop unresolved.
Witnesses, project ranges and certificate indices now use the expanded
grid. expanded_times_s contains the exact rational times as strings.

In stop_motion use joint_knots and a subdivision count dividing panels.
Intersect original and expanded motion bands on each integration panel.
Check expanded_status separately. Either exact witness establishes
feasibility, even when the other search fails to locate one. Extra knots
cost optimizations, and incomplete projections need not improve monotonically.
The force integrals still combine independent extrema.

For the normalized synthetic example above, zero velocity and position at
both ends allow a hidden pulse. Acceleration +1, −1, +1 m/s² for the
three durations 1/4, 1/2, 1/4 s gives 1/16 m midpoint excursion and
1/32 N s impulse with identical motion at all nodes. Bisection projects
the midpoint to [−1/16,1/16] m. At the same 32 panels the impulse upper
estimate drops from 0.062775 to 0.054127 N s (rounded up). Zero remains
possible. The example is a numerical control, without a hardware scale.

stop_reach 的 subdivisions 对每个原始时段等分，新增位置和速度作为未知量。
从左端经过 s，中心取 p + sv 和 v，半径取 δp + sδv + As²/2 和 δv + As，
覆盖所有许可运动。各子段沿用原加速度上限 A。子段位置速度连续衔接，
因此真实可行性不变，线性规划搜索仍可能未决。见证、投影与排除证据
索引对应加密网格，expanded_times_s 给出精确有理时刻字符串。

stop_motion 启用 joint_knots，等分数须整除 panels。逐积分格取原运动
范围与加密范围交集。另查 expanded_status，两次搜索任一给出精确见证
即可确认可行。新增点增加优化成本，有限轮投影不保证单调改善。
力积分仍可组合不同时刻互不相容的极值。

上述归一化数值例两端静止、位置为零，期间仍可出现脉冲。各节点同动，
加速度 +1、−1、+1 m/s² 分别持续 1/4、1/2、1/4 秒，得中点位移 1/16 m、
冲量 1/32 N s。二等分得中点范围 [−1/16,1/16] m。同为 32 积分格时冲量
上估计由 0.062775 降至 0.054127 N s（向上取整），零仍可能。此例不代表
实际设备尺度。

### Position limits from both ends / 用两端数据约束位移

In the preceding example add parabolic_bounds=True. At 32 panels,
subdivisions=1 or 2, the upper estimate is 0.045655 N s (rounded up).
The six nodes can move independently. The uniform pulse is still
allowed, and the gap to its impulse is not a numerical error estimate.

To bound one node from above, let x be the fraction of a step h and
J = Ah². Launch from the left with upper position and velocity, second
derivative +J in x. Launch backwards from the right with upper position
and **lower** velocity, also with +J. Both parabolas bound position.
Choose 0 ≤ r < s ≤ 1. From r to s connect the left and right heights
by the chord plus J(x−r)(s−x)/2. The true position minus this arc is
convex and nonpositive at both ends. Outside the arc use the respective
launch bounds. Maximize the three pieces on each panel and intersect
with the velocity-based enclosure. Apply the same rule to negated motion.

For exact endpoint values p₀, p₁, u = hv₀ and v = hv₁, an acceleration
history +J, −J, +J requires duration d = (1 − (v−u)/J)/2 for its
middle portion and midpoint 1/2 + (p₁−p₀−(u+v)/2)/(2Jd). This follows
by integrating velocity and displacement. When feasible and nondegenerate
these switches make the upper path attainable. With uncertain endpoint
extremes use clipped or fallback switches. The convexity argument still
holds even when the pieces do not meet with continuous velocity.
Only bound position this way. The derivative of a position bound need
not bound velocity.

在前例加入 parabolic_bounds=True，32 格、subdivisions=1 或 2 得冲量
上估计 0.045655 N s（向上取整）。六节点可独立运动，仍允许均匀脉冲，
与其冲量之差不能用作数值误差估计。

设步长 h，归一化时间 x，J = Ah²。从左端位置与速度上界按二阶导数 +J
出发，从右端位置上界与速度**下界**按 +J 倒推，均得位置上界。任选
0 ≤ r < s ≤ 1，用两侧抛物线在 r 与 s 处的高度作弦，加 J(x−r)(s−x)/2。
真实位置减此弧为凸函数，两端非正，故弧内也非正。弧外各用相应端的
抛物线。逐积分格取三段最大值，与速度积分范围相交，负运动同理。
对精确端值，积分 +J、−J、+J 得上式中的中段时长和中点，可行且非退化
时上界可达。端值不确定时可截断切换时间或换用其他内段，纵使拼接
速度不连续仍满足凸性证明。仅用于位置，不能直接求导当作速度界。

### Can support coverage mimic mesh error? / 支承覆盖会与网格误差混淆吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 1 2; do python -m benchmarks.stop_line_time --shape 2 1 "$n" --guide 5e14; done
python -m benchmarks.stop_line_time --shape 4 2 4 --guide 5e14
for b in lower upper; do python -m benchmarks.stop_line_time --shape 2 1 2 --guide 5e14 --band "$b"; done
```

Use --guide in N/m³ to replace the prescribed right y displacement by a
[single-axis spring](solid.md#a-one-axis-spring-with-a-backing-offset--有基准偏移的单轴弹簧)
to the same skewed datum. Retain the whole stop. For even z layers
--band lower or upper applies the backing only below or above z = 5 mm.
Use the same patch in the detached clearance and optional skew sensitivity
solves. Include the spring tangent in the inverse stiffness estimate.
With no load or skew, the affine full-guide solution recovers the
[uniform pressure formula](stop_stress.md#finite-guide-stiffness--有限导向刚度).

| P1 mesh / 网格 | Guide / 支承 | z offset at 32 panels (µm) / 32 格偏移 |
|---|---|---:|
| 2 × 1 × 1 | full / 全 | [−48.86, −34.89] |
| 2 × 1 × 2 | full / 全 | [+6.57, +19.96] |
| 4 × 2 × 4 | full / 全 | [+123.47, +144.50] |
| 2 × 1 × 2 | lower / 下 | [−119.95, −104.83] |
| 2 × 1 × 2 | upper / 上 | [+287.28, +303.98] |

Both mesh refinement and a physical change of guide coverage can
reverse the synthetic prediction. These conditional P1 time bounds do
not include spatial error. The first full-guide result misses the positive
continuum enclosure. No such continuum enclosure was established here
for a half patch. The earlier prescribed-guide reversal remains recorded.

--guide 以 N/m³ 给出连接原偏斜基准的 y 向弹簧刚度，替代右端 y 指定位移。
限位面保持完整。z 层数为偶数时可用 --band lower 或 upper 仅在 z = 5 mm
以下或以上设置导向。脱离余隙与可选偏斜灵敏度求解沿用同一支承片，
逆刚度估计计入支承切线。无载、无偏斜时全片仿射解恢复均匀压力公式。
合成例中网格加密、实际支承片变更均可导致计算方向反转。表中固定网格
时间误差范围不含空间误差，第一行与正的连续体范围不交。半片尚无相应
连续体范围。原指定位移工况的反号记录保留。

### An independent end-guide discretization / 独立端部导向离散

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for b in full upper lower; do
    python -m benchmarks.guide_band --band "$b"
    python -m benchmarks.guide_band --band "$b" --degree 6 --face-order 24 --time-order 48
done
```

Repeat the preceding synthetic comparison with global tensor polynomials.
Keep both x and y end motions free. Add the exact surface Gram matrix on
the selected z band to the y stiffness and apply that matrix to the skew
datum for the load. Resolve the normal pressure on the entire face.
The estimated z offsets (μm) at three degrees are

| Band / 区域 | degree 2 | degree 4 | degree 6 | degree 6, finer quadrature / 加密求积 |
|---|---:|---:|---:|---:|
| full / 全 | +194.63 | +298.79 | +300.86 | +300.83 |
| upper / 上 | +471.73 | +766.87 | +820.79 | +820.78 |
| lower / 下 | −106.14 | −220.37 | −283.21 | −283.22 |

In the area-weighted pressure inner product let A be the positive
semidefinite normal compliance multiplied by stop stiffness k.
Use projected gradient for F(q) = q + Aq − k d with detached penetration d.
Set the step to 2/(2+ρ) using the largest eigenvalue ρ of A. This can
exceed one for a half support. For the last step set P = (q−F(q))₊.
Then F(P) − A(P−q) satisfies the variational inequality at P. Strong
monotonicity with constant one bounds the pressure error by ‖A(P−q)‖.
Integrate this bound with the same positive weights for iteration_error_N_s.
This applies only to the sampled problem. Degrees and quadrature changes
are sensitivities. The half-patch signs agree with the P1 results, but
the magnitudes differ substantially. The continuum direction on each
half patch remains unresolved.

以上例的全域张量多项式独立复算，端部 x 和 y 均自由。把所选 z 区域上
精确的面形函数内积矩阵乘弹簧刚度加入 y 刚度，对偏斜基准施加同一矩阵
得载荷。仍在整个端面求法向压力。表中前三列采用每边 16 点、时间 24 点，
末列改为 24 和 48 点。按面积加权压力内积记 A 为半正定法向柔度乘限位
刚度 k，d 为脱开穿透，求解 F(q) = q + Aq − k d 的投影变分不等式。
取 A 最大特征值 ρ，步长 2/(2+ρ)。半片时 ρ 可超过一。末步改用
P = (q−F(q))₊，则 F(P) − A(P−q) 在 P 满足变分不等式。强单调常数
为一，压力误差不超过 ‖A(P−q)‖。用同一组正权重积分即得迭代误差限，
仅针对采样模型。阶次和求积变化只表示敏感度。半片方向与 P1 一致，
但幅值差异大，两种半片的连续体方向均未决。
