# Which side of the midplane? / 在中面的哪一侧？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for p in 3 4 5 6; do python -m benchmarks.stop_stress --degree "$p"; done
python -m benchmarks.stop_stress --degree 6 --pixels 128 --panels 128
python -m benchmarks.stop_stress --degree 3 --skew-nm 0 --load-N 0 --panels 2
```

For the [synthetic reversing coupon](stop_bounds.md#an-independent-global-displacement-basis--独立的全域位移基)
with 0.5 N distributed traction and −0.25 nm guide skew, the two P1
meshes give opposite signs. Compare the **continuum weak solution** to a
trial displacement and an independently equilibrated stress. The resulting
conditional ranges include bulk approximation, face integration, incomplete
contact iteration and the continuous 10 s load history. They exclude
floating point error, model discrepancy and uncertainty in the inputs.
These are numerical evaluations of inequalities, without directed rounding.

合成热反转试件受 0.5 N 分布牵引，导向偏斜 −0.25 nm，两套 P1 网格给出
相反方向。以试位移和独立平衡应力核对连续体弱解。下表条件范围计入
体近似、面积积分、接触迭代残差及连续 10 秒载荷历程。未计浮点误差、
模型偏差和输入不确定性。用浮点数计算不等式，未做定向舍入。

| Degree / 次数 | Pixels per side / 每边分格 | Half panels / 半窗等分 | z offset / 偏移 (µm) |
|---:|---:|---:|---:|
| 3 | 64 | 64 | [−287.903, +935.894] |
| 4 | 64 | 64 | [+88.607, +532.038] |
| 5 | 64 | 64 | [+199.435, +406.531] |
| 6 | 64 | 64 | [+243.226, +359.836] |
| 6 | 128 | 128 | [+246.035, +356.899] |

At degree six with 64 divisions the impulse is 0.32551–0.33711 N s.
The pressure center is on the positive z side of 5 mm under these
assumptions. Degree three remains unresolved. The estimates use neither
differences between degrees nor agreement with the earlier +300.792 µm
sampled prediction as an error bound.

六次、64 等分时冲量 0.32551–0.33711 N s，按这些假设，冲量作用中心
在 z = 5 mm 的正侧。三次结果仍未决。阶次差异和先前采样预测
+300.792 µm 的吻合程度均未用作误差界。

## Elastic and contact fields / 弹性场与接触场

The coupon spans [0,L] × [0,W]², L = 20 mm, W = 10 mm, E = 70 GPa,
Poisson ratio zero. No body force. At x = 0 fix axial displacement.
At x = L prescribe transverse displacement skew × (z/W − 1/2). At z = 0
fix vertical displacement. The end traction along +x is 4 F yz/W⁴.
The stop opposes motion along (0.6,0.8,0) with k = 5×10¹² N/m³.
Other natural components vanish. Remove the exact free thermal expansion
along x. This adds 1.5 − 24 t² nm to signed penetration d, including
the gap, with t in seconds from 4.375 s. Each instant is quasistatic.
Use small strain, fixed reference area, no friction.

Use a conforming polynomial displacement u from the Legendre trial solve.
Trial quality affects width only. On each square face pixel let D be the
exact polynomial mean of d. Take trial pressure q = k D₊, slack h = (−D)₊
and penetration discrepancy e = d − D. These piecewise constant pressures
are permitted even where the polynomial changes sign within the pixel.

试件为 [0,L] × [0,W]²，L = 20 mm，W = 10 mm，E = 70 GPa，泊松比零，
无体力。x = 0 固定轴向，x = L 指定横移 skew × (z/W − 1/2)，z = 0
固定竖向。右端 +x 牵引为 4 F yz/W⁴，限位沿 (0.6,0.8,0) 抵抗运动，
k = 5×10¹² N/m³。其余自然分量为零。扣除轴向自由热胀解析解后，带间隙
的穿透量 d 增加 1.5 − 24 t² nm，t 为相对 4.375 s 的秒数。逐时刻准静力，
小应变、参考面积固定、无摩擦。

用勒让德试解给满足位移边界的多项式 u，试解质量仅影响范围宽度。面上每个
方格取穿透量多项式精确均值 D，试压力 q = k D₊，余隙 h = (−D)₊，
穿透偏差 e = d − D。即使格内变号仍可用上述分片常压力。

## Static admissibility / 静力许可

Start with only σₓₓ = 4 F yz/W⁴ − 0.6 q, constant along x. Jumps across
pixel boundaries carry no normal traction jump. Add symmetric shear
fields τ and their compensating normal components. For coordinate i
integrate the sum of transverse derivatives ∂ⱼτᵢⱼ from the current
coordinate to the upper end along i. Differentiating gives the negative
transverse divergence. The resulting stress S is in equilibrium.

In the notation of _shears, use endpoint bubbles Pⱼ − Pⱼ₋₂ with j ≥ 2
and the linear function vanishing at the lower endpoint. Require τ_xy
zero at x = 0 and both y ends, τ_xz zero at both x and z ends, τ_yz zero
at both y and z ends. The y normal correction must vanish at both ends.
Use j ≥ 3 bubbles in y for zero mean of xy and yz. For the additional
nonzero mean modes use a y bubble times (∂zψ, −∂ₓψ) in (xy,yz), with ψ
zero at x = 0 and both z ends. Their mixed derivatives cancel.

Minimize R = ∫ |E ε(u) − S|²/E over these corrections. Count shear
squares twice. The degree per axis is at most p+1, apart from the
pixel pressure. Project q orthogonally onto that face polynomial space
using exact pixel means of basis functions. Add the missing squared norm
times 0.6² L/E. This retains the part orthogonal to every correction.
The p+2 Gauss rule integrates the remaining squares. Virtual work and
Cauchy–Schwarz bound the free equilibrium residual acting on a variation
v by √R times its elastic energy norm.

初始仅取 σₓₓ = 4 F yz/W⁴ − 0.6 q，沿 x 恒定，格间跳跃不产生界面牵引跳跃。
补入对称剪应力 τ 及配套正应力。对各方向 i，将横向导数 ∂ⱼτᵢⱼ 之和
沿 i 从当前位置积分到上端，求导恰抵消横向散度，得到平衡应力 S。

以两端为零的 Pⱼ − Pⱼ₋₂（j ≥ 2）和下端为零的一次函数构造。xy 剪应力
在 x = 0 和 y 两端为零，xz 在 x、z 两端为零，yz 在 y、z 两端为零。
y 正应力校正须在两端为零。xy、yz 采用 y 方向 j ≥ 3 的零均值函数。
另加 y 方向两端为零的函数乘 (∂zψ, −∂ₓψ)，其中 ψ 在 x = 0 和 z
两端为零，混合导数抵消。

在上述校正空间中最小化 R = ∫ |E ε(u) − S|²/E，剪切平方计两次。
除方格压力外各方向最高 p+1 次。按基函数格均值将 q 正交投影到该面
多项式空间，加回投影余项平方范数乘 0.6² L/E。其余平方项用 p+2 点
高斯积分。由虚功和柯西不等式，自由残差作用于变分 v 的绝对值不超过
√R 乘 v 的弹性能量范数。

## Continuous time and tails / 连续时间及窗外

Interpolate u, S, q, h, e in squared time on each panel in [0,0.5] s.
All essential conditions and static equilibrium persist. For true pressure
P, subtract the weak equations as in [the chord calculation](stop_bounds.md#can-time-integration-explain-a-change-of-sign--时间积分能解释反号吗).
Here h = q/k − d + e. Nonnegative pressure and slack, complementarity
of the true solution and completion of two squares give

    ‖P − q − k e/2‖² ≤ k ∫ q h + k R/4 + k² ‖e‖²/4 .

The norms of pressures and penetration errors integrate over the face.
Use the chord formula for the mean product q h, with D in place of d.
Bound the mean of R and of ‖e‖² by convexity. Integrate q + k e/2
against 1, y − W/2 and z − W/2. Apply Cauchy–Schwarz in space and
time to the residual. Double the half-window integrals.

On the remaining nine seconds retain the detached trial at 0.5 s.
Only d changes and it decreases. Bound its maximum by the Legendre
constant plus the sum of absolute nonconstant coefficients. Require
strict clearance m. Use q = 0 and h = −d without pixel approximation.
Retaining the term ∫ P h in the inequality gives ∫ P ≤ R/(4m).
Multiply by nine seconds and use the maximum lever W/2 for either
centered moment. A zero impulse lower bound leaves the center undefined.

在 [0,0.5] s 逐段按时间平方插值 u、S、q、h、e，位移边界和静力平衡
仍成立。真实压力为 P，按弦线法相减弱方程。此处 h = q/k − d + e。
由压力、余隙非负及真实解互补性，配方两次得上式，压力与穿透误差的范数
按面计算。用 D 代替 d 计算弦线上 q h 均值。按凸性界定 R 与 ‖e‖² 均值。
以 1、y − W/2 和 z − W/2 加权积分 q + k e/2，用时空柯西不等式
界定余项。半窗积分加倍。

其余九秒保留 0.5 s 脱开试解，仅 d 继续减小。勒让德常数项加非常数项
系数绝对值之和给出上限，须有严格间隙 m。取 q = 0、h = −d，不用方格
近似。保留不等式中 ∫ P h 项得 ∫ P ≤ R/(4m)。乘九秒并用最大力臂
W/2 界定两个中心矩。冲量下界为零则中心未定。

## Does guide uncertainty reverse the continuum result? / 导向不确定性会让连续体反号吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_stress_hull --degree 6 --pixels 64 --panels 64
python -m benchmarks.stop_stress_hull --load-N .4 .6 --skew-nm -.125 -.375 --gap-nm -.05 .05 --paired
for p in 5 6; do
 python -m benchmarks.stop_stress_hull --load-N .4 .6 --skew-nm -.125 -.375 --gap-nm -.05 .05 --degree "$p"
done
```

Each vertex contains total load (N), guide skew (nm) and **change**
of gap from nominal (nm). All three are constant through the experiment.
Default operation forms the full box. With --paired use just the line
between the two stated triples. The Python study accepts a finite list
of vertices and covers their convex hull.

With 0.48–0.52 N, skew −0.27 to −0.23 nm and gap change ±0.02 nm,
degree six and 64 divisions give z offset [+210.731,+392.014] µm.
This includes both inputs that produced opposite offsets on the two-layer
P1 approximation. The discrete reversal does not establish a physical
reversal. All intervals remain conditional on the model and arithmetic
limitations above.

The wider example at 48 divisions gives [+132.986,+469.258] µm on
the paired line at degree five. The full box at degree five is unresolved
[−47.339,+623.428] µm. Degree six over that same box gives
[+13.479,+568.938] µm. No measured tolerances are inferred.

Use the same convex weights at every time for the trial fields and
statically admissible stresses. The energy error and squared penetration
error are convex. The product of pressure and slack needs cross terms.
On each time panel form the symmetric matrix M of mean integrals of
(qᵢ hⱼ + qⱼ hᵢ)/(2k). Integrate in time using the means of s and s(1−s).
With n vertices the sum of squared weights is at least 1/n. Bound the
mean complementary product divided by k by

    max(diagonal M)/n + (1 − 1/n) max(M).

For instance two vertices with D = +1 and −1 have zero diagonal terms.
Their half mixture has positive product. Ignoring this term could
underestimate the range. After bounding the radius uniformly, the
moment and impulse ends are affine in the weights. Each ratio with
positive denominator takes its extrema at vertices.

每个顶点给总载荷 (N)、导向偏斜 (nm) 和相对标称的间隙变化 (nm)，
全程恒定。默认覆盖整个参数箱，--paired 仅覆盖两组三元组间的线段。
Python 接口可给有限个顶点，覆盖其凸包。

0.48–0.52 N、偏斜 −0.27 至 −0.23 nm、间隙变化 ±0.02 nm 时，六次、
64 等分得 z 偏移 [+210.731,+392.014] µm。包含两层 P1 近似中得到反号
的两个输入，因此原离散反号不足以说明物理反号。仍受上述模型及舍入
局限。较宽示例 48 等分、五次时，配对线段得 [+132.986,+469.258] µm，
全箱 [−47.339,+623.428] µm 未决。六次全箱得 [+13.479,+568.938] µm。
这些范围均为合成假设。

各时刻试场与静力许可应力采用相同凸权重。能量误差和穿透偏差平方具凸性，
压力与余隙乘积须保留交叉项。每个时间段以 (qᵢ hⱼ + qⱼ hᵢ)/(2k)
的面积积分时间均值构造对称矩阵 M，按 s 和 s(1−s) 的均值积分。n 个
顶点权重平方和至少为 1/n，故互补乘积均值除 k 的上界可取上式。例如
D = +1 与 −1 两端对角项均为零，各半混合时乘积却为正。统一给出半径
后，矩和冲量端点对权重为仿射，正分母的比值可在顶点取得极值。

## Installed guide comparison / 安装版导向比较

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
os-physics examples/stop_guide.json --fields impulse_N_s,offset_m,tail_impulse_upper_N_s
```

The installed stop_guide model takes SI values. Use length_m along x and
a square section of side width_m. Give Young's modulus E_Pa and spring
density stiffness_N_m3. Poisson ratio nu defaults to zero. Supply a normal
in the xy plane with positive x component. The solver normalizes it.
Replace 0.6 in the axial reaction formulas above by its unit x component
and 0.8 in the transverse projection by its unit y component.

Center time on the crest. Before mechanical loading and guide motion the
normal penetration is peak_m − fall_m_s2 × t² − gap_change_m. The positive
fall coefficient is half the magnitude of the second derivative. Include
the nominal gap in peak_m. Give a list of vertices, each with load_N (total
axial traction force), skew_m (top minus bottom guide displacement in y),
and gap_change_m (positive opens). The convex hull uses common weights
through time. The example is the paired line above. For independent
intervals list every corner.

The time_range_s endpoints must enclose [−half_window_s, +half_window_s].
The core is integrated symmetrically. Any tails use the remaining duration
and require positive trial clearance at the core boundary. If it fails,
increase the core where the observation range allows. A symmetric range
equal to the core needs no tail check. The displacement degree must be
at least three for the stress basis. Use small degrees first. Dense matrix
storage grows roughly as the sixth power of degree. Set pixels per side
and panels per half window. The fixed trial iteration count affects width.
A pressure error estimate uses the actual trial fields even if iteration
has not converged.

impulse_N_s bounds the scalar compressive impulse. centered_moment_N_m_s
gives pressure first moments in y,z about the square center. offset_m gives
the y,z offsets in that order or null for a zero impulse lower bound.
The example gives 0.29076–0.37416 N s and z offset +132.98 to +469.26 µm.
This model assumes prescribed uniform free expansion. Temperature gradients,
bulk inertia, friction, thermal feedback and rounding error are excluded.

安装版 stop_guide 使用 SI 单位。length_m 为 x 向长度，width_m 为方形截面
边长。E_Pa 为杨氏模量，stiffness_N_m3 为弹簧密度，泊松比 nu 默认零。
法向须位于 xy 平面且 x 分量为正，程序归一化。上文轴向反力公式的 0.6
替换为单位法向 x 分量，横向投影的 0.8 替换为其 y 分量。

以峰值为时间零点。施加力学载荷和导向位移前，法向穿透量为
peak_m − fall_m_s2 × t² − gap_change_m。正的下降系数为二阶导绝对值的一半。
peak_m 已扣除标称间隙。每个顶点需给 load_N（轴向牵引合力）、skew_m
（顶部减底部的导向 y 位移）和 gap_change_m（正值增隙）。凸包权重全程
共用。示例为上文配对线段，若区间独立需列出全部箱角。

time_range_s 须包含 [−half_window_s, +half_window_s]。核心窗按对称性积分，
剩余时间采用窗外界，要求核心窗边界试解严格脱开。未满足时可在观测范围
允许下扩大核心窗。观测恰等于核心窗时无需窗外检查。应力基要求位移次数
至少为三。稠密矩阵存储约随次数六次方增长，宜先取低次。pixels 为每边
分格，panels 为半窗等分数。试解固定迭代次数影响范围宽度，即使未收敛
仍按实际试场估计压力误差。

impulse_N_s 为标量压缩冲量范围，centered_moment_N_m_s 为相对方形中心的
y、z 压力一阶矩，offset_m 按 y、z 顺序给偏移，冲量下界为零时为空。
示例得 0.29076–0.37416 N s，z 偏移 +132.98 至 +469.26 µm。限给定均匀
自由热胀，不计温度梯度、惯性、摩擦、热反馈及舍入。

### Does lateral strain matter? / 横向应变重要吗？

```python
from pathlib import Path
import json
from os_physics import solve

case = json.loads(Path("examples/stop_guide.json").read_text())
for nu, degree in ((.3, 5), (.3, 6), (.49, 6), (.49, 7)):
    out = solve(dict(case, nu=nu, degree=degree))
    print(nu, degree, out["offset_m"][1])
```

Supply a single isotropic Poisson ratio −1 < nu < 1/2 for all vertices.
The prescribed free strain remains axial only. Use Lamé coefficients for
the trial displacement, with the same guide constraints. Elastic stress
is 2 μ ε + λ tr(ε) I. For the difference A between this stress and the
equilibrated stress use the integral of

    [(1+nu) A:A − nu tr(A)²] / E

in place of R above. Scale the deviatoric and spherical parts by
√(1+nu) and √(1−2nu) before the weighted orthogonal projection. The
unrepresented pressure component contributes pure axial stress with
compliance 1/E. The free axial trace estimate still follows from
Cauchy–Schwarz against unit axial stress in this compliance metric.
Near incompressibility the displacement approximation can become
poorly conditioned. Inspect the actual ranges.

On the paired synthetic line, nu = 0.30 gives z offsets [4.572,602.909]
and [101.699,484.969] µm at degrees five and six. For nu = 0.49, degree
six leaves [−53.907,621.959] µm unresolved. Degree seven gives
[42.026,513.217] µm. These comparisons do not cover intermediate nu
continuously. They are conditional on the specified axial free strain.

全体顶点共用一个各向同性泊松比 −1 < nu < 1/2。指定自由应变仍仅沿轴向。
在相同导向约束下用拉梅系数求试位移，应力为 2 μ ε + λ tr(ε) I。
该应力与平衡应力之差记为 A。上式积分替代 R，正交投影前将偏量和球量
分别乘 √(1+nu)、√(1−2nu)。压力投影余项仍为纯轴向应力，柔度为 1/E。
在此柔度度量下对单位轴向应力用柯西不等式，仍可得到自由轴向迹估计。
接近不可压缩时位移近似可能病态，需检查实际误差范围。

合成配对线段上，nu = 0.30 时五、六次的 z 偏移范围分别为
[4.572,602.909]、[101.699,484.969] µm。nu = 0.49 时六次结果
[−53.907,621.959] µm 未决，七次得 [42.026,513.217] µm。这些结果
不连续覆盖中间泊松比，仅适用于给定轴向自由应变。

### Joint modulus and Poisson ratio intervals / 弹性模量与泊松比联合区间

```python
from pathlib import Path
import json
from os_physics import solve

case = json.loads(Path("examples/stop_guide.json").read_text())
def check(e, v):
    box = dict(E_Pa=e, nu=v)
    result = solve(dict(case, degree=6, E_Pa=sum(e)/2, nu=sum(v)/2, elastic_range=box))
    return result["offset_m"][1]

print(check([68e9, 72e9], [.28, .32]))
for e in ([68e9, 70e9], [70e9, 72e9]):
    for v in ([.28, .30], [.30, .32]):
        print(e, v, check(e, v))
```

Give elastic_range with E_Pa, nu or both as ordered intervals. Any omitted
coordinate stays at its scalar value. The scalar inputs select trial
fields. Keep the same admissible displacement and stress S while changing
the elasticity tensor C. Recompute their squared discrepancy at each
material corner. Its density is

    ε:C:ε − 2 ε:S + S:C⁻¹:S .

At fixed nu this is convex in E since the terms depending on E are
nonnegative multiples of E and 1/E. At fixed E the strain energy has
nonnegative coefficients on 1/(1+nu) and 1/(1−2nu), from the deviatoric
and spherical parts. Stress compliance is affine in nu. Separate convexity
suffices for the corner upper bound. The pressure term omitted by the
polynomial stress projection also scales with 1/E. The nominal thermal
motion, spring stiffness and geometry remain fixed and independent of
material. This argument would need revision for a coupled heating law
where the free expansion itself depends on the unknown modulus.

At degree six a single material box over 68–72 GPa and 0.28–0.32 gives
[−58.094,+672.319] µm on the paired input line. Rebuilding trial fields
at the centers of four subboxes gives a combined [+51.461,+550.296] µm.
Both calculations cover the same continuous parameter set. Retain the
first unresolved result when comparing trial quality.

以 elastic_range 提供 E_Pa 和 nu 中任一个或两个的有序区间。未提供的坐标
沿用标量值。标量输入用于选取试场。改变弹性张量 C 时保持同一许可位移与
平衡应力 S，在材料箱各角重算二者的差异平方，密度如上式。固定 nu 时
含 E 的项为 E 和 1/E 的非负倍数，故为凸。固定 E 时，应变能的偏量和球量
项分别为 1/(1+nu) 和 1/(1−2nu) 的非负倍数，应力柔度对 nu 为仿射。
分别凸足以在箱角取上界。应力投影遗漏的压力项也随 1/E 缩放。标称热运动、
弹簧刚度和几何固定且独立于材料。若自由热胀依赖未知模量，需重新推导。

六次时，在配对输入线段上取 68–72 GPa、0.28–0.32 整箱得到
[−58.094,+672.319] µm，仍未决。分成四个子箱，在各自中心重建试场，
合并得 [+51.461,+550.296] µm。两次均覆盖同一连续参数集，比较试场
质量时保留首次未决结果。

### Uncertain stop stiffness / 限位刚度不确定性

```python
from pathlib import Path
import json
from os_physics import solve

case = json.loads(Path("examples/stop_guide.json").read_text())
box = dict(E_Pa=[69e9, 71e9], nu=[.29, .31])
for fraction in (.01, .02, .05, .10):
    springs = [5e12*(1-fraction), 5e12*(1+fraction)]
    out = solve(dict(case, degree=6, nu=.3, elastic_range=box, stiffness_range_N_m3=springs))
    print(fraction, out["impulse_N_s"], out["offset_m"][1])
```

Use stiffness_range_N_m3 for a positive interval of spring densities.
One density applies on the whole face and throughout the history.
Retain the same nominal trial pressure q and its equilibrated stress for
every density k. Write K for the scalar stiffness_N_m3 used to construct
the trial. In the pressure error inequality replace e by

    e + (1/K − 1/k) q .

This keeps the same nonnegative trial slack h. The term e has zero mean
in each pixel and q is constant there. The squared radius becomes

    k ∫ q h + k R/4 + k² ‖e‖²/4 + (k−K)² ‖q/K‖²/4 .

Average the final squared norm by convexity. Bound the convex squared
radius using both stiffness ends. The pressure center of the error ball
is affine in k. Preserve this dependence in the moment and impulse before
taking their ratio. A zero-pressure tail needs no stiffness correction.

Over the paired synthetic line with the stated material box, ±5% gives
z offset [10.755,601.327] µm. ±10% leaves [−86.795,721.561] µm
unresolved. A range straddling zero alone does not exhibit a reversal.

以 stiffness_range_N_m3 给出正的弹簧刚度密度区间，整个面和全程共用
同一密度 k。保留标称试压力 q 和对应的平衡应力，以 K 表示构造试场
所用的 stiffness_N_m3。在压力误差不等式中用上式修正 e，即可沿用
非负试余隙 h。因 e 在每格均值为零，q 在格内恒定，半径平方展开如上。
最后一个范数平方按凸性取平均上界。半径平方对 k 为凸，取刚度两端
的上界。压力误差球中心对 k 为仿射，矩与冲量保留这一关联再相除。
窗外试压力为零，无须刚度修正。

上述配对线段与材料箱下，±5% 得 z 偏移 [10.755,601.327] µm。
±10% 得 [−86.795,721.561] µm 未决，仅凭范围跨零不能确认反号。

### Can a transverse free-strain gradient reverse the offset? / 自由应变横向梯度会让偏移反号吗？

```sh
os-physics examples/stop_guide_gradient.json --fields impulse_N_s,offset_m
```

```python
from pathlib import Path
import json
from os_physics import solve

case = json.loads(Path("examples/stop_guide_gradient.json").read_text())
for ends in ((-24, -20), (-12, -12), (-4, 4)):
    for v, g in zip(case["vertices"], ends):
        v["axial_strain_gradient_per_m"] = [0., g*1.e-6]
    print(ends, solve(case)["offset_m"][1])
```

An optional vertex pair axial_strain_gradient_per_m gives g and h in
1/m. Add **axial** free strain g(y−W/2) + h(z−W/2), constant in time
and along x, to the uniform pulse. It has zero section mean. For example
an independent constant axial expansion coefficient α and a static
temperature field with gradients g/α and h/α can supply this term.
A temperature-dependent coefficient on the same ramp generally does
not produce a constant gradient. Do not add this strain to peak_m.

A compatible free displacement removing this strain has components

    x[g(y−W/2) + h(z−W/2)],  g(L²−x²)/2,  −h x²/2 .

Its shear strains vanish. Add the axial component times the unit x
normal component to the detached end penetration. The transverse guide
condition at x = L is unchanged. To preserve zero total bottom z motion,
the elastic correction must take value h x²/2 there. The global basis
contains this quadratic exactly. The correction produces real stress
for a thickness gradient. Treating it only as a gap change would miss
this restraint.

For the synthetic 0.5 N load, −0.25 nm skew and nu = 0.3, the ±4×10⁻⁶/m
thickness-gradient interval gives z offset [+50.46,+546.01] µm.
At −12×10⁻⁶/m it stays unresolved. From −24 to −20 in the same units the
range is [−532.95,−158.24] µm. These opposite results involve different
physical inputs. They are conditional on the model and exclude roundoff.

顶点可选 axial_strain_gradient_per_m，依次给出 g、h，单位 1/m。
在均匀脉冲上叠加轴向自由应变 g(y−W/2) + h(z−W/2)，随时间及 x 恒定，
截面均值为零。例如另有常值轴向膨胀系数 α、静态温度梯度 g/α 和 h/α
时可产生此项。同一升温过程若膨胀系数随温度变化，通常无法形成恒定的
应变梯度。不要重复计入 peak_m。

上式给出相容自由位移，剪切应变均为零。将轴向分量乘单位法向的 x 分量
加到脱开端面穿透量。x = L 的横向导向条件不变。为保持底面总 z 位移
为零，弹性修正须在那里取 h x²/2，全域基可精确表示该二次项。厚度梯度
因此受到约束并产生应力，仅改变间隙将遗漏此效应。

合成载荷 0.5 N、偏斜 −0.25 nm、nu = 0.3 时，厚度梯度 ±4×10⁻⁶/m 得
z 偏移 [+50.46,+546.01] µm，−12×10⁻⁶/m 时仍未决。同单位下 −24 至
−20 得 [−532.95,−158.24] µm。这一反号来自物理输入变化，限给定模型，
未计舍入。

### Unequal warming and return times / 升温与回程时间不等

```sh
os-physics examples/stop_guide_path.json --fields impulse_N_s,offset_m,intervals
```

For stop_guide_path supply increasing times_s and one or more histories.
Each has nodal arrays load_N, skew_m and free_m (uniform signed normal
motion including the gap), optionally two axial_strain_gradient_per_m
components per time. Take the convex hull of complete histories. Within
each input step interpolate all quantities with the same fraction
x + β x(x−1) in linear time fraction x. Give one time_curvature β in
[−1,1] per step, default zero. Subdivision into panels per step preserves
this quadratic. The solver uses actual durations and integrates only
the specified record. The same elastic, spring and reference-frame
assumptions apply. Mechanical equilibrium remains quasistatic.
The synthetic z offset is positive in the first interval and negative
in the last. The full 0.44698–0.48876 N s impulse has unresolved z offset.

stop_guide_path 输入递增 times_s 和一条或多条 histories，每条按时刻给
load_N、skew_m 和 free_m（已扣间隙的均匀法向自由运动），可选逐时刻
两个 axial_strain_gradient_per_m 分量。取整条历程的凸包。每个输入段
按线性时间比例 x 共用插值比例 x + β x(x−1)，逐段给 time_curvature
系数 β，范围 [−1,1]，默认零。每段按 panels 等分时保留二次曲线。
只积给定历程，按实际时长加权，沿用弹性、弹簧和坐标假设，逐时准静力
平衡。合成例首段 z 偏移为正，末段为负，全程冲量 0.44698–0.48876 N s
的 z 偏移方向未决。

### Unresolved thermal strain / 未分辨热应变

Optionally give stop_guide_path one nonnegative axial_strain_error_rms
per input interval. Bound the RMS of the additional **xx** free strain
over the whole volume and interval, dimensionless, for every history.
This can cover space and time interpolation together. Keep the physical
supports, gap, material, traction and spring fixed between each nominal
case and its perturbation. Do not change free_m for this additional strain.
The result gives the added absolute impulse allowances
strain_impulse_error_N_s before clipping to nonnegative pressure.

Let D be the difference in total strains, H the extra free strain, and
P the pressure difference. Test the weak equation difference by the
displacement difference. The positive part law is monotone with slope
at most k, so its work is at least the pressure square divided by k.
In the volume elasticity inner product this gives

    ∫face P²/k ≤ (D,H) − (D,D) ≤ (H,H)/4.

For duration T, axial modulus M = λ + 2μ and RMS r,
Cauchy–Schwarz gives impulse error T W² r √(k M L)/2.
Multiply by W/√12 for either centered moment. Sum across intervals.
Use maximum k and maximum M over material corners (M is linear in E
and convex in ν). At ν = 0 with axial normal, uniform full contact
and kL/E = 1, a uniform strain perturbation attains the impulse bound.

stop_guide_path 可选 axial_strain_error_rms，逐输入段给出额外 xx
自由应变在整个体积和该时间段上的均方根上界，无量纲且非负，
须对每条历程成立。可同时覆盖时空插值误差。每对扰动前后工况保持
实际支承、间隙、材料、牵引和弹簧不变，不把这部分误差重复加到
free_m。输出 strain_impulse_error_N_s 为按非负压力截断前各段新增
冲量误差限。将弱式差作用于位移差，弹簧单调且斜率至多 k，得上式，
D 为总应变差，H 为附加自由应变，P 为压力差，括号为体弹性能内积。
对面和时间用柯西不等式得冲量误差限，乘 W/√12 得任一中心矩误差限，
分段相加。取最大 k，M 对 E 线性且对泊松比凸，取材料箱顶点最大值。
泊松比零、纯轴向全接触、kL/E = 1 时均匀应变扰动恰能达到冲量界。

### Does diffusion alone move the center across the midplane? / 单靠扩散能否越过中面？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
os-physics examples/guide_slab.json --fields thermal,intervals,offset_m
python - <<'PY'
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_slab.json").read_text())
for degree in (4, 5, 6):
    out = solve(dict(case, degree=degree))
    print(degree, out["impulse_N_s"], out["offset_m"][1])
PY
```

guide_slab uses a homogeneous slab with insulated faces and no source.
At times_s[0] specify the exact finite zero-mean temperature anomaly
in K by cosine_K (first index corresponds to n = 1). Only axial
expansion is active. For constant diffusivity D (m²/s) and axial CTE α
(1/K), the through-thickness solution gives free xx strain

    ∑ bₙ(t) cos(nπz/W),   bₙ(t) = α Aₙ exp(−D (nπ/W)² (t−t₀)).

Take load_N, skew_m and free_m linear between entries. Include any
separate uniform strain's normal motion in free_m together with the
gap. No contact heating or pressure-dependent thermal feedback.

At each time knot project onto z/W − 1/2. Its squared mean is 1/12,
so the slope is −24 ∑odd bₙ/(nπ)². Divide by W for the physical gradient.
For the chord of the exact fields, bound the squared projection error
by averaging the two endpoint errors (∑ bₙ²/2 minus slope²/12).
For a mode with rate λ on a step h, its RMS chord error in time is
at most its starting magnitude times min(1,(λh)²/√120), by integrating
the squared second-derivative remainder. Combine modes by orthogonality
and add the two RMS bounds for the preceding strain estimate.
The projection function in os_physics.guide_slab is independently callable.

The synthetic run at degree five gives z offsets [−324.23,−56.71] µm
at 0–0.1 s and [+101.51,+240.45] µm at 3–4 s. The full interval remains
unresolved at degrees four and five. At six the conditional enclosure
is [+13.34,+164.57] µm. This uses the inequality at six independently.
No allowance for missing initial modes, roundoff or model discrepancy.

guide_slab 采用均匀绝热无源板，首时刻的零均值温度偏差由 cosine_K
给定，单位 K，从第一谐波起，有限展开即初值。常扩散率 D（m²/s）、
常轴向膨胀系数 α（1/K），仅有 xx 自由应变，厚度方向热扩散解见上式。
load_N、skew_m 和 free_m 分段线性，独立均匀应变产生的法向运动
与间隙一同计入 free_m。未考虑接触发热及压力对传热的反馈。

在各时刻投影至 z/W − 1/2，其均方为 1/12，斜率为奇次项 bₙ/(nπ)²
之和乘 −24，再除 W 得实际梯度。精确场弦线的投影均方误差不超过
两端均方误差的平均，端点用各模态平方和的一半扣斜率平方的 1/12。
衰减率 λ、步长 h 的单模态时间弦线均方根误差，由二阶余项平方积分
得起始幅度乘 min(1,(λh)²/√120)。按正交性合并模态，再将时空两项
均方根上界相加，送入前述应变估计。projection 函数可独立调用。

合成例五次时首段与末段 z 偏移分别落在 [−324.23,−56.71]、
[+101.51,+240.45] µm。四次与五次全程均未决。六次独立代入不等式
得到全程 [+13.34,+164.57] µm，未计初值缺项、舍入及模型偏差。

### Where do numerical stacks disagree? / 数值栈从哪里开始不同？

```sh
# A and B are paths to two Python executables at the same source revision.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=$(mktemp -d)
for case in stop_guide stop_guide_gradient stop_guide_path; do
    "$A" -Werror -m benchmarks.guide_rounding examples/$case.json --save "$dir/$case.npz"
    "$B" -Werror -m benchmarks.guide_rounding examples/$case.json --compare "$dir/$case.npz"
done
```

This diagnostic runs in an isolated process. It patches functions only
during the call and writes a fresh numeric/string archive without pickle.
Use trusted inputs and the same code revision. The first comparison uses
the local computation throughout. Later comparisons substitute arrays
from A at named stages in B. Counts are before each substitution, after
earlier substitutions upstream. Use --all-stages for every prefix.

* gauss and response cover Gauss rules and the elastic response matrix.
* trial and cells cover contact trial coefficients and the map from
  polynomial samples to pixel means.
* projection replaces the weighted stress residual after fitting the
  admissible stress corrections.
* snapshot covers the pre-integration penetration means, corrected moments,
  compliance, variance and detached upper estimate at each time.

Compare same_result and the changes to both full impulse ends in N s.
A sign change counts zero versus nonzero too. Inspect the largest magnitude
at any such change within that stage. Coefficients can carry mixed units.
Substitutions are diagnostics, never alternative physical results. A prior
substitution can mask a later discrepancy. This does not prove any stack
correct or bound roundoff.

独立进程诊断，仅调用期间替换函数。用同版代码和可信输入，另存无
pickle 的数组档案。首行全由本栈计算，随后将 A 栈中间量逐组代入 B 栈。
计数在本次替换前、上游替换后取得。--all-stages 逐个增加替换组。
依次为高斯规则、弹性响应矩阵、接触试解系数、方格均值映射、
静力许可应力拟合后的加权残差，以及时间积分前各时刻的方格穿透均值、
修正矩、柔度误差项、方差与脱离上估计。检查结果是否相同和全程冲量
两端差（N s）。符号变化含零与非零差别，同时输出各组变号处最大幅值，
系数可能单位不同。替换会掩盖后续差异，仅用于排查，不能作为物理解、
正确性或舍入误差界。

### Finite guide stiffness / 有限导向刚度

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/stop_guide.json").read_text())
for floor in (5.e14, 5.e15, 5.e16):
    result = solve(dict(case, guide_min_N_m3=floor))
    print(floor, result["offset_m"][1], result["tail_impulse_upper_N_s"])
```

In stop_guide, stop_guide_path or guide_slab, supply a positive
guide_min_N_m3 to replace the prescribed right-end y motion with a
bilateral y spring to that same moving datum. Its local stiffness G per
unit area must be at least this floor, everywhere on the end and at all
times. The original normal unilateral stop acts independently. Omitting
the floor retains the rigid guide. Missing patches are outside this model.

Use the rigid trial as a displacement test field. Its guide slip vanishes,
while the statically admissible guide reaction is S_xy + n_y q at x = L.
The new equilibrium residual pairs this reaction with the y trace.
The energy norm now includes the integral of G times the squared y trace
of each variation. By weighted Cauchy–Schwarz, add

    ∫face (S_xy + n_y q)² / min(G)

to R, also on detached tails. Evaluate the shear polynomial at the end,
integrate against the projected pressure and restore the orthogonal
pressure remainder with factor n_y². This term is convex under trial
interpolation. The pressure and impulse estimates then apply unchanged.

At zero Poisson ratio under uniform positive penetration d with no
traction or skew, uniform pressure p causes a transverse translation
−n_y p/G. For constant G the exact pressure is
d / (1/k + n_x² L/E + n_y²/G). For the separate synthetic paired guide
example above, floor 5×10¹⁴ gives z offset [+44.22,+584.74] μm and
5×10¹⁵ gives [+118.77,+486.80] μm. These are conditional enclosures,
without a measured lower stiffness or a penalty-limit extrapolation.

在 stop_guide、stop_guide_path、guide_slab 中，给定正的 guide_min_N_m3
会把右端 y 指定位移改为连接同一移动基准的双向 y 弹簧。局部单位面积
刚度 G 在全端面、所有时刻均须不小于该值。原单向法向限位独立作用。
省略则保留刚性导向。此模型不含缺失支承区域。

刚性试位移与基准之间滑移为零，静力许可的导向反力为 x=L 处的
S_xy + n_y q。新平衡残差将它与 y 向迹配对，能量范数平方增加 G
乘变分 y 向迹平方的面积分。加权柯西不等式因此要求给 R 加上式，
脱离窗外也同样处理。将剪应力多项式求值到端面，与投影压力一同积分，
再以 n_y² 恢复压力正交余项。此项对试场插值为凸，仍可沿用冲量估计。

泊松比零、无牵引及偏斜、均匀正穿透 d、常数 G 时，均匀压力 p 引起
横移 −n_y p/G，精确压力见上式。另在上述合成配对例中，刚度下限
5×10¹⁴ 和 5×10¹⁵ N/m³ 分别给出 z 偏移 [+44.22,+584.74] 和
[+118.77,+486.80] μm，均为条件范围，无实测刚度下限，未作罚刚度外推。

### A strip of finite support at fixed degree / 固定阶次的局部支承带

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
os-physics examples/guide_strip.json --fields impulse_N_s,offset_m,detached_end_upper_m
python - <<'PY'
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_strip.json").read_text())
for p in (2, 4, 6):
    for z in ([0,.01], [.005,.01], [0,.005]):
        out = solve(dict(case, degree=p, guide_z_m=z))
        print(p, z, out["detached_end_upper_m"], out["offset_m"][1])
PY
```

guide_strip covers the continuous face pressure and time integral **at
a fixed tensor polynomial displacement degree**. Keep the same bar,
bilinear traction, unilateral end stop and signed peak as stop_guide.
Place y springs of constant guide_N_m3 on the right end across all y
and the interval guide_z_m in [0,W], attached to skew_m × (z/W − 1/2).
Leave the remaining y motion free. The signed drive is peak_m minus
fall_m_s2 times time squared. Report only ±half_window_s. If
detached_end_upper_m is negative, the Legendre coefficient bound on
detached penetration at the endpoints also excludes later contact on
either tail for that parabolic continuation.

Use the [strip stiffness](stop_bounds.md#an-independent-end-guide-discretization--独立端部导向离散)
and condense both end components into the normal compliance C. At each
knot, obtain a trial displacement equilibrating the last iterated pixel
pressures. Form new pressures k times the positive part of the exact
pixel means of penetration. If r is the integrated nodal load difference
between these two pressures in the normal trace basis, rᵀCr gives R.
This accounts for incomplete iteration. Integrate the squared polynomial
penetration and its first moments exactly by Gauss quadrature and retain
the within-pixel variance. Use the same pressure ball and quadratic time
interpolation as above. The sampled Gauss pressure study shares the
elastic response but uses different pressure and time approximations.

| z offset (μm) / 偏移 | Degree 2 | Degree 4 | Degree 6 |
|---|---:|---:|---:|
| Full / 全 | [158.20,231.65] | [260.27,337.94] | [262.26,340.10] |
| Upper / 上 | [428.15,516.10] | [714.55,820.53] | [766.25,876.85] |
| Lower / 下 | [−144.88,−68.51] | [−264.95,−177.24] | [−330.49,−237.56] |

At 32 pixels per side and 32 half panels these conditional ranges
separate degrees two and six for each support. Changing the displacement
space matters beyond pressure and time integration error. Half-strip
continuum signs remain unresolved. Roundoff is excluded.

guide_strip 在**固定位移张量多项式阶次**下覆盖连续端面压力与时间积分。
杆、双线性牵引、单向限位和有符号峰值同 stop_guide。右端 y 弹簧密度为
常数 guide_N_m3，沿 y 全宽，沿 z 取 [0,W] 内的 guide_z_m 区间，
连接 skew_m × (z/W − 1/2) 基准，其余 y 自由。法向驱动为 peak_m 减
fall_m_s2 乘时间平方。只报告 ±half_window_s；若端点脱开穿透的勒让德
系数上界 detached_end_upper_m 为负，沿同一抛物线继续则两侧均无接触。

将端面两方向响应合成为法向柔度 C。每个时刻的试位移与末次迭代方格压力
平衡。按穿透的精确格均值取正部再乘 k 得新压力，两压力差按法向迹基
积分得载荷差 r，以 rᵀCr 作为 R，计入迭代不充分。穿透多项式平方及
一阶矩用高斯求积精确积分，保留格内方差，沿用上述压力球与二次时间
插值。与高斯采样算例共用弹性响应，压力和时间离散不同。每边 32 格、
半窗 32 段时，各支承二次与六次范围不交，位移空间变化的影响超出压力
和时间积分误差。半片连续体方向仍未决，未计舍入。

### Uncertain guide edges / 导向边界误差

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_strip.json").read_text())
for c, r in ((.005,.00025), (.004875,.000125001), (.005125,.000125001)):
    out = solve(dict(case, guide_z_m=[0,c], guide_edge_error_m=[0,r]))
    print(out["offset_m"][1], out["detached_end_upper_m"])
```

Give independent nonnegative errors in metres for the two edges,
clipped to the end face. Require a common strip of positive width.
Keep the affine datum in the original coordinates. At degree four,
a single enclosure for the upper edge at 5 ± 0.25 mm gives
[−489.84,+10.66] μm, unresolved. Two overlapping enclosures covering
the same interval (1 nm extra on each half-width) give the combined
[−369.86,−81.08] μm. All three detached end upper bounds are negative.
This is a synthetic fixed-degree result. No machining tolerance is inferred.

Let B and D be the positive semidefinite guide matrices on potentially
added and removed strips. Integrate narrow strips directly. The change
Δ from nominal satisfies −D ≤ Δ ≤ B in quadratic form order. Set
M = B + D and J = (B − D)/2. On the range of M,

    Δ = J + M^(1/2) U M^(1/2),    ‖U‖ ≤ 1/2.

With trial y slip s relative to the backing and nominal residual r
(internal minus applied), the actual residual is r + Δs. Embed the
strip matrices in the y trace block. The end compliance of the common
core C = LLᵀ bounds every admissible compliance from above, since
adding springs increases stiffness. Thus an upper bound for √R is

    ‖Lᵀ(r + Js)‖ + √[ λmax(Lᵀ M L) sᵀ M s ] / 2.

The same estimate with zero contact force bounds detached displacement
error in the energy norm. For the normal trace evaluation row T(y,z)
use √R times the sum of Euclidean norms of the tensor Legendre coefficients
of T(y,z)L. Add this allowance to the nominal detached upper bound.

用 guide_edge_error_m 给出两边各自的非负米数误差，限在端面内且须
保留正宽度的共同支承。仿射基准仍按原坐标定义。四次时，上边界
5 ± 0.25 mm 单次计算得 [−489.84,+10.66] μm，未决。把区间分成两半，
各半宽多取 1 nm 使其交叠，合并得 [−369.86,−81.08] μm。三次脱开端点
上界均为负。仅为固定阶次合成计算，不能据此认定实际加工容差。

直接对可能增减的窄带积分得半正定刚度 B 和 D，改变量 Δ 满足二次型
顺序 −D ≤ Δ ≤ B。令 M = B + D，J = (B − D)/2，在 M 的值域内有
上式分解。以 s 表示相对支承的 y 向试滑移，r 为标称内力减外力残差，
实际残差 r + Δs。窄带矩阵嵌入 y 迹块。增加弹簧使刚度增加，故共同区
端面柔度 C = LLᵀ 支配所有许可柔度，对残差取范数即得上式。再以零接触
力估计脱开位移能量误差。以 T(y,z) 表示法向迹求值行，取 T(y,z)L 的
张量勒让德系数逐行二范数之和乘 √R，补入标称脱开穿透上界。

### Separate assembly, factorization and solve / 分离组装、分解和求解

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=$(mktemp -d)
"$A" -Werror -m benchmarks.guide_linear examples/stop_guide_path.json --save "$d/system.npz"
for p in "$A" "$B" "$C"; do
    "$p" -Werror -m benchmarks.guide_cube_exact
    "$p" -Werror -m benchmarks.guide_linear examples/stop_guide_path.json --compare "$d/system.npz"
done
```

Use three interpreter paths and the same revision. guide_linear records
the first elastic solve KX=B and first stress fit with normalized basis M,
target d and residual d−M R⁻¹ Qᵀd. Compare native arrays, then common
inputs K,B,M,d, then common inputs and factors. Use the upper triangle
of K for Cholesky. Match QR diagonal signs only for comparing factors.
The checks in long double use the largest column value of
‖Kx−b‖∞/(‖K‖∞‖x‖∞+‖b‖∞) and ‖Mᵀ residual‖∞/(‖M‖₁‖d‖∞).
Record the actual significand width. Small residuals alone do not bound
solution error. Array layout, numerical libraries and hardware all matter.
Use the isolated diagnostic process and a fresh trusted archive.

guide_cube_exact applies only to the 10 mm guide_foundation cube.
Scale coordinates by h = 10 mm. With E = 1 GPa, ν = 0 and Gh/E = 1,
assemble stiffness in integer units Eh/720. Each tetrahedron has unit
absolute determinant. Integrate affine gradients by the exact volume
moments (1+δᵢⱼ)/120 and integrate face products by barycentric factorials.
Check the full equilibrium with z motion 2−z/h μm, no transverse motion
and P2 constant traction carried by edge nodes. Report stored versus
exact nonzeros, missed and extra entries, and the floating matrix
difference against that exact reference. No entries are pruned.

同版源码下给定三套解释器路径。guide_linear 记录首次弹性求解 KX=B 及
首次应力拟合的归一化基 M、目标 d 和残差 d−M R⁻¹ Qᵀd。分别比较本地
数组、共用输入 K,B,M,d、再共用分解因子。乔列斯基分解取 K 上三角，
仅比较 QR 因子时对齐对角符号。长双精度检查上述最大逐列相对残差和
驻点条件，记录实际有效位数。仅凭残差小不能界定解误差。数组布局、
数值库和硬件均可影响比较。独立进程运行，新建可信档案。

guide_cube_exact 仅适用于 guide_foundation 的 10 mm 立方体。坐标除以
h = 10 mm，E = 1 GPa、泊松比零、Gh/E = 1，以 Eh/720 为单位整数装配。
各四面体行列式绝对值为一，按精确体矩 (1+δᵢⱼ)/120 积分仿射梯度乘积，
面积分用重心坐标阶乘公式。用竖向 (2−z/h) μm、横向零位移和二次单元
边节点承担均匀牵引核对整体平衡。报告实际存储和精确非零数、遗漏、
额外项及浮点矩阵相对整数参考的差异，保留所有项。

### Which rounding term moves the solid? / 哪一项舍入移动了实体？

```python
from fractions import Fraction as Q
from os_physics.elastic_roundoff import decompose
out = decompose([[3]], [Q(3,10)], [[3.]], [.3], [.1])
print(out["displacement_terms_m"], out["error_m"])
```

For a small **linear** reduced system supply an independent symmetric
positive definite reference A,b, the stored K,f and computed displacement u,
all on identical free coordinates after imposing all constraints. Use N/m,
N and m. Pass dense rows. Numeric values are taken exactly as supplied,
so use Fraction for ideal decimal values. The signed identity is

    A (u − A⁻¹b) = (A − K) u + (f − b) + (K u − f).

The returned force_terms_N label these three vectors stiffness, load,
solve. Apply the same rational elimination to all three for
displacement_terms_m. Their signed sum error_m is computed minus
reference. The split uses the computed displacement for the stiffness
term, includes any input rounding in the supplied differences and can
show cancellation. It cannot identify modeling errors or certify that
the stored system itself is well posed. Dense rational cost limits size.

Run python -m benchmarks.guide_cube_exact for the example. The reference
uses exact decimal units, with reference stiffness in units Eh/720,
force in 1/144 N and displacement in 0.5 μm. Check every signed sum
against the exact difference from the affine reference before formatting
maxima as floats. On two numerical stacks the largest displacement error
was 2.80 and 4.62 × 10⁻²¹ m respectively. The largest absolute solve
contribution on the first stack, 3.29 × 10⁻²¹ m, exceeds the total.

对小型线性系统提供独立的对称正定参考 A,b、存储值 K,f 和算得位移 u。
均用施加全部约束后的相同自由坐标，单位分别为 N/m、N、m。按稠密行
传入，精确采用输入值，理想十进制量请用 Fraction。上式三项分别对应
force_terms_N 中的刚度、载荷和求解贡献。以相同有理消元求各自位移
displacement_terms_m，带符号和 error_m 为计算减参考。刚度项按计算
位移评估，输入舍入含在各项差异内，贡献可抵消。不能据此认定存储系统
适定或排除模型误差。稠密有理运算仅宜小规模。

上述立方体命令按精确十进制单位，以 Eh/720、1/144 N 和 0.5 μm 分别
表示参考刚度、力与位移。逐项核对带符号和与仿射解析位移误差完全相等，
最后将各最大值转为浮点。两套环境最大位移误差约为 2.80 和 4.62
× 10⁻²¹ m。第一套的求解贡献最大幅值 3.29 × 10⁻²¹ m，大于总误差。

### From a depth profile to impulse / 从厚度温度曲线到冲量

```sh
os-physics examples/guide_profile.json --fields thermal,intervals,offset_m
```

```python
import json
from pathlib import Path
from os_physics import solve
case = json.loads(Path("examples/guide_profile.json").read_text())
for n in (3,6,12,24):
    case["initial_profile"]["modes"] = n
    result = solve(case)
    print(n, result["thermal"]["tail_rms"][0], result["intervals"][0]["offset_m"][1])
```

For guide_slab choose either cosine_K or initial_profile. In the latter
case give increasing depths z_m from 0 to W, temperature changes delta_K
from the stress-free state and a positive mode count. Take the continuous
linear spline as the **exact** initial condition. Its mean is conserved.
The solver adds α L n_x times the mean to free_m, so exclude that shift
from free_m. The remaining drive may still include an independent gap
or translation. Insulation applies for positive elapsed times. The initial
spline need not have zero end slopes.

In z/W coordinates let V be the total variation of the slope including
jumps from and to zero at the ends. Integrate by parts once to compute
the cosine coefficients segment by segment. A second integration gives
|Aₙ| ≤ 2 V/(nπ)². Orthogonality and the integral bound on ∑_{n>N} n⁻⁴
give initial tail RMS ≤ V √(2/3)/(π² N^(3/2)). Over an interval [a,a+h]
from startup multiply by

    |α| exp(−λ a) √[(1 − exp(−2λh))/(2λh)]

using the slowest omitted decay rate λ = D ((N+1)π/W)². Add this strain
allowance to the retained space and time errors. spectrum in
os_physics.guide_slab also returns the mean and coefficients separately.

The synthetic mean adds 1.212 nm. At three modes the first interval
z offset [−390.49,+8.68] μm remains unresolved. At six it is
[−348.97,−25.50] μm. At twelve the last interval gives [+101.22,+239.25]
μm and the full record [−3.06,+182.70] μm still straddles zero.
This includes omitted diffusion modes but no sensor, profile or material
uncertainty and no roundoff allowance.

guide_slab 可选 cosine_K 或 initial_profile。后者给出从 0 递增到 W 的
深度 z_m、相对无应力状态的温差 delta_K 及正整数模态数 modes。
以连续分段线性曲线为精确初值，均温守恒。程序将均温乘 α L n_x 加到
free_m，勿重复计入，可另含间隙或独立平移。起始后绝热，初值端部
斜率可非零。

按 z/W 坐标取斜率总变差 V，含两端与零斜率间的跳跃。分部积分一次
逐段计算余弦系数，再一次得 |Aₙ| ≤ 2 V/(nπ)²。由正交性和四次倒数
尾和的积分上界，初温尾部均方根不超过 V √(2/3)/(π² N^(3/2))。
起始后 [a,a+h] 段按最慢遗漏衰减率 λ = D ((N+1)π/W)² 乘上式因子，
加到保留项的时空应变误差限。可单独调用 spectrum 取得均温与系数。

合成例均温增加法向自由运动 1.212 nm。三模态首段 z 偏移
[−390.49,+8.68] μm 未决，六模态得 [−348.97,−25.50] μm。十二模态
末段得 [+101.22,+239.25] μm，全程 [−3.06,+182.70] μm 仍跨零。
计入热扩散遗漏模态，未计传感器、初始曲线、材料不确定性与浮点误差。

### What must be known between depths? / 深度采样点之间需要哪些依据？

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_profile.json").read_text())
for e in (2.e-5,1.e-4):
    uncertainty = dict(node_K=[e]*3, curvature_K_m2=[2.,20.])
    for mean in (None,1.e-5):
        if mean is not None:
            uncertainty["mean_K"] = mean
        result = solve(dict(case, profile_error=uncertainty,
                            diffusivity_range_m2_s=[.95e-5,1.05e-5]))
        print(e, mean, result["intervals"][0]["offset_m"][1], result["offset_m"][1])
```

For an initial_profile spline, profile_error can cover different true
initial temperatures. Give absolute errors node_K at each depth and
bounds curvature_K_m2 on the magnitude of the second spatial derivative
between adjacent depths. All bounds must come from outside this calculation.
On a gap of length h with nodal bounds a,b and curvature bound M, use
the local error envelope (1−x)a + xb + M h² x(1−x)/2, 0 ≤ x ≤ 1.
Integrate it and its square to bound the absolute mean error m and
initial RMS error r. Optionally limit m further with mean_K from an
independent estimate relative to the initial spline mean. If c is the
RMS decay factor for the first nonconstant mode on a time step,
the temperature RMS error is at most √(m² + c²(r²−m²)).
Thus diffusion does not erase a possible uniform bias.

For either input form, diffusivity_range_m2_s can specify a positive
interval containing the nominal constant diffusivity. Use the lowest
diffusivity for unknown modes. For the retained modes, on each side
of nominal the absolute exponential difference is largest at the range
endpoint. For rates a < b it peaks at log(b/a)/(b−a), clipped to the
time step. Combine by spatial orthogonality, take the larger endpoint
bound and convert to axial strain with |α|. All RMS fields in thermal
except initial_tail_rms_K are strain quantities.

In the synthetic run at ±5% diffusivity, the first z offset remains
negative [−365.56,−12.23] μm at 20 μK nodal uncertainty. At 100 μK
it spans [−399.99,+16.69] μm. Adding the separate 10 μK mean bound in
that case reduces the full record to [−29.80,+211.10] μm, still unresolved.

对 initial_profile 样条可加 profile_error，按深度给出各点绝对误差
node_K 和相邻点间二阶空间导数绝对上界 curvature_K_m2。上界均须
另有依据。间距 h、端点误差 a,b 和曲率界 M 时，局部误差包络为
(1−x)a + xb + M h² x(1−x)/2，0 ≤ x ≤ 1。积分该式及其平方，得平均
偏差绝对上界 m 和初始均方根上界 r。可用相对初始样条均值的独立估计
mean_K 进一步限制 m。设 c 为第一非常数模态在时间段的均方根衰减因子，
则温度误差均方根不超过 √(m² + c²(r²−m²))，扩散无法消除均匀偏差。

两种输入均可用 diffusivity_range_m2_s 指定包含标称常扩散率的正区间。
未知模态用最低扩散率。保留模态的指数差绝对值在标称值两侧分别取区间
端点，按两衰减率 a < b 的峰值时刻 log(b/a)/(b−a) 截至本时段。
空间正交合并后取两端上界较大者，乘 |α| 转成应变。thermal 中除
initial_tail_rms_K 外的均方根均为应变量。

合成例扩散率 ±5% 时，节点误差 20 μK 得首段 z 偏移 [−365.56,−12.23] μm，
100 μK 时为 [−399.99,+16.69] μm。后者再加独立 10 μK 平均偏差界，
全程收窄至 [−29.80,+211.10] μm，仍未决。

### Can roundoff change the loaded side? / 舍入能改变承压侧吗？

```python
from fractions import Fraction as Q
from os_physics.stop_exact import project, readout
p = project([[0,0,z] for z in (-3,-35,-3,-3,-3,-3)], [0,0,1], [0]*6)
print(readout(Q(1,2), p, Q(1,64), [-Q(1,4),Q(3,4),-Q(1,4)], depth=3))
```

For small diagnostic traces supply displacements and gaps in metres at vertices
0,1,2 then edge midpoints 01,12,20. The normal must have exactly unit length.
Projection subtracts the supplied gap. A positive result closes the stop.
Supply area in m², stiffness density in N/m³ and three signed vertex arms in
metres. The result encloses area with strictly positive penetration, integrated
compression and its moment with a linearly varying arm. All operations retain
rational values including the exact bits of float inputs. In the unit right
triangle example, pressure is the positive part of 1/64−(x−1/4)². Six open
nodes hide 3/16 m² of contact, 1/512 N and −1/122880 N m.

Subdivide mixed Bernstein triangles into four up to depth. A nonzero
nonnegative polynomial is positive almost everywhere. On mixed leaves,
bound mean positive penetration below by the positive part of the coefficient
mean and above by the mean of positive parts. Integrate the signed quadratic
times the arm exactly, then bound the missing negative-part correction by
the arm extrema times the allowed mass. These are prescribed traces without
mechanical feedback.

Run `python -Werror -m benchmarks.guide_cube_exact`. On the original cube
place virtual 10¹¹ N/m³ probes at analytic tangency on z=10 mm and x=10 mm,
closing toward +z and +x respectively. Arms are x−5 mm and z−5 mm.
Accumulate displacement errors in order stiffness, load, solve before
applying the nonlinear readout. Only the last row gives the computed field.
Intermediate splits depend on order. Display floats are rounded.

对小规模诊断，按顶点 0,1,2 及边中点 01,12,20 给定位移和间隙（米）。
法向须严格为单位向量，法向位移减间隙为正则承压。另给面积（平方米）、
刚度密度（牛每立方米）及三个顶点带符号力臂（米）。有理数保留浮点实值，
输出严格正压面积、压力合力及线性力臂下的矩界。单位直角三角形上例
压力为 1/64−(x−1/4)² 的正部，六节点均开，实际承压面积 3/16 平方米，
合力 1/512 牛，矩 −1/122880 牛米。

对 Bernstein 系数异号的三角形逐层四分至 depth。非零非负多项式几乎
处处正。异号末片按系数均值的正部与各正部的均值夹住平均压入量。
精确积分带符号场乘力臂，用力臂极值及负部积分范围限制修正项。
探头仅单向读取，未反馈至力学解。

上述立方体命令在 z=10 mm 和 x=10 mm 面各放 10¹¹ N/m³ 的虚拟探头，
以解析解为恰好擦触，沿 +z 和 +x 闭合，力臂分别为 x−5 mm 和 z−5 mm。
按刚度、载荷、求解顺序累加位移差，再求非线性读数。中间结果依赖顺序，
仅末行对应计算场，浮点显示有舍入。

### Joint thermal strain error / 时空联合热应变误差

```python
import json
from pathlib import Path
from os_physics import solve
case = json.loads(Path("examples/guide_profile.json").read_text())
for p in (4,5,6):
    out = solve(dict(case, degree=p, joint=True))
    print(p, out["thermal"]["joint_rms"], out["offset_m"][1])
```

Set joint=True on guide_slab or projection to integrate the retained
strain error over depth and time together. The default retains the
separate estimates above. Let x be fractional depth, u be fractional
time over one step, and a,b the endpoint slopes in x. For each mode
write B for its starting strain amplitude, r for its decay rate times
step duration and w for the integral of (x−1/2) cos(nπx), equal to
−2/(nπ)² for odd n and zero otherwise. Define E(r) and J(r) as integrals
of exp(−ru) and u exp(−ru) on [0,1]. The squared error joint_rms² is

    (a²+ab+b²)/36 + ∑ [ B² E(2r)/2 − 2wB (a E(r)+(b−a) J(r)) ].

This expression retains cross terms with the surrogate. The cosine modes
are mutually orthogonal in depth. Use 50 decimal digits in the integral
to limit cancellation, with binary64 input amplitudes, slopes and rates.
This is not a floating-point certificate. Add any profile, diffusivity
and omitted-mode allowances to joint_rms before passing to contact.

For this nominal synthetic spline, full-record z offsets in µm at degrees
4,5,6 are about [−31.72,208.43], [4.55,174.33], [21.41,157.12].
The original split estimate at five still straddles zero. With 20 µK
nodal uncertainty, the above curvature bounds and ±5% diffusivity, even
the joint estimate at five gives [−21.71,202.51] µm.

guide_slab 或 projection 设 joint=True 可对保留模态作时空联合积分。
默认仍用上文分开估计。x、u 为深度和步内时间的归一化坐标，a,b 为
两端按 x 的斜率。B 为单模态步初应变幅值，r 为衰减率乘步长。
(x−1/2) cos(nπx) 积分 w 对奇次为 −2/(nπ)²，偶次为零。
E(r)、J(r) 分别为 exp(−ru)、u exp(−ru) 在单位区间的积分。
利用余弦正交及与替代场的交叉项得到上式。积分用 50 位十进制精度
减少消减，幅值、斜率和衰减率仍为双精度，未认证浮点。另加初温、
扩散率和遗漏模态误差后传给接触求解。

合成样条标称全程 z 偏移（微米），四、五、六次依次约
[−31.72,208.43]、[4.55,174.33]、[21.41,157.12]。
原五次分开估计仍跨零。加入 20 微开节点误差、上文曲率界与 ±5%
扩散率后，五次联合估计也跨零，约 [−21.71,202.51] 微米。

### Half-strip continuum estimate / 半片导向连续体估计

```python
import json
from pathlib import Path
from os_physics import solve
case = json.loads(Path("examples/guide_strip.json").read_text())
for band, edge in (([0,.005],[0,.00025]), ([.005,.01],[.00025,0])):
    for error in (None, edge):
        out = solve(dict(case, degree=5, continuum=True,
                         guide_z_m=band, guide_edge_error_m=error))
        print(out["offset_m"], out["continuum"])
```

For degree ≥ 3, continuum=True adds a separate continuum estimate inside
the same time window. Top-level results, including the detached end test,
remain fixed-degree diagnostics. No claim is made beyond the window.

Use the actual finite strip displacement trial throughout the volume.
For a pixel with mean penetration D choose a static pressure q=K max(D,0)
only if the whole pixel lies inside the common guide core or n_y=0.
Set q=0 elsewhere. Keep slack max(−D,0) everywhere. With A the retained
value (D if allowed, min(D,0) elsewhere), e=d−A in the pressure inequality
above, so the squared error includes pixel variance plus the integral of
(D−A)². Chord interpolation in squared time preserves all trial constraints.

Choose zero end shear. Require xy stress correction modes to vanish at
x=L and balance transverse contact locally by guide reaction n_y q.
The xx base stress remains applied traction minus n_x q, constant in x.
Use the previous orthogonal correction and add to R

    ∫cover (G slip + n_y q)²/G,    slip = u_y(L) − prescribed backing.

G is guide stiffness density. Integration over the cover adds only
nonnegative squares beyond the actual strip. covered_columns counts
whole core columns. max_bulk_J and max_guide_J are separate knot maxima
of the bulk and guide terms. For a positive impulse lower bound, let
F,M be the center impulse and centered moment, and B the impulse radius.
At the true offset c, testing against arm−c gives
(M−cF)² ≤ B²(W²/12+c²). Intersect the roots' interval with the face.

At degree five the synthetic lower strip gives 0.0790–0.3631 N s,
with z sign unresolved. The upper strip gives about +49 to +3819 µm,
but ±0.25 mm uncertainty at the inner edge gives −60 to +4276 µm.
The nominal upper strip at degree four also straddles zero. The bounds
exclude roundoff and assume the stated material and contact laws.

取三次及以上、continuum=True 时，同一时窗另给连续体估计。顶层含端点
脱开检查仍限固定位移次数。未推断窗外行为。

取有限条带的全体积试位移。像格完全在公共支承核心内或 n_y=0 时，
按平均穿透 D 取静力压力 q=K max(D,0)，其余取零。各格余隙仍为
max(−D,0)。允许承压处 A=D，其余 A=min(D,0)。压力不等式中 e=d−A，
故误差平方含格内方差与 (D−A)² 积分。按时间平方弦线插值保持试场条件。

取端面剪力为零，xy 应力修正在 x=L 为零。导向反力 n_y q 就地平衡横向
接触。xx 基准应力沿 x 不变，为外加牵引减 n_x q。用前述正交修正，
另给 R 加上式。G 为导向刚度密度，slip 为试位移减背衬位移，积分覆盖
所有可能条带，多计部分非负。covered_columns 为完全落在核心的列数。
max_bulk_J、max_guide_J 分列实体及导向残差能量项的节点最大值。
若冲量下界为正，按中心冲量 F、中心矩 M、冲量半径 B，对力臂减实际偏移 c
作估计，解上述二次不等式，与面内范围相交。

五次合成下半片冲量约 0.0790–0.3631 牛秒，z 方向未决。上半片约
+49 至 +3819 微米，内缘有 ±0.25 毫米误差时约 −60 至 +4276 微米。
四次标称上半片也跨零。未计舍入，限所设材料和接触定律。

### Split sensor or pressure moment? / 分区探头与压力矩

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_strip.json").read_text())
for p in (4,5):
    for err in (None,[.00025,0]):
        row = solve(dict(case, degree=p, pixels=32, guide_z_m=[.005,.01],
                         guide_edge_error_m=err, continuum=True,
                         readouts={"split":[[-1]*16+[1]*16]*32}))
        print(row["continuum"]["observations"])
```

With continuum=True, readouts maps channel names to dimensionless pixel
gains, rows increasing in y, columns increasing in z. Each gain is constant
over its square pixel. The reported weighted impulse integrates pressure
times gain over the face and the window. A signed channel can measure
imbalance without estimating the two halves independently. Empty {}
requests only force and moments with the same added constraints.

On a time panel, keep the nonnegative term K ∫ P h on the left of the
pressure inequality. Let C=q+K e/2, and R² bound the panel mean of
∫[(P−C)²+K P h]. In each pixel let c and v be the time and area means
of C and observation weight w. Let b be half K times the smaller endpoint
slack. For either signed w, every λ>0 gives

    2λ mean ∫ w(P−C) ≤ R² + λ² ∫ w² − ∑ area [a²−max(0,a−b)²],
    a = c + λ v.

Separate pixel-panel means from deviations in the square. Maximizing over
the nonnegative mean of P gives max(0,a−b), while deviations are free.
Use the exact squared norm including within-pixel arm variation for moments.
Try the unconstrained ball scale R/‖w‖ and five successive doublings.
Keep the tighter result including the original ball. No optimality claim.

With the upper support and a ±0.25 mm inner-edge error, at degree five
the synthetic upper-minus-lower impulse is about [0.00063,0.24268] N s.
The z moment still straddles zero. Degree four leaves the split unresolved.
Without edge error both are positive even at four in this estimate.
No sensor calibration, timing or feedback is assumed.

在 continuum=True 下，readouts 按通道给出无量纲增益矩阵。行沿 y、列沿 z
递增，各方格内常值。对压力乘增益作全窗面分，输出加权冲量。带符号通道
可直接估计两半之差。空对象 {} 仅请求同样约束下的冲量和矩。

保留压力不等式左边非负项 K ∫ P h。令 C=q+K e/2，R² 为段内
∫[(P−C)²+K P h] 时间平均上界。逐格取 C 和观测权重 w 的时空均值 c 和 v，
b 为较小端点余隙乘 K/2。上式对两种权重方向及任意正 λ 成立。将格段均值
与波动正交分离，压力均值非负，极值点为 max(0,a−b)，波动不加限制。
矩使用含格内力臂变化的平方范数。取 R/‖w‖ 及连续五次加倍值，与原压力球
择紧，不宣称最优。

上半片内缘误差 ±0.25 毫米，五次合成上下半区冲量差约 [0.00063,0.24268]
牛秒，z 矩仍跨零。四次差值也未决。无边缘误差时四次二者均正。
未含传感器标定、时序及反馈误差。

### Where is the sensor split? / 探头分界在哪里？

```sh
os-physics examples/guide_split.json --fields continuum/observations/weighted_impulse_N_s
```

A readout may instead give axis (y or z), a split_m interval measured
from coordinate zero and two signed gain intervals low_gain and high_gain.
Use the former below the split and the latter above. All intervals include
their endpoints. This stationary readout does not change the mechanics.

Pressure is nonnegative. Take the two lower gains together for a lower
bound and the two upper gains for an upper bound. At fixed gains, moving
the split changes the signal by the gain difference times the impulse
in the swept strip. Its sign fixes which endpoint to use. Use the exact
pixel fractions at that endpoint. The gain variance within a pixel cut
at fraction f is f(1−f) times the squared gain difference. Include it in
the norm and integrate the smooth part of C against the split using
Legendre primitives. Rounding to the nearest column would lose the
position dependence inside the pixel.

In the synthetic upper strip case with ±0.25 mm guide edge uncertainty,
a split at 5 mm ±10 µm gives approximately [0.00019,0.24311] N s.
At ±50 µm the lower estimate becomes −0.00132 N s. At a fixed 5 mm
and independent ±0.5% gains it is −0.00055 N s. These unresolved
cases do not establish reversal. No data from an actual sensor.

每个通道也可给轴 axis（y 或 z）、从坐标零点量起的分界闭区间 split_m，
以及较低和较高坐标侧的带符号增益闭区间 low_gain、high_gain。
固定观测不影响力学。压力非负，取两增益下端求下界、上端求上界。
固定增益时，移动分界的读数变化为增益差乘扫过区域的冲量，按符号取端点。
按实际切割比例 f 算格均值，格内增益方差为 f(1−f) 乘增益差平方，计入
范数。C 的平滑部分用勒让德原函数积分，避免按整列舍入丢失格内位置影响。

合成上半片导向内缘误差 ±0.25 毫米时，分界在 5 毫米 ±10 微米给约
[0.00019,0.24311] 牛秒。±50 微米时下界约 −0.00132 牛秒。固定分界
5 毫米、两侧各 ±0.5% 增益时下界约 −0.00055 牛秒。未决不能说明
确有反向，未用实际探头数据。

### Grazing and multiple crossings / 擦触与多次过零

```python
from fractions import Fraction as Q
from os_physics.stop_exact import exposure
print(exposure(1,1,[-Q(3,32)]*6,[Q(3,32)]*6,1,[-1]*3,
               velocities_m_s=[[Q(11,16)]*6]*2,gain=[0,2],time_depth=2))
```

Use a prescribed P2 trace with endpoint penetrations (m) on a time
interval of positive duration (s). Time variation is linear by default.
Supply two rows of six endpoint velocities (m/s) to select cubic Hermite
interpolation. The example gives (t−1/4)(t−1/2)(t−3/4) m in SI units.
A linearly interpolated nonnegative gain multiplies both pressure
integrals, without normalization. The area-time of strictly positive
penetration remains unweighted. The interface reports rational intervals
for m² s, N s and N m s. It assumes the entire prescribed history.

Convert to tensor Bernstein controls on the triangle and interval.
Subdivide mixed signs up to depth spatial cuts and time_depth temporal
halvings per path. Bound the weighted positive part below by the positive
part of the weighted integral and above by integrating positive controls.
Time basis i of degree n−1 has integral 1/n and centroid (i+1)/(n+1),
so the linear gain needs no time quadrature. Use the signed moment and
arm extrema as for the static probe. No root separation is needed.

Run `python -Werror -m benchmarks.guide_cube_grazing`. Subtract a virtual
gap 2×10⁻²¹(2t/0.1−1)² m on the x=10 mm side over 0.1 s. This artificial
scale probes numerical sensitivity. The analytic displacement gives zero
impulse. With NumPy 2.2.4 and SciPy 1.15.3, wheels and system libraries
gave disjoint intervals of about [3.286,4.009] and [5.947,6.303] ×10⁻¹⁷
N s. No physical probe accuracy or change in true contact is implied.

给定一个二次三角面在正时长（秒）两端的穿透（米）。默认时间线性，
给两行各六个端点速度（米每秒）则用三次 Hermite 插值。上例在 SI 下为
(t−1/4)(t−1/2)(t−3/4) 米。线性非负增益乘在压力的冲量与矩积分中，
不归一化。严格正穿透的面积时间积不加权。有理区间单位分别为平方米秒、
牛秒及牛米秒，假定整个插值历程成立。

在三角形乘时间段上转为张量 Bernstein 系数。异号时每条路径最多做
depth 次空间细分和 time_depth 次时间二分。加权积分正部和正系数积分
夹住正部加权积分。n−1 次时间基 i 的积分为 1/n，重心为 (i+1)/(n+1)，
线性增益无需时间求积。沿用静态矩与力臂极值，无需分离各根。

上面的立方体命令在 0.1 秒内于 x=10 毫米侧面减去虚拟间隙
2×10⁻²¹(2t/0.1−1)² 米，仅作数值灵敏度检查。解析位移给零冲量。
NumPy 2.2.4、SciPy 1.15.3 的 wheel 与系统库分别得约 [3.286,4.009]
和 [5.947,6.303] ×10⁻¹⁷ 牛秒，互不重叠。不能推出真实接触变化或仪器精度。

### Different exposure kernels / 两侧曝光核不同

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_split.json").read_text())
def shutter(t):
    return [[t-.15,1],[t+.15,1]]
channels = {str(t):dict(case["readouts"]["narrow"],
                        low_shutter=shutter(0), high_shutter=shutter(t))
            for t in (0,.025,.05)}
out = solve(dict(case, readouts=channels, guide_edge_error_m=None))
print(out["continuum"]["observations"]["weighted_impulse_N_s"])
```

For low_gain ≤ 0 ≤ high_gain, supply both low_shutter and high_shutter.
Each table has increasing [time_s, nonnegative dimensionless response]
rows inside the window. Interpolate linearly, with zero response outside
its first and last times. Gains multiply the responses directly. Equal
duration alone does not guarantee equal integrated weight.

The quasistatic pressure is even in time. On each positive half-panel
fold a response g into (g(t)+g(−t))/2. Split at every absolute knot time.
Two Gauss points on each piece integrate the folded weight, its product
with the interpolation fraction in t² and its square. Use the first in
the pixel-panel means, the first two for the trial center and the third
for the squared norm. The two detector regions have disjoint interiors.
The split extremum argument still holds because the two responses carry
opposite signs throughout. The bound does not apply to history-dependent
contact or dynamic loading.

The nominal upper guide with ±10 µm split error gives lower estimates
+0.004015, +0.002460 and −0.000125 N s at 0, 25 and 50 ms high-side
delay. The last sign is unresolved. An independent uniform check in
test_guide_shutter uses full backing and a split at 4.1 mm. Synchronous
full-window difference is positive. Expose the low half at [−.12,.09] s
and the high half at [.26,.47] s and it becomes negative, since pressure
is proportional to max(0,1−16t²). No experimental timing is assumed.

当 low_gain ≤ 0 ≤ high_gain，可同时给 low_shutter 与 high_shutter。
各表按时间递增给出 [秒,非负无量纲响应]，位于观测窗内。表内线性插值，
表外响应为零。增益直接乘响应，时长相同不保证权重积分相同。

准静态压力为时间偶函数，取正半窗折叠响应 (g(t)+g(−t))/2。按时刻绝对值
切分，逐段两点高斯积分折叠响应、它乘时间平方插值比例及其平方。
第一项用于格段均值，前两项求试场中心，第三项求权重平方范数。两侧
测区内部不重叠，且响应始终异号或为零，分界极值仍取端点。不能用于
有历史效应的接触或动力载荷。

标称上半片、分界误差 ±10 微米，高侧延迟 0、25、50 毫秒时冲量差下界
约 +0.004015、+0.002460、−0.000125 牛秒。末项方向未决。
test_guide_shutter 的独立整片均压例在 4.1 毫米分界，全窗同步差为正。
低侧取 [−.12,.09] 秒、高侧取 [.26,.47] 秒则为负，因为压力正比于
max(0,1−16t²)。未使用实验时序。

### Local backing uncertainty / 局部背衬不确定性

```python
import json
from pathlib import Path
from os_physics import solve
case = json.loads(Path("examples/guide_split.json").read_text())
for spatial, rms in ((False,0), (True,0), (True,1e-12)):
    err = dict(range_N_m3=[4.5e14,5.5e14], spatial=spatial, motion_rms_m=rms)
    out = solve(dict(case, backing_error=err))["continuum"]
    print(out["max_guide_J"], out["observations"]["weighted_impulse_N_s"]["narrow"])
```

For continuum=True, backing_error can give a positive guide stiffness
interval [l,u] containing guide_N_m3. By default a single value applies
across the strip. Use spatial=True for unknown local variation within
the interval. motion_rms_m bounds the spatial RMS error in prescribed
transverse backing motion over the actual supported area. Omitted
uncertainties are zero. These fields and the support mask are fixed
throughout the experiment. The top-level fixed-degree calculation
continues to use nominal stiffness and nominal backing motion.

Let s be nominal slip, r the static restoring traction, and integrate
over the entire support cover of area A. For constant G, maximize the
convex integral of Gs²+2sr+r²/G over the endpoints. For varying G, take
the endpoint maximum pointwise. Its mean-of-endpoints part integrates
directly. Bound its remaining term by

    (u−l)/2 ∫ |s²−r²/(lu)| ≤ (u−l)/2 ‖s−r/√(lu)‖ ‖s+r/√(lu)‖.

Also retain the separate upper coefficients u and 1/l if tighter.
For motion RMS error d add d√(uA) to the resulting residual norm
before squaring. The construction covers unresolved variations within
pixels. No spatial statistics are needed.

For the synthetic narrow split, ±10% guide stiffness changes the lower
estimate from +0.000189 to about −0.000359 N s for constant stiffness,
−0.000444 N s with local variation and −0.000841 N s after adding
1 pm RMS motion error. All three are unresolved. These are sensitivity
assumptions, without measured backing tolerances.

连续体分支可在 backing_error 中给包含标称导向刚度的正区间 [l,u]。
默认全片取同一值，spatial=True 允许各处在区间内变化。motion_rms_m
为实际支承区内背衬横向位移的空间均方根误差上界。未指定的误差取零，
这些场和支承位置全程固定。顶层有限次数仍用标称刚度和背衬位移。

设 s 为标称滑移，r 为静力反力密度，在面积 A 的覆盖区上积分。
常刚度 G 时最大化 Gs²+2sr+r²/G 的积分，按凸性取端点。局部变化时逐点
取端点较大者，先积两端均值，再用上式估计绝对差的一半。另保留分别取
上界系数 u 和 1/l 的估计并择紧。位移均方根误差 d 给残差范数增加
d√(uA)，再平方。适用于像格内未分辨变化，无需空间统计假设。

合成窄分界例，±10% 导向刚度使下界由 +0.000189 牛秒降至常刚度约
−0.000359、局部变化 −0.000444、另加 1 皮米位移均方根误差 −0.000841
牛秒，三者均未决。仅为灵敏度假设，未测定背衬公差。

### Heat along both transverse axes / 双横向热扩散

[guide_section](guide_section.md) transfers a bilinear initial temperature
grid with two diffusivities to the continuum guide model. 双线性初温网格、
两个方向的扩散率与混合模态误差可传给连续体导向模型。

### Does integration explain the stack difference? / 积分能解释跨栈差异吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=$(mktemp -d)
"$W" -Werror -m benchmarks.guide_rounding examples/stop_guide_path.json --save "$d/w.npz"
"$W" -Werror -m benchmarks.guide_path_integral
for bits in 128 160; do
  "$C" -Werror -m benchmarks.guide_path_integral --compare "$d/w.npz" --bits "$bits"
done
```

Use wheel and system interpreters W and C at one source revision.
os_physics.guide_integral.integrate accepts one path of snapshot tuples
(pixel mean grid, force and two centered moments, residual compliance,
integrated subpixel variance). It reconstructs interpolation weights from
the supplied times and curvature. At each strict sign crossing, integrate
the product of positive and negative parts of the **endpoint** fields
after interpolation. For local curvature β the cross coefficient is
1/6−β²/30. There is no same-knot contribution. One contact stiffness and
no extra axial strain allowance apply.

All stored inputs enter as rational values. Bound each square root by
integer square root on the requested binary grid. Each reported endpoint
of impulse, moment and offset gets its own pair of rational bounds.
An offset requires a provably positive lower impulse. delta in the
benchmark means native minus this reconstruction, rounded for display.
It includes time and readout arithmetic but excludes errors in the
snapshot inputs. For two corresponding paths attribute_impulse divides
each change in squared panel radius by the sum of the two radii. Signed
terms add to the change in total radius before clipping.

With NumPy 2.2.4 and SciPy 1.15.3 the original synthetic path had 2048
strict pixel crossings on each stack and no sign changes between stacks.
C minus W in the reconstructed center was +1.1144×10⁻¹⁵ N s. Contributions
to radius change in N s were −2.4162×10⁻¹⁵ from compliance, −1.0305×10⁻¹⁴
from variance and +5.1586×10⁻¹⁸ from switching. Native impulse endpoint
differences from their own reconstruction were below 6×10⁻¹⁷ N s.

同一源码版本下 W、C 为 wheel 与系统解释器。integrate 接收单条路径，
每个快照给像格穿透均值、合力和两中心矩、残差柔度项及格内方差积分。
根据时刻和曲率重建插值。严格换号格的两端正负部先分别插值再积乘积，
交叉系数为 1/6−β²/30，同一节点乘积为零。仅适用于单一接触刚度且
没有额外轴向应变误差的情况。

按实际存储值转有理数，逐项用整数平方根给指定二进制精度下的界。
冲量、矩及偏移各端点分别给有理上下界。偏移要求冲量下界严格为正。
基准中 delta 为原生结果减该复算，显示时舍入。只含时间与读出运算，
不含快照本身误差。两次对应复算间，attribute_impulse 将各段半径平方
分项之差除以两半径之和，带符号相加得截断前总半径变化。

NumPy 2.2.4 和 SciPy 1.15.3 原合成路径两栈各有 2048 次像格严格换号，
跨栈无换号。C 减 W 的重建中心差 +1.1144×10⁻¹⁵ 牛秒，半径变化分项为
柔度 −2.4162×10⁻¹⁵、方差 −1.0305×10⁻¹⁴、换号 +5.1586×10⁻¹⁸ 牛秒。
各栈原生冲量端点与自身重建值之差均低于 6×10⁻¹⁷ 牛秒。

### A rigid translation should not change variance / 整体平移不应改变格内方差

The preceding path audit describes d18fd924bb895ec69b278f1c92902579dc624dbf
before the correction below. Run this synthetic snapshot test in either
checkout. It isolates integration, without requiring the supplied trial
displacement to solve an equilibrium problem.

```python
from dataclasses import replace
import numpy as np
from benchmarks.stop_ritz import MODEL
from os_physics._guide_stress import snapshot, space
for p in (3,4):
    m = replace(MODEL, peak=1e-6)
    x, scale, remainder = space(p,m)
    end = np.zeros((p+1,p+1))
    end[:2,:2] = m.peak
    row = snapshot(p,x,scale,remainder,32,1e-15,0.,0.,np.zeros((3,(p+1)**3)),
                   end.ravel(),0.,m)
    print(p, row[3], (m.width*m.ny*1e-15/32)**2/12)
```

Subtracting the integral of squared pixel means from the integral
of squared penetration lost a small positive difference. With NumPy
2.6.0 and SciPy 1.18.1 the old method returned 2.465×10⁻³¹ m⁴ at
degree three and zero at four. The analytic value is 5.20833×10⁻³⁹ m⁴
at both degrees.

Remove the uniform offset analytically in the **variance calculation
only**. The two endpoint basis functions sum to one, so subtract a
common value from the four corner coefficients before evaluation.
Preserve gradients, interior modes, actual means and switching tests.
Let P_y,P_z be one-axis pixel averaging. Sum the two squared norms in

    I − P_y P_z = (I − P_y) + P_y(I − P_z).

They are orthogonal. Evaluate local deviations at mapped Gauss points
and use a full QR factor to preserve their norm in a smaller array.
For pixel pressure q and its polynomial projection p, compute the
projection tail as the squared norm of q−P_y P_z p plus the within-pixel
variance of p. This also avoids subtracting two nearly equal energies.
Both formulas apply to guide_strip as well. They do not certify floating
arithmetic or correct errors in the mechanical trial.

Re-running the path audit on the corrected code gave C minus W radius
contributions −1.169×10⁻¹⁷, +4.572×10⁻¹⁸ and +5.159×10⁻¹⁸ N s for
compliance, variance and switching. The center difference remained
+1.114×10⁻¹⁵ N s. Keep previous outputs and compare each revision
against its own saved snapshots.

前节审计对应修正前的 d18fd924bb895ec69b278f1c92902579dc624dbf。
可在两个版本分别运行上段合成快照，单独检验积分，不要求试位移满足平衡。
旧式从穿透平方积分减去格均值平方积分，小量消减。NumPy 2.6.0、
SciPy 1.18.1 下三次得 2.465×10⁻³¹ m⁴，四次得零，两者解析值
均为 5.20833×10⁻³⁹ m⁴。

仅在求方差时解析去掉整体平移。端点两基函数之和为一，故先从四角系数
减同一常量，保留梯度、内部模态、实际格均值及开闭判定。按上式将格内
残差分为两个正交分量，P_y、P_z 为单轴格均值投影。逐格在映射高斯点
求偏差，QR 保留全部方向并缩小计算规模。像格压力 q 及其多项式投影 p
之间的尾项取 q−P_y P_z p 的平方范数加 p 的格内方差。guide_strip 同样
使用。未认证浮点或修正力学试解误差。

修正后 C 减 W 的半径差分项按柔度、方差、换号依次约 −1.169×10⁻¹⁷、
+4.572×10⁻¹⁸、+5.159×10⁻¹⁸ 牛秒。中心值差仍约 +1.114×10⁻¹⁵ 牛秒。
保留原有输出，按各自源码版本保存快照复算。

### End shear beyond the guide / 支承外端面剪力

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_strip.json").read_text())
for band in ([0,.005],[.005,.01],[0,.01]):
    out = solve(dict(case, guide_z_m=band, degree=5, continuum=True,
                     shear_transfer=True))["continuum"]
    print(out["impulse_N_s"],out["shear_transfer"])
```

The optional second continuum estimate needs a whole pixel column
inside the common guide core. Keep the old trial pressure and add
Q = b(y) A(z) on the excluded columns, with b = 4 y(W−y)/W².
Fit nonnegative piecewise constant A to the excluded pixel pressures
in the face L² norm. Spread the z integral of A evenly across whole
core columns as B. The extra guide reaction n_y b B and transverse
contact traction −n_y Q give end shear b t, t = n_y(B−A).

Let F be the integral of t from 0 to z, J the integral of F from z
to W, a = (x/L)^p and I its integral from x to L. The added symmetric
stress has nonzero entries

    xx = I b' t − n_x Q,   xy = a b t,   yz = −a' b F,   zz = −a' b' J.

Its divergence vanishes, F vanishes at both ends and the z-normal
traction is continuous across column interfaces. Project in z with
piecewise Gauss integration, retain the projection remainder and the
original pressure's orthogonal remainder in y. Scale Q, added guide
reaction and added stress together by a fraction in [0,1] minimizing
the nominal squared pressure radius at each time knot. Keep the slack
unchanged. Include Q times slack at knots and all cross products over
each chord. The fractions follow half-window time order from zero.
The additional result covers the same edge and backing errors. Readouts
on the parent object still use the original zero-shear trial.

For the synthetic degree-five example the lower strip impulse lower
estimate rises from 0.0790 to 0.1598 N s. Its z sign remains unresolved.
With a full strip the added pressure is zero. These are continuum
estimates under the stated laws, excluding roundoff.

开启 shear_transfer 及 continuum 可同时保留原估计和新增估计。公共支承
核心至少要容纳一整列像格。在原先舍弃的列上按面积平方误差拟合非负
附加压力 Q，沿 y 取两端为零的抛物线，沿 z 分列常值。沿 z 积分后
均分给核心整列，以附加导向反力平衡横向分量。上式 F、J、I 分别从
0 到 z、从 z 到 W 和从 x 到 L 对 t、F、a 积分。应力对称且散度为零，
各列间 z 向牵引连续。对 z 分段高斯投影，计入投影余项与原像格压力在
y 上的正交余项。各时刻同时缩放附加压力、应力和反力，按标称压力球
半径平方最小选择零到一的比例，按半窗从零起的顺序返回。松弛量不变，
计入与新增压力的端点乘积和弦内交叉项。边缘和背衬误差同原估计。
外层传感器读数仍采用原零剪力试场。

合成五次下半片的冲量下界从 0.0790 提至 0.1598 牛秒，z 方向仍未决。
整片时无额外压力。仅针对指定本构及边界，未计舍入。

### First moments under compression / 受压时的一阶矩

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.guide_face
PYTHONPATH=.:tests python -Werror -m unittest test_guide_face
```

Use os_physics.guide_face.face on a frozen square array of end-trace
Ritz coefficients in metres, y rows, z columns. Specify the two normal
components as stored. axial_shift_m contains the two axial differences
L W times the y and z free strain gradients. Float inputs retain their
binary values. The three returns are exact rational pixel means (m),
the center force and centered y,z moments (N, N m, N m), and integrated
within-pixel variance (m⁴). The benchmark compares two rational time
integrals, native snapshot values minus these recomputed values with the
same stored compliance. Each endpoint delta is bracketed before float
display. This isolates face integration, excluding assembly, solve,
path interpolation and compliance error.

In a synthetic degree-three trace with uniform 1 nm axial displacement,
0.01 m width, 8 cells per side, normal (0.6,0.8), skew 10⁻²⁵ m and
K = 5×10¹² N/m³, summing pressure times arm after projection gave
−1.95×10⁻²⁰ N m along z (NumPy 2.6.0). The exact pressure-ball center
gives +3.30729×10⁻²⁰ N m. At positive mean penetration throughout, the
factor relative to a linear pressure field is 1−1/(2n²) for n cells.
This concerns a trial center, with no inference of a physical sign.

The center field is K(d+|D|)/2, with smooth penetration d and pixel
mean D. Only its odd part contributes to a centered moment. Remove
translation before reflection. When both pixel means are on the same
branch use its slope times the mean of the odd part, otherwise subtract
absolute values directly. The pressure iteration and active test are
unchanged. Near a zero pixel mean its sign can still be uncertain.

os_physics.guide_face.face 按固定端面 Ritz 位移系数（米，y 行 z 列）、
存储法向分量及两轴自由应变梯度乘 L W 所得的轴向位移差，复算格均
穿透量、压力球中心力和两轴一阶矩、格内方差积分，均返回有理数。
浮点输入按实际二进制值解释。上述算例固定柔度项，对原快照和复算
快照分别作有理时间积分，显示前者减后者的各端点差范围。未认证组装、
求解、路径插值和柔度。

合成三次位移 1 nm，宽 0.01 m，每边 8 格，法向 (0.6,0.8)，偏斜
10⁻²⁵ m，刚度 5×10¹² N/m³。原投影后直接求和给 z 向 −1.95×10⁻²⁰
牛米，压力球中心解析值为 +3.30729×10⁻²⁰ 牛米。现先扣平移再取
奇部，同号格利用绝对值函数的斜率，异号格直接作绝对值差。未改
压力迭代和活动判据。格均穿透接近零时仍可能判错支路，试场中心
符号也不能确定实际物理方向。

### From stiffness to pressure center / 从刚度到压力中心

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.guide_ritz_errors
PYTHONPATH=.:tests python -Werror -m unittest test_guide_probe
```

Use os_physics.guide_face.probe(width_m, stiffness_N_m3, means_m) to
evaluate a **passive** square array. Positive pixel means apply constant
pressure, without feeding it back to the displacement. The active pixel
indices are zero-based (y,z), moments in N m use the face center, and
center_m is absent at zero force. All arithmetic is rational. This is
the pixel reaction itself, distinct from the corrected trial center used
in the continuum pressure inequality.

The synthetic cubic coupon has length 1/64 m, width 1/128 m, E = 2³⁶ Pa,
zero Poisson ratio and uniform axial force 1/2 N. The exact extension
2⁻²⁹ m equals the gap. In the second case add a compatible axial gradient
giving 2⁻⁸⁰ m difference across y. With n = 16 cells per side the exact
force is K W² 2⁻⁸⁰ / 8 and y center W(1−1/n²)/3. These tiny inputs
stress the arithmetic only.

Integrate cubic shapes and gradients independently as power polynomials.
On 144 free coordinates verify the analytic field, then cumulatively
add exact elastic_roundoff.decompose displacements from stored stiffness,
projected uniform load, and solve including the final response product.
Recompute all face means exactly at every stage. The ordering matters
after positive-part clipping. Compare the last result with the original
Gauss integration and the updated snapshot, which combines the scalar
gap, drive and axial translation before adding the varying field.
The observed center can be large when a spurious force is tiny. The
updated face step cannot remove perturbations of the trace itself.

os_physics.guide_face.probe 按正格均穿透量施加格内常压，单向读出，
不反作用于试件。活动格从零按 y,z 编号，矩以面中心为基准，单位牛米，
零力无压力中心。全程有理数。与连续体压力不等式中的修正试场中心分开。

合成三次试件长 1/64 米、宽 1/128 米、模量 2³⁶ 帕、泊松比零、均布
轴向合力 1/2 牛。解析伸长 2⁻²⁹ 米恰等于间隙，第二例沿 y 加入相容
轴向梯度，两端位移差 2⁻⁸⁰ 米。每边 16 格，解析合力和中心见上式。
极小输入仅作数值检验。

以幂多项式独立积分形函数和导数，核对 144 自由度的解析解。按刚度、
均布载荷投影、求解含末次响应乘积，逐项累加位移误差，各步有理复算
格均值。取正部后顺序有影响。末步对照原积分和新快照。新算法先合并
间隙、驱动和整体轴向平移，再加空间变化。虚假微力也可能给出很大的
压力中心偏移，面上处理不能消除上游位移误差。

### Order dependence at grazing / 相切时的顺序依赖

The same command also reports contributions. Call
`os_physics.guide_face.probe_changes(W, K, baseline_m, increments_m)`
with a square initial grid of signed mean penetrations and a mapping
from source names to additive grids in metres. It evaluates 2^m subsets
for m sources, so use small source sets. For each source, average entries
and exits, force and first moment changes over every order. A particular
preceding subset of size k has weight k!(m−k−1)!/m!. Subtract exits
from entries for the net count. These averages can be fractional.
If both endpoint forces are positive, the center contribution is
(ΔM − c_initial ΔF)/F_final on each axis. This reconstructs the shift
without dividing by a zero intermediate force. Otherwise it is null.

Freeze the integration residual at the computed trace. Applying this
tiny signed grid first to a perfectly tangent face can activate pixels
even when applying it last changes none. These constructed subsets
attribute a fixed discrepancy. They do not simulate repeated solves
with different assembly or integration methods.

同一命令增加 contributions。输入初始有符号格均穿透量与按来源命名的
增量矩阵（米）。m 项需要枚举 2^m 个子集，适用于少量来源。按所有顺序
平均每项引起的进入、退出、力和一阶矩变化。进入减退出是净格数贡献，
可为分数。首末均有正力时用上式分解中心变化，中间零力也能处理，
否则中心贡献为空。积分残差固定在最终求解位移上，单独加在恰切面上
可能激活格点，即使最后加时未改变活动集。这是冻结误差归因，未将
各子集重新组装求解。

### Which solve stage changes the active count? / 哪个求解环节改变活动格数？

Run the same guide_ritz_errors command. The response bank uses an upper
Cholesky factor. The stored free stiffness R can be slightly asymmetric.
Let H mirror its upper triangle, U be the stored upper factor, X the
unit response columns, p the weights in N, f the assembled load and u
the computed displacement. In os_physics.elastic_roundoff.split_upper_solve
the residual R u − f is the sum of

* triangle — (R − H)u
* factor — (H − UᵀU)u
* columns — UᵀU(Xp) − f
* product — UᵀU(u − Xp)

All these products treat stored entries as exact rationals. The benchmark
checks that repeating the factorization reproduces every response column.
It solves with the exact reference stiffness for each residual and checks
the sum against the original solve term in both force and displacement.
solve_peak_N is the maximum absolute component per term on free coordinates.
solve_stages reports **cumulative** passive reactions starting from load,
in the order above. These are not separate equilibrium solutions.

沿用上例命令。存储刚度 R 可能略不对称，H 由其上三角镜像得到。U 是实际
上三角因子，X 为单位载荷响应列，p 为权重，f 为组装载荷，u 为计算位移。
按上式用有理数分开三角选取、因子重构、响应列求解与末次乘积。重复分解
核对所有响应列。各项分别通过精确参考刚度求位移，力与位移均核对原求解
项之和。solve_peak_N 给各项自由坐标残差绝对峰值。solve_stages 从 load
起依次累加，给出单向探头读数，各中间状态未重新平衡。

### Refinement at fixed stiffness / 固定刚度下迭代改进

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.guide_ritz_errors --refine
```

Under refinement, bank is the original weighted response. Each list
starts with a single direct solve of the assembled load using the same
factor. Then take three corrections. Form f − Hu exactly for binary and
accumulated, convert the residual to binary64 and solve with the fixed
factor. Round the updated displacement to binary64 for binary. For
accumulated keep the sum of the represented corrections as a rational.
For reference keep that sum but use the analytic reference stiffness and
load for the residual. residual_N reports the maximum absolute component
of the respective residual. Face means use rational integration.

In this synthetic tangent control even tiny nonzero positive errors
activate cells. In the NumPy 2.6.0 / SciPy 1.18.1 run the reference
residual dropped from about 2.1e−30 to 2.4e−44 N between corrections
one and two while the active count rose from 43 to 133. The force fell
from about 1.6e−31 to 6.7e−45 N. A vanishing residual does not settle
the pressure center at zero load, where the center is undefined.

bank 是原响应列加权结果。三列历程均从同一因子直接求解已组装的载荷
开始，随后改进三次。binary 及 accumulated 用有理数计算 f − Hu，转双
精度后以固定因子求修正量。前者每步将位移舍入到双精度，后者精确
累加修正量。reference 同样精确累加，但残差用解析刚度及载荷计算。
residual_N 是相应残差分量的绝对峰值，格均值用有理数复算。上述合成
相切例中参考残差与力均下降时，活动格数反从 43 增至 133。零力时
压力中心无定义，不应从小残差推断位置可靠。

### One shared zero or independent offsets? / 共用零位还是各格独立？

```sh
python -Werror -m benchmarks.guide_probe_range
```

Call `os_physics.guide_face.probe_range(W, K, means_m, radius_m, shared=False)`.
Each signed pixel mean varies by at most the supplied nonnegative radius
in m. Set shared=True for a single additive shift over the face. Endpoints
are exact fractions. active counts positive means. zero_possible marks
whether the force can vanish. positive_center_m gives separate y and z
ranges **only for positive force**, or None if no pixel can engage.
Extrema of different fields need not be simultaneous.

With independent errors, after clipping, minimize the center by loading
the smallest arms first. At a trial center c each pixel contributes its
weight times (arm − c) to the moment about c. Thus an optimum uses upper
weights below c and lower weights above it. Check each sorted prefix
and reverse the order for the maximum. With a common shift the force
and moments are affine between openings. Their quotient is monotone
or constant wherever force is positive. Check all breakpoints and both
endpoints. On the first positive segment after zero the ratio is constant.

The synthetic 16×16 control assumes ±2⁻⁸² m. With 2⁻⁸⁰ m tilt across y,
both models have extremes of 64 and 192 active pixels. A shared shift
changes whole rows at once. Independent offsets give y
center 0.986–3.448 mm and shared offsets give 1.946–3.235 mm (rounded).
At tangency either model admits zero force. Conditional on positive
force, independent offsets allow either axis to reach ±3.6621 mm, while
a common shift keeps the center at zero. The assumed radius is not an
error estimate for any solver.

按假设的格均穿透误差半径（米）计算被动接触读数的有理数范围。默认
各格独立，shared=True 表示整面共用一个偏移。独立时相对候选中心的
力臂越小，增载越利于减小中心坐标，故按力臂排序依次增载并反序复核。
共偏时检查全部开闭切点与端点，段内力和矩为仿射函数，正力时商单调
或恒定。zero_possible 明示是否可能零力，positive_center_m 仅在正力
条件下分轴给界，始终无力则为空，各极值未必同时可达。合成倾斜例
两模型活动格极值同为 64 和 192，共偏时整行变化，y 中心范围却不同。相切例两者都可能
零力，有力时共偏中心保持为零，独立误差可达边缘格中心。输入半径
未由求解误差认证。

### Per-pixel assembly errors / 逐格组装误差

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.guide_ritz_errors --budget`.
For this exactly assembled axial control, project the stiffness, load,
triangle, factor, column and product displacement terms through the
rational pixel integrals. Include the observed integration error of the
current face calculation. The signed sum must reconstruct every computed
minus ideal mean. The older original integration is a separate control.

`os_physics.guide_face.probe_budget(width_m, stiffness_N_m3, computed_m, errors_m)`
takes named signed error grids. It subtracts the sum to recover the
corrected passive reading. It also sums absolute values **per pixel**
to bound the reading after discarding signs and correlations. The
resulting independent box includes all sign choices, and may admit zero
force even when the exact signed control engages. Centers condition on
positive force. This is a posterior analysis of the discrete data, not
a bound on mesh error, contact feedback or uncertain material data.
The JSON report rounds rational values for display.

对上述轴向对照，用有理格积分投影刚度、载荷、三角存储、因子、响应列及
乘积的位移误差，再加当前面计算的积分误差。逐格核对有符号总和等于
计算值减理想值。旧积分另列。函数输入各项有符号误差网格，扣除总和恢复
理想读数，另在每格求绝对值之和，丢弃符号和相关性后按独立区间计算。
即使精确有符号结果受力，区间仍可能含零力。中心仅在正力条件下给出。
只针对本离散数据的后验误差，不含网格、接触反馈和材料不确定性。
JSON 展示数值已舍入。

### Which stops are loaded after feedback? / 反馈后哪些限位受力？

```sh
python -Werror -m benchmarks.contact_posterior
```

This synthetic four-node chain has ten frictionless penalty springs.
The two sides use opposite signs and each also samples a midpoint.
For other small assembled systems call os_physics.contact_posterior.audit
with free-coordinate stiffness K (N/m), force f (N), dimensionless
normal rows B, gaps g (m), spring stiffnesses k (N/m) and trial u (m).
Penetration is Bu−g. Use Fraction inputs for exact decimals. The script
writes rational outputs as strings.

With residual r = f−Ku−Bᵀ diag(k) max(Bu−g,0), monotonicity gives
eᵀKe ≤ eᵀr for solution minus trial e. Thus e lies in the K ball about
K⁻¹r/2 of squared radius rᵀK⁻¹r/4. Project onto each row and compare
squared distances exactly. Zero penetration is unloaded. A separate
solve assumes the trial loaded set. Accept that solution only if all
sign decisions agree. Otherwise branch_changes identifies conflicting
rows and the solution is absent. The ten-pass benchmark loop may end
without a verified branch. Only the given discrete equations are checked,
excluding continuum, matrix assembly, friction and evolving geometry.

合成四节点链有十个无摩擦罚弹簧，正反两面各含一个中点。可直接调用上述
函数，输入自由坐标刚度、力、无量纲法向插值行、间隙、弹簧刚度和试位移。
正压入才受力。有理数输出在脚本中转为字符串。由单调性得上述误差椭球，
投影后按距离平方精确判号。另解一次试活动集线性方程，若有符号判定变化
则只给冲突编号，不交付该分支解。算例迭代十次仍可能未决。仅核对给定
离散方程，不覆盖连续体、组装、摩擦或几何更新误差。

### Paired pixel feedback / 双面像素反馈

```sh
python -Werror -m benchmarks.guide_pixel_feedback --pixels 16
```

Restrict the preceding cubic coupon to axial displacement x/L times
four bilinear end hats. Hold both transverse components at zero.
Use L=1/64 m, square width W=1/128 m, E=2^36 Pa, zero Poisson ratio,
F=1/2 N and traction F/W² times bias+slope(2y/W−1) for 0≤y≤W.
At each pixel use both axial directions, gap FL/(EW²) and spring
2^42 W²/n² N/m on positive mean penetration. Include these forces
in equilibrium. The exact branch test can fail. Keep the iteration
history and inspect verified. A zero resultant can coexist with loaded
stops on both faces. The restriction suppresses higher modes and
transverse relaxation. Pixel refinement alone cannot recover them.

将三次杆限制为轴向 x/L 乘端面四个双线性基函数，横向位移固定为零。
沿用上述尺寸和参数，按给定线性面力加载。各像素两侧限位分别对平均正向
压入和反向压入产生弹力，反馈到平衡方程。保留迭代及失败，检查 verified。
合力为零时两侧仍可同时受力。该子空间压制高阶及横向松弛，细化像素无法
恢复这些自由度。

### Relax transverse constraints / 放开横向运动

```sh
python -Werror -m benchmarks.guide_relaxation --pixels 8 16
```

Keep the same traction, two-sided springs and gap. Select nested
coordinate subspaces of the cubic rational matrix. axial is the
tensor-product order of axial displacement, transverse the order of
each transverse displacement (zero suppresses both). Prescribe zero
x displacement on x=0, zero y displacement on x=L and zero z
displacement on z=0. Eliminate all retained coordinates except the
axial end trace by exact static condensation. The reported solution_m
is the trace coefficient vector in tensor order, not nodal positions.
Integrate each trace function over the pixels and check against the
independent Legendre recurrence. Count pixels and total forces
separately. Each order and pixel count defines a different problem.

沿用相同面力、双侧弹簧和间隙。逐次从三次有理刚度阵选取嵌套坐标子空间。
axial 是轴向位移的张量积阶次，transverse 是两个横向位移的阶次，零表示
均抑制。x=0 固定 x 位移，x=L 固定 y 位移，z=0 固定 z 位移。精确静力
凝聚至轴向端面，solution_m 为张量顺序的端面系数。逐像素积分形函数，
用独立勒让德递推核对。分别检查格数和总力。改变阶次或格数后离散问题不同。

### From pixel means to distributed springs / 从格均到分布弹簧

```sh
python -Werror -m benchmarks.guide_front --pixels 8 16 --depth 0 3
```

Keep the cubic displacement space and both gaps. At the verified pixel
solution, os_physics.guide_front.evaluate substitutes each cell's local
coordinates and converts the tensor polynomial to degree-three Bernstein
form. A cell with nonnegative controls and a positive maximum is active
almost everywhere. Integrate its square with the Bernstein Gram matrix.
Split mixed cells into four equal children. On remaining mixed cells
apply the positive part or its square to the mean for a lower bound,
and average that function of the controls for an upper bound. These
are rational intervals on the supplied trace.

For the same finite displacement space, write D for total potential
with mean springs and C for distributed springs. Let u minimize D
and v minimize C. Jensen gives D ≤ C. Thus C(u)−C(v) ≤ C(u)−D(u).
For penalty k max(x,0)²/2 the tangent remainder from y to x is at least
the squared pressure change divided by 2k, including changes of sign.
Linear load terms cancel by stationarity at v, and the elastic remainder
is nonnegative. Integrating and using Cauchy–Schwarz on either face of
area A gives a force change at most sqrt(2kA [C(u)−D(u)]).
rebalanced_N expands the fixed-trace force interval by this amount
using both faces' energy differences. It does not bound the response
of a higher order solid or provide an active set after rebalancing.

固定三次位移空间与两侧间隙。在已验证的格均解上，把每格端面多项式
换为三次 Bernstein 形式。非负且非零的控制值对应几乎处处受力，平方
用 Gram 阵积分。异号格四分，末层以平均值的正部及其平方下估，以各控制
值对应函数的平均上估。均为给定端面上的有理区间。

同一有限位移空间，格均与分布弹簧的总势能分别为 D、C，极小点分别为
u、v。由凸性得到上式能量差界。罚能相对 v 处切线的余量至少为压力变化
平方除以两倍刚度，包括跨零情形。由平衡消去一次项，弹性余量非负，
再对单面使用柯西不等式，按上式用两面能差扩展单面反力区间。所得
rebalanced_N 不约束更高阶实体，也不能确定重平衡后的活动集。

### Bound the residual of the distributed law / 分布力残差

```sh
python -Werror -m benchmarks.guide_traction --pixels 8 16 --depth 3
```

At the same pixel equilibrium compute signed internal forces against
each axial trace function. Use the Gram matrix on positive leaves.
On mixed leaves bound each test function by the hull of its Bernstein
coefficients and multiply by the nonnegative pressure integral interval.
Subtract both vectors and the elastic force from the applied load to
obtain a residual box. Its dual squared norm uses the inverse condensed
stiffness and interval radii on the linear and quadratic terms.

For displacement correction e, residual r and condensed stiffness H,
sum the squared pressure changes integrated over both faces and divide
by k. Monotonicity of the positive part bounds the result by
eᵀr−eᵀHe ≤ rᵀH⁻¹r/4. Cauchy–Schwarz on one face then gives radius_N.
The report keeps both the energy and residual bounds and their
intersection. The distributed solution is still in the same Ritz space.

仍在格均平衡解上，对每个轴向迹函数计算分布弹簧的有符号内力。正值叶格
用 Gram 阵积分，异号叶格以 Bernstein 系数包住试函数，再乘非负压力积分
区间。外力扣除两面内力及弹性力得到残差盒。用凝聚刚度逆阵展开对偶范数
平方，分别约束一次与二次项。由正部函数的单调性，两面压力变化平方积分
之和除以 k 不超过上式，单面再用柯西不等式得到反力半径。保留能量界、
残差界及交集，限相同 Ritz 空间。

### Check a sampled Newton solution / 复查采样牛顿解

```sh
python -Werror -m benchmarks.guide_distributed --counts 64 128
```

Start from the cubic 16×16 pixel equilibrium. Use a different
midpoint grid for each sampled Newton run. stable means unchanged
sampled signs in the last step. Independently enclose the distributed
residual at each represented candidate, including an unfinished one.
Use depth three on the 16×16 grid. Do not use pixel minimality at a
Newton candidate. The two force intervals in intersection_N combine
the pixel-based and both candidate-based bounds for the same distributed
solution. A null entry signals inconsistent intervals. Small sampled
residuals do not establish continuous equilibrium or continuum accuracy.

从三次空间 16×16 格均平衡出发，分别用两种中点网格求解。stable 仅表示
末步采样点符号未变。各候选解即使迭代未完，也回到 16×16 网格细分三层，
独立约束分布残差，不对牛顿候选使用格均极小性。intersection_N 按面合并
原格均与两个候选给出的同一分布解反力范围。空交集报 null。小采样残差
不能证明连续面平衡或连续体精度。

### Enclose loaded regions / 约束受力区域

```sh
python -Werror -m benchmarks.guide_distributed --counts 64 128 > ../distributed.json
python -Werror -m benchmarks.guide_regions ../distributed.json --divisions 16 64
```

Recompute the saved residual evidence before projecting the correction
ellipsoid onto each bicubic Bernstein control of the axial trace.
Use the signed residual box for the varying center and its dual norm
bound for the radius. Subdivide both control nets at their midpoints.
The positive and negative faces are reported in that order. loaded
and open require strict signs throughout a closed subface.
unloaded_boundary has no positive penetration but does not certify
strict separation. unresolved_yz lists remaining zero-based subface
indices. fraction brackets the loaded fraction of the face. Exact
grazing may leave every subface unresolved from the sampled trial.
The independent uniform solution still gives zero force.

先重算保存的残差证据，再把误差椭球投影到三次端面各 Bernstein 控制值。
用有符号残差盒约束中心，对偶范数界约束半径。对上下控制网同时二分，
先报正面再报反面。loaded 和 open 要求整个闭子面严格同号。
unloaded_boundary 可排除正压入，但不保证严格开离。unresolved_yz
列出其余从零计数的子面索引，fraction 约束受力面积比例。相切时仅凭采样
候选可能全部未决，独立均匀解析解仍为零力。

### Raise the solid order with the pixel law fixed / 固定格均律提高体阶次

```sh
python -Werror -m benchmarks.guide_relaxation --quartic --pixels 8 16
```

This optional comparison selects cubic and quartic tensor products
for all displacement components. Add the hierarchical function P4−P2
on each mapped axis. It has zero mean and zero first moment, so the
linear applied traction has no new direct trace load. Its coupling
to the other coordinates and the contact pressures still changes
the solution. Condensation keeps 25 of 300 free coordinates in the
quartic solve. The rational elimination can take longer than the
default study. Compare pixel means here. The earlier distributed
traction bounds are specific to their own cubic displacement space.

此选项对三个位移分量都比较三次与四次张量积。各轴新增映射后的 P4−P2，
均值和一阶矩均为零，所以线性外载不直接激励这些端面分量，但通过其他
坐标和接触压力仍会影响平衡。四次模型 300 个自由坐标凝聚到 25 个。
有理消元可能比默认比较慢。这里固定格均律，前述分布力范围只适用于其
各自的三次位移空间。

### Distributed quartic and an independent solid / 四次分布接触与独立实体

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.guide_distributed --order 4 --counts 64 128 > ../quartic.json
python -Werror -m benchmarks.guide_regions ../quartic.json --divisions 16 64
python -Werror -m benchmarks.guide_plane --cells 2 4 8 16 32 --points 8 32
```

The first two commands use 25 end coefficients. Integrals use the
degree-four Bernstein Gram matrix, and the mean on each subface is
the sum of its controls divided by 25. Subdivision also propagates
the corrected control intervals. Keep the same order when comparing
the pixel and distributed laws.

The third command assembles a separate piecewise quadratic rectangular
solid with 2n by n elements. At zero Poisson ratio the xy plane strain
solution extends uniformly along z with zero z displacement and zero
traction on z faces. The applied force per area is
F (bias + slope (2y/W − 1))/W² along x at x=L. Fix ux at x=0 and uy
at x=L. Integrate the bulk with three Gauss points per axis and
condense to the 2n+1 axial end displacements. Opposed springs act at
the specified Gauss points per end element. residual_N measures the
maximum absolute nodal imbalance after condensation. This independent
binary64 calculation excludes any guarantee on continuum error.

前两条命令使用 25 个端面系数，按四次 Bernstein Gram 阵积分，每个子面
均值取控制值之和除以 25，同时细分校正后的控制区间。格均与分布律应在
同一阶次比较。第三条独立组装 2n×n 个分片双二次矩形单元。泊松比为零，
平面应变解沿 z 恒定延拓时，z 位移及两端面上的 z 法向面力向量均为零。
在 x=0 固定轴向位移，在 x=L 固定 y 位移并施加上式面力。体内各轴三点
高斯积分，凝聚至端面 2n+1 个轴向位移，双向弹簧作用在各端边指定数目的
高斯点上。残差是凝聚后节点不平衡力绝对最大值。独立双精度解不提供
连续体误差保证。

### Split at quadratic gap roots / 沿二次间隙根分片

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.guide_plane --split
```

Read split.history from the original sampled displacement onwards.
Find both signs of gap crossing in each reference edge. Between
successive roots a midpoint selects the branch. Three Gauss points
integrate the resulting polynomials of degree at most four. The
moving integration limits add no force derivative at crossings
because pressure vanishes there. Use the unloaded tangent on a
whole coincident edge. Stop at a condensed residual of 1e−13 N
or after 12 corrections. Root and sign decisions use binary64,
so the loaded fraction near tangency can still be unreliable.

For either opposed slope on the 32-cell transverse mesh, changing
from 8 to 32 points reduces the initial split imbalance from about
12.6 to 0.0433 µN. Both corrected runs give 0.86047411 N per face.
The 16-cell result is slightly higher. This comparison controls
face integration independently of the bulk refinement.

查看 split.history，首项是原采样解上的分片复核。每条边同时定位正负
间隙根，按片内中点判定分支，三点高斯可积至四次的被积多项式。根处
压力为零，移动积分边界不贡献力导数。整边相切取开离切线。凝聚残差
达到 1e−13 N 或修正 12 次即停。双精度根与符号判定在相切附近仍可能
影响受力面积。反号坡度横向 32 格时，原每格 8 点与 32 点解的分片不平衡
分别约 12.6 与 0.0433 µN，修正后均为每面 0.86047411 N。16 格值稍高，
仍需区分体离散和端面积分误差。

### Compare polynomial and mesh refinement / 比较升阶与分格

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.guide_order
```

On the same uniformly extended plane assemble one tensor element with
Legendre–Gauss–Lobatto nodes. Evaluate strains at (p+1)² Gauss points.
Split the end at real roots of each Legendre gap expansion and integrate
on the pieces with p+1 points each. The table lists the positive reaction
in N. Slope reversal interchanges the two opposed faces.

| p | Triangular / 三角 | Opposed / 反号 |
|---|---:|---:|
| 2 | 0.06245760 | 0.85763258 |
| 3 | 0.06247927 | 0.85864778 |
| 4 | 0.06242249 | 0.85895727 |
| 6 | 0.06245079 | 0.86010120 |
| 8 | 0.06245430 | 0.86035776 |
| 12 | 0.06245560 | 0.86047497 |
| 16 | 0.06245559 | 0.86048360 |

The opposed cubic and quartic results fall in their respective rational
distributed intervals. The quartic interval [0.8586572,0.8592983] N
excludes both the 16-pixel mean law and the fine Q2 estimate. At p=16
the difference from the root-split 32-cell calculation grows relative
to p=12. Near grazing, roots of a nearly zero polynomial are especially
sensitive to rounding. Residual convergence alone cannot resolve them.

同一平面沿厚度延拓，采用单个张量积单元和 Legendre–Gauss–Lobatto 节点。
体内各轴 p+1 点高斯积分，端面按两向间隙多项式实根分片，每片 p+1 点。
表列正面反力，单位牛。反号坡度换向后两面互换。三、四次反号结果
分别落在同阶有理分布区间内。四次区间同时排除 16 格均值和细分 Q2 估计。
相对横向 32 格分片结果，p=16 比 p=12 偏差更大。近相切时根对舍入敏感，
残差达标不能确定活动区域。

### A continuum energy check / 连续实体能量核对

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.guide_airy --orders 2 4 8 12 16 --depth 10
```

Use only the specified synthetic coupon, zero Poisson ratio, L=2W
and KL=E. Normalize x,y by L,W, stress by F/W² and displacement by
FL/(EW²), so the gap and spring coefficient are both one. Take
the uniform extension through z. Use the Lobatto solution to propose
two displacement polynomials. After conversion to exact fractions,
reset the constant-in-X terms so ux(0,Y)=uy(1,Y)=0 identically.
The dimensionless strain components are ux,X, 2uy,Y and
(2ux,Y+uy,X)/2.

For shifted Legendre polynomials P and their primitive I anchored
at zero, add to an arbitrary X-independent axial stress terms

    (τxx,τyy,τxy) = (I²Pi Pj, Pi I²Pj/4, −IPi IPj/2),  j ≥ 2

where i acts on X and j on Y. Both divergences vanish. The Y
edges are traction free because IPj and I²Pj vanish at both ends.
Shear vanishes at X=0 and the prescribed displacement at X=1 allows
a shear reaction. All out-of-plane stresses vanish. Take the signed
pressure q = applied traction − τxx(1,Y). The trial stress plus q
balances the applied load exactly. Least squares and the nodal force
transform only choose coefficients. No accuracy of that solve is assumed.

For end displacement u and ψ(u) = max(|u|−1,0)²/2, its conjugate is
q²/2+|q|. Twice the normalized primal-dual gap is

    D = ∫∫ |ε−τ|² dX dY + ∫ (2ψ(u)+q²+2|q|−2qu) dY.

Use the tensor norm counting shear twice. Complementary energy is
strongly convex in q with modulus one. Weak duality and optimality
therefore bound the squared L² error of q by D. Taking a positive
part is nonexpansive, so each compressive resultant is within F√D
of the corresponding trial integral times F by Cauchy–Schwarz.

For optimized, leave the X-varying stress fixed. The sum S of q and
the X-mean axial stress is unchanged. Since mean axial strain equals
u, minimizing the gap pointwise gives q = sign(S) max(|S|−1,0)/2.
Replace the axial mean square discrepancy and contact term together
by (S−u)² + 2ψ(u) − ψ(S). Such corrections remain equilibrated even
where the formula switches. Intersect both reaction intervals.

Integrate polynomial products by orthogonality or Bernstein Gram
matrices in rational arithmetic. Bisect mixed-sign pieces. On the
remaining leaves bound positive parts and their squares from above
using the controls, and from below using the mean before clipping.
Round the square root up. Output fractions are exact strings. At
p=16 the opposed force per face lies in [0.84228,0.87841] N and the
triangular positive force in [0.06151,0.06342] N. These bounds cannot
distinguish the fine Q2 result from the quartic pixel law. They cover
the ideal elastic model only, excluding material and geometry errors.

仅适用上述零泊松比、L=2W、KL=E 的合成实体。按长宽、F/W² 应力和
FL/(EW²) 位移归一化。位移候选转有理数后重置 X 常数项以严格满足支承。
上式 Airy 应力逐项散度为零，j≥2 保证侧面无力，左端无剪力，右端允许
切向支反力。端部外力扣除轴向应力得到有符号接触压力。位移和应力均沿
厚度恒定延拓，厚向位移和面力为零。拟合精度只影响界宽。

D 为两倍无量纲原对偶能量差，张量范数剪切项计两次。互补能对压力强凸，
压力平方误差积分不超过 D。取正部不扩大误差，逐面反力半径为 F√D。
固定随 X 变化的应力，平均轴向应变等于端位移，平均轴向应力与压力之和
S 固定，逐点极小化得上式 optimized，再与原界求交。按正交性和 Bernstein
乘积有理积分，混号叶片分别用控制值和均值给出凸函数上下界，平方根向上
取整。16 次反号每面约束在 [0.84228,0.87841] N，三角正面在
[0.06151,0.06342] N，仍无法区分细分 Q2 与四次格均。仅覆盖该理想连续
弹性模型，未计材料及几何误差。

### Charging newly active points / 新受力点的误差代价

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.guide_airy`.
For one side s=±1 write z=su−1, a=max(z,0), b=max(sq,0) for
the trial trace and optimized pressure, and r for the exact one-sided
pressure. Split D at the exact solution. The primal bulk error controls
the squared end error by integrating axial strain from X=0, hence also
(r−a)². The spring remainder contributes at least another
(r−a)²+2 max(−z,0) r by expanding the one-sided square at the exact
trace. The dual remainder controls (r−b)². Thus with c=(2a+b)/3,

    D ≥ ∫ [3(r−c)² + 2 max(−z,0) r] dY.

For any h>0, h(c−r) costs at most the integrand plus h²/12 on
the union of the trial supports and is nonpositive elsewhere.
For h(r−c) that surcharge is needed only where z>−h/2.
Bound both areas from above by subdividing Bernstein controls.
For antisymmetric traction use r,a,b as absolute pressures and
z=|u|−1 instead. The same inequality follows by summing the
two spring remainders and using the absolute value contraction.
Reflection and sign reversal preserve the solution by uniqueness,
so each exact resultant is half the integral times F.

At p=16, depth 10, `combined_N` intersects `local_N` with the old
interval. Opposed loads give [0.85547,0.86539] N per side, the ramp
[0.06206,0.06285] N on the positive side. Both fine Q2 and pixel
averages remain possible. No pointwise stress or contact location follows.

同一命令与归一化下，r 为单侧精确压力，a、b 为位移试解和优化静力场
给出的单侧压力。沿轴积分与弹簧余项各控制一次 (r−a)²，互补能控制
(r−b)²。合并得上式，新受力还需付出跨过间隙的代价。下界只在两试解
受力区并集计 h²/12，上界只在 z>−h/2 区域计入，均用 Bernstein
细分包住面积。反号载荷取绝对压力，利用镜像加反号的唯一性等分合力。
16 次每面 [0.85547,0.86539] N，三角正面 [0.06206,0.06285] N。
仍不能区分格均与细分 Q2，也不约束逐点应力和前沿位置。

### Admissible width patches / 沿宽度的许可场

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.guide_panels`
uses the same ideal solid and partitions Y into halves of width w.
Restrict the original polynomials by the Legendre recurrence in
rational arithmetic. In each half use local y=(Y−Yleft)/w.
Add displacement products of an X primitive anchored at the
prescribed end and a y primitive of a positive-degree shifted
Legendre polynomial. The latter vanishes at both seams. Transverse
derivatives carry 1/w. Add the previous Airy stress in X,y scaled
componentwise by 1,w²,w for xx,yy,xy. This preserves equilibrium.
Both tractions on a Y cut vanish for each added field. The original
traction passes through unchanged. The freely optimized axial mean
also contributes no traction to that cut.

Floating point piecewise quadratic updates select coefficients only.
The displacement update minimizes bulk strain energy plus the spring
potential minus external work. For the dual update remove the X mean
from the xx mismatch and use (S−u)²−ψ(S) for the remaining variable
part. On each half insert the rationalized corrections into the
energy calculation above. Weight by width and sum **before** using
the gap to bound either force. No separate half is in equilibrium
under its external end load alone.

At p=16 and depth 10, the opposed reaction per face is in
[0.85940,0.86176] N. This excludes the earlier quartic distributed
Ritz interval [0.8586572,0.8592983] N. The pixel average and the
root-split Q2 estimate are still inside. The positive ramp interval
[0.06237,0.06255] N still overlaps its quartic result. Tangency
includes zero. No front or stress locations are certified.

同一理想实体沿宽度平分，按 Legendre 递推有理限制原多项式。位移修正沿
轴向在约束端锚定，横向原函数在两端为零，导数带 1/w。局部 Airy 应力
按 xx、yy、xy 分别乘 1、w²、w，保持平衡，且横向切面新增面力为零。
浮点分段二次更新只选系数。转有理后逐段计算能量，按宽度加权求和后
再用总间隙限制合力，不能把每段当作独立试件。
16 次、深度 10 反号每面 [0.85940,0.86176] N，已与四次分布 Ritz 界
[0.8586572,0.8592983] N 分离，仍包含格均与根分片 Q2。三角正面
[0.06237,0.06255] N 仍与四次界交叠。相切含零。未确定前沿与应力位置。

### Seam placement / 接缝位置

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.guide_panels --orders 12
python -Werror -m benchmarks.guide_panels --orders 12 --cuts 1/4 1/2 3/4
python -Werror -m benchmarks.guide_panels --orders 12 --cuts 3/8 5/8
```

Pass ordered interior fractions of the width. The p12 candidate roots
near 0.445, 0.555 (opposed) and 0.574 (ramp) all lie inside the short
central panel of the third run. Each correction has zero displacement
on every seam. Adding a seam can therefore remove useful corrections.
For the opposed case the three per-face interval widths are about
5.764, 7.235 and 4.155 mN. For positive ramp loading the widths are
318, 309 and 380 µN. A better placement for one load can be worse
for another. The p16 two-panel result above is still tighter.

输入沿宽度严格递增的内部接缝分数。第三组中央短段包含 p12 试解反号
两根及三角载荷的根。接缝处位移修正必须为零，新增接缝可能排除有用修正。
三组反号每面区间宽约 5.764、7.235、4.155 mN，三角正面约 318、309、
380 µN。接缝位置对两种载荷的影响不同。上节 p16 二段结果仍更窄。

### Shared displacements, tractions and contact area / 共用位移、面力与受力面积

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.guide_panels --orders 8 12 16 --shared --area-depth 7
python -Werror -m benchmarks.guide_panels --orders 8 12 16 --shared --area-depth 7 --cuts 3/8 5/8
```

For m panels, retain the private bubbles and add one common field
before restriction. Use all transverse degrees 0 through m for the
displacements, and 2 through 2m−1 in the Airy construction above.
Require m ≥ 2 and p ≥ 2m−1. The common coefficients enter the sum
of width-weighted quadratic systems and are rationalized **once**.
Both neighbouring panels inherit exactly the same displacement and
traction (with common normal) from this field. The axial mean
optimization still changes no traction on a transverse cut.
The reported candidate flag refers to the initial Lobatto solve.
The energy test applies even if the later eight updates do not settle.

For each sign, subdivide the rational trial polynomials to area-depth.
On a bin where z=su−1 is strictly positive, a point lost from that
active set costs at least 2z²+b² in D, with b=max(sS−1,0)/2.
The axial strain and spring remainder each pay z², the dual pressure
pays b². On a strictly negative bin, gaining a point costs at least
z² from axial strain alone. Take lower costs from Bernstein controls.
Spend the energy budget on the cheapest fractions of bins first,
separately for losses, gains and their union. Count all ambiguous bins
in full against uncertainty. A zero gap gives exact agreement almost
everywhere. Fractions are relative to one whole face. This argument
requires no root count, front topology or pressure monotonicity.

m 段保留局部泡函数，先加全局公共场再限制到各段。位移横向取 0 至 m 次，
Airy 构造取 2 至 2m−1 次，要求 m≥2、p≥2m−1。按段宽组装共同系数，
只转一次有理数，因此接缝两侧位移和同法向面力严格相同。轴向均值优化
不改变接缝面力。收敛标志只指最初 Lobatto 试解，后续八次更新即使未稳
仍可核对能量。

两侧分别按 area-depth 等分。z 严格为正区域漏掉受力点至少耗费
2z²+b²，轴向应变和弹簧余项各贡献 z²，对偶压力贡献 b²。z 严格为负
区域新增受力点仅轴向应变就至少需 z²。以 Bernstein 控制值下估代价，
依次购买代价最低的面积，分别限制漏失、新增和总错判。混号格全部计入
不确定面积。间隙能为零时几乎处处一致。按单面总面积归一，无需假设
根数、前沿形状或压力单调。

At p16 the two-panel opposed interval is [0.859638,0.861324] N per
face. With cuts at 3/8 and 5/8 it is [0.859908,0.861034] N, retaining
both the pixel average and root-split Q2. Positive ramp gives
[0.062415,0.062496] N in the latter run. Its active area fraction
is in [0.42300,0.43075], with disagreement at most 0.00665.
For positive slope 16 the positive side gives [0.44055,0.45133]
and at most 0.00903 disagreement. At tangency the area estimate
still permits [0,1] despite the analytic zero. The earlier unsettled
12-update result remains. None of these estimates locates a unique root.

p16 两段反号每面 [0.859638,0.861324] N，改 3/8 和 5/8 切分后为
[0.859908,0.861034] N，仍含格均与根分片 Q2。后三段三角载荷正面
[0.062415,0.062496] N，受力面积占比 [0.42300,0.43075]，错判至多
0.00665。斜率 16 正面占比 [0.44055,0.45133]，错判至多 0.00903。
相切虽有解析零，面积估计仍为 [0,1]。保留此前 12 轮未稳记录。
以上未确定唯一根位置。

### Instrument strips across panel seams / 跨接缝的仪器条带

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.guide_stripes
python -Werror -m benchmarks.guide_stripes --work
```

For the synthetic ideal guide call benchmarks.guide_panels.study with
shared=True, cuts=("3/8","5/8") and
`strips=dict(cuts=["1/2","11/20","3/5"], weights=[0,-1,1,0], depth=5, include_work=True)`.
Panel seams and observation boundaries are independent fractions of the
end width. Keep the order at least 2 times the panel count minus 1. The
registered order 4 was rejected for three panels. Order 5 is the minimum.

The two sides are reported separately (positive first). For area, weights
multiply **within-strip fractions**. Split Bernstein polynomials at strip
edges, then bisect locally. For a misclassified subarea with cost density
c and signed response density r, its objective change costs at least
c/|r| per unit. Sort increases and decreases separately and spend the
same global gap once per extremum. Unknown bins cost zero. Independent
endpoints may spend the budget twice.

For work, weights instead multiply **strip forces** in N. They are virtual
motion per unit amplitude. Integrate the optimized dual positive pressure
with Bernstein convex bounds. Positive part is nonexpansive, so the
normalized squared L² error is at most twice the energy gap D (here
`twice_gap` = 2D). The force error is at most
F √(2D Σ widthᵢ weightᵢ²), rounded outward. Intersect with the independent
nonnegative force intervals after signed summation. Multiply by amplitude
in metres for virtual work in joules.

合成理想导轨沿端面宽度以 3/8、5/8 分区，观测边界独立取 1/2、11/20、
3/5，比较中间两窄带右减左。三分区需要至少五阶，原登记四阶被拒。
正侧在前，负侧在后。面积权乘各条带内部受力占比，按误判代价除以
响应密度绝对值排序，每个极值仅耗用一次总预算。功的权则乘条带实际
积分力，按单位幅值虚位移计。对偶正压力用 Bernstein 凸界积分，正部
不扩大误差，按上式计算联合半径并与独立端点相交。乘以米为单位的
幅值可得虚功（J）。

Positive side / 正侧（区间向外取整）

| slope | p | independent area | joint area | joint force mN |
|---|---|---|---|---|
| 1 | 5 | [−0.18207,1] | [0.00924,1] | [−0.49755,0.77125] |
| 1 | 8 | [0.37455,0.72319] | [0.38377,0.72319] | [0.12240,0.32340] |
| 16 | 8 | [0.53972,1] | [0.62819,1] | [6.53398,10.61359] |
| 16 | 12 | [0.73977,1] | [0.77919,1] | not run / 未跑 |

The order-five ramp determines an area ordering but leaves force ordering
open. At tangency both local fractions remain [0,1] in this estimate.
No unique front position or measured performance follows.
五阶斜坡例能区分面积，不能区分力。相切例两个局部占比仍为 [0,1]。
没有确定唯一前沿位置，无实测结论。

### Changing stiffness across the guide / 横向分区变刚度

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.guide_graded`.
Use the same observation strips as above. Supply one positive ratio k
per panel to guide_panels.study with shared seams and strips. Both
opposing stops on that panel have stiffness kK. Only the starting field
uses unit stiffness. Neither the old force intersection nor the
opposite-side symmetry reduction is used for the new problem.

Writing a=k/(1+k), the optimal dual pressure magnitude on side s is
b=a max(sS−1,0). The spring energy term becomes k max(su−1,0)² and
the optimized subtraction is a max(sS−1,0)² in twice the gap.
A lost active point costs at least (1+k)z²+b²/k. A gained point still
costs at least z². The dual pressure error has weight 1/k, hence
use the integral of k over each strip in place of its width in the
work radius. Split at every seam even within a single observation.
The exact arithmetic certificate only needs admissible trials.

同前述观测窄带。每段两面弹簧刚度同取 kK，k 为正。仅起始场沿用单位
刚度，不沿用旧力交集或反号两面等值。令 a=k/(1+k)，优化对偶压力
为 b=a max(sS−1,0)。二倍间隙中弹簧项系数改为 k，优化扣减系数为 a。
漏失活动点代价至少 (1+k)z²+b²/k，新增仍至少 z²。压力误差带 1/k
权，故功半径按条带上 k 的积分计算，条带内部遇分区也要切开。

Positive side, order 8 / 正侧八阶，右窄带减左窄带

| k | slope | joint area | joint force mN |
|---|---|---|---|
| ½,1,2 | 1 | [−0.00344,0.07445] | [−0.11455,0.11455] |
| 2,1,½ | 1 | [0.68892,1] | [1.00190,1.27528] |
| ½,1,2 | 16 | [−0.00607,0.12309] | [−2.06459,2.06459] |
| 2,1,½ | 16 | [−0.00331,0.27733] | [19.20126,25.04091] |

The ramp distinguishes both designs even though both observation strips
lie entirely on the unchanged middle panel. No front count is inferred.
三角载荷下两测带虽在未改动的中段，仍能区分两种布置。未判断前沿数目。

### Changing only the opposite stop / 只改变对面刚度

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.guide_faces`.
A panel ratio can also be a pair (positive, negative). Evaluate each
positive part with its own stiffness, including the pressure error
weight in each strip. For the original signed pressure q integrate
q²/max(k₊,k₋) exactly, then bound the two positive-part squares above
with coefficients 1/kₛ − 1/max(k₊,k₋). Both coefficients are nonnegative.

Keep k₊=1 everywhere. With slope +16, changing k₋ from (½,1,2) to
(2,1,½) moves the **positive** stop force contrast from [0.978,5.591]
to [12.951,18.044] mN. The corresponding area intervals overlap.
With slope +1 both force enclosures are [0.122,0.324] mN. The tangent
area contrast still spans [−1,1]. Values rounded outward here from the
order-eight synthetic calculation. The script prints nearest floats.

每段刚度可给正负两面一对值。原带符号压力的平方先按两者较小柔度
精确积分，余下非负系数乘各自正部平方上界。优化压力、面积和力误差
也分面计算。固定正面各段刚度，负面两外段互换。八阶合成例斜率 +16 时，
正面窄带力差从 [0.978,5.591] 移到 [12.951,18.044] mN，面积差范围仍重叠。
斜率 +1 时力差区间相同，相切面积差仍为 [−1,1]。脚本显示就近浮点值，
此处向外取整。未证明前沿数目。

### Local evidence of contact fronts / 局部接触前沿证据

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.guide_transitions`.
Use include_fronts=True in the strips configuration. In each bin,
multiply its width by the lower cost per area of losing or gaining
contact. Accumulate costs against the two constant hypotheses separately.
If both sums strictly exceed the full gap budget, that open interval
must contain positive measures of both engagement and inactivity.
At zero gap a nonpositive trial excludes engagement almost everywhere.
Record the earliest qualifying right endpoint and trim redundant bins
from the left. Restart after that interval. This greedy packing maximizes
the count of disjoint qualifying intervals on those bins. It gives a
lower bound on transitions, without assuming monotonicity or a continuous
trace. A pointwise root interpretation requires continuity. No upper
bound on root count follows, and an empty list leaves tangency unresolved.

条带配置开 include_fronts=True。各小格分别累计失去或新增接触所需
代价下界，若全开和全接触两假设都严格超过总预算，则该开区间内
活动与非活动部分各占正测度。零间隙预算时非正试解几乎处处不活动。
按最早合格右端截取，左端剔除冗余小格，再从右端重启。这种贪心法
在当前格界上取得最多互不重叠的合格区间。无需单调，只有连续迹才可
进一步解释为逐点求根。没有根数上界，空表不排除相切。

At slope +16 in the preceding two designs the positive side has
mixed intervals (71/128,75/128) and (131/256,35/64) in width fractions.
The negative side gives (59/128,63/128) and (25/64,109/256).
These disjoint witnesses do not exclude additional transitions.
上述两方案斜率 +16 时，按宽度比例正面见前两区间，负面见后两区间。
各面两方案的见证区间互不重叠，仍可能存在其他前沿。
