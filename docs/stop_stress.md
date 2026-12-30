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
