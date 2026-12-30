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
