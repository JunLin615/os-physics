# Heat across a square guide section / 方形截面的二维热扩散

```sh
os-physics examples/guide_section.json --fields thermal/mean_motion_m,thermal/mixed_rms,intervals/0/offset_m,intervals/8/offset_m,offset_m
```

Use guide_section for a rectangular grid of initial temperatures across
the square end of the [guided coupon](stop_stress.md). The field is
uniform along x, insulated on all sides and source-free after the first
time. Use two positive constant diffusivities in m²/s along y,z and a
constant axial expansion coefficient in 1/K. initial_section has y_m and
z_m increasing from zero to width_m. delta_K relative to the stress-free
state uses one row per y, one column per z. Take its bilinear interpolant
as exact. modes gives the largest retained indices along y and z.

Use the same mechanical inputs as guide_slab. The solver adds the normal
motion of the conserved mean once. Exclude this motion from free_m.
Load, free motion and guide skew are linear between times. The expansion
is purely axial. No thermal feedback from contact is included.

In normalized coordinates the mode (i,j) multiplies cos(iπy) cos(jπz)
and decays with rate π²(D_y i² + D_z j²)/W². The reported cosine_K uses
ordinary amplitudes, including the conserved mean at [0][0]. Each pure
axis series contributes one [gradient and joint residual](stop_stress.md#joint-thermal-strain-error--时空联合热应变误差).
The pure residuals are orthogonal. Mixed modes have no mean or first
moment along either axis, yet each contributes half its absolute strain
amplitude times its RMS decay factor. Add their squares separately.

For each axis form the linear basis mass matrix M and a matrix C of
integrals of that basis against **orthonormal** retained cosines.
P = CᵀC and E = M−P give the retained and omitted Gram matrices. For the
initial nodal table T compute tr(Tᵀ A T B) for the three orthogonal
blocks (E_y,P_z), (P_y,E_z), (E_y,E_z). initial_tail_rms_K lists their
square roots in this order. Decay each with its slowest omitted mode,
add in quadrature and multiply by the absolute expansion coefficient.
The omitted pure modes may correlate with the gradient surrogate.
Therefore add tail_rms to ramp_rms before combining in quadrature with
the orthogonal retained mixed_rms. Pass the resulting axial strain RMS
to the continuum pressure estimate. Moment matrices use 50 decimal
digits internally. No rounding or calibration error is certified.

The synthetic run at degree five gives about 1.55×10⁻⁹ mixed strain RMS
on the first step. Its z offset spans −314 to −55 µm on the first step
and +106 to +234 µm on the last. The full record gives roughly +4 to
+175 µm, conditional on this exact initial field and these diffusivities.
This does not decide the earlier uncertain-profile cases.

方形端面初温按矩形网格输入，沿 x 均匀，全边界绝热，起始后无热源。
按 y、z 给两个常扩散率（平方米每秒），轴向膨胀系数为常量（每开）。
initial_section 中 y_m 和 z_m 从零递增到 width_m，delta_K 相对无应力
状态，行沿 y、列沿 z。双线性插值视为精确初温，modes 为两方向保留的
最大下标。力学输入同 guide_slab。程序加入守恒均温的法向运动一次，
free_m 勿重复计入。载荷、自由运动和导向偏斜在各时刻间线性变化。
仅轴向热膨胀，无接触热反馈。

按归一化截面坐标展开余弦积，(i,j) 项衰减率为 π²(D_y i²+D_z j²)/W²。
cosine_K 为普通余弦幅值，[0][0] 是守恒均温。两组纯轴模态各给一个
梯度与联合残差，残差彼此正交。混合模态均值和两方向一阶矩均为零，
仍须计入各应变幅值绝对值的一半乘均方根衰减因子，按平方和合并。

各轴线性基质量阵 M，基与归一正交保留余弦的积分矩阵 C。P=CᵀC 和
E=M−P 分别对应保留与遗漏部分。对初温表 T 计算 tr(Tᵀ A T B)，依次取
(E_y,P_z)、(P_y,E_z)、(E_y,E_z)。initial_tail_rms_K 为三者平方根。
各按最慢遗漏模态衰减，按平方和合并后乘膨胀系数绝对值。遗漏纯轴项
可与梯度替代场相关，故 tail_rms 先与 ramp_rms 相加，再与正交的保留
混合项 mixed_rms 按平方和合并。由此将轴向应变均方根传入连续体压力
估计。积分矩阵内部用 50 位十进制，未认证浮点或标定误差。

合成例五次时，首段混合应变均方根约 1.55×10⁻⁹。z 偏移首段约 −314 至
−55 微米，末段约 +106 至 +234 微米，全程约 +4 至 +175 微米。
限此精确初温与扩散率。早前不确定初温案例的未决结果保留。

## Between measurements / 测点之间

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_section.json").read_text())
box = [[1.8e-5,2.2e-5],[.95e-5,1.05e-5]]
errors = dict(node_K=[[2e-5]*3]*2, yy_K_m2=[[.5,.5]], zz_K_m2=[[2.,20.]])
for n,e in ((1,None),(4,None),(8,None),(16,None),(4,errors)):
    result = solve(dict(case, diffusivity_range_m2_s=box,
                        diffusivity_panels=n, section_error=e))
    print(n, result["offset_m"][1], result["intervals"][0]["offset_m"][1])
```

Supply positive diffusivity intervals for y and z containing the nominal
values. Use the minimum rates for mixed modes and omitted blocks. Keep
the nominal gradient history fixed. For pure modes subdivide each
diffusivity interval into diffusivity_panels equal parts (default four).
On each [a,b] integrate the residual at both ends using the nominal
surrogate. Its chord has RMS no larger than the greater endpoint RMS.
For a mode of starting amplitude B, put x=(nπ/W)²(t−t₀). The second
derivative in diffusivity D is B x² exp(−Dx). Bound the interpolation
error by (b−a)²/8 times its maximum magnitude, attained at a with x
clipped from 2/a to the time step. Combine mode corrections by
orthogonality. This covers the full interval between evaluations.

section_error takes absolute temperature errors node_K at each grid
point and bounds yy_K_m2, zz_K_m2 on the two pure second derivatives
within each cell. These must also hold along cell edges. On fractional
cell coordinates u,v bound the absolute field error by bilinear
interpolation of the four node bounds plus

    [M_y Δy² u(1−u) + M_z Δz² v(1−v)]/2 .

Apply the two one-dimensional interpolation inequalities in succession.
Integrate this envelope and its square by three-point tensor Gauss.
Optionally cap the mean error with an independent mean_K. The mean
persists while the zero-mean remainder decays at least as quickly as the
slowest nonconstant mode. Add this strain allowance as section_error_rms.

For the synthetic case without initial error the full z lower estimate
in nm is about −625, −16, +9 and +15 at 1,4,8 and 16 panels respectively.
The small positive estimates exclude rounding and other input uncertainty.
The stated 20 µK node bounds with curvature give [−13.58,+193.87] µm at
four panels, while the first step remains negative. No physical direction
is established by the positive estimates alone.

按 y,z 给包含标称值的正扩散率区间。混合项和尾项用下限，保持标称
梯度历程不变。纯轴项各等分 diffusivity_panels 段，默认四段。
每段 [a,b] 两端按同一替代场积分残差，弦线均方根不超过两端较大值。
模态初始幅值 B，令 x=(nπ/W)²(t−t₀)，对扩散率 D 的二阶导为
B x² exp(−Dx)。最大绝对值取 D=a，x 取 2/a 截至该时间段。
乘 (b−a)²/8 得插值余项，按正交性合并各模态，覆盖整个子区间。

section_error 中 node_K 为各节点绝对温差误差，yy_K_m2、zz_K_m2 是各格
两个方向二阶偏导绝对上界，边上也应适用。按格内相对坐标 u,v 逐轴应用
一维插值不等式，得四节点界双线性插值加上式。用三点张量高斯积分包络和
平方，另有独立平均误差界时可给 mean_K。均温误差保持，其余按最慢非常数
模态限制衰减，增加应变项 section_error_rms。

无初温误差时，合成全程 z 下界在 1、4、8、16 段时约 −625、−16、+9、
+15 纳米。微小正值未含浮点及其他输入误差。按上述节点 20 微开与曲率界，
四段为 [−13.58,+193.87] 微米，首段仍负。不据微小正值确定物理方向。
