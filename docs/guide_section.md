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
