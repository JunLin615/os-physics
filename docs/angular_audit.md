# Angular sampling and energy / 角谱采样与能量

Use [the relay](transfer.md) with a synthetic transversely polarized
impulse and an invariant y axis. Units are metres, watts and seconds.

合成对照采用 y 偏振单点输入，沿 y 不变。长度、功率和时间用 m、W、s。

```python
import numpy as np
from os_physics import instrument

hit = dict(incident_direction=[0,0,1], incident_W=1., jones_xyz=[[0,0],[1,0],[0,0]])
profiles = np.zeros((2,1,4,2))
profiles[:,0,1,0] = 1.
for padding in (2,4):
    stage = dict(unitary=[[[1,0],[0,0]],[[0,0],[1,0]]],
                 angular_m=[5.,0.], padding=padding)
    row, = instrument.grid_cascade([hit, dict(hit, incident_W=0.)], [stage],
        profiles=profiles, pitch_m=[1.,1.], wavelength_m=1., finite=True,
        source="synthetic", optical_offsets_m=[0.,0.], exposure_s=2.)
    print(row["angular_audit"][0], row["energy"])
```

Read each input port's angular_audit before masks and unitary mixing.
After filtering and transverse projection, propagating_W is the full
padded envelope norm squared. cropped_W is the retained part. flux_xyz_W
sums bin powers times forward unit directions over the padded plane.
Its z component weights each spectral contribution by its direction
cosine. This diagnostic leaves relay power and downstream heat unchanged.
An optional positive exposure_s in grid_cascade or guided_cascade multiplies
steady powers by time. The stage energy record lists launch, cumulative
removals and post-mixing outputs in joules. A balanced ledger alone
cannot certify the spatial distribution.

For unit direction (u,v,w), w positive, the negative phase slope in
frequency coordinates is walkoff plus z (u,v)/w. outside_guard_W sums
projected bins where either component exceeds half the added span in
absolute value. The example drops from 0.375 W to zero with more
padding. This is a wrap warning, never an additional loss. Diffraction
tails can still wrap. nyquist_sine_xy gives wavelength/(2 pitch) per
sampled axis, null along invariant axes. Below unity only a subset of
propagating angles fits. Check the input bandwidth separately, since
aliases already in the launch samples cannot be detected here. The FFT
assigns even-grid Nyquist terms to negative frequencies.

sampled_peak_W is the largest cropped sample with zero-based y,x index.
continuous_peak_W stays null. For the finite periodic Fourier interpolant
the continuous peak lies between the sample and continuous_upper_W, the
squared sum of vector coefficient norms divided by padded sample count
(unitary FFT). This bound can be loose. Values use the pixel normalization
of the envelope. They do not measure physical irradiance. With padding 2,
zero distance and half a pixel x walkoff, eight terms align between samples
at 1 W while the largest sample is about 0.411 W.

angular_audit 按掩膜和混合前的各输入端口记录。滤波及横向投影后，
propagating_W 是补零全窗包络平方范数，cropped_W 是裁剪后保留量。
flux_xyz_W 对全窗频点按功率加权求传播单位向量和，z 分量计入倾斜余弦。
方向诊断不改变下游功率或热源。grid_cascade 和 guided_cascade 可给
正 exposure_s，按恒定功率计算入射、累计移出和混合后输出的焦耳数。
能量收支平衡仍需另查空间分布。

正向单位向量 (u,v,w) 对应的相位负斜率为平移加 z (u,v)/w。任一轴
绝对值超出该轴新增跨度的一半，计入 outside_guard_W。例中补零增加后
从 0.375 W 降到零。此项仅提示回绕风险，不扣功率，衍射尾部仍可能回绕。
nyquist_sine_xy 为波长除以两倍间距，不变轴留空，小于一时只能覆盖
部分传播角。输入采样本身的混叠须另查。偶数网格奈奎斯特项归负频。

sampled_peak_W 为裁剪窗采样峰，下标从零起，先 y 后 x。连续峰留空。
有限周期傅里叶插值的峰值以采样峰为下界，按三角不等式将各矢量频谱
系数范数求和、平方后除以补零点数，得到可能偏宽的 continuous_upper_W。
均沿用像素包络归一，不能直接解释为辐照度。补零两倍、零距离、横移
半像素时，八项在采样之间同相达 1 W，最大采样值约 0.411 W。

## Signed screen flux / 屏面有符号通量

Follow the Node and padded diffraction commands in [transfer](transfer.md)
to obtain row. Use a separate terminal screen for each incoming port
before masks and mixing. Do not add this budget to the envelope heat.
Reconstruct the impedance-scaled magnetic envelope per forward bin
as direction cross projected electric envelope. Inverse transform both
and take the real z component of E cross conjugate H in the existing
power normalization. Sum over incoherent channels. normal_pixel_W
retains local backflow. normal_absorber rejects negative absorbed power
at any pixel. Use scalar or y,x absorptance. Check full single coverage
and the signed flux outside the crop. No feedback from the termination.

```python
from os_physics import mesh, quadratic_heat
block = mesh.solve([5,1,1], [2.5e-6,1e-8,1e-7], "bench")
for port in (0,1):
    screen = instrument.normal_absorber(row, port, .25, exposure_s=1e-12,
        nodes_m=block["nodes_m"], faces=block["faces"]["z-"], origin_m=[0,0])
    heat = quadratic_heat.solve(block["nodes_m"], block["tetrahedra"],
        [0]*30, [1.], 300., initial_K=300., times_s=[0.,1e-12],
        capacity_J_m3K=[2e6], fluxes=screen["fluxes"])
    print(screen["absorbed_J"], heat["history"][0]["storage_W"]*1e-12)
```

Read-only OS Photonics 6966675077d6f40962834f53c248c364f0eb85b3,
synthetic TM launch. Full normal flux 0.371565 and 0.087535 W.
The single y pixel represents a chosen 10 nm strip. At constant power
over 1 ps the two insulated thermal meshes store 73.486 and 9.147 fJ.
This is a numerical energy check. The guide-to-free-space launch and
local absorption are approximations. No ultrafast material response.

按 transfer 的 Node 与补零示例得到 row。混合和掩膜前按端口单独终止，
勿与原包络吸热叠加。各正向频点按传播方向叉乘投影电场得阻抗归一磁场，
两场逆变换后取电场叉乘共轭磁场的 z 分量实部，再加非相干分量。保留
局部回流，若吸收为负拒绝映射。给统一或逐像素吸收率，核对单次完整覆盖
与裁剪外有符号通量。只读跨仓合成 TM 模式，单行代表指定 10 nm 宽条带。
两端口全窗法向通量 0.371565、0.087535 W，恒功率 1 ps 分别储热
73.486、9.147 fJ。仅核算能量，导波出射与屏面吸收为近似，不含反馈或
超快材料响应。
