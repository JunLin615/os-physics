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
