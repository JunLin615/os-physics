# Ringdown exposure · 脉冲后的双面读数

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/pulse_planes.py
python benchmarks/pulse_planes.py --emit 8 > /tmp/plane-base.json
python -m os_physics.base_response /tmp/plane-base.json
python -m unittest discover -s tests -p test_pulse_planes.py
```

Use the synthetic [cantilever](solid_modes.md) in bench axes, 120 × 30 × 20 mm,
fixed at x=0 relative to the translating base. E=70 GPa, ν=.3, density
2700 kg/m³, Rayleigh coefficients 2/s and 2 µs. Use 8n × 2n × 2n bricks,
six tetrahedra per brick. Start from rest and prescribe triangular +z
acceleration reaching 1 m/s² at T=1/1024 s and falling to zero at 2T.
Use m steps per T. Expose both sensors uniformly from 2T to 2.25T.
Average displacements before fitting the [two footprints](pad_planes.md).
Observe z=20 mm at x=0,30,60,90,120 and y=0,15,30 mm. Fit near and far
to the first and last two columns respectively. Probe x=30 and 120 at
y=15 mm. The base coasts by T(t−T) metres for unit peak acceleration.
This common displacement cancels for synchronized shutters.

Reference the same finite element system using every mode and per-ramp
matrix exponentials. In the exposure the relative force is zero.
Integrating M ü + C u̇ + K u = 0 gives
K mean(u) = −(M Δv + C Δu)/(T/4) on free coordinates. This needs only
two endpoint states and avoids shutter sampling error. Apply the same
two-probe angle to the mean. Subtract that result from a trapezoidal
average of modal displacements converted to angle to obtain sampling
error. Subtract the sampled modal angle from the Newmark reading to
isolate integration error. Each row below is in nrad.

| n | m | reading | Newmark error | sampling error | instantaneous end |
|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 6.327 | 15.584 | 15.158 | 2.199 |
| 1 | 8 | −24.403 | −3.448 | 3.460 | −41.356 |
| 1 | 16 | −30.955 | −7.376 | .836 | −6.944 |
| 1 | 32 | −26.464 | −2.257 | .208 | 4.522 |
| 1 | 64 | −24.952 | −.589 | .052 | 7.220 |
| 2 | 32 | 18.619 | 1.610 | −.088 | −34.586 |
| 2 | 64 | 17.499 | .424 | −.022 | −37.462 |
| 2 | 128 | 17.198 | .107 | −.005 | −38.153 |
| 3 | 64 | 28.896 | — | — | .704 |
| 3 | 128 | 29.036 | — | — | .335 |

For n=1 and 2 the reference changes from −24.415 to +17.097 nrad.
At n=1,m=8 two errors almost cancel. At n=2 both decrease about fourfold
per halving. Even at n=3,m=128 the +29.036 nrad exposure includes
+24.875 common, +4.256 local and −.095 residual. The shift between
meshes exceeds the last temporal change. No full modal check for n=3.
No spatial error bound, continuum reference or hardware validation.

合成悬臂尺寸 120 × 30 × 20 mm，x=0 端随基座平移。杨氏模量 70 GPa，
泊松比 .3，密度 2700 kg/m³，瑞利阻尼系数 2/s 和 2 µs。8n × 2n × 2n
个砖体各分六个四面体。由静止沿 +z 施加三角加速度，T=1/1024 秒到达
1 m/s²，2T 降至零。每段 m 步，2T 至 2.25T 同步曝光，先平均位移再拟合。
顶面 15 点 x 取 0、30、60、90、120，y 取 0、15、30 mm。前后各两列
独立拟合，探针在 y=15 的 x=30 和 120 mm 处。同步读数抵消共同基座平移。

同一网格用全模态矩阵指数求首末状态。曝光期间相对方程无外力，按上式
积分求平均位移与角度，避免时间采样。表中依次为曝光读数、同采样下
Newmark 与模态之差、模态梯形求积与端点积分之差、曝光结束瞬时值，
均为纳弧度。n=1、m=8 两项误差几乎抵消。n=2 步长减半时两项约缩为
四分之一。前两档网格参考值由 −24.415 变为 +17.097。n=3、m=128 时
共同、局部和残余分别为 +24.875、+4.256 和 −.095。空间变化仍大于
末次时间加密变化。第三档未做全模态检查，无连续体误差界或样机验证。
