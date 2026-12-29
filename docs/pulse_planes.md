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

## Frequency and gain · 频率与增益

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/ringdown_modes.py
python -m unittest discover -s tests -p test_ringdown_modes.py
```

A second check uses six lowest sparse modes. For each natural frequency
ω in rad/s set d = (2 + 2e−6 ω²)/2, b = √(ω²−d²), p = −d+ib.
The impulse response is Im(exp(pt))/b. The unit triangular acceleration
pulse is the convolution of two width-T rectangles divided by T.
Integrating at 2T and averaging over the following T/4 gives relative
displacement per unit participation

    H = −Im[ (exp(pT)−1)² / (T p²) × (exp(pT/4)−1)/(pT/4) ] / b.

For each mass-normalized shape multiply H by its +z participation
(including fixed-node mass coupling) and near minus far z amplitude.
This dimensionless multiplier G is independent of eigenvector sign.
Sum displacements before applying atan2 with 90 mm separation.

| model | first Hz | G | first nrad | six nrad |
|---|---:|---:|---:|---:|
| n=1 | 1677.91 | −1.315 | −24.296 | −24.415 |
| n=2 | 1311.79 | −1.376 | 17.084 | 17.097 |
| n=3 | 1218.69 | −1.385 | 29.073 | 29.079 |
| Euler–Bernoulli | 1142.39 | −1.414 | 18.058 | — |

From n=1 to 2 replacing only the first frequency, including its Rayleigh
decay, shifts the first-mode reading by +40.621 nrad. Replacing G next
adds +.760 nrad. Six modes agree with the endpoint integral to .00001
nrad on those two grids. At n=3 six modes exceed the m=128 Newmark
reading by .043 nrad, combining truncation and time errors.

For the separate uniform beam use the first clamped-free bending shape
([Whitney, frequency equation and modes](https://emweb.unl.edu/Mechanics-Pages/Scott-Whitney/325hweb/Beams.htm)).
Solve 1+cosh(β)cos(β)=0 on [1,2] and use ω = β²√(EI/ρA)/L².
For unnormalized shape φ, G = [φ(L/4)−φ(L)] ∫φ dx / ∫φ² dx.
The span is only six thicknesses. Shear deformation, rotary inertia and
3D restraint effects are omitted in this beam calculation. Its reading
is a model comparison, without an accuracy guarantee for the solid.

另取稀疏系统最低六阶。三角脉冲为宽度 T 的两个矩形卷积后除以 T。
逐模态将脉冲响应与曝光积分化为上式，乘以质量归一振型的 z 向参与量
及近减远振幅组成的增益 G，累加位移后求角。首阶频率由 n=1 换成
n=2 并同步改变瑞利衰减，读数变化 +40.621 纳弧度，再换增益仅增加
+.760。前两网格六阶与端点积分相差小于 .00001 纳弧度。第三档六阶
比 m=128 的 Newmark 高 .043 纳弧度，含模态截断和时间误差。
另按上引资料的悬臂特征方程求均匀梁首阶，振型积分给出增益。
跨厚比仅六，梁模型忽略剪切、转动惯量和三维约束效应，限作独立对照。
