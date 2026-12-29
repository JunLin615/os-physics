# Independent shutters / 双面独立曝光

```sh
os-physics examples/planes.json --fields reading_rad,common_rad,local_rad,residual_rad
os-physics examples/shutter.json --fields exposures
python benchmarks/shutter.py | os-physics - --fields exposures
python -c 'from benchmarks.shutter import exposure, solve; print([solve(exposure(n))["exposures"] for n in (1,2,3)])'
```

Use [planes](pad_planes.md) for a snapshot. For each time sample take
near.total_m and far.total_m once, including rigid motion. Pass those
bench-z traces to shutter via os_physics.solve or the CLI. Each channel
takes increasing times_s and z_m, optional tones or tones alone. Each
tone is [Hz, peak real m, peak imaginary m] with exp(+iωt), sharing
the time origin. Sum only simultaneous components. Do not combine
alternative sweep cases or add vibration already present in the trace.

Each windows_s row gives near start, near stop, far start, far stop.
Integrate linearly interpolated samples over the covered interval and
add each tone's midpoint value times sinc(f × duration), with
sinc(x)=sin(πx)/(πx). Uniform illumination and sensitivity. Report
atan2(mean near − mean far, baseline_m) for a fixed +x beam.
Averaging angles as in pad_exposure can differ for large excursions.
No extrapolation, clock estimation, optical propagation or correction for
undersampled motion. Include frame and source, and label synthetic data.

Identical 10 Hz motion plus drift in the example cancels synchronously.
A 25 ms far delay gives +10.232 µrad for 25 ms exposures and −2.500 µrad
over one cycle because the drift remains. The synthetic cantilever has
1 µm z base motion at 1 kHz. Probe top centerline at x=30 and 120 mm.
For 250 µs synchronous exposures starting at zero, n=1,2,3 gives
−5.22, −13.76, −20.75 µrad. Delay the far start by 250 µs and get
+20.51, +30.37, +38.16 µrad. Grid (8n,2n,2n) is unresolved in magnitude.
A full period cancels on every grid and cannot validate the amplitude.

单帧用 planes，分别取 near、far 的 total_m（已含共同运动），按时间
传给 shutter。两通道各自给递增 times_s 和台架 z 位移 z_m，可叠加或单独
使用 tones，每行为频率 Hz、峰值实部 m、虚部 m，共用时间原点与正指数约定。
勿重复加入已有振动或叠加互斥的扫频工况。windows_s 每行依次为近端开闭、
远端开闭时刻（秒）。只在样本覆盖内分段线性积分，谐波用中点值乘上述
归一化 sinc。固定 +x 光束、均匀曝光，先取均值再按标称间距算角，
大运动下与先求角再平均可能有差异。不估计时钟或补偿漏采，不含光学传播。

合成共同振动与漂移同步相消，远端晚 25 ms，曝光 25 ms 得 +10.232 µrad，
曝光一周期仍有 −2.500 µrad 漂移。合成悬臂基座沿 z 以 1 kHz 振动 1 µm，
顶面中线 x=30、120 mm 采样。网格 (8n,2n,2n)，n=1、2、3，零时开始同步
曝光 250 µs 得 −5.22、−13.76、−20.75 µrad，远端推迟 250 µs 得 +20.51、
+30.37、+38.16 µrad。幅值尚未收敛，整周期均值为零无法核验振幅。未经实测。

## Relative timing in the pad cycle / 支承热循环错时

```sh
python benchmarks/pad_timing.py --n 2 --count 32
python benchmarks/pad_timing.py --n 3 --count 16 --offsets -30 -20 -15 -10 0
python benchmarks/pad_timing.py --emit outer --n 1 --count 8 --offsets 0 | os-physics - --fields exposures/0
```

Keep the [pad pulse and probes](pad_planes.md), subtract each probe's own
preload z and use 31–41 s for near. Shift both far endpoints by offset_s.
At n=2 with 16 steps per leg the absolute outer minus absolute inner
angle changes from +2.200 µrad at zero offset to −0.685 µrad at −20 s.
For a sign change between adjacent requested offsets, crossing_s reports
one bracketed root on the interpolated traces. Between −20 and −15 s
it is −16.88, −15.68 and −15.20 s for n=1,2,3. Doubling only time
resolution at n=2 gives −15.76 s. No guarantee of finding all roots.
These deliberately staggered synthetic windows sample different heating
states. The crossing is neither a measured clock error nor a timing limit.

沿用热循环和两探针，各扣自身预紧后的 z 坐标。近端固定 31–41 s，远端开闭
同时平移 offset_s。n=2 每程 16 步，外减内绝对角从同步的 +2.200 µrad 变为
提前 20 s 时的 −0.685 µrad。相邻输入偏移间变号时，在插值时程上求一个根。
−20 至 −15 s 间，n=1、2、3 得 −16.88、−15.68、−15.20 s，n=2 仅加倍时间
分辨率得 −15.76 s。可能漏根。此处故意错开观测不同热状态，未测时钟偏差，
也不能从交点推出允许误差。

## Frequency and spatial error / 频率与空间误差

```sh
python -m pip install scikit-fem
OPENBLAS_NUM_THREADS=1 python benchmarks/shutter_reference.py
```

Compare the linear tetrahedra above to independent quadratic hexahedra
(4n,n,n) with the same node counts along each axis. Use consistent mass,
relative motion forced by ω²M times the rigid translation and add that
translation once before sampling. Integrate the complex exponential by
endpoint subtraction. Both exposures last 250 µs at every frequency,
first synchronous and then with the far shutter delayed 250 µs.
complex_error_m is the magnitude of the phasor difference at each probe.

| n | tet first Hz | hex first Hz | tet 1200 Hz synchronous µrad | hex 1200 Hz synchronous µrad |
|---|---:|---:|---:|---:|
| 1 | 1677.91 | 1146.24 | −8.05 | +68.49 |
| 2 | 1311.79 | 1134.68 | −44.06 | +59.90 |
| 3 | 1218.69 | 1132.20 | −333.65 | +58.30 |

At 1200 Hz the meshes put the drive on opposite sides of the first mode.
At n=3 the far probe discrepancies at 500, 1000 and 1200 Hz are 0.0614,
2.297 and 56.31 µm. Agreement on the sign at 500 Hz does not transfer
across the resonance. These are synthetic differences between approximations,
with no measured damping or certified magnitude. See also the [pulse
comparison](pulse_planes.md).

独立二次六面体 (4n,n,n) 与一次四面体各轴节点数相同。用一致质量与
ω²M 乘刚体平移作为相对载荷，采样前只加回一次平移，复指数用原函数
端点差积分。各频率均曝光 250 µs，先同步再将远端推迟 250 µs。表列
第一固有频率与 1200 Hz 同步读数。两网格将 1200 Hz 放在一阶模态两侧，
加密反而放大差异。n=3 远点在 500、1000、1200 Hz 的复位移差模分别为
0.0614、2.297、56.31 µm。低频同号不能外推到共振附近。合成近似对照，
阻尼未经实测，未认证幅值。另见[时域脉冲](pulse_planes.md)。
