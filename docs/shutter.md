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

## Drive lag versus sensor clocks / 激励延迟与感光面时钟

```sh
python -c 'from benchmarks.drive_clock import model; import json; print(json.dumps(model([500.])))' | os-physics - --fields samples/0/exposures/0
python -m pip install scikit-fem
python benchmarks/drive_clock.py --far-only > far.json
python -m os_physics.identify far.json
python benchmarks/drive_clock.py > both.json
python -m os_physics.identify both.json
```

In [support_drive](solid_modes.md), optional exposure takes windows_s
as above and signed far_offset_s (default 0). Supply exactly two observe
nodes, near then far, on a line parallel to +x with identical y and z.
Their x separation sets the baseline. Each frequency sample separately
integrates its absolute z motions and reports exposures including shifted
windows. Fit a positive exposure/far_offset_s via [identify](identify.md).
Use samples/0/exposures/0/near_m, far_m, difference_m or reading_rad at
the desired indices. Avoid counting differences and the same raw data
as independent observations.

A common drive delay τ rotates every phasor by exp(−iωτ). Opening the far
shutter δ later gives a net exp(iω(δ−τ)). Even multiple frequencies cannot
separate the two times from far motion alone. Adding near data breaks
this symmetry when the local time derivative is informative. Check phase
wrapping separately.

Synthetic independent quadratic hex n=2 as above, τ=60 µs and δ=90 µs,
two consecutive 250 µs exposures starting at 0 before offset, independent
10 nm scales without added noise. Fit the n=1 linear tetrahedra at 250
and 500 Hz. Far alone has rank one. Both give rank two but fit 66.63 and
59.05 µs with χ²=238.16. Hold out 1000 and 1200 Hz. The latter second far
exposure predicts −2.028 µm against +11.604 µm. Mesh bias compromises
timing inference even with both channels. No measured calibration.

support_drive 可给 exposure，含上述 windows_s 和有符号 far_offset_s（默认零）。
observe 按近、远顺序给两个 y、z 相同、x 递增的节点，基线取 x 差。每个频率
独立积分绝对 z 位移，输出错时后的窗口。辨识路径见上，限正偏移估值。
不要把差值与原始观测当独立数据。共同激励延迟 τ 和远端推迟 δ 在远端只以
差值出现，多频也不能分离。近端时间导数足够时可消除此退化，仍要检查绕相。

合成独立二次六面体 n=2，τ=60 µs、δ=90 µs，错时前从零开始连续曝光两次，
每次 250 µs，假定独立尺度 10 nm，未加噪。一次四面体 n=1 在 250、500 Hz
仅远端秩一，双点秩二却拟合为 66.63、59.05 µs，χ²=238.16。留出 1000、
1200 Hz，后者第二次远端预测 −2.028 µm，对照 +11.604 µm。网格偏差仍影响
时序辨识，未经实测。

## Compare a flexible root / 柔性根部空间对照

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/drive_space.py --n 1 --hz 500 1200 4000
OPENBLAS_NUM_THREADS=1 python benchmarks/drive_space.py --n 3 --spring 9e7 --tolerance 1e-6
python benchmarks/drive_space.py --emit | os-physics - --fields samples/2/exposures/0
```

Keep the preceding clocks and apply 1 µm base motion to a uniform z spring
bed over the 30 × 20 mm root. Hold x and y there. --spring is the **total**
in N/m. Distribute by tensor trapezoid on the linear tetrahedra. Integrate
the independent Q2 face stiffness by Gaussian quadrature and apply damping
only to the solid. Use the optional scikit-fem dependency above unless
emitting a forward case. Both mesh orders change with n as above.

--tolerance in rad sets flags per exposure for proximity to zero, disagreement
between spatial models and four-mode truncation error. Check each probe
phasor against tolerance × 90 mm as a separate small-angle scale.
Also flag opposite signs, drive between the first modes and whole-cycle
averaging. Empty flags describe these samples only. Higher resonances
and frequencies between samples can remain unresolved.

For 90 MN/m and 1 µrad at 1200 Hz the first window gives:

| n | tet first Hz | hex first Hz | tet µrad | hex µrad |
|---|---:|---:|---:|---:|
| 1 | 1527.80 | 1095.74 | −0.734 | +23.789 |
| 2 | 1240.91 | 1090.59 | −83.520 | +23.163 |
| 3 | 1163.76 | 1089.90 | +22.638 | +23.082 |

At n=3, the first window differs by only 0.444 µrad but the far phasor
differs by 16.97 µm and the second window by 136.20 µrad. At 500 Hz
both windows clear these checks at n=3. At 4000 Hz each spans a full
cycle. Synthetic approximation comparisons without measurement or bounds.

沿用上节时序，30 × 20 mm 根部固定 x、y，均匀 z 弹簧床基座振幅 1 µm。
--spring 为总刚度 N/m。一次四面体按二维梯形公式分配，独立二次六面体
用高斯积分组装面弹簧，只有实体贡献阻尼。除 --emit 外需安装上述 scikit-fem。

--tolerance 用 rad，逐窗标记近零、空间差、四阶截断差，另用容差乘
90 mm 检查各探针复位移，标出反号、跨一阶共振及整周期相消。上表为
90 MN/m、1 µrad、1200 Hz 第一窗。n=3 首窗仅差 0.444 µrad，远端相量
差却达 16.97 µm，次窗差 136.20 µrad。500 Hz 同网格两窗均未触发提示，
4000 Hz 两窗均整周期相消。仅合成离散频点对照，不覆盖高阶共振或频间
行为，未给出误差上界或实测验证。

## Frequency holdouts / 跨频留出

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/drive_holdout.py --n 2
python benchmarks/drive_holdout.py --n 2 --grid 490 510 1080 1100 1190 1210 1518 1538 3990 4010 5270 5290
```

Keep the flexible root, clocks and 1 µm drive above. Remove the known 60 µs
lag, linearly interpolate complex z displacements between --grid knots in Hz,
then restore the lag at each disjoint --held frequency. Use strictly increasing
positive lists and bracket every holdout. Compare against direct solves there
on the same tetrahedra and independent Q2 hexes (--hex 2 by default, requires
scikit-fem). The first four undamped frequencies give context only. No mode
pairing, repeated-root resolution or guarantee of peak coverage is implied.

Read the two original windows followed by a quarter-cycle control starting
at zero. Apply far_offset_s to the nominal far times in windows_s. In rad,
interpolation = predicted − direct tet, spatial = direct tet − direct hex.
Their sum is total. Four-mode minus direct tet is separate for the original
pair. The analogous probe differences in m are complex magnitudes and do
not add. With both meshes at n=2, these are first-window differences in µrad:

| Hz | interpolation, default grid | interpolation, ±10 Hz | spatial |
|---:|---:|---:|---:|
| 500 | −1.400 | −0.002 | +0.945 |
| 1090 | +13.017 | −0.130 | +984.574 |
| 1200 | +86.511 | −9.487 | −106.683 |
| 5280 | −0.013 | −0.0001 | −0.480 |

At 1200 Hz the finer bracket increases absolute total error by removing
cancellation. At 4000 Hz both full-cycle windows hide a −47.158 µrad
default-grid total difference in the short control. These synthetic spot
checks address response interpolation with known timing and fixed amplitude.
They do not test measured drive spectra or bound continuum errors.

沿用面弹簧、时钟与 1 µm 基座激励。去掉已知 60 µs 延迟，按 --grid 的
Hz 节点线性插值复位移，在独立 --held 频点恢复延迟。两列均为严格递增
正频率，留出点须严格在节点之间。独立二次六面体默认 --hex 2，需
scikit-fem。前四个无阻尼频率仅供定位，未做模态配对或重根分辨。

前两窗沿用原曝光，第三窗从零起持续四分之一周期。远端时刻另加
far_offset_s。插值项为预测减四面体直接解，空间项为四面体直接解减
六面体直接解，两项相加得到总差。四模态截断差仅列原两窗，单独看。
探针相量差取模，单位 m，不能直接相加。上表为两侧 n=2 首窗差值
（µrad）。1200 Hz 加密后相消减弱，总差绝对值反增。4000 Hz 默认网格
两窗整周期相消，短窗总差却达 −47.158 µrad。仅合成离散点对照，
未验证实际驱动谱、峰值覆盖或连续体误差界。
