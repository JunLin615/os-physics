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

## Coherent base spectra / 同步基座谱

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/drive_spectrum.py --emit | os-physics - --fields exposures,spectrum/coverage
python benchmarks/drive_spectrum.py
```

Supply shutter with spectrum in place of near and far, or call
`os_physics.shutter.synthesize(**spectrum)` for probe tones alone.
lines_Hz lists simultaneous lines, strictly increasing from a nonnegative
frequency. Each named member of inputs gives two independently sampled tables
and an optional delay_s. Rows are:

- base_m — Hz, real and imaginary peak base displacement in m
- transfer — Hz, near real, near imaginary, far real, far imaginary, all
  dimensionless bench-z response per unit input in that support pattern

Use one time origin and exp(+iωt). Tabulate without the explicit delay.
Interpolate real and imaginary parts separately on each increasing grid,
multiply by exp(−iω delay_s) and sum products across inputs. Coverage gives
each bracket in Hz, with equal endpoints for exact matches. No extrapolation.
The input spectrum is a deterministic line amplitude function, with no PSD,
bin-width scaling or assumption that unsampled peaks are resolved.

The synthetic example uses the same 90 MN/m root and 90 µs far offset.
Drive the held lines 500, 1200 and 4000 Hz together with
0.25 µm / (1 − r² + 0.16i r), r = f/(1150 Hz), plus 60 µs delay.
Interpolate the base at ±150, ±100, ±150 Hz respectively and transfer at
±10 Hz. Compare to direct tetrahedra at all three lines. Vary one table
at a time from direct, then report the remaining interaction from varying
both. Spatial is direct tetrahedra minus independent Q2 with endpoint
integration (requires scikit-fem). All four terms sum to total in radians.

| n=2, duration µs | base µrad | transfer µrad | interaction µrad | spatial µrad | total µrad |
|---:|---:|---:|---:|---:|---:|
| 250 | +1.766 | −2.238 | −3.835 | −210.809 | −215.116 |
| 62.5 | −101.066 | +9.577 | −9.168 | +19.178 | −81.479 |

The largest term changes with exposure. Both predicted signs differ from
Q2. These are synthetic comparisons without measurements or error bounds.

用 spectrum 替代 near、far，或单独调用上述 Python 函数。lines_Hz
给出同时存在的离散谱线。inputs 每个命名输入提供 base_m（频率 Hz、
基座峰值位移实虚部 m）与 transfer（频率 Hz、近端及远端各自 z 位移
对该输入位移的无量纲复响应，实部在前）。共用时间原点与正指数约定。
各表和目标频率均非负严格递增。分别线性插值复数，再施加表外的
delay_s 延迟，各输入相干相加。coverage 返回每个插值区间，命中节点
时两端相同。禁止外推。仅限确定性线谱，不做功率谱密度换算。

合成例沿用 90 MN/m 面弹簧与远端晚 90 µs。上述基座谱另加 60 µs 延迟，
同时激励 500、1200、4000 Hz。基座分别用 ±150、±100、±150 Hz 节点，
传递函数用 ±10 Hz 节点。以三频直接四面体解为基准，分别替换两张表，
同时替换后剩余为交互项。空间项为直接四面体减独立二次六面体端点积分，
需 scikit-fem。四项和为总差。短窗最大差项转为基座谱插值，两窗预测
均与六面体反号，不能确定方向。无实测或误差上界。

## Root stiffness distribution / 根部刚度分布

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/drive_graded.py
python benchmarks/drive_graded.py --emit | os-physics - --fields samples/1/exposures
```

Keep a 90 MN/m z bed, 1 µm drive, 60 µs lag, 90 µs far offset and
62.5 µs exposures. Multiply the uniform areal stiffness by
1 + g(2y/0.03 − 1), y in m, --grade g in [−1,1]. Integrate the density
against tensor linear hats for diagonal nodal springs. Their sum and
y centroid (15 + 5g mm) match the continuum. Compare uniform and both
signs to Q2 face integration (requires scikit-fem except for --emit).
The frequencies are separate sweeps.

At n=2, 1090 Hz, g=0,+0.9,−0.9, Q2 gives −670.879, −538.408,
−538.408 µrad. Its first mode moves from 1090.587 to 1089.669 Hz.
Tetrahedra give −43.910, −44.049, −44.371 µrad. Centerline probes
should be invariant under y reflection. At 1200 Hz the two reflected
tetrahedral results differ by 5.509 µrad and both disagree in sign with
Q2. The spatial comparison includes spring discretization. Maximum
absolute tetrahedral power imbalance across 12 cases is below 1.2e−13 W.
Synthetic only, insufficient evidence to rank support layouts.

总刚度 90 MN/m，沿 y 施加上述线性梯度。对张量积线性帽函数积分，
节点弹簧保持总刚度和质心。基座 1 µm，延迟 60 µs，远端晚 90 µs，
曝光 62.5 µs。各频率单独激励。除 --emit 外需 scikit-fem 做独立 Q2
面积分。1090 Hz 下，均匀至偏置使 Q2 一阶频率从激励以上移至以下。
中心线观测应不受左右反射影响，但 1200 Hz 两侧偏置四面体差
5.509 µrad，且与 Q2 反号。空间差包含弹簧离散差。12 例四面体
功率不平衡绝对值均低于 1.2e−13 W。合成数据，不能据此给支承排序。

## Random displacement cross spectra / 随机位移互谱

`os-physics examples/shutter_random.json --fields exposures,linear_covariance_rad2`

Use cross_spectrum alone for zero-mean stationary motion. List inputs
in matrix order with unique name, transfer (Hz and near/far dimensionless
complex gains as above) and optional delay_s. Supply strictly increasing
nonnegative frequencies_Hz with at least two points. At each frequency
real_m2_Hz and imag_m2_Hz specify the entire one-sided displacement
density matrix in m²/Hz, Sᵢⱼ = E[Xᵢ conj(Xⱼ)] per Hz with exp(+iωt).
Require Hermitian positive semidefinite matrices, real at zero frequency.
Zero power implies a zero row and column. After power normalization,
negative eigenvalues down to −1e−12 are rounded to zero. Give delay
only once, either in the input phases or explicitly in the transfer.

Interpolate complex gains on this grid and apply exp(−iω delay).
The unfiltered near/far probe density is H S Hᴴ. For each probe window
multiply its row of H by sinc(f duration) exp(iω midpoint), using
normalized sinc. The difference of these rows divided by baseline is
the **linearized** angle gain. The real part of the filtered cross
density integrated by the trapezoid rule gives linear_covariance_rad2
in window order. Diagonal square roots give linear_rms_rad. Only the
supplied frequency band contributes. No extra factor of two, no spectral
lines, no prediction of nonlinear angle statistics or peak excursions.
Refine the grid for resonances, rapid phase changes and shutter zeros.
Storage for the window covariance grows quadratically with window count.

Choose independent unit-density sources U, V. The synthetic example
takes 10 nm/√Hz times U and (−0.8i U + 0.6 V) across 80–125 Hz.
For 2 ms exposures the tabulated three-point estimate is 0.883272 µrad
RMS when simultaneous, 0.419007 µrad when far opens 2.5 ms later.
These coarse quadrature examples test phase conventions, without
measurement or a band convergence claim.

零均值平稳随机运动单独使用 cross_spectrum。inputs 按矩阵顺序给唯一名称、
传递表和可选时延。至少两个递增非负频率点。每频给出完整单边位移互谱矩阵
的实部和虚部，单位 m²/Hz，右侧分量取共轭，零频为实。要求厄米半正定，
零自谱对应行列必须为零。按各通道自谱归一化后最小至 −1e−12 的负特征值
按零处理。时延不要重复计入。上式给出两测点滤波前互谱，逐窗考虑曝光时长
及中点相位，近减远除以基线得到小角度线性响应。按输入频带梯形积分，无额外
倍乘，得到跨窗实协方差及均方根。输出另含各窗角功率谱与传递插值区间。
未估计非线性角分布或峰值。共振、相位快变和滤波零点附近应加密。上例仅合成
三点积分，2 ms 同步与远端晚开 2.5 ms 分别得 0.883272 和 0.419007 µrad，
未经实测或频带收敛验证。

## Multi-input structural response / 结构多输入响应

```sh
os-physics examples/support_random.json --fields displacement_rms_m,input_W,damping_W,linear_covariance_rad2
```

In support_drive give cross_spectrum as above, replacing each transfer by
a real dimensionless pattern in fixed DOF order. Patterns can overlap.
Use per-channel delay_s only, with no other drive or audit_modes. The
solver factors one dynamic stiffness per frequency for all input columns,
including prescribed constraints and spring bases. It returns dimensionless
transfer_real and transfer_imag (Hz index, observe index, xyz, channels),
including delay, and max_residual_N_m per frequency before density weighting.
For shutter reuse, omit the delay already in these gains.

displacement_rms_m covers every node and component. reaction_rms_N and
signed support_power_W follow fixed order. Integrate the real cross density
of reaction and base velocity without the peak phasor factor 1/2. Compare
input_W with damping_W and inspect imbalance_W_Hz before integration.
Optional exposure uses the same aligned +x pair and far_offset_s as for
tones. Without exposure, observe may contain any subset of nodes. The
synthetic five-point spring example gives 10.0471 µW input and 6.22437 µrad
synchronous RMS, dominated by the lower band edge. Check frequency and band
sensitivity before interpretation. No measured validation.

support_drive 的 cross_spectrum 沿用上述约定，把各 transfer 换成按 fixed
顺序的实数无量纲 pattern，允许叠加。仅用各输入 delay_s，不并用其他驱动
或 audit_modes。每频分解一次动刚度，联解硬约束和弹簧基座。无量纲复传递
按频率、observe、xyz、channels 排列，已含延迟，转交 shutter 时勿重复。
max_residual_N_m 是各频未加谱权重的最大平衡残差，单位 N/m。

输出全节点各向位移均方根、按 fixed 顺序的反力均方根和有符号输入功率。
反力和基座速度互谱实部积分无需峰值相量的半系数。对比总输入与耗散，
并检查逐频功率差。可选 exposure 用 +x 对齐的两测点及远端时差，否则
可任选测点。合成弹簧例五点积分输入 10.0471 µW，同步均方根 6.22437 µrad，
低频端点占主导，需复查频率与频带敏感性，未经实测。

## Frequency refinement and band edges / 频率加密与频带边界

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/random_band.py
python benchmarks/random_band.py --emit | os-physics - --fields quadrature/8
```

In either cross_spectrum set subdivisions to a power of two (default 1)
per original interval. Interpolate the input density matrix linearly.
support_drive solves at **each** frequency, whereas shutter interpolates
tabulated gains. Both reapply delays at each frequency. The main result
uses the finest grid. With exposures and subdivisions > 1, quadrature
reports RMS and covariance at each doubling, including signed differences
from the preceding grid. Interpolation cannot recover missing input peaks.
Successive differences can change sign and give no error bound.

The preceding synthetic 8–16 Hz example has a mode at 8.00554 Hz.
For an independent frequency reference, write out the six-coordinate
mass and stiffness matrices for z0,z1,z2,x3,y3,z3. Solve dense systems
for the two independent random sources, integrate each shutter by the
exponential primitive and use adaptive Gauss–Kronrod quadrature split
at undamped modes. Spatial approximation stays fixed.

| samples | synchronous RMS µrad | far +12 ms RMS µrad | cross covariance error µrad² |
|---:|---:|---:|---:|
| 5 | 6.22437 | 6.04813 | +34.90389 |
| 129 | 1.47663 | 2.36850 | +0.12303 |
| 257 | 1.41327 | 2.31932 | −0.05575 |
| 1025 | 1.43157 | 2.33174 | −0.00343 |
| adaptive | 1.43279 | 2.33247 | reference |

The coarse grid reverses the ordering. Extending the same flat input
densities to 4–16, 8–32 and 4–32 Hz gives synchronous adaptive RMS
1.89680, 2.26252 and 2.58146 µrad respectively. Band choice still matters.
No measurements or continuum validation.

两种 cross_spectrum 均可给 subdivisions（默认 1，取 2 的整数次幂），
对每个原始区间等分，线性插值输入互谱矩阵。support_drive 逐频求解，
shutter 插值传递表，各自逐频施加时延。主结果取最细网格。加密且有曝光
时 quadrature 给出每次倍增的均方根、协方差与相对上一级的有符号差。
无法恢复输入漏峰，差值会变号，不能当作误差界。

合成例第一阶在 8.00554 Hz。独立写出上述六坐标质量和刚度矩阵，稠密
求解双独立源，用复指数原函数算曝光，在无阻尼模态处分段做自适应积分。
表列 8–16 Hz 同步和远端晚 12 ms 的均方根、两窗协方差减参照。粗网格
排序颠倒。同一平坦输入谱延伸到 4–16、8–32 和 4–32 Hz，同步参照变成
1.89680、2.26252 和 2.58146 µrad。未核查空间误差，未经实测。

## Random elastic stress / 随机弹性应力

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/random_stress.py --n 2
python benchmarks/random_stress.py --emit | os-physics - --fields element_fields/stress_rms_Pa/0
```

Set element_fields to true inside support_drive cross_spectrum. In input
tetrahedron order read elastic stress RMS (xx yy zz xy yz zx), RMS of the
instantaneous von Mises stress, mean stored strain energy and damping loss.
Form the invariant from complex stress differences **before** integrating
squared magnitudes. Opposite normal stresses can have equal RMS and
nonzero differences. The mean energy is half the integrated stress-strain
cross density times volume. Weight that density by stiffness_s × ω²
for damping, and compare summed loss to global damping_W. These quantities
exclude energy in support springs and any static preload.

Use the graded 90 MN/m bed above. Drive z in translation and a second
pattern varying linearly from −1 to +1 across y. Both are 10 nm/√Hz
on 400–600 Hz, nine points. The second input has the same quadrature
correlation as support_random and 100 µs delay. At n=1 the maximum
cell von Mises RMS for grades −0.9, 0, +0.9 is 34.96, 34.67, 36.42 kPa.
At n=2 it is 41.88, 48.41, 42.50 kPa. The ranking changes even though
summed loss differs from global by less than 3e−17 W. Synthetic only.
No mesh-independent peak, fatigue or failure prediction.

在 support_drive 的 cross_spectrum 内令 element_fields 为 true，按输入
四面体顺序取弹性应力分量均方根（xx yy zz xy yz zx）、瞬时等效应力的
均方根、平均应变能和阻尼耗散。先作复应力差，再对模平方积分，相反
正应力的均方根相同仍有非零差。应力应变互谱实部积分乘体积的一半得
平均储能，加权 stiffness_s × ω² 乘体积得耗散。均不含支承弹簧储能或静预载。

上述 90 MN/m 支承沿 z 平动并叠加沿 y 从 −1 到 +1 的分布，400–600 Hz
九点，两路均为 10 nm/√Hz，相关相位沿用 support_random，第二路延迟
100 µs。梯度 −0.9、0、+0.9 的最大单元等效应力均方根在 n=1 时分别为
34.96、34.67、36.42 kPa，n=2 时为 41.88、48.41、42.50 kPa。耗散加总
与全局差小于 3e−17 W，空间加密仍使排序变化。合成例，未测量，不能
推断收敛峰值、疲劳或失效。

## Sensor weights and reference motion / 测点权重与基准运动

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/random_footprints.py --n 2
python benchmarks/random_footprints.py --emit | os-physics - --fields motion,datum,footprints
```

For support_drive with cross_spectrum, optional exposure.footprints has
two rows of nonnegative weights in observe order. Each sums to one.
Use zeros for unused nodes. Overlap is allowed. Weighted centroids must
align along +x. Average complex z motions before filtering. spatial_rms_m
is the pre-shutter RMS scatter about each weighted mean, using the same
weights. It includes rigid tilt. Supply weights consistent with sensor
coverage and mesh quadrature yourself.

To separate reference motion, include at least three distinct noncollinear
global node indices from observe in exposure.datum_nodes. Use footprints
to select the sensor pair. Fit a translation and infinitesimal rotation
to xyz motion at these equally weighted reference nodes about their
centroid. datum reports the RMS vector misfit over nodes and frequency,
and smallest/largest singular value ratio for rotation (must exceed
1e−12). At the two sensor centroids subtract fitted z from actual z.
Apply the same shutter filters to each contribution. With matrices
A = motion.rigid_rad2, B = residual_rad2 and C = rigid_residual_rad2
(rigid window i, residual window j), full covariance is A+B+C+Cᵀ.
Residual includes all departures from that particular rigid reference.

In the +0.9 graded example integrate two top lines across y using trapezoid
weights. Fit all root nodes. At n=1,2, switching from midpoint to line
changes RMS by +0.582,+0.495 nrad while the line result shifts from
0.51732 to 0.63872 µrad across meshes. At n=2 the variance in µrad²
is 0.19555 + 0.15344 + 2 × 0.02949. The datum fit RMS is 3.50 nm.
Synthetic, spatially unresolved, with no optical calibration.

support_drive 随机互谱可给 exposure.footprints，近、远两行各按 observe
顺序给非负权重，行和为一。可重叠，不用的节点给零。两质心沿 +x 对齐。
先平均复 z 位移再滤波。spatial_rms_m 是曝光前相对各自加权平均的均方根
离散量，含刚体倾斜。用户按感光覆盖与网格积分选权重。

exposure.datum_nodes 给 observe 中至少三个互异不共线的全局节点编号，
用 footprints 选测点。以基准质心为中心，用等权 xyz 位移拟合平移与微小
转角。datum 报告跨节点与频率的矢量拟合均方根和转动矩阵最小与最大
奇异值之比（须大于 1e−12）。两测点减去对应质心拟合 z，再分别施加
同样曝光滤波。上式 C 的行是刚体窗，列是残差窗，总协方差须计入双向
交叉项。残差含相对所选基准的一切偏离。

沿用 +0.9 梯度例，顶面两条横线沿 y 梯形积分，以根部全部节点为基准。
n=1、2 时中点改线平均分别改变 +0.582、+0.495 nrad，跨网格线平均
从 0.51732 变到 0.63872 µrad。n=2 方差分解如上，基准拟合均方根
3.50 nm。合成例，空间未收敛，未做光学校准。

### Fixed sensor grid / 固定采样阵列

```sh
python benchmarks/footprint_reference.py --patch --n 2
python benchmarks/footprint_reference.py --patch --emit | os-physics - --fields exposures,datum
```

Install scikit-fem for the comparison. Without --patch use the n=1 line taps
on every mesh. With --patch use two 30 × 30 mm top arrays centered at
x=30 and 105 mm, y=15 mm. Use three taps per axis with weights (1,2,1)/4,
and nine equally weighted root references. These are discrete sensors.
Keep input band, delays and taps fixed. The Q2 hex reference integrates
the graded foundation consistently and solves two complex loads. Check
the P1 tetrahedron result independently using a six-column rigid fit,
harmonic primitives and the full complex input spectral matrix.
Transfer and phase differences are maxima over sampled frequencies
(rows near/far, columns translation/edge). Phase is unreliable near zeros.

| n | P1 RMS µrad | Q2 RMS µrad | Q2 first Hz | P1/Q2 datum RMS nm |
|---|---|---|---|---|
| 1 | 0.59758 | 0.82679 | 1095.03 | 3.833 / 3.483 |
| 2 | 0.70670 | 0.83347 | 1089.67 | 3.863 / 4.071 |

Synthetic patch, 400–600 Hz, 25 Hz spacing. At n=2 rigid variances
are 0.282 and 0.283 µrad², residual variances 0.144 and 0.295 µrad².
Both the solid and support discretizations differ. Agreement of the
rigid terms alone cannot establish accuracy. No measured validation.

对照需 scikit-fem。默认固定 n=1 横线测点，--patch 改为顶面两个
30 × 30 mm 离散阵列，中心 x=30、105 mm，y=15 mm。每轴三点权重
(1,2,1)/4，根部九点等权。二阶六面体一致积分梯度弹簧，求解两路
复载荷。另用六列刚体拟合、谐波原函数和完整互谱矩阵复核一阶
四面体读数。传递和相位差按频率取最大值，行按近远，列按平动、
边缘驱动，幅值近零时相位不可靠。表中面片为合成 400–600 Hz，
间隔 25 Hz。n=2 刚体方差为 0.282 和 0.283 µrad²，残差方差却为
0.144 和 0.295 µrad²。支承与实体离散均有变化，刚体接近不足以
说明读数已收敛。没有实测。

### Truncation of a sampled band / 频带截断

```sh
python benchmarks/resonance_cutoff.py --emit | os-physics - --fields bands
python benchmarks/resonance_cutoff.py --subdivisions 256
```

In shutter or support_drive with exposures, supply cross_spectrum.bands_Hz
as a list of [low,high] pairs within the input range. Each result in bands
reports the retained linear_rms_rad and three cross-window covariances
in rad². Add below_covariance_rad2, linear_covariance_rad2 and
above_covariance_rad2 to recover the full sampled covariance. Each request
is independent, so overlapping bands can double-count variance. Endpoints
between samples integrate the linear interpolant of the filtered spectral
moments. This postprocessing cannot resolve a missed peak or infer power
outside input coverage.

For the synthetic n=1 patch with the same flat input matrix extended
to 800–1800 Hz, 129/257/513 samples give P1 RMS 46.3986/46.3976/46.3976 µrad
and Q2 RMS 48.4914/48.4768/48.4774 µrad. At 513 samples the PSD peaks are
at 1528.52 and 1094.92 Hz. Keeping only 800–1200 Hz retains 0.415% and
97.195% of variance, respectively. Similar full-band RMS hides a large
shift in resonance. The spatial error remains unresolved.

shutter 和含曝光的 support_drive 可给 cross_spectrum.bands_Hz，
每行 [下限,上限] 均须在输入谱内。bands 逐行返回带内角度均方根和
跨窗协方差。低侧、带内、高侧三项协方差相加恢复全频带结果。
各行独立计算，重叠频带直接相加会重复计数。非采样点端点按已滤波
谱矩线性插值积分，不能补回漏采共振或推断已知频带外功率。

合成 n=1 面片把平坦输入互谱延展至 800–1800 Hz，129、257、513 点
加密结果见上。513 点一阶和二阶角谱峰值分别在 1528.52 和 1094.92 Hz。
保留 800–1200 Hz 分别留下 0.415% 与 97.195% 的方差。全带读数相近
仍可能有明显的共振频移，空间误差尚未确定，未实测。

### Random modal audit / 随机模态截断核查

```sh
python benchmarks/modal_footprints.py
python benchmarks/modal_footprints.py --emit | os-physics - --fields audit/natural_Hz,audit/error_rms_rad
```

Set top-level audit_modes in support_drive with cross_spectrum. The direct
solution stays in place. For each input lift its static response, project
the remaining inertia and solid damping loads on the retained modes and
keep the full projected damping matrix. Apply the same input delays and
subtract the direct complex transfer before computing any error power.
audit.observed_error_rms_m follows observe order and xyz. With exposures,
error_rms_rad and error_covariance_rad2 measure the filtered difference
for the same input realization, so phase errors contribute even at equal
amplitudes. error_bands uses the requested bands_Hz.

For the synthetic n=1 patch, 257 points from 800 to 1800 Hz, changing
nodal springs to integrated triangle springs moves the P1 fundamental
from 1527.82 to 1527.58 Hz and the direct RMS from 46.398 to 46.279 µrad.
Keeping one then four modes on the integrated bed gives RMS discrepancies
of 0.265 then 0.0285 µrad. This small truncation error on one mesh leaves
the large shift relative to the Q2 hex frequency (1095.03 Hz) unresolved.

support_drive 随机互谱可在顶层指定 audit_modes。保留直接解，各输入
先求静态响应，再按保留模态投影惯性和实体阻尼载荷，保留投影阻尼
矩阵的非对角项。施加相同时延后先减去直接解复传递，再算误差功率。
audit.observed_error_rms_m 按 observe 顺序列 xyz。曝光误差均方根
error_rms_rad 和跨窗协方差 error_covariance_rad2 对应同一随机输入
实现下的响应差，幅值相等时仍能反映相位偏差。error_bands 按请求分带。

合成 n=1 面片在 800–1800 Hz 取 257 点。节点支承换成三角面积分后，
一阶四面体基频从 1527.82 变到 1527.58 Hz，直接解从 46.398 变到
46.279 µrad。面积分下保留一阶、四阶模态的误差均方根分别为 0.265、
0.0285 µrad。该网格上的模态截断误差小，仍未解决相对二阶六面体
1095.03 Hz 的基频偏差。未实测。

### Shared-drive transfer errors / 同源传递误差

```sh
python benchmarks/resonance_phase.py
python benchmarks/resonance_phase.py --emit | os-physics - --fields difference/bands,difference/exposures/0/linear_rms_rad
```

To compare two predictions or a prediction against measured transfer
tables, give reference_transfer alongside transfer for **every** input
in shutter.cross_spectrum. Use the same five columns, coordinate frame,
sensor definitions and gain units. Sample grids may differ but both must
cover all requested frequencies. A channel delay applies equally to both.
The original prediction stays at the top level. reference repeats the
spectral outputs for the reference tables. difference evaluates the
complex transfer difference against the same source matrix before
forming RMS, preserving phase and cross-channel correlation. For example,
reversing every transfer sign preserves both original RMS values while
doubling the RMS of the difference compared with either response.

shutter.cross_spectrum 的各输入可同时给 transfer 与 reference_transfer，
两表五列格式、坐标、测点与增益单位一致，频率网格可不同，均须完整
覆盖所求频率。输入延迟同时作用于两者。顶层保留原预测，reference
给参照结果，difference 先做复传递差再用同一输入互谱求均方根，
保留相位和通道相关性。若全部传递反号，两结果各自均方根相同，
而差的均方根为其中任何一个的两倍。

The synthetic graded P2/Q2 example uses scikit-fem and includes the
edge delay in the tables. At 1074–1106 Hz, 3/5/9/17 samples give RMS
differences of 11.432/9.531/9.348/9.352 µrad. At 17 samples the
individual RMS readings are 41.684 and 41.795 µrad, yet the maximum
tap-averaged transfer phase difference reaches 0.274 rad. The 1086–1094 Hz
interval alone contributes 7.271 µrad RMS difference. Neither solution
is treated as measured truth.

合成梯度例用 scikit-fem，传递表已含边缘时延。1074–1106 Hz 的
3、5、9、17 点差值均方根分别为 11.432、9.531、9.348、9.352 µrad。
17 点时各自读数为 41.684 和 41.795 µrad，但面片平均复传递的最大
相位差达 0.274 rad，单看 1086–1094 Hz 差值均方根已有 7.271 µrad。
两者均为数值参照，未实测。

### Band coherence of shuttered probes / 曝光面片的带限相干

```sh
python benchmarks/patch_coherence.py --emit | os-physics - --fields bands/0/probes,bands/0/linear_rms_rad
```

For each requested band, probes follows the exposure windows. After
footprint averaging and shutter filtering, integrate the one-sided cross
density near × conjugate(far) to get the complex moment Z in m².
Let a,b be the two band RMS displacements. correlation is Re(Z)/(ab),
coherence_squared is |Z/(ab)|² and phase_rad is arg Z. This integrates
**before** normalization and therefore responds to phase variation
within a band. A zero RMS makes all three null. Phase is also null at
zero cross moment and ill determined near zero. difference_rms_m uses
the integrated squared complex difference to preserve near cancellation.
Its square equals a²+b²−2 Re(Z).

For the synthetic P2 pair from 1074 to 1106 Hz, simultaneous windows,
90 µs far delay and a half period at 1090 Hz give coherence squared
above 0.997 in all three cases. Correlation changes from +0.998 through
+0.843 to −0.998. The angle RMS rises from 40.05 through 41.68 to
57.63 µrad. High coherence alone does not imply common-mode rejection.

每个请求频带的 probes 按曝光窗排列。面片平均及曝光滤波后，对近端乘
远端共轭的单边互谱积分，得到复矩 Z，单位 m²。以两侧带内均方根 a、b
归一化后，实部为相关系数，模平方为带限相干平方，相角为 phase_rad。
先积分再归一化，频带内相位变化会影响结果。任一侧均方根为零时三者
均为 null。互谱积分为零时相角也为 null，近零时不可靠。差分先减复响应
再积分模平方。合成二阶面片在 1074–1106 Hz 内同步、远端晚 90 µs、
晚半个 1090 Hz 周期的相干平方均超 0.997，但相关系数由 +0.998 经
+0.843 到 −0.998，角度均方根为 40.05、41.68、57.63 µrad。相干高
不能保证共模抑制。

### Estimate spectra from records / 从采样记录估计互谱

```sh
python benchmarks/support_record.py
python benchmarks/support_record.py --emit | os-physics - --fields record_spectrum/segments,record_spectrum/spectral_mean_square_m2,exposures/0/linear_rms_rad
```

Use cross_spectrum.record in shutter or support_drive in place of
frequencies_Hz, real_m2_Hz and imag_m2_Hz. Supply source, dt_s,
displacement_m (one equal-length array in metres per input name),
even segment_samples, overlap_samples, window (boxcar or periodic hann)
and boolean remove_mean. Each segment is synchronous. If selected,
subtract each channel's segment mean before tapering. Apply a delay
only if it is absent from the recording. No resampling or antialias
filter is applied. Unused tail samples are counted. Use no subdivisions.

The callable os_physics.sensor_spectrum.estimate returns record_spectrum
in recording order. Average FFT outer products Xᵢ conjugate(Xⱼ), multiply by
dt_s divided by taper squared norm and double interior bins. Summing
diagonal densities times bin_width_Hz gives the taper-weighted mean
square averaged over segments. The response integrator internally doubles
endpoint densities to offset half trapezoid weights. Thus response spectra
are trapezoid-equivalent, while record_spectrum reports conventional FFT
bins. Partial bands integrate the linear interpolation of those equivalent
moments. Retained DC contributes mean square and is not a centered variance.

Synthetic 100 nm peak quadrature at 8 Hz, sampled at 64 Hz for four
seconds, gives 5e−15 m² per channel. With 64-sample boxcar segments
and 32 overlap the synchronous angle is 4.22248 µrad RMS, matching
direct harmonic response. Periodic Hann gives 3.44882 µrad because it
spreads line power across a sharp resonance. Neither a power check nor
the segment count establishes spectral resolution or independent samples.

shutter 或 support_drive 的 cross_spectrum 可用 record 代替频率及互谱
数组。按输入名称提供同步等长位移记录（米）、时间间隔、偶数段长、
重叠样本数、矩形或周期 Hann 窗及是否分段去均值。时延不可重复计入。
不重采样、不过滤混叠，不用 subdivisions。报告尾部未用点数。互谱按
前者乘后者共轭，按段平均，内部频点加倍。record_spectrum 保留常规
单边 FFT 归一化，响应计算另将端点加倍抵消梯形半权。子带按等效谱矩
线性插值。保留直流时报告均方，不能解释为去均值后的方差。

合成 8 Hz 正交输入，峰值 100 nm，64 Hz 采样四秒，每路均方 5e−15 m²。
64 点矩形窗重叠 32 点，同步角均方根 4.22248 µrad，与直接谐响应一致。
周期 Hann 窗把功率分散到尖锐共振的邻频，得到 3.44882 µrad。功率平衡
不能证明频率分辨率足够，重叠段数也不能当成独立样本数。

### Segment influence / 单段贡献

```sh
python benchmarks/record_influence.py --emit | os-physics - --fields segment_influence
```

Set record.segment_influence=true with exposures. At each FFT bin reuse
the complex transfer, including support delays and footprint weights,
and pass each windowed segment through the shutter independently.
start_sample is zero-based. linear_rms_rad and leave_one_out_rms_rad
are indexed by record segment and exposure. The latter omits one segment
from the average power, and is null for a single segment. pooled_rms_rad
checks the averaged cross-spectrum path. Omission does not delete data
from overlapping neighbors or supply a confidence interval.

Quadruple the synthetic amplitude between one and two seconds. With
four nonoverlapping 64-point segments the pooled synchronous RMS is
9.203 µrad. Omitting that segment gives 4.222 µrad. With 32-point
overlap, omitting the same segment still leaves 7.003 µrad.

有曝光时可设 record.segment_influence=true。复用含时延和面片权重的
复传递，逐段求角度均方根和删去该段后剩余功率对应的均方根。按记录
段和曝光窗索引，起始样本从零编号。单段时留一结果为空。重叠相邻段
仍保留共有数据，不能当作置信区间。合成例将第二秒幅度放大四倍，
四个不重叠段汇总 9.203 µrad，去掉该段后为 4.222 µrad。重叠 32 点时
去掉同一段仍为 7.003 µrad。

### Output bandwidth and aliasing / 输出带宽和混叠

```sh
python benchmarks/alias_resonance.py --emit | os-physics - --fields sampling
```

In shutter or support_drive with exposures, cross_spectrum.sampling takes
a positive sample_rate_Hz and integer lag_samples. Repeat each exposure
at that rate. Optional lowpass_Hz gives near and far first-order analogue
cutoffs, with complex gains 1/(1+i f/fc) at the **original** frequencies.
Only the sampling output applies these extra gains. lag_covariance_rad2
at lag L gives E[angle_i(t+L/rate) angle_j(t)]. signed_folded_Hz follows
the frequency grid in (−rate/2, rate/2]. Compare in_band_rms_rad and
above_nyquist_rms_rad, whose squares sum to the filtered total variance
for centered input. This split uses entire quadrature weights by frequency,
counting Nyquist itself in band. Refine around the boundary. Input aliasing
or missing frequencies cannot be inferred from a sampled record alone.

The synthetic 1074–1106 Hz P2 pair at 2000 samples/s folds entirely
to −926 through −894 Hz. With 90 µs far delay the RMS is 41.684 µrad
before filtering, 17.365 µrad at matched 500 Hz cutoffs, 26.369 µrad
with 500/800 Hz cutoffs. This describes only the supplied input band.

cross_spectrum.sampling 给曝光重复率和整数采样滞后。lowpass_Hz 可给
近远端一阶模拟低通截止频率，折叠前按原始频率计入增益和相位，仅影响
sampling 结果。滞后 L 的协方差将行对应时刻推后 L 个采样周期。
signed_folded_Hz 保留折叠频率正负号。按整个求积点权重划分带内与超
奈奎斯特部分，边界点归入带内，边界处须加密。合成二阶面片在 2 kHz
输出下把 1074–1106 Hz 折叠至 −926 至 −894 Hz。远端晚 90 µs 时未滤波、
双路 500 Hz、500/800 Hz 的均方根分别为 41.684、17.365、26.369 µrad。
结果只覆盖已给输入频带，不能恢复输入采样前已发生的混叠。

### Block averages and stability / 分块平均与稳定性

`python benchmarks/angle_stability.py --emit | os-physics - --fields sampling/averages/3`

Optional sampling.average_counts lists positive integer lengths m. For folded
frequency q in cycles/sample, weight each window's linear angular power by
[sin(πmq)/(m sin(πq))]² (unity at q=0) for the mean of m consecutive
readouts. For Allan variance multiply again by 2 sin²(πmq), giving half
the expected squared difference of adjacent nonoverlapping block means.
Duration is m/sample_rate_Hz. These are stationary ensemble predictions.
Resolve structure narrower than the block filter on the input grid.
A random-phase 512 Hz line sampled at 512 Hz retains 0.688 µrad RMS
after eight samples while adjacent blocks agree to numerical precision.
Run without --emit to compare the 500 Hz clock.

sampling.average_counts 可列出正整数平均次数 m。各曝光分别返回连续 m 次
读数平均后的角度均方根、其中超过输出奈奎斯特的部分，以及相邻不重叠
两块均值之差的均方根除以 √2（Allan 标准差）。这是平稳集合预测，输入
频率网格需解析分块滤波器和谱峰。合成随机相位 512 Hz 线以同频采样，
八点平均后相邻块几乎完全一致，均值仍有 0.688 µrad 均方根误差。
去掉 --emit 可对比改用 500 Hz 时钟的结果。

### Trigger jitter / 触发抖动

`python benchmarks/trigger_jitter.py --emit | os-physics - --fields sampling/averages/3`

sampling.jitter_std_s gives standard deviations in seconds for a shared
trigger and two additional near/far offsets. All three offsets are independent
zero-mean Gaussian draws, independent of motion and fresh each repeat.
All windows on a probe in that repeat shift together without changing length.
At original angular frequency ω each offset has mean phase factor
g = exp(−ω²σ²/2). For complex filtered near/far amplitudes A,B scaled by
baseline, P = g_near A − g_far B and g_common P propagates across repeats.
Add (1−g_common²)|P|² + (1−g_near²)|A|² + (1−g_far²)|B|² at zero lag.
Its integrated RMS is uncorrelated_rms_rad and its variance divides by m
in both block metrics. Above Nyquist still classifies **input** frequencies.
Use for small trigger offsets without dropped samples or clock drift.

sampling.jitter_std_s 依次给公共、近端附加、远端附加触发标准差（秒）。
三者为独立零均值高斯量，与运动独立，每次重抽，同一路各窗口整体平移。
在折叠前按原频率传播相位。uncorrelated_rms_rad 是跨次不相关的读数分量，
两种分块统计中该项方差均除以 m。超奈奎斯特仍按输入频率分组。
合成共模运动在公共 20 µs 抖动下完全抵消，若两路各有独立 5 µs 抖动，
单次和八点平均均方根为 15.66 和 5.54 nrad。只适合小触发误差，未含
时钟漂移、曝光长度变化或丢帧。

### Synchronous accelerometers / 同步加速度计

`python benchmarks/base_acceleration.py --emit | os-physics - --fields input_W,record_spectrum/excluded_mean_square_m2_s4,segment_influence/pooled_rms_rad`

In cross_spectrum.record for shutter or support_drive, supply named
acceleration_m_s2 arrays and an explicit integration_band_Hz [low, high]
in place of displacement_m. All channels use the same band and sample times.
After optional segment demeaning and tapering, retain whole FFT bins with
0 < low ≤ f ≤ high ≤ Nyquist. Multiply the acceleration cross spectrum by
(2πf)⁻⁴ there and zero it elsewhere. This preserves relative phase.
The transfer tables still span DC through Nyquist. The retained and excluded
mean squares sum to the windowed acceleration mean square (m²/s⁴) by channel.
The resulting displacement mean square is in m². Use calibrated SI readings,
check leakage and vary the cutoff. This cannot recover drift or static offsets.

shutter 与 support_drive 的 cross_spectrum.record 可改用同一时基各路
acceleration_m_s2 和显式 integration_band_Hz。逐段按设置去均值、加窗，
只保留正频段内完整 FFT 频点（含两端），互谱乘 (2πf)⁻⁴，带外清零。
传递表仍须覆盖直流至奈奎斯特。逐通道保留和排除的加速度均方和等于
加窗后的均方（m²/s⁴），换算的位移均方单位为 m²。合成双支点信号含
常偏置和 1 Hz 扰动，换算 4–24 Hz 时位移均方根为 70.71 nm，低限降到
1 Hz 时升至 365.14 nm。请检查标定、频谱泄漏和截止频率敏感性，不能
由此恢复静态位置或漂移。

### Synchronous angle records / 同步角度记录

```sh
os-physics --analysis angle_stability studies/angle_stability.json --fields averages
```

For each block length m, slide by one tick. Take the channel vector d
of the second m-sample mean minus the preceding m-sample mean.
Report the average of d dᵀ/2 and the square root of each diagonal.
Entry i,j in differential_deviation_rad uses the square root of the
mean of (dᵢ−dⱼ)²/2. Products and differences use exact rational arithmetic
on stored samples before conversion. The differential output can retain
signal lost by subtracting rounded covariance entries.

Use equally timed records in radians with the same axes and clock.
Keep missing ticks as null. Drop a pair if any channel lacks any of its
2m samples. With no usable pair omit the statistics. The synthetic
10 Hz example retains 5, 1 and 0 pairs at m=1,2,3 with differential
deviations 0.7071 and 1.4142 µrad for the first two. Counts overlap
and give no independent sample size. Drift is retained. Gaps correlated
with motion can bias comparisons to the stationary spectral prediction.
Exact accumulation is intended for short diagnostic records.

等间隔同步同轴记录以弧度输入，缺测处用 null 保留时钟位置。
每次前进一拍，取相邻两个 m 点块的通道均值差向量 d。
输出 d dᵀ/2 的平均与对角项平方根，差分标准差按 (dᵢ−dⱼ)²/2 的
平均开根。对存入的样本用有理数累积后转换，可保留相减已舍入协方差时
丢失的信号，适合短记录诊断。任一通道在 2m 点内缺测则整对剔除。
合成 10 Hz 例在 m=1、2、3 时剩 5、1、0 对，前两项分别为
0.7071 和 1.4142 µrad，第三项不报统计量。重叠对数不能当作独立样本数。
保留漂移，运动相关的缺测会影响与平稳谱预测的比较。

### Finite record scatter / 有限记录的离散程度

Optionally add `"stationary": {"monitor": {"white_rad2": 1e-14,
"lines": [[1, 5e-13]]}, "reference": {"white_rad2": 0, "lines": []}}`
to the angle study. Supply one marginal spectrum per channel after shutter
averaging. Lines give frequency in Hz and **integrated** variance in rad².
White variance is per tick. The mask must be fixed independently of the
motion. The model assumes a constant mean and stationary Gaussian angles.

For each channel fixed_mask_gaussian reports the expected Allan variance
and the standard deviation of its estimator, both in rad². For the
second-minus-first mean divided by √2, let C(h) be its covariance at
lag h. The expectation is C(0). For n retained starts the variance of
the estimator is 2 Σᵢⱼ C(i−j)²/n², summing over actual starts, including
overlap. Each line contributes its power times the squared rectangular
mean gain times 2 sin²(πmf/rate) to C(0). At lag h multiply that term
by cos(2πhf/rate). White noise uses signed sample overlap. Cost is
quadratic in retained starts. No cross-channel model or confidence
interval is inferred.

Run `python -m benchmarks.angle_selection`. Across eight phases of a
1 µrad cosine at 1 Hz sampled at 8 Hz, pooling m=1 pairs gives
0.146447 µrad² with full records or a fixed periodic gap. Omitting
samples above 0.9 µrad in magnitude gives 0.25 µrad². The fixed-amplitude
ensemble checks second moments only. Its fourth moments are not Gaussian.

可在角度算例中加入上面的 stationary 对象。每通道分别给出曝光后每拍
白噪声方差以及各谱线的频率（Hz）与积分方差（rad²）。假设均值恒定、
平稳高斯、缺测与运动无关。输出按通道列出 Allan 方差期望和该估计量的
标准差，均为 rad²。用相邻均值差除以 √2 的协方差 C，按上式遍历实际
保留起点对。白噪声按带符号重叠计入。计算量随起点数平方增长。
不推断通道间关系或置信区间。上述八相位合成对照中，完整和固定周期
缺测均得 0.146447 µrad²，按绝对值超过 0.9 µrad 剔除后得 0.25 µrad²。
定幅相位组只核对二阶矩，不能检验高斯四阶矩。

### Common motion and differential spectra / 共模与差分谱

```sh
os-physics --analysis angle_stability studies/angle_shared.json --fields averages/1/differential_gaussian
```

Use shared_sources in place of stationary for a joint Gaussian model.
Each list entry is an independent driver with one rms_rad loading per
channel. Without frequency_Hz, give signed real coefficients for one
common unit-variance white sequence. With frequency_Hz, give [real, imag]
RMS phasors for a stationary line with two independent unit-variance
Gaussian quadratures. Thus each marginal line variance is the squared
modulus, with **no** extra factor of 1/2. Several independent drivers may
have the same frequency. All gains include shutter response.

For each channel pair subtract the signed loadings before squaring.
The subtraction uses exact stored numbers. The trigonometric gains and
scatter use floating point. In the synthetic study common white motion
cancels. The quadrature line contributes 2 µrad² to the differential
Allan variance at m=2. Just one retained pair gives a standard deviation
of √8 µrad² for its estimator. These predictions assume external gaps.
They do not fit the sources to data or predict joint confidence regions.

用 shared_sources 替换 stationary 表示联合高斯模型。各项为独立驱动，
每通道一个 rms_rad 系数。无 frequency_Hz 时为同一单位方差白噪声的
有符号实系数。有频率时为两路独立单位方差高斯正交分量的均方根相量
[实部, 虚部]，模平方就是谱线方差，无须再除以二。允许独立同频项。
系数已含曝光响应。按存储值精确相减再平方，三角函数与标准差用浮点。
上例共模白噪声抵消，m=2 的差分 Allan 方差期望为 2 µrad²，只剩一对，
估计量标准差为 √8 µrad²。假设外生缺测，未从记录拟合或推断联合置信域。

### Are the two variance estimates independent? / 两路方差估计是否独立？

Inspect `averages/0/joint_gaussian` on the same shared-source study.
Let Cᵢⱼ(h) be the lagged cross covariance after adjacent-block differencing
and division by √2. Entry i,j reports the expected Allan covariance
Cᵢⱼ(0) in rad² and the covariance of the **two Allan variance estimates**
in rad⁴. For n retained starts the latter is 2 Σₐᵦ Cᵢⱼ(a−b)²/n² under
the fixed-mask Gaussian assumptions above. Keep both signs of lag and
the phase of each line, including frequencies above Nyquist.

For two unit RMS channels in quadrature at 2 Hz, 8 Hz sampling, six
complete ticks and m=1, the expected Allan covariance is zero. Twelve
ordered pairs of starts have odd lag and squared cross covariance one.
The variance estimates therefore have covariance 24/25 rad⁴. This
synthetic unit-scale check excludes the white noise of the JSON study.

同一算例查看上述字段。Cᵢⱼ(h) 表示相邻块均值差除以 √2 后的滞后互协方差。
每项给出 Allan 协方差期望（rad²）与两路 Allan 方差估计量之间的协方差
（rad⁴）。按上式遍历 n 个有效起点的有序对，保留正负滞后及折叠谱线相位。
单独取 2 Hz 正交两路，均方根各 1 rad，8 Hz 采样六拍，m=1，无白噪声，
Allan 协方差期望为零，但 12 个奇数滞后有序对使方差估计协方差达
24/25 rad⁴。仅为合成量纲对照。
