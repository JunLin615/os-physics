# Shared clock rate and omitted strain / 共钟速率与模态截断

Run in an installed checkout. Both commands use the [synthetic vibrating
tetrahedron](patch_motion.md#strain-on-a-vibrating-support--振动支承应变).
安装后在仓库根目录运行，使用同一个合成振动四面体。

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.base_drift --emit 3 | os-physics --analysis base_gauges - --fields pairs/diagonal/sampled/shared_rate_range
python -m benchmarks.base_drift
```

In a `solid_gauges` or `base_gauges` pair supply
`"shared_rate":{"anchor_s":0.03,"rate_ppm":[-2000,2000],"panels":64}`.
Both trigger trains sample at t + (t − anchor_s) × rate_ppm × 10⁻⁶ on the
history time axis. Positive rate stretches trigger spacing. The finite
rate interval must include zero, preserve time order and keep every trigger
inside its fixed shutter. Filter dynamics and shutter averages remain fixed.
Offset ranges, if requested, are separate experiments. This model assumes one
constant rate error with exact synchronization at the anchor.

The enclosure bounds sensor minus reference sampled mean strain. Witnesses
are evaluated rates. Include raw trace corners in the rate grid. For a
filtered trace y driven by linear input x, y″ = (x′ − y′)/τ decays
exponentially between knots and y′ remains continuous. Take the largest
absolute right-hand curvature over knots, multiply by mean squared trigger
time sensitivity to ppm and sum over channels. Multiplying by squared maximum
rate spacing divided by eight bounds the linear interpolation error.
Increasing `panels` (default 64) tightens this allowance. It excludes
roundoff, structural discretization, history interpolation and modal error.

At ±2000 ppm the three-mode interval is approximately 62.220–62.541
microstrain. For this constant acceleration example only, independently
filter the analytic omitted axial mode. Its diagonal strain has second
derivative bounded by 1.25/s², with zero initial strain and slope, so the
same bound survives each passive filter. The omitted contribution is
7.6485–7.7834 microstrain. Adding its interval to the two-mode result and
allowing 2 × 1.25 h²/8 for interpolation of the retained shear strain at
history spacing h encloses the full continuous-time sampled difference in
62.026–62.729 microstrain. Separate interval addition permits different worst
rates. This comparison concerns one discrete mesh.

在 `solid_gauges` 或 `base_gauges` 的测区对中加入上述 `shared_rate`。
两列触发共用恒定速率误差，在 anchor_s 精确对时，正 ppm 拉长间距。
实际采样时刻为 t + (t − anchor_s) × rate_ppm × 10⁻⁶。有限区间须含零、
保持时间顺序且不越出各自固定曝光窗。滤波和曝光均值保持不变，
偏移范围另算，不与速率联合变化。

输出包围传感表减基准表的采样均值差，witnesses 给出实际计算点。
未滤波通道显式插入跨折点的速率；滤波后斜率连续，各段二阶导数
从左端右极限开始指数衰减。各表最大绝对曲率乘采样时刻对 ppm
的灵敏度平方均值，两表相加再乘最大速率间隔平方的八分之一，
即速率插值误差界。可增加 panels（默认 64）收紧。此界不含舍入、
结构网格、时程插值或模态截断误差。

±2000 ppm 下三模态约 62.220–62.541 微应变。仅针对该恒加速度算例，
独立解析复算漏掉的轴向模态，贡献约 7.6485–7.7834 微应变。
其对角应变与导数初值均为零，被动滤波保留二阶导数上界 1.25/s²。
给两模态区间加上轴向贡献及保留剪切应变的时间插值余量
2 × 1.25 h²/8（h 为时程步长），得到同一网格连续时间全模态采样差值
约 62.026–62.729 微应变。分项相加允许各项最坏速率不同，可能偏宽。

## Simultaneous offset and rate / 同时偏移和变速

```sh
python -m benchmarks.base_drift --emit 3 --offset-s .001 | os-physics --analysis base_gauges - --fields pairs/diagonal/sampled/shared_rate_range
```

Inside `shared_rate`, supply `"offset_s":[-0.001,0.001]` to add one
shared shift after stretching. The separate pair key `shared_offset_s`
still evaluates offset alone. The full rectangle must fit both shutters.
At each rate solve for the offset extrema, including internal turns.
For any fixed offset, bound rate interpolation as above for filtered
traces. For raw traces, add half the rate spacing times maximum absolute
input slope times mean absolute sensitivity per channel. This covers
moving corners by the Lipschitz inequality. Take the outer extrema over
rate samples and widen by the total allowance. The synthetic three-mode
example spans 62.20968–62.54610 microstrain, rounded outward. The upper
witness occurs near +0.723 ms and −2000 ppm. Modal error is excluded.

在 `shared_rate` 内加 `offset_s`，先拉伸时间再施加共同偏移，整个参数矩形
须落在两表曝光窗内。测区对的独立参数 `shared_offset_s` 仍只计算偏移。
每个速率求偏移方向极值，保留内部转折。固定任意偏移，滤波历程按上节曲率
估计插值误差，原始历程按最大绝对斜率乘平均绝对时间灵敏度再乘半个速率
步长，覆盖移动折角。取各速率极值并向外扩展误差。示例三模态包围区间
向外取整至 62.20968–62.54610 微应变，上端见证约 +0.723 ms 和 −2000 ppm。
未计模态误差。

## Same clock for all modes / 各模态保持同一时钟

`python -m benchmarks.base_rectangle --panels 64 --limit 62.6e-6`
checks a signed upper limit using the continuous-time shear and axial
solutions for this same synthetic constant acceleration. Each projected
mode has absolute second time derivative ≤1.25 s⁻² per gauge after
filtering. Interpolating on the offset and rate rectangle adds at most
1.25 (Δoffset² + mean(arm²) Δppm²)/8 per channel and mode,
where arm = (t − 0.03 s) × 10⁻⁶ per ppm. Linear interpolation in either
direction has nonnegative weights summing to one. The directional
allowances therefore add without a mixed term.

The largest shear contribution uses +1 ms while the largest omitted
axial contribution uses −1 ms. Adding separate enclosures gives
60.9443–63.8169 microstrain. Summing at identical clock settings before
bounding gives 62.2098–62.5472 microstrain, within the example limit.
This comparison excludes mesh, material, sensor model and roundoff errors.

上述命令对同一合成恒加速度算例按连续时间解析解检查有符号上限。滤波后
每个测区每个投影模态的二阶时间导数绝对值不超过 1.25 s⁻²。偏移和速率
两个方向分别作线性插值，权重非负且和为一，故上式两项误差可直接相加。
剪切项最大时偏移 +1 ms，遗漏轴向项最大时偏移 −1 ms。分别包围再相加
得到 60.9443–63.8169 微应变，同一时钟下先相加再包围得 62.2098–62.5472
微应变，可判定未超出示例的 62.6 微应变。未计空间离散、物性、传感模型
和舍入误差。

## Continuous clock with rate changes / 连续时钟分段变速

```sh
python -m benchmarks.base_piecewise --delay-s .006 --limit 12e-6 --cuts-s
python -m benchmarks.base_piecewise --delay-s .006 --limit 12e-6 --cuts-s .02 .03 .05
```

Delay the synthetic yz triggers by 6 ms before clock distortion. The first
command uses a single rate. The second allows independent ±2000 ppm rates
in four intervals, shared by both gauges and all modes. Add a common
±1 ms offset at 30 ms and integrate rate error from that anchor to each
nominal trigger, backwards for earlier samples. Cuts are nominal seconds
inside the fixed shutter. Omitting the option gives one cut at 30 ms.

For each offset grid point, linearize the filtered readings at zero rate
error using the filter ODE. Sum signed derivatives across modes and gauges
before taking the absolute value per segment. The rate remainder per mode
and gauge is at most 1.25 times half the mean squared maximum time shift
from drift. Add the offset interpolation allowance above at fixed rates.
More panels reduce only the latter. The enclosure excludes roundoff and
model errors. The min and max entries evaluate the nonlinear response at
candidate clocks and need not be exact extrema.

The single-rate upper bound is 11.979 microstrain rounded up. With cuts,
+1 ms and rates (−2000, +2000, −2000, +2000) ppm give 12.0086 microstrain.
The joint enclosure spans 10.893–12.013 microstrain, rounded outward.
Thus both sides of 12 occur and the decision is unresolved. Adding the
two mode enclosures separately allows up to 13.069 microstrain.

上述合成算例先让 yz 表延迟 6 ms。第一条命令为恒速，第二条在标称
20、30、50 ms 处分段，各段独立允许 ±2000 ppm，两表和全部模态共钟。
30 ms 处有 ±1 ms 共同偏移，从此处对速率误差积分，较早触发反向积分。
省略整个选项则默认只在 30 ms 分段，曝光窗固定。

各偏移网格点按滤波方程在零速差处线性化，每段先把各表各模态导数带符号
相加再取绝对值。每表每模态速率余项不超过 1.25 乘漂移最大时移平方均值
的一半，再加上节固定速率下的偏移插值余量。增加面板数只减小后者。
不计舍入及模型误差。min、max 是候选时钟下的非线性复算值，未证极值。

恒速上界向上取整为 11.979 微应变。分段时偏移 +1 ms 且速差依次为
−2000、+2000、−2000、+2000 ppm，得到 12.0086 微应变。联合包围区间
向外取整为 10.893–12.013 微应变，12 两侧均有见证，判定未决。
各模态分别求界再相加的上界可达 13.069 微应变。

### Apply a segmented clock to recorded histories / 将分段时钟用于离散历程

```sh
python -m benchmarks.base_piecewise --emit --delay-s .006 --cuts-s .02 .03 .05 | os-physics --analysis base_gauges - --fields pairs/diagonal/sampled/shared_segment_range
```

For a sampled pair in either gauge analysis, add this field to the pair.

```json
{"shared_segments":{"anchor_s":0.03,"cuts_s":[0.02,0.03,0.05],
 "rates_ppm":[[-2000,2000],[-2000,2000],[-2000,2000],[-2000,2000]],
 "offset_s":[-0.001,0.001],"panels":64}}
```

At nominal trigger t, add one common offset and integrate fractional
rate error from the anchor to t, backwards for earlier triggers.
Increasing cuts in nominal seconds partition the whole time axis.
One independent ppm interval per segment must contain zero and preserve
positive clock speed. Both trains share all rates. Every shifted sample
must stay inside its shutter. Offset defaults to zero, panels to 32.

At each offset grid point, combine signed sensitivities before selecting
rate corners. Bound filtered Taylor and offset interpolation errors by
the maximum absolute second derivative. For raw records bound the
secant residual at endpoints and crossed knots, and offset variation by
the maximum slope times half a panel. Witnesses evaluate the actual
nonlinear histories at the selected corners and can miss interior extrema.
The example gives 10.898–12.014 microstrain on the interpolated records.
This range excludes time integration, modal, mesh and floating-point error.

在两种测区分析的采样对中加入上述字段。按标称秒切段，从锚点到触发时刻
积分钟速误差，再加共同偏移，早于锚点时反向积分。每段给一个包含零、
保持正钟速的 ppm 区间，两表共用。所有移时采样都必须留在各自曝光窗内。
默认无偏移，偏移分 32 格。每个偏移网点先合并带符号灵敏度再选速率角点。
滤波后按二阶导界计入速率展开和偏移插值误差；原始信号逐段核对割线残差，
另加最大斜率乘半格宽。角点见证复算实际示值，可能漏掉内部极值。
本例插值历程范围 10.898–12.014 微应变，不含时间积分、模态、网格和舍入误差。

## Joint error against nominal sampling / 相对标称采样的联合误差

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.base_joint --steps 16 32 64 --tolerance 8.3e-7
python -m benchmarks.base_joint --steps 32 --count 2 --tolerance 8.3e-7
```

Use the same synthetic four-segment clock, 6 ms delay and constant acceleration.
The target is the continuous-time three-mode filtered yz minus xz sample mean
at nominal triggers (11.410907 microstrain). The benchmark uses the full
sparse average-acceleration Newmark solver. The free tip coordinates decouple
on this unit tetrahedron, so dropping z after the solve exactly removes the
axial mode. This projection saves no solve time.

At a given clock let A be the retained Newmark result with linear interpolation,
B the corresponding interpolant of exact knots, C the retained continuous
response, D the full continuous response and E the nominal target. Each
includes filtering and sampling. The four signed terms are A−B (integration),
B−C (interpolation), C−D (truncation) and D−E (clock). `numerical` encloses
A−D and `total` encloses A−E directly. Combine signed histories and analytic
modes before applying the segmented clock bound above. Filtered linear input
curvature peaks in magnitude at a segment's left limit from inside the segment.
Add 1.25 s⁻² per analytic mode and gauge for the remainder. The clock remainder
can limit resolution as the time step decreases. Tests independently use
Newmark phase advance 2 atan(ωh/2) per step h and numerical filter convolution.

At 16 steps, actual sampled errors occur both inside and outside ±0.83
microstrain. At 32 steps, the joint enclosure is −0.335 to +0.823 microstrain
rounded outward, while separate interval addition permits +0.849. Removing
the axial mode gives −5.815 to −3.803. The absolute tolerance concerns all
allowed clocks. The bounds exclude mesh, sensor model and floating-point errors.

沿用四段合成时钟、6 ms 延迟和恒加速度。参照值 E 为标称触发下三模态连续时间
滤波后 yz 减 xz 的采样均值差，约 11.410907 微应变。采用全自由度稀疏平均加速度
Newmark 积分。单位四面体自由端坐标解耦，求解后去掉 z 分量等价于去掉轴向模态，
不节省求解成本。

同一实际时钟下，A 为保留模态的 Newmark 线性插值，B 为相同模态解析节点值的
线性插值，C 为保留模态连续解，D 为全部模态连续解，均含滤波及采样。依次用
A−B、B−C、C−D、D−E 区分积分、插值、截断和时钟误差。numerical 直接包围 A−D，
total 直接包围 A−E。先合并带符号历程与解析模态，再套用上文分段时钟界。
线性输入滤波后每段曲率绝对值在左端右极限最大，各表每个解析模态再加
1.25 s⁻² 估计余项。步长减小时，时钟余项仍可能限制分辨率。测试另用每步
相位增量 2 atan(ωh/2) 及滤波数值卷积对照。

16 步时 ±0.83 微应变内外均有见证。32 步联合范围向外取整为 −0.335 至
+0.823 微应变，分项相加上界约 +0.849。去掉轴向模态后为 −5.815 至 −3.803。
绝对误差门槛用于全部允许的时钟，未计网格、传感模型及浮点误差。

### Reversing acceleration and viscous damping / 加速度反向与黏性阻尼

```sh
python -m benchmarks.base_joint --steps 16 32 64 --slope-m-s3 -20 --mass-per-s 4 --stiffness-s .001
```

All three base acceleration components start at 1 m/s² and ramp to
−1 m/s² in 0.1 s. For each underdamped mode the viscous coefficient
per modal mass is 4 + 0.001 ω² in s⁻¹. Sum an affine particular
solution and a decaying complex exponential initialized from rest.
The amplitude modulus times squared pole modulus bounds acceleration.
The causal unit-gain filter preserves that bound since initial displacement
and velocity vanish. Verify with an augmented matrix exponential that
advances displacement, velocity, readout and input together.

三方向基座加速度在 0.1 秒内从 1 线性降到 −1 m/s²。欠阻尼模态单位
质量阻尼系数为 4 + 0.001 ω²，单位 s⁻¹。仿射特解加衰减复指数满足静止
初值，用复振幅模乘极点模平方界定加速度。因初位移、速度为零，单位
增益一阶滤波保持该界。独立增广矩阵指数同时推进运动、读数与输入。
标称差值 13.586231 微应变，32 步联合误差约 −0.168 至 +0.651 微应变。
限合成四面体与上述采样模型，未计空间、舍入误差及临界阻尼附近的消减。

Nominal difference is 13.586231 microstrain, with 32-step joint error
between −0.168 and +0.651 microstrain. Synthetic tetrahedron only.
No spatial error, rounding or near-critical cancellation allowance.

### Crossing critical damping / 跨过临界阻尼

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.base_critical
python -m benchmarks.base_critical --divisions 2 --steps 8 --ratios 1
python -m benchmarks.base_critical --divisions 2 --steps 8 --mass-per-s 216.83874299135
```

Clamp x− of a synthetic 200 × 100 × 100 mm support. Follow the mean
relative z displacement of x+ divided by length (small chord slope,
positive toward +z). Start at rest. Three linear acceleration ramps
end at 4, 11 and 16 ms, followed by zero acceleration to 30 ms.
The first command targets first-mode damping ratios 1 and 1 ± 10⁻¹⁰
using mass damping alone. No division by damped frequency is needed.
The modal matrix exponential and a separate DOP853 integration of the
free coordinates share the same assembled matrices. Restart the latter
at each corner with continuous state, including the 5 ms first-order
readout. A unit tetrahedron test checks delayed ramp superposition
when both mechanical poles and the readout pole coincide.

At six fixed triggers compare filtered linear interpolation of all-mode
knots with the continuous numerical reference, then substitute Newmark
knots to isolate the additional integration error. With 12 tetrahedra
at critical damping, peak absolute total errors over these samples are
1.860, 0.542 and 0.135 µrad for 4, 8 and 16 steps per segment.
These are sampled discrepancies, without clock or continuum error bounds.

Refining to 96 tetrahedra lowers the first frequency from 17.255 to
13.640 Hz. The largest absolute reference sample changes from 62.136
to 60.488 µrad at fixed mass damping (ratio 1.2651 on the finer mesh)
or to 70.216 µrad when retuned to critical. Keep the physical damping
coefficient fixed when isolating mesh sensitivity.

合成支架长宽高 200 × 100 × 100 mm，固定 x− 面。取 x+ 面平均相对 z
位移除以长度，得到朝 +z 为正的小弦倾角。由静止起算，基座三段线性变
加速度在 4、11、16 ms 结束，随后零加速度至 30 ms。首条命令仅用质量
比例阻尼，使一阶阻尼比分别为 1 及 1 ± 10⁻¹⁰。模态矩阵指数无需除以
阻尼频率。另用 DOP853 直接积分自由坐标，沿用同一组装矩阵，转折处
分段续算，保持运动状态及 5 ms 一阶读数连续。单位四面体测试另用延迟
斜坡解析叠加，核对两个力学极点和滤波极点重合的情况。

在六个固定触发点，把全模态节点解线性插值再滤波，与连续时间数值参照
比较。换成 Newmark 节点解，另计积分增量。12 个四面体、临界阻尼、
每段 4、8、16 步时，采样总误差最大绝对值分别为 1.860、0.542、0.135
微弧度。未界定计时及空间误差。加密到 96 个四面体，首频从 17.255 降至
13.640 Hz。固定质量比例阻尼系数时，一阶阻尼比变为 1.2651，参照采样
最大绝对值从 62.136 变为 60.488 微弧度。若重调至临界，则变为 70.216
微弧度。单独考察网格敏感性应固定物理阻尼系数。

### Does timing bias transfer between meshes? / 计时偏差能跨网格复用吗？

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_offset
```

Use the same synthetic support and drive. Fix mass damping at 216.83874299135
s⁻¹. Shift all six triggers together by −1, 0 or +1 ms, without shifting
the applied loads or restarting the readout. Rows follow the offsets, columns
the nominal triggers. Compare each sampled Newmark reading to the nominal
DOP853 result on the finest requested mesh. Add these signed contributions
at each sample before taking absolute values.

- `mesh_rad` compares continuous numerical references at nominal times.
- `clock_rad` shifts the continuous reference on the current mesh.
- `interpolation_rad` and `integration_rad` use the shifted times as above.
- `interaction_rad` subtracts the finest mesh's timing change from the
  current mesh's change. It is already included in `clock_rad`.

| Tetrahedra / 单元 | First Hz / 首频 | Mesh / 网格 | Timing / 计时 | Interaction / 交互 | Total / 总计 |
|---|---:|---:|---:|---:|---:|
| 12 | 17.255 | 26.817 | 8.129 | 3.839 | 29.729 |
| 96 | 13.640 | 8.839 | 7.262 | 1.323 | 12.749 |
| 324 | 12.432 | 0 | 6.852 | 0 | 6.904 |

Last four columns show maximum absolute differences in µrad with eight
steps per segment. The finest mesh defines the comparison zero. Neither
spatial convergence nor extrema between offset samples are established.

沿用上述合成支架与激励，固定质量比例阻尼系数 216.83874299135 s⁻¹。
六次触发共同移动 −1、0 或 +1 ms，保持载荷时序与滤波历程。矩阵行对应
偏移，列对应标称触发。各网格 Newmark 示值相对最细网格标称 DOP853
参照的总差，逐点带符号相加后取绝对值。网格项比较标称时刻的连续数值
参照，计时项在当前网格上改变采样时刻，插值和积分项在移时后计算。
交互项是本网格计时项减最细网格计时项，已含在计时项中，勿重复相加。
每段八步，表末四列为最大绝对差，单位微弧度。最细网格仅作比较基准，
未证明空间收敛，也未包围采样偏移之间的极值。

### Continuous common trigger shift / 连续共用触发偏移

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2 3; do python -m benchmarks.base_continuous --divisions $n; done
```

Use the same support and fixed damping as the three-offset comparison.
Take the 6.5 ms filtered reading minus the 14.5 ms reading, shifting
both by the same amount within ±1 ms. On 324 tetrahedra the maximum at
the three checked offsets is 48.39178 µrad. Between them a shift of
about −0.55026 ms gives 48.63115 µrad. Thus a synthetic 48.5 µrad limit
would be missed on that mesh. The continuous maxima on 12 and 96
tetrahedra are 53.23460 and 50.35027 µrad, so the mesh still matters.

Translate every accepted DOP853 boundary by each nominal trigger. Between
consecutive cuts the weighted reading is a polynomial of degree at most
seven. Bernstein coefficients bound the extrema and subdivision tightens
the intervals. The offsets are example witnesses, without a uniqueness
claim. Bounds assume the specified absolute coefficient guard (1e−14 rad
by default) for the weighted polynomial. They exclude time integration
error, spatial error and clock-rate drift. Very narrow cuts can remain
unresolved. The six weights apply in nominal trigger order.

采用三点偏移对照的支架及固定阻尼，取 6.5 毫秒读数减 14.5 毫秒读数，
共用 ±1 毫秒内的同一偏移。324 单元时三点最大值 48.39178 微弧度，
约 −0.55026 毫秒时可达 48.63115 微弧度，三点将漏掉假设的 48.5
微弧度门槛。12、96 单元连续最大值为 53.23460、50.35027 微弧度，
空间离散仍显著。将每个积分步边界按各次触发平移切段，段内加权示值
至多七次，用 Bernstein 系数与细分估计极值。六个权重按标称触发排序。
见证偏移未证唯一，假设加权多项式系数余量默认 1e−14 rad，仅适用于
稠密插值，未计积分、空间或时钟速率误差。过窄区间可能无法分辨。

### Same offset at both ends / 首尾偏移相同

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.base_sync --divisions 1 2 3 4
python -m benchmarks.base_continuous --divisions 4
```

On the same synthetic support with mass damping 216.83874299135 s⁻¹,
subtract the second filtered reading from the first (6.5 and 14.5 ms).
Compare nominal timing with a constant −0.55026 ms offset and two
variants of this offset. Integrate fractional rate changes of +2000,
−2000 and +1000 ppm on nominal intervals split at 6 and 18 ms (A), or
negate all three (B). Relative to the constant offset, A adds 11 and
−5 µs to the two triggers. Its shift vanishes at 0 and 30 ms. Only
the trigger times change. Loads and the instrument filter run unchanged.

| Tetrahedra / 单元 | Nominal / 标称 µrad | Offset / 共偏 µrad | A µrad | B µrad |
|---|---:|---:|---:|---:|
| 12 | 51.62246 | 52.95566 | 52.89138 | 53.01971 |
| 96 | 49.94892 | 50.35027 | 50.27990 | 50.42044 |
| 324 | 48.27791 | 48.63115 | 48.56057 | 48.70156 |
| 768 | 47.21517 | 47.61366 | 47.54366 | 47.68348 |

The table uses every mass-normalized mode. Propagate displacement,
velocity, filtered displacement, forcing and its slope by a 5×5 matrix
exponential per mode and ramp, including repeated poles. The free-coordinate
DOP853 check agrees within 5×10⁻¹⁸ rad per sampled reading in this run.
Both use the same finite elements. Subtract the last mesh in each
column to get `mesh_change_rad`. Subtract the offset column from the
A and B mesh changes to isolate the mesh dependence of drift.

Even the continuous common-offset maximum on 768 elements is only
47.61685 µrad at about −0.60372 ms, reversing the example 48.5 µrad
comparison on 324 elements. The earlier interpolant assumptions apply.
The drift schedules are samples. Neither temporal agreement nor the
finest mesh establishes a continuum error bound.

沿用合成支架与固定质量比例阻尼 216.83874299135 s⁻¹，取 6.5 毫秒减
14.5 毫秒的滤波读数。表中依次为标称、共偏 −0.55026 毫秒、叠加
分段漂移 A 及反向漂移 B。按标称时间在 6 和 18 毫秒切段，A 的
速率增量依次 +2000、−2000、+1000 ppm，积分后两次触发另移 +11、
−5 微秒，首尾 0、30 毫秒的附加偏移均为零。载荷与滤波历程保持不变。

每个质量归一模态用五阶矩阵指数同时推进位移、速度、滤波位移、广义力
及其斜率，可处理重极点。全模态与自由坐标 DOP853 共用空间离散，
本次单个采样读数差小于 5×10⁻¹⁸ rad。逐列减末行得网格差，A、B 网格差
再减共偏网格差得漂移与网格的交互项。768 单元仅共偏连续最大值约为
47.61685 微弧度，偏移约 −0.60372 毫秒，与 324 单元在 48.5 微弧度处
得出相反判断。沿用上节插值假设，漂移只取样本，未证明连续体误差界。

### Continuous synchronized rates / 首尾对齐的连续速率范围

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2 3 4; do python -m benchmarks.base_rates --divisions $n; done
```

Allow any offset within ±1 ms and any three rate errors x, y, z within
±2000 ppm, keeping the same 6, 12 and 12 ms segments. Equal errors in time
at the two ends require x+2y+2z=0. Eliminating z cuts the rate square to
a hexagon. The linear map to the two trigger times sends changes in x
along the diagonal. Adding the common offset extends both edges at the
limits of y. Interpolate the endpoint clock settings to recover a feasible
witness on each edge.

For any fixed second trigger, a decreasing first reading puts both extrema
on the boundary. Require every consecutive Bernstein coefficient difference
on each first-trigger panel to be below minus twice the absolute guard.
Assume continuity and the earlier coefficient guard throughout, including
the affine maps, cut positions and edge polynomials. Search all six edges.
If the check fails, retain edge witnesses and use separate one-dimensional
ranges for the outer limits, since interior extrema may be missed.

The four maxima are 53.29651, 50.42044, 48.70157 and 47.68617 µrad.
For the last, one witness uses −0.601709 ms and approximately
(−1601.709, 2000, −1199.145) ppm. At the eight extrema the modal check
agrees within 7×10⁻¹⁸ rad in this run. Only the numerical interpolants
have the stated conditional bounds. Spatial and integration uncertainties
remain open.

沿用 6、12、12 毫秒三段。允许共偏 ±1 毫秒，三段速率误差 x、y、z
各在 ±2000 ppm 内，首尾同偏要求 x+2y+2z=0。消去 z 得六边形。
映射到两个触发时刻后，改变 x 沿对角线移动，共偏使 y 取上下限的两条
边延长。沿边插值两个端点的时钟参数即可还原可行见证。

固定第二触发时刻，若第一读数递减，极值必在边界。逐段要求后一项
Bernstein 系数减前一项小于负两倍余量，随后沿六边搜索。假设历程连续，
仿射映射、切分与边上多项式的误差均由前述系数余量覆盖。递减条件未核实
时保留边界见证，用两个独立范围给出外界，避免漏掉内部极值。

四网格最大值依次 53.29651、50.42044、48.70157、47.68617 微弧度。
末组一例共偏 −0.601709 毫秒，三段约 (−1601.709, 2000, −1199.145)
ppm。八个极值见证的全模态复算差均小于 7×10⁻¹⁸ rad。条件界仅适用于
数值插值历程，空间与时间积分误差仍待界定。

### Time error across each trigger window / 整个触发窗口内的时间误差

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2 3 4; do python -m benchmarks.base_time_bound --divisions $n; done
```

Split both trigger windows at every DOP853 step and drive corner.
Interpolate the difference between the degree-seven dense output and
the all-mode solution at the eight roots of Chebyshev T₈. The sum of
absolute coefficients bounds that polynomial. Add
`h^8 max|y⁽⁸⁾| / (2^15 8!)` for a panel of width h seconds, since
the dense output has zero eighth derivative and T₈ has leading coefficient
128 on [−1,1]. This term can matter even if all eight samples agree.

Compute derivatives on the right of each corner by applying the
augmented modal operator eight times. For each mode the eighth displacement
derivative d obeys a homogeneous oscillator within the ramp. Nonnegative
mass damping makes d²+(d′/ω)² nonincreasing. The eighth filter derivative
is bounded by the larger of its own initial magnitude and the square root
of that initial energy measure. Sum with absolute readout weights.
Use the worst panel in each window and add the two bounds. This expands
both extrema even if the maximizing clock changes.

`--time-guard-rad` assumes that all floating effects in each panel bound,
including modal decomposition, exponentials, derivative estimates and
node placement, cost at most 1e−14 rad by default. It is separate from
the earlier clock coefficient guard. Neither allowance is proved.
The result applies to these finite-element equations and idealized clocks.

按 DOP853 步界和载荷转折切分两个触发窗口。在八阶切比雪夫多项式
的八个零点，对七次稠密插值与全模态解之差作插值。用系数绝对值之和
界定多项式，再对宽 h 秒的区间加上 `h^8 max|y⁽⁸⁾| / (2^15 8!)`。
即使八点完全一致也需保留该余项。

每个载荷转折右侧连续作用八次增广模态算子。斜坡内位移八阶导 d 满足
齐次振子方程，非负质量阻尼下 d²+(d′/ω)² 不增。滤波八阶导幅值受其
初始绝对值及上述初值平方根中较大者约束。按示值权重绝对值求和，各窗
取最坏区间后两窗相加，同时放宽两个极值，允许极值时钟改变。时间计算
另假设每段模态分解、指数、导数估计与节点定位等全部浮点影响不超过
1e−14 rad。该余量与时钟系数余量均未证明，条件界限于离散结构和指定时钟。

Across the four meshes the added time allowance stays below 2.001×10⁻¹⁴ rad.
For 768 elements the two windows contain 18 and 19 panels. The largest
modal discrepancy at a node is 6.36×10⁻¹⁸ rad and the largest remainder
is 5.78×10⁻²¹ rad, so the assumed guard dominates. The 324 and 768 element
peaks still fall on opposite sides of 48.5 µrad.

四网格附加时间余量均小于 2.001×10⁻¹⁴ rad。768 单元两窗分别切为 18、
19 段，节点模态对照最大差约 6.36×10⁻¹⁸ rad，最大余项约 5.78×10⁻²¹ rad，
浮点余量假设占主导。324 和 768 单元峰值仍分居 48.5 微弧度两侧。

### Quadratic brick reference / 二次六面体对照

```sh
python -m pip install -e . scikit-fem
export OPENBLAS_NUM_THREADS=1
for n in 1 2 3; do python -m benchmarks.base_hex --divisions "$n" --precision-check; done
```

Keep the synthetic drive, mass damping, 5 ms lag, two trigger windows
and synchronized clock domain above. Assemble 2n × n × n triquadratic
bricks independently with scikit-fem, integrating the entire 0.01 m²
tip's relative z displacement and dividing its mean by 0.2 m. Include
the clamp columns of the consistent mass in the inertial force before
restricting to free coordinates. The direct trace uses sparse physical
coordinates. Compare it with all modes over both windows as above.

保持合成激励、质量阻尼、5 毫秒滞后、两个触发窗口及同步时钟范围。
用 scikit-fem 独立组装 2n × n × n 个三向二次六面体，积分整个 0.01 m²
末端面沿 z 的相对位移，平均后除以 0.2 m。惯性力计入一致质量中夹紧端的列，
再限制至自由坐标。用稀疏物理坐标直接积分，按前节在两窗对照全模态结果。

| n | Free DOFs / 自由度 | First Hz / 一阶频率 | Min µrad / 最小 | Max µrad / 最大 |
|---|---:|---:|---:|---:|
| 1 | 108 | 11.37163 | 44.20939 | 46.57042 |
| 2 | 600 | 11.12083 | 42.50663 | 45.84790 |
| 3 | 1764 | 11.08573 | 42.33668 | 45.79276 |

At each extremizing clock witness, re-evaluate the filtered response
using 50 decimal digits. Superpose changes in modal force slope times
the inverse Laplace transform of
`1/[s²(s²+c s+ω²)(1+τ s)]` for damping c and lag τ. The double pole at
zero contributes `(t−τ−c/ω²)/ω²`. The other three poles must be distinct.
Differences from binary64 matrix propagation stay below 1e−18 rad at
these witnesses. This fixes the binary64 modal inputs and sample times,
leaving assembly, eigensolution and clock search outside the check.
The conditional time allowance is below 2.001e−14 rad. The Q2 peak
changes by 0.05514 µrad from n=2 to 3 and still differs from the 768
tetrahedra by 1.89341 µrad. Neither change bounds the continuum error.

对各极值时钟见证用 50 位十进制复算滤波响应。模态力各斜率变化乘以上式
的逆拉普拉斯变换再叠加，零点为二重极点，其余三个极点须互异。
这些见证处与双精度矩阵推进相差小于 1e−18 rad。固定双精度模态输入和采样时刻，
未核验组装、特征分解与时钟搜索。时间条件余量小于 2.001e−14 rad。
Q2 从 n=2 到 3 的峰值变化 0.05514 µrad，与 768 四面体仍差 1.89341 µrad。
两种变化均不能界定连续体误差。

### Sensor coverage on the end face / 末端测区覆盖

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2 3; do
  for box in '.04 .06 .04 .06' '.075 .095 .04 .06' '.04 .06 .075 .095' '.09 .11 .04 .06'; do
    python -m benchmarks.base_hex --divisions "$n" --precision-check --bounds-m $box --allow-partial
  done
done
```

Specify y₀, y₁, z₀, z₁ in metres on the undeformed x = 0.2 m end.
The default rejects partial coverage. With explicit permission, average
only over the intersection and report both areas in `sensor`. A completely
missed sensor always fails. Clip each axis at every element boundary,
integrate its quadratic basis using the first two moments, then multiply
the axis weights. This preserves the physical footprint as the mesh changes.
Uniform sensitivity on the active area is assumed. Each peak optimizes
the same clock domain separately.

在未变形 x = 0.2 m 端面给定 y₀、y₁、z₀、z₁，单位米。默认拒绝部分覆盖。
显式允许后只对交集求平均，`sensor` 报告请求和有效面积。完全错开仍报错。
按单元边界逐轴切分，用一二阶矩积分二次基函数，两轴权重相乘。
加密时物理测区固定，假设有效区内灵敏度均匀。各峰值在相同的时钟域分别优化。

Synthetic peaks in µrad for a 20 × 20 mm sensor / 20 × 20 毫米测区的合成峰值，单位微弧度

| n | Center / 居中 | +35 mm y | +35 mm z | +50 mm y (50% covered / 覆盖一半) |
|---|---:|---:|---:|---:|
| 1 | 46.48568 | 46.74128 | 46.36778 | 46.90299 |
| 2 | 45.87446 | 46.09666 | 45.62916 | 46.18881 |
| 3 | 45.86321 | 46.08042 | 45.55262 | 46.15323 |

At n=3, moving 35 mm toward +y raises the peak by 0.21721 µrad.
Moving the same distance toward +z lowers it by 0.31059 µrad.
These differences exceed the corresponding changes from n=2 to 3.
They do not establish a spatial error bound or a sensor tolerance.

n=3 时沿 +y 移动 35 毫米使峰值升高 0.21721 µrad，沿 +z 移动相同距离
使峰值降低 0.31059 µrad。两变化都超过相应测区从 n=2 到 3 的峰值变化。
尚不能据此界定空间误差或测区位置公差。

### Matrix and eigenpair checks / 矩阵与特征对核验

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2; do python -m benchmarks.base_matrix --divisions "$n"; done
```

Use scikit-fem as above and a platform with NumPy long double wider
than binary64. For the synthetic full tip, independently assemble Q2
mass, stiffness, inertial load and chord by tensor products of analytic
one-dimensional integrals. Eliminate x=0 only after forming the inertial
load. Solve the original binary64 generalized eigenproblem in its usual
ordering before matching DOFs. Report max absolute entry error divided
by the largest absolute reference entry of each array.

沿用上述 scikit-fem，需 NumPy long double 精度高于双精度。在合成整端面
算例上，将一维解析积分作张量积，独立组装 Q2 质量、刚度、惯性载荷和
读数权重。惯性载荷先计入 x=0 端再消元。原双精度广义特征问题按原序
求解后再对齐自由度。各数组的最大元素绝对差除以参考数组最大元素绝对值。

For every eigenpair (λ,v), compute
`‖Kv−λMv‖∞/(‖Kv‖∞+‖λMv‖∞)` on both matrix sets and check the largest
entry of `VᵀMV−I`. At each of the two clock witnesses, solve the tensor
system directly in physical coordinates, including the sensor lag.
Invert the three one-dimensional mass factors separately. Restart Taylor
expansion at drive corners and sample times, comparing degree 24 with
steps ≤100 µs against degree 32 with steps ≤50 µs.

按上式在两组矩阵上逐特征对计算相对残差，并查质量正交误差的最大绝对元素。
在两个极值时钟见证处，对张量组装的系统直接按物理坐标求解，包含探头滞后。
三个一维质量因子分别求逆。载荷转折和采样时刻重启泰勒展开，对比最大步长
100 微秒的 24 阶解与最大步长 50 微秒的 32 阶解。

With a 64-bit significand and 108 / 600 free DOFs, normalized assembly
differences were below 7.5e−16. Maximum relative residuals on the original
matrices were 1.46e−13 / 1.39e−12. At four witnesses, Taylor changes were
below 6e−23 rad. Modal and DOP853 interpolant discrepancies against the
finer Taylor result stayed below 7e−19 and 1.5e−18 rad respectively.
This reuses binary64 excitation data and witness times. It provides
sample checks only, leaving the clock search, larger meshes and uniform
floating error assumptions open.

有效位 64 比特、108 / 600 个自由度时，归一化组装差低于 7.5e−16。
原矩阵相对残差最大约 1.46e−13 / 1.39e−12。四个见证的泰勒解变化均低于
6e−23 rad。模态与 DOP853 插值相对较细泰勒解分别相差不到 7e−19 和
1.5e−18 rad。沿用双精度激励和见证时刻。仅核验样本，尚未验证时钟搜索、
更细网格与全域浮点余量假设。

### Shared clocks on finer Q2 meshes / 细网格上的共用时钟

```sh
export OPENBLAS_NUM_THREADS=1
for n in 3 4; do python -m benchmarks.base_factor --divisions "$n"; done
```

With the same dependencies and synthetic ramps, apply the long-double
mass-normalized stiffness by line products. For derivative directions i
and j on distinct axes, use both products of M⁻¹B and M⁻¹Bᵀ, with
B = ∫N′Nᵀ. The third axis contributes identity. The diagonal blocks use
three times the axial second derivative form plus the two transverse
forms, all scaled by μ/ρ since λ = μ. This avoids a dense 3D inverse.
Integrate each clipped sensor over its active area by two-point Gauss
quadrature per intersected cell and axis. Normalize by active area.
All six filtered readings share the same displacements and clock.

沿用上述依赖和合成激励。按各轴一维因子在扩展精度下施加质量归一化刚度，
避免求三维稠密逆。交叉项使用上式两种导数方向，另一轴取恒等。因两拉梅
常数相等，对角块轴向项系数为横向项的三倍。各测区逐轴分格，在实际覆盖
部分用两点高斯积分，按有效面积归一。六个滤波读数共用位移和时钟。

Use `nominal` (6.5 and 14.5 ms) to compare meshes at identical times.
`minimum` and `maximum` evaluate each patch at the **full-face** clock
witnesses for that mesh. They need not be extrema for the patch.
The edge sensor spans y = 80–100 mm. Moving it 10 mm farther leaves
half covered and moves the active centroid by 5 mm. This measures a
combined change in location and averaging width, excluding any response
outside the face.

用标称时刻 6.5、14.5 ms 固定时钟比较网格。minimum 和 maximum 采用各自
网格的**整端面**极值见证时刻，不能当作局部测区极值。边缘测区覆盖
y = 80–100 mm，再外移 10 mm 后仅半覆盖，有效形心移动 5 mm。
这同时改变位置与平均宽度，未模拟面外响应。

| Nominal µrad / 标称微弧度 | n=3 | n=4 |
|---|---:|---:|
| Full / 整面 | 44.99036 | 44.95981 |
| Center / 中央 | 45.00646 | 44.98771 |
| +35 mm y | 45.27969 | 45.25629 |
| +35 mm z | 44.72304 | 44.69026 |
| Edge / 边缘 | 45.32807 | 45.30637 |
| Half / 半覆盖 | 45.37427 | 45.35124 |

At n=4 the shift from edge to half coverage adds 0.04487 µrad.
Refining n=3 to 4 at half coverage subtracts 0.02304 µrad.
With 64 significand bits the four full-face witness differences from
DOP853 stayed below 1e−18 rad. The two Taylor settings above differed
by less than 8e−23 rad on these samples. These are checks at fixed
binary64 inputs and times, leaving the spatial error unresolved.

n=4 时从边缘移至半覆盖增加 0.04487 微弧度。固定半覆盖，n 从 3 加密到 4
减小 0.02304 微弧度。64 比特有效位，四个整面见证与 DOP853 之差均小于
1e−18 rad，各样本两组泰勒设置差小于 8e−23 rad。固定双精度输入和时刻，
空间误差未定界。

### Does rotating one mode recover its partner? / 旋转单个振型能找回另一个吗？

```sh
export OPENBLAS_NUM_THREADS=1
for n in 3 4 5; do python -m benchmarks.base_spectrum --divisions "$n"; done
```

Same synthetic square section and precision requirements. Extract the
lowest 12 sparse shift-invert eigenpairs in binary64. Recompute the
Rayleigh quotient, mass Gram matrix and relative residual in the
long-double line model. For A = M⁻¹K the residual uses
‖Av−λv‖∞/(‖Av‖∞+‖λv‖∞), so its scale differs from the dense check.
Rotate both positions and displacements by 90° around the centerline.
Measure the relative mass norm left after projecting each rotated column
back into the original span, reporting the largest column error.

沿用合成方截面与精度要求。双精度稀疏移位求逆取最低 12 阶，用扩展
精度一维因子重算瑞利商、质量内积和相对残差。上式先左乘质量逆，
尺度与稠密检查不同。位置与位移一起绕中心线旋转 90°，逐列投影回原
子空间，报告各列相对质量范数残差的最大值。

| n | DOFs / 自由度 | First / 首频 Hz | Max residual / 最大残差 | Pair rotation / 双振型旋转 |
|---:|---:|---:|---:|---:|
| 3 | 1764 | 11.08573349 | 1.93e−11 | 1.19e−14 |
| 4 | 3888 | 11.07368558 | 4.33e−11 | 9.33e−15 |
| 5 | 7260 | 11.06781645 | 7.04e−11 | 1.78e−14 |

Keeping only the first column gives rotation error 1 on all three meshes.
The two-column span respects the symmetry. The Rayleigh frequency changes
were below 1.6e−12 Hz with a 64-bit significand. Higher modes, response
truncation and continuum error remain open.

仅保留第一列时三档旋转误差均为 1，两列合用则恢复对称性。64 比特
有效位下瑞利商复算频率差小于 1.6e−12 Hz。更高阶模态、响应截断和
连续体误差仍未定界。

### Separating width from centroid / 区分有效宽度与形心

```sh
export OPENBLAS_NUM_THREADS=1
for n in 3 4; do python -m benchmarks.base_edge --divisions "$n"; done
```

At the two nominal sample times, use the long-double line model directly.
Add a fully covered 85–95 mm sensor between the two edge cases above,
all spanning 40–60 mm in z. The first change narrows the active width from
20 to 10 mm at y = 90 mm. The second moves the active center to 95 mm
at the same 10 mm width. This ordered decomposition stays on the face.
The reverse order would require a 20 mm active width centered at 95 mm,
which is impossible here. No signal is assigned to the uncovered part.

固定标称采样时刻，直接用扩展精度一维因子推进。在以上两个边缘测区之间
加入 y = 85–95 mm 的全覆盖测区，三者的 z 范围均为 40–60 mm。先固定
形心 y = 90 mm，将有效宽度由 20 缩至 10 mm。再保持 10 mm 有效宽度，
把形心移至 95 mm。逆序需要以 95 mm 为中心且有效宽度 20 mm，超出端面。
未覆盖部分不提供信号。

Mirror the three sensors about y = 50 mm. For each change, report half
the sum and half the difference of positive and negative side changes.
For this linear symmetric problem with a z readout, the even part comes
from x,z excitation and the odd part from y excitation. The test checks
the latter by driving y alone on the smallest mesh.

另将三个测区关于 y = 50 mm 镜像，按正负两侧变化的半和、半差分解。
本例为线性对称结构，读取 z 分量，偶部来自 x、z 激励，奇部来自 y 激励。
最粗网格上另以单独 y 激励检查奇部。

| +y side, nrad / 正侧纳弧度 | Width / 宽度 | Centroid / 形心 | Total / 合计 |
|---|---:|---:|---:|
| n=3 | 2.18277 | 44.01685 | 46.19962 |
| n=4 | 5.21626 | 39.65166 | 44.86792 |

The two changes partially cancel under refinement. For these meshes
the 75–100 mm band fits in a single y cell. Averaging a quadratic adds
its quadratic coefficient times width²/12 to its center value. Hence
the width contribution also equals twice the edge reading minus the
+35 mm reading and the half-covered reading from `base_factor`. The
weight identity fails at n=5 across a cell boundary. The symmetric z
band cancels odd excitation. Run
`python -m benchmarks.base_edge --divisions 1 --z-m .075 .095`
for an off-center check with an odd contribution of −18.93 nrad to
the total on this coarse mesh. Spatial error remains unresolved.

加密时两项变化部分抵消。两档的 75–100 mm 均在同一个 y 单元中。二次
函数区间平均等于中点值加二次项系数乘宽度平方的十二分之一。因此宽度
贡献也等于 base_factor 边缘读数的两倍，减去 +35 mm 和半覆盖两项。
n=5 时跨过单元边界，权重等式失效。z 对称测区抵消奇部。上式另将
粗网格测区移至 z = 75–95 mm，合计变化中的奇部为 −18.93 nrad。
空间误差仍未定界。

### Clocks for two different areas / 两个非对称测区的时钟

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2 3; do python -m benchmarks.base_asymmetric --divisions $n; done
```

Use scikit-fem and extended precision as above. Both sensors span z = 75–95 mm.
The 6.5 ms sensor covers y = 80–100 mm. The 14.5 ms sensor requests −10 to
10 mm, of which 0–10 mm contributes. Each averages only its active area.
Evaluate the first filtered chord minus the second with a shared offset
(±1 ms) and three endpoint-matched rates (±2000 ppm). Optimize the two
distinct DOP853 interpolants along the six clock edges. If the first
trace cannot be shown decreasing, retain the wider independent outer
bound. Independent triggers can each use their own allowed clock. Check
both pairs of witnesses by direct tensor Taylor propagation.

两个测区均偏离 z 中线，第二个只有一半覆盖。对两条不同插值曲线分别
求值，重新寻找共钟和独立时钟下的极值。n = 2 时标称差为 45.3234 µrad，
共钟约 42.7787–45.9749 µrad，独立时钟约 35.5936–53.0508 µrad。
第一条曲线未能确认单调下降时，共钟外界退回独立时钟范围。见证时刻另用
张量泰勒推进复算。仅合成历程，范围以插值和给定系数误差假设为条件，
未定界网格、时间积分与舍入误差。

### Refine one direction / 逐轴加密

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_axes --base 2 --fine 3
```

Hold all sample pairs from the n = 4 asymmetric study fixed. For each grid
use separate Q2 mass, derivative and clipped sensor factors along x, y and z.
Compare 100 µs degree 24 and 50 µs degree 32 Taylor propagation. Differences
use binary64 reported readings, so a zero may reflect rounding. The
4×2×2 nominal 45.323398 µrad becomes 45.252006 µrad at 6×2×2. These
are fixed-time comparisons on a synthetic support. The clock that attains
an extremum can change with the grid.

沿用 n = 4 的非对称双测区见证时刻。三轴分别生成二次积分因子，
先仅加密一轴，再联合加密。4×2×2 到 6×2×2 的标称读数变化约
−71.39 nrad。两档泰勒结果先转成双精度再相减，差值为零可能源于舍入。
合成对照固定时钟，未重新搜索每张网格的极值。

### Re-optimize both triggers / 逐网格重求双触发时钟

Use the same asymmetric sensors, loading and clocks. The longitudinal
count is twice `--divisions`. The two `--transverse` counts are independent
y and z cell counts. Rebuild both local histories and optimize again on
each mesh. The optional `--time-guard-rad` enables an all-mode comparison
on **both full trigger intervals**, using the appropriate clipped chord
on each. For each DOP853 panel compare at eight Chebyshev roots and add
the modal eighth derivative remainder and the assumed numerical guard.
Expand both shared and independent extrema by the sum of the two window
bounds. Tensor Taylor readings check the chosen times separately.

```sh
export OPENBLAS_NUM_THREADS=1
for x in 2 3; do
  for y in 2 3; do
    for z in 2 3; do
      python -m benchmarks.base_asymmetric --divisions "$x" --transverse "$y" "$z" --time-guard-rad 1e-14
    done
  done
done
```

沿用非对称测区、载荷与时钟。x 轴单元数为 divisions 的两倍，y 和 z
单独指定。对每张网格重求共钟和独立时钟极值。给定每窗数值余量时，
在两个完整触发区间内分别用相应有效测区投影全部模态，在每个插值段
的八个切比雪夫根上比较，并计入八阶导数余项。两窗误差上界相加，
扩展两种时钟各自的极值区间。另在见证时刻用张量泰勒推进复核。

| Cells / 单元 | Shared high / 共钟高点 (µrad) | Fixed n=4 times / 固定时刻 (µrad) |
|---|---:|---:|
| 4×2×2 | 45.974933 | 45.969919 |
| 6×2×2 | 45.948533 | 45.947518 |

The shared peak changes by −26.40 nrad under x refinement, versus
−22.40 nrad at fixed times. The time allowance is below 2.001e−14 rad
on these two meshes, conditional on floating modal data and assumed
guards. No spatial or measurement uncertainty is included.

仅加密 x 轴，共钟高点变化 −26.40 nrad，固定时刻则为 −22.40 nrad。
两张网格的时间余量均小于 2.001e−14 rad，以浮点模态数据和给定数值
余量为条件。合成计算未涵盖空间误差和实测不确定度。

### Can separate refinements be added? / 逐轴变化可以相加吗？

Redirect the preceding eight-row loop to `clocks.jsonl`, then run

```sh
python -m benchmarks.base_interactions <clocks.jsonl
```

Use a single model and revision. The reader checks clock vertices,
requested and active areas, and the complete two-level mesh design.
Mixed forward differences start at the coarsest grid. For example
`xz` is the joint x,z value minus both single-axis values plus the base.
`joint_minus_additive` is the finest value plus twice the base minus
all three single-axis values. Use each time-adjusted interval directly
in that contrast, with exact rational arithmetic on the binary64
endpoints and outward rounding on output. This preserves unresolved
signs without assuming independent random errors.

将上面八行输出写入 clocks.jsonl 后运行。使用相同模型和版本，程序核对
时钟顶点、请求与有效测区以及两水平的八张网格。从最粗档取混合前向差：
xz 为联合加密值减去两项单轴值再加基准值。联合变化减去三个单轴变化
之和等于最细档加两倍基准再减三个单轴值。直接组合含时间余量的区间，
用二进制浮点端点的精确有理数进行计算，输出向外舍入。

| Extremum / 极值 | Joint change / 联合变化 (nrad) | Joint minus additive / 联合减单轴变化之和 (nrad) |
|---|---:|---:|
| Shared low / 共钟低 | −208.606 | −12.552 |
| Shared high / 共钟高 | −120.978 | +1.947 |
| Separate low / 独立时钟低点 | −77.662 | +2.409 |
| Separate high / 独立时钟高点 | −223.101 | −12.521 |

Rounded illustrative values. At the shared high, the y,z mixed
difference spans zero (about −0.128 to +0.114 prad) while x,z is
about +1.541 nrad. These are changes across discrete models only.

表内为近似值。共钟高点的 y,z 混合差约 −0.128 至 +0.114 prad，
符号未决。x,z 混合差约 +1.541 nrad。仅比较给定离散模型。

### Same clock on both grids / 两张网格用相同时钟

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_matched --base 2 2 2 --target 3 2 2 --slabs 32
```

Evaluate the target minus the base **at the same pair of physical times**
before optimizing. Each input triplet gives half the x count and the full
y and z counts. Use the asymmetric active areas above. Subtract the two
DOP853 interpolants per channel on the union of their steps. A channel
difference can turn inside a trigger window. Keep the six-edge witnesses,
and cover the clock polygon by rectangles. In each first-time slab [a,b],
bound the second time by [a+minimum skew, b+maximum skew] intersected
with its allowed window. Combine the two one-dimensional Bernstein ranges
conservatively and intersect with the earlier outer bound. Independent
clocks still use the same first and second triggers across grids, but
the two triggers may follow separate schedules.

取相同物理时刻的目标网格读数减基准网格读数，再对时钟求极值。输入
三元组依次为 x 单元数的一半以及 y、z 单元数。保持上文非对称有效测区，
逐通道合并两网格时间节点，在各段相减。差值在触发窗内可能有转折。
保留六条边的见证，将第一时刻分段。对每段，用最小及最大时差限制第二
时刻，再与其允许窗求交。各矩形内组合一维伯恩斯坦范围，保守约束共钟
极值。独立时钟允许两个测区各自计时，但每个测区跨网格保持同一时刻。

With y=z=2 and x changing from 4 to 6 cells, the shared maximum change
is about −5.523 nrad. Its minimum remains between −84.393 and −83.680
nrad. Independent triggers permit +8.179 nrad. These are conditional
interpolant comparisons with a 1e−14 rad coefficient guard. Tensor
Taylor replay checks specific witnesses only. Time propagation, spatial
and experimental errors are outside the intervals.

固定 y=z=2，x 从 4 加密至 6。共钟下变化量最大约 −5.523 nrad，最小值
仍在 −84.393 至 −83.680 nrad 之间。独立时钟可达 +8.179 nrad。仅对
插值历程及 1e−14 rad 系数余量假设成立。张量泰勒只复核具体见证，
区间未包含时间推进、空间与实测误差。

### Can both channels turn together? / 两个测区能同时转折吗？

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_matched --target 3 2 2 --stationary
```

For a separable difference F(t₁)−G(t₂), an interior extremum requires
both channels to admit local extrema. On each dense step mark a trace
strictly increasing or decreasing only when every successive Bernstein
coefficient difference has that sign with more than twice the assumed
coefficient guard. Retain uncertain and flat steps, plus joins between
opposite signs. Continuity is assumed. Discard candidate pairs only
when their time differences miss the allowed skew. Combine the surviving
value hulls with all six boundary edges. A surviving box need not contain
an actual extremum. The reported witnesses are still boundary schedules.

For x refinement alone the first channel has one candidate and the second
has none. The shared minimum change narrows to approximately −83.680382
to −83.680361 nrad. The interpolation and rounding assumptions above
still apply.

对于可分离差值 F(t₁)−G(t₂)，内点极值要求两个通道各自可能达到局部
极值。假设曲线连续。仅在一段内全部相邻伯恩斯坦系数差同号且绝对值
超过两倍假设余量时确认严格单调。保留未决段、平坦段和单调性相反的
相邻段接点。只剔除时差不可能满足要求的候选对。其余候选组合值域与
六边范围共同约束极值。保留的组合未必可行，见证仍取自边界。
仅加密 x 时第一通道有一个候选，第二通道没有，共钟低点缩至约
−83.680382 至 −83.680361 nrad。插值及舍入假设同上。

### Finite exposure after filtering / 滤波后的有限曝光

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.base_shutter --divisions 2 --transverse 2 2 --widths-s .00025 .00025
python -m benchmarks.base_shutter --divisions 2 --transverse 2 2 --widths-s .00025 .002
```

Keep the same asymmetric sensors. The clock controls the **center** of
each gate. Separate physical timers hold the two widths fixed in seconds.
Integrate the filtered chord as another DOP853 state. Take its endpoint
difference divided by gate width. Split the center timeline whenever
either endpoint crosses a dense step or drive corner. The difference
of the two translated degree-seven pieces retains degree at most seven.
Optimize again and check witness averages by accumulating the filtered
Taylor series directly, including any drive reversals inside the gate.

On the 4×2×2 synthetic grid two 250 µs gates give a shared maximum of
45.969497 µrad, about 5.44 nrad below the instantaneous maximum.
Extending only the second gate to 2 ms gives 45.849144 µrad. These
conditional interpolation ranges omit time propagation, spatial and
floating error beyond the coefficient guard. Very short gates can lose
precision by subtraction. Rate-dependent gate lengths require a
different model.

两测区位置不变，时钟控制曝光中心，独立的物理计时器固定各自的曝光
时长。将滤波弦角的积分作为附加状态，两端相减后除以时长。任一端点
跨越积分步或激励转折时均分段。两个平移后的七次插值多项式相减，
次数至多为七。重新求时钟极值，在见证时刻另用泰勒级数累计积分。

合成 4×2×2 网格双窗各 250 µs 时共钟高点约 45.969497 µrad，
比瞬时峰值低 5.44 nrad。仅延长第二窗至 2 ms 后为 45.849144 µrad。
区间只针对插值及给定系数余量，不含时间推进、空间及其余舍入误差。
短曝光端点相减可能损失精度。尚未模拟随时钟速率改变的曝光时长。

### Time allowance for all exposure centers / 全部曝光中心的时间余量

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2; do
  python -m benchmarks.base_shutter --divisions "$n" --widths-s .00025 .002 --time-guard-rad 1e-14
done
```

Adding a time guard enables a full-window comparison against the
integrated modal matrix exponential. On each translated step the
eighth derivative of a gate mean equals the endpoint difference of
seventh derivatives of the filtered signal divided by the duration.
Use twice the largest seventh derivative bound over all ramps divided
by that duration. This permits different endpoint ramps. At a drive
corner apply one-sided derivatives on each adjacent panel. Compare at
eight Chebyshev nodes per panel and include the interpolation remainder.
For the 4×2×2 example the gate centers span 33 and 30 panels, and the
combined time allowance is about 2.0002e−14 rad. The assumed guards
dominate. This leaves modal input errors and mesh uncertainty open.

设置时间余量后，用全模态矩阵指数的积分核对全部可行曝光中心。每段
窗均值的八阶导数等于滤波信号两端的七阶导数之差除以窗宽。取所有
激励段七阶导数界的最大值，乘二再除窗宽，可覆盖两个端点处于不同
激励段的情形。转折处按两侧分段取单侧导数。每段比较八个切比雪夫
节点并加入余项。4×2×2 的两个中心区间各有 33 和 30 段，合计时间
余量约 2.0002e−14 rad，主要来自给定假设。未界定模态输入及网格误差。

### Does the gate timer follow the clock? / 曝光计时跟随时钟吗？

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_shutter --widths-s .00025 .002 --rate-guard-rad-s 1e-20
```

Enable `rate_gates` for nominal gates inside the 6–18 ms clock
segment. At each fixed-clock witness multiply both widths by the
actual middle-segment rate factor. To allow for other schedules, bound
the perturbation for every center and expand the fixed-duration extrema.
For a continuous piecewise polynomial primitive J, the mean over width
w is the integral of J′(t+uw) for −½ ≤ u ≤ ½. Its width derivative
integrates uJ″ plus moving jumps in J′. The smooth contribution is
bounded by the span of J″ divided by eight, since a constant cancels.
Each jump contributes at most its magnitude divided by 2w. Integrate
these bounds over the allowed width change. The supplied guard in rad·s
applies to the primitive Bernstein coefficients on each dense step.

On 4×2×2 the two perturbations total about 1.737 nrad. The shared
maximum is enclosed by about 45.847406–45.850881 µrad. The fixed-gate
peak schedule now gives 45.848638 µrad. An illustrative 45.85 µrad
limit remains unresolved. These ranges cover the interpolants only.
The earlier modal time allowance applies to fixed durations.

仅当两个标称曝光窗均在 6–18 ms 时钟段内，才可启用随速率变化的曝光。
固定时长的见证按该段实际速率调整窗宽并复算。为覆盖其他时钟，在全部
中心上界定窗宽扰动。积分曲线 J 的二阶导数极差除以八，约束均值对
窗宽导数的光滑部分。另加 J′ 各接点跳变绝对值之和除以两倍窗宽，
沿允许的宽度变化积分。给定余量单位 rad·s，作用于积分曲线的伯恩斯坦
系数。4×2×2 双窗合计余量约 1.737 nrad，共钟峰值范围跨过示例门槛
45.85 µrad，暂不能判定。只针对插值，前述模态时间余量限固定时长。

### Narrow the common rate / 分段约束共钟速率

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_shutter --widths-s .00025 .002 --rate-guard-rad-s 1e-20 --rate-bins 4
```

In each middle-rate bin rebuild the feasible polygon of trigger centers
with the same endpoint synchronization. Optimize using widths at the bin
midpoint and expand by the within-bin width sensitivity. Recompute the
selected schedules at their actual rates. Combine all bins for the
shared clock only. On 4×2×2 the shared high lies around 45.848330 to
45.849199 µrad, below 45.85 only for these interpolants and guards.
This does not bound the physical peak or mesh error.

按中段速率分四格，各自重建保持首尾同步的中心时刻多边形，采用格中点
宽度求极值并加入格内窗宽余量。用见证的实际速率复算。仅合并共钟结果，
独立时钟仍保留原范围。4×2×2 共钟峰值约 45.848330 至 45.849199 µrad，
仅在给定插值及余量下低于 45.85，未约束真实峰值与网格误差。

### Independent rate bins / 独立时钟分格

The same four-bin command also reports independent extrema in
`rate_partition`. For each axis recover a feasible clock by interpolating
between the earliest and latest feasible clocks in the bin. Recompute the
witness using that clock's width. Take each channel's extreme over all
bins before subtracting the opposite extreme of the other channel.
This covers all 16 pairs with four solves. `independent_witness_indices`
selects the two zero-based rows, whose `axes` retain both schedules.
Only the indicated interpolants and coefficient guards are covered.

上述四格命令在 `rate_partition` 同时给出独立时钟范围。每个通道在格内
最早、最晚可行时钟间插值得到见证，用其实际窗宽复算。先跨格分别取极值，
再将一方最大与另一方最小相减（反向同理）。四次求解覆盖十六种配对。
`independent_witness_indices` 给出两个从零开始的格号，时钟见各格
`axes`。仅针对指定插值及系数余量。

### Gates across clock breaks / 窗端跨时钟断点

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_shutter --divisions 1 --widths-s .003 .009 --rate-guard-rad-s 1e-20 --rate-bins 4
```

The shutter study now opts into `follow_rate(..., cross=True)`. For
nominal widths below 10 ms only the first gate's left end can pass
6 ms and only the second's right end can pass 18 ms. Map each tail at
its own rate and normalize by the physical duration. The trigger is
then generally off center. To cover the full bin, first bound the
middle-rate gate, then add the error of changing a single end. Its
displacement is at most twice the global fractional rate limit times
the nominal tail. Divide by the minimum middle-rate width and multiply
by the span of primitive slopes over all affected panels. This bounds
the change of mean by mixing in or removing a strip, and may be loose
even with many middle-rate bins. Reported `endpoints_s` are physical
times. No claim of mesh convergence or clock calibration is made.

曝光算例现在显式启用跨段映射。标称宽度小于 10 ms 时，只有第一窗左端
可能早于 6 ms，第二窗右端可能晚于 18 ms。越界部分按相邻时段速率映射，
用物理时长归一化，触发时刻一般不再居中。先界定中段速率作用，再计入
增减单侧条带导致的均值变化。端点移动量至多为全局相对速率上限的两倍
乘越界时长，除以本格最小中段窗宽并乘所涉积分曲线斜率极差，得到附加
余量。只细分中段速率未必足够。`endpoints_s` 给出物理时刻。未核定网格
收敛或真实时钟校准。

### All admissible gate ends / 变宽窗端全时域核对

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_shutter --divisions 1 --widths-s .003 .009 --rate-guard-rad-s 1e-20 --rate-bins 4 --time-guard-rad 1e-14
```

When both guards are set, compare the primitive on each opening and
closing interval with the all-mode integral. Enlarge each half-gate
by the full rate tolerance in both directions, including clock breaks.
Normalize both primitives by the least admissible duration before the
Chebyshev comparison. The time guard now also applies to each normalized
endpoint in radians. Summing all four bounds covers both clock models
and every rate bin because the actual denominator cannot be smaller.
See `time_channels` and `*_time_adjusted_rad` in the rate reports.
Modal input, numerical guards and spatial errors still need independent
checks.

同时设置两种余量时，分别核对每个开窗、闭窗区间的积分曲线和全模态积分。
每个半窗按全局速率容差向两侧扩展，即使经过时钟断点也适用。切比雪夫
比较前，均除以最短容许时长。时间余量也逐一施加于归一化后的四个端点，
单位 rad。真实分母不会更小，因此四项相加覆盖共钟和独立时钟的全部格。
速率报告中的 `time_channels` 和 `*_time_adjusted_rad` 给出明细。模态
输入、数值余量与空间误差仍需独立核实。

### Correlated tail rates / 相邻速率相关性

For a partitioned study the representative clock now uses first rate
error x=0, middle error y at the bin midpoint m, and last error z=−m.
Include each tail's resulting shift in the reference mean and translate
the integration knots back to trigger time. First vary the centered
duration by the nominal width times y−m. The remaining one-sided changes
scale with x−(y−m) and −x/2−2(y−m), since x+2y+2z=0. Bound each with
the first-rate limit and the middle half-bin. The unpartitioned
`rate_gates` report retains the original global allowance.

分格时选取首段误差 x=0、中段误差 y 为格中点 m、末段误差 z=−m 的
参考时钟。参考均值包含窗端偏移，积分分段点相应平移回触发时间。
先对称改变窗宽，变化量为标称时长乘 y−m。由 x+2y+2z=0，剩余单侧
条带的变化分别正比于 x−(y−m) 与 −x/2−2(y−m)，用首段误差上限和
中段半格宽度约束。未分格的 `rate_gates` 保留原全局余量。

### Joint first and middle grid / 首段与中段联合分格

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_shutter --divisions 1 --widths-s .003 .009 --rate-guard-rad-s 1e-20 --rate-bins 4 --first-bins 4
```

Add `--first-bins` to restrict x. Clip each rectangle to |x/2+y| ≤ ppm
using rational grid cuts, then convert the surviving polygon to floating
point for signal evaluation. At fixed y, extremal x and common offset
translate both centers in the same direction. The cell reference uses
the nearest feasible x to the first-bin midpoint at the clipped middle
bin's center. Replace the global x limit in the tail allowances with
the maximum distance to the first-bin ends. The zero-based witness
indices address surviving rows, with explicit x and y intervals.

用 `--first-bins` 细分首段速率 x。按 |x/2+y| ≤ ppm 用有理数裁剪各格，
再转浮点求信号。固定 y 时，x 和共用偏移同向移动两个中心。参考时钟在
裁剪后的 y 区间中点处，选距首段格中点最近的可行 x。条带余量改用参考 x
到该格两端的最大距离。见证从零起按保留行编号，各行列出 x 和 y 的范围。

### Unresolved edge panels / 极窄边界分段

A projected clock edge may align knots from different channels so
closely that eight distinct sample times cannot be represented. In
the rate partition only, bound such a panel using its left endpoint
and a slope bound times the full panel length. On each resolved
single-channel projection, seven times the guarded adjacent Bernstein
coefficient differences divided by panel length bounds the absolute
slope. Weight by the two trigger speeds along the edge and sum. The
`narrow_edges` entries identify the ending vertex, number of unresolved
panels and largest added allowance per edge. An unresolved single-channel
projection still fails explicitly. This requires continuous traces
and the same coefficient and evaluation guards as the resolved panels.

时钟多边形边上，两通道的分段点可能过近，浮点数无法表示八个不同采样时刻。
速率分格遇到这种情形时，以左端值加减斜率界乘整段长度覆盖。单通道完整
投影的相邻伯恩斯坦系数差绝对值加两倍系数余量，乘七再除以段长，给出
斜率界。按边上两个触发时刻的变化率绝对值加权求和。`narrow_edges` 列出
对应终点编号、未能插值的段数及该边最大附加余量。若单通道投影本身
无法解析则仍报错。假设信号连续且给定的系数与求值余量成立。

### Fixed physical gates across meshes / 固定物理窗端跨网格比较

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.base_shutter --divisions 1 --widths-s .003 .009 --rate-guard-rad-s 1e-20 --rate-bins 4 --first-bins 4 > ../gates.json
python -m benchmarks.base_gate_axes ../gates.json --fine 2 2 2
```

Read the rate partition's four shared or independent witness schedules.
Carry their actual opening and closing times into each Q2 mesh. The
three fine counts specify half the x cell count, then y and z cells.
Integrate both filtered chords using extended precision Taylor steps
of at most 50 µs and degree 32. Subtract the second gate mean from the
first. Only half of the second requested sensor is active. Compare
single-axis and simultaneous changes at fixed times. These are witness
values, not reoptimized extrema. Temporal truncation and spatial error
remain open, particularly on finer meshes.

从速率分格中提取共钟、独立时钟各自的高低见证。固定真实开闭窗时刻，
带到各个 Q2 网格。加密参数依次为 x 单元数的一半、y 与 z 单元数。
用扩展精度、至多 50 µs 步长、32 阶泰勒积分求两路滤波读数，第一窗
均值减第二窗均值。第二测区仅半覆盖。比较单轴与共同加密后的变化。
这里固定见证，未在细网格重新求极值，时间截断与空间误差仍待核对。

Use `python -m benchmarks.base_gate_axes ../gates.json --fine 2 2 2 --modal`
to check the same schedules by assembling consistent mass and stiffness
with scikit-fem and integrating all filtered modes by matrix exponentials.
Match rows by axis and schedule. Agreement only tests the two numerical
paths at those endpoints. The dense eigenproblem can be costly.

在固定窗端命令后添加 `--modal`，以 scikit-fem 独立组装一致质量和刚度，
通过矩阵指数积分全部滤波模态。按轴和见证名称核对。两路吻合仅检验
指定窗端下的数值路径。稠密特征问题的代价可能较高。

### Calibrated base drive / 校准的基座驱动

```sh
python -m benchmarks.base_logs --steps 8 | python -m os_physics --analysis base_gauges - --fields pairs/axial/sampled/indicated_strain
```

In `base_history`, `sparse_history` or `base_gauges`, supply either
`base_m_s2` or named `acceleration_logs`. The example embeds two synthetic
CSV streams. Each channel contributes
`(raw-zero_raw)*m_s2_per_unit*pattern` in m/s² along the three axes
of the structure frame at `tick*seconds_per_tick+clock_offset_s`.
Provide projection coefficients for a translating base. Account for
gravity, orientation and bias before use. This does not estimate them
or infer rotation. A calibrated trace must cover the full interval
from zero, with gaps no larger than its optional `max_gap_s`.

The response grid merges requested times with every interior acceleration
sample. Each channel is piecewise linear there. `acquisition` retains
source, calibration, patterns, coverage, maximum gaps and integrated
velocity change. For gauges see `response/acquisition`. Sensor sampling
does not refine the dynamics. Refine `times_s` separately for Newmark
or interpolated gauge strains, and check modal truncation independently.
The synthetic pair at eight steps gives about 11.321 microstrain. This
is a reproducibility example without calibration evidence.

`base_history`、`sparse_history` 和 `base_gauges` 可在 `base_m_s2` 与
具名 `acceleration_logs` 中选择一个。示例内嵌两路合成 CSV。每路时间为
`tick*seconds_per_tick+clock_offset_s`，加速度为
`(raw-zero_raw)*m_s2_per_unit*pattern`，单位 m/s²。三分量投影系数按
结构坐标系给出，仅适用于基座平移。重力、安装朝向与偏置需事先处理。
各通道须覆盖从零开始的完整区间，间隔不得超过可选的 `max_gap_s`。

合并请求时刻和全部区间内采样点，各路分段线性插值。`acquisition`
保留来源、校准、投影、覆盖、最大采样间隔和速度增量，测区结果中见
`response/acquisition`。测区采样不改变动力学网格。另行加密 `times_s`
检查 Newmark 和测区应变插值误差，另核模态截断。八步示例差约
11.321 微应变，仅用于复算，未实测。

### Relative displacement probes / 基座相对位移测点

```sh
python -m benchmarks.base_probes | python -m os_physics --analysis base_history - --fields relative_probes/side
```

In modal `base_history`, add named `relative_probes` with `frame`,
`point_m`, unit `axis`, normal projection limit `tolerance_m`, and
physical `windows_s` start/stop pairs. Use the structure frame. Report
every admissible exterior triangle in `candidates`, including ties,
with the projected location and nodal weights. An empty list records
missing coverage. Check these associations after remeshing.

The predicted quantity is local displacement relative to the translating
base along a fixed direction. On every piece of the acceleration drive
augment each retained oscillator with its displacement integral. Split
at the window limits and add local integrals before dividing by duration.
Windows can overlap and do not change the original output grid. An optional
calibrated displacement `log` supplies a separate, piecewise-linear mean
for the same windows. `predicted_minus_log_m` is signed. Compare like
references, axis, bandwidth and clocks. No lag, gravity or baseline fit
is inferred. In this synthetic example the two discrepancies are about
−1.981 and −17.281 µm. Neither is an acceptance limit.

模态 `base_history` 可加入具名 `relative_probes`。在结构坐标系给出
`frame`、位置 `point_m`、单位方向 `axis`、法向投影距离上限
`tolerance_m` 和物理曝光起止时刻 `windows_s`。所有合格外表面三角形
均列在 `candidates`，包括并列候选、投影位置和节点权重。空列表表示
未覆盖。重新划分网格后需复查这些对应关系。

预测量为相对平移基座沿固定方向的局部位移。在每个分段线性加速度区间
给保留的模态振子增加位移积分状态，按窗端切分，累加各段面积再除以
窗长。允许重叠，保持原输出时间网格。可选校准位移 `log` 独立按分段
线性插值计算同窗均值。`predicted_minus_log_m` 为预测减日志。应保证
参考系、轴向、带宽和时钟一致，未拟合滞后、重力或基线。合成例中差值
约 −1.981、−17.281 µm，均不能用作验收门槛。

### Probe bandwidth / 测点带宽

```sh
python - <<'PY'
from benchmarks.base_probes import request
from os_physics.project import run
for tau in (.001, .005, .010):
    data = request()
    data["relative_probes"]["side"]["readout"] = dict(tau_s=tau, initial_m=0.)
    probe = run(data, "base_history")["relative_probes"]["side"]
    print(tau, probe["candidates"][0]["predicted_minus_log_m"])
PY
```

A probe's optional `readout` specifies a first-order lag with positive
`tau_s` and its initial indication `initial_m` at simulation time zero.
The lag runs through drive corners and gaps between windows. Integrate
the filtered signal over each window before comparison. The log is
already an indicated displacement. Keep the mechanical means under
`unfiltered_m`. At 1, 5 and 10 ms the second synthetic discrepancy is
about −14.699, −1.667 and +10.391 µm. Its sign depends on the assumed
bandwidth. This exercise supplies no independent calibration.

可选 `readout` 给出一阶滞后的正时间常数 `tau_s` 与仿真零时刻示值
`initial_m`。滤波状态贯穿激励转折与曝光间隙。对滤后示值逐窗积分，
与已有示值日志比较。机械位移均值保留在 `unfiltered_m`。时间常数分别
为 1、5、10 ms 时，合成第二窗的预测减日志约为 −14.699、−1.667、
+10.391 µm。方向受假设带宽影响，仍需独立校准。

### Common acceleration gain / 基座共用增益

```sh
python -m benchmarks.base_probe_gain
python - <<'PY'
from benchmarks.base_probe_gain import study
rows = study([i*.0005 for i in range(2,21)], [i*.0005 for i in range(-2,7)],
             [.95, 1.05], [.5e-6, 3e-6])["rows"]
print([(r["tau_s"], r["offset_s"]) for r in rows
       for c in r.get("candidates", []) if c.get("joint_gain")])
PY
```

Scale both synthetic acceleration channels by one unknown positive
factor. With zero initial states both predictions scale linearly.
For each displacement-log clock offset and probe time constant, retain
the entire gain interval consistent with the first window. Report the
second residual over that interval before intersecting with the second
tolerance. The defaults use ±5% gain and illustrative 0.5 and 3 µm
tolerances. Of 20 combinations, four lack time coverage, four fit the
first window and one fits both (5 ms lag, +2 ms clock, gain 0.95 to
about 0.958389). At 0.5 ms spacing, 13 combinations fit both. This
finite grid cannot identify a unique calibration.

两路合成加速度共用一个正比例增益。初态为零时，两窗示值随增益线性
变化。按位移日志时钟偏移及测点时间常数分组，保留满足首窗的整个增益
区间，先计算该区间的第二窗残差范围，再与第二窗容差相交。默认增益
±5%，示例容差分别为 0.5、3 µm。20 组中四组缺时间覆盖，四组可拟合首窗，
仅一组同时满足两窗（滞后 5 ms，时钟 +2 ms，增益 0.95 至约 0.958389）。
两参数间距均改为 0.5 ms 后有 13 组同时满足，不能据有限网格认定唯一标定。

### Between clock samples / 时钟采样点之间

```sh
python -m benchmarks.base_probe_clock --depth 12 --guard-m 1e-14
```

At each specified lag, split the displacement-log offset interval where
either gate end meets a record knot. The log mean is quadratic on each
piece. Its derivative is the opening minus closing displacement divided
by duration. Use this derivative and both means to construct three
Bernstein controls. Inflate the control range by the assumed error in
metres. Intersect the gains allowed by some value in each range
(`possible_gain`) and separately those fitting the whole range
(`common_gain`). Bisect ambiguous pieces to the requested depth.

With the default 5 ms lag row, each cell from about 1.20533 to 2 ms
has a nonempty common gain. Two cells near 1.204 ms remain unresolved.
Offsets above 2 ms lack time coverage. The assumption on numerical
errors, finite lag list and synthetic linear records limit the result.

逐个指定滞后值，将位移日志时钟偏移按窗端遇到采样点的时刻分段。
段内均值为二次多项式，导数为开闭窗位移之差除以窗长。利用导数及
两端均值形成三个伯恩斯坦系数，按给定米制误差扩展其范围。分别求
各窗范围内有点可拟合的必要增益交集 `possible_gain` 和拟合各窗整个
范围的充分增益交集 `common_gain`。不确定段二分至指定深度。
默认 5 ms 滞后行中，约 1.20533 至 2 ms 的各格均有共同增益，1.204 ms
附近两格未决，超过 2 ms 缺时间覆盖。仍依赖误差假设、有限滞后列表
和合成分段线性日志。

### Between lag samples / 滞后取值之间

```sh
python -m benchmarks.base_probe_band --bins 128 --depth 7 --guard-m 1e-14
```

Only for this undamped tetrahedron and probe, the z displacement u
obeys u″ + 12000 u = −az. The 0.4 tip weight cancels the participation
factor 2.5. For absolute acceleration impulse B up to gate closure,
|u′| ≤ B and |u| ≤ B/√12000 by the oscillator impulse response.
The derivative with respect to the lag time constant is minus u′
filtered by **two** consecutive unit-gain lags with zero initial state.
This follows by differentiating the first-order state equation. Each
kernel is positive and has integral one. The sensitivity of a gate
mean is therefore bounded by B, and integrating the filtered velocity
also bounds it by 2B/(width √12000). Multiply the smaller bound by the
lag half-bin and maximum gain. Add the result to the error guard used
for the clock panels.

This example gives 142 compatible, 1372 unresolved and 373 excluded
rectangles of unequal area. Counts are not probabilities. Each compatible
rectangle admits a gain common to all its points under the numerical
assumptions. There is no claim for other dynamics, unobserved offsets,
actual hardware or certified arithmetic.

仅在本无阻尼单四面体测点算例，顶点权重 0.4 与参与因子 2.5 抵消，
有 u″ + 12000 u = −az。记闭窗前加速度绝对值积分为 B，由振子脉冲响应
得 |u′| ≤ B、|u| ≤ B/√12000。对一阶滞后状态方程按时间常数求导，
结果等于负速度依次经过两个相同的零初态一阶滤波器。核非负且积分为一，
故窗均值灵敏度不超过 B。另将滤后速度积分得到界 2B/(窗宽 √12000)。
取较小值乘滞后半格与最大增益，加入时钟分段余量。

本例有 142 个相容矩形、1372 个未决、373 个排除。面积不等，计数不能
表示概率。每个相容矩形在给定数值假设下有覆盖全格的共同增益。不能
外推到其他动力学、缺时域覆盖的偏移、真实硬件或认证计算。

### Independent triangular pulse / 独立三角脉冲

```sh
python -m benchmarks.base_probe_band --triangle-check
```

The optional check fixes the axial pulse at 0, 7 and 20 ms with unit
peak. Superpose three analytical ramp responses, filter the ramp and
sine terms separately, and subtract the time constant times the filtered
displacement from the raw primitive to get the filtered integral.
Reject a midpoint discrepancy above the specified guard after gain
scaling. For the variation within a lag bin, interpolate its two
closed-form endpoint means. The second lag derivative is twice the
mechanical acceleration filtered through three identical lags. Its
gate mean is bounded by the lesser of 2(1 + √12000 B) and 4B/width.
Multiply by the squared bin width divided by eight to cover interpolation
error and retain the tighter of the two variation bounds.

For the default 128 bins, maximum absolute midpoint disagreement
is about 3.39e−20 m. Unresolved area decreases from about 8.37% to
1.09% of the covered lag/clock rectangle. Area describes geometry
only. The finite precision assumptions and missing clock coverage remain.

可选检查限定轴向三角脉冲在 0、7、20 ms 处转折，峰值为一。叠加
三个斜坡解析响应，将斜坡与正弦项分别滤波。从原积分减时间常数乘
滤后位移，得到滤后积分。若格中点偏差乘增益上限超过指定余量则拒绝。
对滞后格两端解析均值线性插值。时间常数二阶导数等于两倍的三级同参
滤后机械加速度，窗均值界取 2(1 + √12000 B) 和 4B/窗宽的较小者。
乘滞后格宽平方再除八得到插值余量，与前述变化界取小。

默认 128 格的中点最大绝对差约 3.39e−20 m。未决面积占已有覆盖的滞后
与时钟矩形约从 8.37% 降至 1.09%。面积仅描述几何范围。数值精度假设
和时钟缺覆盖仍需保留。

### Damped probe sensitivity / 阻尼模型测点灵敏度

In a relative probe use `"readout": {"tau_s": 0.005, "initial_m": 0, "lag_bounds": true}`.
Each projection candidate reports `lag_bounds.first_m_s` and
`second_m_s2` in gate order. They bound the magnitudes of the first
and second derivatives of the indicated mean with respect to any
positive time constant. Multiply the first by the time-constant change
for a variation allowance, or the second by the squared interval
width divided by eight for linear interpolation error.

With nonnegative modal decay, the norm of (velocity, angular frequency
times displacement) grows at most at the absolute modal forcing rate.
Integrate a trapezoidal upper bound up to each gate closure, then use
the modal equation to bound acceleration. Combine with absolute
projection weights and the cascade identities above. Bounds apply
to retained modes from mechanical rest with a fixed initial indication.
They omit discarded modes, mesh, clock, calibration and floating-point
errors.

For nonzero initial_m = Y, add the derivative bounds of
Yτ(exp(−a/τ)−exp(−b/τ))/(b−a). At t=a,b set x=t/τ. The two
derivatives of τ exp(−x) are (1+x) exp(−x) and x³ exp(−x)/t
(the latter zero at t=0). Each is nonnegative and bounded by 1 and
27 exp(−3)/t respectively. Bound each endpoint difference by the larger
bound, using only b for the second derivative when a=0. For a>0 also
take the smaller bounds from differentiating exp(−x) under the integral:
maximize x² exp(−x) and |x³(x−2) exp(−x)| at 2 and 3±√3 respectively,
then divide by a and a². Multiply these integrand bounds by |Y|.

在相对测点的 `readout` 设置 `lag_bounds=true` 并给出固定 `initial_m`。
每个投影候选按窗序报告 `lag_bounds.first_m_s`、`second_m_s2`，
约束示值均值相对任意正时间常数的一阶、二阶导数绝对值。前者乘时间
常数变化量可界定示值变化，后者乘区间宽度平方除八可界定线性插值误差。

非负阻尼下，模态速度与角频率乘位移组成的向量，其范数增长率不超过
模态激励绝对值。逐窗积至闭窗时刻，按梯形上界累积，再按模态方程约束
加速度。结合投影权重绝对值及前述滤波级联关系求界。适用于结构从静止
起步、示值初值固定的保留模态，未计舍弃模态、网格、时钟、校准及浮点误差。

非零初值 Y 的衰减项对窗均值的贡献为 Yτ(exp(−a/τ)−exp(−b/τ))/(b−a)。
令 x=t/τ。τ exp(−x) 对 τ 的一、二阶导均非负，上界各为 1 与
27 exp(−3)/t，t=0 时二阶导为零。故端点差取两上界中较大者，
a=0 时二阶导仅需右端。a>0 时另对被积函数求导，在 2 与 3±√3 处
分别取 x² exp(−x) 与 |x³(x−2) exp(−x)| 的最大值，分别除以 a 与 a²，
乘 |Y| 后与端点界取小。

```sh
python -m benchmarks.base_probes | python -c 'import json,sys
d=json.load(sys.stdin)
p=d["relative_probes"]["side"]
p["windows_s"]=[[0,.004],[.004,.011],[.011,.033]]
p["readout"]=dict(tau_s=.005,initial_m=4e-8,lag_bounds=True)
print(json.dumps(d))' | os-physics --analysis base_history - --fields relative_probes/side/candidates/0/lag_bounds
```

### Discarded modes / 舍弃模态

```sh
python -m benchmarks.base_probe_tail
```

Set `truncation_bound=true` on a relative probe. Each projection's
`truncation.bound_m` covers both mechanical and lagged means against
all modes of the **same** discrete model, with unchanged sensor initial
state. Compute omitted modal forces from the existing eigensystem
without propagating the omitted states. For angular frequency w,
decay d and absolute modal force impulse B through closure, use B/w
for displacement and B for velocity. Integrating the modal equation
over the gate gives a second bound (3 + 2d/w)B divided by w² and
duration. A causal positive unit-gain lag preserves these bounds:
it averages earlier responses, extended by zero before excitation.
Take the smaller per mode, then sum with absolute probe weights.

At the synthetic support tip (0.2, 0.08, 0.06) m, with 8 of 24 modes,
the second indicated mean differs by about +0.028 µm from all modes.
Its truncation allowance is about 0.195 µm. These results leave mesh
and eigensystem errors open. A zero allowance at full count addresses
only truncation.

在相对位移测点设置 `truncation_bound=true`。各投影的
`truncation.bound_m` 给出机械与滤后窗均值相对同网格全模态解的
截断余量，传感器初态不变。利用已有特征系计算舍弃模态激励，无需推进
这些模态。角频率 w、衰减系数 d、闭窗前模态力绝对值积分上界 B 给出
位移界 B/w 和速度界 B。对模态方程作窗内积分，另得
(3 + 2d/w)B 除以 w² 与窗长的界。单位增益、正核、因果滞后相当于
对更早的响应取加权平均，激励前按零延拓，故这些界仍适用。每阶取小后
按测点投影权重绝对值求和。

合成支座端点 (0.2, 0.08, 0.06) m 处，24 阶中保留 8 阶，第二窗示值
相对全模态约 +0.028 µm，截断余量约 0.195 µm。全阶时余量为零仅指
模态截断，未界定网格与特征系误差。

### Keep the probe fixed / 保持测点不动

```sh
python -m benchmarks.base_probe_mesh --count 8
python -m benchmarks.base_probe_mesh --count 9
```

Reuse the damped support, calibrated drive and probe from the previous
example. Reproject the same physical point on each tetrahedral mesh.
The second full-mode reading in µm changes from −56.268 to −58.241,
−55.925 and −62.450 when refining x, y and z separately. With all
three refined it reaches −66.657. This change exceeds the combined
8-mode truncation allowances on those two meshes. Two faces meet at
the probe on the y refinement. Both are retained and agree. Mirroring
y and z gives −66.642. Count 8 splits a repeated mode there. Preserve
the refusal under `truncation_error` alongside the full response.
At count 9 the second indicated change on this mesh is +0.028 µm.
Six meshes do not establish a spatial error bound.

沿用上一例的阻尼支座、校准驱动和测点，固定物理位置并逐网格重投影。
单独加密 x、y、z 时，第二窗全模态示值从 −56.268 µm 分别变为
−58.241、−55.925、−62.450 µm。同时加密后为 −66.657 µm，变化超过
粗细两网格八阶截断余量之和。加密 y 时测点位于两面交界，两候选均保留，
示值一致。镜像 y、z 后为 −66.642 µm，取八阶会拆开重复模态，在
`truncation_error` 保留拒绝原因及全阶响应。取九阶后该网格第二窗
与全阶之差约 +0.028 µm。六个网格未建立空间误差上界。

### Quadratic displacement at the same point / 同点二次位移

```sh
python -m benchmarks.base_probe_tensor --divisions 1 2
```

Apply the same acceleration logs and Rayleigh coefficients to
tensor-product quadratic bricks. Evaluate the tip plane at y=80 mm,
z=60 mm with quadratic shape functions, then integrate all filtered
modes over the original two windows. The 108 and 600 free-coordinate
models give −72.418 and −72.199 µm in the second window. The linear
tetrahedral model with 108 free coordinates gave −66.657 µm. Similar
coordinate counts do not imply similar response. The 108-coordinate
quadratic calculation also has a direct displacement-velocity ODE
check. These finite comparisons leave the limiting value unresolved.

对张量积二次六面体施加相同的基座加速度记录与瑞利阻尼系数。在端面
y=80 mm、z=60 mm 处按二次形函数取值，沿原两窗积分全部滤波模态。
108 和 600 个自由坐标时，第二窗分别为 −72.418、−72.199 µm。
108 自由坐标的一阶四面体为 −66.657 µm。相同自由度不能保证响应
相近。另在 108 自由坐标二次模型直接积分位移与速度方程核对。
这些离散比较尚未确定极限值。

### Face area and mesh axes / 端面面积与网格方向

```sh
python -m benchmarks.base_probe_tensor --axes --patch-m .02 .02
```

Center a rectangular footprint of the specified y and z widths on
the probe. Average the active part only and report its coverage.
Separate x, y and z refinement gives second-window point means of
−72.198, −72.414 and −72.460 µm. For the five meshes, the 20 mm
square mean minus the point in that window ranges from about 0.00037
to 2.825 nm. These changes do not bound finite-area effects elsewhere.

在测点周围沿 y、z 给定矩形宽度，仅对覆盖部分取均值并报告覆盖率。
单独加密 x、y、z 时第二窗点值约 −72.198、−72.414、−72.460 µm。
五个网格中，20 mm 方形测区第二窗均值减点值约为 0.00037 至
2.825 nm。不能据此约束其他位置的面积效应。

### Global polynomial check / 全局多项式核对

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.base_probe_ritz
python -m benchmarks.base_probe_ritz --degrees 5 --slopes 1 -1
python -m benchmarks.base_probe_tensor --patch-m .02 .02
```

Keep the same synthetic drive, filtering, windows and 20 mm square. Replace
the bricks with a single global Legendre expansion of degrees (2p,p,p).
Adjacent polynomial sums enforce the clamp. Integrate with degree+1 Gauss
points per axis. The modal time propagator is shared. For p=2 through 5,
the second window gives −72.2082, −72.2048, −72.1985 and −72.2108 µm.
Agreement at 600 coordinates with the quadratic bricks (−72.1990 µm)
does not bound spatial error. At p=5 retaining nine modes changes the
reading by −4.34 nm. Eight splits a repeated mode and is rejected.
The separable sensitivity multiplies factors 1+slope·t for t from −1 to 1
across each requested interval. Report both area and sensitivity coverage,
normalizing the reading on the overlap. Slopes (+1,−1) change the full
p=5 reading by +8.29 nm. These are finite comparisons without calibration.

保持同一合成激励、滤波、时间窗和 20 mm 方测区。在整个支座上使用
(2p,p,p) 阶勒让德多项式，相邻两项之和满足固支，各轴高斯点数为阶次加一。
共用模态时间推进。p 从 2 到 5 时第二窗为 −72.2082、−72.2048、−72.1985、
−72.2108 µm。600 自由度时虽与二次砖的 −72.1990 µm 接近，仍不能约束
空间误差。p=5 保留九阶改变 −4.34 nm，八阶拆开重根被拒绝。两轴灵敏度
因子 1+slope·t 相乘，t 沿请求区间从 −1 到 1。分别报告面积和灵敏度覆盖率，
只对重叠部分归一化。斜率 (+1,−1) 使 p=5 全阶结果改变 +8.29 nm。
仅离散比较，未经实测标定。

### Common delay search / 共用延迟搜索

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_ritz_clock --per-ms 100
```

Shift both windows together from −2 to +70 ms to explore the available
synthetic record. Advance each filtered oscillator and its integral with a
fixed matrix exponential, restarting the affine drive at each knot. Search
each window, their difference and the signed modal error separately.
At 10 µs spacing the second-window minima for p=2,3,4,5 are −137.117,
−140.053, −140.274 and −140.423 µm at 14.97, 15.26, 15.30 and 15.31 ms.
At p=5 the second minus first ranges from −98.762 to +110.956 µm.
The nine-mode error for this difference reaches +9.04 nm near 9.13 ms.
These sampled extrema leave the continuous clock and spatial limits open.

两窗同时移动 −2 至 +70 ms，探索合成记录的可用范围。固定矩阵指数
推进各滤波振子及其积分，在每个折点重设仿射激励。分别搜索单窗、
两窗差及有符号模态误差。间距 10 µs 时 p=2、3、4、5 的第二窗最小值
为 −137.117、−140.053、−140.274、−140.423 µm，延迟分别为
14.97、15.26、15.30、15.31 ms。p=5 第二窗减第一窗为 −98.762
至 +110.956 µm，九阶截断对此差值的误差在 9.13 ms 附近达到
+9.04 nm。仅为采样极值，连续时钟与空间极限未决。

### Between sampled delays / 延迟采样点之间

For the same command, subtract `interpolation_m` from each sampled minimum
and add it to each maximum to allow for intermediate common delays.
For modal force F and angular frequency ω, differentiating the damped
oscillator from rest gives energy norm √(q″²+ω²q′²) ≤ V where
V = |F(0)| + ∫|F′|dt. The zero-state first-order lag preserves both
bounds on the derivatives because q and q′ start at zero. A window of
width w therefore has second delay derivative bounded per mode by
V min(1,2/(ωw)), using either average acceleration or the difference of
endpoint velocities. Multiply by absolute projection and grid spacing
squared over eight, then sum relevant modes and windows. At p=5 and
10 µs, the two-window difference allows about 0.107 nm for all modes and
0.00844 nm for the signed nine-mode error. This bounds delay interpolation
alone in exact arithmetic, excluding eigenpair, propagation and spatial errors.

同一命令输出的各采样最小值减、最大值加 `interpolation_m`，计入中间
共用延迟。静止起步，对模态方程求导，能量范数 √(q″²+ω²q′²) 不超过
V = |F(0)| + ∫|F′|dt，其中 F 为模态力，ω 为角频率。初始位移和速度
均为零，零初态一阶滤波保持两项导数界。对窗宽 w，分别用平均加速度
和端点速度差得到延迟二阶导数界 V min(1,2/(ωw))。乘投影绝对值和
网格间距平方的八分之一，对相关模态与时间窗求和。p=5、10 µs 时，
两窗差全模态余量约 0.107 nm，九阶截断有符号误差的插值余量约
0.00844 nm。只约束精确算术下的延迟插值，未计特征对、推进与空间误差。

### Ramp residues at the clock witnesses / 延迟极值点的斜坡留数核对

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_residues --degrees 2 3 4 5 6
```

At each sampled minimum and maximum, superpose the slope changes in
modal force from the initial zero level. Invert the integrated, filtered
unit ramp response 1/[s³(1+τs)(s²+cs+ω²)] by residues. Use the initial
zero area to cancel the constant term with the three simple poles.
Repeated or nearly coincident nonzero poles remain unsupported.
The temporal check shares the spatial eigensystem. At p=6 the second
window minimum is −140.476 µm, about 53 nm below p=5. At both extrema
of that window the two time methods differ by less than 1e−15 m for
p=2 through 6. This agreement cannot bound spatial error.

在采样最小和最大值位置，从零初值叠加模态力的各次斜率变化。用留数
反演单位斜坡滤波积分响应 1/[s³(1+τs)(s²+cs+ω²)]，利用初始积分为零
消去常数项与三个单极点初值之和。非零极点重合或过近仍不支持。时间核对
共用空间特征系。p=6 第二窗最小值 −140.476 µm，比 p=5 低约 53 nm。
p=2 至 6 的第二窗两极值点两种时间方法差均小于 1e−15 m，仍无法
约束空间误差。

### Sparse brick check at fixed delays / 固定延迟的稀疏砖单元核对

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_sparse_patch --n 3 4 --counts 48 96 128
```

Use shift-invert Q2 modes on the same 20 mm patch at nominal delay and
the two p=5 second-window witnesses. For each modal slope jump J in the
initially zero force, the omitted oscillator has a particular response
J(t−c/λ)/λ from that knot, with λ the squared angular frequency and c the
Rayleigh decay coefficient. Apply the filter and integrate this correction
using static solves after removing the retained loads. The homogeneous
part cancels the initial particular displacement and velocity. Its energy
bounds its magnitude by |J|√(1/λ+(c/λ)²)/λ. Cauchy-Schwarz pairs the
omitted readout coefficients divided by λ with the remaining factors.
Evaluate both norms by mass and stiffness solves. Sum over jumps. Positive
lag and window averages preserve this allowance.

At +15.31 ms the corrected 128-mode second windows are −140.07430 and
−140.26253 µm for 1764 and 3888 coordinates. The 188 nm shift exceeds
the combined 36 and 48 nm omitted-mode allowances, while the nominal
shift of 8.5 nm does not. This comparison assumes exact retained
eigenspaces and solves. It excludes spatial and arithmetic errors.

同一 20 mm 测区取标称延迟及 p=5 第二窗两个极值点，采用稀疏移位求逆
二次砖模态。初始模态力为零，每次斜率跳变 J 后，舍弃振子的特解为
J(t−c/λ)/λ，时间从该折点起算，λ 为角频率平方，c 为瑞利阻尼系数。
移除保留载荷后用静态求解计算特解的滤波及积分修正。齐次部分抵消初始
特解位移和速度，能量给出幅值界 |J|√(1/λ+(c/λ)²)/λ。测区模态系数除以
λ 后与剩余因子用柯西不等式配对，利用质量和刚度求解得到两项范数，
对跳变求和。正滤波和窗均值保持余量。

+15.31 ms 时，1764、3888 个自由度保留 128 阶修正后第二窗分别约
−140.07430、−140.26253 µm。约 188 nm 变化超过 36、48 nm 两项
余量之和，标称时约 8.5 nm 的变化未超过。假设保留特征子空间与求解
精确，未计空间与算术误差。

### Window-specific sparse remainder / 按窗收紧稀疏余量

In the same run, `window_bound_m` also accounts for integration. For a
homogeneous correction h with energy amplitude A, λh = −(h′+ch)′ and
|h′+ch| ≤ A√(λ+c²). Over any overlap of duration d the integral magnitude
is at most A min(d,2√(1/λ+(c/λ)²)). With nonnegative Rayleigh coefficients
the second factor decreases with λ, so use the first omitted eigenvalue.
The lag forms a positive mixture of earlier integrations. Their overlap
with each causal term never exceeds that of the unshifted window.
Divide by exposure and sum over jumps.

For the two 128-mode models the nominal second-window allowances shrink
to 1.67 and 2.28 nm. Their sum now falls below the 8.53 nm change. This
isolates a discrete mesh effect assuming exact modes and solves, without
settling which mesh is closer to the continuum.

同一运行中 `window_bound_m` 进一步考虑窗积分。齐次修正 h 的能量幅值
为 A 时，λh = −(h′+ch)′，且 |h′+ch| ≤ A√(λ+c²)。任一重叠时长 d
内积分绝对值至多 A min(d,2√(1/λ+(c/λ)²))。非负瑞利系数下后一项随 λ
递减，可用首个舍弃特征值。滞后相当于更早积分的正权混合，各因果项的
重叠时长均不超过原窗。除以曝光时长，再对跳变求和。

两套 128 阶模型的标称第二窗余量收紧至 1.67、2.28 nm，合计低于
8.53 nm 的变化。假设特征系与求解精确，可分辨离散网格效应，仍未判明
哪套网格更接近连续体。

### Independent cutoff count / 独立复核模态计数

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_sparse_patch --n 3 4 --counts 128 --check-cut
```

Place σ halfway between the last retained and first omitted squared
angular frequencies. Count negative pivots of the diagonally scaled
K−σM with symmetric ordering and no threshold pivoting. Reject different
row and column permutations, tiny pivots and count disagreement. Check
the mass Gram matrix and the residual in inverse mass norm divided by
the modal mass norm. Report its ratio to the eigenvalue and, for the
two bordering modes, to the distance from σ.

At 324.967 and 313.606 Hz both counts are 128. Maximum relative residuals
are below 3×10⁻¹². The largest absolute scaled pivot on the finer mesh
is about 1759. Pivot growth and finite precision limit this numerical
check. It does not certify the inertia or bound errors in the readings.

在末个保留与首个舍弃角频率平方的中点取 σ。对 K−σM 作对角缩放、
对称排序，不按阈值换主元，统计负主元。拒绝行列置换不同、过小主元
或计数不符。检查质量格拉姆矩阵，用逆质量范数的残差除以模态质量范数，
分别与特征值和边界两阶到 σ 的距离相比。

324.967、313.606 Hz 处计数均为 128，最大相对残差均小于 3×10⁻¹²。
较细网格缩放后最大主元绝对值约 1759。主元增长和有限精度限制此数值
核查，未认证惯性计数，未给出读数误差界。

### Common delay on two Q2 meshes / 两套 Q2 网格同钟延迟

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_patch_clock --base 3 --fine 4 --count 128 --per-ms 100
```

Slide both fixed-patch exposures together from −2 to +70 ms relative to
the drive. Subtract at each delay before searching for extrema. Integrate
retained modes by repeated matrix exponentials on 10 µs ticks. Add the
static correction as above. For a corrected displacement term A times a
filtered ramp plus B times a filtered step, the speed is at most
|A|+|B|/τ. Twice that divided by exposure bounds curvature of its window
mean, even across drive knots. Use the retained-mode curvature allowance
from the Ritz study and add both interpolation allowances (curvature
times tick squared over eight). The causal window tail is nondecreasing,
so use its right endpoint on each interval. Witnesses give the inner
bounds on extrema, with modal uncertainty at that tick.

For the second window the nominal corrected fine minus coarse is −8.53 nm.
The minimum is between −413 and −404 nm (witness 37.07 ms), the maximum
between +311 and +320 nm (70 ms). Thus even the sign of this mesh change
depends on delay. The ranges assume exact arithmetic and eigenspaces on
these two synthetic models. They exclude floating-point and continuum
errors. The witness times need not locate the exact extrema.

两个固定测区曝光窗一起相对驱动平移 −2 到 +70 ms。先在同一延迟求差，
再找极值。每 10 µs 以矩阵指数递推保留模态，并加上静力修正。
修正位移由系数 A 的滤波斜坡与系数 B 的滤波阶跃组成，各项速度界为
|A|+|B|/τ。乘二除以曝光时长即得窗均值曲率界，跨越驱动节点仍适用。
保留模态沿用 Ritz 算例曲率界。两项均按曲率乘钟格步长平方除八
计入插值余量。因果窗尾项余量单调不减，各格取右端。极值内界用
具体时刻的读数及其模态余量。

第二窗标称修正值细减粗为 −8.53 nm，最小值在 −413 到 −404 nm
之间（见证延迟 37.07 ms），最大值在 +311 到 +320 nm 之间（70 ms），
网格变化的符号随延迟而变。假定两个合成离散模型的运算与特征子空间
精确，未计浮点及连续体误差。见证时刻未必是准确极值时刻。

### From Ritz residuals to metres / 从 Ritz 残差到测区位移

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_ritz_defect --degrees 2 3 4 5
```

Take the symmetric lower-triangle completions used by the dense eigensolver
as the reference. For computed modes B, diagonal squared frequencies Λ and
projected forcing g, the physical equation defect of Bq is
F − MBg − (KB − MBΛ)(q + βq′). Assume exact integration, nonnegative
Rayleigh coefficients and rest initial conditions. For each scalar oscillator
let V be the absolute initial forcing plus total variation. A unit step is
a static shift plus an unforced response with nonincreasing energy, giving
|q| ≤ 2V/λ and |q′| ≤ V/√λ. No individual mode matching is needed.

Integrate the inverse-mass norm of the defect, using trapezoids for the
piecewise linear load mismatch (convex norm) and column norms for the
modal residual. This bounds the error energy norm by work balance.
Multiply by √(rᵀK⁻¹r) for patch vector r, then add the computed projection
mismatch weighted by the q bounds. The positive lag and averaging window
preserve the uniform allowance. A difference of windows can use twice this.

For the fixed synthetic patch at p=2,3,4,5 the estimates are approximately
0.013, 0.039, 0.118 and 0.197 pm with 64 significant bits in long double.
These numerical estimates isolate modal and projection defects. Matrix
assembly, damping arithmetic, time integration, estimator rounding and
continuum errors are outside this comparison.

以稠密特征求解器实际使用的下三角对称补全为参照。计算振型 B、角频率
平方对角阵 Λ、投影载荷 g 下，Bq 的物理方程缺陷为
F − MBg − (KB − MBΛ)(q + βq′)。假定精确积分、非负瑞利系数及静止初态。
每阶载荷初值绝对值加总变差记 V。单位阶跃响应为静态平移加能量不增的
自由响应，故 |q| ≤ 2V/λ，|q′| ≤ V/√λ。无需逐阶配对。

按功平衡，缺陷的逆质量范数积分约束误差能量范数。分段线性载荷差
利用范数凸性作梯形上界，模态残差逐列取范数。乘测区向量 r 对应的
√(rᵀK⁻¹r)，再加按 q 界加权的投影差。正滞后核及曝光平均保留此统一
余量，两窗作差可用两倍。

合成固定测区 p=2、3、4、5 时估计约 0.013、0.039、0.118、0.197 pm，
long double 有效位数为 64 位。仅隔离模态和投影缺陷，未计矩阵装配、
阻尼算术、时间积分、估计量自身舍入与连续体误差。

### Independent polynomial integrals / 独立多项式积分

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_ritz_integrals --degrees 2 3 4 5
```

Keep the computed eigensystem and projected drive and readout, replacing
the reference matrices, input and patch in the preceding defect estimate.
On [−1,1] use orthogonality, ∫Pᵢ′Pⱼ = 2 for positive odd i−j and zero
otherwise, and ∫Pᵢ′Pⱼ′ = k(k+1) for equal parity with k=min(i,j), zero
otherwise. Scale to the physical lengths and combine adjacent polynomials
at the clamp. Evaluate patch means from rational endpoint values of the
Legendre antiderivatives. Products use long double and Cholesky norms
use binary64.

For p=5 the largest absolute entry differences from Gauss assembly are
1.09×10⁻¹⁵ kg or less in mass, 1.01×10⁻⁷ N/m or less in stiffness and
below 4.1×10⁻¹⁶ in patch weights. Including these changes in the residual
still gives approximately 0.197 pm. This is a combined estimate for the
specified discrete model, with no guarantee of outward rounding.

保留计算特征系及已投影的驱动与读数，替换前述缺陷估计中的参照矩阵、
输入及测区。用 [−1,1] 上的正交性，i−j 为正奇数时 ∫Pᵢ′Pⱼ = 2，
否则为零。令 k=min(i,j)，同奇偶时 ∫Pᵢ′Pⱼ′ = k(k+1)，否则为零。
缩放至实际长度，约束端组合相邻多项式。由原函数的有理端点值求测区
均值。乘积用 long double，Cholesky 范数用双精度。

p=5 相对高斯装配的最大元素绝对差，质量不超过 1.09×10⁻¹⁵ kg，
刚度不超过 1.01×10⁻⁷ N/m，测区权重小于 4.1×10⁻¹⁶。
将这些差异计入残差后仍约 0.197 pm。这是指定离散模型的联合估计，
未保证向外舍入。

### Time propagation with repeated poles / 含重极点的时间推进核查

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.base_probe_ritz_time --degrees 2 3 4 5 --digits 40
python -m benchmarks.base_probe_ritz_time --degrees 2 3 4 5 --digits 55
```

Hold the binary64 squared frequencies, projected loads, lag, observation
weights and time arguments fixed. Recompute damping as 20 + 0.0001λ in
high precision. Invert 1/[s³(1+τs)(s²+cs+λ)] for the integrated filtered
ramp. At each pole of multiplicity k, remove its factors and expand the
remaining product through order k−1. This also handles an exactly repeated
pole. Near coincidences can still lose digits. Check precision separately.

On the synthetic fixed patch at delays 0, 37.07 and 70 ms, p=2 through 5,
the largest absolute difference from the high-precision readings is below
1.9×10⁻¹⁷ m for repeated 10 µs ticks and 2.8×10⁻¹⁹ m for direct matrix
exponentials. These are sampled discrepancies. They neither cover all
delays nor include spatial or eigensystem errors.

固定双精度的角频率平方、投影载荷、滞后、观测权和时间参数。高精度
重算阻尼 20 + 0.0001λ。将 1/[s³(1+τs)(s²+cs+λ)] 逆变换得到滤波
斜坡积分。对每个 k 重极点，移除对应因子，将其余乘积展开到 k−1 阶。
适用完全重合的极点，近重合仍可能损失有效位，需另查精度。

合成固定测区延迟 0、37.07、70 ms，p=2 至 5，与高精度读数最大绝对差
在 10 µs 钟格递推时低于 1.9×10⁻¹⁷ m，直接矩阵指数时低于 2.8×10⁻¹⁹ m。
仅限这些样点，未覆盖所有延迟或空间、特征系误差。

### Common delays across spatial bases / 不同空间基底的共同延迟

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_patch_bias --n 4 --p 5 --count 128 --per-ms 100 --threshold-m 1e-7
```

Subtract the corrected sparse Q2 estimate from the full global Ritz prediction
on the same 20 mm square patch, at each common delay from −2 to 70 ms.
For each clock interval use the sum of interpolation allowances and the
right endpoint Q2 tail. With that radius e and linear interpolant L, integrate
the lengths satisfying |L| > threshold + e and |L| > threshold − e to
bracket the delay measure. A constant exactly at threshold contributes zero.

In this synthetic example the nominal second window difference is −11.46 nm.
The minimum lies between −351 and −345 nm and the maximum between 266
and 272 nm. The absolute difference exceeds 100 nm over 51.14 to 51.97 ms
of delay choices. These conditional estimates assume exact discrete modal
spaces and arithmetic. The measure gives neither a clock probability nor
a continuum error bound.

固定同一边长 20 mm 方形测区，延迟 −2 至 70 ms，逐时刻以全部整体
Ritz 模态预测减去稀疏 Q2 修正估计。各时钟格取两种插值余量与右端
Q2 尾项之和 e，按线性插值 L 分别累计 |L| > 阈值 + e 和
|L| > 阈值 − e 的区间长度，夹住超限延迟总长。常值恰好等于阈值时
不计入。

该合成例第二窗标称差 −11.46 nm，最小值在 −351 到 −345 nm，
最大值在 266 到 272 nm。差的绝对值超过 100 nm 的延迟总长为
51.14 至 51.97 ms。仅在离散模态空间与运算精确的假设下估计，
不能推断时钟概率或连续体误差界。

### Shared gain and apparent clock error / 共同增益与表观钟差

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_patch_gain --offset .03707 --gain .99 1.01 --tolerance 1e-8
```

Use the preceding corrected Q2 model at one grid delay as a synthetic
two-window observation q. Fit one Ritz delay and one positive drive gain g.
Within a clock interval let y(t) be the affine interpolation, m its
allowance, e the Q2 modal tail and r the chosen tolerance. With v=1/g,
the outer test |y(t)−qv| ≤ (r+e)v+m is necessary. The inner test
|y(t)−qv| ≤ (r−e)v−m suffices. Impose both windows simultaneously by
comparing every lower affine bound on v to every upper bound. Retain
constraints independent of v. Recompute gain intervals at inner midpoints.

At 37.07 ms and r=10 nm, the unit-gain inner set is empty but its outer
set survives near 37.1158 ms. With ±1% gain freedom the inner interval is
approximately 37.11225–37.11470 ms. At 37.11347 ms with g≈0.999782,
the unrounded witness has worst discrepancies below 7.03 and 2.37 nm.
A spatial model change can mimic about 43 µs of delay. These conditional
sets exclude arithmetic and continuum error. They use no measured clock.

用前述修正 Q2 模型在一个格点延迟生成双窗合成观测 q。拟合共同的
Ritz 延迟与正驱动增益 g。每格仿射插值 y(t)，插值余量 m，Q2 模态
尾项 e，指定容差 r。令 v=1/g，则外层必要条件 |y(t)−qv| ≤ (r+e)v+m，
内层充分条件 |y(t)−qv| ≤ (r−e)v−m。两窗同时约束，逐对比较 v 的
仿射下、上界，并保留与 v 无关的限制。在内区间中点复算增益范围。

37.07 ms、r=10 nm 时，单位增益内集为空，外集仍在 37.1158 ms
附近。增益允许 ±1% 时内区间约 37.11225–37.11470 ms。取约
37.11347 ms、g≈0.999782，未舍入见证点的两窗最坏偏差分别低于
7.03、2.37 nm。空间模型变化可模拟约 43 µs 钟差。条件集合未计入
运算和连续体误差，未用实测时钟。

### Delayed holdouts / 延后曝光留出

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_patch_holdout
```

Freeze the preceding witness and shift both models' exposures equally.
Evaluate Ritz windows directly at the off-grid delay with 40-decimal
pole integrals. For Q2 use direct matrix exponentials, static correction
and the causal modal remainder. Positive differences mean scaled Ritz
above corrected Q2. Keep uncovered shifts and inconclusive residuals.

At the fit windows both absolute differences plus Q2 allowances lie
below 10 nm. Shifts of 5 and 10 ms are unresolved. At 20 ms the second
difference is +12.743 nm with 2.321 nm allowance, excluding this witness.
Other gain and delay pairs may survive. This synthetic test keeps
binary64 eigensystems and projections and assumes exact arithmetic for
the comparisons. There is no spatial or rounding enclosure.

冻结前述见证，两个模型的曝光同步后移。Ritz 用 40 位极点积分在
非格点延迟直接求值，Q2 用直接矩阵指数、静态修正和因果模态余项。
正差表示缩放后 Ritz 高于修正 Q2。保留未覆盖时移与未决残差。

原拟合两窗的绝对差加 Q2 余量均小于 10 nm。后移 5、10 ms 未决。
后移 20 ms，第二窗差 +12.743 nm，余量 2.321 nm，排除此见证。
其他增益和延迟组合仍可能相容。合成核查固定双精度特征系和投影，
比较假定精确运算，未包络空间与舍入误差。

### One calibration across several exposures / 多次曝光共用一次校准

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.base_probe_patch_gain --shifts .02
python -m benchmarks.base_probe_patch_gain --shifts .005 .01 .02
python -m benchmarks.base_probe_patch_gain --shifts -.02 .02
```

Retain the original pair and add pairs translated by whole clock ticks.
Crop the search to common coverage and stack all constraints before
eliminating inverse gain. Intersecting delay sets fitted separately could
silently change the gain between exposures. Uncovered or off-grid
reference shifts are unresolved.

For the same 10 nm comparison, adding 20 ms alone leaves an outer
delay interval near 37.11286–37.11492 ms with empty inner set.
Adding 5 and 10 ms as well leaves 37.11286–37.11390 ms unresolved.
Using the original pair and shifts of −20 and +20 ms instead gives
an empty outer set. Under the modal and interpolation assumptions,
no gain from 0.99 to 1.01 and shared covered delay fits those six
synthetic readings. Other sensor models and numerical errors remain open.

保留原双窗，增加按整数钟格平移的曝光对。将搜索裁至共同覆盖段，
堆叠所有约束后再消去逆增益。各曝光单独拟合再交延迟集合可能暗中
更换增益。参照时移越界或偏离格点均为未决。

同一 10 nm 比较，只增加 20 ms，外集约 37.11286–37.11492 ms，
内集为空。再加入 5 和 10 ms，仍有 37.11286–37.11390 ms 未决。
改用原双窗与 −20、+20 ms 平移，外集为空。在模态与插值假设下，
0.99 至 1.01 范围内无共同增益与共同覆盖延迟能同时拟合这六个
合成读数。其他传感器模型和数值误差仍未决。

### Best shared mismatch and lag sensitivity / 最小共用偏差与滞后敏感性

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_patch_gain --shifts -.02 .02 --iterations 24
```

Bisect the largest absolute discrepancy over all readings for outer and
inner feasibility separately. The first delay at minimum gain with all
allowances supplies a feasible upper start. Use the lower endpoint of
the necessary bracket and upper endpoint of the sufficient bracket.
The 10 nm test itself remains fixed.

V denotes initial absolute modal forcing plus total variation. From rest,
the velocity magnitude is at most V/√λ and displacement at most 2V/λ by
superposition of steps. For a window of width w the unfiltered mean has
derivative bounded by min(V/√λ, 4V/(wλ)). Extend by zero before start.
A first-order lag averages the same mean at delays τX with X unit-rate
exponential. Since E[X]=1 the bound also applies per second of lag change.
Sum with absolute projection weights and apply maximum gain. Only the
Ritz lag changes, keeping the synthetic Q2 target and clock domain fixed.

For the six readings at shifts 0 and ±20 ms, the best maximum discrepancy
lies between 128.51 and 142.48 nm under these assumptions. The lag
sensitivity estimate is at most 0.04859 m/s. A 10 nm fit requires at least
2.43 µs change from 5 ms even after reselecting gain and delay. Larger
changes need a new test. Arithmetic and continuum errors remain open.

对所有读数的最大绝对偏差，分别二分内外集合的非空门槛。首个延迟、
最小增益加全部余量给出可行初始上端。取必要区间下端和充分区间上端，
原 10 nm 检验保持不变。

V 表示模态载荷初始绝对值加总变差。静止出发，阶跃叠加得速度不超过
V/√λ、位移不超过 2V/λ。窗宽 w 时未滤波均值的导数绝对值不超过
min(V/√λ, 4V/(wλ))，起始前补零。一阶滞后等于对延迟 τX 的均值取期望，
X 服从单位速率指数分布。因 E[X]=1，同一界适用于每秒滞后变化。
按投影绝对值加权求和，再乘最大增益。仅改变 Ritz 滞后，固定合成
Q2 参照与延迟范围。

上述假设下，原双窗和 ±20 ms 共六个读数，最小最大偏差在 128.51
至 142.48 nm 之间，滞后敏感性估计低于 0.04859 m/s。即使重选增益
与延迟，要满足 10 nm 也至少需偏离 5 ms 达 2.43 µs。更大变化需另查，
运算与连续体误差仍未决。

### Continuous lag band / 连续滞后区间

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_patch_lag
```

Keep the same six synthetic readings and allow one unknown Ritz lag.
For each unfiltered exposure let B bound its second delay derivative,
as used for the clock allowance. At lag τ, average the exposure at
delays shifted back by τX for unit-rate exponential X. The corresponding
lag curvature is bounded by E[X²] B = 2 B, so interpolation across a
lag interval h costs B h²/4. The zero extension from rest preserves
the window derivative bounds.

Evaluate five lag knots from 4.9 to 5.1 ms. Within each knot interval
take 16 slices of the linear interpolant. At each clock interval use
the slice midpoint prediction and add half the slice variation (maximum
at either clock endpoint), clock and lag interpolation, and Q2 tail.
Eliminate inverse gain jointly as above. The 50 µs lag interpolation
allowances are below 3.09 and 2.26 nm. All 64 outer slices are empty at
10 nm, conditional on these discrete models and arithmetic. Retained
slices would indicate unresolved cases, since the envelopes can admit
different effective lags per reading.

固定同一组六个合成读数，允许未知共同 Ritz 滞后。记未滤波曝光
对延迟的二阶导数界为 B，沿用时钟插值中的估计。一阶滞后 τ 对应
向前回溯 τX 后取均值，X 为单位速率指数分布。滞后曲率不超过
E[X²] B = 2 B，因此滞后间距 h 的插值余量为 B h²/4。静止初态
向前补零仍满足窗口导数界。

在 4.9 至 5.1 ms 取五个滞后节点，每个节点区间将线性插值分为 16
段。每个时钟格用滞后小段的中点预测，计入小段变化量的一半（取时钟
两端较大值）、时钟及滞后插值余量和 Q2 尾项，再联合消去逆增益。
50 µs 滞后插值余量分别低于 3.09、2.26 nm。在指定离散模型和运算
假设下，10 nm 时全部 64 段外集为空。若有保留段则仍属未决，包络
可能容许各读数独立变化滞后。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.base_probe_patch_lag --band .004 .006 --parts 10 --slices 32
python -m benchmarks.base_probe_patch_lag --band .00488125 .00495 --parts 2 --slices 16
```

On a wider band, 11 of 320 slices remain unresolved, covering
4.88125–4.95 ms. Resampling exactly this interval at finer knot spacing
leaves no surviving slice. The two runs together exclude the 4–6 ms
band for this synthetic test under the same assumptions. No conclusion
follows for clock drift, gain drift or a different lag kernel.

扩大范围后，320 段中仍有 11 段未决，覆盖 4.88125–4.95 ms。
在这一区间加密滞后节点后不再有保留段。两次运行合并，在上述
假设下排除该合成检验的 4–6 ms 滞后范围。未覆盖时钟漂移、增益
漂移或不同滞后核。

### Window-specific changes / 逐窗变化

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.base_probe_patch_lag --gain-drift .0001 --clock-drift 5e-7
python -m benchmarks.base_probe_patch_lag --gain-drift .0001 --clock-drift 5e-7 --band .0049 .00495 --parts 2 --slices 64
```

Allow independent gain multipliers and whole-window translations on top
of one shared Ritz gain, delay and lag. Divide each signed Q2 target
interval (including tail and tolerance) by the positive multiplier
interval, retaining both signs. Use the unfiltered mean velocity bound
times allowed translation for an extra Ritz margin, since a positive
lag preserves this bound. Require the nominal and translated windows
to remain covered. The outer test can admit translations near the record
edge that would be unavailable.

For ±100 ppm and ±0.5 µs on the six readings, six outer slices survive
from 4.909375 to 4.928125 ms. Refining 4.9–4.95 ms excludes these slices
under the same assumptions. This comparison covers only 4.9–5.1 ms lag
and fixed exposure widths. The wider 4–6 ms result above used no drift.

在共同的 Ritz 增益、延迟和滞后上叠加各窗独立的增益倍率与整窗时移。
将有符号 Q2 目标区间（含尾项及容差）除以正倍率区间，保留正负号。
正滞后核保留未滤波窗均速度界，乘允许时移作为额外 Ritz 余量。要求
标称窗与平移窗均有覆盖，记录边缘的外集可能容许实际不可用的时移。

六个读数取 ±100 ppm 与 ±0.5 µs 时，4.909375 至 4.928125 ms 保留六段
外集。加密 4.9–4.95 ms，在上述假设下排除这六段。仅覆盖 4.9–5.1 ms
滞后与固定曝光宽度；前述 4–6 ms 结果未计漂移。

### Sparse patch residual without exact modes / 不依赖精确模态的稀疏测区残差

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_sparse_defect --n 2 3 4 --count 128
```

Take the assembled positive definite M, K, damping C=αM+βK and exact
integration from rest. For retained columns B, diagonal Λ and modal
forcing g define R=KB−MBΛ. Include each computed static ramp x t−y
after its knot, with homogeneous correction h starting at (y,−x).
The physical force defect apart from −R(q+βq′) is piecewise affine:
F−MBg minus the sum of Kx t + Cx−Ky over started ramps, using time t
since each knot. Integrate endpoint inverse-mass norms by trapezoids
on each open interval, add the preceding Ritz modal estimate and use
patch compliance. This includes static ramp coefficient errors.

The omitted h terms need their own estimate. Each has energy norm at
most E=√(xᵀMx+yᵀKy). Write c=Bᵀr and w=r−MBc for patch r. Even for
imperfect B, z=BᵀMh follows diagonal oscillators driven by
−Rᵀ(h+βh′). For column j the drive magnitude is bounded by
E(‖Rⱼ‖_{K⁻¹}+β‖Rⱼ‖_{M⁻¹}). Add its impulse to the initial oscillator
energy norm, divide by √λⱼ and sum with |cⱼ|. For w set u=K⁻¹w.
The integral of wᵀh is the endpoint change of −uᵀ(Mh′+Ch), bounded
by 2E√(uᵀMu+(Cu)ᵀK⁻¹Cu). Divide by window width or use the smaller
instantaneous compliance estimate. Shifted partial windows under a
positive lag obey the same allowance.

At n=4 with 128 modes, the two estimates are 5.817 and 1.939 nm,
dominated by the homogeneous remainder. This uniform comparison needs
no exact spectral cut. It assumes exact evaluation of the estimator,
readout and temporal integration. Assembly, roundoff and continuum
errors remain outside it.

取装配后正定矩阵 M、K，阻尼 C=αM+βK，静止初态精确推进。保留列
B、对角阵 Λ、模态载荷 g，令 R=KB−MBΛ。每个节点后加入计算得到的
静态斜坡 x t−y 以及初值 (y,−x) 的齐次修正 h。除 −R(q+βq′) 外，
物理力缺陷为 F−MBg 减已启动各斜坡的 Kx t + Cx−Ky 之和，t 从各自
节点计起。每段内按单侧端点逆质量范数作梯形积分上界，加前述 Ritz
模态估计并乘测区柔度因子。静态斜坡系数误差已计入。

另估各个省略的 h。能量范数不超过 E=√(xᵀMx+yᵀKy)。对测区 r 取
c=Bᵀr、w=r−MBc。即使 B 不精确，z=BᵀMh 仍满足受 −Rᵀ(h+βh′)
驱动的对角振子方程。第 j 分量载荷上界为
E(‖Rⱼ‖_{K⁻¹}+β‖Rⱼ‖_{M⁻¹})。以冲量加初始振子能量范数，除以 √λⱼ，
按 |cⱼ| 加权求和。令 u=K⁻¹w，wᵀh 的积分等于 −uᵀ(Mh′+Ch) 端点差，
上界 2E√(uᵀMu+(Cu)ᵀK⁻¹Cu)。除以窗宽，与瞬时柔度估计取小。
正滞后引起的平移及部分覆盖窗仍满足这一余量。

n=4、128 模态，两窗估计为 5.817、1.939 nm，齐次余项占主导。统一
估计不依赖精确频谱截断，假定估计量、读出与时间积分精确，未计装配、
舍入与连续体误差。

### Combining modal defects with independent endpoints / 模态缺陷与独立曝光端点

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.base_probe_patch_lag --gain-drift .0001 --endpoint 5e-7 --defect --parts 4 --slices 64
```

Use the sparse defect estimate for Q2 and evaluate the analytic-integral
Ritz defect on the actual projected modes used for lag propagation.
Add this uniform Ritz allowance once at unit gain. Match equal fractional
positions of nominal and perturbed rectangular exposures. Each position
moves by at most the larger endpoint error, so the unfiltered velocity
bound times that error covers the change of mean even when the width
changes. Require positive widths and covered windows.

Independent ±0.5 µs endpoint errors contribute 24.58 nm at unit gain.
With ±100 ppm relative gain drift, the six-window test leaves no surviving
lag slices from 4.9 to 5.1 ms. This estimate still assumes exact propagation
and estimator evaluation, and omits Q2 assembly and continuum errors.

Q2 使用稀疏缺陷估计，Ritz 在实际推进采用的投影模态上用解析积分
核查缺陷，单位增益下仅加一次统一余量。将标称和扰动矩形曝光按
相同相对位置配对，每点移动不超过两端误差的较大值。即使窗宽改变，
未滤波速度界乘该误差仍约束均值变化。要求窗宽为正且窗口有覆盖。

各端点独立 ±0.5 µs 在单位增益下贡献 24.58 nm 余量。相对增益漂移
±100 ppm 时，六窗检验在 4.9 至 5.1 ms 无保留段。仍假设推进和估计
运算精确，未计 Q2 装配与连续体误差。

### Fixed patch assembly / 固定测区装配

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_brick
```

Independently integrate Q2 monomials on a unit cube. Multiply each
one-dimensional integral by 30 and scatter the 81-DOF element as integers.
Apply rational factors with h=1/(10n) m. Retain clamp columns for rigid
loading. Integrate the y=7–9 cm, z=5–7 cm trace with exact clipping.
Compare stored binary64 values as fractions on the union of sparse patterns.
At n=4 the largest entry errors are 1.004e−18 kg for mass, 1.132e−11 N/m
for stiffness, 1.079e−18 kg for drive weights and 1.140e−16 for readout.
These are rounded summaries of assembly discrepancies. Their propagation
through the shared-clock response and continuum error remain unresolved.

独立积分单位立方体 Q2 单项式，各一维积分乘 30，以整数装配 81 自由度
单元，再施加 h=1/(10n) m 对应的有理系数。刚体惯性载荷保留夹持列。
对 y=7–9 cm、z=5–7 cm 的测区精确裁切积分。取稀疏非零位置并集，
将存储的双精度值按分数比较。n=4 时质量、刚度、驱动权重和读出
最大单项误差约 1.004e−18 kg、1.132e−11 N/m、1.079e−18 kg、
1.140e−16。尚未计入同钟响应中的误差传播，连续体误差仍未决。

### Propagating assembly discrepancies / 装配差异传播

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_brick_energy
python -Werror -m benchmarks.base_probe_patch_lag --gain-drift .0001 --endpoint 5e-7 --defect --assembly --parts 4 --slices 64
```

Let m=1200(h/15)³ kg. Each unit line mass eigenvalue exceeds 2/30,
so the rational free mass is at least mI by element summation. For
the piecewise linear support acceleration a starting at zero, let P
bound ∫‖a‖ by trapezoids and V be its total variation. The rigid load
dual mass norm is at most √2.4 ‖a‖ by the total mass and Cauchy–Schwarz.
Apply passive energy estimates to displacement u and its derivative.
Then ‖u′‖≤v=√(2.4/m)P, ‖u″‖≤b=√(2.4/m)V and ‖u‖≤tv.

Use maximum absolute row sums dM,dK for the symmetric differences and
Frobenius estimates dF,dr for drive and readout. The stored system's
error forcing integrated through time T is bounded in Euclidean norm by

    dF P + dM T (b + αv) + dK T (T/2 + β) v.

Multiply by √(rᵀK⁻¹r/(m−dM)) for stored readout r and stiffness K,
then add dr T v. Positive lag filtering and exposure cannot enlarge
this uniform estimate. At n=4 it adds 10.70 pm before gain drift.
None of 256 lag slices survives the six-window test. This is conditional
on positive definite stored stiffness and exact estimator arithmetic,
drive application and propagation. No outward rounding or continuum
bound is supplied.

令 m=1200(h/15)³ kg，单位线质量特征值超过 2/30，单元求和后有理
自由质量矩阵至少为 mI。支座加速度从零开始，分段线性。P 是模长
梯形积分，V 是总变差。由总质量和柯西不等式，刚体载荷的质量对偶
范数不超过加速度模长乘 √2.4。对位移及其导数用耗散能量估计，
速度、加速度和位移模长分别不超过 v=√(2.4/m)P、b=√(2.4/m)V 和 tv。

质量、刚度差取绝对行和最大值 dM、dK，驱动与测区权重差取
Frobenius 范数估计 dF、dr。上式约束截至 T 的误差驱动力模长积分。
用存储的读出 r 和刚度 K 乘 √(rᵀK⁻¹r/(m−dM))，再加 dr T v。
正滞后与曝光不放大统一估计。n=4 时增益漂移处理前增加 10.70 pm，
六窗 256 段仍无保留。假定存储刚度正定、估计量计算、驱动施加及
推进精确。未作向外舍入或连续体误差保证。

### Q2 time cross-check / Q2 时间推进复核

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in 40 55; do
  for e in 0 5e-7 -5e-7; do
    python -Werror -m benchmarks.base_probe_brick_time --digits "$d" --endpoint="$e"
  done
done
```

At n=4 with 128 modes use both fixed-patch windows at common delay
37.07 ms and again at ±20 ms from that delay. Keep binary64 eigenvalues,
projected force and readout, static vectors and time arguments. Use
high-precision confluent pole residues with damping 20+0.0001λ.
Contract the static vectors with the readout again at high precision and
integrate the filtered ramp and intercept analytically. Compare with
direct matrix propagation and the nominal 10 µs grid recurrence. Positive
endpoint e expands each end by e, negative e shortens it.

Across the six nominal means the largest corrected discrepancies are
2.45e−19 m (direct) and 7.81e−18 m (grid). With e=±0.5 µs the direct
differences stay below 1.64e−19 m. The two reference precisions agree
within 2e−43 m in these runs. These comparisons sample specific times.
They give no uniform rounding allowance or continuum error estimate.

n=4、128 模态，固定测区双窗共用 37.07 ms 延迟，再分别整体平移
±20 ms。保留双精度特征值、投影驱动及读出、静态向量与时间参数。
高精度重极点留数采用阻尼 20+0.0001λ，静态向量与读出重新高精度
点乘，再解析积分滞后滤波的斜坡和截距。对照直接矩阵推进及标称
10 µs 网格递推。e 为正则两端各向外扩 e，为负则向内收。

六个标称修正均值的最大差异分别为 2.45e−19 m（直接）、7.81e−18 m
（网格）。e=±0.5 µs 时直接差异低于 1.64e−19 m。两种参考精度
在这些计算中相差小于 2e−43 m。离散时刻对照不提供统一舍入余量或
连续体误差估计。

### Joint mesh agreement at a common delay / 同一延迟下网格联合一致性

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 128 192 193 194; do
  python -Werror -m benchmarks.base_probe_brick_joint --count "$k"
done
```

Slide both exposures together from −2 to 70 ms on Q2 n=4 and 5. In
each clock cell intersect both signed affine window constraints using
10 nm minus or plus the summed modal defect, assembly and interpolation
allowances. Retain isolated points. At 128 modes the second window
alone has an outer interval at 58.043–60.130 ms that disappears in
the joint test. The first-window allowance exceeds 10 nm, so the empty
inner set is inconclusive. Cuts at 192 and 193 split repeated modes
on n=5 and n=4 respectively and remain unresolved.

At 194 modes the joint inner interval is approximately [−2, 0.344] ms,
the outer [−2, 1.610] ms. The conclusion assumes positive definite
stored stiffness, exact arithmetic in propagation and estimates, and
unchanged windows. It compares discrete models without bounding their
distance to the continuum.

Q2 n=4 和 5 的两曝光窗共同平移 −2 至 70 ms。各时钟格按 10 nm
减去或加上模态缺陷、装配和插值余量总和，求两窗有符号仿射约束
的交集并保留孤立点。128 模态第二窗独有的 58.043–60.130 ms
外集区间在联合检验中消失。第一窗余量超过 10 nm，内集为空仍
未决。192、193 模态分别在 n=5、4 切开重根，保留未决。

194 模态联合内集约 [−2, 0.344] ms，外集约 [−2, 1.610] ms。
假定存储刚度正定、推进与估计运算精确、窗口不变。离散模型对比
未给出距连续体解的误差界。

### Continuum static compliance / 连续体静态柔度

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_compliance
```

Apply a unit vertical force spread uniformly over the same 20 mm square.
For the clamped isotropic box, the average vertical displacement per
newton is also the squared dual norm of the readout under elastic energy.
Use a conforming Q2 solution only to propose nodal values. Round them to
integer picometres and evaluate 2rᵀu−uᵀKu with rational coefficients.
This lower bound holds for any trial values vanishing at the clamp.

For an upper bound use directions v=(1,0,a) and unit-weight stress
2500 vvᵀ Pa in the prism swept from the patch backwards along v.
The lateral faces have zero traction since v is tangent. At x=0
the shifted strip stays inside the clamp for −3/20≤a≤1/4. These
piecewise constant stresses are divergence free. Weights c satisfying
Σc=0, Σac=1 reproduce the prescribed traction. For directions v,w
multiply overlap volume by 2500²[(v·w)²−|v|²|w|²/5]/960000 to form
the isotropic complementary work matrix. Minimize the quadratic form
under those two constraints in rational arithmetic. Complementary work
bounds compliance from above by the elastic energy inequality.

At n=4 with 17 strips the bounds are approximately 0.00036176 and
0.00494296 m/N. Fraction strings give the actual endpoints. The gap
is wide. This controls a static readout functional, leaving dynamic
residuals and window-specific spatial errors unresolved.

在同一 20 mm 方形测区均布 1 N 竖向力。夹持各向同性长方体的单位力
竖向平均位移也是读出关于弹性能量的对偶范数平方。取相容 Q2 解作为
试值，舍入到整数皮米，用有理系数计算 2rᵀu−uᵀKu。任意满足夹持零
位移的试值均给出下界。

上界取方向 v=(1,0,a)，从测区沿其反向扫成棱柱，内部单位权重应力
为 2500 vvᵀ Pa。v 与侧面相切，侧面牵引为零。−3/20≤a≤1/4 保证
x=0 端完全位于夹持面。分片常应力无散度，权重 c 满足 Σc=0、
Σac=1 即复现指定牵引。方向 v,w 的交叠体积乘
2500²[(v·w)²−|v|²|w|²/5]/960000 构成各向同性余功矩阵。
用有理数最小化这两个约束下的二次型，由弹性能量不等式得到柔度上界。

n=4、17 条带时约为 0.00036176 至 0.00494296 m/N，精确端点见
分数字符串。间隙仍大，仅约束静态读出泛函，动态残差和各曝光窗的
空间误差尚未解决。

### Two transverse slopes / 双方向斜率

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_fan
```

Allow v=(1,a,b) with −1/20≤a≤7/20 and −3/20≤b≤1/4. At distance s
from the free end the overlap area is the product of the positive parts
of 0.02−s|Δa| and 0.02−s|Δb|. Integrate the resulting quadratic until
either width vanishes or the clamp is reached. Propose stress weights
by a floating-point solve, then round to billionths. Repair the three
resultant constraints exactly using three corners of the slope rectangle.
Evaluate the actual complementary work of these rational trial stresses.
At 2×2, 5×5 and 9×9 directions the static upper endpoints are approximately
0.002979, 0.002140 and 0.002110 m/N. The gap to the displacement trial
remains large, with no claim of optimality or dynamic accuracy.

允许 v=(1,a,b)，−1/20≤a≤7/20、−3/20≤b≤1/4。距自由端 s 时交叠
面积为 0.02−s|Δa| 和 0.02−s|Δb| 各取正部的乘积。积分二次式到任一
宽度消失或到达夹持面。浮点求解生成权重初值，舍入到十亿分之一，
用斜率矩形的三个角精确修复三项合力约束，再对有理试应力算余功。
2×2、5×5、9×9 方向的静态上端约 0.002979、0.002140、0.002110 m/N。
与位移试值仍有较大差距，未确定最优性或动态精度。

### Continuum endpoint sensitivity / 连续体曝光端点灵敏度

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_continuum_clock --endpoint 5e-7
```

Use the exact decimal pulse in the two synthetic logs, zero extended.
By linear time invariance from rest, averaging responses is equivalent
to averaging translated drives. For acceleration a and exposure width w,
the drive derivative for independent endpoint velocities p,q in [−1,1]
is the integral over θ∈[0,1] of ((1−θ)p+θq) a′(t+wθ). Its L¹ norm is
convex in p,q, so bound the common and opposite corners.

For opposite velocities use V/2, where V is total variation of a. For
common motion use D(w)/w, D(w)=∫‖a(t+w)−a(t)‖dt. Use trapezoids between
all original and translated knots by convexity. Along the perturbed path
D increases by at most 2δV and width stays at least w−2δ for independent
endpoint uncertainties δ. Also retain the uniform bound V.

The continuum energy norm for a drive change is at most √2.4 times its
L¹ norm. Multiply the larger corner estimate by δ and √(2.4 times the
static compliance upper bound). The positive unit-gain lag cannot enlarge
it. With 9×9 strips and δ=0.5 µs, limits are about 66.46 and 39.61 nm.
Fractions include upward square roots. This covers endpoint variation in
the ideal linear continuum only. It leaves the 10 nm decision unresolved
and does not bound displacement error relative to Q2 or Ritz solutions.

取两组合成日志的精确十进制脉冲，域外补零。系统从静止开始且线性时不变，
平均响应等价于平均平移后的驱动。设加速度 a、曝光宽 w，端点速度
p,q 独立取 [−1,1]。驱动导数为 ((1−θ)p+θq) a′(t+wθ) 在 θ∈[0,1] 的
积分。其 L¹ 范数对 p,q 凸，只需约束同向、反向两类顶点。

反向用加速度总变差 V 的一半。同向用 D(w)/w，其中
D(w)=∫‖a(t+w)−a(t)‖dt。按原节点与平移节点分段，以凸性取梯形上界。
独立端点误差 δ 的扰动路径上 D 最多增加 2δV，宽度至少 w−2δ，同时
保留统一上界 V。

连续体能量范数变化不超过驱动变化 L¹ 范数乘 √2.4。取两类顶点中较大值，
乘 δ 和 √(2.4 倍静态柔度上界)，正的单位增益滞后不放大该量。9×9 条带、
δ=0.5 µs 时两窗上界约 66.46 和 39.61 nm，分数结果包含向上取整平方根。
仅约束理想线性连续体的端点扰动。10 nm 判定仍未决，未约束相对 Q2
或 Ritz 的位移误差。

### Tiled trial stresses / 分区试应力

```sh
python -m benchmarks.base_probe_tiles --tiles 2 --count 4
python -m benchmarks.base_probe_tiles --tiles 2 --count 4 --spread
python -m benchmarks.base_probe_tiles --tiles 2 --count 7
```

Partition the same patch into squares and enforce the uniform traction
on each. Include work between tiles. Integrate quadratic overlaps exactly
after splitting at edge crossings and center alignments. With 4×4 common
directions per tile, 2×2 tiles reduce the static upper endpoint from
0.00215542 to 0.00200281 m/N. Redistributing directions across the entire
clamp separately for each tile loses the nested trial space and gives
0.00304139 m/N. With 7×7 common directions the endpoint is 0.00187455 m/N.
The static gap remains wide.

固定测区划成方块，逐块满足均布牵引并计入跨块余功。按边缘相交和中心
对齐位置分段，精确积分二次交叠面积。每块共用 4×4 方向，2×2 分区
使静态上端从 0.00215542 降至 0.00200281 m/N。分别铺满整个夹面时
试空间失去嵌套，反得 0.00304139 m/N。共用 7×7 方向得 0.00187455 m/N。
静态间隙仍宽。

### Filtered continuum clock / 滤波后的连续体端点

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_filtered_clock --divisions 128
```

Combine the 2×2 tiles with 7×7 shared directions and the 5 ms lag. Commute
the zero-state lag with translation and differentiation of the continuous
pulse. Use the previous endpoint argument on the filtered pulse. For
each input f (pulse derivative or width difference), propose a continuous
piecewise linear y by trapezoidal steps. The L¹ norm of the lag output is
bounded by the norm of y plus the norm of τy′+y−f because the causal kernel
has unit L¹ norm. Bound both integrals by rational trapezoids on each affine
piece, including one-sided values at jumps. Continue with exact decay,
adding τ‖y(end)‖. At 32 and 128 subdivisions per piece the two upper
limits are about (47.14, 32.83) and (46.21, 32.40) nm respectively for
independent ±0.5 µs endpoints. The 10 nm comparison remains unresolved.
These limits exclude spatial discretization and solver errors.

2×2 分区共用 7×7 方向，计入 5 ms 滞后。零初态滤波与连续脉冲的平移、
求导可交换，对滤波后脉冲沿用端点推导。取脉冲导数或窗宽平移差为输入
f，梯形步产生连续分段线性试值 y。因果核 L¹ 范数为一，输出 L¹ 范数
不超过 y 和 τy′+y−f 的 L¹ 范数之和。分段用有理梯形上界，跳点分左右，
末尾接精确衰减并加 τ‖y(end)‖。独立端点 ±0.5 µs，每段 32、128 等分
分别得两窗上界约 (47.14, 32.83)、(46.21, 32.40) nm。10 nm 仍未决，
未包含空间离散和求解器误差。

### Dynamic continuum residual / 连续体动力残差

```sh
export OPENBLAS_NUM_THREADS=1
for p in 2 3; do for s in 1 4; do
  python -Werror -m benchmarks.base_probe_continuum_residual --p "$p" --steps "$s"
done; done
```

Integrate the midpoint velocities of a Legendre trial with linear velocity
between knots. The C¹ displacement u starts from rest. Use the body force
b=−ρ(a+u″+αu′). For each transverse component i redistribute its mean in
direction i onto 1−P₂. Integrate the zero-mean remainder from the lower
face with a minus sign into Sᵢᵢ. Integrate the redistributed part from x
to the tip into symmetric shear Sₓᵢ. Finally integrate bₓ plus transverse
shear divergence from x to the tip into Sₓₓ. Thus −div S=b, with zero
traction on every free face. Compute D² as the complementary work of
S−Cε(u+βu′) by Legendre orthogonality and three Gauss nodes per time step.

Testing the error equation by error velocity gives energy growth at most
D²/(4β) by completing the square against stiffness damping. Thus for patch
compliance upper limit H use √(H∫D²dt/(2β)), integrating up to each exposure
end. Positive normalized lag and averaging preserve this maximum. Propagate
the trial lag and its integral with a local matrix exponential. At p=3 and
four steps/ms the two trial exposures are about −1.485 and −72.200 µm,
with error estimates 135 and 665 µm. This very loose estimate cannot
resolve 10 nm. The identity assumes exact arithmetic. The numerical
evaluation lacks floating-point enclosures.

勒让德试场从静止出发，用隐式中点法求节点速度，节点间线性插值再积分得
C¹ 位移 u。取体力 b=−ρ(a+u″+αu′)。各横向分量 i 沿 i 方向取均值乘
1−P₂，余项均值为零，从下表面负向积分得 Sᵢᵢ。重分配项从 x 积到末端得
对称剪应力 Sₓᵢ。将 bₓ 加上剪应力横向散度从 x 积到末端得 Sₓₓ。因此
−div S=b，各自由面牵引为零。以勒让德正交性及每步三点高斯求积计算
S−Cε(u+βu′) 的余功 D²。误差速度试乘误差方程，对刚度阻尼配方，能量
增长率至多 D²/(4β)。用测区柔度上界 H，积分至各窗末得 √(H∫D²dt/(2β))。
正归一化滞后与曝光平均不放大此最大值。局部矩阵指数推进试值滞后与积分。
p=3、每毫秒四步，两窗约 −1.485、−72.200 µm，误差估计约 135、665 µm。
估计过宽，10 nm 未决。推导假定精确算术，数值计算未包络浮点误差。

### Rational residual replay / 有理残差复算

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_exact_residual --p 3 --steps 4
```

Use the floating midpoint solve only to propose knot velocities. Round
the coefficients to multiples of 10⁻¹⁴ m/s and integrate linear velocity
exactly from rest. Reconstruct the stress above in rational Legendre
coefficients in space and local time. Integrate its squared discrepancy
by orthogonality in all four coordinates. Use the exact synthetic decimal
drive, the rational tiled compliance and an upward square root.

For the quadratic trial trace f the lag equation has a particular solution
f−τf′+τ²f″. Enclose the remaining exponential by alternating Taylor sums
through degrees 17 and 18, round the lag outward and integrate via the
lag equation. The fractional trial intervals are widened by the energy
allowance for the stated linear model. At degree 3 and four steps/ms the
allowances remain about 135.20 and 665.06 µm. Neither exposure sign nor
a 10 nm decision follows. This is conditional on the assumed geometry,
damping, pulse and exact nominal windows. It does not validate another
solver's arithmetic, certify a device or cover clock uncertainty.

浮点中点求解只提供节点速度建议。系数取 10⁻¹⁴ m/s 的整数倍，从静止
精确积分分段线性速度。用空间和局部时间有理勒让德系数重建上述应力，
四维正交积分残差平方，采用精确合成十进制驱动、有理分区柔度及向上
取整平方根。二次试值 f 对应滞后特解 f−τf′+τ²f″。用 17、18 阶交错
泰勒和包住剩余指数，滞后向外取整，再按滞后方程积分。对所设线性模型，
试值分数区间两侧加能量允许量。三阶、每毫秒四步仍约为 135.20 和
665.06 µm，无法确定符号或作 10 nm 判断。仅适用于指定几何、阻尼、
脉冲和准确名义窗，未验证其他求解器的算术，未认证设备或覆盖时钟误差。

### Equilibrated stress correction / 平衡应力修正

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_exact_residual --p 3 --steps 4 --airy 2
```

In each coordinate plane i,j add symmetric stresses with components
(ii,jj,ij)=(φ,jj, φ,ii, −φ,ij), where commas denote partial derivatives.
These fields are divergence free. Multiply each tensor Legendre potential
by a double zero at every free face normal to i or j. This enforces zero
traction there. Faces normal to the remaining axis see no components.
Allow reactions on the clamp. Project out this stress space separately
for every local time coefficient using a rational LDLᵀ factorization in
the complementary inner product. Order two uses 24 potentials (degrees
zero and one in each coordinate before the face factors). The nominal
trial exposures stay fixed while their allowances decrease to about
113.22 and 581.18 µm. Even the signs remain unresolved.

各坐标平面 i,j 加对称应力，两个正应力分别为势函数对 j 和 i 的二阶导，
剪应力为混合二阶导的负值，散度恒为零。各张量勒让德势函数在 i、j
法向的自由面上乘二重零因子，保证牵引为零。剩余轴法向的面上无牵引
分量，夹面允许反力。在余功内积下用有理 LDLᵀ 分解，逐个局部时间系数
消去此应力子空间。二阶用 24 个势函数，乘面因子前各方向次数为零和一。
名义试曝光值不变，允许量减至约 113.22、581.18 µm，仍未确定符号。

### Filtered work envelope / 滤波后的余功误差包络

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_exact_residual --p 3 --steps 4 --airy 2
```

On each time step the cumulative work through its right edge bounds
the work up to any earlier instant. Feed the resulting piecewise constant
displacement error envelope through the same positive 5 ms lag and
average over each nominal exposure. Preserve the lag before the first
exposure and between windows. This is valid for the absolute filtered
error even when the signed trial changes direction. The unfiltered
averages give 58.90 and 379.22 µm. Including the lag gives about 25.21
and 274.18 µm. Both fractional filtered intervals still contain zero.

每步右端的累计余功覆盖此前任一时刻。将所得分段常值位移误差包络
送入同一正核 5 ms 滞后，逐名义曝光取平均。保留首窗前及两窗间的
滞后状态。即使试值改变方向，仍可约束滤波误差的绝对值。未滤波的
平均允许量约为 58.90、379.22 µm，计入滞后后约为 25.21、274.18 µm。
两个滤波分数区间仍包含零。

### Averaging the residual / 残差先平均

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_exact_residual --average --airy 2 --p 3 --steps 4
```

A causal rectangular average of the displacement error satisfies the
same linear equation with the averaged residual. Both exact and trial
states start at rest. For each width, carry the exact polynomial average
of the body and elastic terms from time zero. The derivative of this
average is the current term minus its delayed copy divided by the width.
The two widths span integer step counts. Integrating the difference
raises local degree from two to three. Project out equilibrated corrections
on all four time coefficients. Apply the positive lag to the resulting
energy envelope and take its value at exposure end. The rectangle has
already been applied once. Intersect with the earlier bounds to retain
the tighter allowance. Here the two new allowances are about 11.96 and
245.45 µm. Signs and 10 nm remain unresolved.

位移误差的因果矩形平均满足同一线性方程，右端换成平均残差。精确解
和试值都从静止出发。两个窗宽均为时间步长整数倍，分别从零时刻起
保存体力及弹性项的精确多项式平均。平均量导数是当前项与延迟项之差
除窗宽。积分使局部次数从二升至三，四个时间系数分别投影消去平衡
应力修正项。所得能量包络通过正核滞后后取曝光结束值，矩形平均只算
一次。与此前区间相交，保留更紧允许量。两窗新允许量约 11.96、
245.45 µm，符号和 10 nm 仍未决。

### Discrete observation adjoint / 离散观测伴随

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in 4 8; do
  python -Werror -m benchmarks.base_probe_dual --p 3 --enriched 4 --steps "$s"
done
```

Use the same midpoint rule for motion, the 5 ms lag and exposures. Solve
the two nested spaces separately on this clock. With midpoint velocity
w, the step equation is (M+hD/2+h²K/4)w = Mv+h(f−Ku)/2.
Propagate both window weights backward through these solves, the lag and
the state updates. Pair each transposed solve with the lifted coarse
equation defect. Group by omitted axial degrees, section degrees or both.
These signed terms sum to the fine minus coarse exposure up to roundoff.
They depend on the basis and do not represent separate physical loads.

运动、5 ms 滞后与曝光共用中点法。在同一时钟上分别求两个嵌套空间。
以中点速度 w 为未知量，步方程见上。对两个窗口分别将权重反向通过
状态更新、滞后及转置方程，逐步与粗解嵌入高阶空间后的方程缺陷配对。
按新增轴向、截面或二者同时新增的基函数分组。各有符号项相加应在
舍入误差内等于高阶减低阶的曝光读数。此分解依赖基底，不能当作独立载荷。

At eight steps per ms, second-window contributions of −5.147, +15.625
and −4.154 nm combine to +6.324 nm (+6.306 nm at four steps). The first
window changes by −0.364 nm. All degrees are retained within each space.
This finite comparison cannot settle continuum signs or 10 nm accuracy.
The earlier unresolved split eigenvalue clusters remain unresolved.

每毫秒八步时，第二窗三项 −5.147、+15.625、−4.154 nm 相抵后为
+6.324 nm（四步时 +6.306 nm）。第一窗变化 −0.364 nm。各空间内
保留全部自由度。此有限比较无法判定连续体符号或 10 nm 精度。先前
截断重根的情形仍未决。

### Isolating the lag step / 分离滞后离散效应

```sh
for s in 2 8; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_dual --p 1 --enriched 2 --steps "$s"
done
```

Hold the motion samples fixed. Join displacements linearly and propagate
the first-order lag and its integral by a matrix exponential. Subtract
the midpoint exposures to obtain the two lag shifts. For p=2 they change
from (+4.118, −4.693) nm to (+0.258, −0.294) nm. The adjoint terms
still refer to midpoint exposures. The affine correction compares the
two spatial orders with the alternate filter. Motion interpolation and
time integration errors remain.

保持运动采样不变，线性连接位移，用矩阵指数传播一阶滞后及其积分。
减去中点法曝光即得滞后离散变化。p=2 时两窗从 (+4.118, −4.693) nm
变为 (+0.258, −0.294) nm。伴随分解仍对应中点法曝光，仿射修正项
比较替换滤波方法后的两个空间阶次。运动插值与时间积分误差仍在。

### Filter and space interaction / 滤波与空间交互

Repeat the discrete observation adjoint commands above. The original
`contributions_m` use midpoint filtering. For `affine_contributions_m`,
transpose the end and mean lag map for each step, sending separate weights
to the left displacement and to the increment h w. Subtract midpoint terms
group by group to obtain `lag_interaction_m`. At 3→4 and eight steps/ms,
the second exposure shifts by −0.282 nm at degree four, yet the spatial
correction changes by only +0.865 pm (+3.510 pm at four steps/ms).
Cancellation across orders can obscure an absolute readout error.
This synthetic comparison leaves mechanical time error, continuum signs
and the 10 nm question open.

复算上文离散观测伴随命令。保留中点滤波原分解，另将仿射位移下的
步末、步均滞后映射转置，左端位移与增量 h w 分别接收权重。逐组减去
中点项得到交互量。3→4 阶，每毫秒八步，第二窗四阶读数变化 −0.282 nm，
但空间修正仅变化 +0.865 pm（每毫秒四步时 +3.510 pm）。阶次间相消可
掩盖绝对读数误差。合成比较未解决机械时间误差、连续体符号或 10 nm 问题。

### Endpoint motion versus interpolation / 端点运动和插值

```sh
for s in 4 8; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_motion_split --p 3 --enriched 4 --steps "$s"
done
```

Start with the fully integrated modal response. Sample modal displacement
using a separate oscillator exponential and linearly interpolate these
endpoints through the lag. Next replace the endpoints by midpoint motion.
Finally replace the filter by midpoint integration. Each change is signed,
later minus earlier. Motion includes roundoff from comparing quadrature
modes with analytic matrix assembly. At eight steps/ms the degree-four
second-window changes are −0.084, +1.213 and +0.282 nm. Together they
alter the 3→4 spatial increment by just −0.006 nm relative to its
+6.330 nm modal value. This decomposition depends on the substitution
order. All modes are included. Continuum accuracy remains unresolved.

以完整积分模态响应为起点。用独立振子指数取得位移端点并线性插值送入
滞后，再将端点换成中点法运动，最后将滤波换成中点法。各步取后减前，
运动项含数值求积模态与解析装配相比较的舍入误差。每毫秒八步，四阶
第二窗依次变化 −0.084、+1.213、+0.282 nm，而 3→4 阶空间增量相比
模态值 +6.330 nm 合计只变 −0.006 nm。分解依赖替换顺序。保留全部
模态，连续体精度未决。

### Rotating a split cluster / 截重根的方向敏感性

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_cut --p 4 --count 8
```

Keep the cut unresolved. For sensitivity only, replace squared frequencies
and damping within the flagged cluster by their respective means. In this
common oscillator model a partial basis contributes aᵀPb, with patch
weights a, integrated modal response b and a rank-r orthogonal projector P.
In the eigenbasis of sym(abᵀ) its diagonal weights lie in [0,1] and sum to r.
Selecting the r lowest or highest eigenvectors therefore attains each
extreme. Use the response difference for the window contrast so both
windows share one projector. Different observables may attain extrema at
different orientations. The second-window deviation from the original
full model spans −3.611 to +280.867 nm. This synthetic range excludes
physical mode splitting and continuum error.

保留截重根未决状态。只为考察敏感性，将该簇的频率平方和阻尼分别
取均值。此时部分基底的贡献为 aᵀPb，其中 a 为测区权重，b 为模态
曝光响应，P 为秩 r 的正交投影。在对称化外积的特征基下，P 的对角元
位于 [0,1] 且和为 r，选取最低或最高 r 个特征向量即可达到两端。
窗差先减响应再取极值，确保两窗共用一个投影。各观测量的极值方向
可能不同。第二窗相对原全模态偏差为 −3.611 至 +280.867 nm。
合成范围未含物理分裂和连续体误差。

For a doublet, repeat with counts 1 and 8. Each row of
`joint_windows.coefficients_m` multiplies (1, cos 2θ, sin 2θ), where θ
is relative to the computed basis. Minimize the maximum absolute error
by testing minima and pairwise intersections of the four signed curves.
Each window separately admits zero in both examples. With a common
direction the best worst errors are 518.756 and 2.075 nm, respectively.
The fitted direction uses both windows and has no independent validation.
Floating point intersections near tangency can be sensitive.

对二重根分别取 1、8 阶复算。联合系数每行乘以 (1, cos 2θ, sin 2θ)，
θ 相对于计算基底。枚举两窗正负四条曲线的极小点与两两交点，最小化
最大绝对误差。两例各窗单独都能取零，但共用方向后，最优最坏误差分别
为 518.756、2.075 nm。方向用两窗拟合，尚无独立验证，近切交点易受
浮点影响。

### Delayed doublet holdout / 二重根延时留出

```sh
for t in .03707 .07; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_cut --p 4 --count 8 --delay "$t" --limit 1e-8
done
```

Constrain both nominal window deviations by the supplied limit. Evaluate
each later deviation at feasible boundary angles and stationary points,
keeping both arcs when present. Output marginal extrema, a floating
comparison guard and null ranges if no feasible candidate is found.
At 37.07 ms delay, the second deviation spans −0.084 to +0.049 nm.
At 70 ms it spans +0.075 to +0.107 nm. These disjoint exposures share
the same synthetic drive and model. Neither the conditional ranges nor
the 10 nm training choice justify accepting split modes.

用给定限值约束两个名义窗口的偏差。在可行边界和驻点计算各延时偏差，
保留可能同时存在的弧段。输出各量极值和浮点比较余量，无可行候选时
范围为空。延时 37.07 ms 时第二窗为 −0.084 至 +0.049 nm，70 ms 时为
+0.075 至 +0.107 nm。留出窗口与训练窗口分离，仍共用合成激励与模型。
条件范围和 10 nm 训练限值均不足以认可截重根。

### Directional stiffness splits a doublet / 方向刚度引起的双根分裂

```sh
for E in 4.8 480; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_anisotropy --p 4 --modulus-Pa "$E"
done
```

Add strain energy density E(nᵀεn)²/2 with n rotating from y toward z.
Reassemble and solve all modes, retaining proportional damping on the
updated stiffness. Use the original count check. At 4.8 Pa the eighth
and ninth frequencies are separated by about 4.57 µHz along either
axis. From 0° to 90° the full second window changes by only 0.00086 nm,
yet eight modes minus full changes from +280.823 to −3.567 nm. At
480 Pa these errors are +280.821 and −3.567 nm. Passing a numerical
gap test alone gives no robustness to material uncertainty. This is a
synthetic constitutive perturbation with fixed geometry and patch.
The isotropic cut remains unresolved.

从 y 轴向 z 轴转动 n，增加应变能密度 E(nᵀεn)²/2，重新装配并求全部
模态。比例阻尼采用更新后的刚度，保留原模态数检查。4.8 Pa 时沿两轴
第八、九阶频差均约 4.57 µHz。从 0° 转到 90°，第二窗全模态仅变化
0.00086 nm，八阶减全模态却从 +280.823 变为 −3.567 nm。480 Pa 时
两误差为 +280.821 和 −3.567 nm。通过数值频差检查无法保证对材料
不确定性的稳健性。此处仅合成本构扰动，几何和测区不变，各向同性
截重根仍未决。

### One-sided doublet limit / 二重根单侧极限

```sh
for a in 0 45 90; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_split_limit --p 4 --angle-deg "$a"
done
```

Project the unit stiffness increment onto the mass-normalized isotropic
pair from quadrature assembly. Its two eigenvalues give the squared
frequency derivatives with respect to E. Rotate both force and readout
into this basis, keeping the lower branch for E approaching zero from
above. The second-window truncation limits are +280.823, +135.109 and
−3.568 nm. Compare with independent analytic assembly at positive E.
Near zero, roundoff in the small gap can dominate the orientation.
The directional limits disagree, leaving the isotropic cut unresolved.

把单位刚度增量投影到数值求积装配的质量归一化各向同性模态对。
投影矩阵两特征值给出角频率平方对 E 的导数。载荷和观测同步旋转，
E 从正侧趋零时保留较低分支。第二窗截断误差极限依次为 +280.823、
+135.109、−3.568 nm。以正 E 独立解析装配对照。近零时微小频差
的舍入误差可能主导方向。单侧极限随方向变化，各向同性截断仍未决。

### Coupled stress potentials / 耦合应力势

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_exact_residual --p 2 --steps 1 --average --airy 2
python -Werror -m benchmarks.base_probe_exact_residual --p 2 --steps 1 --average --airy 2 --coupled
```

Add the double curl of each symmetric off-diagonal polynomial potential
to the Airy space. Curling both indices makes the stress divergence free.
On faces normal to either potential index, only tangential derivatives
enter the traction. Use a single vanishing factor there and a double
factor on the remaining free faces to kill normal derivatives too.
Exact zero pivots identify redundant stresses. With the same degree-two
motion, averaged allowances decrease from 22.595 and 401.343 µm to
22.574 and 397.674 µm. Both signs and 10 nm remain unresolved.

在 Airy 空间中加入对称非对角多项式势的双旋度。两指标各取一次旋度，
应力散度为零。法向对应任一势指标的自由面上，牵引只含切向导数，
势取单零因子即可。其余自由面取双零因子，同时消去法向导数。
用精确零主元识别冗余应力。保持二阶运动不变，平均允许量从 22.595、
401.343 µm 降为 22.574、397.674 µm。两窗符号与 10 nm 仍未决。

### Reflection blocks / 反射分块

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for q in 2 3 4; do
  python -Werror -m benchmarks.base_probe_exact_residual --p 2 --steps 1 --average --airy "$q" --coupled
done
```

Partition the rational projection by reflections in y and z. Under each
reflection the sign exponent is the Legendre degree plus the number of
stress indices along that axis. Opposite parities have zero work by
isotropy and symmetry of the box. Retain every block, including those
excited only by an asymmetric trial. Accumulate loads from nonzero stress
coefficients before the triangular solves.

按 y、z 反射对有理数投影分块。每次反射的符号指数是该轴勒让德次数
加上沿此轴的应力指标数。各向同性与长方体对称性使异奇偶块之间余功
为零。保留全部分块，包括只有非对称试值才会激发的块。在三角求解前
从非零应力系数累加右端项。

At orders 3 and 4 the two allowances are (20.623, 373.750) and
(19.398, 355.412) µm. The trial stays fixed. Neither sign is resolved.

应力阶次 3、4 的两窗允许量分别为 (20.623, 373.750)、
(19.398, 355.412) µm。运动试值保持固定，两窗符号均未决。

### Sharing residual work between damping terms / 两类阻尼分担余功

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_exact_residual --p 2 --steps 1 --average --airy 2 --coupled --mass-order 2
```

For residual stress S, choose a symmetric T with zero traction on free
faces. Integration by parts replaces S by S−T and body load −div T.
Complete squares against both damping terms αM and βK. In the existing
complementary work units, add β|div T|²/(ρα) to the compliance density
of S−T. With α=20/s, β=0.0001 s and ρ=1200 kg/m³, the scaled Gram weight
5(2μ)β/(ρα) is 1/50 m². Optimize the two terms jointly over polynomial
stresses. The averaged allowances fall to 19.854 and 377.492 µm from
22.574 and 397.674 µm at the same Airy order. Both still span zero.

残差应力 S 中取自由面零牵引的对称应力 T。分部积分后改用 S−T 与
体力 −div T。分别对质量和刚度阻尼配方，在 S−T 的余能密度上增加
β|div T|²/(ρα)。上述参数下，缩放后的 Gram 权重为 1/50 m²。对多项式
应力联合优化两项，同阶 Airy 修正下两窗平均允许量从 22.574、397.674
降至 19.854、377.492 µm。区间仍跨零。

### Transverse doublet holdout / 二重根横向留出

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_cut --p 4 --count 8 --transverse --limit 1e-8
```

Fit the retained direction to the two z windows, then freeze it and
predict y on the same tip patch with the same synthetic drive and modal
basis. The worst z error is 2.075 nm. The frozen y errors are +24.859 and
+39.009 nm, exceeding 10 nm in both windows. Across directions satisfying
both z limits the second y error ranges from −76.749 to +63.498 nm.
The third reported observable is the second window minus the first.
A separate refit to z then y (two windows each, excluding differences)
achieves 5.486 nm worst error and consumes the holdout. All deviations
use the full finite Ritz model as reference. The isotropic cut remains
unresolved and continuum error is outside this comparison.

只用 z 向两窗拟合保留方向，固定后以同一合成激励和模态基底预测同一
端面区域的 y 向响应。最大 z 向误差为 2.075 nm，留出 y 向两窗误差为
+24.859、+39.009 nm，均超过 10 nm。遍历满足 z 向两窗限值的方向，
第二窗 y 向误差范围为 −76.749 至 +63.498 nm。第三项为第二窗减第一窗。
另将 z、y 各两窗共同重拟合（不含窗差），最大误差降为 5.486 nm，
此时已用掉留出数据。各偏差均相对完整有限 Ritz 模型，各向同性截重根
仍未决，未包含连续体误差。

### Independent base pulse / 独立基座脉冲

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for p in 3 4; do
  python -Werror -m benchmarks.base_probe_cross_drive --p "$p" --angle-deg 90 --modulus-Pa 480 --limit-m 1e-8
done
```

Fix the 480 Pa directional addition along z before either synthetic drive.
Keep the same tip patch, 5 ms lag and 2–9 and 9–30 ms windows. Each
error matrix is reduced minus full finite Ritz displacement in metres.
Rows are y and z. The first column uses the original x,z pulse. The
independent second column uses only y, rising linearly from zero to
1 m/s² at 4 ms and falling to zero at 13 ms, then staying zero.
No direction is fitted. Analytic spatial integrals and floating point
eigenpairs feed 35-digit ramp residues. Modal terms are summed in double
precision over omitted modes. Cuts through unresolved clusters are excluded.

For p=4 with eight modes, every first-column entry is within 6 nm,
yet the first y reading under the new pulse errs by +302.916 nm.
Including mode nine changes that error to −21.752 nm. For drive
coefficients of unit Euclidean norm, the largest singular value gives
the worst Euclidean displacement error in each window. The reported
witness uses one such pair of coefficients at the worse window.
This normalization places no common energy constraint on the pulses.
At 10 nm the first passing count is 71, but 146 fails at 10.386 nm.
All admissible counts from 147 through 600 pass. At p=3 the analogous
first and persistent passes are 25 and 131. Both references depend on
p. These results exclude continuum error and measurement uncertainty.

两组激励之前先固定沿 z 方向的 480 Pa 附加刚度，不拟合方向。沿用同一
端面测区、5 ms 滞后及 2–9、9–30 ms 两窗。每窗误差矩阵为截断减完整
有限 Ritz 位移（米），行按 y、z 排列。第一列沿用原 x、z 脉冲，独立
第二列只沿 y，0 至 4 ms 线性升至 1 m/s²，至 13 ms 线性降为零并保持。
解析空间积分与浮点特征对送入 35 位斜坡留数计算，用双精度累加遗漏
模态项，排除未分辨的截簇情况。

p=4 取八阶时第一列各项均在 6 nm 内，但第二列 y 首窗偏差 +302.916 nm，
纳入第九阶后为 −21.752 nm。两激励系数的欧氏范数取一，每窗最大奇异值
给出最坏位移欧氏范数，输出最坏窗对应的系数。此归一化未规定等能量。
10 nm 下首次通过为 71 阶，146 阶又达 10.386 nm，147 至 600 阶中所有
允许截断均通过。p=3 首次及持续通过分别为 25 和 131 阶。各自参照都依赖
阶次 p，未含连续体误差和测量不确定度。

### Truncation against a different spatial degree / 改变空间阶次后核对截断

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for p in 3 4 5; do
  python -Werror -m benchmarks.base_probe_cross_space --p "$p" --enriched "$((p+1))"
done
python -Werror -m benchmarks.base_probe_cross_space --p 5 --enriched 7 --counts 53 172
```

Use the two pulses and fixed z stiffness above. For each admissible
count add two matrices before choosing the worst window and unit
drive coefficients. The first is reduced minus full at p, the second
is full at p minus full at the enriched degree. The vectors in metres
in each trial use the same drive and window. The separate tail maximum
can occur elsewhere. Values below are worst norms in nm. The best
count uses the enriched response for selection and consumes that check.

沿用以上两个脉冲及固定 z 向刚度。对每个允许的截断数，将 p 阶截断
减完整、p 阶完整减加密完整两个矩阵先相加，再选最坏窗与单位激励
系数。同一行的向量（米）共用此激励与窗口，独立尾项最大值可在别处。
下表为最坏范数（nm）。最小偏差阶数使用了加密结果，不可再作留出。

| Degrees / 阶次 | Full change / 完整变化 | First tail pass at 10 nm / 尾项首过阶数 | Combined there / 该处合计 | Minimum (count) / 最小值（阶数） |
|---|---:|---:|---:|---:|
| 3 → 4 | 49.096 | 25 | 50.596 | 41.361 (69) |
| 4 → 5 | 18.138 | 71 | 20.173 | 12.993 (57) |
| 5 → 6 | 7.471 | 53 | 9.805 | 5.319 (172) |
| 5 → 7 | 13.059 | 53 | 10.572 | 9.632 (56) |

Freeze the 172 modes chosen against degree six. Against degree seven
their error is 10.885 nm. Even the full degree-five comparison exceeds
10 nm. The smaller value at 56 modes involves cancellation in window two
between +3.195 nm of omitted-mode error and −12.468 nm of spatial change
along y for the reported drive (both signs reverse with the drive).
These finite-space differences leave continuum accuracy unresolved.

固定对六阶选出的 172 个模态，换七阶参照后偏差为 10.885 nm。
五阶完整模型对七阶也超过 10 nm。保留 56 个模态时较小的偏差含
相消，所报激励第二窗沿 y 尾项 +3.195 nm，空间项 −12.468 nm
（激励反向则同时反号）。有限空间差异不能确定连续体准确度。

### Axial and section refinement / 梁长与截面独立加密

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for q in 6 7; do
  python -Werror -m benchmarks.base_probe_cross_axes --p 5 --enriched "$q" --count 172
done
```

Freeze 172 modes of the (10,5,5) model chosen against (12,6,6).
Keep the same material, drive histories and measuring patch. Compare
with full (2q,5,5), (10,q,q) and (2q,q,q) spaces in x,y,z order.
Each spatial change is coarse full minus refined full. The interaction
is the joint change minus both individual changes. Add the original
truncation term once. The table fixes the pure y pulse, window two
and y component in nm. Extract each matrix entry at [1,0,1] using
zero-based indices. The separate worst drives can differ across cases.
`joint_components_m` keeps the worst joint drive and window for all terms.

固定按 (12,6,6) 选出的 (10,5,5) 模型前 172 阶，不改变材料、激励和测区。
依 x,y,z 次序，分别与 (2q,5,5)、(10,q,q)、(2q,q,q) 完整模型比较。
空间变化均为粗阶完整减加密完整。交互项为联合变化减去两个单独变化，
原截断项只加一次。下表固定纯 y 脉冲、第二窗及 y 分量，单位 nm，
各矩阵取从零起算的 [1,0,1]。各方案最坏激励可不同，
`joint_components_m` 对各分量固定联合最坏激励及窗口。

| q | Axial / 梁长 | Section / 截面 | Interaction / 交互 | Joint / 联合 | Tail / 尾项 | Total / 合计 |
|---|---:|---:|---:|---:|---:|---:|
| 6 | +0.881 | +4.024 | +2.544 | +7.449 | −2.192 | +5.257 |
| 7 | +1.149 | +7.440 | +4.438 | +13.028 | −2.192 | +10.836 |

At q=7 the worst two-pulse norms including the tail are 5.248 nm
for axial refinement and 5.532 nm for section refinement, yet 10.885 nm
together. Both single changes miss the crossing. Degree seven already
served as the previous holdout. This decomposition reuses it. Low-order
matrix checks against restricted quadrature test assembly only. There is
no certified roundoff or continuum bound or experimental validation.

q=7 时，含尾项的双脉冲最坏范数，单加密梁长为 5.248 nm，
单加密截面为 5.532 nm，联合为 10.885 nm。只做单项都漏掉越限。
七阶已用作上次留出，此处分解沿用该结果。低阶矩阵与高斯求积子块
对比仅核查装配。尚无舍入或连续体误差保证，未经实测。

### A predeclared reversal / 预先登记的反向脉冲

[Protocol fixed before computing this drive · 计算前登记](https://github.com/JunLin615/os-physics/issues/94#issuecomment-8213154229)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_reversal
python -Werror -m benchmarks.base_probe_reversal --control
for drive in full reduced; do
  python -Werror -m benchmarks.base_probe_reversal --emit "$drive" | os-physics --analysis base_history - --fields count,relative_probes
done
```

On y only, linearly interpolate (0,+1,0,−1,0,0) m/s² at
(0,3,6,9,12,40) ms. The two lobes cancel impulse. Keep the previously
selected 172 modes of (10,5,5), 480 Pa addition along z, damping,
5 ms lag, tip patch and both windows fixed. The Euclidean y,z errors
against full (14,7,7) are 3.356 and 8.738 nm. Both meet the prespecified
10 nm limit. In window two the y error consists of +1.107 nm from
truncation and +7.629 nm from the change in spatial degree. The prior
two-pulse failure at 10.885 nm remains. This synthetic holdout is now
used and gives no continuum bound.

The separate installed control uses an isotropic P1 mesh (6,3,3) and a
point at (0.2,0.08,0.06) m. Comparing 172 with all 288 modes gives
0.0360 and 0.0122 nm errors. All components lie within the reported
modal bounds. The material and observable differ from the Ritz study.

仅沿 y 在 (0,3,6,9,12,40) ms 给定 (0,+1,0,−1,0,0) m/s²，
线性连接，正反冲量抵消。固定先前选定的 (10,5,5) 前 172 阶、
沿 z 附加刚度 480 Pa、阻尼、5 ms 滞后、端面测区和两窗。对完整
(14,7,7) 的 y,z 欧氏误差为 3.356、8.738 nm，均通过预设 10 nm。
第二窗沿 y 截断项 +1.107 nm，空间阶次变化项 +7.629 nm。
保留原双脉冲 10.885 nm 失败。该合成留出已经使用，未界定连续体误差。

安装版独立对照使用各向同性 P1 网格 (6,3,3)，测点 (0.2,0.08,0.06) m。
172 阶对全部 288 阶的误差为 0.0360、0.0122 nm，各分量均在给出的
模态界内。材料和观测量均与 Ritz 对照不同。

### Staggered transverse pulses / 横向双轴错时脉冲

[Predeclared synthetic test · 合成留出预登记](https://github.com/JunLin615/os-physics/issues/94#issuecomment-8213405047)

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_staggered
```

Keep the patch, damping, 480 Pa addition along z and 172-mode cut above.
Interpolate the y and z base accelerations (0,1,0,−0.6,0,0) and
(0,0,−0.8,0,0,0) m/s² at (0,2,5,8,13,40) ms. Start from mechanical
rest with (+40,−25) nm on the sensor. Its contribution to the window
mean on [a,b] is the initial vector times
τ exp(−a/τ) [1−exp(−(b−a)/τ)]/(b−a), τ = 5 ms.
It cancels only when both models carry the same initial reading through
all windows. Matrix exponentials and 35-digit pole residues agree within
10⁻¹⁷ m using the same binary64 modes and projections.

固定上述测区、阻尼、沿 z 增强 480 Pa 和 172 阶。在 (0,2,5,8,13,40) ms
线性插值 y、z 基座加速度 (0,1,0,−0.6,0,0)、(0,0,−0.8,0,0,0) m/s²。
结构静止起步，传感器初值 (+40,−25) nm，τ = 5 ms。上式为初值对各窗
均值的贡献，两模型都延续相同初值时该项抵消。共用双精度模态和投影，
矩阵指数与 35 位留数法差异小于 10⁻¹⁷ m。

| Window / 窗 ms | Initial / 初值贡献 y,z nm | 172 minus full (14,7,7) / 差 y,z nm | Norm / 范数 nm |
|---|---|---|---:|
| 0–4 | +27.534, −17.208 | −2.080, +0.084 | 2.082 |
| 4–11 | +9.672, −6.045 | −0.655, +2.138 | 2.236 |
| 11–33 | +0.995, −0.622 | +9.659, −8.598 | 12.931 |

The third window fails 10 nm even though each component alone is below
10 nm. The tail contributes (+0.729,+0.301) nm and the spatial change
(+8.931,−8.899) nm. This holdout is consumed. The comparison provides
no continuum error bound or measurement.

第三窗两分量分别低于 10 nm，合成却越限。尾项 (+0.729,+0.301) nm，
空间项 (+8.931,−8.899) nm。该留出已使用，未界定连续体误差，无实测。

### Continuum intervals for the staggered pulses / 双轴错时脉冲的连续体区间

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_staggered_bound
python -Werror -m benchmarks.base_probe_staggered_bound --p 3 --steps 2
```

Reuse the consumed holdout above. For the exact decimal inputs, form
a rational C¹ trial as in the rational residual replay. Include 480 Pa
times the zz strain of u+βu′ in the zz trial stress. For any strain,
the added energy density is nonnegative, so the inverse stiffness on
stresses is bounded above by the isotropic inverse. Consequently the
isotropic complementary work of the corrected stress discrepancy still
bounds the reinforced work. Use order-two planar and coupled stress
potentials. For each transverse component separately enforce exact unit
traction resultant on the same patch by the rational fan construction.
Its isotropic work H also bounds the reinforced compliance.

For cumulative discrepancy work W, propagate √(5000 HW) at each step's
right endpoint through the positive lag and integrate over each window.
Filter error starts at zero because trial and continuum share the same
sensor initialization. Only the area accumulator restarts at each window.
Use the rational strings in lower_m and upper_m for interval endpoints.
At p=3 and two steps/ms the y,z radii in µm are (50.74,50.63),
(202.91,202.44) and (353.26,352.44). These intervals include zero.
They leave the continuum comparison at 10 nm unresolved and do not
remove the 12.931 nm failure between discrete models.

沿用已用过的留出，按上述有理残差复算法构造 C¹ 试场。输入采用精确
十进制值，试应力 zz 项增加 480 Pa 乘 u+βu′ 的 zz 应变。增强能量密度
非负，故应力上的逆刚度以各向同性逆刚度为上界，修正后的应力差仍可用
各向同性余功控制。平面及耦合应力势均用二阶。对同一测区分别用有理
扇形应力场满足 y、z 单位合力，其各向同性余功 H 也控制增强后的柔度。

记累积残差余功为 W，将每步右端 √(5000 HW) 经正滞后传播后按窗积分。
试场和连续体初始示值相同，滤波误差从零起步，每窗仅重置面积累加器。
区间端点取 lower_m 和 upper_m 中的分数字符串。三阶、每毫秒两步时
三窗 y,z 半径依次约 (50.74,50.63)、(202.91,202.44)、(353.26,352.44) µm。
均含零。连续体 10 nm 判断未决，保留两离散模型 12.931 nm 失败。

### Unequal residual averages / 不等宽残差平均

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_staggered_bound --p 3 --steps 2 --average
```

For the same consumed synthetic case, apply the causal averaging argument
above to the **error**, whose initial sensor state is zero. Start all
three rectangular convolutions at t=0, with zero prehistory even for
the 22 ms window ending at 33 ms. The zz reinforcement is linear and
commutes with averaging. Retain all four local time coefficients for the
stress projection. Propagate the lag once for each envelope and axis.
Intersect componentwise with the original intervals (best_lower_m,
best_upper_m). The new y,z radii in µm are (5.438,5.425), (37.828,37.741)
and (101.608,101.372). All still include zero. This tightening does not
establish convergence to 10 nm.

同一合成工况，先平均**误差**，其滤波初值为零。三个矩形卷积均从零时刻
开始，此前补零，包括 33 ms 截止的 22 ms 窗。线性 zz 增强项与平均可交换，
应力投影保留四个局部时间系数。每个包络、每个方向各作一次滞后传播。
与原区间逐分量求交，见 best_lower_m、best_upper_m。三窗 y,z 半径约为
(5.438,5.425)、(37.828,37.741)、(101.608,101.372) µm。仍均含零，
未证明收敛至 10 nm。

### Separate gate edges / 分别改变开闭窗时刻

```sh
python -m benchmarks.base_probes | python -c 'import json,sys
d=json.load(sys.stdin)
p=d["relative_probes"]["side"]
p["windows_s"]=[[.004,.011],[.0041,.0109],[.0041,.0111]]
p["readout"]=dict(tau_s=.005,initial_m=4e-8)
p["window_bounds"]=True
print(json.dumps(d))' | os-physics --analysis base_history - --fields relative_probes/side/candidates/0
```

For a relative probe set window_bounds to true. Each candidate reports
endpoint_derivatives_m_s in [opening, closing] order for each nominal
window. For indication f, mean M on [a,b] and width w=b−a, these are
(M−f(a))/w and (f(b)−M)/w. Shift the edges by u,v in seconds, preserving
a positive window inside the base history. The dot product with [u,v]
predicts the change in M. Its remainder magnitude is bounded by
A(u²+uv+v²)/6 with A=acceleration_m_s2. The full change is also bounded
by V(|u|+|v|)/2 with V=speed_m_s.

Indeed M integrates f(a+sw) on 0≤s≤1. Integrate the Taylor remainder
with shift (1−s)u+sv. V and A bound |f′| and |f″| over the whole history
by the modal impulse argument above. A positive lag preserves both
bounds from mechanical rest. For raw speed bound B the lag equation
also bounds the zero-state filtered acceleration by 2B/τ. Add |Y|/τ
and |Y|/τ² for the initial indication Y. These are retained-model
predictions at fixed lag, drive and projection. They exclude log
coverage, missing modes, mesh and roundoff.

For narrow windows, direct subtraction of M and f(a) loses digits.
The optional calculation uses one additional matrix exponential per
mode and intersected drive piece. On each piece [l,l+h] integrate
z′(s)=f′(l+sh), r′(s)=z(s) from zero for 0≤s≤1. Then z(1) and r(1)
give the velocity moments with weights 1 and 1−s. Combine them with
the linear weights of the whole gate. With no drive, Y=40 nm, τ=5 ms
and endpoints at 20 ms and the next binary64 time, the old subtraction
gave −59.60 and −119.21 nm/s. Both moments now yield −73.26 nm/s,
the half-speed limit to the displayed precision.

The synthetic 4–11 ms exposure shortened by 0.1 ms on each side changes
by +51.36 nm (linear +52.02 nm, allowance 3.50 nm). Delaying both edges
by 0.1 ms changes it by −153.83 nm (linear −151.67 nm, allowance 10.49 nm).

在相对测点设 window_bounds 为真。各投影候选按窗序给出开、闭时刻
导数 endpoint_derivatives_m_s。示值 f 在 [a,b] 的均值为 M，宽 w=b−a，
两导数为 (M−f(a))/w 和 (f(b)−M)/w。两端移动 u,v 秒后仍须在基座历程内
且宽度为正。导数与 [u,v] 点积预测均值变化，余项绝对值上界
A(u²+uv+v²)/6，总变化另有上界 V(|u|+|v|)/2，A、V 分别取
acceleration_m_s2 和 speed_m_s。

将均值写成 f(a+sw) 在 0≤s≤1 上的积分，用位移 (1−s)u+sv 展开并积分。
全程速度、加速度上界来自前述模态冲量估计；结构从静止起步时正滞后保界，
原速度界 B 也给出零初值滤后加速度界 2B/τ。初始示值 Y 再贡献 |Y|/τ、
|Y|/τ²。仅约束固定滞后、驱动和投影的保留模态预测，不含记录覆盖、
遗漏模态、网格和舍入误差。极窄窗直接用均值减端值会丢失精度。
开启该选项后，各模态在与曝光相交的每段驱动上多算一次矩阵指数。
在 [l,l+h] 上以局部坐标 s 从零到一推进 z′(s)=f′(l+sh)、r′(s)=z(s)，
初值为零。z(1)、r(1) 分别给出权为 1、1−s 的速度积分，再按整窗线性
权组合。零驱动、初值 40 nm、滞后 5 ms、两端为 20 ms 与下一个双精度
时刻时，原相减得 −59.60、−119.21 nm/s，积分法两者均为 −73.26 nm/s，
在所示精度下符合瞬时速度一半的极限。

合成 4–11 ms 窗两端各收缩 0.1 ms，变化 +51.36 nm（线性 +52.02，
余量 3.50 nm）；两端同延迟 0.1 ms，变化 −153.83 nm（线性 −151.67，
余量 10.49 nm）。

### Missing shutter sensitivity / 开闭窗灵敏度的遗漏项

In the previous command set `d["count"]=2` and
`p["truncation_bound"]=True` before printing. Keep window_bounds
enabled. Each candidate also reports truncation.window_bounds. The
opening and closing derivative errors are each bounded by
each_endpoint_m_s for the corresponding window. To compare the full
model's **change** with the reduced linear prediction, add
each_endpoint_m_s × (|u|+|v|) to the Taylor allowance and include
both acceleration bounds in A. Alternatively add only the omitted
speed bound times (|u|+|v|)/2 to the retained Taylor allowance.
For an absolute prediction starting at the reduced nominal mean, also
include the nominal bound_m. All comparisons use the same discrete
mesh, initial indication, lag and projection.

For discarded oscillator q with modal force F, differentiate its ODE.
The new oscillator q′ has initial value 0, initial derivative F(0)
and drive F′. Hence T=|F(0)|+Σ|ΔF| bounds both |q″| and ω|q′|.
Intersect with the impulse estimates, then use the original equation
to bound displacement. Each gate derivative is bounded by half the
speed or twice the displacement divided by width. Sum with absolute
projection weights. The omitted indication starts at zero and positive
unit-gain filtering preserves the motion bounds.

In the 4–11 ms window the two retained modes alone predict −0.044 nm
to first order for the inward edge shifts above. The full three-mode
change is +51.36 nm. The omitted speed allowance of 1000 nm prevents
a sign decision.

在上一个命令打印前设 `d["count"]=2`、`p["truncation_bound"]=True`，
保留 window_bounds。各候选另报 truncation.window_bounds，其中
each_endpoint_m_s 按窗约束开、闭两导数各自误差。对比全模态**变化量**
与降阶线性预测时，泰勒余量中 A 取两项加速度界之和，再加
each_endpoint_m_s × (|u|+|v|)。也可只在保留模态泰勒余量上加遗漏
速度界乘 (|u|+|v|)/2。从降阶标称值预测绝对读数时还须加原窗 bound_m。
固定同一离散网格、示值初态、滞后及投影。

遗漏振子 q 的模态力为 F。方程求导后 q′ 初值零，初导数 F(0)，激励 F′。
故 T=|F(0)|+Σ|ΔF| 同时约束 |q″|、ω|q′|。与冲量界取小，再按原方程
界定位移。各窗端导数可用速度界的一半或两倍位移界除窗宽约束，按投影
绝对值累加。遗漏示值初态为零，单位增益正滤波保持这些界。

4–11 ms 窗两端各向内移动 0.1 ms，前两阶一阶预测 −0.044 nm，
三阶完整变化 +51.36 nm。遗漏速度余量达 1000 nm，无法据降阶结果定符号。

### Lag and shutter interaction / 滞后与开闭窗交互

Enable `readout.lag_bounds` alongside window_bounds and truncation_bound.
The additional truncation.lag_bounds gives first and second lag derivative
bounds of the discarded mean, using zero filter initialization because the
two predictions share Y. Add the corresponding retained and omitted bounds
for a full discrete estimate at fixed windows.

For a lag change d and gate shifts u,v compare the gate-induced changes
at τ+d and τ. Their difference in magnitude is bounded by
|d| (|u|+|v|) (R+T+|Y|/min(τ,τ+d)²)/2 for both time constants positive.
Here R is window_bounds.raw_acceleration_m_s2 and T is the acceleration
in truncation.window_bounds. Differentiating the zero-state filtered
velocity in τ gives the negative raw acceleration after two unit lags.
For the initial term the mixed derivative has magnitude
|Y| |1−x| exp(−x)/τ² ≤ |Y|/τ² with x=t/τ. Integrate both bounds over
the lag interval and the linear endpoint weights. This is a bound on
the interaction alone. Include it when summing the two nominal separate
changes for a joint prediction.

Repeat the inward shifts above at 4.5 ms lag. The full change increases
from +51.36 to +54.40 nm. With count=2 the interaction allowance is
100.10 nm (R=0, T=2 m/s²). The sign remains unresolved from the bound.

同时启用 readout.lag_bounds、window_bounds 和 truncation_bound。
新增 truncation.lag_bounds 给出遗漏均值对滞后的一、二阶导数界。
两预测共用初值 Y，遗漏滤波项从零出发。固定窗口下相加保留及遗漏
导数界即可约束全模态结果。

滞后改变 d，开闭窗移动 u、v。分别在 τ+d 和 τ 下计算移窗变化，
两变化之差的绝对值不超过 |d| (|u|+|v|) (R+T+|Y|/min(τ,τ+d)²)/2，
两时间常数须为正。R 取 window_bounds.raw_acceleration_m_s2，T 取
truncation.window_bounds 中的加速度界。零初值滤后速度对 τ 求导，
等于原加速度经两次单位滞后后取负。初值项混合导数绝对值为
|Y| |1−x| exp(−x)/τ² ≤ |Y|/τ²，x=t/τ。沿滞后区间及线性端点权积分
即得交互项界。用标称点的两项单独变化相加预测联合变化时还须计入此项。

上述收窗在 4.5 ms 滞后下复算，全模态变化由 +51.36 增至 +54.40 nm。
取前两阶，R=0、T=2 m/s²，交互余量 100.10 nm，仅凭界仍无法定符号。

### Force slope jumps / 激励斜率跳变

```sh
python -m benchmarks.base_probe_reversal --emit reduced | python -c 'import json,sys
d=json.load(sys.stdin)
for p in d["relative_probes"].values():
    p["window_bounds"]=True
print(json.dumps(d))' | os-physics --analysis base_history - --fields relative_probes/y/candidates/0/truncation,relative_probes/z/candidates/0/truncation
```

For each discarded oscillator, q″ is a free oscillator between knots.
The norm of (q‴,ωq″) cannot grow there. Initially the vector is
(F′(0+)−dF(0),ωF(0)) with modal damping coefficient d.
At knots q″ is continuous and q‴ jumps by ΔF′. Denote the initial norm
plus Σ|ΔF′| by J. Intersect the preceding acceleration bound with J/ω.
In the velocity equation bound |q‴+dq″| also by J√(1+(d/ω)²).
All modes still use the same piecewise linear forcing. In this synthetic
172 of 288 mode control, the y,z velocity allowances decrease from
(32.44,56.50) to (4.91,8.46) µm/s. The nominal mean allowances are
unchanged. No spatial error is included.

各遗漏模态的 q″ 在节点间自由振动，(q‴,ωq″) 范数不增。初值为
(F′(0+)−dF(0),ωF(0))，d 为模态阻尼系数。节点处 q″ 连续、q‴ 跳变 ΔF′，
记初始范数加 Σ|ΔF′| 为 J。加速度界再与 J/ω 取小。速度方程中的
|q‴+dq″| 另有界 J√(1+(d/ω)²)。激励保持分段线性。合成对照 288 阶
保留 172 阶，y,z 遗漏速度余量从 (32.44,56.50) 降至 (4.91,8.46) µm/s。
标称均值余量不变，不含空间误差。

### Signed correction for omitted modes / 遗漏模态的带符号修正

```sh
for n in reduced full; do
  python -m benchmarks.base_probe_reversal --emit "$n" | python -c 'import json,sys
d=json.load(sys.stdin)
for p in d["relative_probes"].values():
    p["tail_correction"]=True
print(json.dumps(d))' | os-physics --analysis base_history - --fields relative_probes
done
```

Set tail_correction on a relative probe to request truncation fields
including correction_m and remainder_m in gate order. Add correction_m
once to predicted_m. The magnitude of full minus corrected indication
is bounded by remainder_m on this mesh, under exact arithmetic. Keep
the original bound_m around predicted_m too. The two intervals can be
intersected. Neither correction nor remainder changes the stored readings,
unfiltered output or log residuals.

On a segment of constant force slope, the damped modal equation admits
p=F/ω²−dF′/ω⁴. Sum these affine particular solutions with signed projection
weights before integrating or filtering them from zero. At each knot add
a free oscillator cancelling jumps Δp and Δp′, starting with zero prehistory.
Its displacement is bounded by B=hypot(Δp,Δp′/ω). Integrating the free
equation gives an area bound 2B hypot(ω,d)/ω² using endpoint energy.
Also use B times the overlap with the interval after that knot. A causal
unit-gain lag averages earlier windows, which can only reduce this overlap.
Sum the smaller bounds with absolute projection weights and divide by width.
This uses the computed full eigenbasis without propagating discarded modes.

In the 172 of 288 synthetic control, first-window full minus retained z
is −0.035984 nm. The correction is −0.035552 nm with allowance 0.067126 nm.
The original allowance is 8.342654 nm. No continuum or device claim follows.

相对测点设 tail_correction 为真，truncation 按窗返回 correction_m 和
remainder_m。将修正加到 predicted_m 一次，精确运算下同网格全模态与
修正值之差的绝对值受 remainder_m 约束。还可与原预测加减 bound_m 的
区间求交。原读数、未滤波输出及记录残差保持不变。

力斜率恒定段取阻尼模态特解 p=F/ω²−dF′/ω⁴，按投影带符号相加后才
从零起积分或滤波。每个节点叠加自由振子抵消 Δp、Δp′，初始以前取零。
其位移幅值不超过 B=hypot(Δp,Δp′/ω)。积分自由方程并按两端能量估界，
面积不超过 2B hypot(ω,d)/ω²，另受 B 乘节点后与窗口重叠时长约束。
单位增益因果滞后平均更早的窗口，不增加重叠。取较小界，按投影绝对值
求和再除窗宽。使用已算出的完整特征基，不推进遗漏模态历程。

合成 288 阶保留 172 阶，首窗 z 向全模态减保留值 −0.035984 nm，
修正 −0.035552 nm，余量 0.067126 nm。原余量 8.342654 nm。
未界定连续体或设备误差。

### Filtered tail on a held-out mesh / 新网格留出与滤后尾项

[Protocol before computation · 计算前登记](https://github.com/JunLin615/os-physics/issues/94#issuecomment-8213881794)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_gate_holdout
python -Werror -m benchmarks.base_probe_gate_holdout --digits 80
for n in reduced full; do
  python -m benchmarks.base_probe_gate_holdout --emit "$n" | os-physics --analysis base_history - --fields count,relative_probes
done
```

For a lagged tail_correction, use lag_correction_m and lag_remainder_m
as an alternative pair, never adding both corrections. For one free term
q starting at c<b, let r=−(q′+dq)/ω², s=−(q+dr)/ω². Then r′=q, s′=r,
and the energy estimate gives |s|≤S=B hypot(1−(d/ω)²,d/ω)/ω².
For a gate [a,b] the lag weights q(t) by
K(t)=exp(−max(a−t,0)/τ) [1−exp(−(b−max(t,a))/τ)] up to b.
Integrating twice by parts keeps −K(c)r(c)+K′(c+)s(c) as a signed
area correction. Bound the closing term by S/τ, plus S/τ at the
opening slope jump only if c<a. Integrating |K″| over the smooth
pieces adds at most S(2K(a)−K(c))/τ before opening (c<a), or
SK(c)/τ otherwise. Per knot and mode, keep this pair only if the
radius improves. Include the signed projection and divide by width.

For a synthetic P1 mesh (5,3,2) retain 120 of 180 modes. Use the
nonzero initial drive and −65 nm sensor initialization in the protocol.
The independently evaluated time response uses step and ramp pole
residues with the same binary64 modal data. Its maximum discrepancy
was 1.28×10⁻²⁰ m or less at 60 and 80 digits. The last two windows end
at the next binary64 time. The following table uses pm.

| Window / 窗 ms | Full minus retained / 差 | Affine radius / 原余量 | Lag radius / 新余量 | Full minus lag corrected / 修正后残差 |
|---|---:|---:|---:|---:|
| 0–4 | 5.676 | 326.667 | 17.583 | −0.0367 |
| 2–8 | 1.752 | 393.668 | 32.099 | +0.0918 |
| 8–25 | 1.802 | 144.618 | 18.062 | −0.0106 |
| 4–next | 0.990 | 3414.696 | 3414.696 | +1.6201 |
| 20–next | 0.283 | 4286.731 | 4286.731 | −0.0088 |

Both pairs cover all five differences. The second residual grows in
magnitude despite a smaller radius. Neither pair resolves any sign.
This holdout is consumed. The time check does not bound spatial or
floating-point error.

有滞后时另返 lag_correction_m 和 lag_remainder_m，两组修正任选一组，
不可叠加。自由项 q 起于 c<b。取上式两次原函数 r、s，能量界给出 |s|≤S。
对滞后窗核 K 分部积分两次，保留起点有符号面积项 −K(c)r(c)+K′(c+)s(c)。
闭窗项上界 S/τ，若 c<a 再计开窗斜率跳变 S/τ。各光滑段 |K″| 积分的
贡献上界在 c<a 时为 S(2K(a)−K(c))/τ，其余为 SK(c)/τ。逐节点逐模态
仅在余量变小时采用，按投影组合并除以窗宽。

合成 P1 网格 (5,3,2)，180 阶保留 120 阶，按预登记使用非零初始激励和
−65 nm 示值初值。固定双精度模态数据，独立阶跃、斜坡留数法在 60 与
80 位下最大差均不超过 1.28×10⁻²⁰ m。表中单位 pm，末两窗截止于下一
双精度时刻。两组均覆盖五窗，第二窗虽缩小余量，实际残差绝对值反而
增大。均不能定符号。留出已使用，时域核查未界定空间或舍入误差。

### Free decay versus sensor memory / 自由衰减和传感器记忆

Run the same commands above on the already used holdout. For a lagged
probe, decay_correction_m and decay_remainder_m form another alternative
pair. The two previous pairs stay available. Compare radii and actual
residuals separately.

For each underdamped transient, δ=d/2, ν²=ω²−δ²>0 and p=−δ+iν.
With initial displacement u and velocity v at its own knot, set
C=[u−i(v+δu)/ν]/(1+τp). The lagged free response at age t is
Re(C exp(pt))−Re(C) exp(−t/τ). Keep the second term with its sign
and integrate with expm1. For age L at first overlap and duration h,
the oscillatory area is bounded by
|C| exp(−δL) min(h,(1+exp(−δh))/ω), using |p|=ω. Apply this
only if the bound shrinks. Critical and overdamped terms keep the
earlier bound, including when a lag pole coincides with a mechanical
pole. All intervals are conditional on the discrete model and exact
arithmetic.

| Window / 窗 ms | Correction / 修正 pm | Radius / 半径 pm | Full minus corrected / 残差 pm |
|---|---:|---:|---:|
| 0–4 | +5.80546 | 13.04453 | −0.12958 |
| 2–8 | +1.64277 | 10.55826 | +0.10918 |
| 8–25 | +1.80682 | 0.61099 | −0.00479 |
| 4–next | −2.74448 | 99.25719 | +3.73492 |
| 20–next | +0.28769 | 0.04851 | −0.00421 |

All five intervals cover the full-minus-retained reading. The 8–25 ms
and 20 ms intervals resolve a positive difference on this mesh.
The 4 ms correction has the wrong sign and its interval spans zero.
These results reuse the data and do not constitute another holdout.

复用上方命令及已用过的留出。滤波探头另有一对可选的 decay_correction_m
和 decay_remainder_m，原两组保留，分别检查余量及实际残差。欠阻尼
自由项以自身节点为零时刻，初位移 u、初速度 v，按上式分成复振荡和
实指数记忆项。保留记忆项符号，用 expm1 积分；首个重叠时的年龄为 L，
重叠时长 h，按 |p|=ω 约束振荡积分。仅当界变小时采用。临界和过阻尼
保留原界，包括滞后极点重合的情况。

五窗均覆盖全模态减保留读数。8–25 ms 和 20 ms 极窄窗在同网格、精确
算术假设下可判断该差为正。4 ms 极窄窗修正方向相反，区间含零。
表中数据已使用，未构成另一次独立留出。

### Mixed damping holdout / 混合阻尼留出

[Predeclared inputs and tests · 求解前登记](https://github.com/JunLin615/os-physics/issues/94#issuecomment-8214455492)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_mixed
python -Werror -m benchmarks.base_probe_mixed --digits 80
for n in reduced full; do
  python -m benchmarks.base_probe_mixed --emit "$n" | os-physics --analysis base_history - --fields count,relative_probes
done
```

On a new synthetic P1 (4,2,3) mesh retain 80 of 144 modes. With the
110th angular frequency w ≈ 3301.8904 rad/s, set mass damping to zero,
stiffness damping to 2(1+1e−10)/w s and lag to 1/w s. This puts a
nearly critical mode close to the lag pole. The omitted set contains
29 underdamped and 35 overdamped modes. Independent time integration
by pole residues at 60 and 80 digits agrees within 2.72e−20 m for
both counts, below the registered 1e−16 m. The spatial model and
binary64 modal data are shared. All values below are in nm. “Next”
means the next binary64 time in seconds.

| Window / 窗 ms | Full minus retained / 差 | Affine and lag radius / 前两组半径 | Decay correction / 衰减修正 | Decay radius / 衰减半径 |
|---|---:|---:|---:|---:|
| 0–0.7 | +0.03633 | 10.55992 | +0.94374 | 10.55841 |
| 0.6–2 | −0.30317 | 20.93229 | −0.82525 | 14.06931 |
| 5–12 | +0.20363 | 5.78482 | +0.22016 | 2.52593 |
| 1.9–next | −0.42928 | 26.04623 | −0.54399 | 14.12514 |
| 8–next | +0.06167 | 29.77043 | +0.04416 | 11.74435 |

Each of the three intervals covers all five differences. None resolves
a sign. In the second window the absolute error grows from 0.25037 to
0.52208 nm with decay correction despite the smaller radius. This
holdout is consumed. It supplies no continuum or experimental bound.

新合成 P1 网格 (4,2,3)，144 阶保留 80 阶。按第 110 阶角频率 w 设
质量阻尼为零，刚度阻尼 2(1+1e−10)/w 秒，滞后 1/w 秒，使接近临界
阻尼的根靠近滞后极点。遗漏谱含 29 个欠阻尼、35 个过阻尼模态。
共享空间模型与双精度模态输入，60 和 80 位独立留数积分与两次推进
的差均低于预登记的 1e−16 m。表中单位 nm，末两窗到以秒计的下一
双精度时刻。三组各覆盖五窗，均无法定符号。第二窗衰减修正虽缩小
半径，实际绝对残差却由 0.25037 增至 0.52208 nm。本留出已用，
未界定连续体或实测误差。

### Envelopes at repeated poles / 重极点附近的包络

Repeat the two consumed holdouts above. The lagged tail now offers
envelope_correction_m and envelope_remainder_m as an alternative pair.
Add only one correction to the retained mean. This comparison bounds
omitted modes on the same grid in exact arithmetic.

Write δ=d/2, g²=δ²−ω², λ=1/τ. For age t after each knot the free term is
exp(−δt)[u cosh(gt)+(v+δu)sinh(gt)/g], with the quotient equal to t
at g=0. Convolving with λ exp(−λt) gives two coefficients multiplying
λu and λ(v+δu)/2. Their magnitudes are bounded by t^j exp(−rt),
j=1,2 respectively, with r=min(λ,δ−Re g). This follows by bounding
cosh and sinh/g at time s by exp(Re(g)s) and s exp(Re(g)s). For real
g they are at least 1 and s. Thus the convolved coefficients are at
least t^j exp(−max(λ,δ)t) in that case. Over the overlapping age range,
use the upper peak at j/r clipped to the range (right endpoint when
r=0), and the smaller endpoint for the lower bound. Multiply by overlap
duration, respecting signs. Keep the pair only where its radius improves
the decay estimate, separately per knot and mode.

At an exact triple pole (ω=2, d=4, τ=0.5) for 5 s to the next binary64
time, subtracting almost equal envelopes initially yielded a radius
1.82e−17 m below the observed 2.78e−17 m absolute discrepancy.
If their difference is within √ε times the upper envelope, we now
keep just the zero lower bound for real poles. This safeguard does
not certify floating-point accuracy.

In the mixed case the five radii are 6.58241, 9.82730, 0.64447,
4.19665 and 0.31025 nm. All cover the differences and all signs
remain unresolved. The 1.9 ms absolute residual grows from 0.11471
to 0.17190 nm. On the previous 120/180 case, the 4 ms radius drops
from 99.26 to 17.71 pm, still spanning zero.

复用上面两轮留出，滤后尾项新增一对可选修正与余量，不能叠加多组。
各节点自由响应见上式，g 为零时商取 t。卷积后 λu 和 λ(v+δu)/2 的
系数绝对值分别受 t 和 t² 乘较慢指数的约束。实根时双曲余弦与双曲
正弦商分别至少为 1 和时间，故用较快指数给出下界。在实际重叠段取
上界峰值和下界两端最小值，按符号求面积，仅逐节点逐模态选用更小
半径。三重极点 5 秒极窄窗初算半径 1.82e−17 m，小于实际差值
2.78e−17 m。两包络相对间距不超过机器精度平方根时，实根下界改取
零。未认证舍入误差。混合谱五窗均覆盖但不能定号，1.9 ms 绝对残差
由 0.11471 增至 0.17190 nm。前轮 4 ms 半径由 99.26 降到 17.71 pm，
仍含零。只约束同网格精确运算的遗漏模态。

### Lagged continuum gain / 连续体滞后增益

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_exact_residual --average
python -Werror -m benchmarks.base_probe_staggered_bound --average
python -Werror -m benchmarks.base_probe_staggered_bound --p 3 --steps 2 --average
```

These commands reuse the synthetic finite patches. A point probe would
require a separate compliance argument. For each mass-normalized mode
with squared angular frequency x>0, write L for its patch weight and R
for its residual force after causal rectangular averaging. The patch
compliance majorant H bounds the sum of L²/x. The averaged residual
work W through gate closure bounds the sum of the integrals of R²/x.
With zero error initial conditions, the modal sensor output is the
convolution of R/√x with the filtered impulse response of gain x,
times L/√x. Cauchy–Schwarz over time and modes bounds the total by
√(GHW) if G bounds every squared impulse norm.

To compute G, start q at zero with q′(0)=x, q″+dq′+xq=0,
d=20+0.0001x, and use τy′+y=q with τ=0.005 s, y(0)=0.
Integrating the energy and the derivative of qq′ gives ∫q²=x/(2d)
on the positive half-line. Integrate the derivatives of y², qy and
q′y to obtain ∫qy=∫y² and

    ∫y² = x/(2d) (1+τd)/(1+τd+τ²x)
         = 5000 z(11+z)/[(1+z)(11+51z)],  z=x/200000.

In SI units G=526 per second suffices. Subtracting the numerator from
526 times the denominator gives a quadratic with positive leading
coefficient and negative discriminant. A separate continuous Lyapunov
solve checks the formula from x=100 to 10⁹ at five frequencies. The
bound includes all continuum modes for these fixed coefficients. It
cannot be used for arbitrary damping or sensor dynamics.

The rational impulse_radius_m enters the intersection best_enclosure_m
or best_lower_m and best_upper_m. The earlier averaged radii remain
available separately. On the isotropic default trial the two averaged
radii of 24.61 and 432.01 µm become 21.11 and 184.99 µm. On the
reinforced degree-two default the last y,z pair falls from 165.17 and
164.79 to 63.83 and 63.68 µm. All these intervals contain zero.

复用合成有限测区。点探头需另证柔度界。对每一质量归一模态记角频率
平方为 x，测区权重 L，因果矩形平均后的残差力 R。柔度 H 控制 L²/x
之和，平均残差余功 W 控制 R²/x 从零至关窗时刻的积分之和。误差初态
为零，滤后脉冲响应与 R/√x 卷积后乘 L/√x，再对时间与模态用柯西
不等式，总误差不超过 √(GHW)。G 是所有滤后脉冲响应平方积分的上界。

由上式对能量及 qq′、y²、qy、q′y 的导数积分得有理式。取 G=526 每秒，
分母乘 G 再减分子所得二次式首项为正且判别式为负。另以五个频率的
李雅普诺夫方程检验。仅对指定阻尼、5 ms 滞后及模型成立，包含所有
连续体模态。新有理半径 impulse_radius_m 参与 best 区间求交，旧平均
半径单列。各向同性默认试场两窗半径由 24.61、432.01 降至 21.11、
184.99 µm，增强二阶默认末窗 y、z 半径由 165.17、164.79 降至 63.83、
63.68 µm，均仍含零。

For degree three and two steps/ms, y,z radii in µm are (5.413,5.400),
(24.318,24.261) and (40.098,40.004). The last z interval runs from
about −11.96 to +68.05 µm. The sign and 10 nm accuracy remain unresolved.

三阶、每毫秒两步时，三窗 y、z 半径见上，末窗 z 区间约为
−11.96 至 +68.05 µm。仍不能定号或确认 10 nm 精度。

**Correction for mixed residuals.** With --average and positive
--mass-order, the work also includes a body force. The modal denominator
in the work bound is then x+α/β=x+200000, from Cauchy–Schwarz on the
stress and mass terms. Multiply the squared impulse norm by (1+1/z).
The result 5000(11+z)/(11+51z) approaches 5000 per second as z tends
to zero and exceeds 526 at z=1. Use 5000 for this combination and
keep the separate time-dependent bounds in the intersection. Discard
the mixed impulse_radius_m and best_enclosure_m from #1311 before
this correction. Pure stress calculations above are unchanged.

**混合余功更正。** 同时启用 --average 和正 --mass-order 时，余功含体力。
对应力、质量两项使用柯西不等式后，模态余功分母变为 x+α/β=x+200000，
平方积分需乘 (1+1/z)。所得 5000(11+z)/(11+51z) 在 z=1 时超过 526，
在 z 趋零时趋于 5000 每秒。该组合改用 5000，仍与原时域界求交。
弃用 #1311 至本更正前该组合的 impulse_radius_m 与 best_enclosure_m。
上方纯应力数据不受影响。

### Finite history weighting / 有限历程加权

Repeat the two staggered commands above with --average. Multiply each
modal impulse by exp(−σt) and the corresponding averaged residual by
exp(σt), with t the age at closure. The output is unchanged. For
nonnegative σ in 1/s, write k=200+σ, a=d+2σ and b=x+σ(d+σ).
The shifted response now has denominator (s+k)(s²+as+b), with
numerator 200x. The same energy identity bounds its squared norm by

    20000 x² (k+a) / [k a b (b+k a+k²)]
    ≤ 20000 x (k+a) / [k a (b+k a+k²)].

For each sampled σ, use rational quadratic positivity for x>0 to choose
an integer upper bound on the latter. Each step's nonnegative residual
work uses the largest squared weight on that step. Multiply the running
sum including that step by an upper bound on exp(2σh). For 2σh≤0.8,
invert the degree-19 alternating lower polynomial for exp(−2σh) and
round cumulative work upward to a multiple of 10⁻³⁶ J s.

Inspect weighted for all 17 rates and selected_rate_per_s for the
smallest product of gain and weighted work on this list. Intersect
with earlier bounds. The degree-two z radii at 125, 75 and 20 per
second respectively are 8.274, 27.940 and 55.310 µm. The largest
rate, 400 per second, gives over 0.26 m in the last gate because it
overweights the oldest residuals. No continuous optimum is claimed.

复算上述两条带 --average 的错窗命令。以关窗时刻回看年龄 t，脉冲响应
乘 exp(−σt)，残差乘 exp(σt)，乘积不变。按上式对每个非负 σ 用有理
二次多项式正性确定平方积分整数上界。每步残差余功按该步最大权重
平方累计。2σh 不超过 0.8 时，对负指数取 19 次交错级数下界的倒数，
累积量向上舍入至 10⁻³⁶ J s 的整数倍。weighted 保留全部 17 个速率，
selected_rate_per_s 仅为其中使增益与余功乘积最小的速率。与已有界
求交。二阶 z 三窗取 125、75、20 每秒，半径为 8.274、27.940、
55.310 µm。400 每秒过重强调早期残差，末窗半径超过 0.26 m。
未求连续最优。

At degree three and two steps/ms, the selected rates are 200, 100,
20 per second. The z radii fall to 2.678, 14.777 and 34.1815 µm.
The final z interval still spans −6.14 to +62.22 µm. These shifts
apply to pure stress work only.

三阶每毫秒两步，三窗选中 200、100、20 每秒。z 半径缩至 2.678、
14.777、34.1815 µm，末窗仍跨 −6.14 至 +62.22 µm。此处只用纯应力余功。

### Weighted body-force residual / 体力余功加权

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_exact_residual --average --airy 2 --coupled --mass-order 2
python -Werror -m benchmarks.base_probe_exact_residual --average --airy 2 --coupled
```

The isotropic calculation now compares shifted bounds too. When part of
the residual is a body force, keep the factor (1+200000/x) in the squared
norm. At each shift σ test the cubic

    G k a b (b+k a+k²) − 20000 x(x+200000)(k+a)

for nonnegativity for all x≥0. Require a positive leading coefficient
A and nonnegative constant D. With B,C the quadratic and linear
coefficients and Δ=B²−3AC, an interior minimum needs testing only
when Δ>0 and −B+√Δ>0. Its sign equals that of
2B³−9ABC+27A²D−2Δ^(3/2). Check the sign before squaring the comparison
to use rational arithmetic throughout. At σ=0 this recovers 5000/s.

With --mass-order 2, the best listed shifts are 200 and 75 per second.
Their squared gain bounds are 71 and 225 per second. The respective
radii are 9.410 and 196.003 µm. Both signs remain unresolved.

各向同性算例也加入加权比较。余功含体力时，平方积分保留
(1+200000/x) 因子。对每一档 σ，要求上方三次式在非负半轴上非负。
首项系数 A 为正，常数项 D 非负。二次和一次系数为 B、C，依上式检查
内部极小值，先判断符号再平方，全程用有理数。σ=0 时恢复 5000 每秒。
--mass-order 2 的两窗分别选中 200、75 每秒，平方积分界为 71、225
每秒，半径为 9.410、196.003 µm，仍均不能定号。

Without body-force sharing the two radii are 10.165 and 134.184 µm.
The mixed calculation tightens only the first window. The pure stress
calculation still uses the simpler quadratic bound with x/b≤1, so these
differences include changes in both work and gain estimation.

不分给体力时两窗半径为 10.165 和 134.184 µm。混合算例仅首窗变窄。
纯应力计算沿用 x/b≤1 的二次式简化，差异同时包含余功及增益估计变化。

### Equilibrated patch work / 自平衡测区余功

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_fan_relax --order 2
python -Werror -m benchmarks.base_probe_fan_relax --order 3
python -Werror -m benchmarks.base_probe_staggered_bound --p 3 --steps 2 --average --fan-order 3
```

Keep the rational fan weights and the 20 mm square patch. Subtract
the projection of its stress on the planar and mixed potential fields
used for the dynamic residual, here with one constant time coefficient.
Each subtracted field is symmetric, divergence free and has zero
traction on each free face, including the patch. Thus the applied
traction is unchanged. The exact squared projection in the isotropic
complementary norm can be subtracted from the original work. This
still bounds the compliance with positive zz reinforcement.

Use distance from tip divided by length t∈[0,1]. For a ray (1,a,b)
the normalized Legendre coordinates are 1−2t, η−4at and ζ−4bt, with
η∈[0.4,0.8] and ζ∈[0,0.4]. Integrate the two transverse polynomials
exactly by their primitives. The prism volume fraction is 1/25, so a
unit ray weight gives mean axial stress 2500/25=100 Pa. For potential
order m the index degrees start at most m−1 per axis. Boundary factors
add at most eight total degrees and two differentiations remove two.
The degree in any axis is at most m+3, total at most 3m+3. Integrating
the Lagrange basis through that total degree in t recovers all required
moments in rational arithmetic. Only these cross terms use polynomial
moments. The original fan norm retains the exact overlapping volumes.

保持原有有理扇形权重和 20 mm 方形测区。将应力投影到动态余功已用
的平面和混合应力势空间，时间只保留常量。扣去的每个场均对称、无散、
自由面零牵引，故测区牵引不变。自原余功中减去各向同性余功范数下
投影模方，仍可约束 zz 正增强模型的柔度。

取距自由端的距离除以长度为 t，沿斜棱柱用上述归一化坐标。横向两维
用原函数积分。棱柱占总体积 1/25，单位射线权重的平均轴向应力为
100 Pa。m 阶应力势的各向初始次数不高于 m−1，边界因子至多增加八次，
再求两次导数，故各向次数至多 m+3，总次数至多 3m+3。对 t 的拉格朗日
基函数求有理积分即可得到所需交叉矩。扇形场原余功仍按精确交叠体积算。

| Order / 阶数 | y upper / 上界 m/N | z upper / 上界 m/N |
|---|---:|---:|
| 0 | 0.00216548 | 0.00215542 |
| 2 | 0.00183536 | 0.00177586 |
| 3 | 0.00145706 | 0.00153712 |
| 4 | 0.00117851 | 0.00128314 |

Repeat the last command with --fan-order 4. Read the rational
best_lower_m and best_upper_m in rows[2], component 1 (z). For
11–33 ms the interval in µm moves from approximately [−0.82441,
56.90647] at order three to [1.66792,54.41414] at order four. The
degree-three displacement trial, averaged work and all 17 weighted
work histories are unchanged. Only the static stress space for
compliance changes. The selected decay rate is 20 per second. At
zero rate the fourth-order radius is 30.866 µm, still exceeding
the trial reading of 28.041 µm.

This establishes a positive final z reading conditional on the fixed
synthetic continuum, drive, mounting, sensor and timing assumptions.
The other five axis-window intervals include zero. The large enclosure
does not establish 10 nm accuracy, reverse the 12.931 nm discrete
failure or constitute another independent holdout.

末条命令将 --fan-order 改成 4，读取 rows[2] 中 best_lower_m 和
best_upper_m 的分量 1 (z)，均为有理数字符串。11–33 ms 区间从三阶的
约 [−0.82441,56.90647] µm 变为四阶的 [1.66792,54.41414] µm。
位移试场仍为三阶，平均余功和 17 档加权余功逐项不变，变化只来自
静态柔度的应力空间。选中速率为 20 每秒。若取零速率，四阶半径
30.866 µm 仍大于试值 28.041 µm。

在给定合成连续体、激励、夹持、传感器与计时假设下，末窗 z 读数为正。
其余五个分量窗口仍含零。区间宽度不足以支持 10 nm 精度，保留
12.931 nm 离散失败。此处复用旧记录。

### Cross-check the static projection / 静力投影复核

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_fan_check --order 4
```

The check shares the generator definitions, fan weights and initial
overlap work. Verify symmetry, zero divergence, all free tractions and
the required moment degrees on all 384 generators with rational
coefficients. Separately integrate their products with each ray by
8×8×8 Gauss quadrature on the reference prism. Use one dense normalized
Gram matrix and least squares with relative cutoff 1e−12. The numerical
rank is 276. Both estimates differ from the rational projection by less
than 2e−17 m/N here. Only the rational work supplies the bound.

共用应力势生成式、扇形权重和初始交叠余功。对 384 个生成元分别以有理数
核查对称、散度为零、全部自由面牵引为零和所需矩次数。另在参考棱柱上
用 8×8×8 高斯点作交叉积分，以单一归一化稠密 Gram 矩阵做最小二乘，
相对截断 1e−12，数值秩为 276。两项柔度估计与有理投影的差均小于
2e−17 m/N。仅有理余功用于确定上界。

### Moving edges on the continuum / 连续体开闭窗偏移

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_staggered_bound --p 3 --steps 2 --average --fan-order 4 |
  python -Werror -m benchmarks.base_probe_staggered_clock --edge-us 0 50 55 60
```

The second command trusts a matching --average report on stdin.
It accepts independent opening and closing errors of at most e seconds,
restricted to the 0–40 ms history. The drive, lag initialization and
clock time scale stay fixed. For stiffness norm displacement, the
energy inequality bounds the response by the integrated mass norm
of the base acceleration. A patch of compliance H thus has magnitude
at most √(2.4H) times the integrated acceleration norm, using the full
mass in kg. Bound this integral by connecting the vector norms at the
drive knots with chords. Apply the positive lag to that nondecreasing
piecewise quadratic primitive and add the absolute initial indication.
Also retain the larger of the initial magnitude and the unfiltered
envelope as a separate bound. Evaluate the smaller bound at each
latest allowed edge.

Let these two limits be A and B. The change in area is at most
e(A+B). Expand the nominal area interval first, then divide by the
range of positive durations. At e=50 µs the last z limits are about
253.82 and 403.25 µm. The resulting interval is about [0.174,56.163]
µm. Without filtering the envelope the lower endpoint would be negative.
At 55 µs the lower endpoint is still positive at about 0.0248 µm.
At 60 µs the interval reaches −0.126 µm. This loss of a sign guarantee
does not demonstrate a reversal. All five other intervals include zero.

第二条命令从标准输入读取可信的同模型 --average 输出。允许开闭窗
时刻各自偏移至多 e 秒，限于 0–40 ms 内，固定激励、滤波初态和时间
尺度。能量不等式给出位移刚度范数上界为基座加速度质量范数的时间
积分。取总质量 2.4 kg，柔度 H 的测区幅值受加速度模长积分乘 √(2.4H)
约束。以相邻节点的模长连线作上界，积分为单调分段二次式，经过正
滞后后加初始示值绝对值。另取未滤波包络和初始幅值中的较大者作界。
在各边最晚允许时刻取两种界中较小者 A、B。

先将原面积区间向两侧各扩展 e(A+B)，再除以正窗宽范围。e=50 µs
时，末窗 z 的 A、B 约为 253.82、403.25 µm，所得区间约
[0.174,56.163] µm。仅用未滤波包络则下端为负。55 µs 时下端仍约
+0.0248 µm，60 µs 时下端约 −0.126 µm，此时不能保证正号，未证明
实际翻转。其余五个区间仍含零。

### Fourth registered pulse / 第四轮预登记脉冲

[Inputs and criteria fixed before the solve · 求解前登记](https://github.com/JunLin615/os-physics/issues/94#issuecomment-8215032613)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_cross_holdout ritz
python -Werror -m benchmarks.base_probe_cross_holdout continuum |
  python -Werror -m benchmarks.base_probe_cross_holdout clock
```

Use the same reinforced patch with a fresh pair of drives. At times
(0,3,6,10,14,19,40) ms, linearly interpolate y accelerations
(0,−0.7,−1,−0.6,0,0,0) and z accelerations (0,0.5,0,−0.9,−0.5,0,0)
in m/s². Initialize the indications at (+17,−37) nm and the mechanical
state at rest. Keep the 5 ms sensors running between gates.

| Gate / 窗 ms | p5 retained − full / 截断 nm | Full p5 − p7 / 空间 nm | p5 retained − p7 / 合计 nm | ≤10 nm |
|---|---:|---:|---:|---|
| 0–3 | 0.624771 | 0.005783 | 0.621544 | yes / 是 |
| 3–13 | 6.728926 | 0.404071 | 6.970161 | yes / 是 |
| 13–28 | 3.581105 | 11.522506 | 10.001298 | no / 否 |

These are two-component Euclidean norms. Add signed components before
taking the last norm. For the last gate the y terms +2.775516 and
−11.001542 nm partly cancel, while the z terms +2.262924 and +3.425525
nm reinforce. The primary test **fails** by about 1.30 pm, using the
frozen 172-mode cut. The largest difference between 35-digit time
residues and propagation was 6.87e−20 m or less, below 1e−16 m. This
checks time at fixed modal inputs. Full p7 is a finite comparator.

At p3 with two steps/ms and fourth-order static projection only the
last y interval excludes zero, approximately [8.454,149.725] µm.
Independent ±50 µs edge shifts, confined to the drive history, give
[5.044,154.129] µm. The other five intervals span zero in both runs.
The clock command trusts the matching continuum output. The new input
is now consumed. These synthetic results establish neither continuum
accuracy at 10 nm nor physical performance.

固定同一增强测区，沿用连续运行的 5 ms 探头，按上方全新 y、z 加速度
节点线性插值。机械初始静止，示值初始为 (+17,−37) nm。表中各列为
两轴向量二范数，合计先按分量带符号相加再取范数。末窗 y 的 +2.775516
和 −11.001542 nm 部分抵消，z 的 +2.262924 和 +3.425525 nm 同向。
冻结的 172 阶截断在主判据下**失败**，末窗超出约 1.30 pm。35 位
留数与矩阵推进最大差小于 1e−16 m，仅检查同模态时域。全阶 p7 仍是
有限离散对照。

三阶位移、每毫秒两步、四阶静力投影时，仅末窗 y 区间不含零，约
[8.454,149.725] µm。开闭窗各自 ±50 µs，限于激励记录内，得到
[5.044,154.129] µm。另五个区间在两次计算中均含零。clock 入口信任
配套的 continuum 输出。此新输入已经使用，合成结果未证明连续体
10 nm 精度或设备实测性能。

### One microsecond on the last gate / 末窗偏移一微秒

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_cross_clock
```

Reuse the fourth pulse and the same two Ritz spaces. The command shifts
the opening and closing of the **last gate only**, each by one of
(−50,−10,−1,0,1,10,50) µs. Use --offsets-us for other samples. Include
the nominal gate. Project the integrated sensor state by matrix
propagation and recompute each duration. The homogeneous sensor
memory cancels because both spatial predictions use the same gate.

| Shift opening / 开窗 µs | Shift closing / 闭窗 µs | Norm / 范数 nm | ≤10 nm |
|---:|---:|---:|---|
| −1 | −1 | 9.998039 | yes / 是 |
| −1 | 0 | 10.000207 | no / 否 |
| 0 | −1 | 9.999130 | yes / 是 |
| 0 | 0 | 10.001298 | no / 否 |
| +1 | +1 | 10.004557 | no / 否 |

Of the 49 sampled comparisons 22 meet the threshold. This count
describes the grid alone. A one-microsecond advance of the closing
edge changes the finite comparison. This has no effect on the
registered failure, and does not imply a sign change of the actual
continuum displacement. The nominal matrix and residue norms differ
by less than 1e−18 m in this run.

复用第四轮脉冲和两套 Ritz 空间，仅改变末窗开闭时刻，各自取上列
七个偏移值。矩阵推进求示值积分并按每次实际窗宽重算。两空间预测
使用同一窗口，初始示值的齐次项抵消。用 --offsets-us 可另取偏移，
保留原窗。49 个采样中 22 个满足门槛，此比例仅描述该网格。仅把闭窗
提前一微秒就能改变有限离散比较结果。保留原预登记失败，未推断实际
连续体位移翻转。本次标称范数与留数法相差小于 1e−18 m。

### Continuous edge margin / 连续边界余量

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_cross_margin
```

Keep the last finite comparison. Let N be the two-axis area difference
and w the duration. Project onto the unit vector n along the nominal
difference. Positive n·N−Lw proves the norm exceeds L=10 nm. Moving
one edge by h changes this margin by ±[n·(F(t+h)−F(t))−Lh], where F
is a primitive of the filtered displacement difference. The minus sign
is for opening. Simultaneous changes add exactly.

Interpolate each scalar increment at shifts −1, −0.5, 0, +1 µs by
a cubic. On |h|≤r bound each monomial by its absolute coefficient
times the corresponding power of r, in the scaled time variable.
For the interpolation error use J times the product of r+|h_i| at
the four nodes divided by 24, with units converted consistently.
For a modal drive starting at zero the displacement acceleration
solves the same oscillator with impulses at changes of drive slope,
including the initial slope. Its velocity is bounded by the sum of
absolute slope jumps by mechanical energy decay. A zero-state lag
preserves this bound because the initial displacement acceleration
is zero. Sum the two spaces with absolute output and direction
weights to obtain J bounding the fourth derivative of n·F.
The identical initial sensor response cancels.

沿用末窗有限空间比较。两轴面积差 N，窗宽 w，标称差的单位方向 n。
若 n·N−Lw 为正，范数就超过 L=10 nm。开窗、闭窗各自偏移 h 对余量的
贡献为 ∓[n·(F(t+h)−F(t))−Lh]，F 为滤后位移差的原函数。两项直接相加。

在 −1、−0.5、0、+1 µs 四点对每项作三次插值。在 |h|≤r 上按单项式
绝对值求和，并计入四阶导数界 J 乘各 r+|h_i| 之积再除 24 的余量。
激励初值为零时，位移加速度满足同一振子方程，激励斜率跳变及初始
斜率给出脉冲。由能量衰减，其速度受斜率跳变绝对值之和控制。初始
加速度为零，零状态滞后保持该界。两空间按读出和方向绝对权重求和
得到 n·F 四阶导数界。相同初始示值响应抵消。

For Python 3.12.14, NumPy 2.6.0, SciPy 1.18.1 and mpmath 1.4.1, the
nominal margin is approximately 1.947e−14 m s. At r=398 ns its lower
bound is 1.178e−17 m s after including 6.468e−22 m s of interpolation
allowance. Thus the 10 nm test still fails throughout that square of
independent shifts in the fixed modal calculation, assuming exact
arithmetic. Advancing both edges by 399 ns gives a direct value of
9.999997618 nm. These numbers exclude errors in assembling the Ritz
spaces, evaluating exponentials and computing eigenvectors. Smaller
brackets can be sensitive to the dependency stack.

上述依赖组合下标称余量约 1.947e−14 m s。r=398 ns 时计入
6.468e−22 m s 插值余量后下界为 1.178e−17 m s。在固定模态计算与精确
运算假设下，整个独立偏移方框内仍超过 10 nm。同时提前 399 ns 的
直接计算结果为 9.999997618 nm。未计 Ritz 组装、矩阵指数及特征向量
误差。继续缩小范围时需检查依赖变化。

### Separate the modal solve from propagation / 分离模态求解和时间推进

Use new NPZ paths. A here is Python 3.12.14, NumPy 2.6.0, SciPy
1.18.1 and mpmath 1.4.1. C is Python 3.13.5, NumPy 2.2.4, SciPy
1.15.3 and mpmath 1.3.0. Run from the same source directory.
Set A and C to paths to the respective interpreters.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.
"$A" -Werror -m benchmarks.base_probe_cross_replay --write ../modal-a.npz
"$A" -Werror -m benchmarks.base_probe_cross_replay --read ../modal-a.npz
"$C" -Werror -m benchmarks.base_probe_cross_replay --read ../modal-a.npz
"$C" -Werror -m benchmarks.base_probe_cross_margin --radii-ns 398 398.2 398.3 398.4 399
```

Use a trusted archive from this calculation. It stores squared frequencies,
patch projections, modal force histories, damping, knots and lag. The
input_sha256 covers array names, shapes, data types and C-order bytes.
The edge times remain visible in each result. A positive advance moves
both edges earlier. The archive bypasses spatial assembly, the eigensolve,
load and observation projections and damping construction.

A、C 环境如上，令两个变量分别为解释器路径。在同一源码目录运行，
写入新文件，只读取可信的本算例档案。归档角频率平方、测区投影、
模态力、阻尼、时间节点和滞后。input_sha256 包含各数组名、形状、
类型及按 C 顺序排列的字节。各结果另列实际窗时刻，正值表示两端
同时提前。回放时跳过空间组装、本征求解、载荷和观测投影及阻尼构造。

For a 398.3 ns advance, on this machine the comparison changes side.

| Modal input / 模态输入 | Propagation / 推进 | Norm / 范数 nm | ≤10 nm |
|---|---|---:|---|
| A | A | 9.999999898954341 | yes / 是 |
| C | C | 10.000000196071683 | no / 否 |
| A | C | 9.999999898825395 | yes / 是 |

The A input hash was
`e72dfd0c6c6bc6dab044c5d2358ec24f85593b599ef130d43e7c755ecdb7b5ab`.
Replaying A on A reproduced the JSON byte for byte. For frozen A
input the C−A norm difference was −1.29e−19 m, compared with
+2.97e−16 m for the two independent stacks. Changing the input to
the time solver matters here. This comparison alone cannot separate
assembly, eigensolver and projection effects. Both stacks miss at
398 ns and meet at 399 ns. The nominal registered failure stands.

本机在同时提前 398.3 ns 时出现判定变化。A 的输入摘要如上，
A 回放 A 的 JSON 逐字节相同。冻结 A 的输入只换 C 推进时，
范数差 C−A 为 −1.29e−19 m，两套环境各自完整计算时约为
+2.97e−16 m。可确认时间推进之前的输入变化影响判断，未单独区分
组装、特征求解及投影误差。两栈在 398 ns 时均越限，399 ns 时均
达标。保留标称预登记失败。

### Reproject a frozen eigenbasis / 固定特征基后重新投影

With the same interpreters above, reserve about 65 MiB per full archive.
Use matching trusted archives and compare system_sha256 and
eigenpairs_sha256 before interpreting any propagation differences.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.
"$A" -Werror -m benchmarks.base_probe_basis_replay --write ../basis-a.npz
"$A" -Werror -m benchmarks.base_probe_basis_replay --read ../basis-a.npz
"$C" -Werror -m benchmarks.base_probe_basis_replay --read ../basis-a.npz
"$C" -Werror -m benchmarks.base_probe_basis_replay --write ../basis-c.npz
"$A" -Werror -m benchmarks.base_probe_basis_replay --read ../basis-c.npz
```

In this control each environment assembles both Ritz systems afresh.
The archives retain all eigenvalues and eigenvectors, including the
higher p5 modes, to preserve projection dimensions. Recompute the readout
and force projections, damping, and propagation. The mass, stiffness,
load and patch arrays have identical hashes across A and C at both
degrees. With A eigenpairs, the two projected readouts and two force
arrays change hashes in C. Those changes leave the 398.3 ns test passing.
Replaying A eigenpairs on A produced byte-identical JSON.

同上指定解释器，每份完整档案约 65 MiB。仅用可信配套档案，并核对
系统与特征对摘要。各环境都重新组装两套 Ritz 系统。档案保存全部特征
值和特征向量，包括 p5 高阶模态，以保持投影维数。投影、阻尼和时间
推进重算。两阶质量、刚度、载荷、测区数组摘要在 A 和 C 中一致。
固定 A 特征对，C 的两套测区投影和两套模态力摘要变化，398.3 ns 时
仍达标。A 回放 A 特征对得到逐字节相同的 JSON。

| Eigenpairs / 特征对 | Projection and propagation / 投影与推进 | 398.3 ns norm / 范数 nm | ≤10 nm |
|---|---|---:|---|
| A | A | 9.999999898954 | yes / 是 |
| A | C | 9.999999898931 | yes / 是 |
| C | C | 10.000000196072 | no / 否 |
| C | A | 10.000000196012 | no / 否 |

On this input the decision tracks the supplied eigenpairs. This does
not identify the more accurate solve or bound roundoff. The archive
assumes corresponding modes belong to the specified model. Shape
checks cannot establish that correspondence.

该例的判定随所用特征对变化，不能据此确定哪次求解更准确，未约束
舍入误差。档案以对应模型为前提，仅凭维度检查不能确认这一点。

### Exchange ordered spectra / 交换有序频谱

Use the two archives above. Run both commands in A.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.
"$A" -Werror -m benchmarks.base_probe_spectrum_swap ../basis-a.npz ../basis-c.npz
"$A" -Werror -m benchmarks.base_probe_spectrum_swap ../basis-c.npz ../basis-a.npz
```

Keep the first archive's eigenvectors and all force and readout
projections fixed. Substitute the second archive's ordered squared
frequencies and recompute Rayleigh damping. Compare the norm at
398.3 ns in nm. The mixed columns are sensitivity calculations.
Pairing substituted eigenvalues with the original vectors need not
solve either generalized eigenproblem exactly.

| First / 首档 | Original / 原值 | Replace p5 / 换五阶 | Replace p7 / 换七阶 | Both / 同换 |
|---|---:|---:|---:|---:|
| A | 9.999999898954 | 9.999999956084 | 10.000000115675 | 10.000000172804 |
| C | 10.000000196012 | 10.000000138854 | 9.999999979296 | 9.999999922138 |

In either direction p7 alone changes the decision. Relative spectral
changes reach 5.18e−12 at p5 and 1.92e−11 at p7. No adjacent gap in
either sorted spectrum falls below or equals the sum of the observed
absolute shifts of the pair. This check cannot certify eigenvalue
accuracy, vector correspondence or continuum convergence.

用上方两档案，在 A 中计算。保持首档特征向量、载荷与读出投影，
换入第二档按大小排列的角频率平方，重算瑞利阻尼。表中为 398.3 ns
时的范数，单位 nm。混合列仅作敏感性分析，所配的向量与特征值不
保证精确满足任一广义特征问题。两个方向均是单换七阶就改变判断。
五阶、七阶相对频谱变化分别约达 5.18e−12 和 1.92e−11。任一环境
各对相邻频谱间距都大于对应两项实际变化的绝对值之和。不能据此
保证特征值精度、向量对应关系或连续体收敛。

### First Ritz pair / 前两阶瑞利商

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=. "$A" -Werror -m benchmarks.base_probe_rayleigh ../basis-a.npz ../basis-c.npz
```

For the same archives swap just the first, second or both p7 squared
frequencies in order. A fourth diagnostic uses exact Rayleigh quotients
vᵀKv/vᵀMv of the first two vectors at **both** p5 and p7. The matrices
and vectors are the stored binary64 values. Scale each by a common
power of two to integers, sum the symmetric quadratic forms exactly,
and round the final ratios back to binary64 for propagation. Recompute
damping in each case. Keep the force and observation projections fixed.

| Vectors / 向量 | Original / 原值 | Swap first / 换一 | Swap second / 换二 | Swap both / 同换 | Quotients / 瑞利商 |
|---|---:|---:|---:|---:|---:|
| A | 9.999999899 | 10.000000114 | 9.999999908 | 10.000000122 | 9.999999924 |
| C | 10.000000196 | 9.999999981 | 10.000000187 | 9.999999972 | 9.999999941 |

Values are in nm for a common 398.3 ns advance on the last gate.
Only the first of the two p7 exchanges is needed to reverse each
decision. For the first p7 mode the quotient minus stored squared
frequency is +3.004e−9 and +9.540e−8 per second squared respectively.
The two exact quotients differ by less than 2.1e−15 in those units.
The quotient trials agree on the threshold side at this shift and
both still fail at zero shift. Neither exact quadratic forms nor
agreement bound the error in the eigenvectors or prove the true side
of such a close comparison.

沿用上述档案，只按顺序交换 p7 第一、第二或前两项角频率平方。另在
p5 和 p7 均对前两个向量计算精确瑞利商 vᵀKv/vᵀMv。把各双精度矩阵
和向量按二的整数次幂放大成整数，利用对称性精确求二次型，最终比值
转回双精度推进。每次重算阻尼，固定载荷与读出投影。

表中是末窗同时提前 398.3 ns 的范数，单位 nm。两个方向单换 p7 首项
均足以改变判定。p7 首项瑞利商减原角频率平方分别为 +3.004e−9 和
+9.540e−8 s⁻²，两个精确商的差小于 2.1e−15 s⁻²。瑞利商方案在该偏移
下均达标，标称原窗仍均失败。精确二次型与判定一致不能给出向量误差界，
也不能证明近门槛比较的真实一侧。

### Is the first pair isolated? / 前两根能隔离吗？

Use the A and C archives from the basis replay above. This is a post-score
check of the **binary64 patch matrices assembled on A**, with the archived
columns as trial vectors. It does not depend on the archived eigenvalues.

沿用上方 A、C 特征基档案。此次事后检查固定 A 组装的双精度有限维矩阵，
只用档案的向量，忽略原报特征值。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
"$A" -Werror -m benchmarks.base_probe_gap ../basis-a.npz
"$A" -Werror -m benchmarks.base_probe_gap ../basis-c.npz
"$A" -Werror -m unittest test_base_probe_gap test_base_probe_rayleigh
```

1. Delete the first y and z coordinates and check a factor L of
   K−6000 M−I on this subspace in SI units. Assume ordinary binary64
   round-to-nearest dot products (at most 8192 roundings per path, no
   overflow, gradual underflow). With n≤4096, γ₈₁₉₂<10⁻¹². The computed
   LLᵀ diagonal ≤10⁸ implies each exact row squared norm <1.001×10⁸,
   hence each product entry has error <1.01×10⁻⁴ by Cauchy. Under the
   checked input scales, formation of the target and the final subtraction
   cost <10⁻⁶ per entry combined. Require observed discrepancy ≤10⁻⁶.
   Thus the spectral error is <4096×0.000104<1. Restoring I gives positive
   definiteness, so λ₃>6000 s⁻² by min-max. Cholesky success alone would
   not suffice.
2. For each vector x compute the exact Rayleigh quotient q and bound
   r=‖Kx−qMx‖_{M⁻¹}/‖x‖_M. Use rational tridiagonal elimination along
   each axial mass chain with positive pivots. Round squared contributions
   upward to multiples of 2⁻²⁶⁰ and roots upward to multiples of 2⁻¹³⁰.
   Expansion in exact mass-normalized modes puts an eigenvalue within r.
   Require two disjoint intervals below 6000. The interval separation g
   bounds the first gap from below. The sine of each angle is at most
   s=min(1,r/min(g,6000−q)). Since the Rayleigh residual is orthogonal
   to x, removing the target eigenvector leaves an inner product of size
   at most rs, giving |λ−q|≤rs/(1−s²) for s<1.
3. For the pair, bound the squared sine of the largest principal angle
   by Σ(r/(6000−q))² divided by 1−|c|, where c is the mass correlation
   of the trial columns. The numerator bounds squared leakage outside the
   exact pair, the denominator is the least normalized Gram eigenvalue.
   In mass-scaled coordinates the sine equals the norm of the difference
   of orthogonal projectors. Multiply by both dual norms for a bound on
   each dimensionless read/load coefficient, with rows and columns y,z.
   This uses an orthogonal projector on the trial span, including Gram
   correction. It excludes errors in forming raw modal sums, unequal time
   weights, other modes, and continuum approximation.

1. 在 SI 单位下去掉 y、z 各自首坐标，对 K−6000 M−I 检查因子。假设
   双精度最近舍入普通点积，每路径最多 8192 次舍入、无溢出、渐进下溢。
   按上列规模与对角检查，乘积逐项误差小于 1.01×10⁻⁴，构造与相减
   合计小于 10⁻⁶。实算差也限 10⁻⁶，故谱范数误差小于一。加回单位阵
   得该余维二子空间正定，从而第三根大于 6000 s⁻²。
2. 对每列精确求瑞利商，沿轴向质量链作有理三对角消元，逐主元检查
   正性。平方贡献和开根按上列精度向上取整。以质量逆残差除质量范数
   得半径 r。两个区间必须不交且低于第三根下界。精确模态展开给出
   区间间距下界和单根夹角正弦界 s，残差正交再把根误差缩至 rs/(1−s²)。
3. 双根整体只看泄漏到第三根及以上的部分，以归一化 Gram 最小特征值
   1−|c| 控制列组合，最大主角正弦等于质量坐标下的正交投影差范数。
   乘读出与载荷的质量逆范数给出无量纲投影系数绝对误差，行列均为
   y、z。试探子空间采用含 Gram 校正的正交投影，未包括直接累加误差、
   各根时间权重差、其余模态及连续体误差。

| Trial 试探 | max r (s⁻²) ≤ | g (s⁻²) ≥ | max single sine 单根 ≤ | Pair sine 整组 ≤ | Pair coefficient error 整组系数误差 ≤ |
|---|---:|---:|---:|---:|---:|
| A p5 | 8.22e−8 | .0259235 | 3.17e−6 | 9.70e−11 | 3.91e−9 |
| C p5 | 1.75e−7 | .0259233 | 6.73e−6 | 2.02e−10 | 8.13e−9 |
| A p7 | 3.43e−7 | .0266446 | 1.29e−5 | 3.80e−10 | 2.40e−8 |
| C p7 | 7.01e−7 | .0266439 | 2.63e−5 | 8.17e−10 | 5.15e−8 |

At p7 the A first eigenvalue interval is [4827.281279387219,
4827.281279387229] s⁻². This excludes both originally reported first
values. The 398.3 ns comparison remains unresolved.

p7 的 A 首根区间如上，已排除两档原报首值。398.3 ns 的近门槛判断仍未决。

### Two different time weights / 两根不同时间权重

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
"$A" -Werror -m benchmarks.base_probe_pair_time ../basis-a.npz
"$A" -Werror -m benchmarks.base_probe_pair_time ../basis-c.npz
"$A" -Werror -m unittest test_base_probe_pair_time test_base_probe_gap
```

For the used fourth pulse, recheck the previous third-root floor at
20000 s⁻² on both finite A systems with the same error budget. Retain
binary64 gate edges, drive, knots and lag, exact damping 20+λ/10000 and
zero initial displacement and velocity. Initial sensor terms cancel.
For each input/output pair write the first two terms as
W₁(P₁+P₂)+(W₂−W₁)P₂. W is the filtered gate mean under that signed
base input and P the projected coefficient. Use the exact two-column
Gram inverse for the common term and a normalized second vector for
the difference. Thus only the small weight difference multiplies the
larger single-vector error.

For each eigenvalue interval midpoint, split at drive knots and edges.
Carry displacement, velocity/100, sensor, 100 times its integral,
force/10000 and slope/10⁶. The step matrix times duration has infinity
norm ≤4. Use 60 Taylor terms after the identity, truncating each to a
multiple of 2⁻¹⁸⁰. Propagate the prior error, the 60 rounding allowances
and the initial norm times 4⁶¹/61! with factor 55>exp(4). Clear only
the integral at opening. For eigenvalue perturbation δ, the displacement
difference solves an oscillator driven by −δ(q+q′/10000). Passive energy
gives unit impulse velocity ≤1 in magnitude and displacement ≤t. For
input magnitude ≤1 and closing time t, the weight change is at most
|δ|(t²/2)(t²/2+t/10000), including the contractive lag and mean.
Independent 90-digit residues check the rational time calculation.

第四次已用合成脉冲，固定 A 两套矩阵，沿用上节误差预算，另验第三根下界
20000 s⁻²。保留双精度窗边、驱动、结点和滞后，阻尼用 20+λ/10000，
初始静止，共同传感器初值相消。逐输入输出将双根贡献写成上式，W 为
带符号基座输入的滤波窗均值，P 为投影系数。共项用双列精确 Gram 逆，
差项用归一第二列，单根较大误差仅乘权重差。

在根区间中点按驱动和快门分段，状态依次为位移、速度除百、滤波值、
积分乘百、力除万及斜率除百万。步长乘矩阵无穷范数不超过四，单位项后
再取六十项 Taylor 级数，每项截到 2⁻¹⁸⁰ 的整数倍。上段误差、六十次
舍入及首态范数乘 4⁶¹/61! 之和放大 55 倍。开窗仅清积分。用单位冲激
速度不超过一、位移不超过时间，及绝对值不超过一的输入，按上式估算
根偏移造成的权重变化。另以 90 位留数复核。

| Basis 基 | Advance 提前 ns | Mixed norm 混合范数 nm | Pair allowance 双根上界 pm | Conditional margin 条件余量下界 pm |
|---|---:|---:|---:|---:|
| A | 0 | 10.001297864 | .271 | +1.027 |
| C | 0 | 10.001297881 | .588 | +.710 |
| A | 398.3 | 9.999999924 | .271 | −.271 |
| C | 398.3 | 9.999999941 | .588 | −.588 |

Freeze modes 3–172 at p5 and 3–2688 at p7 at their floating replay
values. The table combines those values with the corrected pair. In
the nominal A row a remaining vector error below 1.027 pm would still
leave a failure. That bound on the rest is **not established**. At
398.3 ns even the pair allowance overlaps the threshold.

固定 p5 第 3–172 根、p7 第 3–2688 根的浮点回放值，加上校正双根。
标称 A 行若其余合成向量误差小于 1.027 pm 则仍超限。尚未证得其余
误差满足此限。提前 398.3 ns 时仅双根误差范围就已覆盖门槛。

### Full modal defect at the cut / 截断点全谱残差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
"$A" -Werror -m benchmarks.base_probe_rest ../basis-a.npz
"$A" -Werror -m benchmarks.base_probe_rest ../basis-c.npz
"$A" -Werror -m unittest test_base_probe_rest test_base_probe_pair_time test_base_probe_gap
```

Use both archives as trial solutions on A's stored-precision matrices.
Target the **exact first 172 modes at p5 versus all p7 modes** at the
same fourth-pulse inputs as above. Recompute from scratch here, without
adding the previous pair allowance. Use the original squared frequencies
λ and computed modal load knots g. Integrate each trial oscillator under
linear ramps, lag and mean via distinct pole residues with 35-decimal
mpmath intervals. Use the exact damping law 20+λ/10000. No step
discretization. Assume outward interval operations (including elementary
functions), normal round-to-nearest dot arithmetic without overflow, gradual
underflow and at least 64 significant bits for extended operations. This
is a numerical enclosure conditional on these assumptions.

1. Let X=M^(1/2)V and A=M^(−1/2)KM^(−1/2). For each column form
   zᵢ ≥ ‖AXᵢ−λᵢXᵢ‖ by applying the dual mass norm to KVᵢ−λᵢMVᵢ.
   Verify M≥10⁻⁶I with shifted rational pivots. Check a bidiagonal
   factor L along the chains to 10⁻¹⁴ per entry in LLᵀ, so
   LLᵀ≤(1+10⁻⁷)M. Bound the dual norm by 1.000001 times the norm
   of the forward solve plus its absolute input error envelope, and
   1001 times the norm of the checked back residual. For sparse dots
   of length d≤4096 use (d+1)1.2×10⁻¹⁹ times the absolute product
   plus 10⁻³⁰⁰, covering γ₂d. The forward error envelope uses positive
   sums and divisions by the diagonal. The 1.000001 factor also covers
   rounding along the chains and norm reductions.
2. Check max entry of XᵀX−I below 10⁻⁶ numerically. For n≤2688 the
   two binary64 products add <10⁻⁴ in Frobenius norm by
   (2γ₂ₙ+γ₂ₙ²)‖V‖²_F ‖|M|‖₂ with measured factors below 3×10⁶ and 10.
   Thus σmin(X)>0.5. Require ‖z‖₂<0.1. For any cut j the projection
   of the first j columns onto eigenvalues above λⱼ+1 has norm <0.1
   by residual expansion. The complementary projection must have rank j.
   Applying the reversed argument gives every ordered eigenvalue within
   1 s⁻², in particular A≥4000I. At the selected cut, divide each zᵢ
   by the distance to the nearest opposite-side interval. The resulting
   wrong-side column bounds times |gᵢ| sum to the leakage allowance.
   Add the dual norm of the full load defect F−MVg. Both terms use the
   largest knot value by convexity.
3. A residual column multiplies qᵢ+qᵢ′/10000. Decompose each ramp into
   steps of total variation |Δgᵢ|. At age t a unit step gives displacement
   ≤min(t²/2,2/λᵢ) and speed ≤min(t,1/√λᵢ) from passive impulse and static
   step energies. Integrate these bounds from each ramp start to 28 ms
   and sum with zᵢ. Zero initial error and passive energy then bound
   displacement in stiffness norm by this impulse plus 28 ms times the
   load allowances. Lag and averaging do not increase the bound. Check
   read compliance ‖l‖_{K⁻¹}<0.02 via Kh≈l, using ‖h‖_K plus the dual
   mass residual divided by 63. Use 0.02001 per axis for slack in
   nonnegative sums. Combine the two axis boxes with rational arithmetic.

仍用第四次已读输入，目标为 A 双精度矩阵精确的 p5 前 172 根相对 p7
全谱。两份档案仅作试探解，原角频率平方及计算载荷结点重新独立推进，
不叠加上节双根余量。按不同极点留数和 35 位 mpmath 区间计算线性斜坡、
滞后、曝光。阻尼律同上。条件为区间初等运算向外覆盖，点积普通最近
舍入、无溢出、渐进下溢，扩展运算至少 64 位有效二进制数字。

1. 沿质量链有理消元验证 M≥10⁻⁶I。验双对角因子逐项残差后，以前代解、
   输入误差绝对包络及回代残差控制质量逆范数。稀疏点积和三项安全余量
   如上。逐模态得质量坐标下残差上界 zᵢ。
2. 质量 Gram 误差保证全基最小奇异值大于一半，残差合范数小于 0.1。
   将前 j 列投至高于第 j 个原值加一的谱空间，其范数不足 0.1，故补投影
   秩为 j。反向同理，每根与原值相差不超过 1 s⁻²。按到截断点对侧区间
   的距离约束各列泄漏，乘载荷绝对值求和，再加全谱载荷缺失，取最大结点。
3. 逐段按总变差叠加单位阶跃，积分上列位移与速度界至 28 ms。模态残差、
   泄漏和缺失载荷的总冲量控制刚度范数误差。滞后和求均值不放大。按
   静力解与残差检查测区柔度，每轴采用 0.02001 留舍入余量。最终以有理数
   合并两轴范围。

| Trial 试探 | Per axis p5 / p7 每轴上界 pm | Nominal norm 标称范数 nm | 398.3 ns early 提前 nm |
|---|---:|---:|---:|
| A | .02611 / .10278 | [10.001118, 10.001478] | [9.999820, 10.000180] |
| C | .05198 / .21107 | [10.000932, 10.001665] | [9.999634, 10.000367] |

Both nominal intervals lie above 10 nm. In the A row, modes after the
first pair contribute at most .00580 and .02604 pm per axis respectively
to the modal equation allowances. Cut leakage costs under .00019 pm.
The shifted case remains unresolved. Neither replay covers assembly
roundoff relative to ideal material integrals, continuum error, or an
independent experiment.

两档均支持固定矩阵标称超限。A 档后续根的方程残差每轴分别至多
.00580、.02604 pm，截断泄漏不足 .00019 pm。提前后仍未决。未覆盖
矩阵相对理想积分的组装舍入、连续体误差或独立实验。

### Rational assembly and both gates / 有理组装与两种窗位

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
"$A" -Werror -m benchmarks.base_probe_assembly_box ../basis-a.npz
"$A" -Werror -m benchmarks.base_probe_rest ../basis-a.npz --assembly
"$A" -Werror -m benchmarks.base_probe_rest ../basis-c.npz --assembly
"$A" -Werror -m unittest test_base_probe_assembly_box test_base_probe_rest test_base_probe_pair_time test_base_probe_gap
```

Rebuild the same finite spaces using shifted Legendre polynomials in
monomial coordinates on [0,1]. For degree n the coefficient of uʲ is
(−1)ⁿ⁻ʲ C(n,j) C(n+j,j). Sum adjacent degrees along x for the clamp.
Integrate products exactly with ∫uᵏ = 1/(k+1) and include a length
factor for volume and inverse lengths for derivatives. Clear denominators
on each axis before tensor assembly. Use lengths 1/5, 1/10, 1/10 m,
density 1200 kg/m³, Lamé parameters 480000 Pa, added zz stiffness
480 Pa along exact +z, and patch means on normalized transverse intervals
[7/10,9/10] and [1/2,7/10]. The load coefficient per driven axis is
12/5 kg. The first command holds trial vectors fixed and evaluates
both Rayleigh quotients as rational numbers before differencing.

With `--assembly`, include absolute entrywise differences between these
integrals and the assembled binary64 arrays, even at ideal zeros. Add
|ΔK||V|+|ΔM||V|Λ to the residual allowance, propagate the mass and
body-load changes through the load defect, and include the read changes
both in compliance and in the trial projection. The mass perturbation
row sum is below 5×10⁻¹⁵ kg, covered by the shifted pivot and LLᵀ
margins above. Its Gram contribution is below 1.6×10⁻⁸ by the same
Frobenius estimate. The resulting intervals cover both assemblies under
the previous arithmetic assumptions. Timing, drive and lag stay fixed.

在 [0,1] 上按上列单项式系数重建平移勒让德基，轴向相邻阶相加满足
夹持。单项式乘积以有理数积分，按长度与导数缩放。逐轴清分母再作张量
组装。尺寸、密度、拉梅参数和测区如上，附加 480 Pa 沿精确 +z，
各驱动轴的载荷系数为 12/5 kg。首条命令固定试探向量，精确计算两种
组装的有理瑞利商再求差。

加 `--assembly` 后逐项计入有理积分与双精度输入的绝对差，含理想零项。
模态残差加入上述矩阵扰动项。载荷缺失计入质量及体力变化，柔度和试探
投影均计入读出变化。质量扰动行和小于 5×10⁻¹⁵ kg，落在移位主元和
因子误差余量内。对 Gram 的影响小于 1.6×10⁻⁸。仍用上节运算假设，
固定时钟、驱动和滞后，区间覆盖两套组装。

For A's first p7 column, rational minus stored-matrix Rayleigh quotient
is +2.557×10⁻¹³ s⁻². The stored-matrix quotient minus the originally
reported value is +3.004×10⁻⁹ s⁻². The first difference holds the
vector fixed, so it cannot stand in for a full response change.

A 的 p7 首列固定时，有理积分减原组装的瑞利商为 +2.557×10⁻¹³ s⁻²，
原组装瑞利商减求解器原报值为 +3.004×10⁻⁹ s⁻²。首项固定向量的差不能
替代完整响应变化。

| Trial 试探 | Per axis p5 / p7 每轴上界 pm | Nominal norm 标称范数 nm | 398.3 ns early 提前 nm |
|---|---:|---:|---:|
| A | .02621 / .10302 | [10.0011180, 10.0014777] | [9.9998201, 10.0001797] |
| C | .05209 / .21131 | [10.0009316, 10.0016646] | [9.9996337, 10.0003667] |

Thus both finite assemblies still fail at nominal timing. The shifted
decision and continuum error remain open. The small change in interval
width measures the allowance, not the true displacement change.

两种有限维组装在标称时钟下仍超限。提前后的判定及连续体误差仍未决。
区间宽度的小幅变化反映误差余量，无法据此推断真实位移变化。

### Axial echoes at a free end / 自由端轴向回波

[Fifth synthetic protocol fixed before solving · 第五组合成留出预登记](https://github.com/JunLin615/os-physics/issues/94#issuecomment-8216729295)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.base_probe_wave
python -Werror -m benchmarks.base_probe_wave --emit 12 | os-physics --analysis base_history - --fields relative_probes/side/candidates/0/predicted_m
python -Werror -m unittest test_base_probe_wave
```

Take a 0.2 × 0.1 × 0.1 m bar clamped to a moving base at x=0 and
otherwise free. Set E=1.92 MPa, ρ=1200 kg/m³, ν=0 and damping zero.
From rest, interpolate x accelerations (0,.6,−.8,0,.3,0,0) m/s² at
(0,1,4,7,9,12,40) ms. At (.2,.073,.056) m filter relative x displacement
with a continuous 1.7 ms lag starting at −23 nm.

Zero Poisson ratio makes uniform axial waves an exact 3D solution.
For one-way travel T=5 ms and causal base displacement B, the relative
tip is −B(t)+2Σ(−1)ʲB(t−(2j+1)T), j≥0. Free reflections double the
incident displacement and the driven end reverses returning waves.
An acceleration slope jump contributes its magnitude with sign times
s³/6 to B at age s>0. Integrate the filtered cubic analytically at
50 decimal digits and difference the resulting primitive at each gate.

Independently use fixed-free sines with θ=(j+½)π, frequency ω=θ/T
in rad/s and signed tip forcing coefficient −2(−1)ʲ/θ. The response
to a unit ramp is (s−sin(ωs)/ω)/ω². A unit step is bounded by 2/ω².
Total acceleration variation V=3.4 m/s² thus bounds the absolute tail
after N terms by 2VT²/(π³N²), using convex midpoint integration of
x⁻³ from N to infinity. Lag and averaging preserve the bound. At
N=8192 the analytic tail is below 8.18e−14 m and the computed difference
below 5e−19 m. This check excludes a floating-point error bound.

长方杆尺寸、参数和激励如上，x=0 固定于运动基座，其余面自由。静止起步，
在指定点对相对 x 位移用初值 −23 nm 的一阶探头连续滤波。零泊松比允许
截面均匀轴向波精确满足三维方程。基座位移 B 由加速度斜率跳变量乘
正龄期三次方除六叠加。按上式在自由端加倍、驱动端反号，扣除基座运动，
以 50 位十进制精度解析积分滤波后的三次项。另按固支自由正弦系求斜坡
响应，以阶跃峰值和输入总变差控制尾项。上列截断界不包括浮点误差。

| Window 窗 ms | Echo 回波 nm | Full P1 minus echo 全阶减回波 nm, n=6 / 12 / 24 | 48 minus full 截断减全阶 nm, n=6 / 12 / 24 |
|---|---:|---:|---:|
| 0–4 | −299.289 | −.028 / −.056 / −.022 | −.374 / +.861 / +.937 |
| 4–8 | −552.881 | −26.308 / −13.260 / −6.527 | +1.471 / −3.167 / −3.618 |
| 8–17 | +2658.343 | +70.190 / +32.910 / +15.666 | −.164 / +.525 / +.591 |
| 17–31 | −950.406 | +9.339 / −3.341 / −3.355 | −.059 / +.034 / +.090 |

With n×2×2 cells the registered n=12 full comparison **fails** the
10 nm limit in two windows. At n=24 window two passes in full but
fails with 48 modes. This input is spent. The exact comparison relies
on the axial symmetry and gives no bound for the fourth transverse
pulse or any measured instrument.

按 n×2×2 分格，预登记 n=12 全阶主检验第二、三窗均超过 10 nm，
**失败**。n=24 第二窗全阶通过，截至 48 阶后失败。输入已用，此轴向
对照不能约束第四次横向脉冲或真实设备。

### Section errors after the fifth pulse / 第五次脉冲的截面误差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.base_probe_wave_space --check
python -Werror -m unittest test_base_probe_wave test_base_probe_wave_space
```

Reuse the axial input. Restrict each transverse slice to a uniform x
translation. Check that the projected stiffness, consistent mass and
inertia loads agree with independently assembled line elements to
relative norm 1e−12. Retain the moving root column in the inertia
load. Release that restriction and average the free-end x displacement
over the equal-area triangles. The signed differences below telescope
to the point error. Use all modes with analytic filtered ramps. On
the original three grids these local readings agree with the installed
history calculation within 1e−18 m. This measures numerical agreement
with the same matrices.

沿用已读轴向输入。每一截面限为沿 x 整体平移后，对比投影刚度、
一致质量和惯性载荷与独立一维单元组装，相对范数误差检查至 1e−12。
惯性载荷保留运动根部列。解除限制后，在自由端按等面积三角形
对 x 位移积分求均值。下表各项带符号相加。全模态解析积分滤波
斜坡，三套原网格局部读数与同矩阵历程入口相差小于 1e−18 m。

| 8–17 ms, nm | Line − echo 一维减回波 | Mean − line 面均减一维 | Point − mean 点减面均 | Point − echo 点减回波 |
|---|---:|---:|---:|---:|
| 6×2×2 | +19.210 | −7.134 | +58.114 | +70.190 |
| 12×2×2 | +5.267 | −1.872 | +29.515 | +32.910 |
| 24×2×2 | +1.353 | −.487 | +14.800 | +15.666 |
| 12×2×2 mirrored yz 镜像 | +5.267 | −2.070 | +14.739 | +17.936 |
| 12×4×4 | +5.267 | −.737 | +15.343 | +19.874 |
| 12×4×4 mirrored yz 镜像 | +5.267 | −1.112 | +14.545 | +18.700 |

With mirrored yz connectivity at 12 axial cells, refining the section
from 2×2 to 4×4 moves the 4–8 ms point error from −7.897 to −11.465 nm.
The exact solution has no transverse variation. A good section mean
cannot validate a local reading. This post hoc comparison leaves the
registered failures in place.

沿 y、z 镜像剖分且轴向 12 格时，截面由 2×2 加密到 4×4，第二窗
点误差从 −7.897 变为 −11.465 nm。精确解没有横向变化。截面均值
接近不足以验证局部读数。此为事后对照，保留原预登记失败。

### Why can an axial input excite section variation? / 轴向输入为何激起截面变化？

Repeat the previous commands. Let P copy each line translation to a
slice and D distribute its force using the end triangle area weights.
With unchanged triangulation along x, PᵀD=I. A line displacement q
has uniform axial stress on each layer and zero lateral traction, so
KP=DK₁. Use lower index 1 for the line matrices. Write the signed
relative forcing as f a(t). For the difference between full motion
and Pq, the exact forcing on the 3D equations is

    (f−Df₁)a − (MP−DM₁)q″.

Use the same 3D matrices and sensor initialization with the diagnostic
load Df₁a. Subtract its indicated response from the original to obtain
the first contribution. Subtract the line response from the diagnostic
response for the second. This split depends on D.

Rebuild MP−DM₁ by counting paths in each extruded triangle. Rank its
three corners in transverse path order, reversing the relevant coordinates
on mirrored cells. A tetrahedron switches from lower x to upper x at
rank k=0,1,2. It has k+1 lower and 3−k upper nodes. Its consistent
mass row has unit entries plus one extra on the diagonal in units of
prism mass/60. Summing by end gives lower rows (9,6), (7,3), (4,1)
and upper rows (1,4), (3,7), (6,9). Subtract one third of each line
element row by using units of prism mass/180. Before dropping the
root column, the negative row sums give the load discrepancy. Adjacent
layers cancel it at interior slices. Check both arrays against the
assembled differences within 1e−12 kg in Euclidean or Frobenius norm.

沿用上节命令。P 把一维平移复制到截面，D 按端面三角形面积分配截面力。
每层轴向应力均匀，侧面无牵引，因此刚度满足上式。用同一三维矩阵和
传感器初值，另算诊断载荷 Df₁a。原读数减诊断读数给出载荷项，诊断
读数减一维读数给出相对质量项。该分解依赖 D。

逐三棱柱按横向路径排序，镜像格相应反向。在第 k 个角从低 x 转到高 x
的四面体含 k+1 个低端点、3−k 个高端点。质量矩阵以棱柱质量的 1/60
为单位，对角二、其余一。按端求和得上列六行，改用 1/180 为单位扣除
一维单元行的三分之一。删去根部列之前，负行和给出载荷差，在内部截面
相邻层的载荷差相消。与独立三维组装对比，向量和矩阵分别按二范数和
Frobenius 范数检查至 1e−12 kg。

| 12×2×2, nm | Load 载荷 | Relative mass 相对质量 | Line − echo 一维减回波 | Total 合计 |
|---|---:|---:|---:|---:|
| 0–4 ms | −8.934 | +8.896 | −.018 | −.056 |
| 4–8 ms | +21.896 | −33.860 | −1.296 | −13.260 |
| 8–17 ms | +5.154 | +22.489 | +5.267 | +32.910 |
| 17–31 ms | +5.410 | −15.955 | +7.204 | −3.341 |

The load difference norm is 0.0102062 kg. Replacing the load alone
would still leave +27.756 nm in the third gate. These comparisons
diagnose the chosen approximation. They do not imply an assembly bug.

载荷差范数为 0.0102062 kg。只替换载荷时第三窗仍有 +27.756 nm
误差。此为离散近似诊断，不能据此认定组装有误。

### Keep the triangles and change the volume basis / 保留三角形更换体基

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.base_probe_wave_prism
python -Werror -m unittest test_base_probe_wave_prism test_base_probe_wave_space
```

Reuse the fifth pulse with six-node prisms on the same nodes and trace
triangles. Multiply line shapes by transverse barycentric coordinates.
Two Gauss points along x and the three permutations of (⅔,⅙,⅙) with
equal weights on each triangle integrate both mass and elastic forms
exactly before roundoff. For ν=0 contract symmetric gradients with
factor E. Tensor integration now gives MP=DM₁ and f=Df₁ as well as
KP=DK₁. With rest initial conditions uniqueness gives u=Pq. Check
these three equalities by relative norms below 1e−12. Full 3D
readings differ from the line by less than 2e−18 m on these six grids.

沿用第五次脉冲、原节点和端面三角形，六节点棱柱取一维形函数乘三角形
重心坐标。x 向二点高斯，三角形取上述三点等权求积，忽略舍入可精确
积分质量和弹性项。零泊松比取对称梯度缩并乘 E。张量积分同时满足
上述三式，静止初值下由唯一性得 u=Pq。三项相对范数差均检查至 1e−12，
六组网格全阶三维与一维读数相差小于 2e−18 m。

| n×2×2, standard 标准 | Max absolute error, full 全阶 nm | 48 modes 截断 nm |
|---|---:|---:|
| 6 | 29.748 | 29.617 |
| 12 | 7.204 | 7.398 |
| 24 | 1.845 | 8.684 |

Mirroring yz at n=6 puts the cut inside a repeated cluster. Keep that
48-mode result unresolved. At n=12 the prism comparison meets 10 nm
post hoc. This is a benchmark alternative, with no change to installed
tetrahedra. The registered failure stands.

n=6 镜像 yz 后截断点拆开重根，保留 48 阶未决。n=12 棱柱事后对照
满足 10 nm。仅用于基准，未改变安装版四面体，原预登记失败保留。

### Transfer to short gates / 短窗迁移

[Sixth synthetic protocol before solving · 第六次合成预登记](https://github.com/JunLin615/os-physics/issues/94#issuecomment-8216974281)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.base_probe_wave_transfer
python -Werror -m benchmarks.base_probe_wave_transfer --emit | os-physics --analysis base_history - --fields relative_probes/side/candidates/0/predicted_m
python -Werror -m unittest test_base_probe_wave test_base_probe_wave_space test_base_probe_wave_prism test_base_probe_wave_transfer
```

Freeze the fifth axial bar, point and initial mechanical rest. Use new
accelerations (0,−.9,.4,.8,0,−.5,.2,0,0) m/s² at
(0,.75,1.5,3.25,5.75,8,10.5,16,40) ms. Initialize a continuous
.65 ms lag at +61 nm. Compare each prediction minus the free-end echo
in nm. The CLI emits the full tetrahedral comparator. Prism columns
use n×2×2 cells with all modes or the first 48.

固定第五次轴向杆、点位和机械静止初态，采用上列全新加速度和时间结点。
探头时间常数 .65 ms，初值 +61 nm，连续运行。各误差列为预测减自由端
回波，单位 nm。CLI 输出全阶四面体对照。棱柱按 n×2×2 分格，用全阶
或前 48 阶。

| ms | Echo 回波 | n=12 full 全阶 | 12 cut 截断 | 24 full 全阶 | 24 cut 截断 | 12 tetra 四面体 |
|---|---:|---:|---:|---:|---:|---:|
| 0–4.75 | +311.862 | −0.592 | −6.076 | −0.041 | −6.957 | +1.785 |
| 4.75–5.25 | −536.949 | +24.092 | +42.194 | +2.548 | +31.182 | +35.089 |
| 5.25–9.5 | −4382.096 | −11.450 | −13.062 | −2.593 | −3.895 | −35.518 |
| 9.5–14.5 | −1333.479 | +13.888 | +11.021 | +3.076 | +4.056 | −20.421 |
| 14.5–15.5 | +2247.206 | −104.943 | −95.407 | −21.290 | −46.900 | −79.261 |
| 15.5–24.5 | +1956.778 | +2.648 | +3.934 | −0.259 | +1.117 | +22.497 |
| 24.5–26 | −2315.440 | +122.527 | +107.666 | +40.026 | +37.244 | +32.053 |
| 26–36 | −1297.143 | −30.965 | −29.637 | −9.930 | −8.342 | −39.918 |

The 8192-mode sine discrepancy stays below 5.61e−18 m against a
1.154e−13 m tail allowance. Full prisms and the line agree within
9e−18 m against 1e−14 m required. The primary n=12 full prism
**fails** 10 nm in six gates. The n=24 full prism still fails in two.
The 48-mode cut changes the second decision at n=24. The new input
is consumed. This separable control excludes transverse excitation,
nonzero Poisson ratio and actual measurements.

8192 项正弦级数差小于 5.61e−18 m，尾项余量约 1.154e−13 m。全阶棱柱
与一维相差小于 9e−18 m，满足 1e−14 m 自检。12 格全阶棱柱主检验
**失败**，六窗超过 10 nm。24 格全阶仍有两窗超差，截至 48 阶另使
第二窗改变判定。此输入已用，未覆盖横向激励、非零泊松比或实测。

### Axial dispersion and a shorter gate / 轴向色散与缩短曝光

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.base_probe_wave_dispersion
python -Werror -m benchmarks.base_probe_wave_dispersion --n 48 --shift-us 50 --close-us -100
python -Werror -m unittest test_base_probe_wave_dispersion test_base_probe_wave_transfer
```

Reuse the sixth pulse. In the uniform consistent line system with n
cells, shape sin(iθ) at node i has θ=(j+½)π/n for j=0,…,n−1.
Let d=(2+cos θ)/3. The tridiagonal recurrence gives angular frequency
2n sin(θ/2)/(T√d). In units of one cell mass, the modal mass is nd/2
and the signed base load is −cot(θ/2)/2 by summing sines with half
weight at the tip. Multiply their ratio by (−1)ʲ for the signed
coefficient. Check against dense line eigenanalysis at 1,12,24,48
cells. Both calculations use the same time integration formula.

For gate seven, take the first n continuous modes, then substitute
discrete frequencies, then discrete coefficients. Each column below
gives the signed increment in that order, in nm. The first column
subtracts the exact echo. Here n counts line cells with **all** line
modes, distinct from a 48-mode cut of a 3D model.

沿用第六次输入。一致质量线性元有上述离散正弦模态。三对角递推给出
角频率。按单元质量归一，模态质量为 nd/2，基座载荷由端点半权求和
得 −cot(θ/2)/2，载荷除质量再乘端点振型给出系数。用 1、12、24、48
格稠密特征解核对，共用时间积分公式。第七窗先截取连续体前 n 阶减
回波，再依次替换角频率和系数，各列为有符号增量。n 表示一维格数，
保留一维全部模态，区别于三维截断到 48 阶。

| n | Cut 截断 | Frequency 频率 | Coefficient 系数 | Total 合计 |
|---|---:|---:|---:|---:|
| 12 | −.0055 | +115.3824 | +7.1501 | +122.5270 |
| 24 | <.0001 abs | +38.8546 | +1.1716 | +40.0261 |
| 48 | <.0001 abs | +9.6323 | +.1985 | +9.8308 |
| 96 | <.0001 abs | +2.4572 | +.0444 | +2.5016 |

At n=48 all nominal errors fall within 10 nm post hoc. Delay both
edges of gate seven by 50 µs and its error is +9.678 nm. Advance the
closing edge by an additional 100 µs and the error becomes +10.466 nm.
Adjacent gates share those edges. These sampled scenarios give no
continuous timing bound or new holdout.

48 格标称八窗事后均在 10 nm 内。第七窗双边同迟 50 µs 时误差
+9.678 nm，再将关窗提前 100 µs 则为 +10.466 nm。相邻窗共享移动
后的边缘。仅作离散情景检查，未证明连续时钟界，也没有新留出。

### Recheck the fourth pulse with larger stress spaces / 第四次脉冲的应力空间加密

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_cross_holdout continuum --stress-order 4 |
  python -Werror -m benchmarks.base_probe_cross_holdout clock
```

Keep the cubic trial, two steps/ms, lag, static fan and synthetic pulse
fixed. For each local time polynomial, use Airy and mixed potentials
with tensor indices 0 through 3. These give symmetric divergence-free
stresses with zero free traction. Scale each vector to primitive integer
coefficients. The numerical pseudoinverse only proposes coefficients.
After rounding them to rationals, reconstruct the correction C exactly.
For stress discrepancy S, subtract the positive part of
2〈S,C〉−〈C,C〉 using the isotropic compliance majorant and Legendre
weights, including 1/(2t+1) for time degree t. A poor proposal can lose
sharpness. The uncorrected stress is always available.

Without the flag the original second-order exact projection applies.
The nominal final y interval changes from [8.45,149.73] to approximately
[28.498,129.680] µm. With independent ±50 µs shifts it becomes
[24.956,133.949] µm. The other five signs remain unresolved. This
post hoc continuum check leaves the finite 10 nm comparison failed.

保持三阶位移试探、每毫秒两步、滞后、静力扇形应力及合成输入不变。
每个局部时间阶次使用各方向指标 0 至 3 的艾里及混合势，产生对称、
无散度且自由面零牵引的应力。逐个向量约为互素整数系数。数值伪逆
仅提议系数，转成有理数后精确重建修正 C。对原应力差 S 以上述
各向同性柔度上界和勒让德权重计算余功减少量，只扣除正值，包含
时间 t 阶的 1/(2t+1) 权重。默认仍用二阶精确投影。末窗 y 的标称
区间收窄至约 [28.498,129.680] µm，开闭窗独立偏移 ±50 µs 时约为
[24.956,133.949] µm。其余五项符号仍未决。此事后复核保留原有限
模型 10 nm 比较失败。

### Seventh pulse before the wavefront / 第七次脉冲的波前到达前观测

[Registered before solving · 求解前登记](https://github.com/JunLin615/os-physics/issues/94#issuecomment-8218308117)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_arrival
python -Werror -m benchmarks.base_probe_arrival --emit | os-physics --analysis base_history - --fields relative_probes/x/candidates/0/predicted_m,relative_probes/y/candidates/0/predicted_m
```

The 0.2 × 0.1 × 0.1 m isotropic solid starts at rest. The x=0 face
translates with the base. All other faces are free. Use E=1.92 MPa,
ν=0.25, density 1200 kg/m³ and zero damping. The fastest wave speed
is √((λ+2μ)/ρ), giving at least 4.56435 ms travel to (.2,.073,.056) m.
Up to 4.5 ms the tip stays at rest in inertial coordinates, so the
relative displacement is exactly minus the base translation. This
causality check works even with lateral contraction. It does not provide
a trajectory after arrival or with stiffness damping.

At (0,.4,1.1,2.2,3.7,5) ms interpolate x accelerations
(0,1.3,−.9,.7,0,0) and y (0,−.8,.6,1.2,0,0) in m/s². Lag each axis
by .18 ms with initial indications (−42,55) nm. Integrate the response
to each acceleration slope jump at 50 digits. Separately propagate the
integral, indication, base position, velocity, acceleration and jerk by
matrix exponentials. Maximum component difference was below 2e−21 m.

| Gate 窗 ms | 6 full 全阶 nm | 12 full 全阶 nm | 24 full 全阶 nm | 12 reduced 48 阶 nm |
|---|---:|---:|---:|---:|
| 0–1.2 | .00245 | .000015 | <.000001 | 5.192 |
| 1.2–2.9 | .521 | .489 | .194 | 11.473 |
| 2.9–3.8 | 16.883 | 3.686 | 2.089 | 25.691 |
| 3.8–4.2 | 106.409 | 33.449 | 18.608 | 44.552 |
| 4.2–4.5 | 151.335 | 70.068 | 32.137 | 43.391 |

These are Euclidean errors in the two indicated means. The primary
12 × 2 × 2 full tetrahedral model **fails** the 10 nm criterion twice.
In the last gate the signed errors are (−68.917,+12.647) nm. Doubling
the axial count still fails. Truncation reduces the final discrepancy
but increases four earlier ones. This synthetic observation is consumed.

合成长方体初始静止，仅 x=0 面随基座平移，其余自由。材料及尺寸如上。
无阻尼下纵波最快，到端面至少需 4.56435 ms。即使泊松比非零，4.5 ms
前端面在惯性系中仍静止，相对位移等于基座位移的相反数。该参照不适用
于刚度阻尼或到达后。按上列激励线性插值，两路各用 .18 ms 滞后，
初始示值 (−42,55) nm。50 位斜率跳变叠加积分与独立增广矩阵指数
逐分量差小于 2e−21 m。表列双轴示值均值误差二范数。主检验 12×2×2
格全阶四面体末两窗超过 10 nm，末窗有符号误差 (−68.917,+12.647) nm。
轴向加倍仍失败。截断虽减小末窗偏差，却增大前四窗偏差。此留出已用。

### Mass coupling before arrival / 波前到达前的质量耦合

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_arrival_mass --check
```

Reuse the seventh synthetic pulse. Keep the stiffness, two loads, tip
projection and filters. Blend consistent mass M with diagonal D from
the **full** row sums before eliminating the moving root. Translation
loads agree because both apply the same mass to rigid motion. With
free and root indices f,c, translation lift R and lumped fraction b,
the unfiltered absolute displacement at the free nodes starts with

    −[(1−b) M_ff + b D_ff]⁻¹ (1−b) M_fc R_c jerk t³ / 6.

This follows by adding rigid displacement to the relative solution
and matching the acceleration coefficient of t. For b=1 that term
vanishes. Stiffness forcing from root displacement then starts at
order t³ in acceleration at the first slice. Each further slice costs
at least two integrations since stiffness connects only neighbors and
the inverse mass is diagonal. The nth slice thus has no displacement
terms below degree 2n+3 on the first ramp. This does not imply zero
response on a finite interval.

| Axial cells 轴向格 | Consistent 一致 nm | Half 各半 nm | Diagonal 集中 nm |
|---|---:|---:|---:|
| 6 | 151.335 | 43.263 | 14.849 |
| 12 | 70.068 | 20.936 | 4.942 |
| 24 | 32.137 | 8.941 | 1.080 |

Final gate error norms only. The consistent modal series agrees with
base_history to within 1.2e−17 m over all gates. At 12 cells, x drive
alone induces +11.955 nm on y and y drive alone −5.137 nm on x in
the last gate, excluding sensor memory at initialization. With D these
terms fall to +0.634 and −0.340 nm. Tiny differences near the first
gate are sensitive to cancellation. This comparison uses already
consumed data and leaves the registered failure intact.

复用第七次脉冲，固定刚度、基座载荷、端面投影和滞后。消去根部前按
完整行和构造集中质量 D，与一致质量 M 按比例 b 混合，两者刚体平动
惯性载荷相同。将刚体位移加回，按加速度一次项匹配，得上式绝对
位移三次项。f、c 为自由和根部指标，R 为平动矩阵，jerk 是初始加速度
斜率。完全集中时三次项消失，第一层受根部刚度作用始于加速度三次项，
且刚度仅连相邻层，逆质量对角。每向后传一层至少再积分两次。因此
首段第 n 层位移在 2n+3 次以下系数均为零，仍不能保证一段时间内为零。

表列末窗误差范数。一致质量级数与 base_history 各窗差小于 1.2e−17 m。
12 格时末窗仅 x 激励引起的 y 示值为 +11.955 nm，反向为 −5.137 nm，
均不含初始示值。集中后为 +0.634、−0.340 nm。首窗极小差值易受相消
影响。此为事后比较，原预登记失败保留。

### Continuous timing before arrival / 波前到达前的连续时钟范围

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for e in 50 64 65; do python -Werror -m benchmarks.base_probe_arrival_clock --edge-us "$e"; done
```

Each common two-axis exposure edge can move independently by e µs
within the history. Keep the seventh drive and lag initialization fixed.
Evaluate the integrated error at 129 points per edge by adding the
lagged base translation to the signed modal response. Identical initial
sensor terms cancel. For each input axis integrate the chord of the
absolute acceleration to obtain I. A bound on absolute velocity in
output j is Iⱼ + Σₖᵢ |Cⱼₖᵢ| Iᵢ, since each mode k has a cosine velocity
kernel and C is its read coefficient times its participation. The
positive lag preserves this bound.

Use the Euclidean length V of these bounds. Linear interpolation of
the integrated error on opening and closing cells of lengths h and k
costs at most V(h²+k²)/8 in area. Divide by the shortest allowed
duration. Before this allowance the interpolated mean is a convex
combination of the four corner means, with bilinear weights multiplied
by the corner durations and renormalized. Use distance to the component
box for the norm floor and maximum corner norm for the ceiling.
The ranges cover timing interpolation at fixed modal inputs. Floating
point and eigenpair errors are excluded.

| 12 cells, final gate / 12 格末窗 | Consistent 一致 nm | Half 各半 nm | Diagonal 集中 nm |
|---|---|---|---|
| ±50 µs | 64.24–75.68 | 18.60–23.28 | 3.98–6.09 |
| ±64 µs | 62.59–77.18 | 17.95–23.93 | 3.74–6.46 |

The final closing edge has 64.35465 µs margin. At ±65 µs the
stationary-tip check leaves the last gate unresolved. At ±64 µs the
consistent fourth gate is also above 28 nm. No later timing choice
in these ranges rescues the failed comparison.

两轴共用边界，各边在记录内独立移动。保留第七次激励及滞后初态。
每边取 129 点，对模态示值积分加上滞后基座位移积分，相同初值抵消。
以加速度绝对值节点连线积分 I 界定各轴冲量，利用模态速度余弦核
和正滞后得上列分量界及其二范数 V。开闭窗小格长 h、k 时，线性
插值面积余量至多 V(h²+k²)/8，再除以最短窗宽。插值均值为四角均值
按双线性权乘窗宽再归一的凸组合。以分量盒到原点距离和角点最大
范数作上下界。仅覆盖固定模态下的计时插值，不计浮点与特征对误差。
末窗余量约 64.35465 µs，±65 µs 时静止端面参照对末窗未决。±64 µs
时一致质量第四窗仍超过 28 nm，原失败保留。

### First reflected front / 首次反射波前

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for e in 65 105 106; do python -Werror -m benchmarks.base_probe_arrival_clock --front --edge-us "$e"; done
for n in 6 12 24; do python -Werror -m benchmarks.base_probe_arrival_clock --front --post --edge-us 5 --n "$n"; done
```

Extend the used seventh pulse comparison through normal incidence.
First solve in a laterally infinite slab. The longitudinal and transverse
displacements propagate separately at cₚ = √1920 and cₛ = √640 m/s.
At the traction-free end the reflected displacement has the same sign,
so the x displacement is twice the retarded x base translation. The
direct y front has yet to arrive. On the initial ramp, at age h after
arrival the absolute x displacement is 2 × 3250 h³/6 m. Apply the same
lag and subtract this integrated contribution from the preceding
error primitive. Add 3250 h² to the speed allowance at maximum age.

Why does this work on a finite section? The slab solution can violate
lateral traction only after x/cₚ at axial coordinate x. The correction
has homogeneous initial and end data. Across any plane with normal n,
the elastic energy flux satisfies |v·σn| ≤ cₚ times the sum of strain
and kinetic energy densities. Indeed the elastic quadratic form of
sym(v⊗n) is at most (λ+2μ)|v|², so elastic Cauchy–Schwarz followed by
2ab ≤ a²+b² gives this inequality. Integrating over a shrinking ball
at speed cₚ excludes influences outside the backward cone. The nearest
side is 27 mm away. By the triangle inequality no lateral correction
can reach the probe before √(.2²+.027²)/cₚ ≈ 4.605760 ms. Stop there,
even if cancellation might delay the actual signal.

With independent ±105 µs edges the original last 12-cell consistent
error spans approximately 57.71–81.37 nm. At ±106 µs the last gate
remains unresolved. In a separate 4.57–4.60 ms gate, the nominal
lagged absolute x contribution is only 0.559 pm. Error norm ranges for
±5 µs shifts follow, at fixed modal inputs with the same numerical
limits as above. The diagonal 12-cell result now exceeds 10 nm.

| Axial cells 轴向格 | Consistent 一致 nm | Half 各半 nm | Diagonal 集中 nm |
|---|---|---|---|
| 6 | 143.45–145.05 | 48.14–48.35 | 26.04–26.69 |
| 12 | 91.88–92.26 | 31.06–31.39 | 11.71–12.17 |
| 24 | 45.44–46.09 | 17.65–18.07 | 4.17–4.44 |

复用第七次脉冲。先取横向无限平板，纵波和剪切波分别以 √1920、
√640 m/s 传播。自由端正入射的反射位移同号，剪切波尚未到达，故
纵波到达 h 秒后的绝对 x 位移为 2 × 3250 h³/6 m。按原滞后积分并从
前节误差原函数扣除，速度界增加最大波龄对应的 3250 h²。

平板解在轴向位置 x 处最早于 x/cₚ 后不满足侧面牵引条件。修正场
初始及两端条件齐次。由 sym(v⊗n) 的弹性二次型至多 (λ+2μ)|v|²，
弹性内积柯西不等式和 2ab ≤ a²+b² 得能流模不超过纵波速乘总能量
密度。对以纵波速收缩的球积分可排除反向锥外影响。最近侧面距离
27 mm，三角不等式给出侧面扰动最早到达界约 4.605760 ms，此后未决。
原末窗 ±105 µs 时 12 格一致质量误差约 57.71–81.37 nm，±106 µs
时未决。另取 4.57–4.60 ms 窗，标称滞后绝对 x 项仅 0.559 pm。表列
各边 ±5 µs 的误差范围，沿用前节数值限制。此窗 12 格集中质量也超过
10 nm。此为事后分析，未增加留出或实测。

### After the nearest side responds / 最近侧面产生影响后

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 10 20 30; do
  python -Werror -m benchmarks.base_probe_arrival_plane --cells "$n"
  python -Werror -m benchmarks.base_probe_arrival_plane --cells "$n" --direct
done
python -Werror -m benchmarks.base_probe_arrival_plane --cells 20 --step-us 2
python -Werror -m benchmarks.base_probe_arrival_plane --cells 20 --step-us 2 --direct
python -Werror -m benchmarks.base_probe_arrival_plane --cells 20 --check
```

On the used seventh excitation, extend the preceding cone argument.
The closest z face is 44 mm from the probe. Extend the xy plane-strain
solution uniformly along z, with zero z displacement. It satisfies the
bulk and end conditions. Any mismatch at either z boundary can begin
only after x/cₚ there, so this reduction is exact at the probe until
√(.2²+.044²)/cₚ ≈ 4.673507 ms. Similarly the y=0 face cannot affect
the probe before 4.858894 ms. The numerical solve within that interval
still has discretization error.

Use tensor-product degree-four Lobatto elements in xy with nodal
quadrature. In the default calculation clamp the correction at x=0 and
apply the negative slab traction on y=.1 only. For slab displacement
(u,v), this load per density is −640(∂ₓv,∂ₓu). The derivatives follow
from incident and reflected base velocities at the two wave speeds.
Leave other edges traction-free for this correction. The direct route
instead prescribes root motion and frees both y edges, then subtracts
the analytic slab at the probe. The two routes share the plane solver.
The numerical reference is independent of the 3D tetrahedral modes.

For acceleration a = A u + f, add h² a + h⁴ A a/12 + h² Δ²f/12 to
the linear extrapolation at each step, using a centered second difference
and zero prehistory. Require h² times an upper estimate of maximum
squared frequency below 12. Bound each mixed gradient product by half
the sum of squares, giving 4 × 640 times the sum of the two 1D largest
stiffness-to-mass eigenvalues. Integrate the continuous lag on linear
tip segments. No fourth-order accuracy is assumed at a wavefront.

| xy grid 网格 | Step 步长 µs | Correction load 修正载荷 x,y pm | Direct 直接驱动 x,y pm |
|---|---:|---:|---:|
| 20×10 | 5 | +0.370, −0.461 | +2.888, −0.549 |
| 40×20 | 5 | −1.440, +0.222 | −0.603, +0.216 |
| 40×20 | 2 | −1.428, +0.219 | −0.812, +0.213 |
| 60×30 | 5 | −1.481, +0.262 | −1.310, +0.261 |

These are side contributions to the 4.64–4.67 ms indication, in addition
to the normal x response of 96.896 pm. The 12-cell full tetrahedral
result minus the 40×20 correction-load reference at 5 µs gives
(−90.832,+19.189) nm. In 4.61–4.64 ms even the 60×30 x corrections
disagree in sign (−0.027 versus +0.238 pm). In 4.57–4.60 ms they should
be zero, yet reach −0.012 and −0.116 pm. Retain these discrepancies.
Neither route supplies a continuum error bound.

沿用第七次输入。最近 z 面距探头 44 mm，将 xy 平面应变解沿 z 延伸，
z 位移为零，满足体内及端部条件。两 z 面的不平衡最早在各自 x/cₚ
时开始，因此约 4.673507 ms 前探头处可精确降维。y=0 面最早约
4.858894 ms 才有影响。降维后仍有离散误差。

采用四阶勒让德–洛巴托张量积元和节点求积。默认根部固定，仅在
y=.1 面施加平板牵引的相反数，除以密度后为 −640(∂ₓv,∂ₓu)，由
入射及反射的基座速度求出。另一路直接施加根部位移，两侧自由，再
扣除探头处解析平板解。两路共用平面求解器，独立于三维四面体模态。
按上式中心差分推进，负时间为零，混合项以平方和控制，检查稳定数
小于 12。对端点线性插值历程连续积分滞后，不假定波前处四阶精度。

表列 4.64–4.67 ms 的侧面示值修正，另有法向 x 项 96.896 pm。12 格
三维全阶减 40×20、5 µs 修正载荷参照为 (−90.832,+19.189) nm。较早
4.61–4.64 ms 窗即使 60×30 两路 x 修正仍异号。4.57–4.60 ms 应为零，
仍得到 −0.012、−0.116 pm。保留差异，不据此宣称连续体误差上界。

### Two sides before mixed scattering / 两侧扰动相互作用前

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_arrival_corner --cells 10
python -Werror -m benchmarks.base_probe_arrival_corner --cells 20 --check
python -Werror -m benchmarks.base_probe_arrival_corner --cells 20 --step-us 2
python -Werror -m benchmarks.base_probe_arrival_corner --cells 30
```

Add the xy and xz corrections to the slab **once**. The xz correction
uses axial excitation alone because the slab y wave has no traction
on a z face. It samples z=.056 m. The xy correction samples y=.073 m.
Each plane correction may itself load the other face. For example, at
(x,y,.1) the xy correction cannot act before √(x²+(.1−y)²)/cₚ.
From there another √((.2−x)²+(y−.073)²+.044²)/cₚ is required to reach
the probe. The vector triangle inequality bounds the sum below by
√(.2²+.027²+.044²)/cₚ ≈ 4.713953 ms, also for reversed order.
The omitted opposite faces are farther away in travel time. This
gives a continuum decomposition before that time. The two numerical
plane solutions still require resolution checks.

| Grid 网格 | Step 步长 µs | xy → x pm | xz → x pm | xz → z pm |
|---|---:|---:|---:|---:|
| 20×10 | 5 | −19.693 | +1.045 | −.357 |
| 40×20 | 5 | −19.605 | +.027 | −.023 |
| 40×20 | 2 | −19.555 | +.029 | −.023 |
| 60×30 | 5 | −19.466 | −.041 | +.007 |

For 4.69–4.71 ms the normal contribution is +445.684 pm. The small
xz signs remain unresolved. The 12-cell full tetrahedral reading
minus the 40×20, 5 µs estimate is (−89.038,+20.747) nm. In the
4.64–4.67 ms control, keep raw xz estimates in xz_side_m but omit
them from the combined absolute response by causality. Absolute terms
are induced responses with zero initial lag. The relative comparison
includes the base translation and original sensor memory once.

在平板解上分别叠加 xy 与 xz 修正。平板的 y 剪切波在 z 面无牵引，
故 xz 仅用轴向激励。读出位置分别为 y=.073、z=.056 m。xy 修正
在 (x,y,.1) 可能引入新的 z 面牵引，最早时间及传到探头的耗时如上。
由三角不等式，两种顺序的合计时间均不短于约 4.713953 ms。另两侧
最早影响更晚。此时限内连续体可分解，平面数值误差仍需另验。

表列 4.69–4.71 ms 修正，另有法向 +445.684 pm。xz 两项符号未决。
12 格三维全阶减 40×20、5 µs 估计为 (−89.038,+20.747) nm。对照窗
4.64–4.67 ms 保留 xz 原始计算值，依因果性不计入合成。绝对响应
从零示值起算，相对比较仅计一次基座平动和原示值初态。

### Does the moving load explain the sign? / 移动载荷能解释变号吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_arrival_side --cells 20 --nodal
for pair in '20 4' '30 4' '20 6' '15 8' '12 10' '20 8'; do
  set -- $pair
  python -Werror -m benchmarks.base_probe_arrival_side --cells "$1" --order "$2"
done
python -Werror -m benchmarks.base_probe_arrival_side --cells 15 --order 8 --step-us 2
python -Werror -m benchmarks.base_probe_arrival_side --cells 20 --order 8 --step-us 2
```

Keep the previous xz correction and side gates. Instead of sampling
traction at Lobatto nodes, split each incident and reflected ramp at
its front. The active integrand is quadratic times a degree-p shape
function. Use Gauss integration exact through degree p+2 on that part
of each cell, then divide by the same diagonal mass. Apply the two
1D operators in succession to check the earlier assembled stiffness.
At 40×20, degree four, the last x contribution changes from +27.202
to +25.740 fm. Changing the quadrature alone leaves the sign intact.

For a zero control add copies of the side traction at d, 2d and 3d
with weights −3, +3 and −1. These finite differences cancel a quadratic
after all copies start. At d = 40, 50 or 60 µs the earliest possible
added response is at 4.713507 ms or later. All three gates must be
unchanged. For grid-aligned shifts recover this difference by linear
superposition of earlier gates, including the lag. Check the construction
against an actual shifted-load solve on a coarse grid. Δ below is the
largest absolute difference over delays for 4.69–4.71 ms. It measures
numerical leakage, with no upper bound on the original error.

| Grid 网格 | p | Step 步长 µs | x,z fm | Δx,Δz fm |
|---|---:|---:|---|---|
| 40×20 | 4 | 5 | +25.740, −22.217 | 153.525, 59.753 |
| 60×30 | 4 | 5 | −41.658, +7.477 | 31.338, 10.801 |
| 40×20 | 6 | 5 | −51.058, +13.735 | 18.504, 4.231 |
| 30×15 | 8 | 5 | −52.824, +14.988 | 13.511, 1.164 |
| 24×12 | 10 | 5 | −53.176, +14.735 | 8.886, 2.295 |
| 30×15 | 8 | 2 | −51.393, +14.632 | 14.383, 1.318 |
| 40×20 | 8 | 5 | −55.482, +14.934 | 1.516, 0.204 |
| 40×20 | 8 | 2 | −54.033, +14.589 | 2.044, 0.212 |

Rows two through five keep 121 transverse nodes. The earlier 4.68–4.69
ms x term still changes sign from +2.393 to −0.023 fm between the
two eighth-degree grids at 5 µs. On the latter grid its control reaches
1.591 fm. Retain unresolved continuum signs and the seventh failure.

保留 xz 平面修正，将入射和反射各段按移动波前切开，对激活部分的
二次式乘 p 阶形函数按 p+2 次精度高斯积分，仍除以原对角质量。按两
个方向分别施加一维算子核对原组装。四阶 40×20 末窗 x 项由节点法
+27.202 变为 +25.740 fm，仅改变求积未改变符号。

附加延迟 d、2d、3d 的载荷副本，权重 −3、+3、−1，齐备后可抵消
二次项。取 d 为 40、50、60 µs，最早附加响应在 4.713507 ms 左右
或更晚。三窗均应不变。整步平移下用早窗线性叠加复算，含探头滞后，
另用粗格实际平移载荷检查。表列 4.69–4.71 ms 结果与三次附加中最大
绝对差 Δ，单位飞米。第 2 至 5 行均为横向 121 节点。较早 4.68–4.69 ms
窗的 x 项在八阶两网格、5 µs 步长下仍由 +2.393 变为 −0.023 fm，
后者对照差可达 1.591 fm。对照不构成原误差上界，连续体符号未决，
保留第七次原失败。

### Fixed width versus independent edge errors / 固定宽度和独立边界误差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_wave_clock --edge-us 13.31 13.32 --cells 1024
python -Werror -m benchmarks.base_probe_wave_clock --edge-us 1274 1275 --cells 4096 --common
```

Return to the **sixth** pulse, gate seven (24.5–26 ms). Keep all 48
modes of the 48-cell line. The original 12-cell prism failure stands.
Only assess this gate, even though shifting its edges changes the
neighboring exposures. Let F be the integrated line indication minus
the integrated continuum echo indication. For each sign s = ±1,
compare s[F(b)−F(a)] with 10 nm times b−a. For independent edges
maximize sF(t)−10 nm × t over closing times and subtract its minimum
over opening times. For fixed width compare paired times at one offset.

On the allowed timing domains all closing times precede 35 ms. Bound
|F″| by the absolute acceleration chord integral times the sum of
absolute discrete coefficients plus seven for the base and three
doubled echoes. This follows from the cosine velocity kernels and the
positive lag. Thus the piecewise linear margin needs at most
max|F″| h²/4 additional area for grid spacing h across the two edges.
A positive sampled margin exhibits failure, a nonpositive upper
margin for both signs establishes agreement under these assumptions.
Otherwise retain unresolved. The bounds cover interpolation, excluding
floating-point and modal input errors. Tests check selected witnesses
against dense eigenanalysis and 50-digit continuum echoes.

| Shift domain 偏移域 | Within radius 满足半径 µs | Failing offsets 失败偏移 µs | Error 误差 nm |
|---|---:|---:|---:|
| Independent 各自 | 13.31 | +13.32, −13.32 | +10.000108 |
| Common 共同 | 1274 | +1275, +1275 | −10.001219 |

The smaller independent radius is unresolved on 16 cells per edge.
The table brackets the first exceedance as the symmetric domain grows.
It does not determine an exact tolerance for a device.

回到**第六次**脉冲的第七窗，沿用 48 格一维全阶事后比较。即使相邻
曝光也改变，此处仅判定 24.5–26 ms 窗。F 为线性元与连续回波的示值
积分差。对两种符号分别求 sF(t)−10 nm × t 的关窗最大值减开窗最小值，
固定宽度则共用偏移。35 ms 前最多三次双倍回波，加上基座及离散模态
系数绝对值之和，乘加速度绝对值折线积分得二阶导数界。两端合计插值
面积余量为 max|F″| h²/4。采样超限即有反例，两符号上界均不超限才
通过，否则未决。不含浮点和模态输入误差，另用稠密特征解与 50 位
回波核对所选反例。各边均分 16 格时 13.31 µs 仍未决。表列对称区间
扩大时首次超限的范围，未确定实物公差，保留原 12 格棱柱失败。

### One schedule across all eight gates / 八窗共用同一时序

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_wave_gates --cells 1024 --edge-us 13.31 13.32
python -Werror -m benchmarks.base_probe_wave_gates --cells 4096 --common --edge-us 1274 1275
python -Werror -m benchmarks.base_probe_wave_gates --survey --n 54 --cells 128 --edge-us 0 50 100 200
python -Werror -m benchmarks.base_probe_wave_gates --n 53 --edge-us 200 --cells 1024
```

Keep the opening at zero fixed. Give the remaining eight edges
independent errors below 250 µs, or one common shift up to 4 ms.
Both choices keep all gates ordered and in the drive history, with
the first gate changing width even for common shifts. Include the
35 ms echo and use nine in place of seven for the velocity allowance.
For a failed independent pair, leave the other edges fixed. For a
common offset, shift all eight. Recompute all eight signed errors on
this single schedule. The reported witness maximizes sampled signed
area excess, which can differ from the largest mean error.

On the 48-cell line the previous brackets still hold for **all** gates.
At independent +13.32/−13.32 µs on gate seven, its neighbors give
−0.00475 and −2.81912 nm. With +1275 µs on all moving edges they give
+1.21699 and +1.02285 nm. Searching each line count from one, the
minimum meeting the eight 10 nm limits at independent radii 0, 50,
100 and 200 µs is respectively 48, 50, 51 and 53 cells under the same
numerical assumptions. At 200 µs, 128 time cells per edge leave
53 unresolved, so the survey reports 54 as first known within and
withholds a minimum. Checking 53 separately with 1024 time cells
resolves it. No monotonicity, general mesh rule or new validation
data is assumed. The original sixth pulse failure remains.

固定零时刻，其余八边各自偏移小于 250 µs 或共同偏移至多 4 ms。
各窗始终有序且不超出记录，共同时移也会改变首窗宽度。补入 35 ms
回波，速度余量中的七改为九。失败时将各自偏移的相邻两边嵌入原时序，
或将全部八边一同移动，按同一组时刻复算八个有符号误差。所选时序
最大化采样面积超差，未必给出最大均值误差。

48 格下一并检查八窗仍得到前节范围。各边独立偏移半径取 0、50、
100、200 µs 时，逐格数检查所得最小格数为 48、50、51、53。最后
一档各边时间均分 128 格时 53 未决，仅知 54 满足，程序保留最小值
为空。单独对 53 格算例把时间分为 1024 格后满足。沿用前节数值假设，
未假定误差单调，不能直接推广至其他网格。保留第六次原失败。

### Isolate mixed scattering / 分离混合散射

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 2 4 5 6; do
  python -Werror -m benchmarks.base_probe_arrival_mixed --transverse "$k"
done
python -Werror -m benchmarks.base_probe_arrival_mixed --emit | os-physics --analysis base_history - --fields relative_probes/x_73_56/candidates/0/predicted_m
```

Use the seventh synthetic pulse again with the same lag, initial memory
and windows at all six tip points for each axis. At y=b (64 or 53 mm)
compute R(73,56)−R(73,51)−R(b,56)+R(b,51) in mm coordinates.
Any sum of a y-only and a z-only response cancels, including the common
slab and rigid translation. A mixed influence at a point requires at
least the distance from the nearest root corner divided by the
longitudinal speed, by the two-side cone argument above. The first two
gates end before 4.713953 ms. Both contrasts must vanish there. Only
(73,56) can have a mixed contribution in 4.715–4.735 ms, since
(73,51) follows no earlier than 4.739572 ms. Both contrasts must
therefore agree even though the common signal remains unknown.

| 12 × k × k, k | Spatial weight 1-norm 空间权重一范数 (64,53) | 4.69–4.71 ms, b=53, x,y nm | 4.715–4.735 ms, 64 minus 53 差, x,y nm |
|---|---|---|---|
| 2 | 0, .24 | +1.779, −3.160 | −1.574, +3.195 |
| 4 | 0, .48 | +.591, −.583 | −.735, +.711 |
| 5 | .40, .60 | +1.251, −.106 | −1.199, −.266 |
| 6 | 1.20, 1.20 | −.232, +1.164 | −.473, −.568 |

Sum the signed spatial interpolation weights by vertex before taking
absolute values. For k=2,4 the 64 mm rectangle lies on a single affine
triangle and annihilates **every** discrete history. A zero in these
controls gives no evidence of resolved propagation. Even using all modes,
at least one last-gate contrast has error at least half the discrepancy
in norm, ignoring roundoff. Keep the original failure. These are new
diagnostics on used synthetic inputs, without a new validation trial.

复用第七次合成脉冲，按轴共用滞后、示值初态和曝光时序。六个端点按
上式作两组四点差分，任意独立 y 项与 z 项、平板及共同平移均抵消。
依前述两侧传播锥，各点混合效应最早在最近根部角点距离除以纵波速后
到达。前两窗均早于 4.713953 ms，两组真值均为零。末窗只有 (73,56)
可能产生混合项，次早点不早于 4.739572 ms，两组真值相等但数值未知。

按顶点合并有符号权重后取绝对值求和。k=2、4 时 64 mm 矩形落在同一
线性三角面，任意离散历程都会给零，不能用该零值证明传播准确。即使
取全模态，忽略舍入时末窗两组中至少一组的误差范数不低于差值范数
的一半。保留原失败，未增留出或实测。

### Independent volume calculation / 独立三维计算

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 2 4 6 8; do
  python -Werror -m benchmarks.base_probe_arrival_volume --cells "$k"
done
python -Werror -m benchmarks.base_probe_arrival_volume --cells 8 --extra 64
python -Werror -m benchmarks.base_probe_arrival_volume --cells 4 --order 8
python -Werror -m benchmarks.base_probe_arrival_volume --cells 6 --order 6
```

Check the same two mixed contrasts independently of the tetrahedral
modes. Use 2k × k × k degree-p Lobatto cells with diagonal mass M and
the same line forms as the plane calculation. In relative coordinates
apply the negative base acceleration on all free nodes. Common initial
memory cancels. For G the line quadrature times derivative, put B=G+Gᵀ
(endpoint signs), S=G−Gᵀ. Each mixed stiffness block before scaling is
GᵢᵀGⱼ+GᵢGⱼᵀ=(BᵢBⱼ−SᵢSⱼ)/2 with products along distinct axes. A test
assembles two quadratic cubes directly from strains and propagates the
lagged forced system by matrix exponentials.

Take Ω² as 5 × 640 times the sum of the three largest 1D squared
wavenumbers. This bounds the spectrum of A=M⁻¹K since squared divergence
and twice squared symmetric gradient together cost at most five times
squared gradient. Interpolate the analytic forced, filtered gate means
at N Chebyshev nodes in 1−2ω²/Ω² and apply the polynomial to I−2A/Ω²
by recurrence. For θ with ω=Ω sin(θ/2), the cosine propagator has
cos(kθ) coefficient 2J₂ₖ(Ωt) for k>0. Shift the periodic Bessel integral
by imaginary magnitude a=acosh(2N/(ΩT)), T=4.735 ms. The coefficient
is bounded by 2 exp(ΩT sinh a−2ka). Sum from N and double for
interpolation aliasing. Integrating once to obtain the sine propagator
and once against each acceleration contributes at most T²/2 times its
peak magnitude. Positive lag and gate averaging do not increase this
bound. Multiply by the mass norm of the drive and inverse mass norm of
each contrast. The reported polynomial error per component excludes
floating-point evaluation, assembly, spectrum estimation and spatial
error. Increasing N from 367 to 431 for k=8 changed the means by at
most 1.9×10⁻²¹ m, which already exceeds the polynomial term.

| k | p | 4.69–4.71 ms, b=53, x,y fm | 4.715–4.735 ms, b=64, x,y fm | Same 同窗 b=53, x,y fm |
|---|---|---|---|---|
| 6 | 4 | −542.3,+114.7 | −48.9,+18.1 | −351.1,+164.0 |
| 8 | 4 | −353.4,+86.5 | −124.9,+28.1 | −323.4,+103.8 |
| 4 | 8 | −56.7,−176.3 | −128.0,−121.2 | −184.0,−105.6 |
| 6 | 6 | −108.9,−46.9 | −111.7,+4.6 | −189.8,−38.0 |

Rows two and three keep the same node counts. The early control
errors are comparable to the later readings. Neither the true mixed
amplitude nor its sign is resolved. Preserve the seventh failure.

用 2k × k × k 个 p 阶洛巴托元独立核对前节四点差分。沿用平面算例
的一维形式、对角质量，在自由节点施加基座加速度的相反数，初始示值
抵消。按上式拆分混合块，另用两个二次立方体直接从应变组装并以
矩阵指数推进含滞后的受迫系统核查。散度平方加两倍对称梯度平方
不超过梯度平方的五倍，可取上式频率上限。

在 1−2ω²/Ω² 上对解析模态曝光均值作切比雪夫插值。贝塞尔周期积分
平移后按上式从 N 项求和，再乘二覆盖插值混叠。积分得到正弦传播核，
再与加速度卷积，因子为 T²/2 乘峰值。正滞后与曝光平均不放大该界。
最后乘激励质量范数和差分的逆质量范数。仅计多项式项，不含舍入、
组装、谱估计及空间误差。k=8 增加 64 个插值点，最大变化约
1.9×10⁻²¹ m，已大于多项式项。表中第二、三行节点数相同。早窗应为
零却出现与末窗相近的量级。混合项幅值及符号仍未决，保留第七次失败。

### Nodal controls at fixed axial spacing / 固定轴向步距的节点对照

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for pair in '4 8' '4 16' '8 8' '8 16' '4 32' '6 24' '8 24'; do
  set -- $pair
  python -Werror -m benchmarks.base_probe_arrival_volume --cells "$1" --axial "$2" --split
done
```

In a four-point mixed contrast the interpolation weights have zero row
and column sums. For transverse degree times cell count even, let c be
the centre node. Replace each tip reading R(i,j) by
R(i,j)−R(c,j)−R(i,c)+R(c,c) without changing the contrast. The mixed
influence at the three added nodes can start no earlier than at (i,j).
Sum these weighted rectangles separately when their entire exposure
precedes that earliest onset. This part, prearrival_m, has exactly zero
continuum counterpart. The remainder can include both propagation
error and sampling nodes where a mixed wave could already arrive.
Neither part bounds the total error.

| Axial × transverse × transverse 轴向与横向 | 4.69–4.71 ms early + remainder 早到项与余项 | 4.715–4.735 ms early + remainder 早到项与余项 |
|---|---|---|
| 16×4×4 | +167.0 −413.4 | −99.2 −303.3 |
| 16×8×8 | −415.6 +62.2 | +5.4 −328.8 |
| 24×6×6 | −21.1 −60.1 | +6.4 −167.7 |
| 24×8×8 | −109.2 +14.6 | +1.7 −164.0 |
| 32×4×4 | +67.7 −40.0 | −30.3 +21.4 |

Entries are the 53 mm rectangle x terms in fm with degree four.
At 24 axial cells similar 4.69–4.71 ms totals hide a reversal of the
remainder. With 32×4×4 cells even the small final sum −8.96 fm
includes cancellation. Preserve both terms and the unresolved sign.

四点差分的空间插值权重各行、各列之和均为零。横向阶数乘格数为偶数
时，以中心节点 c 将每项改写为上述矩形差分，总值不变。补入三点的
混合扰动最早到达时刻均不早于原节点。按原节点整窗是否早于到达界
分组。整窗早到组的连续体真值必为零，余项可能同时含传播误差和插值
支撑点上的已到响应。两项都不是误差上界。表列四阶 53 mm 矩形 x 项，
单位飞米。轴向 24 格时前窗合计相近而余项异号。32×4×4 末窗合计
仅 −8.96 fm，仍含抵消，保留符号未决。

### An independent mixed aperture bound / 混合测区独立界

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 2 4 5 6; do
  python -Werror -m benchmarks.base_probe_arrival_aperture --transverse "$k"
done
python -Werror -m benchmarks.base_probe_arrival_aperture --radius-um 50
```

Keep the seventh synthetic pulse and b=53 mm rectangle. Measure the
**axial** displacement on four disjoint, uniformly weighted square
patches, half-width r below 1 mm along y and z. All have identical lag,
initial indication and gate. Averaging over common local offsets preserves
the plane cancellations. With r in metres the contrast is causal with
delay at least d=hypot(.2,.027−r,.044−r)/√1920. The signed density has
L² norm 1/r. Point evaluation has no such finite norm.

At any time t through 5 ms write h=max(t−d,0). For this instant alone
replace the base acceleration by its restriction to [0,h], zero later.
The omitted excitation changes no mixed velocity reading at t by
linearity, time translation and the delay. This argument may first
cut just after h and take a limit. All cuts fall inside the first
400 µs ramp, of jerk magnitude J=hypot(3250,2000) m/s³.

Use the relative elastic equation with homogeneous root and uniform
body acceleration opposite to this truncated drive. Write v for relative
velocity, V=.002 m³. Energy per density bounds the volume L² norms by

* ‖v‖ ≤ √V J h²/2, from the integrated acceleration magnitude.
* ‖∂ₓvₓ‖ ≤ √V 2J h/40. Differentiate the equation once and apply the
  same energy estimate to the jerk, including the jump back to zero
  at the cut. Its total variation in acceleration is 2Jh. Minimizing
  the elastic quadratic form at fixed axial strain gives E/ρ=40² m²/s²
  as coefficient, since both transverse strains can relax.

Integrate ∂ₓ(vₓ²) from the fixed root, then use Cauchy–Schwarz to bound
the squared tip L² trace by 2‖v‖ ‖∂ₓvₓ‖. Pair with the density. Thus
the true signed mean velocity has magnitude at most C h^(3/2), where
C=√V J √(2/40)/r. Integrate in time for displacement and again using
lag kernel ≤1/τ for indication. Averaging over [a,b] gives

    C [max(b−d,0)^(9/2) − max(a−d,0)^(9/2)] / (2.5 × 3.5 × 4.5 × τ × (b−a)).

Every tetrahedral patch here stays inside its own tip triangle,
checked by each barycentric weight divided by the 1-norm of its
in-plane gradient. Affine patch averages equal the centre readings
in base_history. With r=10 µm and 4713.9–4714.1 µs the bound is
3.293 fm rounded up. The full 12×k×k readings for k=2,4,5,6 are
+1.669485, +.670918, +1.214846 and −.139502 nm. Each violates this
independent continuum check. For 4715–4735 µs the bound grows to
24.65 nm and gives zero error floor, leaving the comparison unresolved.
Tests use 45-digit quadrature and a small full-coordinate exponential.
Reported floors exclude floating-point and eigensolver errors. Keep
the original point failure and distinguish this post hoc calculation
from a fresh holdout or measurement.

沿用第七次合成脉冲及 53 mm 矩形，将四点换为互不重叠的均匀方斑，
沿 y、z 半宽均为 r，测轴向。各斑初态、滞后和曝光一致。对共同局部
偏移平均仍抵消平面响应，最短传播时间下界 d 如上。四斑带符号权重
密度的二范数为 1/r，不能外推到点测。

对每个时刻 t 单独保留前 h=max(t−d,0) 秒的基座加速度。其后激励由
因果性不影响当前混合速度，可稍晚截断后取极限。5 ms 内只需第一段
斜率 J。相对坐标下根部固定，反向均匀体加速度的模积分给出速度
二范数界。再对时间求导，含截断时跳回零的加速度总变差为 2Jh。
固定轴向应变时横向自由松弛给出最低系数 E/ρ=40²，由速度场的弹性
能控制轴向速度梯度。由根部沿 x 积分速度平方的导数，端面迹平方至多
为上述两范数乘积的两倍。配方斑权重得到速度界，再积分到位移、按
滞后核上限 1/τ 积分到示值、按窗平均即得上式。

按重心权重及面内梯度核查各方斑完整落入单个三角面，线性元面均值
恰为中心值。半宽 10 µm、4713.9–4714.1 µs 上界约 3.293 fm，上列
四档全模态均超出。4715–4735 µs 放宽至约 24.65 nm，误差下界为零，
仍未决。用 45 位求积和小规模全坐标矩阵指数复核，未计浮点与特征解
误差。仅事后诊断，保留原点测失败，未增预登记留出或实测。

### Integrate the tensor patch / 张量元测区积分

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for triplet in '4 16 4' '4 32 4' '8 16 4' '8 24 4' '4 8 8' '6 12 6' '4 40 4' '4 48 4' '4 64 4'; do
  set -- $triplet
  python -Werror -m benchmarks.base_probe_arrival_patch --cells "$1" --axial "$2" --order "$3"
done
```

Compare the same 10 µm half-width axial patches against the preceding
continuum envelope. Integrate each line basis on every intersected
cell with floor(p/2)+1 Gauss points and form products for area means.
For these short gates in the final drive segment, evaluate differences
of harmonic terms with the midpoint phase and sinc, and differences
of decays with expm1. Keep the same spatial operator and polynomial
propagation. Tests use 45-digit modal primitives. Across a cell boundary
the normalized fourth moment test at r=10 µm gave .20000052 versus .2.
The absolute sum of signed terms exceeds 2.59×10⁹. The test checks
roundoff relative to that sum and separately checks a well-scaled
20 mm moment to 13 decimal places.

| Grid 网格 | p | 4713.9–4714.1 µs, fm | Area minus centre 面均减中心 fm |
|---|---|---|---|
| 16×4×4 | 4 | −343.445 | +.002607 |
| 32×4×4 | 4 | +12.702 | +.000894 |
| 16×8×8 | 4 | −362.819 | +.000239 |
| 24×8×8 | 4 | −142.449 | +.000139 |
| 8×4×4 | 8 | −137.597 | −.000499 |
| 12×6×6 | 6 | −165.234 | +.000027 |
| 40×4×4 | 4 | +20.975 | +.000877 |
| 48×4×4 | 4 | +19.926 | +.000892 |
| 64×4×4 | 4 | +16.870 | +.000913 |

All nine grids exceed the 3.293 fm bound. At fixed 4×4 transverse
spacing the 32-cell axial result looks closer than the 64-cell one.
Aperture averaging alone changes these readings by less than .003 fm.
The wider gates remain unresolved under this bound. The error floor
includes the polynomial allowance but excludes floating-point errors.

以同一组半宽 10 µm 方斑对照连续体界。在各单元交段上取
floor(p/2)+1 个高斯点积分一维基函数后作张量积。末段驱动的短窗用
中点相位与 sinc 求谐波差，用 expm1 求衰减差，另以 45 位原函数复核。
跨单元的归一四次矩对照在半宽 10 µm 时得 .20000052，解析值 .2，
带符号项的绝对值和超过 2.59×10⁹。按该和检查舍入量级，另以 20 mm
半宽对照至小数点后 13 位。九档首窗均超过 3.293 fm 上界。横向固定
4×4 时，轴向 32 格比 64 格看似更近。仅改为方斑平均变化不到 .003 fm。
另两宽窗仍未决。误差下界计入多项式项，未计浮点误差。

### A tangential aperture / 切向测区

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 2 4 6; do
  python -Werror -m benchmarks.base_probe_arrival_aperture --tangent --transverse "$k"
done
for n in 16 32 48; do
  python -Werror -m benchmarks.base_probe_arrival_patch --tangent --axial "$n"
done
```

Read y displacement on the preceding squares. Change each density to
(1−|Δy|/r)/(2r²) inside its square. The signed weight w has
W=‖w‖=2/(√3 r) and D=‖∂ᵧw‖=2/r². Symmetry still gives the centre
value on a linear triangle. Split tensor quadrature at each tent
peak and integrate one extra degree.

In the same causal truncation let f(x)=∫w vᵧ dy dz. Then
f′=∫(2w εₓᵧ(v)+∂ᵧw vₓ) dy dz by integration by parts, with no
boundary term since the tent vanishes at its y edges. With U=√V J h²/2,
put s=‖vₓ‖/U for h>0. Energy gives ‖vᵧ‖ ≤ U√(1−s²) and
‖2εₓᵧ(v)‖ ≤ 2√V J h/√640 from the shear energy. Apply
|f(.2)|² ≤ 2‖f‖ ‖f′‖. For gate close b put S=2/√640 and
G=√3 max(b−d,0)/(2r). The new C in the preceding formula is

    C = √V J W sqrt(max_{0≤s≤1} √(1−s²) (S+Gs)).

The maximizer is 2G/(S+√(S²+8G²)). Using S+G instead would allow both
components to saturate the velocity norm. For r=10 µm and the shortest
gate the bound falls from 5.338 to 4.848 fm. The three tetrahedral
readings are −3.18419, −.65361, +1.20665 nm. The degree-four tensor
readings are +77.089, −2.760, −5.179 fm. The 48-cell reading exceeds
the shared bound. The 32-cell reading remains unresolved. No inference
about the earlier axial point readings or actual sensor profiles follows.

沿用方斑，改读 y 分量，在 y 方向用归一帐篷权重，z 方向仍均匀。对称
权重下三角形均值仍等于中心值，张量积分在峰值切开并增加一次精度。
对截断后的加权速度沿 x 求导，用剪应变及 y 分部积分表示，帐篷在
两端为零。剪切能控制对称梯度。速度各分量共用同一能量界，按上式
优化 x 分量所占范数比例。半宽 10 µm 首窗，两分量独立取满给出
5.338 fm，共用后降至 4.848 fm。三档四面体均超界，四阶张量元
轴向 16、48 格超界，32 格未决。仅为合成测区对照，保留原失败。

### Change only the reference strips / 仅改参考条带

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 16 32 48; do
  python -Werror -m benchmarks.base_probe_arrival_reference --tangent --axial "$n"
done
python -Werror -m benchmarks.base_probe_arrival_reference --axial 32
```

Keep the active patch centred at (73,56) mm. Replace the reference
strips at y=53 and z=51 mm by strips at 50 mm with half-widths Y=10
and Z=1 mm respectively. Use the same profiles along each axis,
normalized at their new widths. For either signed product the plane
terms still cancel. All products involving a reference strip remain
free of mixed influence until at least 4.739488 ms. Hence both
**continuum** contrasts are identical through all three gates.

Disjoint active and reference supports give a new density norm
equal to the old one times √((1+r/Y)(1+r/Z))/2. For the tent use
D/W=√(3(1−r/Y+(r/Y)²))/r in the shared velocity bound since the
squared norm of the tent derivative scales with inverse width cubed.
Apply the smaller of the two resulting bounds to **both** readings.
The program rejects reference substitutions that break the support
or arrival conditions.

For the 4713.9–4714.1 µs gate the axial ceiling decreases to 1.656 fm
and the tangential one to 2.438 fm. The previously unresolved
32×4×4 tangential value −2.760 fm now exceeds the ceiling. The same
numerical field with the wider references gives −20.589 fm.
At 16 and 48 axial cells these pairs are (+77.089,+15.845) and
(−5.179,−20.688) fm. The axial 32-cell pair is (+12.702,+71.469) fm.
These are post hoc checks with the same numerical exclusions. A
tighter analytic bound need not give a better discrete reading.

保留 (73,56) mm 主斑，仅把 y=53、z=51 mm 的参考条带移至 50 mm，
半宽分别为 10、1 mm，各方向保持原权重形状并重新归一。两组带符号
乘积均抵消平面项。涉及任一参考条带的位置在 4.739488 ms 前没有
混合影响，故三窗的连续体真值均逐窗相等。按上式缩放权重范数与
帐篷导数比，两组均可采用较小的上界。条带重叠或传播时间不足时拒绝。

首窗轴向、切向界降至 1.656、2.438 fm。原未决的 32×4×4 切向
−2.760 fm 超过新界。换成长参考条带后离散读数为 −20.589 fm，
解析界收紧并不保证数值读数更准。保留原失败和数值限制。

### Earlier side strip / 更早的侧面测带

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for pair in '10 4' '20 4' '30 4' '15 8' '20 8'; do
  set -- $pair
  python -Werror -m benchmarks.base_probe_arrival_line --cells "$1" --order "$2"
done
```

Return to the xz side before mixed influence. At the original y=73 mm
subtract the x reading of a central z strip at 50 mm from a strip at
56 mm. Half-widths are r=10 µm at 56 mm and R=2 mm or 10 µm at
50 mm. The slab and xy response cancel. In the remaining plane
problem only the axial drive contributes. The first z side may reach
the active strip from 4.673458 ms, while neither reference can respond
to that side before 4.693967 ms. Use the exact plane reduction and
keep the numerical solution on its own two-dimensional mesh.

Apply the axial trace argument per unit y length. Replace the volume
by .02 m², J by 3250 m/s³ and 1/r by √(.5/r+.5/R). Minimize
3eₓ²+2eₓe_z+3e_z² over e_z to replace 40 by √(640 × 8/3) m/s.
Using the broad reference thus bounds **both** readings. The
polynomial calculation starts from relative motion forced throughout
the plane. A test checks a direct generalized eigenproblem.

| xz cells 网格 | p | 4673–4673.4 µs | 4673.5–4673.7 µs | 4680–4690 µs |
|---|---|---|---|---|
| 20×10 | 4 | +668.792 | +669.198 | +617.689 |
| 40×20 | 4 | +88.329 | +89.751 | +109.879 |
| 60×30 | 4 | +14.965 | +15.683 | +29.185 |
| 30×15 | 8 | −2.073 | −1.723 | +6.978 |
| 40×20 | 8 | −1.315 | −1.230 | +.261 |

Broad-reference entries in fm. The first gate must vanish. In the
second the absolute ceiling is about .02705 fm. All rows violate
both checks. In the third the bound grows to 95.92 pm, leaving the
small response unresolved. This does not settle the earlier xz
point study. The original synthetic holdout failures stand.

回到混合影响到达前的 xz 平面。在 y=73 mm，取 z=56 mm 处半宽
10 µm 的条带 x 均值减 z=50 mm 处半宽 2 mm 或 10 µm 的均值。
平板与 xy 项抵消，xz 仅受轴向驱动。主带侧面影响最早约
4.673458 ms，参考带在 4.693967 ms 前均不受该影响。沿用因果
截断和轴向迹证明，按单位 y 长度代入上列平面应变系数，以宽参考
所得界同时检验两种读数。相对坐标下由全平面体激励推进，用广义
特征解另验。表列宽参考结果，单位飞米。首窗真值为零，次窗模
至多约 .02705 fm，五档均违反两项检查。第三窗上界增至
95.92 pm，未决。保留原点测不确定性及留出失败。

### Eighth pulse with relative mass damping / 第八次相对质量阻尼脉冲

[Registered before solving · 求解前登记](https://github.com/JunLin615/os-physics/issues/94#issuecomment-8220119468).
This new synthetic observation is now used. Earlier failures remain.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_wave_drag --modes 4096
python -Werror -m benchmarks.base_probe_wave_drag
python -Werror -m benchmarks.base_probe_wave_drag --emit | os-physics --analysis base_history - --fields count,relative_probes/x/candidates/0/predicted_m
```

The 120×240×180 mm solid has E=1.92 MPa, ν=.25, ρ=1200 kg/m³.
Prescribe three-axis base motion at x=0. Other surfaces are free.
The point (120,103,81) mm sees the first longitudinal front at
2.738613 ms. Lateral effects cannot arrive before 3.304117 ms by the
previous cone argument. Damping α=280/s on relative velocity removes
energy from the difference field and preserves that delay. Stiffness
damping is zero. Use first-order lags 110,260,75 µs and initial
indications +31,−48,+27 nm on x,y,z. See --emit for the drive knots.
Gate edges are 0,1.6,2.65,2.8,2.95,3.1,3.25 ms.

Until the lateral limit each relative component solves
uₜₜ+αuₜ−c²uₓₓ=−a, with zero displacement at the root and zero
derivative at the tip. Use c²=1920 for x and 640 for y,z. Set β=α/2,
d=L/c. Removing exp(−βt) leaves a wave operator minus β². The
one-dimensional velocity-impulse kernel inside its cone is
I₀(β√(t²−q²))/2 in travel-time coordinates q. The modified Bessel
equation gives the interior equation and I₀(0)=1 gives the unit
initial velocity impulse. Extend a uniform velocity oddly across
the root and evenly across the tip. Before 3d, convolution at the
tip gives the following impulse response to uniform forcing:

    (1−exp(−αt))/α − 2 exp(−βt) ∫[d,t] I₀(β√(t²−q²)) dq.

Take an empty integral as zero. The first term is the whole cone's
uniform solution. Integrate against negative acceleration ramp
increments after lag and exposure integration. Split at d.

Independently use k=j+.5, ω=kπc/L and signed tip coefficient
2(−1)^j/(πk) for each sine mode. A ramp response multiplied by ω² is

    t − α/ω² + exp(−βt) [α cos(ηt)/ω² + (αβ/ω²−1) sin(ηt)/η],
    η = √(ω²−β²).

Sum the linear term exactly using static tip flexibility L²/(2c²).
The oscillatory amplitude in brackets is 1/η. For N retained modes
and Ω=(N+.5)πc/L, the remainder in each reading is bounded by

    Σ|jerk jumps| × 2 [α/Ω + (1−β²/Ω²)^(-1/2)] / [3π (Nπc/L)³].

Here Σ k⁻⁴ over omitted terms is at most 1/(3N³) by convex midpoint
quadrature. Positive lag and exposure averaging preserve this bound.
Initial sensor memory enters once in both references.

The first 4096-mode comparison was unresolved. The largest analytic
tail 2.679×10⁻¹⁶ m exceeded the registered 10⁻¹⁶ m reference check.
At 8192 modes the tail is at most 3.349×10⁻¹⁷ m. The largest discrepancy
between 32- and 48-point quadrature is 1.102×10⁻²⁰ m, and between
48-point and modal references 6.047×10⁻¹⁸ m. These exclude floating-point
error. The 3D tetrahedral values did not change. Compare Euclidean
errors against both references, allowing for component tails.

| Full grid 全阶网格 | Six errors by gate 六窗误差 nm |
|---|---|
| Primary 主检验 12×2×2 | .140, 2.586, 18.195, 24.925, 27.488, 25.294 |
| 6×2×2 | .696, 9.100, 34.802, 45.337, 50.816, 52.663 |
| 24×2×2 | .034, .981, 8.861, 12.417, 14.210, 14.854 |
| 12×4×4 | .015, 3.839, 16.444, 12.671, 14.450, 28.667 |

**Primary failed** the registered 10 nm threshold in the last four
gates. At the largest error the signed differences are
(−2.160,+15.317,+22.722) nm. Both transverse components matter even
before their shear fronts. No selection or measurement claim follows.

独立合成第八次已用，保留既有失败。短宽体尺寸、测点及三轴异滞后如上。
相对速度质量阻尼 280/s 只耗散差场能量，刚度阻尼为零。纵波首达
2.738613 ms，最早侧面影响不早于 3.304117 ms，此前各轴按上式降维。
去除指数衰减后，由修正贝塞尔方程及波前单位初速构造格林函数。
根部奇延拓、端部偶延拓，在 3d 前由均匀解扣除两侧反号段。先处理
一阶滞后和曝光积分，再与负加速度斜率变化卷积，按 d 切开高斯求积。

另用正弦模态解析积分，以静态端点柔度精确求和线性项。余项由上式
振荡幅度与四次倒幂的凸中点界控制，正滞后和平均不放大该界。初态
只计一次。4096 项首跑尾界超出预登记 10⁻¹⁶ m，未决。8192 项时
尾界、两档求积差、两参照差均满足，未认证浮点误差。四面体读数
未变。按两参照并计模态余项，主检验末四窗均超 10 nm，最大
27.488 nm。剪切波尚未到达时两横向分量误差均明显。仅合成对照。

### Cross-axis response and parity / 轴间传递与对称性

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_wave_axes --check
python -Werror -m benchmarks.base_probe_wave_axes --mirror yz --check
for option in '--n 24' '--k 4'; do
  python -Werror -m benchmarks.base_probe_wave_axes $option
  python -Werror -m benchmarks.base_probe_wave_axes $option --mirror yz
done
```

On the used eighth pulse compute a gate matrix with readout rows
and base-drive columns. Apply the previous damped ramp formula to
all tetrahedral modes, using each row's sensor lag. Keep initial
memory out of that matrix. At gate five of the default 12×2×2 result,
the x drive alone produces (+14.368,+22.097) nm in y,z. The same-axis
errors including memory are (+.237,−.068,+1.245) nm.

Read four points obtained by reflecting y and z about their midplanes.
For signs S=diag(1,±1,±1) the response at the original probe in the
reflected mesh equals S times the matrix at the reflected point times S,
by isotropy. Add sensor memory once. Check all four by reflecting the
nodes, restoring positive orientation and running base_history with
the original probe and drive. The two checked grids differ by at most
3×10⁻¹⁸ m between routes. The sensor mean instead averages the four
matrices without signs. For a locally mirrored yz mesh, reflection
preserves the mesh, so the sensor mean removes off-diagonal terms,
while the mesh mean leaves the original response unchanged.

| Grid 网格 | Local mirror 局部镜像 | Same axis 同轴 | Original 原点位 | Sensor mean 四点均值 | Mesh mean 四剖分均值 |
|---|---|---|---|---|---|
| 12×2×2 | none | 4.507 | 27.488 | 32.207 | 14.330 |
| 12×2×2 | yz | 77.710 | 79.114 | 77.710 | 79.114 |
| 24×2×2 | none | 5.051 | 14.854 | 19.089 | 12.531 |
| 24×2×2 | yz | 53.922 | 54.846 | 53.922 | 54.846 |
| 12×4×4 | none | 31.622 | 28.667 | 24.053 | 24.830 |
| 12×4×4 | yz | 67.846 | 67.942 | 67.846 | 67.942 |

Entries are peak gate error norms in nm against the Green reference,
identical at all four points during these gates. Dropping cross terms
uses prior knowledge of this slab interval. Enforcing parity or
averaging reflected meshes does not resolve the 10 nm failure.

沿用第八次合成激励。矩阵行是读数轴，列是激励轴，各行独立滤波，
初态另计一次。默认 12×2×2 第五窗仅 x 激励就在 y、z 产生
(+14.368,+22.097) nm。同轴含初态误差为 (+.237,−.068,+1.245) nm。
关于 y、z 中面反射，按各向同性对反射点的矩阵左右乘方向符号即可
求原测点在反射网格上的响应。另直接反射节点并恢复正定向，原测点
及激励不动，两档四种反射与安装逻辑相差至多 3×10⁻¹⁸ m。直接平均
四点则不乘方向符号。局部 yz 镜像使网格反射对称，此时平均测点消去
交叉项，平均网格保持原值。表列各窗误差范数最大值，单位 nm。
去交叉项借用了平面解先验。强制对称或平均剖分仍未解决原失败。

### Damped tensor volume / 带阻尼的张量体

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for spec in '12 2 1' '6 1 2' '4 2 3' '6 2 3' '6 3 3' '6 4 3' '6 6 3' '12 6 3' '12 8 4'; do
  set -- $spec
  python -Werror -m benchmarks.base_probe_wave_volume --axial "$1" --cells "$2" --order "$3"
done
```

Repeat the eighth calculation with the earlier diagonal-mass Lobatto
operator on the new physical box. Carry all three uniform drives
through the polynomial recurrence and apply each of the three sensor
filters to its own component. At interpolation frequencies ω ≤ α,
use a six-state exponential, including possible critical and overdamped
frequencies. Above that use the analytic ramp. A test projects the
small full tensor eigensystem and propagates every mode by exponentials.

The previous polynomial error allowance still applies. The Fourier
transform of the velocity-impulse Green kernel in the travel-time
coordinate gives the damped impulse response at angular frequency ω:

    exp(−βt) ∫[0,t] I₀(β√(t²−q²)) cos(ωq) dq.

The positive weight integrates to (1−exp(−αt))/α ≤ t. The same cosine
interpolation bound therefore holds after integration, including
nonoscillating modes. This allowance covers the time polynomial only.

| Cells 单元 | Degree 阶次 | Peak gate error 最大窗误差 nm |
|---|---|---|
| 12×2×2 | 1 | 17.619 |
| 6×1×1 | 2 | 4.015 |
| 4×2×2 | 3 | 4.741 |
| 6×2×2 | 3 | 2.075 |
| 6×3×3 | 3 | .746 |
| 6×4×4 | 3 | .266 |
| 6×6×6 | 3 | .501 |
| 12×6×6 | 3 | .0319 |
| 12×8×8 | 4 | .00483 |

The first two rows have the same 324 free coordinates and node
locations as the primary tetrahedral grid. Connectivity, quadrature
and basis matter. The quadratic tensor result is below the illustrative
threshold here. Increasing transverse counts alone from four to six
at fixed cubic order and six axial cells increases the error. These
post hoc results leave the eighth primary failure unchanged.

第八次已用输入改用三维对角质量洛巴托元，三个方向独立驱动，按读数轴
分别滤波。多项式插值角频率不超过 α 时直接用六状态矩阵指数，覆盖
临界与过阻尼，较高时采用解析斜坡。另以小型全阶张量特征解逐模态
矩阵指数核查。对传播时长坐标作傅里叶变换得到上式，正权积分不超过
t，沿用原余弦插值界，仅控制时间多项式。表前两行与原四面体均有
324 个自由度且节点位置相同，连接、求积与基函数仍影响结果。二阶
在此例低于示例门槛。三阶轴向六格时，横向仅从四格增至六格反而增大
误差。均为事后对照，不改变原主检验失败。

### Exact mass and exact strain quadrature / 质量与应变积分

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_wave_quadrature
```

Keep 13×3×3 nodes and the same eighth pulse. In a degree-p element
of length h only the top Legendre self-product in the line mass
misses Lobatto exactness. Its quadrature norm squared q=h/p becomes
h/(2p+1). With v the nodal polynomial times its weights, add
(h/(2p+1)−q) vvᵀ/q² to the local mass. Gradient and derivative
products are already exact. Apply this correction independently to
the inertia and to undifferentiated directions in the strain energy.
Include the prescribed nodes when computing rigid-translation loads.
They remain the same in all four choices at fixed degree. Tests
integrate a polynomial field's kinetic and strain forms analytically
and compare diagonal rules against polynomial time propagation.

| Degree 阶次 | Inertia 惯性 | Lobatto strain 应变 | Exact strain 精确应变积分 |
|---|---|---|---|
| 1 | Lobatto | 17.619 | 18.547 |
| 1 | Exact | 34.613 | 24.381 |
| 2 | Lobatto | 4.015 | 4.914 |
| 2 | Exact | 21.151 | 10.627 |

Peak three-axis gate error in nm. Subtract both single changes from
the joint change **as vectors within each gate**. The largest such
interaction is 18.920 and 15.696 nm respectively. At degree two,
exact integration of both forms puts gate five above 10 nm although
all other gates remain below. This isolates numerical choices on
one used case. Exact integration leaves spatial approximation error.

沿用第八次输入及 13×3×3 节点。一维质量阵中仅最高阶勒让德多项式
自乘超出洛巴托精度，按上式作秩一修正，梯度与导数乘积已精确。
对惯性和应变能中未求导方向分别切换积分。刚体平移载荷计入指定位移
节点，同阶四种方案保持不变。另以解析多项式动能及应变能、多项式
时间推进核查。表列三轴窗误差峰值，单位 nm。逐窗按向量取两项
共同变化减去两个单项变化，最大交互范数分别为 18.920 和
15.696 nm。二阶两项均精确时第五窗超 10 nm，其余低于门槛。
精确求积仍有空间近似误差，保留第八次原失败。

### One location across six gates / 六窗共用同一测点

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_wave_location --y-mm 24 --z-mm 4 --tolerance-nm .002
```

Move the eighth pulse probe on the free tip by at most 24 mm in y
and 4 mm in z, an illustrative rectangular region. The lateral distance
stays at least 77 mm. A side effect could reach the final gate only
within about 76.6812 mm of a side. Thus all locations have the same
continuum reference. Use the modal sum and its tail. Compute all
filtered tip nodes before interpolation, changing the previous nominal
Green differences by less than 1.5×10⁻²¹ m in the recorded run.

At each fixed point take the maximum three-axis error norm over all
six gates. Find both extrema of that maximum. Split at element edges,
convert each biquadratic vector field to Bernstein form from nine
values, and use the convex hull property. The maximum control norm
bounds a gate above. Distance from zero to the component box bounds it
below. Maximize each over gates. Subdivide where the best sampled
minimum or maximum could change most. Include the modal tail norm on
both sides. Return sampled witnesses and keep unresolved intervals if
the split budget runs out. Exclude rounding and eigensolver error.

| p | Inertia 惯性 | Strain 应变 | Minimum 最小 nm | Maximum 最大 nm |
|---|---|---|---|---|
| 1 | Lobatto | Lobatto | 17.514–17.516 | 17.829–17.830 |
| 1 | Exact | Exact | 24.081–24.084 | 24.735–24.736 |
| 2 | Lobatto | Lobatto | 3.905–3.907 | 4.215–4.216 |
| 2 | Exact | Exact | 10.622–10.625 | 10.656–10.657 |

With quadratic exact integration even the best placement in this
box remains above 10 nm. The quadratic Lobatto result stays below
throughout. This is a post hoc tensor comparison on synthetic data.

在自由端面把第八次测点沿 y、z 分别移动至多 24、4 mm。各点离侧面
至少 77 mm，终窗时受侧面影响要求约 76.6812 mm 以内，故连续体
参照相同。先滤波端面节点再插值，原标称误差在此次计算中变化小于
1.5×10⁻²¹ m。固定同一位置取六窗三轴误差范数峰值，再求该峰值的
最小和最大。按单元切开，每区九点值转为双二次伯恩斯坦控制向量。
最大控制范数给上界，原点到分量盒距离给下界，分别跨窗取最大。
优先细分最可能改变极值的区域，保留实际采样位置及未决区间。两端
计入模态尾项，不含舍入与特征求解误差。二阶精确积分在全域超出
10 nm，二阶洛巴托在全域低于该值。仅合成事后比较。

### Tetrahedral position witnesses / 四面体位置见证

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for option in '' '--n 24' '--k 4'; do
  python -Werror -m benchmarks.base_probe_wave_locus $option
  python -Werror -m benchmarks.base_probe_wave_locus $option --mirror yz
done
```

Clip each free-tip triangle by the same position box in barycentric
coordinates. The six gate error vectors are affine within each
clipped polygon using the modal reference. The peak norm is convex
there, so its maximum occurs at a vertex. For the minimum, project
the current largest error vector onto its unit direction. This is an
affine lower support for the peak everywhere on that polygon. Seek a
convex combination of vertices minimizing the largest support via a
linear program. Evaluate the proposed point with the original norms.
Also normalize the nonnegative dual weights on supports, then take
the smallest weighted sum over vertices to obtain a lower bound.
These checks need no exact LP optimum. Retain the bounds if iteration
stops early. Include the modal tail but omit floating-point errors.

| Grid 网格 | Mirror 镜像 | Best peak 最优峰值 nm | Worst peak 最差峰值 nm |
|---|---|---|---|
| 12×2×2 | none | 22.826–22.827 | 36.468–36.469 |
| 24×2×2 | none | 11.102–11.104 | 22.182–22.183 |
| 12×4×4 | none | 20.970–20.971 | 38.648–38.649 |
| 12×2×2 | yz | 51.667–51.668 | 93.211–93.212 |
| 24×2×2 | yz | 36.420–36.421 | 63.172–63.173 |
| 12×4×4 | yz | 53.282–53.283 | 83.265–83.266 |

Even allowing a fixed location anywhere in this box, all six meshes
still exceed the eighth pulse's illustrative 10 nm limit. In
base_history, at (y,z)=(85.360375,85) mm on the default 24×2×2
mesh the largest error is 11.1031 nm in gate four.

沿用前节位置盒，以重心坐标裁剪端面三角形。每个多边形内六窗误差
向量均为仿射，峰值范数为凸函数，最大值可查顶点。最小值用当前
最坏窗的单位误差方向构造仿射下支撑。在线性规划中寻找顶点凸组合
以降低最大支撑值。候选点按原范数求值。另归一非负对偶权重后求各
顶点加权支撑最小值作下界，无需假定线性规划精确最优。提早停止时
保留区间。计模态尾项，未认证浮点误差。六档任取一个共用测点仍超
10 nm。24×2×2 标准剖分在 (85.360375,85) mm 复算得第四窗最坏
11.1031 nm。保留原留出失败。

### Can a positive footprint hide a failure? / 正权测区会掩盖失败吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_wave_locus --n 26
for n in 12 24 25 26 27 28; do
  python -Werror -m benchmarks.base_probe_wave_weights --n "$n"
done
python -Werror -m benchmarks.base_probe_wave_weights --pair
python -Werror -m benchmarks.base_probe_wave_weights --emit-pair | os-physics --analysis base_history - --fields count,relative_probes/0x/candidates/0/predicted_m
```

On the same position box allow **one** nonnegative, normalized spatial
distribution shared by all gates and axes. Each interior point equals
a convex combination of the clipped vertices in its own triangle,
preserving position and all six vector readings. Thus allowing all
vertices together covers every distribution including point masses.
Apply the preceding support bounds to this combined set. For a fixed
centroid at (103,81) mm use two additional equality constraints after
mapping the box to [−1,1]². Subtracting any linear function of the
normalized position leaves the objective's lower support unchanged
in expectation. Use the equality multipliers for its slopes. Cancel a
candidate centroid residual e by adding mass ‖e‖∞ at −e/‖e‖∞ via the
four corners and renormalizing. As before, exclude rounding error.

| Axial cells 轴向格 | Free centroid 自由中心 nm | Fixed centroid 固定中心 nm |
|---|---|---|
| 12 | 22.760–22.763 | 24.540–24.541 |
| 24 | 10.536–10.537 | 11.642–11.643 |
| 25 | 10.069–10.072 | 11.159–11.160 |
| 26 | 9.640–9.641 | 10.790–10.791 |
| 27 | 9.242–9.243 | 10.543–10.544 |
| 28 | 8.872–8.873 | 10.339–10.340 |

These are best achievable peak error norms at 2×2 transverse cells.
At 26 axial cells even the best single location gives 10.183–10.184
nm. But 2 mm squares at (80,84) and (126,78) mm weighted .707 and
.293 give 9.88653 nm in the worst gate. Their means equal centre
readings by checked affine coverage. Their joint centroid moves.
With the nominal centroid fixed no nonnegative common weighting
achieves 10 nm on this mesh. This example uses the scored pulse
afterwards and does not revise any holdout.

在同一位置盒允许全部轴、全部窗共用同一非负归一权重。各点可由
所在裁剪多边形的顶点凸组合表示，同时保持位置与读数，故合并全部
顶点即可覆盖含点质量的任意分布。固定中心时将坐标归一至
[−1,1]²，增加两个均值等式。下支撑减去坐标线性项后均值不变，
斜率取等式乘子。候选中心误差按上式由四角反向配重校正。未计舍入。

表列横向 2×2 时可达最小峰值。轴向 26 格任意单点至少 10.183 nm，
但中心在 (80,84)、(126,78) mm 的两个边长 2 mm 方斑按 .707、
.293 加权后峰值仅 9.88653 nm。已核对各斑的仿射覆盖。此时联合
中心移位。若中心固定在原测点，任意共同非负权重仍超 10 nm。
本例为已用输入上的事后分析，保留原失败。

### Minimum footprint displacement / 最小权重中心偏移

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 12 25 26 27 28 29 30 31 32; do
  python -Werror -m benchmarks.base_probe_wave_centroid --n "$n"
done
python -Werror -m benchmarks.base_probe_wave_centroid --n 30 --tolerance-mm .000001 --check
for n in 29 30 31; do
  python -Werror -m benchmarks.base_probe_wave_weights --n "$n" --tolerance-nm .000001
done
```

For the preceding common footprint, minimize Euclidean displacement
from the nominal centroid subject to all six norms ≤10 nm. First
search for a feasible seed with the modal tail deducted from the
limit. If none is found, exclude only if the minimum peak lower bound
exceeds the limit plus tail. Otherwise keep unresolved.

Generate linear supports for both the displacement and the largest
current gate norm. For each gate support subtract 10 nm plus the tail.
At a feasible distribution the resulting function is nonpositive.
Use nonnegative dual weights whose displacement subset sums to one.
The minimum weighted support sum over vertices is then a lower bound
on displacement. For the upper bound mix the trial distribution back
toward the seed until the convex peak allowance fits the limit minus
the tail. The bracket includes the modal tail, excluding arithmetic,
projection and eigenanalysis errors.

With two cells across each transverse dimension, axial counts 12 and
25 remain excluded. For 26, 27, 28, 29 cells the minimum shifts in mm
fall in [5.1707,5.1708], [1.4718,1.4719], [.5287,.5294],
[.2505,.2509]. At 30 cells the nominal centroid gives a best peak of
10.0006412 nm. A shift of **1.0155–1.0165 µm** suffices at the lower
threshold of feasibility. Replaying the upper witness with base_history
and all candidate projections gives a peak allowance of 9.999999975 nm.
This margin is numerically small. At 31 cells the fixed-centroid
minimum is 9.86004 nm or less. These are post hoc distributions on
the same synthetic input, without a monotone grid or device claim.

沿用共同正权分布，求满足六窗误差范数均不超 10 nm 所需的最小中心
欧氏偏移。先寻找扣去模态尾项后仍可行的分布。若未找到，仅当峰值
下界超过门槛加尾项才排除。对偏移范数及当前最坏窗分别取线性支撑。
窗口支撑扣除门槛与尾项后在可行分布下非正。用非负乘子组合，使
偏移项乘子之和为一，再取顶点最小值得下界。试探分布与已知可行
分布混合，按凸性满足扣尾后的限制，得到上界。

横向 2×2，轴向 30 格时固定中心最优峰值约 10.0006412 nm。最小偏移
落在 1.0155–1.0165 µm 内，上界候选按所有投影重算得 9.999999975 nm，
余量很小。31 格时固定中心已可低于门槛。未认证舍入、投影和特征
求解误差，未假设网格单调，保留原失败。

### Direct time integration of the eighth pulse / 第八次脉冲直接时间积分

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for order in 14 20 24; do
  python -Werror -m benchmarks.base_probe_wave_direct --n 30 --order "$order"
done
```

Use the same mass, stiffness and base loads, with no eigenvectors or
modal time solution in the reference. Break at drive and gate knots,
then step by at most 25 µs. Expand displacement, velocity and each
tip sensor as Taylor polynomials in local time divided by step length.
Integrate each sensor polynomial exactly over the step.

For degree p ≥ 2, the residual in scaled time has only the term
−(p+1) times the discarded coefficient times the scaled time to p.
The drive is affine. The homogeneous mechanical flow contracts the
norm sqrt(uᵀKu + vᵀMv) because damping dissipates energy. Sum the
discarded mechanical coefficient norms over steps and multiply by
sqrt((K⁻¹)ᵢᵢ) for each displacement component. Each stable lag filter
has unit gain or less in the uniform norm. Add the sum of its own
absolute discarded coefficients. This component bound also covers
gate means and convex spatial averages.

At 30×2×2 the maximum vector truncation estimates are 1.02e−19,
2.57e−27 and 9.59e−33 m or less. Differences from the modal calculation
at all tip nodes level off around 2.09e−18 m. The estimates assume
exact arithmetic and exclude spatial, assembly and projection errors.
This check on the used synthetic pulse does not change either holdout.

沿用质量、刚度及基座载荷，在物理坐标中独立求时间解。按载荷折点和
窗边分段，步长至多 25 µs。以步长归一化局部时间，递推位移、速度和
端面各传感器的泰勒多项式，对示值多项式精确积分。载荷分段仿射，
p ≥ 2 阶时归一化方程残差只余 p 次项，其系数为下一阶系数乘 −(p+1)。
阻尼使齐次力学能量范数不增，各步弃项能量范数之和乘对应静柔度
对角元平方根即分量位移界。各滞后滤波器一致范数增益至多为一，
再加本身各步弃项绝对值之和。窗均及凸组合仍适用。

30×2×2 下三档时间截断估计见上，端点与模态法之差停在约 2.09e−18 m。
未覆盖舍入、装配、投影和空间误差。仅为已用合成输入复核，保留原失败。

### Joint delay and tip position / 共同延迟与端面位置

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 12 24 26 30; do
  python -Werror -m benchmarks.base_probe_wave_offset --n "$n" --delay-us 20 --cells 8
done
```

Fit one prediction point anywhere in the same 48 by 8 mm region and
one common prediction delay in [0,20] µs to the nominal eighth target.
Keep all widths, the original drive and the initial lag states fixed.
Only the nominal target needs the continuum side-arrival condition.
Shift all gates together without resetting filters.

On each time step bound the sensor slope by summing absolute derivatives
of polynomial terms in normalized time, converting to physical seconds,
and adding the displacement and sensor error estimates divided by lag
time. For a fixed-width average its second derivative in the delay is
the difference of closing and opening slopes divided by width. Bound
the chord error by the resulting norm bound times delay interval length
squared over eight. At each clipped triangle use all joint convex
combinations of vertices at both ends of a delay interval for a lower
bound on the best peak. Only a single position at one delay witnesses
the upper bound. Include continuum modal tail and direct time truncation
on both ends. Floating point, mesh assembly and projection errors remain
outside these estimates. No new data or rescore.

| Axial cells 轴向格数 | Best peak 最优峰值 nm | Worst peak 最坏峰值 nm |
| --- | --- | --- |
| 12 | 22.819–22.827 | 42.629–42.638 |
| 24 | 11.095–11.104 | 26.296–26.304 |
| 26 | 10.176–10.184 | 25.158–25.166 |
| 30 | 8.685–8.693 | 23.407–23.415 |

对第八次原目标，允许预测在 48×8 mm 区域内任取一个位置，所有窗共同
延迟 0 至 20 µs。窗宽、驱动、初始示值不变，不重置滤波器。连续体侧面
到达条件仅用于原目标。各步示值多项式导数取绝对系数和，再加位移与
示值误差除以滞后时间，得示值斜率界。窗均对延迟的二阶导为两端
斜率差除以窗宽，线性插值误差界再乘子区间长度平方的八分之一。
每个裁剪三角形将时段两端顶点任意混合求最优峰值下界，上界用同一
位置和时钟见证。含模态尾项与时间截断，未计浮点、装配和投影误差。
本例是事后分析，不改变留出结论。

### Common clock scale / 共同钟速

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 12 24 26 30; do
  python -Werror -m benchmarks.base_probe_wave_offset --n "$n" --stretch --cells 16
done
python -Werror -m benchmarks.base_probe_wave_offset --stretch --n 24 --cells 16 --emit |
  os-physics --analysis base_history - --fields relative_probes
```

Move the last prediction edge T by δ ∈ [−20,20] µs, scaling every
edge t by 1+δ/T. Drive and sensor constants keep their physical values.
For gate mean A and affine width w, (wA)″ = wA″ + 2w′A′. Bound the
left side by endpoint slope bounds times squared endpoint speeds
(t/T)². Bound |A′| by closing speed times the maximum absolute sensor
slope across the swept gate, by differentiating the average on a
unit interval. Use the shortest width for the denominator.

The same point and clock fit gives minimum peak brackets in nm of
[20.929,20.936], [9.846,9.870], [9.092,9.102] and [7.870,7.879]
in axial count order. At 24 cells, δ = −15 µs and yz ≈ (92.8812,85)
mm replay at 1.732, 7.026, 9.261, 9.869, 9.730, 9.869 nm. Thus a
change of clock model and location can mask the discrepancy here.
The scale change is hypothetical, with no measured calibration basis.
Same exclusions and used synthetic target as above.

以原点固定的共同钟速替代整体延后。末沿 T 的偏移 δ 可取 ±20 µs 内
任意值，所有沿 t 按 1+δ/T 缩放，驱动与滞后时间常数不动。窗宽 w
随偏移线性变化，窗均 A 满足 (wA)″ = wA″ + 2w′A′。左边由两端斜率界
乘各自速度平方控制，A′ 由闭窗速度乘扫过区域最大斜率控制，分母取
最短窗宽。上列四档中 24 格已可低于 10 nm，例为末沿提前 15 µs、
位置约 (92.8812,85) mm。钟速是假设，缺实测依据，不能改判原结果。

### Minimum clock change / 最小钟速变化

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 12 24 26 30; do python -Werror -m benchmarks.base_probe_wave_clockfloor --n "$n"; done
python -Werror -m benchmarks.base_probe_wave_clockfloor --n 24 --focus-us 10.1 10.2 10.3
python -Werror -m benchmarks.base_probe_wave_clockfloor --n 26 --focus-us 1.2 1.3
python -Werror -m benchmarks.base_probe_wave_clockfloor --n 26 --y-mm 4 --z-mm 4
```

Find the smallest absolute final edge shift satisfying the 10 nm limit
with a single freely placed point and a common time scale. Search both
signs, in increasing cost intervals, without assuming monotone error.
Discard a cell only if the joint convex relaxation exceeds the cap plus
all allowances. Bisect the original chord, keeping its original error
allowance throughout. Stop at the requested width or after eight splits
per path. Accept a witness only if its interpolated peak plus allowances
fits the cap. Retain any undecided lower-cost interval in the bracket.
Extra knots trigger direct reintegration and new chord allowances.

In the 48 by 8 mm box, 12 cells are excluded for ±20 µs, 30 need
no change. At 24 and 26 cells the original brackets [10.166,10.215]
and [1.240,1.270] µs miss the requested .01 µs width. With extra knots
they narrow to [10.1875,10.19375] and [1.25625,1.2625] µs, about
3135 and 387 ppm. The upper witnesses advance the last edge and move
12.86 and 16.32 mm respectively. With the smaller 8 by 8 mm box even
26 cells are excluded. These are conditional numerical thresholds on
the used synthetic case, with the same omissions as above.

允许单点在前述矩形内移动，求满足 10 nm 所需的最小末沿绝对偏移。
两种符号均从小到大分段搜索，不假定单调。联合凸松弛超过门槛加余量
才排除。每条路径二分原弦至指定宽度或八次，始终保留原余量。
只有插值峰值加余量满足条件才作见证，未决低成本区间保留在下界。
额外节点触发重新积分。12 格在 ±20 µs 内无解，30 格无需改钟。
24、26 格初算均未达到 .01 µs 分辨率，补点后分别约需 3135、387 ppm，
见证点移动约 12.86、16.32 mm。将范围缩至 8×8 mm 后 26 格也无解。
仅作合成事后误差分析，数值限制同上。

### Damped side arrival / 阻尼下的侧面到达

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 2 3 4; do python -Werror -m benchmarks.base_probe_wave_side --k "$k"; done
python -Werror -m benchmarks.base_probe_wave_side --n 24
```

Use the eighth drive and x lag, extending observation past the original
gates. At y=103 mm take the axial mean over z=81±1 mm minus the mean
over z=90±4 mm or 90±1 mm. No y-side signal reaches either strip
through 3350 µs. Thus use plane strain in xz for the continuum axial
component, with decoupled y motion. The first possible z-side arrival
is 3291.402943 µs. Both references retain the same slab reading through
the gates (earliest possible arrival 3369.285285 µs). The lag initial
states cancel.

Apply the preceding axial strip velocity estimate with area .12×.18 m²,
jerk hypot(1.6,1.1)/.00045 m/s³ and lag 110 µs. Mass damping dissipates
energy also for the differentiated equation. The broad reference gives
the stronger bound on both true differences. The discrete calculation
uses the full three-dimensional direct recurrence and exact piecewise
linear strip averages by splitting at every mesh edge. Half the absolute
change between references, after time allowances, also bounds the
larger absolute error from below. Same numerical exclusions as above.

| Gate 窗 µs | Absolute ceiling 真值模上限 nm | 12×2×2 | 24×2×2 | 12×3×3 | 12×4×4 |
| --- | --- | --- | --- | --- | --- |
| 3290–3291 | 0 | 7.855 | 5.978 | 1.284 | −6.417 |
| 3291.5–3292 | 1.582e−7 | 7.854 | 5.984 | 1.283 | −6.427 |
| 3300–3310 | .04026 | 7.847 | 6.046 | 1.275 | −6.539 |
| 3340–3350 | 4.137 | 7.856 | 6.253 | 1.259 | −6.855 |

Broad-reference predictions in nm. At 12×3×3 the last gate remains
undecided. The early signal changes sign with transverse refinement.
These synthetic contrasts do not revise the registered gates.

沿用第八次驱动和 x 滞后，在原窗之后取 y=103 mm，z=81±1 mm 轴向均值
减 z=90±4 或 90±1 mm 均值。观察期内 y 侧面尚未到达，连续体轴向
分量可按 xz 平面应变处理，y 分量解耦。主带 z 侧面影响最早约
3291.403 µs，两参考带至 3369.285 µs 前仍同值。初始示值相消。
沿用条带速度界，面积、初始加加速度、滞后见上。质量阻尼在微分后
仍耗能，宽参考界适用于两者。离散用三维直接递推，沿网格边切开
线性积分。两参考差扣时间余量后的一半也是较大绝对误差的下界。
表中为宽参考结果，横向加密可使提前信号反号，12×3×3 最末窗未决。
不改动原合成留出。

### A root-compatible load split / 满足根部约束的载荷分解

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_wave_side --k 3
```

Retain the previous estimate. For an independent improvement, take
the same causal cut at age h, then split the **truncated** acceleration
profile in space. Let A be the plane elastic operator per density with
clamped root and free remaining edges. Let d be the unit xz drive
direction, L the length and H the height. For b>0 write d=f+g with

    g = d exp(−x/b),    f = d(1−exp(−x/b)).
    ‖g‖ ≤ √(Hb/2),    ‖A^(1/2) f‖ ≤ c √(H/(2b)),
    c² = 1920 dₓ² + 640 d_z².

The second bound follows by integrating the strain energy. Only
the essential root constraint applies to the form domain. For f,
each mass-damped scalar mode excited by a unit velocity impulse
retains speed at most one by energy decay. Thus the velocity propagator
also contracts in the elastic form norm, by summing squares weighted by
eigenvalues. For g differentiate in time as before. At each observation
time these two contributions bound the velocity form norm by

    J h² c √(H/(2b))/2 + 2 J h √(Hb/2).

Choose b=ch/4 for h>0. Relative to 2Jh√(LH) this gains √(ch/(2L)).
Keep the old velocity L² estimate, so the trace bound gains its square
root. At h=0 take zero. The gate formula now uses exponent 4.75 with
denominator factors 2.75, 3.75, 4.75 and an extra (c/(2L))^.25.
Both estimates concern the same continuum solution. No truncation in
space or alteration of the numerical forcing is involved.

The last gate ceiling drops from 4.137 to 1.074 nm or less. The
12×3×3 reading of 1.259 nm therefore has at least .185 nm discrepancy
under the same numerical assumptions. The previous unresolved entry
is preserved under its original bound.

保留旧界。对每一时刻先作相同的因果时间截断，再沿长度分解空间载荷。
L 为长度、H 为高度、d 为 xz 单位驱动方向。上式 f 在固定根部为零，
满足能量空间约束，其弹性能量范数按应变积分估计。质量阻尼下各模态
单位初速度响应的速度模至多为一，按特征值加权求和，速度传播在弹性
能量范数下也不扩张。余项 g 沿用时间微分法。取 b=ch/4 得梯度界
相对因子 √(ch/(2L))，不改速度体积分界，故端面迹界再开平方。
只改变证明，数值模型载荷不变。末窗上限从 4.137 收紧至 1.074 nm
以内，原未决 12×3×3 结果按新界至少偏差 .185 nm。数值限制同前。

### A depth test for the seventh mixed contrast / 第七次混合读数的深度检验

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_arrival_reference --axial 32
python -Werror -m benchmarks.base_probe_arrival_reference --axial 32 --tangent
```

Apply the root-compatible split to the three-dimensional seventh pulse
with L=.2, V=.002, J=hypot(3250,2000) and the x,y jerk direction.
For truncated relative velocity use

    U = √V J h²/2,  B = 2√V J h √(ch/(2L))

as upper bounds on the volume norm and elastic form norm, respectively.
For axial velocity this gives the trace bound W√(2UB/40). For the
tangential tent let depth s=L−x. For any positive inverse length a use

    g = (1−as) exp(−as),  G = −s exp(−as),  ∂ₓG = g.

Integrate ∂ₓ(g w vᵧ) from the fixed root. Replace ∂ₓvᵧ by
2εₓᵧ−∂ᵧvₓ. Integrating the latter term by parts first in y, then in
x using G, gives −G(∂ᵧw)∂ₓvₓ under the integral. Boundary terms vanish
because the tent vanishes on its edges, G=0 at the tip and v=0 at
the root. The elastic form controls the **sum** of 640 times squared
engineering shear and 1600 times squared axial strain, integrated over
volume. Using squared depth norms of ∂ₓg, g, G on the half-line gives

    W U √(5a/4) + B √(W²/(4a×640) + D²/(4a³×1600)).

Integrate each age power separately as above. Take the smallest bound
across 241 rates from 10 to 10⁷ m⁻¹ and the previous bounds. All rates
are valid, and no claim of a continuous optimum is needed.

At 32×4×4 the first gate ceilings fall to .09144 and .33007 fm
(axial and tangential). In the second gate the axial ceiling falls
from 230.23 to 19.02 fm. The original 12.692 fm remains unresolved,
but the wide-reference 71.463 fm now exceeds the ceiling by over
52.44 fm. Polynomial propagation error is included in the discrepancy
floor. Assembly and arithmetic error are excluded. Both holdouts stand.

将根部指数分解用于第七次三维混合对比，U、B 分别为速度体范数和弹性
能量范数界。轴向沿用迹不等式。切向用深度函数 g，积分 ∂ₓ(g w vᵧ)，
将 ∂ₓvᵧ 换成工程剪应变减 ∂ᵧvₓ。后项先沿 y、再用 G 沿 x 分部积分，
帐篷边缘为零、端部 G 为零、根部速度为零。弹性能量同时控制剪切与
轴向应变平方加权和。深度范数用半无限积分上界，得上式。分别积分
各时间幂次，逐窗取 241 档正衰减率和原界中的最小值。

32×4×4 首窗轴向、切向界降至 .09144、.33007 fm。次窗轴向界收紧到
19.02 fm，原 12.692 fm 仍未决，宽参考 71.463 fm 已超界 52.44 fm
以上。偏差下限含多项式传播余量，未计装配和浮点误差。保留两次留出失败。

### A silent continuation / 不改变观测的载荷延拓

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_arrival_reference --axial 32
python -Werror -m benchmarks.base_probe_arrival_reference --axial 32 --tangent
```

At each instant t and h=t−d>0 in the seventh mixed-velocity proof,
continue the drive after h by the negative time reflection of its
first ramp until 2h, then put it to zero. The added motion cannot
reach the signed mixed reading at t. This is an estimation device
at each instant, with no change to the numerical input. The extended
acceleration has zero integral, L¹ norm Jh² and variation 4Jh.
Its primitive has L¹ norm Jh³/3.

This pulse is undamped. In the smooth spatial part f integrate the
velocity convolution by parts. The derivative of each modal cosine
has magnitude at most its frequency. The primitive vanishes at both
ends of the convolution. Bound the remaining g part by the acceleration
L¹ norm. This gives the volume velocity estimate

    J √(V/L) [h³c/(3√(2b)) + h²√(b/2)].

Use b=ch/3. For the form norm use the preceding split with the new
L¹ norm and variation, choosing b=ch/4 independently. The resulting
U and B are √V J h² √(2ch/(3L)) and √V J h √(8ch/L). Apply the same
axial and tangential depth inequalities and integrate each time power.

At 32×4×4 the second gate ceilings fall to 3.428 and 5.878 fm.
The original axial value exceeds the new bound by over 9.26 fm.
The original tangential value remains unresolved, while the wide
reference misses by over 14.70 fm. All original estimates remain
available. Same numerical caveats apply.

第七次无阻尼混合读数的证明中，每个时刻分别将原斜坡在因果截断点 h
之后反向取负延至 2h，再置零。延拓部分不可能影响当前混合读数。
新加速度积分为零，绝对积分 Jh²、总变差 4Jh，原函数绝对积分 Jh³/3。
对空间平滑部分的速度卷积分部积分，各模态余弦导数模不超过角频率，
故可用原函数积分和弹性范数，余项沿用加速度积分。速度与应变分别
选 b=ch/3 和 ch/4，得上列 U、B。逐时刻估计，不改变数值输入。
次窗轴向和切向上界分别 3.428、5.878 fm，原轴向已超界，切向仍未决，
宽参考切向至少偏 14.70 fm。保留原界与数值限制。

### A joint spectral and depth estimate / 频谱与深度联合界

```sh
python -Werror -m benchmarks.base_probe_arrival_resolvent --count 100
python -Werror -m benchmarks.base_probe_arrival_resolvent --count 10000
```

Again use a silent continuation of the seventh drive at each age h.
In time u=(time−h)/h and units Jh, follow the ramp 1+u on [−1,0] by

    −Σ Cₖ k exp(−ku)/(1−exp(−100k)),   0 < u ≤ 100,

then zero. Rates are 1,2,4,8,16 and coefficients −.05,.35,−.23,.51,−.08.
They sum to .5. These are post hoc test functions. The program checks
that the extension ends before the instant being bounded.

For x=ωh the cosine response uses at most the modulus of the Fourier
transform. With infinite tails this transform is

    F(x) = (1+ix−exp(ix))/x² − Σ Cₖ k/(k+ix).

Set r=.25, s=3 and M=√((1+r²x²)(s²+x²)/s). Bound |F|M/x by P.
Below .01 use the limit of F/x at zero, i(1/6+Σ Cₖ/k), and derivative
bound 1/24+Σ |Cₖ|/k² from the integral of the ramp with its constant
term removed. Use that derivative on a uniform grid through 1, taking
M at right endpoints. From 1 to 1024 take a log grid. For xF its
derivative in log x has modulus ≤3+Σ |Cₖ|k/2. M/x² decreases. Above
1024 bound xF by the modulus of its limit i(1+Σ Cₖ k) plus
(2+Σ |Cₖ|k²)/1024. Finite tails change P by at most
M(1)Σ |Cₖ| max(100,2k)/(exp(100k)−1), using
|1−exp(−100ix)| ≤ min(100x,2). Thus grid values alone never decide.

Let D be the constant unit drive direction, A the elastic operator per
density and dⱼ the mass-normalized expansion of D (volume L² norm).
Completing squares mode by mode gives

    Σ |dⱼ|² xⱼ²/(s²+xⱼ²) = inf_f (‖D−f‖² + h² ‖A^(1/2)f‖²/s²)
                           ≤ V c h/(L s).

Use the earlier exponential lift with b=ch/s. Therefore the velocity
satisfies ‖v‖²+(rh)²‖A^(1/2)v‖² ≤ N² h⁵, N=P J√(Vc/L).
The axial trace bound is W N h²/√(40r) by the product inequality.

For the tangential trace use u=(L−x_position)/h and profiles g(0)=1,
H(0)=0. In the preceding depth test retain the part g−H′ multiplying
(∂ᵧw)vₓ and integrate only H′ by parts in depth. The other term is
h H (∂ᵧw)∂ₓvₓ. Cauchy–Schwarz in the joint norm gives the bound
W N h² times the square root of

    ∫ [g′² + a g² + δ² ((g−H′)² + b H²)] du,
    a=1/(640r²), b=1/(1600r²), δ=h ‖∂ᵧw‖/W.

Extend the integral to infinity. For each gate average δ² with the
positive integration weights for h² (the gate factor at power four
divided by that at power two, times the squared norm ratio). Jensen's
inequality puts this average inside the square root with fixed profiles.
Call the average d. Use the decaying solution of

    g″ = (a+d)g − d H′,   H″ = b H + g′.

The integral is −g′(0) by parts. With p=√(b(a+d)), q=√(a+b+2p),
the stable characteristic factor is λ²+qλ+p. Substitution into both
equations gives −g′(0)=qp/(b+p). The test independently solves for
the decaying subspace. Truncating these profiles at the fixed root is
allowed since velocity vanishes there.

At 100 subdivisions per grid the second tangential gate is unresolved
at 6.714 fm. At 10000, P<.541 and the bound drops to 2.647 fm.
The 32×4×4 original value −2.75924 fm now misses by over .112 fm
including the polynomial propagation allowance. The third gate remains
unresolved. Bounds exclude floating point and assembly error.

对第七次混合读数逐时刻作不影响观测的延拓。以 h 为时间单位、Jh 为
加速度单位，按上式将五个归一化指数项接到原斜坡后，积分为零，检查
延拓在观测前已结束。试函数为事后选择。对 x=ωh，余弦响应以傅里叶
变换模控制。小于 .01 用 F/x 的零点极限和导数界，至 1 用同一导数界
及均匀网格，1 至 1024 用 xF 的对数导数界和对数网格，更高频用极限
加余项。另加有限尾修正。逐模态配方并代入长度 ch/s 的指数试函数，
得速度和弹性能量的联合界，轴向用乘积不等式。

切向采用两个深度函数 g、H，仅将 H′ 部分沿深度分部积分，余项保留
速度分量。按联合范数用柯西不等式，再以半无限积分控制。按 h² 的
正积分权重对 δ² 取平均，用平方根凹性。上列常系数方程的衰减解使
积分等于 −g′(0)，稳定二次因子给出闭式，另以稳定子空间核对。
100 格次窗切向仍未决，10000 格降至 2.647 fm，32×4×4 原值至少偏
.112 fm，第三窗仍未决。保留前述所有失败，未认证舍入和装配误差。

### Uniform line probes in base_history / 原生均匀线探头

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_wave_side --emit |
  os-physics --analysis base_history - --fields relative_probes
```

In a relative probe replace point_m with line_m (two distinct endpoint
triples in metres) and normal (a unit normal to the plane containing the
line). The existing axis is the displacement direction and may differ
from normal. All coordinates use the structure frame. For example,

```json
{
  "frame": "bench",
  "line_m": [[0.12,0.103,0.08],[0.12,0.103,0.082]],
  "normal": [1,0,0],
  "axis": [1,0,0],
  "tolerance_m": 1e-10,
  "windows_s": [[0.003290,0.003291]],
  "readout": {"tau_s": 0.00011, "initial_m": 3.1e-8}
}
```

Use this for planar linear tetrahedral skins. Select exterior triangles
whose three vertices lie within tolerance_m of the line plane. Project
them orthogonally onto that plane, ignoring zero projected area. Use
a tolerance appropriate to the mesh and smaller than separation from
other layers. Clip in the line parameter from 0 to 1 and integrate each
linear piece exactly by its midpoint. Average uniformly along the given
line in the plane. The single candidate combines nodal coefficients
before modal tail, lag, window sensitivity and log comparison. It need
not have three vertices. Shared edges with the same nodal support
count once. Positive-length gaps or overlaps with different support
leave candidates empty. Inspect coverage.missing and coverage.ambiguous
for parameter intervals and coverage.pieces for contributing triangles.
Small geometric offsets can change coverage. No rounding certificate
or finite cross-line width is implied.

The command returns the active, narrow and broad readings separately.
At 12×2×2 active minus broad gives 7.85505, 7.85414, 7.84705 and
7.85582 nm, consistent with the independent direct time calculation.
The pre-arrival false signal remains.

在 base_history 的 relative_probes 中用 line_m 和 normal 替代 point_m。
前者为两个端点，单位米，后者为含线平面单位法向。axis 仍表示位移
方向，均用结构坐标系。选取三顶点距该平面均不超 tolerance_m 的外表面
三角形，沿法向投影，略去投影面积为零者。适用于平面线性四面体表皮，
容差应小于与其他层的间距。按 0 至 1 线参数裁剪，每个仿射片用中点
精确平均，再合并节点系数进行模态截断估计、滞后、窗敏感性及日志
对比。共边节点支撑相同只算一次，候选节点数可超过三。正长度缺口或
不同支撑重叠均不报预测，见 coverage.missing 和 coverage.ambiguous。
不含横向宽度及几何舍入认证。命令分别给出主带、窄参考、宽参考。
主带减宽参考复现前述提前信号。

### Native planar patch means / 原生平面测区均值

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_arrival_aperture --emit |
  os-physics --analysis base_history - --fields relative_probes
```

Use patch_m in place of point_m in a relative probe. Supply the
origin corner and both adjacent corners of a parallelogram as
three xyz triples in metres. For example the first patch above has
`"patch_m": [[0.2,0.07299,0.05599],[0.2,0.07301,0.05599],[0.2,0.07299,0.05601]]`.
Axis, lag, frame, tolerance and windows
keep their previous meanings. The plane follows from the two edges.

Orthogonally project exterior faces whose vertices all lie in the
plane tolerance, clip in unit patch coordinates, and integrate linear
traces at fan triangle centroids. The program uses rational arithmetic
for this geometry after conversion to binary64. A positive area gap
or overlap leaves candidates empty. The summed_fraction counts
multiplicities and is rounded for output, so inspect complete and
overlapping_faces as well. Pairwise overlap checks can be expensive
on large patches. Final weights and the dynamics use floating point.

Subtract x_73_51 and x_53_56 from x_73_56 plus x_53_51 in the emitted
example. The 12×2×2 mixed readings are 1.669485, 1.669476, 1.574328 nm.
The first two exceed the preceding continuum bounds. This reproduces
the old small-square result without requiring a single covering face.

用 patch_m 替代 point_m，依次给出平行四边形原点和两个相邻角点，
均为结构系 xyz 米。由边确定平面，选取顶点均在容差内的外表面，
正交投影至单位测区坐标后裁剪，以三角扇形心积分线性场。几何在
输入转为双精度后用有理数计算，正面积缺口或重叠均不报预测。
summed_fraction 含重复面积并经过舍入，还须看 complete 与
overlapping_faces。大测区逐对检验可能较慢。最终权重及动力学
用浮点。上述四斑示例复现原混合读数，首两窗仍超界。

### Spatial response tables / 空间响应表

```sh
python -Werror -m benchmarks.base_probe_arrival_aperture --emit --tangent |
  os-physics --analysis base_history - --fields relative_probes
```

For a patch probe supply optional response_uv with strictly increasing
unit coordinates along the first and second edges, each covering [0,1].
The entry values[i][j] is the relative sensitivity at u[i], v[j].
Use a nonnegative table with some positive response. Example for a
tent along the first direction and uniform second direction,

```json
{"response_uv":{"u":[0,0.5,1],"v":[0,1],"values":[[0,0],[1,1],[0,0]]}}
```

Clip each face fragment again at the response grid lines. The bilinear
interpolant times a linear displacement has degree at most three.
Integrate it with rational triangle weights −27/48 at the centroid
and 25/48 at each permutation of (3/5,1/5,1/5). Normalize by integrated
sensitivity. Full geometric coverage is required even in dark cells.
Uniform rescaling leaves the reading invariant in exact arithmetic.
Grid calibration, interpolation error and true spatial support remain
the caller's responsibility.

The synthetic tent example gives mixed y readings of −3.184187,
−3.184179 and −3.195361 nm for the three gates. Use the same signs as
above, replacing x with y. No measured response is implied.

可选 response_uv 用平行四边形两条边的归一化坐标，u 和 v 均从 0 严格
增至 1，values[i][j] 是相应点非负灵敏度，至少一项为正。按响应网格
再次裁剪面片，双线性插值乘线性位移最高三次，用上列有理权重精确积分
后除以灵敏度积分。零响应格也要求几何全覆盖。未估计响应标定、插值
及真实测区误差。示例为第一方向帐篷、第二方向均匀的合成权重，
沿用上节四斑符号，改读 y 分量。

For large arrays of relative probes, list those sharing windows,
lag time and window_bounds together. Consecutive covered probes with
these identical inputs reuse the last integrated modal response within
one base_history evaluation. Geometry, axis, initial indication, logs
and tail projections still apply separately to each channel.

大量探头共用窗口、滞后时间和 window_bounds 时可相邻列出。
同一次 base_history 内连续覆盖探头的三项参数相同即可复用上次
模态积分。几何、方向、初始示值、日志和尾模态投影仍逐通道处理。

### Damping during a silent continuation / 延拓期间的阻尼

```sh
python -Werror -m benchmarks.base_probe_wave_damped_bound --count 32
python -Werror -m benchmarks.base_probe_wave_damped_bound --count 1024
```

For the eighth side strips use the negative reflected ramp through
2h. Consider the energy state (ωq,q′) in each mode. The undamped state
at 2h has norm equal to the modulus of the acceleration transform at
that frequency times its modal coefficient. For x=ωh the transform
in units Jh² has modulus 2(1−sin(x)/x)/x. Use the preceding variational
bound with r=1/3, s=3. Bound 2(1−sin(x)/x)M/x² by P using the cosine
integral below .25, |sinc′| ≤ 1/2 between .25 and 32, and |sin| ≤ 1
above 32. Here sinc(x)=sin(x)/x. This controls the state in the
joint norm weighting each squared modal energy by 1+(rx)².

The damped state minus the undamped one starts at zero and solves
the damped equation forced by minus the drag α times undamped
velocity. For scaled time u through 2 the absolute velocity per
unit modal coefficient and Jh² is bounded by cumulative absolute
ramp area. Its integral over u is one. For x times that velocity,
integrate the cosine by parts. The sine vanishes at the current end,
so cumulative variation suffices. This is u before 1 and u+2 after
the jump, with integral four. By contraction and the triangle
inequality the joint energy norm at 2h is therefore at most

    J√V (P √(c/L) h^2.5 + α (1+4r) h³).

After 2h the damped system contracts in the same norm, including real
or repeated poles. Apply the axial trace inequality, dividing by
√(r h × trace speed) and multiplying by the signed density norm.
Integrate the two age powers separately through lag and gate.

At 1024 intervals the 3340–3350 µs ceiling is .462 nm or less, including
a .09956 nm damping allowance. The 32-interval ceiling is .711 nm.
These are upper estimates on the true signed difference, with a
separate term for estimating the damped evolution. They do not resolve
the actual magnitude or sign of a damping effect. Same exclusions apply.

第八次侧带采用反向斜坡补偿至 2h。无阻尼模态状态范数由加速度傅里叶
变换模给出，用上节变分估计对全部频率控制加权能量。阻尼与无阻尼
之差满足阻尼方程，右端为负阻尼系数乘无阻尼速度。归一化速度用
斜坡累计绝对面积控制，乘频率后的速度由余弦分部积分用累计变差
控制。两界在归一化时段积分分别为 1、4。由此得上式。延拓结束后
加权能量仍不增，含实极点及重根。用轴向迹界后两项分别积分。
1024 格末窗上限为 .462 nm 以内，含阻尼余量约 .09956 nm，该余量
不能确定实际阻尼影响的大小或符号。数值限制同前。

### Uncertain response knots / 响应节点误差

Optionally give response_uv both lower and upper arrays of the same
shape as values. Require 0 ≤ lower ≤ values ≤ upper componentwise.
The model allows independent knot intervals with positive total response.
For a covered patch, response_basis lists the unit knot readings and
their integrated sensitivity fractions, indexed by uv_index.
response_range_m gives a separate [low,high] prediction per gate.
For example, adapting the preceding table,

```json
{
  "u":[0,0.5,1], "v":[0,1],
  "values":[[0,0],[1,1],[0,0]],
  "lower":[[0,0],[0.8,0.8],[0,0]],
  "upper":[[0.1,0.1],[1.2,1.2],[0.1,0.1]]
}
```

The normalized result averages knot readings with weights equal to
sensitivity times fraction. For a minimum, any reading below the
optimal mean can use its largest weight and any reading above the
mean can use its smallest. Thus sorting and checking each prefix
suffices. Reverse for the maximum. The ratios use exact arithmetic
on rounded fractions and readings. Nominal predictions, tail and
time bounds still refer to the supplied values. Sensitivity ranges
use retained modes and fixed geometry, lag and clock. The individual
gate extremes may require different tables. They do not show that
one common calibration can fit an entire log.

response_uv 可同时给出与 values 同形的 lower 和 upper，逐项满足
0 ≤ lower ≤ values ≤ upper。允许节点独立变化但总响应须正。
response_basis 列出各单位节点示值、积分占比及 uv_index。
response_range_m 为各窗单独的最小、最大预测。归一化权重为节点
灵敏度乘积分占比。求最小时低于最优均值者可取权重上限，高者取下限，
故排序后枚举前缀即可，最大值反向处理。对舍入后的占比和读数以有理数
计算比值。原预测和时间、尾项界仍按标称表。区间仅含保留模态，几何、
滞后和时钟固定。各窗极值所需响应表可能不同，不能据此认定整段日志可拟合。

### One calibration across a log / 全日志共用响应表

```sh
python -Werror -m benchmarks.base_probe_calibration |
  os-physics --analysis base_history - --fields relative_probes/side/candidates/0/response_fit
```

For a patch with a log and response bounds, set fit_response to true
to minimize the maximum absolute residual over all gates of that probe.
Keep the original predictions and calibration. The driver, lag, geometry
and retained modes stay fixed. The fit is separate for each named probe.

Let mᵢ be the integrated knot fraction and lᵢ, uᵢ its calibration limits.
Set pᵢ=mᵢuᵢ/Σ mⱼuⱼ. Solve for normalized weights pᵢqᵢ summing to one,
with t lᵢ/uᵢ ≤ qᵢ ≤ t and t ≥ 0. A zero upper limit gives zero weight.
Linear inequalities bound both signs of the residual at every gate.
Recover a candidate table by clipping uᵢqᵢ/t to the original bounds.
For the lower bound, take the signed combination of gate errors from
the LP multipliers, normalizing their difference to unit L¹ norm when
nonzero. Its minimum by the prefix rule bounds the optimum from below.
Recalculate both bounds as rational numbers on the rounded basis data
then convert to float. If the LP fails, retain the nominal witness
and a zero lower bound. Inspect minimum_peak_m and lp_success together.

The two synthetic readings fit their separate ranges. A single table
still leaves at least .30852 µm peak error. For replay replace values
by response_fit.values and disable fit_response. Differences from a
new integration can include rounding. Many profiles may give the
same observations. This fit on the supplied log has no independent
validation status.

带 log 和响应上下限的面探头可设 fit_response 为真，求该探头所有窗
共用一张表时最大绝对残差的最小值。原表和原预测均保留。按上式
将归一化权重变为线性约束。零上限节点权重为零。用原界裁剪回代，
作为上界见证。取两组窗约束乘子之差，非零时按绝对值和归一化，
再按前缀法最小化加权残差，得下界。用已舍入基数据的有理数复算，
再转浮点。线性规划失败则回退到标称表和零下界。合成两窗分别可达，
共用一表仍至少偏 .30852 µm。可换用返回表并关闭拟合复算。
每个具名探头分别拟合，固定几何、时钟和保留模态。拟合不证明唯一性
或独立验证。

### Full modal basis with uncertain response / 响应误差与完整模态基

```sh
for n in 2 3; do
  python -Werror -m benchmarks.base_probe_calibration --count "$n" |
    os-physics --analysis base_history - --fields relative_probes/side/candidates/0/all_modes_response
done
```

With response bounds, request truncation_bound or tail_correction to
obtain all_modes_response. For each knot combine its retained prediction
with the intersection of available omitted-mode intervals. Inconsistent
intervals give a diagnostic. Optimize the lower and upper endpoints
separately for range_m. For fit_response use the midpoint LP only
to select a table and signed support. Recheck the witness at both
ends of every gate interval. For the lower bound, choose the more
favorable endpoint for every signed coefficient before minimizing
over knot sensitivities. The resulting fit.minimum_peak_m concerns
the full basis of the same mesh, at fixed timing. The original
response_fit remains a retained-mode diagnostic.

On the synthetic example two modes give [0,97.82] µm even with
corrections. Three modes give about .30852 µm. Rounding and mesh
error are outside this bracket. No agreement can be inferred from
the lower endpoint alone.

响应上下限与 truncation_bound 或 tail_correction 同时使用时，新增
all_modes_response。对每个响应节点取可用的尾项区间交集并加到保留
模态示值，交集为空时给出诊断。各窗取两端分别优化。共同拟合只用
区间中心选择见证和带符号支撑。见证复核两端，支撑按符号取有利
端点再优化。结果针对相同网格、固定时钟的完整模态基。原拟合保留。
合成两模态即使加校正仍仅得 [0,97.82] µm，三模态约 .30852 µm。
不含浮点和网格误差，下界为零不能证明一致。

### Common prediction delay and response / 响应与共同预测延迟

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_calibration --delay-cells 16 |
  os-physics --analysis base_history - --fields relative_probes/side/candidates/0/delay_fit
python -Werror -m benchmarks.base_probe_calibration --third --delay-cells 16 |
  os-physics --analysis base_history - --fields relative_probes/side/candidates/0/delay_fit
```

With fit_response, supply delay_knots_s, a strictly increasing array of
at least two shifts in seconds. Positive shifts move prediction gates
later. Keep the measured log means fixed. The shifted exposures must
stay inside the drive history. The lag starts at the original time.
delay_fit uses the retained modes. Any all_modes_response still
refers to unshifted gates.

Fit a common table at each knot. Each of the two endpoint supports
also applies throughout the cell. Bound the chord error for each
sensitivity basis reading by interval length squared over eight times
the smaller of the global acceleration cap and twice the speed cap
divided by gate width. Subtract the corresponding allowance using
absolute support weights. Minimize each projected chord over admissible
response tables at each end, then take the smaller endpoint lower
bound. The stronger of the two supports controls the cell. Take the
lowest cell bound and the best actual knot witness over the search.
Floating-point, model and spatial errors remain excluded.

With ±1 ms and 16 intervals, the two-gate example allows 0 to
.02150 µm minimum peak error. Adding the 30–40 ms log mean raises
the bracket to [1.02115,1.02441] µm. The upper witness advances
all three model gates by 1 ms. The third gate uses the same log.
This is a sensitivity check with a hypothetical clock range.

有 fit_response 时可给出严格递增的 delay_knots_s，单位秒。
正值推迟预测窗，日志均值固定。移窗后须在驱动历史内，滞后初值时刻
不变。delay_fit 使用保留模态，all_modes_response 仍指未移窗情形。
逐节点拟合共用表，各时段两端的支撑都可覆盖全段。各响应基函数
示值的弦误差以时段长度平方除以八乘曲率界，曲率取全局加速度界
和两倍速度界除窗宽的较小值。按支撑绝对值扣除余量，分别在两端
对响应表最小化并取较小下界，再合用两个支撑。全域取最低下界和
最佳实际节点见证。±1 ms、16 段时两窗为 [0,.02150] µm，加入同一
日志 30–40 ms 窗后为 [1.02115,1.02441] µm，见证提前 1 ms。
时钟范围为假设，不含浮点、模型与空间误差。

### A unique delay with nonunique profiles / 唯一时偏与非唯一响应

```sh
python -Werror -m benchmarks.base_probe_calibration_root --divisions 1
python -Werror -m benchmarks.base_probe_calibration_root --divisions 32 --check
```

For the preceding synthetic tetrahedron the apex z coordinate is
uncoupled. Its stiffness and consistent mass are 240000 N/m and 20 kg,
with base participation 2.5. The surface displacement is the apex
value times z/(1 m). A response table therefore enters only through
its weighted mean shape g. The other two apex coordinates make no
contribution to this reading.

Independently integrate each slope change of the acceleration ramp
at 0, 7, 20 ms. Before the lag the unit ramp contribution at positive
age t is −2.5(t−sin(ωt)/ω)/ω², ω²=12000. Integrate the first-order lag
of this formula and the initial indication over each shifted gate.
The three original log averages in µm are −237/70, −9359/210, −25.
On the full ±1 ms delay interval no gate edge changes drive piece.
Write residuals as aᵢ(delay) g + bᵢ(delay). Bracket a zero of
a₁b₂−a₂b₁ by sign and bisect. For uniqueness check its derivative on
all delay cells using 40-digit mpmath interval operations. One cell
is inconclusive. With 32 the signed derivative exceeds 117639 µm²/s.
These checks assume the stated model and interval library.

The delay lies between −233.292796644 and −233.292796641 µs with
g about .2917381724. Unit lower and upper v knots give g=7/30 and
11/30. A high-knot fraction near .438036293 reproduces the solution
with sensitivity restricted to the first or the last u knot. Those
profiles are disjoint except at a zero edge. Native replay at the
bracket midpoint gives absolute errors below 1e−9 µm for the first
two readings. The third error is +6.764527 µm when the first two
are matched. This differs from minimizing the three errors jointly.
The third observation comes from the same synthetic log.

合成四面体顶点 z 自由度独立，刚度 240000 N/m，一致质量 20 kg，基座
参与因子 2.5。响应表只通过加权平均形函数 g 进入读数。独立积分上列
斜坡、滞后及初始示值，将残差写为 g 的仿射函数。前两窗相容需要行列式
为零。对 ±1 ms 内全部区间用 40 位 mpmath 区间运算检查导数，单格
未决，32 格同号，按符号二分得到上列时偏区间。结论依赖该模型和
区间库。仅用首行或末行灵敏度都能实现同一 g，支撑除零边外分离。
两表原生回放前两窗绝对残差低于 1e−9 µm，第三窗均偏 +6.764527 µm。
此处固定前两窗精确相容条件，区别于三窗联合最小化。仍为同一合成日志。

### Unknown lag and clock / 未知滞后与钟差

```sh
python -Werror -m benchmarks.base_probe_calibration_lag --bands 1
python -Werror -m benchmarks.base_probe_calibration_lag --bands 8
```

Now allow the lag to vary continuously from 50 to 200 µs. Collect
powers of lag in the filtered ramp formula before interval evaluation.
For each closed lag band check the determinant signs at both clock
limits and the derivative sign in all 32 clock cells. Bisect twice
to locate shifts guaranteed to precede or follow every compatible
root. Evaluate the response at the interval midpoint and bound its
variation by the delay derivative over the whole interval.

One band leaves shape feasibility unresolved. With eight bands each
lag admits a unique delay matching both gates with an admissible
response. At 50 and 200 µs the delays are approximately −281.97 and
−138.53 µs. Thus unknown lag removes timing identifiability here.
Across all compatible pairs the third residual is in [4.6208,8.7696]
µm. Same synthetic input and interval assumptions as above.

放宽滞后至 50–200 µs 连续区间。按滞后幂次合并各项后，逐带验证
时偏两端异号与 32 个时段的导数符号。两次二分求包住全带根的区间，
再以中点和全区间导数界估计残差。单带形函数可行性未决，八带下
每个滞后均有唯一时偏和可行响应匹配前两窗。两端时偏约 −281.97、
−138.53 µs，未知滞后时不能唯一识别时偏。第三窗残差始终在
[4.6208,8.7696] µm 内。沿用上述合成数据和区间运算假设。

### Clock and missing modes together / 时偏和缺失模态联合计算

```sh
python -Werror -m benchmarks.base_probe_calibration --third --count 2 --delay-cells 16 |
  os-physics --analysis base_history - --fields relative_probes/side/candidates/0/all_modes_delay_fit
```

Use truncation_bound or tail_correction with delay_knots_s for
all_modes_delay_fit. At each delay knot intersect the requested omitted
mode estimates for each basis reading. Fit the centers, then recheck
the trial table against the prediction intervals. For the cell lower
bound take the lower endpoint with positive support weight and the
upper with negative weight. Add an omitted curvature allowance using
the smaller of the omitted acceleration cap and twice the speed
cap divided by gate width. The omitted coordinates start at rest
and have zero initial indication. The filter cannot increase these
derivative caps. The witness bounds the peak error from above and
need not be optimal.

The two retained shear modes miss the entire axial motion. Their
three-window discrepancy exceeds 40 µm. The complete-basis bracket
from the truncated run is [0,97.818] µm rounded outward, consistent
with the much tighter direct calculation above. Subdividing delay
alone cannot resolve a missing response. Same synthetic mesh,
fixed patch geometry and lag. No allowance for roundoff.

delay_knots_s 配合 truncation_bound 或 tail_correction 时另查
all_modes_delay_fit。逐时偏节点相交各响应基的尾模态估计，按区间
中心拟合，按完整区间复核见证表。分格下界对正权取下端、负权取
上端。另加尾模态曲率界，取加速度界与两倍速度界除以窗宽的较小者。
遗漏坐标初始静止且无初始示值，滤波不会放大上述导数界。见证仅给出
峰差上界。两剪切模态漏掉整个轴向响应，三窗峰差超过 40 µm。
联合估计完整模态得 [0,97.818] µm，仍未决，与上文直接全模态解相容。
合成同网格，测区几何与滞后固定，未计舍入。

### In-plane translation / 面内平移

```sh
python -Werror -m benchmarks.base_probe_calibration --fixed-profile --slide-uv 0 -.2 |
  os-physics --analysis base_history - --fields relative_probes/side/candidates/0/slide
```

For fit_response set slide_uv to two dimensionless increments.
The detector moves by a common fraction from zero to one of the
specified linear combination of its two patch edges. Use the same
response in local coordinates at every location. The projected swept
area must be covered by one exterior triangle with no positive-area
overlap from another. Check the convex hull of both endpoint patches
using rational coordinates. Inside that linear face every normalized
response basis receives the same additive displacement change. Include
the fraction in the common response LP and account for its two extremes
in the signed lower bound. Inspect slide.fit for retained modes at the
original timing. Results outside slide use the original location.

With uniform response the synthetic patch may move up to 80 mm toward
lower z. The best fraction is .159302, giving .308523 µm peak mismatch
versus 1.6550 µm at the origin. This fits two observations on a single
tetrahedron and does not establish the actual detector position.

fit_response 下的 slide_uv 为两个无量纲系数，沿测区两边的线性组合
平移，全部窗共用同一比例（0 到 1），局部响应不变。用有理数检查两端
平行四边形的凸包，投影须由一个外三角形覆盖且无正面积重叠。一次面内
任意归一化响应基的读数增量一致，可将比例加入共用响应线性规划，并在
支撑下界计入两端。slide.fit 用原时刻和保留模态，slide 外结果均在
原位置。合成均匀测区沿负 z 最多移动 80 mm，最优比例 .159302，峰差
从 1.6550 降至 .308523 µm。仅同一四面体两窗拟合，不能据此认定真实位置。

### Position with a common clock / 联合位置与共同时偏

```sh
python -Werror -m benchmarks.base_probe_calibration --count 3 --fixed-profile --slide-uv 0 -.2 --delay-cells 16 |
  os-physics --analysis base_history - --fields relative_probes/side/candidates/0/slide
```

Combine slide_uv and delay_knots_s. Read slide.delay_fit for retained
modes, slide.all_modes_delay_fit when a truncation estimate is enabled.
Each timing knot uses a single position fraction and response table.
For a lower bound, project the signed translation increment at each
end of a time cell, including its omitted-mode interval when requested.
Add the negative part to the projected table bound, allowing either
position extreme for a lower bound. Use the sum of the curvature caps
for the original basis and the translation increment. The initial
indication cancels from the latter. Recheck the upper witness at the
reported time, position and table using both prediction intervals.

For the uniform detector at −250 µs and slide fraction .09920945
the peak mismatch is .021499 µm. The bracket still includes zero.
Only the delay cell [−250,−125] µs has a zero lower bound. All
three modes are present. With --count 2 the omitted axial response
cannot be ignored. These remain conditional same-mesh estimates
without assembly or floating-point error.

同时指定 slide_uv 和 delay_knots_s，在 slide 内看 delay_fit 与启用
截断估计后的 all_modes_delay_fit。每个时偏节点共用一个位置比例和
响应表。对各时段两端投影带符号的平移增量，按需计入尾模态区间，
将负部加入原响应表投影下界。曲率界取原响应基与平移增量两项之和，
平移增量中消去初始示值。上界在输出的具体时偏、位置与表上复核。
合成均匀探头在 −250 µs、比例 .09920945 时峰差 .021499 µm，只有
[−250,−125] µs 一格下界为零。此例已含三模态，改用 --count 2
不可忽略缺失的轴向贡献。未计组装与浮点误差。

### Predict a separate gate / 单独预测另一窗

```sh
python -Werror -m benchmarks.base_probe_calibration --count 3 --fixed-profile --slide-uv 0 -.2 --delay-cells 16 --forecast-um .025 |
  os-physics --analysis base_history - --fields relative_probes/side/candidates/0/slide/forecast
```

With delay_knots_s, supply forecast.windows_s and forecast.tolerance_m.
The tolerance here caps each absolute **calibration** residual in metres.
Keep the new windows out of the log reduction and the fit. They need
only lie in the drive history after every shift. Output is under slide
when enabled, otherwise directly on the candidate. Compare retained
and, with a requested truncation estimate, all_modes. Each interval
is marginal. Conditional means an outer bound if a compatible fit
exists. Excluded means no delay cell remains under the numerical
assumptions. Neither is a probability.

Drop cells whose calibration lower bound exceeds the cap. For each
remaining cell and either sign of the new reading, add a linear
combination of calibration residuals. Subtract the cap times the sum
of absolute coefficients. This lower bound holds for any coefficients.
An LP proposes them using arbitrary sensitivity mixtures. Recheck
against the actual bounded profile over the endpoint combinations of
position and time, allowing for chord and requested tail errors.
Keep the unconditioned support if stronger or the LP fails.

The synthetic example uses an illustrative 25 nm cap on the two
calibration residuals. The 30–40 ms prediction lies in
[−18.408,−18.069] µm rounded outward. This misses the same log's
−25 µm, including for the independent root calculation above.
This is retrospective and does not change any prior holdout test.

在 delay_knots_s 下给出 forecast.windows_s 与 forecast.tolerance_m。
后者限制各标定窗的绝对偏差，单位米。新窗不参与日志归约和拟合，
所有移窗后须在驱动历史内。启用平移时在 slide 下查看，否则在候选上
查看。retained 只含保留模态，启用截断估计后另有 all_modes。
conditional 给出存在相容解时的各窗外界，不能证明存在，excluded
表示数值假设下无剩余时段。按峰差下界排除不相容时段。给带符号
目标读数加上标定残差线性组合，扣除偏差帽乘系数绝对值之和。线性
规划放宽响应约束以试选系数，再按实际响应范围、位置和时偏端点、
弦误差及所选尾模态界复核。保留无条件下界作对照。合成例假设前两窗
容许各偏差 25 nm，30–40 ms 预测为 [−18.408,−18.069] µm，不能解释
同日志的 −25 µm。仅回溯分析，原留出结果不变。

### Translate across exterior triangles / 跨三角形平移

```sh
for n in 1 2; do
  python -Werror -m benchmarks.base_probe_sweep --graded --n "$n" |
    os-physics --analysis base_history - --fields relative_probes/side/candidates/0/sweep
done
```

Use sweep_uv instead of slide_uv for a forward calculation. The same
dimensionless translation convention applies. Sweep uses the nominal
profile, original timing and retained modes. Fit and tail estimates
outside sweep still describe the starting patch. Reject holes and
positive-area overlaps in the projected convex hull. Split the path
where a mesh vertex meets a response grid line segment or a grid
corner meets a triangle edge. cuts are rational strings in fractional
travel from zero to one. Distinct events may round to the same float.

Between events the clipped vertices move affinely. Each triangle
piece contributes an area of degree at most two times a displacement
of degree one and an optional bilinear density of degree two. The
normalization stays constant. Reconstruct each nodal weight in the
Bernstein basis by rational interpolation at equally spaced fractions,
with degree three or five. weight_controls maps the listed vertices
to control coefficients. controls_m has dimensions segment, control,
gate. Evaluate by de Casteljau interpolation within the segment.
Control extrema enclose the retained reading over the entire sweep,
without roundoff or mesh allowances.

The synthetic end patch moves by (+60,−60) mm in y,z. With density
4uv and 2×1×1 cells, the first gate goes from −1.523895 to −1.553115
µm. Doubling each count gives −1.492134 to −1.489673 µm, **reversing
the endpoint comparison**. The two enclosed ranges are disjoint.
For a geometric check, average |x−y| across a quarter-width square
on a unit split square, translating from upper left to lower right.
Both ends give .75, but halfway gives 1/12 with uniform sensitivity
and 1/15 with the same graded density.

sweep_uv 采用和 slide_uv 相同的无量纲平移约定，用于跨面正算，
按给定响应、原时间和保留模态。外部拟合和截断估计仍指起点。
扫掠投影凸包内不许有孔或正面积重叠。网格顶点经过响应分格线段
或分格角点经过三角形边时分段。cuts 是行程比例的有理数字符串，
不同事件转浮点可能重合。分段内各裁剪顶点仿射移动，三角片面积、
位移、双线性权重次数分别至多为 2、1、2，分母固定。等距有理数插值
得到三次或五次 Bernstein 控制系数，weight_controls 对应所列顶点，
controls_m 依次为段、控制点、窗。段内可用 de Casteljau 算法求值，
极值外界未计舍入与网格误差。

合成端面测区沿 y,z 移动 (+60,−60) mm。4uv 响应下，2×1×1 格第一窗
从 −1.523895 变到 −1.553115 µm，各向加倍后从 −1.492134 变到
−1.489673 µm。两档范围不相交，端点比较反号。几何对照取单位方形
上的 |x−y|，边长 .25 的方形从左上移到右下，起终点均为 .75，
中点的均匀与 4uv 加权均值分别为 1/12 和 1/15。

### Swept detector with uncertain time / 扫掠测区与时偏

```sh
for n in 1 2; do
  python -Werror -m benchmarks.base_probe_sweep --graded --n "$n" --delay-cells 4 |
    os-physics --analysis base_history - --fields relative_probes/side/candidates/0/sweep/envelope
done
python -Werror -m benchmarks.base_probe_sweep --graded --count 8 --delay-cells 4 |
  os-physics --analysis base_history - --fields relative_probes/side/candidates/0/sweep/envelope
```

For sweep_uv, delay_knots_s now also works without calibration.
sweep.envelope reports per-gate bounds over fractional position and
time shift together. With truncation_bound or tail_correction, also
inspect all_modes. The default shift is zero. Bound the time chord
and requested modal remainder separately on each Bernstein control
functional before taking spatial extrema. For endpoint_change_m use
the final minus starting weight vector directly. Both positions see
the same clock and initial indication. The common additive memory
cancels in this contrast. The interval need not contain differences
computed using separate clocks.

The first gate endpoint change stays negative on 2×1×1 cells
[−30.91,−27.57] nm and positive on 4×2×2 cells [2.077,2.841] nm for
a common ±50 µs clock range. On the coarse mesh eight retained modes
give [−35.71,−32.45] nm. The complete-mode estimate from this reduced
run is [−34.99,−23.05] nm, preserving the sign despite the omitted
response. No bound here transfers to another mesh.

sweep_uv 下无需标定也可给出 delay_knots_s。sweep.envelope 给出
位置和时间联合变化下的逐窗外界。启用 truncation_bound 或
tail_correction 后另有 all_modes，默认时偏零。先按各 Bernstein
控制系数的节点泛函估计时间弦误差和所选尾模态界，再取空间极值。
endpoint_change_m 直接使用终点减起点的权向量，同钟同初始示值，
因此消去初始记忆。共用 ±50 µs 时偏时，第一窗端点差在两档网格
分别为 [−30.91,−27.57] 与 [2.077,2.841] nm，反号仍在。粗网格
保留八模态时为 [−35.71,−32.45] nm，计入遗漏项后估计完整响应为
[−34.99,−23.05] nm。该界不能跨网格使用。

### Rotate the response with the patch / 让响应随测区转向

```sh
python -Werror -m benchmarks.base_probe_sweep_ritz --degrees 2 3 4 5 6
python -Werror -m benchmarks.base_probe_sweep_ritz --degrees 4 --uniform
python -Werror -m benchmarks.base_probe_sweep_ritz --degrees 5 6 --cells 32
```

Recompute the endpoint contrast on global Legendre spaces of degree
(2p,p,p). Rebuild the two triangular accelerations separately and
check their sum against the original modal load. Use simple-pole
ramp residues for the filtered integrals and a variation-based time
chord allowance. A half turn around the beam centerline exchanges
the two patches. With the response rotated too, the z observation
negates under x excitation and stays unchanged under z excitation.
The sample comparison in rotation_defect_m checks this symmetry.
With uniform sensitivity the exact z-drive difference vanishes.
At p=4 its calculated third gate is around 2.74e−18 m and the time
bracket misses exact zero. The bracket excludes numerical errors.

Keeping 4uv in fixed axes instead gives a nonzero z-drive term.
At p=5 four delay cells cannot sign the first gate. With 32 the x
and z terms compete and combined_m lies in [−23.22,−5.94] pm,
while p=6 gives [78.07,90.80] pm. This independent discretization
also reverses. No continuum sign claim follows.

独立采用 (2p,p,p) 次整体 Legendre 空间。分开重建两路三角脉冲，
合计与原模态载荷核对。按单极点留数积分，变差估计时间弦误差。
绕梁中心轴旋转半圈交换两个端部测区，若响应同时旋转，x 激励下
z 读数反号，z 激励下保持不变。均匀响应时 z 激励项端点差应为零，
p=4 第三窗却约 2.74e−18 m，时间界不含零。此界没有计入数值误差。
保持 4uv 在原方向则 z 项也有贡献。p=5 第一窗四个时偏格未决，
32 格下两项相消，合计 [−23.22,−5.94] pm，p=6 则为 [78.07,90.80]
pm。独立离散同样反号，不能据此判定连续体符号。

### Separate longitudinal and transverse orders / 分离纵横向阶次

```sh
python -Werror -m benchmarks.base_probe_sweep_parity --degrees 5 6 7 8 9
python -Werror -m benchmarks.base_probe_sweep_parity --axial 14 --degrees 5 6 7 8
python -Werror -m benchmarks.base_probe_sweep_parity --axial 12 --degrees 5 7
```

A reflection in y or z preserves the centered square and the clamp.
For component i and forcing j the polynomial parity in reflected
coordinate k is odd exactly when one of i,j equals k. Assemble only
the resulting block for each input using analytic Gram factors.
Multiply each Legendre polynomial by the linear detector density
using the three-term recurrence and difference the two resulting
tensor products in rational arithmetic. Compare the two extreme
clock samples against the unreduced quadrature assembly at p=2,3,4.

At 32 delay cells and axial order 2p, the first-gate change for
p=7,8,9 is enclosed in [−57.68,−39.01], [−93.78,−73.21] and
[−98.34,−77.53] pm. The p=9 calculation uses 1350 coordinates
per input instead of 5400 coupled coordinates. At fixed axial order
14 with transverse order six, the −50 and +50 µs samples are
+3.233 and −12.441 pm. Orders (12,7,7) also yield opposite signs.
Hence a timing change alone can reverse the sign in these spaces.
This excludes assembly and arithmetic errors and gives no guarantee
on the spatial limit.

关于 y 或 z 中面反射保留方截面与夹持。分量 i、输入 j 在反射方向
k 上的多项式为奇，当且仅当 i 和 j 中恰有一个等于 k。按解析内积
仅组装各输入所在的块。用三项递推乘入线性灵敏度，有理数计算两端
张量积之差。p=2,3,4 两端时偏采样与未约化求积组装核对。32 个
时偏格，轴向阶次 2p，p=7,8,9 第一窗端点差均负，见上列区间。
p=9 从 5400 个自由度改为每个输入 1350 个。阶次 (14,6,6) 时，
−50 与 +50 µs 下分别为 +3.233 和 −12.441 pm，(12,7,7) 也反号。
固定这些空间时仅时偏即可反转符号。未计组装和浮点误差，不保证
空间极限。

### Uncertain response across the entire sweep / 扫掠全程的响应误差

```sh
for n in 1 2; do
  python -Werror -m benchmarks.base_probe_sweep --n "$n" --graded --uncertainty 1 --delay-cells 4 |
    os-physics --analysis base_history - --fields relative_probes/side/candidates/0/sweep/response_envelope
done
```

When response_uv includes lower and upper, the sweep also returns
response_weight_controls indexed by segment, control, flattened
response knot (v fastest) and vertex. Each knot functional is
normalized by its own basis integral. Use response_envelope for
bounds over the whole response box. For endpoint_change_m subtract
nodal functionals separately at each knot before evaluating modes.
Keep both ends of each time chord separate until after optimizing
the normalized table average, so all knots see the same clock.
The nominal envelope remains available. With a requested modal
estimate, all_modes propagates that extra interval per functional.

For fraction r the example uses bounds (1−r) times the nominal
sensitivity and nominal plus 4r. At r=1 this covers every nonzero
nonnegative bilinear profile up to scaling. The first gate change
is in [−31.51,−27.00] and [1.994,3.422] nm on the same two meshes.
Profile uncertainty in this family cannot explain their reversal.

response_uv 含上下界时，另输出 response_weight_controls，顺序为段、
控制点、响应节点（v 优先展开）和顶点。各响应基按自己的积分归一。
response_envelope 计入响应表误差，endpoint_change_m 逐响应基先减
节点泛函再投影。时间弦的两端分别优化表的加权平均，保持各响应节点
同钟。请求尾模态估计时在 all_modes 逐泛函传播。例中 r 对应下界
(1−r) 倍标称、上界标称加 4r，r=1 经缩放含全部非负非零双线性响应。
两档网格第一窗端点差 [−31.51,−27.00] 与 [1.994,3.422] nm，该族
响应误差无法解释反号。

### Unknown density beyond the table / 表外任意面响应

```sh
for n in 1 2; do
  python -Werror -m benchmarks.base_probe_sweep --n "$n" --free-density --delay-cells 4 |
    os-physics --analysis base_history - --fields relative_probes/side/candidates/0/sweep/density_envelope
done
```

Set free_density to true alongside sweep_uv to test sensitivity to any
nonnegative integrable response with positive finite area integral.
Keep it fixed in local detector coordinates. This additional envelope
ignores any supplied table limits. It excludes point or line measures.
The full swept reading lies in the hull of values at each clipped
triangle vertex in the swept region. To bound the endpoint change,
pull the final triangles back to local coordinates and intersect them
with the starting triangles inside the aperture. Retain only positive
area intersections. The pointwise difference is affine on each, so
its vertex limits bound every weighted mean. Taking separate averages
at each endpoint could include physically inconsistent densities.

density_controls lists the nodal weights with swept_uv relative to
the original aperture and the difference weights with local_uv relative
to each moving aperture. Vertex limits need not be attained. Common
±50 µs shifts still give first-gate change [−32.71,−25.85] nm on the
coarse mesh and [1.494,4.405] nm on the finer mesh.

sweep_uv 下启用 free_density 可另算任意非负可积面响应，要求面积分
有限且为正，响应固定在探头局部坐标中。本界不使用响应表约束，不含
点和线测度。全程读数取扫掠区内各三角片顶点读数的凸包。端点差先将
终点三角形拉回起点局部坐标，与起点三角形在测区内相交，只保留正面积
多边形。点差在各片内仿射，顶点极限可包住任意加权均值。density_controls
中节点权的 swept_uv 相对初始测区，差权的 local_uv 相对各自移动的测区。
极限未必可取。共用 ±50 µs 时第一窗端点差粗格 [−32.71,−25.85] nm，
细格 [1.494,4.405] nm，仍反号。

### One density for every gate / 供所有窗共用的面响应

```sh
os-physics --analysis base_history studies/base_density_fit.json --fields relative_probes/side/candidates/0/sweep/density_fit
```

With free_density and delay_knots_s supply observed_change_m, one
final minus initial reading per gate in metres. Keep a single area
density and delay. In the synthetic input each of −30, −650 and
−1030 nm lies strictly inside its own range even at zero delay.
Yet with ±50 µs, the infimum of the joint maximum absolute error
is between 13.908 and 14.037 nm. Check retained and, when requested,
all_modes. This discrepancy concerns the specified mesh and assumed
data. It cannot distinguish a defective detector from model error.

For fixed delay the closure of possible contrast vectors equals
the convex hull of the local vertex limits. The same barycentric
weights apply to all gates within each intersection polygon.
Conversely, concentrate a fraction of the integrated sensitivity
in a shrinking neighborhood inside the corresponding polygon at
each vertex. Their weighted averages approach any convex mixture.
Fit that simplex at delay knots and recheck signed supports throughout
each cell as for a response table. limiting_mixture.vertex_fractions
follows density_controls.local_uv ordering. A limiting mixture need
not be realized by a finite area density. No upper density or
smoothness condition is imposed.

free_density 与 delay_knots_s 下可给 observed_change_m，各窗一项，
单位米，终点减起点。合成例 −30、−650、−1030 nm 在零时偏时分别
严格位于各自范围内，但共用面响应和 ±50 µs 时偏时联合峰差的下确界
为 13.908 至 14.037 nm。按需查看 retained 和 all_modes。仅针对给定
网格和假设数据，无法据此区分探头故障与模型误差。

固定时偏时，可行差向量的闭包等于局部顶点极限的凸包。各交叠片内所有窗
共用重心权，反向可在片内各顶点的缩小邻域分配指定份额的响应积分，
逼近任意凸组合。逐时偏节点拟合该单纯形，按响应表方法在全段核对支撑。
limiting_mixture.vertex_fractions 顺序同 density_controls.local_uv，
不保证有限面密度能取到，未限制峰值和光滑性。

### Limit detector sensitivity peaks / 限制面灵敏度峰值

```sh
python - <<'PY' | os-physics --analysis base_history - --fields relative_probes/side/candidates/0/sweep/bounded_density_fit
import json
with open("studies/base_density_fit.json") as f:
    data = json.load(f)
data["relative_probes"]["side"].update(density_cap=2, density_subdivisions=4)
print(json.dumps(data))
PY
```

With observed_change_m set density_cap to a finite factor C ≥ 1.
The local response on the unit square must integrate to one, lie
between zero and C, and remain fixed at both endpoints and all gates.
For a projected residual field f the weighted average is at least
λ − C ∫ max(λ−f,0) for every level λ. Locate an approximate 1/C
quantile by area bisection, then integrate the affine positive part
on the original overlap triangles by similar triangles, rationally
at fixed binary vertex values. Apply to the delay chord supports.
The unrestricted lower bound still applies.

For an actual trial, split each triangle into n² equal areas,
n = density_subdivisions (default one). Fit constant densities
by LP, repair the masses exactly, and recheck the residuals on
the selected model. The witness triangle_mass rational strings
follow density_controls.triangles, then subtriangles in the
reported order. Divide each subtriangle's barycentric coordinates
by n, and its mass by the parent area divided by n² for density.
The lower bound allows continuous spatial variation even at n=1.
The calculation excludes floating-point and mesh error.

In the same synthetic case uniform response (C=1) requires
[36.32,36.55] nm peak mismatch. At C=2 the lower bound is 22.10 nm
and the upper drops from 36.55 to 22.55 nm for n=1 to 8. At C=5,
n=4 already yields [13.91,14.04] nm. These caps are assumptions.

有 observed_change_m 时可加 density_cap，取有限峰均比 C≥1。
单位正方形密度积分为一，非负且不超过 C，端点和各窗共用。对投影
残差场 f，任意 λ 均给出加权平均下界 λ − C ∫ max(λ−f,0)。
面积二分估计 1/C 分位数，按相似三角形对原交叠片仿射正部积分，
固定浮点顶点值后用有理数核对。此下界及无限制情形下界都适用。

density_subdivisions 为正整数 n，默认一。每个三角形等分 n² 片，
按分片常密度线性规划拟合，精确修复质量后复核。见证 triangle_mass
为有理数字符串，按 density_controls.triangles 再按 subtriangles
排列，重心坐标除 n，质量除以原面积的 1/n² 即密度。下界即使 n=1
仍允许连续变化。未计浮点和空间误差。同一合成例均匀响应峰差
[36.32,36.55] nm。假定 C=2 时下界 22.10 nm，n 从 1 增至 8，上界
从 36.55 降至 22.55 nm。C=5、n=4 时为 [13.91,14.04] nm。

### How concentrated must the eighth-pulse response be? / 第八次响应需多集中？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_wave_cap
python -Werror -m benchmarks.base_probe_wave_cap --n 30
python -Werror -m benchmarks.base_probe_wave_cap --cells 16 --subdivisions 8 --caps 10 11 12 15 20 --replay 12
```

Retrospective use of the eighth synthetic target. Keep the old
failure. Fit a density on the same 48 by 8 mm box, common to all
three axes and six gates, with a shared prediction delay from zero
to 20 µs. Normalize by the box area. The side-arrival condition
applies to the unshifted reference. Reuse direct time integration,
the reference modal tail and the clock chord allowance.

Split clipped tip polygons into triangles. At each delay knot search
for piecewise constant density as above, adding support directions
of the largest Euclidean gate error. Combine trial directions using
LP multipliers and normalize the sum of their vector lengths to at
most one. Projecting the errors onto them gives a lower bound for
the peak norm. Integrate the projected positive parts at both ends
of each delay cell with the same cap, subtract the timing and reference
allowances and take the worst admissible lower bound. The cap allows
all normalized area densities in the lower bound. Upper trials share
one density reconstructed with rational masses at fixed numerical
triangle areas. The input geometry, clipping, sparse assembly and
floating-point errors are outside these estimates.

On 26×2×2 cells with eight delay intervals, caps one and two yield
[12.796,12.804] and [10.965,10.992] nm. On 30×2×2 these become
[11.811,11.819] and [9.454,9.478] nm. On 26×2×2 with 16 intervals
and eight subdivisions, cap 11 gives [10.00089,10.00898] nm and
cap 12 gives [9.98365,9.99139] nm. The 12-fold trial uses zero
delay and 34 nonzero subtriangles. Native centroid probes with the
48-point Green reference give 9.99138246 nm peak and change the
error components by at most 6.07e−9 nm. This does not validate the
assumed density or alter the registered comparison.

回到已用第八次合成目标，原失败保留。48×8 mm 内三轴六窗共用一份
响应密度，预测共同时偏 0 至 20 µs，侧面到达条件用于原参照。
沿用直接时间积分、参照模态尾项和时偏弦误差。各节点对分片常密度
逐次增加最大欧氏范数窗支撑方向。按线性规划乘子组合方向并令向量
长度之和不超过一，投影给出峰值下界。各时段两端以相同峰均比上限
按连续面积积分，扣除时间和参照余量。上界见证为固定数值面积上
有理数质量重建的共用分片常密度。未计几何、裁剪、组装和舍入误差。

峰均比上限为二时，26 格仍超 10 nm，30 格已有低于 10 nm 的见证。
26 格时改用 16 时段和八等分，上限 11 得 [10.00089,10.00898] nm，
上限 12 得 [9.98365,9.99139] nm。后者零时偏，34 个非零三角片。
用原生重心点读数和 48 点格林参照复算峰值 9.99138246 nm，各分量
变化不超过 6.07e−9 nm。仅事后检查，不代表真实探头或重新评分。

### Constrain the response centroid too / 同时限制响应重心

```sh
for r in 1 5 10; do
  python -Werror -m benchmarks.base_probe_wave_cap --caps 12 30 --centroid-mm "$r"
done
python -Werror -m benchmarks.base_probe_wave_cap --cells 16 --subdivisions 8 --caps 12 --centroid-mm 10 --replay 12
```

Require the response centroid to lie in a disk of radius R mm around
the nominal location. Add tangent inequalities at trial centroid
directions. For any two-vector b, adding b·r−R‖b‖ to the projected
residual at local displacement r in mm still bounds the peak after
averaging over a feasible response. Pick b from the LP multipliers,
then repeat the continuous area support check. For an upper trial
mix toward the uniform density as needed, aiming just inside the
disk. Recheck the squared centroid radius with rational weights at
the computed subtriangle coordinates. The printed centroid_offset_mm
uses those rational values.

On the same 26-cell synthetic case a 5 mm radius excludes 10 nm even
at a 30-fold peak cap, giving [10.199,10.304] nm. At 10 mm that cap
gives [9.842,9.951] nm. At 10 mm with the 12-fold cap the initial
[9.995,10.048] nm comparison remains unresolved. Refining to 16
delay cells and eight subdivisions gives [10.00173,10.01462] nm,
despite a trial below 10 nm without the centroid constraint. The
replayed peak is 10.01461450 nm. This small margin still excludes
geometric and numerical roundoff allowances. Original scores stand.

以标称位置为中心，要求响应重心位于半径 R 毫米的圆盘内。按候选
重心方向增加切向约束。对任意向量 b，在局部偏移 r 毫米处给投影
残差加 b·r−R‖b‖，相容响应的平均仍给出峰值下界。用规划乘子选 b，
再做连续面积核对。上界见证必要时混入均匀响应，在数值小片坐标上
用有理权复核重心半径平方。26 格合成例中峰均比上限 30 时，5 毫米
得 [10.199,10.304] nm，10 毫米得 [9.842,9.951] nm。10 毫米且峰均比
上限 12，初算 [9.995,10.048] nm 未决，16 时段和八等分后为
[10.00173,10.01462] nm。原生复算峰值 10.01461450 nm。余量很小，
未计几何和浮点误差，保留原评分。

### Calibrate simultaneous detector axes / 多轴同步标定

```sh
python -Werror -m benchmarks.base_probe_vector --radius-mm 1 |
  os-physics --analysis base_history - --fields density_groups/pair/retained
```

In base_history add density_groups, a map of group names to records
with probes (two or three names in output order) and optionally
centroid_radius_m. Use orthonormal axes on the same patch, displacement,
projection tolerance, windows and delay knots. Give each member
observed_change_m and the same density_cap, density_subdivisions and
choice of including or excluding the omitted modes. Lags and initial
indications can differ. The optional radius concerns the physical
distance from the geometric center of the aperture. It constrains
the response centroid independently of the translation.

The group shares one peak-limited density and one clock. As in the
eighth-pulse check, project gate residual vectors onto directions whose
lengths sum to at most one. Include centroid supports when requested.
For omitted modes use signed interval endpoints for each component.
At the witness, bound each gate norm by its component box. The method
uses 20 trial iterations per knot and retains a uniform fallback.
A wide result can remain unresolved. triangle_mass uses each scalar
fit's partition order. residuals_m is indexed by gate, probe and
interval end. Other outputs on the individual probes still allow
separate densities and clocks and omit the group centroid constraint.

The example adds a second synthetic axis to the preceding cantilever
with cap five and a 1 mm centroid radius. The separate fits each
admit less than 15 nm absolute peak mismatch. The shared fit requires
between 28.54 and 37.52 nm peak Euclidean discrepancy. These are
conditional bounds on the original coarse mesh.

base_history 可加 density_groups，每组 probes 按输出顺序给出两个或
三个探头名，可选 centroid_radius_m 为相对测区几何中心的物理重心半径。
测轴正交归一，测区、平移、投影容差、窗、时偏节点、峰均比上限、
等分数及是否计入尾模态相同。分别提供 observed_change_m，允许不同
滞后和初始示值。组内共用密度和时钟。用方向长度之和不超过一的投影
及可选重心支撑估计下界，尾项按分量符号取端点，见证按分量盒估计
各窗范数上界。每时偏节点最多试算 20 轮，保留均匀备选，可能未决。
triangle_mass 顺序同各标量拟合，residuals_m 按窗、探头、区间端点
排列。各轴单独输出仍允许各自密度和时钟，不加组重心限制。合成粗网格
悬臂用峰均比上限五及 1 mm 重心半径。各轴单独峰差均可低于 15 nm，
共用拟合欧氏峰差 [28.54,37.52] nm。

### Absolute readings at both positions / 两端绝对示值

```sh
python -m benchmarks.base_probe_ends --bias-nm 200 |
  os-physics --analysis base_history - --fields density_groups/pair/retained/minimum_peak_m
```

For each axis of a density group replace observed_change_m with
observed_ends_m, two lists of exposure means in m, first at the
initial aperture then at the translated aperture. These are repeated
histories with the same base motion, lag initialization and clock.
They measure motion relative to the base. No free zero is fitted.
The group stacks the initial gates before the translated gates in
residuals_m. At each common triangle corner, endpoint_weights stores
the two P1 weight vectors in that order, including corners that have
identical differences but distinct indications. The scalar fits still
use derived differences. Half their lower bounds also bound the joint
absolute peak from below by the triangle inequality.

With the synthetic rounded inputs, zero bias admits a peak below
1 nm. Adding 200 nm to both z readings in every gate still admits
less than 1 nm error in each scalar change fit. The joint peak for
the original readings now lies between 196.75 and 199.14 nm.
This checks consistency on one mesh and does not identify the cause.

各轴以 observed_ends_m 替换 observed_change_m，按平移前后顺序给出两组
相对基座的曝光均值（米）。两次重复相同基座运动、滞后初值与时钟，不拟合
零位。组 residuals_m 先列初位全部窗，再列末位。公共小三角形每个顶点的
endpoint_weights 按同序保留两套线性形函数权重，差值相等时仍区分绝对值。
各标量拟合仍用相减结果，由三角不等式，其下界减半也是组峰差下界。
合成取整数据无偏时可低于 1 nm。各窗两端 z 均加 200 nm 后，各标量
差值误差仍可小于 1 nm，原始示值联合峰差为 196.75 至 199.14 nm。
只核对固定网格相容性，不能判定偏移来源。

### Common channel zero / 各轴共用零位

```sh
python -m benchmarks.base_probe_end_logs --radius-nm 100 |
  os-physics --analysis base_history - --fields density_groups/pair/retained/minimum_peak_m,relative_probes/z/end_logs
```

Alternatively supply end_logs with start and end displacement log records
per probe. Integrate calibrated piecewise linear samples over the nominal
windows, then shift the predictions only. Inspect per-trace coverage and
gaps. Any log covariance is descriptive and does not constrain this fit.
Optional group zero_radius_m gives symmetric bounds in probe order on
a constant added to the prediction at both positions and all windows.
The witness reports zero_shift_m. The projected lower bound subtracts
each radius times the absolute sum of that axis's projection coefficients.
Taking absolute values before summing would let the zero change by gate.

The synthetic reversed-gain traces reproduce the preceding biased means.
They constrain the gate averages only. With z zero radius 100 nm and
fixed x zero the joint peak lies between 97.32 and 99.39 nm. With
200 nm a peak below 1 nm becomes possible. These radii are assumptions.

各轴也可用 end_logs 中 start、end 两份位移记录。校准后按分段线性插值
求标称窗均值，时偏仅平移预测。逐份检查覆盖和样本间隔。日志协方差仅供
参考。组 zero_radius_m 按探头顺序给预测附加常数的对称界，跨窗跨位置
共用，见证返回 zero_shift_m。投影下界减去各轴投影系数和的绝对值乘半径，
先取绝对值会允许逐窗改零。合成负增益记录复现上例有偏均值，仅约束窗均。
假定 x 零位固定，z 半径 100 nm 时峰差为 97.32 至 99.39 nm，200 nm
时可低于 1 nm。

### Two displacement standards / 双位移基准

```sh
python -m benchmarks.base_probe_standards --radius-nm 1 |
  os-physics --analysis base_history - --fields density_groups/pair/retained
```

In the absolute fit a group may replace zero_radius_m with standards.
Supply indicated_m, reference_m and radius_m, each with a low row
and a high row in probe order. Indications are fixed. The true values
of the standards may vary independently in the given closed reference
intervals. Require disjoint increasing intervals on each axis and
all readings within the indicated span. Interpolate the true values
linearly at every gate using one pair per axis. Each standard adds
one bounded unknown to the trial. Project its coefficients jointly
across gates before subtracting the support in the lower bound.
The nominal scalar change fits use the original indications and no
longer contribute a floor. For replay inspect fitted_reference_m
and calibrated_m in residual row order.

Synthetic 1.01 and 0.99 scales with +200 nm zero give a nominal joint
peak above 310 nm. With the stated standards the fit admits less than
1 nm. This assumes an affine instrument response over the span.
The two synthetic standards supply no evidence for linearity.

绝对示值组可用 standards 替换 zero_radius_m。indicated_m、reference_m
和 radius_m 均给低、高两行，每行按测轴顺序。固定基准示值，各真值可
在给定参考闭区间独立变化。每轴要求区间递增且分离，示值跨度覆盖全部
读数。每轴跨窗共用一对真值，线性插值得到校正读数。每个标准点引入
一个有界未知量，下界先跨窗合并投影系数再扣除支撑。单轴变化量仍用
标称示值，不参与此下界。可复核 fitted_reference_m 和按残差行排列的
calibrated_m。合成倍率 1.01 和 0.99、零位 +200 nm 产生超过 310 nm
的标称联合峰差。按给定基准可低于 1 nm。两点不能验证量程内线性假设。

### Keep the phases of forcing knots / 保留激励节点相位

```sh
python -m benchmarks.base_probe_gate_holdout --digits 60
python -m benchmarks.base_probe_mixed --digits 60
```

For a lagged tail_correction, coherent_correction_m and coherent_remainder_m
form one more alternative pair. With the underdamped poles p and
coefficients C defined above, integrate each knot's free term over its
overlap width h starting at age t. Keep the signed lag memory
Re(C)τ exp(−t/τ) expm1(−h/τ). Bound the oscillatory area by

    | Σ C exp(pt) expm1(ph) / p |

where the sum runs over knots of one mode. This preserves cancellation.
Use the previous envelope for real poles, larger radii or a modulus at
most √ε times the sum of absolute memory and unintegrated amplitude
bounds times duration. Calibration intersects the resulting intervals
with earlier ones. Floating point and spatial error are excluded.

On the consumed 120/180 synthetic check, the first gate correction
is 5.80546 ± 5.12847 pm, resolving a positive difference against
the 13.04452 pm envelope radius. The 80/144 mixed case still leaves
all signs unresolved. Both checks cover the five full-minus-reduced
values each, including adjacent floating point gate times.

带滞后时可选 coherent_correction_m 与 coherent_remainder_m 这一对。
按前述欠阻尼极点 p 和系数 C，从年龄 t 起积分重叠时长 h。保留带符号
的滞后记忆项，振荡面积按上式在同一模态内先跨激励节点相加再取模。
实极点、新半径更大或模长不超过绝对记忆项与振幅乘时长之和的 √ε 倍
时保留原包络。标定取各区间交集。未计浮点及空间误差。已用合成例
120/180 首窗由包络半径 13.04452 pm 改至 5.80546 ± 5.12847 pm，
能判正。80/144 混合阻尼例仍全部无法定号。两例各五个全阶与降阶差
均覆盖，包含相邻浮点时刻。

### Recheck clipping and reflected diagonals / 复核裁剪和镜像剖分

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for m in '' x y z xy xz yz xyz; do
  python -m benchmarks.base_probe_wave_audit --mirror "$m"
done
for n in 24 28 32 40 52; do
  python -m benchmarks.base_probe_wave_audit --n "$n" --cells 4 --divisions 4
done
```

On the consumed eighth pulse, freeze the tip nodal errors, chord
allowances and time and reference bounds at their computed binary
values. Take the rectangular aperture at (103,81) mm with half widths
24 and 4 mm exactly. Clip the binary mesh coordinates as rationals.
Recheck the trial mass, centroid, projected directions and integrated
positive parts as rationals. Round Euclidean norms up by integer square
root on a 10⁻²⁴ grid. Floating point optimization only proposes
witnesses, directions and levels. The threshold flags use fractions
before conversion to display values. This excludes arithmetic error
in the frozen inputs, including matrix assembly and time integration.

At 26×2×2 with cap 12, centroid radius 10 mm, 16 delay intervals
over 0–20 µs and eight subdivisions, the default mesh gives
[10.00173,10.01462] nm. Reflecting upper-half bricks on y gives
[47.077,47.121] nm. All eight diagonal choices exceed 10 nm. With
the default orientation, 28×2×2 already admits less than 9.24 nm.
These fits can use different sensitivities and clocks. The original
point score is unchanged and no continuum inference follows.

复用第八次合成输入，冻结端面节点误差、时偏弦差、时间及参照余项为
已算出的二进制值。测区中心 (103,81) mm，半宽 24、4 mm。对二进制
网格坐标做有理裁剪，质量、重心、投影方向和正部积分均有理复核。
范数用整数平方根在 10⁻²⁴ 网格上向上取整。浮点优化仅提议见证、
方向和分位水平，门槛用分数比较。未覆盖冻结输入的浮点误差，包括
组装和时间推进。26×2×2、峰均比上限 12、重心半径 10 mm，0–20 µs
分 16 段且面积八等分时，默认 [10.00173,10.01462] nm，沿 y 在上半部
镜像剖分 [47.077,47.121] nm。八种均超过 10 nm。默认方向 28×2×2
已可低于 9.24 nm。各拟合允许不同灵敏度和时偏，不改变原点测评分，
不能代表空间极限。

### One instrument across meshes / 跨网格共用仪器

```sh
python -m benchmarks.base_probe_crossmesh --repeat
python -m benchmarks.base_probe_crossmesh --transverse
```

On the same synthetic pulse, intersect the clipped tip triangles
of all meshes with rational coordinates. Stack the six vector gates
from each mesh before fitting one sensitivity and delay. Use the
largest chord and reference allowances over meshes. The witness lists
exact masses and offsets in mm of the subtriangle centroids. Because
the response is piecewise constant and the trace is affine on each
common subtriangle, its weighted centroid rule integrates the trial
exactly. The repeat option evaluates those points with native modes
and a 48-point Green comparison.

With four delay intervals and four subdivisions the 28×2×2 default
and 40×2×2 x-mirrored meshes separately admit peaks below 9.24 and
9.47 nm. Their shared optimum lies in [10.230,10.271] nm. Replaying
96 sites gives 10.27091121 nm on both. Replacing the second mesh by
40×4×4 mirrored on y and z gives a shared [9.468,9.521] nm. These
are selected consistency checks on discrete models. The 10 nm
comparison is illustrative and the original score is unchanged.

在同一合成脉冲上用有理坐标求各网格端面三角形的公共剖分，各网格
六个矢量窗合并后拟合同一灵敏度和时偏。取各网格最大的弦差和余项。
见证给出各小三角形的有理权和重心毫米偏移。试探密度分片常数，迹
分片仿射，重心法可精确积分该试探。repeat 用原生模态和 48 点格林
参照复算。四时段四等分，默认 28×2×2 和 x 镜像 40×2×2 各自可低于
9.24 和 9.47 nm，共用后为 [10.230,10.271] nm，96 点复算两者均为
10.27091121 nm。第二张改用 y、z 镜像 40×4×4，共用后为
[9.468,9.521] nm。仅为挑选的离散模型相容性检查，不改变原评分。

### Shared clock offset and rate / 共同时偏与速率

```sh
python -m benchmarks.base_probe_crossmesh --rate-ppm 1500 --repeat
python - <<'PY'
from benchmarks.base_probe_wave_audit import joint
for c in (4, 8):
    print(joint([(28, 2, ""), (40, 2, "x")], cells=c, rate_ppm=1000)["minimum_peak_nm"])
PY
```

Shift every prediction edge t to d+(1+r)t. Delay d ranges from
0 to 20 µs. The symmetric rate radius in ppm is a study input.
Use one pair across all gates, axes and meshes. In each rectangular
cell bound the bilinear interpolation error by the sum of the two
one-dimensional chord bounds. For mean A, width w, indication y
and edge derivatives u and v along either coordinate,

    w A″ = v² y′(end) − u² y′(start) − 2(v−u) A′.

Bound A′ by the largest edge speed times the largest absolute slope
over the swept gate. Bound the edge terms over their swept intervals
and divide by the smallest cell width. Test each projected direction
at all four corners with these margins.

At ±1000 ppm the 4×4 clock grid leaves [9.983,10.026] nm.
An 8×8 grid gives [10.006,10.026] nm. At ±1500 ppm, 4×4 gives
[9.880,9.926] nm with 0 µs and −1500 ppm. Both native replays
give 9.92500632 nm to within 0.00000001 nm. These rates are
synthetic stress tests, without a measured clock calibration.

预测窗边缘变为 d+(1+r)t，时偏 0–20 µs，速率对称半径由输入指定。
跨窗跨轴跨网格共用同一对参数。每格双线性余项用两个一维弦差界之和。
上式中 A 为均值，w 为窗宽，y 为示值，u 和 v 为两端对该坐标的导数。
均值一阶导数用最大端点速率乘扫过全窗的斜率上界。端点项按各自扫过
区间取界，除以格内最小窗宽。每个投影方向检查四角。±1000 ppm 时
4×4 得 [9.983,10.026] nm 未决，8×8 得 [10.006,10.026] nm。
±1500 ppm 时 4×4 得 [9.880,9.926] nm，见证 0 µs 和 −1500 ppm，
两网格原生复算均约 9.92500632 nm。速率为合成扰动，未实测校准。

### Assembly sensitivity on the eighth pulse / 第八例组装误差

```sh
python -Werror -m benchmarks.base_probe_wave_assembly
python -Werror -m benchmarks.base_probe_wave_assembly --n 28
python -Werror -m benchmarks.base_probe_wave_assembly --n 40 --mirror x
python -Werror -m benchmarks.base_probe_wave_assembly --n 40 --k 4 --mirror yz
```

Compare two exact continuous-time P1 solutions. One uses rational
uniform geometry (12,24,18 cm), λ=μ=768000 Pa and ρ=1200 kg/m³.
The other uses the actual binary entries assembled for direct time
integration, including the full mass matrix in the load. Both use
the same binary input history, rest state and mass damping d. Compare
the same physical yz aperture on their respective tips. The following
bound covers this perturbation alone. It excludes factorization,
stepping, quadrature and floating point evaluation of a solution.

Use ideal free matrices K,M. Let D be half the diagonal of M. Since
each mass block is ρV(I+11ᵀ)/20, M ≥ D. With absolute row sums kᵢ,mᵢ
of the free stiffness and full mass differences and maximum mass
difference column sum c, set

    δ = √(c max mᵢ) / min Dᵢ
    ω = √(‖K‖∞ / min Dᵢ)
    Cx = L / √(2μ n V),   Ct = Cx (√2 + 2L/hz)
    κ = Ct √Σ kᵢ²/Dᵢ,   F = √Σ mᵢ²/Dᵢ.

Here L is the axial length, V the tetrahedron volume, n the axial
count and hz the smaller transverse step. The sums use free rows.
Cauchy along n successive x edges bounds axial displacement by Cx
times the K norm. For transverse displacement integrate
∂x uᵧ = 2εxy − ∂y uₓ along the same path. The shear costs √2 Cx.
Each tetrahedron has a y edge, giving the remaining derivative bound
2 Cx/hz, likewise for z. Thus the stiffness perturbation maps K norm
to inverse mass norm with factor at most κ.

For ideal motion u and perturbed minus ideal error e, write
g = M(e″+de′)+Ke. With differences Δ taken perturbed minus ideal,

    (I+ΔM M⁻¹)g = Δf − ΔM(u″+du′) − ΔK u + (ΔM M⁻¹ K−ΔK)e.

Energy contraction in the ideal system gives supremum error norm
E ≤ T G, where G is the supremum inverse mass norm of g and T the
history length. For peak base acceleration A and total variation B,
ideal energy norm is at most H=T√mass A. Its time derivative state
has energy norm at most √mass B by differentiating the equation
(starting acceleration zero). Consequently

    G ≤ [F A + δ(√mass B + d H) + κ H] / [1 − δ − T(κ + δ ω)].

Require a positive denominator. Multiply T G by √(Cx²+2Ct²).
Add the ideal field shift from matching tip coordinates, bounded
using twice the ideal displacement bound per transverse grid step.
Positive unit-gain lag and averaging preserve the component bounds.
The implementation uses rational arithmetic and upward square roots.

On one binary64 stack, the four commands bound the effect by 0.000124,
0.000163, 0.000383 and 0.004488 nm respectively. The 28-cell stored
mass differs from its transpose by up to 4.34×10⁻¹⁹ kg. The argument
allows nonsymmetric perturbations. A contraction argument for the
ideal system alone cannot certify the stored time recurrence.

比较理想有理均匀网格与实际二进制稀疏组装的两个连续时间精确解。
同一基座输入、初始静止、质量阻尼，载荷用完整质量矩阵。只界定组装
和端面 yz 坐标偏移，不含分解、时间推进、积分和解的浮点求值。
D 为理想质量矩阵对角线的一半。各单元质量给 M ≥ D。kᵢ、mᵢ 为
自由刚度及完整质量扰动的绝对行和，c 为后者最大绝对列和。沿 n 条
轴向边对正应变用柯西不等式得 Cx；横向用剪应变和轴向位移沿横边
的差分得 Ct。故刚度扰动从刚度范数到逆质量范数至多放大 κ 倍。
按上式将误差写成理想系统受迫响应。基座加速度峰值 A、总变差 B，
初值为零，能量范数分别用 H 和质量平方根乘 B 约束状态与导数状态。
分母须为正。乘位移界后再加端面坐标误差，滞后与曝光保留分量界。
有理运算和向上开方。四例上界依次为 0.000124、0.000163、0.000383、
0.004488 nm。28 格存储质量与转置最大差约 4.34×10⁻¹⁹ kg，推导允许
非对称扰动。理想系统收缩性本身不能证明浮点递推的误差界。

### Check the computed time polynomial / 复核实际时间多项式

```sh
python -Werror -m benchmarks.base_probe_wave_defect --order 8
python -Werror -m benchmarks.base_probe_wave_defect --order 20
```

This is a separate check directly against the ideal rational P1
equations above. It bypasses assumptions about symmetry or accuracy
of the stored matrices, sparse solves and Taylor coefficients.
Keep the binary knots, acceleration samples, time constants and initial
indications. Split each interval into the actual number of equal steps
using rational arithmetic. On each step take the recorded coefficients
rounded to multiples of 2⁻⁸⁰ as an arbitrary trial U,V,Y on [0,1].
Compute these residual polynomials for duration h, base acceleration a
and load map B from full consistent mass and rigid translation,

    U′−hV,   MV′+h(dMV+KU+Ba),   Y′−h(U_tip−Y)/τ.

Sum coefficient norms divided by degree plus one, adding jumps at step
boundaries and initial errors. Bound the first mechanical residual
in K norm and the second in inverse mass norm by the ideal row and
diagonal bounds above. Mechanical jumps use K and M norms. By energy
contraction the sum bounds the whole mechanical state error. Apply
the tip displacement bound, unit-gain lag and the integrated sensor
defect with its jumps. Finally compare the exact trial averages to
the returned gate means. The sparse integer products split signed
values at 34 bits and check row sums before int64 multiplication.

For 26×2×2 at the six original windows, the vector bounds are
0.004132 and 9.96×10⁻⁸ nm respectively. They cover the tip nodes.
They exclude aperture registration, reference solution, shifted
clock interpolation and continuum errors. The earlier assembly-only
allowance is unnecessary for this direct residual comparison.

独立对照理想有理 P1 方程，不要求存储矩阵对称或求解器精确。固定
二进制时刻、加速度、时间常数和初始示值。按实际步数有理等分，记录
每步归一时间多项式，系数取 2⁻⁸⁰ 的整数倍作为任意试解。按上式计算
残差，B 为完整一致质量乘刚性平移。各项系数范数除以次数加一后相加，
计入初始误差与步间跳跃。前两项用刚度及逆质量范数，跳跃用刚度和
质量范数。由理想系统能量收缩性得状态误差界，再用端点位移界、单位
增益滞后、传感器残差和跳跃。最后比较有理窗均值与程序返回值。整数
稀疏乘法按 34 位拆分，乘前查行和防溢出。26×2×2 原六窗节点矢量误差
界分别为 0.004132 和 9.96×10⁻⁸ nm。无需再加组装项，不含测区定位、
独立参照、时钟插值及连续体误差。

### From matrix residual to a continuous aperture fit / 从矩阵残差到连续测区

```sh
python -Werror -m benchmarks.base_probe_clock_box
python -Werror -m benchmarks.base_probe_clock_box --pair --cells 4 --divisions 4
```

Here the target is the explicit binary array fixed_reference_m from
the 48-point Green calculation. No accuracy assumption on the Green
calculation is needed to compare with this array. Use exact uniform
tip geometry and the rational trial above. Integrate it once at the
union of shifted gate edges, rounding each edge up to a binary value
and adding speed times the maximum rounding distance. Bound indication
speed by the coefficient sum of |U_tip−Y| plus both state errors,
divided by the lag per axis, then combine in Euclidean norm S. With
fixed gate width w, the second shift derivative has norm at most 2S/w.
Use S h²/(4w) as the chord allowance over delay step h. Integrate the
projected dual over all clipped triangles as before. Display the lower
and upper fit values rounded outwards.

For cap 12 and centroid radius 10 mm the 26×2×2 result with 32 delay
cells is [10.002875,10.014614] nm. The common 28 and mirrored 40 case
with four delay cells gives [10.21879,10.27092] nm. These bound the
ideal P1 fits relative to the printed target over 0 to 20 µs. They
exclude rate error, continuum error and uncertainty of the target.

目标固定为 48 点格林计算输出的二进制数组 fixed_reference_m。用理想
均匀网格和上述有理试解。对全部平移窗边缘的并集积分，边缘向上取
二进制值，加最大时刻偏差乘速度界。各轴用端点位移与示值之差的系数
绝对值和加两项状态误差，再除以滞后，合成速度范数界 S。固定窗宽 w，
对时偏二阶导数范数至多 2S/w，每格弦差用 S h²/(4w)。再做有理裁剪和
对偶积分，上下界向外取整。峰均比上限 12、重心半径 10 mm、时偏
0–20 µs，26 格分 32 时段为 [10.002875,10.014614] nm，28 与镜像
40 格共用分四时段为 [10.21879,10.27092] nm。仅对固定目标的理想
P1 拟合，不含速率、连续体及目标自身误差。

### Enclose the Green comparison / 格林参照积分界

```sh
python -Werror -m benchmarks.base_probe_green_box
python -Werror -m benchmarks.base_probe_clock_box --green-bound
```

Keep the binary samples, times, lags and initial values and use
L=3/25 m and c²=1920 or 640 exactly. For the single-front kernel
above, round L/c down on a 2⁻¹⁵⁰ grid. Since I₀ ≤ 2 here, the extra
kernel width costs at most four grid units. Use degree 20 for the
bulk exponential and degree 16 for the reflected exponential with
the first neglected term as absolute remainder. Keep terms j=0…8
of I₀. With z=β²T²/4 ≤ 1/16 the positive tail is at most
2 z⁹/(9!)². Integrate each (t²−q²)ʲ exactly in q. Multiply the
resulting kernel error by h³/6 for elapsed time h, since the lagged
ramp primitive is bounded by the unfiltered s²/2.

Integrate the polynomial times s²/2−τs+τ²(1−exp(−s/τ)), s=h−t,
using integration by parts on exponential moments. Bound exp(−x)
at the lower endpoint by expanding at x/64 through degree 30 and
squaring six times with outward dyadic rounding. The calculation
includes the initial lag memory and the errors at both gate edges.
An independent 50-digit nested quadrature checks the last x gate.

The largest component enclosure radius is below 5.07×10⁻²³ m.
The maximum gate vector difference from the 48-point calculation
is bounded by 3.38×10⁻¹¹ nm on this stack. Including that difference
still gives [10.002875,10.014614] nm at 26×2×2. The reference gates
stay fixed while prediction gates shift. This is a comparison to the
given single-front model and leaves the original holdout score intact.

固定二进制采样、时刻、滞后和初值，取精确长度 3/25 m、波速平方
1920 或 640。波前到时向下取至 2⁻¹⁵⁰ 格，I₀ ≤ 2，核误差至多四格。
主体与反射指数分别取 20 和 16 次，误差用首个舍项。I₀ 取 0 至 8
项，正尾界见上式。沿传播坐标精确积分各幂次，核误差乘经历时间的
三次方除以六。滞后斜坡原函数用指数矩分部积分，指数自变量除以
64 后展开至 30 次，六次平方向外取整。计入初始记忆和两窗边误差。
另用 50 位嵌套求积核对 x 末窗。最大分量半径低于 5.07×10⁻²³ m，
本栈 48 点求积的窗矢量差上界 3.38×10⁻¹¹ nm。计入后 26 格仍为
[10.002875,10.014614] nm。只平移预测窗，固定参照窗，仅与给定
单波前模型比较。原留出评分不变。

### Rate boxes with the checked Green reference / 速率区间与格林参照复核

```sh
python -m benchmarks.base_probe_clock_box --pair --cells 8 --divisions 4 --rate-ppm 1000 --green-bound
python -m benchmarks.base_probe_clock_box --pair --cells 8 --divisions 4 --rate-ppm 1000 --green-bound --local
python -m benchmarks.base_probe_clock_box --pair --cells 4 --divisions 4 --rate-ppm 1500 --green-bound
```

The rational comparison also accepts a symmetric integer ppm radius.
Use four rate intervals by default. Combine the affine clock formula
above with speed bounds from the trial and the rational state error.
Over each delay and rate rectangle the local option takes separate
speed bounds on the two swept endpoints. Retain a bound over the
entire swept gate for the rate term involving the mean derivative.

Across 28 and x-mirrored 40 cells with ±1000 ppm, global speed gives
[9.999803,10.025476] nm. Local speed reduces the largest chord allowance
from 0.014311 to 0.010061 nm and gives [10.004054,10.025476] nm.
At ±1500 ppm even global speed gives [9.86443,9.92501] nm. This checks
sensitivity to clock assumptions, using fixed reference gates and the
same two discrete models throughout.

有理复核可给对称整数 ppm 半径，默认速率分四段。仿射钟差公式配合
有理状态误差估计速度。local 在每个时偏与速率矩形内分别求两端扫过
区间的速度界，涉及均值导数的速率项仍取整个扫过窗。28 格和 x 镜像
40 格、±1000 ppm，全局速度得 [9.999803,10.025476] nm 未决。局部速度
使最大弦差由 0.014311 降至 0.010061 nm，得 [10.004054,10.025476] nm。
±1500 ppm 时全局速度已得 [9.86443,9.92501] nm。固定参照窗与两模型，
只检查对时钟假设的敏感性。

### Calibrate before averaging / 先标定再积分

```sh
python -m benchmarks.base_probe_sample_curve |
  os-physics --analysis base_history - --fields density_groups/pair/retained,density_groups/pair/standard_weights
```

For paired displacement logs on every axis use sample_standards
instead of standards or zero_radius_m. Use the same three arrays as
for affine calibration, now with two or more rows. First apply the
log scale and zero. Interpolate between the bracketing standards
at each contributing sample. Then integrate a piecewise linear
history of the calibrated samples in time. Reject extrapolation
even when the mean is in range. The same uncertain reference values
apply throughout both logs per axis. standard_weights is indexed
by standard, stacked gate, probe. Use it with fitted_reference_m
to replay calibrated_m. The log covariance still concerns nominal
indications only. This model assumes sampling after the sensor lag.

For the synthetic three standards, ±1 nm at each, the joint peak lies
in [23.06,44.04] nm. Applying the fitted curve to the nominal z
window means instead shifts one reading by about 76 nm. The data
are constructed to test processing order.

每轴都有两端日志时可用 sample_standards 替换 standards 或 zero_radius_m。
沿用三组数组，行数可为二及以上。先用日志增益与零位，再对每个参与样本
在相邻基准间插值，最后将已标定样本按时间线性插值求窗均。即便均值在
范围内，样本外推仍拒绝。每轴两份日志共用同一组有界参考值。
standard_weights 按基准、合并窗、探头排列，可配 fitted_reference_m
复算 calibrated_m。日志协方差仍只涉及标称示值。假定滞后后采样。
合成三点各 ±1 nm，联合峰差 [23.06,44.04] nm。若对 z 标称窗均直接
应用拟合曲线，其中一窗相差约 76 nm。该数据为检验处理顺序构造。

### Fit detector axis registration / 拟合测轴配准

```sh
python -m benchmarks.base_probe_rotation --radius-mrad 1 |
  os-physics --analysis base_history - --fields density_groups/pair/retained
```

A two-axis group can supply increasing rotation_knots_rad. Rotate
the first measurement direction toward the second in their plane.
Hold the aperture geometry fixed and use the same angle across all
gates and placements. Require equal lags, or neither channel filtered.
For absolute readings require zero initial indications. In the change
fit the initial memory cancels.

Express residuals_m in the nominal basis by rotating both observations
and their calibration effects into it. Each projected direction tests
both ends of a rotation interval. Subtract the angular chord allowance
using the norm of each observation plus the norms of all its uncertain
contributions as a second derivative bound. rotation_delay_lower_m
lists lower bounds by angle interval then delay interval. rotation_rad
gives the trial angle. Zero shifts and fitted calibration values still
refer to the channel coordinates.

Rotating the synthetic indication axes by 2 mrad produces over 12 nm
peak discrepancy if ignored. Allowing ±1 mrad gives [3.20,10.15] nm,
while ±2 mrad admits less than 1 nm. This calculation does not move
the detector footprint or include tilt out of the measurement plane.

双轴组可给递增的 rotation_knots_rad。第一测轴在平面内向第二轴旋转，
保持测区几何不动，跨窗跨位置共用角度。要求相同滞后或均不滤波，绝对
示值要求初值为零，差值拟合中初值相消。将观测及标定误差转回标称坐标
得 residuals_m。每个投影方向检查角区间两端，用观测范数加各不确定
贡献范数之和界定二阶导数，扣除弦差。rotation_delay_lower_m 按角度区间、
时偏区间排列，rotation_rad 给见证角。零位及标定值仍用通道坐标。
合成测轴旋转 2 mrad，忽略时峰差超过 12 nm。允许 ±1 mrad 可得
[3.20,10.15] nm，±2 mrad 时可低于 1 nm。未考虑测区移动或面外倾斜。

### One fit over a placement interval / 放置区间上的同一拟合

```sh
python -m benchmarks.base_probe_placement_box
python -m benchmarks.base_probe_placement_box --axis z --radius-um 200
```

Translate the whole 48×8 mm detector in one tip coordinate. Its density
and centroid constraint move with it. Keep delay in [0,20] µs and rate
fixed. Require the swept target to precede the first lateral arrival.
On every touched triangle the directional derivative is the vector
difference on the parallel edge divided by edge length. Include the
two nodal error bounds and take the largest slope S. Continuity gives
the same Lipschitz bound across faces, under normalized integration,
and after minimizing over density and delay.

minimum_peak_nm allows a favorable placement. For neighboring sampled
lower bounds a,b at spacing h, use the maximum of a−Sh, b−Sh and
(a+b−Sh)/2 between them. fixed_fit_worst_nm minimizes the worst
discrepancy over placements using one common fit. Bound it below by
the largest sampled lower bound and above by transporting one sampled
trial to all placements at cost S times the farthest distance.

In the 26-cell synthetic example ±1 mm along y gives [9.699,9.963]
and [10.117,10.575] nm respectively. With ±0.2 mm along z the results
are [9.914,10.044] and [10.002,10.202] nm. The first z result remains
unresolved at 10 nm. The chosen grid uses eight delay cells, so the
nominal sample alone has a wider bracket than the earlier 32-cell run.

端面 48×8 mm 探头沿一轴整体平移，密度及重心约束一同移动。时偏
0–20 µs，速率固定，整个扫过区须早于侧向波到达。在各三角形用平行边
两端矢量差加两节点误差界后除以边长，最大值 S 由连续性跨面成立，
归一积分及对密度和时偏取最优后仍成立。允许有利位置时，相距 h 的
相邻位置下界 a、b 在段内给出 a−Sh、b−Sh 和 (a+b−Sh)/2 三者最大值。
若只选一份拟合应对全部位置，以各点下界最大值作下界，以某个试探的
上界加 S 乘最远距离作上界。26 格合成例 y ±1 mm 两结果依次为
[9.699,9.963] 与 [10.117,10.575] nm。z ±0.2 mm 为 [9.914,10.044]
与 [10.002,10.202] nm，第一项在 10 nm 未决。时偏分八段，标称位置
单点范围比上文 32 段宽。

### Use edge jumps when the detector moves / 用边界斜率跳跃约束平移

```sh
python -m benchmarks.base_probe_placement_joint
python -m benchmarks.base_probe_placement_joint --axis z --radius-um 200
python -m benchmarks.base_probe_placement_joint --axis z --radius-um 200 --cells 16 --divisions 10
```

Pull the sampled positions back to the same detector coordinates and
intersect their face partitions. Stack all positions in one fit to
keep one density and clock. For a favorable placement instead bound
each delay and translation rectangle with the same projected direction
at all four corners.

A fixed density bounded by cap divided by area gives a Lipschitz bound
on the slope of the translated mean. For each internal edge clip it to
the swept box. The set crossing the edge in a translation h has area at
most |h| times the clipped length projected perpendicular to the motion.
Multiply that projection by the norm bound on the jump of directional
derivative, sum over edges, then multiply by cap divided by area.
The resulting C applies even to discontinuous densities. Add C h²/8
to the worst sampled trial for the fixed fit and subtract it in the
favorable lower bound. The test with a uniform aperture crossing
|y−120| in mm recovers curvature 2/48 per mm.

With the preceding inputs the y placement allowance drops to 0.04059 nm.
The joint fixed-fit bracket is [10.115,10.230] nm and the favorable
bracket is [9.888,9.958] nm. The separate slope-based lower bound
10.117 nm remains valid. For z, fixed and favorable results are
[10.002,10.056] and [9.987,10.041] nm on the initial partition.
With 16 delay intervals and ten area subdivisions, z gives
[10.009,10.022] and [9.994,10.006] nm. The favorable result remains
unresolved.

把各位置拉回同一探头坐标，求面片公共剖分。固定拟合同时堆叠所有位置；
有利位置则在时偏与平移矩形的四角检查同一投影方向。每条内边裁到扫过区，
平移 h 时穿过此边的面积至多为 |h| 乘裁后边在垂直平移方向上的投影长度。
投影长度乘方向导数跳跃范数界后求和，再乘峰均比上限除以面积，得到均值
斜率的变化率界 C，密度不连续也适用。固定拟合上界加 C h²/8，有利位置
下界扣除同一项。均匀密度跨过 |y−120| 的解析例复现每毫米 2/48。
沿 y 余项降至 0.04059 nm，固定与有利位置分别 [10.115,10.230] 和
[9.888,9.958] nm，上文 10.117 nm 下界仍有效。沿 z 初算分别为
[10.002,10.056] 和 [9.987,10.041] nm，16 时段十等分后为
[10.009,10.022] 和 [9.994,10.006] nm。有利位置仍未决。

### Replaying a favorable placement / 复核有利位置

```sh
python -m benchmarks.base_probe_local_fit
```

Fix z at +0.2 mm and delay at zero for the same synthetic eighth pulse.
Approximate the lower 1/12 quantile of the projected field with centroid
scores. Quarter triangles spanning that level. This heuristic only
allocates cells. Each round checks a dual bound on the original faces
and a rational piecewise constant density with cap 12 and centroid
radius 10 mm. The witness lists positive masses and triangle vertices
in mm relative to the translated center. Replay checks containment,
nonoverlap, mass, cap and centroid, and integrates the original affine
fields using barycentric coordinates. Include the time and reference
error on both sides.

After six refinements the fixed-position, fixed-delay bracket is
[9.99776,9.99799] nm. Only its upper endpoint applies to minimization
over placement and clock. This resolves feasibility for one favorable
placement, while a single fit over the full z interval still requires
more than 10 nm. This post hoc calculation leaves both historical
holdout failures unchanged.

仍用第八次合成脉冲，固定 z 偏移 +0.2 mm、时偏为零。用投影场在
各片重心的分数估计下侧 1/12 分位，把跨此值的三角形四等分。这一
启发式仅用于分配网格。逐轮在原始面片核对对偶下界，并检查峰均比
上限 12、重心半径 10 mm 的有理分片常密度。见证给出正质量及相对
移动后中心的三角形顶点（毫米）。回放检查包含、无重叠、质量、上限
及重心，按重心坐标在原始仿射场积分。上下界均计时间与参照误差。
六次细分后该固定位置与时偏下为 [9.99776,9.99799] nm，仅上端适用
于自由选位置和时偏。有利位置可低于 10 nm，同一拟合覆盖整个 z
区间仍超过 10 nm。事后分析保留两次原留出失败。

### Rotate before channel filtering / 在通道滤波前旋转

```sh
python -m benchmarks.base_probe_channel_rotation | os-physics --analysis base_history - --fields density_groups/pair/retained/minimum_peak_m
```

For two different response times use channel_rotation_knots_rad in
place of rotation_knots_rad. At positive angle θ the first axis turns
toward the second. Keep the aperture fixed. Each channel filters its own
nominal and quarter-turn projections with its own time constant (or no
filter). Combine the results as A cos θ + B sin θ. This order matters
because filtering the two nominal axes separately and then rotating
those readings would mix different impulse responses. Absolute readings
retain each channel’s initial memory. Changes cancel the common initial state of
each channel. Residuals, zero shifts and standards use channel axes.

For a fixed projected direction, bound the angle chord at each delay
endpoint using hypot(max |A|, max |B|). Over the delay interval use the
hypotenuse of the two delay curvature bounds. Apply the same procedure
to omitted-mode intervals, swapping endpoints for negative coefficients.
One density, angle, delay and calibration apply to all windows. These
are floating-point bounds conditional on the modal model. Individual
probes still report nominal-axis fits.

The synthetic example generates uniform aperture means by explicit axis
projection at 2 mrad with 5 ms and 1 ms filters. A grid with only
−4 and +4 mrad leaves over 10 nm in its best sampled trial, while
its interval lower bound admits zero to numerical precision. Including
2 mrad recovers the readings to within 1e−17 m.

不同响应时间的双轴组用 channel_rotation_knots_rad 代替
rotation_knots_rad。正角度令第一测轴转向第二轴，保持测区不动。
在每个通道分别对标称投影和正向四分之一圈投影用本通道的时间常数
滤波或均不滤波，再合成 A cos θ + B sin θ。先按各自时间常数
滤波再直接混合两通道会混淆脉冲响应。绝对示值保留各通道初始记忆，
差值则各通道共同初值相消。残差、零偏和标定均在通道坐标中表示。

对固定投影方向，在时偏两端以 hypot(max |A|, max |B|) 界定角度
弦差的二阶导数。时偏弦差按两项时偏曲率界的平方和开根计算。
遗漏模态区间同理，遇负系数交换上下端。全部时间窗共用同一份
密度、角度、时偏和标定。界限基于所选模态模型与浮点计算。
单探头仍给出标称轴结果。合成例按 2 mrad 直接投影，以 5 ms 和
1 ms 滤波，生成均匀测区均值。仅用 ±4 mrad 时采样试探最小值仍超
10 nm，区间下界在数值精度内允许零。加入 2 mrad 后误差低于
1e−17 m。

### Two translations and a drifting clock / 二维放置与共同漂移时钟

```sh
python -m benchmarks.base_probe_registration
```

Allow ±1 mm in y, ±0.2 mm in z, 0–20 µs offset and ±100 ppm rate
in the same eighth synthetic comparison. At a clock corner project
onto a fixed combination of gate vectors with sum of norms at most
one. Include the centroid multiplier. Recompute the capped support
for this direction at every clock and placement knot. A linear
combination of corner lower bounds remains valid for one density.
Subtract local clock chords and both translation chords. For each
translation clip edges against the full swept rectangle, so its bound
is uniform in the other coordinate. The fixed-fit lower bound can also
use a single adverse placement and omit both translation allowances.

At zero delay and the negative rate limit, construct two rational
witnesses. single_witness applies at (−1,+0.2) mm relative to nominal.
common_witness applies to the full rectangle using one overlaid face
partition. Recheck every triangle, take the largest sampled error for
the common trial and add both translation chords. No assumption of
monotonicity or optimality at the corners is needed.

第八次合成对照同时允许 y ±1 mm、z ±0.2 mm、时偏 0–20 µs 和钟率
±100 ppm。在一个钟差角点求各窗矢量投影方向，范数和不超过一。
计入重心乘子，在全部钟差和放置节点重新计算限峰支持值。同一密度
下可用角点下界的凸组合，扣局部钟差弦差和两个平移弦差。两轴分别
在完整扫过矩形裁边，对另一轴一致有效。固定拟合的下界也可只选一个
不利位置，无需扣平移弦差。

取零时偏及负钟率极限构造两份有理见证。single_witness 用于相对
标称位置 (−1,+0.2) mm，common_witness 则在公共面片剖分上覆盖
整个矩形。逐片复核，后一项取采样最大误差并加两个平移弦差。
不假设单调性或角点最优。

At 26×2×2 the favorable bracket is [9.8192,9.8770] nm and the
fixed-fit bracket [10.0683,10.1315] nm. An earlier trial at (+1,+0.2)
mm gave an upper bound of 10.0802 nm and left feasibility unresolved.
Neither trial changes the historical holdout failures.

26×2×2 时有利位置 [9.8192,9.8770] nm，同一拟合覆盖全区间
[10.0683,10.1315] nm。先前 (+1,+0.2) mm 试探仅得上界
10.0802 nm，可行性未决。两次历史留出失败保持不变。

### Delay curvature from modal motion / 用模态运动界收紧时偏弦差

```sh
for flag in '' '--delay-motion-bounds'; do
  python -m benchmarks.base_probe_sweep --delay-cells 1 --count 6 $flag |
    os-physics --analysis base_history - --fields relative_probes/side/candidates/0/sweep/envelope
done
```

Set delay_motion_bounds to true on a swept probe with delay_knots_s.
Use displacement, speed and acceleration bounds D,V,A for each mode,
from the force impulse, total variation and slope jumps. For zero
memory and a lag τ, replace V by U=min(V,2D/τ) and A by
min(A,(V+U)/τ). This follows from τy′=q−y and contraction of the
first two derivatives for a mode starting at rest. Without a filter
use U=V and the original A. For gate width h take the lesser of
acceleration and 2U/h before summing with absolute modal weights.
Include initial memory once via |y₀|(1−exp(−h/τ))/(τh) for absolute
means. Apply the calculation separately to retained and omitted modes,
keeping the smaller of the previous and new curvature bounds. The
default calculation is unchanged.

On the six-mode synthetic sweep the first endpoint change has retained
interval width 7.966 nm before and 5.308 nm after. With all-mode
correction its width changes from 18.408 to 15.744 nm. Interpolation
uncertainty decreases but the truncated prediction still differs from
the full response.

有 delay_knots_s 的扫掠探头可启用 delay_motion_bounds。由载荷冲量、
总变差和斜率跳跃得各模态的位移、速度、加速度界 D、V、A。零记忆、
滞后 τ 时用 U=min(V,2D/τ) 及 min(A,(V+U)/τ)，依据 τy′=q−y
及静止起步时前两阶导数经滤波不放大。无滤波则 U=V，沿用 A。
窗宽 h 时逐模态取加速度界与 2U/h 的较小者，再按投影绝对值求和。
绝对均值另计初始记忆 |y₀|(1−exp(−h/τ))/(τh)。保留和遗漏模态分开
计算，各自与原曲率界取小，默认行为不变。六模态合成例的首窗两端
示值差区间宽度从 7.966 降到 5.308 nm，含全模态修正时从 18.408
降至 15.744 nm。插值不确定性减小，截断预测与完整响应仍有区别。

### Fit a shared clock rate with the measurement axes / 测轴与共同钟率联合拟合

```sh
python -m benchmarks.base_probe_channel_rotation --rate-ppm -1000 |
  os-physics --analysis base_history - --fields density_groups/pair/retained
```

Add increasing rate_knots_ppm to a density group. A recorded gate
coordinate t maps to mechanical time (1+r)t+d, with r in fractional
units and d from delay_knots_s. The scale must be positive. All shifted
windows, including the individual zero-rate calculations, must fit
inside the drive record. Keep observed logs and calibration on the
recorded clock. Readout time constants remain in physical seconds.
One scale, offset, density, calibration and optional angle apply to the
whole group.

Use the same projection and centroid multiplier at every corner of each
cell. In a gate [a,b] of recorded width h, rate curvature is the mean of
t² times acceleration. Its absolute value is bounded by b²A for
acceleration bound A. Integrating once by parts gives another bound
2b²V/((1+r)h) for speed bound V. Thus b² times the delay curvature
allowance at the shortest width suffices, also per mode with
delay_motion_bounds. For a decaying initial indication, t² ≤ b²
and the second derivative has fixed sign. Interpolate angle first,
then delay and rate, adding the respective chord allowances. Keep
calibration effects common when projecting at each corner.

rate_ppm reports the trial rate. rate_delay_lower_m is indexed by rate
interval then delay interval. With either rotation model,
rate_rotation_delay_lower_m inserts the angle interval between them.
Individual probes keep their zero-rate summaries. The synthetic
generator explicitly stretches the gate endpoints before exposure and
uses distinct filters on the projected axes. This tests registration,
without validating a physical instrument.

密度组可给递增的 rate_knots_ppm。记录时刻 t 映射到机械时间
(1+r)t+d，r 以百万分率输入后换成小数，d 来自 delay_knots_s。
比例必须为正，所有平移后的窗及单探头零钟率例都须在激励记录内。
实测日志及标定用记录时钟，滤波常数以物理秒计。全组共用钟率、
时偏、密度、标定和可选转角。

每格所有角点使用同一投影和重心乘子。记录窗 [a,b] 宽 h，钟率
二阶导数是 t² 乘加速度的均值，以 b²A 界定。分部积分另得
2b²V/((1+r)h)，A、V 分别为加速度和速度上界。故可用最短窗的时偏
曲率界乘 b²，启用 delay_motion_bounds 后对每个模态也成立。
初始记忆指数项二阶导数符号固定，仍用 t² ≤ b²。依次对转角、
时偏和钟率插值并累加弦差。角点投影时保留标定共用关系。

rate_ppm 给试探钟率，rate_delay_lower_m 按钟率区间、时偏区间排列。
使用任一种转角模型时，rate_rotation_delay_lower_m 在两者之间插入
转角区间。单探头仍给出零钟率结果。合成生成器直接伸缩曝光窗端点，
分别对旋转后的投影滤波，用于检验配准算法，未验证真实仪器。

### Independent strip response constraints / 独立条带响应约束

```sh
python -m benchmarks.base_probe_registration |
  python -c 'import json,sys
from benchmarks.base_probe_bins import fractions
print(list(map(float, fractions(json.load(sys.stdin)["single_witness"], 4))))'
python -m benchmarks.base_probe_bins
```

The 9.877 nm favorable trial puts about 73.27% of its response in
the first 12 mm of the detector along y and 26.73% in the last 12 mm.
A peak cap and centroid disk permit this. A separate scan could constrain
the integrated sensitivity of each strip without prescribing a uniform
response within it. Keep each strip in detector coordinates.

Use os_physics.base_probe_bins.projected_lower(bins, bounds, cap).
Partition the aperture into disjoint bins. Each bin lists triangles as
(area fraction of the whole aperture, three scalar field values).
Give a lower and upper normalized response mass per bin. Exact fractions
are supported. The caller supplies the geometry partition. For bin i
choose any threshold tᵢ. Its contribution for unknown mass mᵢ is at
least tᵢmᵢ minus cap times the area integral of max(tᵢ−field,0).
Estimate thresholds by area quantiles, then integrate exactly on each
affine triangle. Minimize the linear term by filling the cheapest bins
first subject to unit total and the mass intervals. The result is a
rational lower bound in the field units. Inconsistent mass limits raise
an error.

9.877 nm 的有利试探沿 y 在最初 12 mm 集中约 73.27% 响应，在最后
12 mm 集中约 26.73%。峰均比和重心限制仍容许此分布。独立扫描可约束
各条带的积分灵敏度，带内仍允许不均匀，条带随探头移动。

用 os_physics.base_probe_bins.projected_lower(bins, bounds, cap)。
调用方给出互不重叠的分区，每区列出三角形占探头总面积的分数及三个
顶点的标量场值，另给各区归一响应质量上下限，支持精确分数。对任意
阈值 tᵢ，本区贡献下界为 tᵢmᵢ 减峰均比上限乘 max(tᵢ−场值,0)
的归一面积积分。用面积分位估计阈值，再在仿射三角形上精确积分。
线性项按阈值从低到高分配剩余质量，保持总和为一及各区间约束。
返回与输入场同量纲的有理下界，区间不相容时报错。

For the previous 26×2×2 clock and placement box, assume each of four
strips has normalized mass 0.25 ±10% relative. A fixed projection
from a uniform trial, checked at cap 12 without using the centroid
constraint, gives a lower bound of 10.2281 nm even for favorable
placement. With --tolerance-pct 40 and 75 it gives 9.3211 and
8.3054 nm, both inconclusive. These are hypothetical scan constraints.
No new measurements or holdouts were used.

沿用 26×2×2 的钟差及二维放置区间，假设四条带质量均为 0.25，
相对误差 ±10%。取均匀试探的投影方向，在峰均比上限 12 下复核，
即使不用重心约束且允许有利放置，下界仍达 10.2281 nm。
--tolerance-pct 取 40 和 75 时下界降至 9.3211 和 8.3054 nm，
均未决。扫描约束为假设，未引入新测量或留出。

### Fit a density under the strip limits / 按条带质量范围拟合密度

```sh
python -m benchmarks.base_probe_bins --tolerance-pct 40 --divisions 4
python -m benchmarks.base_probe_bins --tolerance-pct 75 --divisions 4
```

Positive divisions requests a piecewise constant trial at the
(−1,+0.2) mm, 0 µs, −100 ppm corner. Subdivide each clipped triangle
and enforce strip limits in the linear program. Repair the proposed bin
totals with exact arithmetic and redistribute each bin total inside
the cell capacities. The symmetric limits admit the uniform density, so
mixing toward it to meet the centroid bound preserves all strip
constraints. Replay the density on the original aperture faces and clip
it again to verify strip fractions. Use the trial projection and
centroid multiplier for a separate lower bound over the full placement
and clock domain. The lower bound still permits arbitrary nonnegative
densities within the cap and strip limits.

正 divisions 在 (−1,+0.2) mm、0 µs、−100 ppm 角点试探分片常密度。
裁后逐片细分，在线性规划中限制条带质量。精确修复每条带总质量，再在
条带内按格容量修复。对称约束容许均匀密度，故向均匀混合以满足重心
要求仍保留条带约束。回到原探头面片复核密度，再裁切核验条带质量。
用试探得到的投影和重心乘子另算全放置和钟差区的下界。下界仍允许
在峰均比和条带约束内任取非负密度。

With four subdivisions and 10%, 40%, 75% relative allowances the
favorable brackets are [10.7903,10.9216], [10.4365,10.5177] and
[10.1491,10.2264] nm respectively. The new projections resolve the
last two under the assumed scan limits. The 40% trial has exact
strip masses 0.35, 0.35, 0.15, 0.15. The original unconstrained
scan case remains separate.

四等分下相对误差 10%、40%、75% 的有利放置范围依次为
[10.7903,10.9216]、[10.4365,10.5177]、[10.1491,10.2264] nm。
在这些假设的扫描约束下，新投影判明后两种情况均超过 10 nm。
40% 试探的条带质量恰为 0.35、0.35、0.15、0.15。原无条带约束
结果继续单列。

### Use a calibration grid on a density group / 密度组使用二维标定网格

```sh
python -m benchmarks.base_probe_cell_mass |
  os-physics --analysis base_history - --fields density_groups/pair/retained/minimum_peak_m,density_groups/pair/retained/cell_mass
```

Optional response_cells uses increasing detector coordinate arrays
u and v from 0 to 1. Each mass_bounds[i][j] gives lower and upper
fractions of the total response over u interval i and v interval j.
Use exact fractions as strings for nonbinary rationals. The grid moves
with the aperture. The fractions must allow a unit total under the
density cap. A nonuniform starting trial is supported.
Each triangle in response_partition gives the source triangle index,
cell indices and exact vertices in aperture coordinates. triangle_mass
lists its subdivisions² trial masses in the order used for the original
cap fit. cell_mass gives exact totals with v changing fastest.

Clip the shared face partition before fitting. Transfer residual and
motion bounds by nonnegative barycentric weights. For every lower
projection enforce both the peak cap and the cell integrals over
continuous densities. Calibration, clock and angle still apply to all
the same gates. Single-axis results keep their original partition and
do not impose the group grid. The witness is piecewise constant on the
refined triangles. Floating modal traces and interpolation weights are
not outward rounded.

密度组可选 response_cells。u、v 为从 0 到 1 的递增探头坐标，
mass_bounds[i][j] 是第 i 个 u 区间、第 j 个 v 区间内响应占总量
的上下限。非二进制有理数可用精确分数字符串。网格随探头移动。
各区间在限峰条件下应容许总质量为一，可用非均匀初始试探。
response_partition 逐三角形给出源片编号、网格索引与精确局部顶点。
triangle_mass 逐片列出 subdivisions² 个试探质量，次序同原限峰拟合。
cell_mass 为各格精确合计，v 变化最快。

先裁公共面片分区，按非负重心坐标转移残差和运动界。下界对每个投影
同时考虑峰均比和连续面密度的各格积分。各窗仍共用标定、时钟与转角。
单轴结果保留原剖分，不施加组标定网格。试探密度在细分三角形上分片
为常数。浮点模态历程与插值权重未做向外舍入。

### Asymmetric calibration and centroid feasibility / 非对称标定和重心可行性

```sh
python -m benchmarks.base_probe_cell_mass --asymmetric |
  os-physics --analysis base_history - --fields density_groups/pair/retained
```

Start with a constant density in each cell after enforcing the mass
intervals and total. If the centroid misses the open disk, minimize
a sequence of linear lower models of the centroid norm. Repair each
proposed set of masses exactly. Use a feasible trial as the anchor
for convex combinations in later fits. If no interior trial is found,
test the last centroid direction against the continuous capped support,
using rational aperture coordinates in meters. A strict separating
plane shows inconsistent inputs. Otherwise the trial remains unresolved
and increasing the subdivision count may help. A boundary-only solution
need not be recovered.

For the synthetic 20 mm patch at peak factor 5, a 70/30 split along u
admits a centroid within 1 mm even though the initial cell means give
a 2 mm offset. With 90/10 and peak factor 2, the largest possible u
offset is −3.1 mm. Put the left mass in the 9 mm nearest the center and
the right in the last 1 mm to attain this extremum.

先按各格质量范围及总量构造格内常密度。重心若不在开圆盘内，
逐次最小化重心范数的线性下估计，精确修复各次质量。以后拟合
向可行试探做凸组合。未找到内点时，沿末次重心方向在连续限峰
密度上复核，使用以米计的有理探头坐标。严格分离平面能证明输入
不相容，否则仅记试探未决，可增加细分数。仅在边界可行时可能
找不到解。

20 mm 合成测区沿 u 按 70/30 分配，格内常密度使重心偏移 2 mm，
峰均比上限 5 时仍可找到重心在 1 mm 内的分布。90/10 且峰均比
上限 2 时，最大 u 偏移仅 −3.1 mm。左半质量放在最靠近中心的
9 mm，右半质量放在最外缘 1 mm 即达该极值。

### Separate channel memory from orientation / 分开处理通道记忆和转角

```sh
python -m benchmarks.base_probe_channel_rotation --memory --rate-ppm -1000 |
  os-physics --analysis base_history - --fields density_groups/pair/retained
```

For channel_rotation_knots_rad and absolute readings, initial_m is
an indication already stored in the channel at mechanical time zero.
Rotate the two zero-memory projections, then add the initial state
once. For an opening a and width h after clock mapping this contributes
M = initial_m exp(−a/τ) (1−exp(−h/τ)) τ/h. The angle derivative
vanishes. Add |M|/τ² at the earliest shift to the delay curvature.
M decreases in magnitude with increasing rate for nonnegative recorded
times, so the lower rate supplies the larger allowance. In a difference
this term cancels. The older rotation_knots_rad model still requires
zero initial states for absolute readings.

The synthetic direct replay uses +20 µm and −8 µm initially. A zero
initialization assumption gives more than 1 µm discrepancy in the
fixed-rate example. With the supplied states, both the fixed-rate
and −1000 ppm replays fit within 1e−17 m.

channel_rotation_knots_rad 的绝对示值把 initial_m 视作机械时刻零
已存入本通道的读数。旋转两份零记忆投影后，仅加一次初始记忆。
映射后开窗 a、窗宽 h 时，贡献为
M = initial_m exp(−a/τ) (1−exp(−h/τ)) τ/h。其转角导数为零。
在最早时偏处取 |M|/τ² 加到时偏曲率上。记录时刻非负，钟率增大时
|M| 减小，故取较低钟率的界。差值中该项相消。旧 rotation_knots_rad
模型的绝对示值仍要求初值为零。合成直接回放初值为 +20 和 −8 µm，
固定钟率例若假设初值为零，误差超过 1 µm。按给定初值时，固定钟率
和 −1000 ppm 两例的误差均低于 1e−17 m。

### Enclose a frozen modal tail with integer arithmetic / 用整数运算复核固定模态尾项

```sh
python -m benchmarks.base_probe_modal_box
python -m benchmarks.base_probe_modal_box --bits 128
```

For an independent gate check use
`os_physics.modal_gate_box.averages(square, decay, projection, times, force, windows, tau=None, bits=160)`.
Each mass-normalized mode obeys q″ + decay q′ + square q = F, starting
at rest. Use seconds, coefficients in s⁻¹ and s⁻², force per unit modal
mass at increasing times, and a signed projection coefficient per mode.
The drive interpolates linearly. Pass overlapping or disjoint gates
and optionally a first-order lag τ in seconds with zero memory. For a
shared readout the same initial term cancels between full and retained
predictions. The output gives rational pairs for mean projected motion.
Freeze only the omitted modes to check truncation. This calculation
does not enclose input rounding, eigenvectors, spatial errors or omitted
physics.

For each mode choose a power of two r near its angular frequency.
Propagate (q, q′/r, F/r², F′/r³, filtered q, r times local area).
Split at every knot and gate edge. Reset the local area and insert
the exact drive and slope at each split. Scale the transition argument
by powers of two until its infinity norm is at most 1/2. Evaluate the
exponential polynomial by Horner steps. Stop at degree m when
2/(2^(m+1)(m+1)!) fits in one dyadic unit and add that unit to each
entry radius. Square back. For matrix centers A,B and radii U,V, use
|A|V + U(|B|+V) and include the actual center division remainder
before rounding radii upward. Sum area centers and radii exactly,
including only the pieces inside each gate.

In the earlier synthetic 120 of 180 mode example, the five omitted
contributions are about +5.676, +1.752, +1.802, +0.9904 and +0.2835 pm.
The earlier coherent bounds contain all five, with signs unresolved
for the second and fourth. The integer calculation resolves those
two for the frozen data. At 160 bits the largest interval width before
outward binary64 conversion is below 1.65e−32 m, including the two
adjacent-time gates. This is a retrospective numerical check.

独立复算用上列 averages。质量归一模态从静止开始，满足
q″ + decay q′ + square q = F。时间用秒，系数单位分别为 s⁻¹、s⁻²。
给递增时刻的单位模态质量载荷、逐模态带符号投影系数和曝光窗。
激励分段线性，窗可重叠。可加零记忆一阶滞后，τ 用秒。相同读出
初值在完整与截断预测之差中相消。返回投影运动均值的有理区间。
只输入遗漏模态即可核查截断，不包括输入舍入、特征向量、空间误差
或遗漏物理效应。

每模态取接近角频率的二次幂 r，推进状态为 q、q′/r、F/r²、F′/r³、
滤波位移与局部积分乘 r。在激励节点和曝光边界切分，每段重新置入
精确激励及斜率并清空局部积分。矩阵指数自变量按二的幂缩小到无穷
范数不超过 1/2，以霍纳法求多项式。当 2/(2^(m+1)(m+1)!) 不超过
一个二进制网格单位，取 m 阶并给各元素半径加该单位，再逐次平方。
中心 A、B 及半径 U、V 的积用 |A|V + U(|B|+V) 界定，计中心除法
余数后向上取整。精确累加各窗覆盖段的面积中心及半径。

此前 180 模态保留 120 的合成例，五窗遗漏贡献依次约为
+5.676、+1.752、+1.802、+0.9904、+0.2835 pm。原相干界全部覆盖，
其中第二和第四窗符号未决。固定输入后整数复算判明这两窗为正。
160 位时含相邻浮点时刻的两窗在内，转为向外取整的双精度数之前
最大区间宽度低于 1.65e−32 m。仅为事后数值复核。

### Continuous clock uncertainty on a frozen tail / 固定尾项的连续时钟误差

Use `python -Werror -m benchmarks.base_probe_modal_box --clock`. The installed
`os_physics.modal_gate_box.clock_averages` takes the same data as `averages`
plus `offset_s=(low, high)` and `rate=(low, high)`. Map both gate labels
by t ↦ rate × t + offset, leaving drive times and lag fixed. Give positive
dimensionless rates. Each rational interval covers all clocks separately
for that gate. Its extremum need not occur at the same clock as another's.

At the center clock let a,b be mapped endpoints, L,R their labels, y the
projected signal and M its gate mean. Write h(t) for the change in time,
affine in center time. With H = b−a, the mean linear term is
(h(b)y(b)−h(a)y(a))/H − h′M. Bound offset and rate coefficients separately.
For each oscillator set V = |F₀| + total variation of F. Applying the
energy inequality to q′ gives |q″| ≤ V and |q′| ≤ V/√k, where k is squared
frequency. For lag τ use min(V, 2V/(τ√k)) for filtered curvature and
2V/τ for the third derivative. Sum bounds with absolute projection weights.
The maximum mean h² follows from the four corners by convexity.

For filtered gates also integrate the quadratic term by parts. It equals
[h²y′] at the boundaries divided by 2H minus h′ times the linear term.
For narrow gates expand the numerator as h(b)² times the velocity
difference plus y′(a)h′H(h(a)+h(b)). This keeps adjacent times useful.
Bound the cubic remainder with max |h| times mean h² times the third
derivative bound divided by six. Take the tighter of both expansions.

In the preceding synthetic example with 0–20 µs offset and ±100 ppm,
the second derivative bound alone left four signs unresolved. The two
expansions give positive intervals for all five gates, rounded outward
in pm to [5.651,5.706], [1.707,1.780], [1.754,1.841], [0.771,1.022],
[0.242,0.323]. This covers the stored omitted modes only. Assembly,
eigenspace, discretization and physical errors remain separate.

用上列命令及已安装的 clock_averages。参数同 averages，另给时偏秒数和
正的无量纲钟率各自上下界。两窗端均按 t ↦ 钟率 × t + 时偏移动，
激励和滞后不动。各窗分别覆盖所有时钟，极值未必同时达到。

中心时钟下窗端为 a,b，宽 H，信号 y，均值 M，时刻变化 h 是中心时间的
仿射函数。均值一阶项为 (h(b)y(b)−h(a)y(a))/H − h′M，分别界定时偏
和钟率系数。对每模态取 V 为载荷初值绝对值加总变差，速度方程能量界
给出加速度不超过 V，速度不超过 V/√k，k 为角频率平方。滤波后曲率界
取 V 与 2V/(τ√k) 的较小者，三阶导数界取 2V/τ。按投影绝对值加权，
由凸性在时钟矩形四角取 h² 的窗均值上界。

有滞后时还对二阶项分部积分，得 h²y′ 的端差除以 2H 再减 h′ 乘一阶项。
窄窗把端差写成 h(b)² 乘速度差再加 y′(a)h′H(h(a)+h(b))，保留相邻
浮点时刻的相消。三阶余项用最大 |h|、h² 均值和三阶导数界之积除以六，
与原展开取紧。上述合成例时偏 0–20 µs、钟率 ±100 ppm，单用二阶导数
界仍有四窗符号未决，合用后五窗均为正，向外舍入的 pm 区间见上。
仅含存储的遗漏模态，装配、特征子空间、离散及物理误差仍须另计。

### Assembly and mode cuts / 装配与模态切分

Run `python -Werror -m benchmarks.base_probe_pencil`. The replay uses
the same 180 candidate columns and cut at 120. Independently integrate
linear tetrahedra on the intended 1/300 m lattice. Each cell has volume
1/90000 m³. With λ = μ = 480000 Pa use integer gradients scaled by six
and multiply the elasticity contraction by 4/27. The consistent mass
pattern has scale 1/1500 kg. Compare the ideal free matrices and the
stored lower triangles reflected as in the symmetric eigenproblem.
On one run max stored antisymmetric differences were 1.46e−11 N/m
and 8.68e−19 kg or less. Max entry differences from ideal were below
1.75e−10 N/m and 2.47e−17 kg. This comparison includes coordinate
rounding. It does not test which mesh describes a real specimen.

Installed `os_physics.modal_pencil.certify(M, K, square, modes, count)`
takes exact rational or stored floating inputs. Use symmetric reference
matrices and a *complete* dense basis V with candidate mass normalization,
ascending squared angular frequencies D in s⁻², and a cut between clusters.
Integer products form G = VᵀMV, H = VᵀKV. Let g,h be maximum absolute
row sums of G−I,H−D. Symmetry makes them spectral norm bounds. For g < 1
the normalized basis is VR with R = G^(−1/2), and
‖R−I‖ ≤ (1−g)^(−1/2)−1 ≤ g/(1−g). Hence ‖RHR−D‖ ≤
ε = (h+g max D)/(1−g). The min-max principle encloses every squared
frequency to ε. An unresolved positive spectrum or cut raises ArithmeticError.

For nominal cut gap δ > 2ε the true gap is at least δ−2ε.
Projectors compare the exact high space in VR coordinates and the high
coordinate axes. For exact high columns U and nominal low axes L,
X = LᵀU solves XΛ − Dlow X = Lᵀ(RHR−D)U. Integrate the right side
between exp(t Dlow) and exp(−t Λ) from zero to infinity to obtain
‖X‖ ≤ ε/(δ−ε). This is the norm of the projector difference by equal
ranks and principal angles. No individual mode matching is needed.
For the ideal grid ε < 1.24e−6 s⁻², the gap exceeds 113312 s⁻² and
the projector bound is below 1.094e−11 on the tested stack. These
bounds still require propagation into the driven readout.

用上列命令复算同一 180 列候选基在 120 阶的切分。目标节点在
1/300 m 格点，每四面体体积 1/90000 m³，λ = μ = 480000 Pa。
梯度乘六用整数计算，弹性收缩再乘 4/27，一致质量模板乘 1/1500 kg。
分别用理想自由矩阵和求解所用的存储下三角镜像。存储反对称差值上限
约 1.46e−11 N/m、8.68e−19 kg，与理想值逐项差含坐标舍入，小于
1.75e−10 N/m、2.47e−17 kg。未判定实际试件的网格误差。

已安装的 certify 接受有理或浮点对称参考矩阵、递增角频率平方、完整
质量归一候选列及保留数。用整数积构造 G,H，以对称差矩阵最大绝对行和
界定谱范数。按上式在 VR 正交归一基下界定算子误差 ε，由极小极大原理
逐阶界定角频率平方。正性或切分间隔未决时报 ArithmeticError。
名义间隔 δ 大于 2ε 时，真实间隔至少 δ−2ε。把真实高阶列投到名义
低阶坐标轴，所得矩阵满足上列方程，两侧指数积分给出 ε/(δ−ε) 界。
由等秩子空间主角关系，这也是投影差的界，无须配对簇内各列。
本机理想格点 ε 小于 1.24e−6 s⁻²，间隔超过 113312 s⁻²，投影差
小于 1.094e−11。仍须传播到受迫响应读数。

### Propagate the cut through a driven observation / 模态切分到受迫观测

Run `python -Werror -m benchmarks.base_probe_modal_box --ideal-grid`.
Use `os_physics.modal_pencil.tail_error` with the same five pencil
arguments as certify, then knot times in seconds, physical forces
(knots × free DOFs, N), dimensionless observation row, and frozen
force, projection and decay arrays for *omitted modes only* as in
averages. Supply nonnegative Rayleigh coefficients `mass_per_s` and
`stiffness_s`. The rational `readout_error_m` bounds the difference
of the two omitted contributions throughout this piecewise linear
drive from rest. A shared passive lag and normalized gate preserve it.

In the preceding normalized coordinates let A = RHR, P its exact high
projector and J the nominal high projector. Let x be the true high motion
and q the frozen high motion padded with zeros. Write a,b for the
Rayleigh coefficients, f for the reference force in normalized coordinates,
f₀ for the padded frozen force and C₀ for the frozen diagonal decay.
The error x−Pq obeys the exact damped high equation with forcing

    P(f−f₀) + P(D−A)(q+b q′) + P(C₀−aI−bD)q′.

For each physical force F use w = VᵀF and f = Rw. Bound the first term
by ‖R−I‖‖w‖ + ‖P−J‖‖(I−J)w‖ + ‖Jw−f₀‖. Maximize at knots by convexity.
For frozen total force variation B including the initial jump and first
omitted squared frequency k, ‖q‖ ≤ 2B/k and ‖q′‖ ≤ B/√k. Indeed each
unit step oscillates around static equilibrium with nonincreasing energy.
Integrate over steps. Multiply the forcing bound by drive duration and
divide by √(k−ε) for a displacement bound by the energy inequality.
Add ‖P−J‖‖q‖ for the component outside P. Multiply by the reference
observation norm and add the observation mismatch acting on q. All
square roots used as bounds round upward.

The replay keeps stored knot times and lag, takes the decimal drive
and Rayleigh coefficients exactly and uses the ideal mass coupling
to *all* nodes including supports. At the target point the exact
weights are 81/100, 7/100 and 12/100 on nodes 41,47,71, with axis
(0,4/5,3/5). The additional bound is below 1.23 fm on this run.
All five clock intervals still exclude zero on the ideal discrete P1
model. This does not bound spatial discretization, true sensor response,
or subtraction roundoff between two independently computed time traces.

上列命令把理想离散网格与冻结遗漏模态对比。tail_error 前五参同 certify，
再给秒数节点、节点数乘自由度数的物理力数组（N）、无量纲观测行、仅含
遗漏模态的冻结力、投影及衰减数组，以及非负瑞利系数。分段线性激励、
初始静止，返回有理数 readout_error_m 界定两种遗漏贡献在整个驱动内的差。
共用被动滞后和归一化曝光不放大该界。

记 A 为归一算子，P 和 J 分别为真实与名义高阶投影，x 为真实高阶响应，
q 为低阶补零的冻结响应。x−Pq 满足真实高阶方程，右端如上式。
第一项由归一变换、名义低阶泄漏和高阶载荷差三项控制，凸性允许只检查
载荷节点。设冻结力总变差含初始跳跃为 B，首个遗漏角频率平方为 k。
阶跃响应绕静平衡的能量不增，叠加得位移范数不超过 2B/k，速度范数
不超过 B/√k。将右端上界乘驱动时长除以 √(k−ε) 得高阶位移误差界，
补上 P 外的分量，乘观测范数再加观测差对 q 的影响。平方根上界向上取整。

复算保留存储时刻及滞后，激励和瑞利系数按十进制精确取值。理想质量
耦合含支承节点，观测权及方向见上。本次附加界小于 1.23 fm，理想离散
P1 下五个时钟区间仍均排除零。未覆盖空间离散、真实传感器响应或两次
独立历程作差时的舍入。

### Shared clock contrasts / 共用时钟的多窗差

Pass `contrasts=[[0,-1,1,0,0]]` to clock_averages for the third mean
minus the second in the five-gate example. Each supplied row returns
one interval. Include identity rows to get each individual gate with
the same refinement. All gates in a row share both clock parameters.
Do not use the contrast refinement for independently timed channels.

For each row, form a signed sum of primitive values at center endpoints,
with weights divided by center durations. Collect equal endpoints and
apply the resulting suffix sums to the individual area errors. A clock
change moves an edge by h and scales all durations by the same 1+ρ.
An edge primitive changes by hy + h²y′/2 with remainder at most |h|³
times the curvature bound divided by six. Combine all linear terms
including subtraction of ρ times the center contrast before taking
absolute values. Divide the resulting error by the minimum duration
ratio. Intersect with the independent intervals, which remain useful
for very short gates.

`python -m benchmarks.base_probe_modal_box --ideal-grid` now also
checks this contrast. Previously direct subtraction of the two ideal
intervals gave roughly [−27,136] fm. Refined individual gates give
[34.87,74.34] fm by subtraction. The shared contrast gives
[43.39,65.81] fm including twice the readout allowance. The quantity
here is the change in truncation contribution, not total probe motion.

上例给 clock_averages 传入上述 contrasts 得第三窗均值减第二窗均值。
每行返回一个区间，可加单位行同时细化单窗界。同一行共用钟率和时偏，
独立时钟不能这样合并。按中心窗宽除各窗权重，合并重复积分端点，
用端点系数后缀和界定各段面积误差。时钟变化使端点移动 h，窗宽都乘
1+ρ。原函数变化为 hy + h²y′/2，余项由 |h|³ 乘曲率界除以六控制。
先合并线性项并减去 ρ 乘中心差值，再取绝对值，以最小窗宽倍率为分母。
和各窗单独的界求交，保留窄窗优势。理想离散模型两窗遗漏贡献之差原先
约 [−27,136] fm，逐窗细化后作差为 [34.87,74.34] fm，共同时钟联合界为
[43.39,65.81] fm，已含两倍读出余量。该量仅为截断贡献之变。

### Sensor area and truncation sign / 测区与截断符号

`averages` and `clock_averages` also take a matrix of projection rows.
The output is then a list of gate or contrast lists in row order. For
`tail_error` supply matching matrices of physical readout and frozen
projection rows to get one report per row. These calls share transitions
or the pencil certificate while applying each signed projection before
taking absolute error bounds.

Run `python -Werror -m benchmarks.base_probe_panel`. In each panel,
`uniform_m` and `arbitrary_m` list the five ideal discrete omitted
contributions followed by third minus second. Coordinates are y,z in mm
around (73,56) on x = 200 mm. Clip the P1 surface triangles to each
rectangle exactly and integrate affine weights at subtriangle centroids.
An arbitrary fixed nonnegative response of unit integral gives a convex
combination of the clipped vertex values at every shared clock. This
envelope allows arbitrarily concentrated response and assumes no density
cap. Uniform means of finite subregions provide additional witnesses.

* On 2 × 0.4 mm within one triangle, uniform response reproduces the
  central point on the ideal grid. For the contrast, uniform response
  on the lower-y half alone gives [−0.300,−0.275] pm, and the upper-y
  half gives [0.386,0.407] pm. Both use the original full clock rectangle.
* On 8 × 4 mm, six clipped vertices are needed. The lowest vertex
  contrast occurs at the diagonal crossing (72,58), missed by the four
  corners. Even the uniform fourth gate changes sign to [−1.338,−1.073]
  pm from [0.770,1.023] pm on the smaller area.

This tests an assumption on spatial response of a synthetic observation.
The signs refer to truncation contributions only. Calibration, mesh error
and the sign of the total physical signal are separate questions.

上列两个积分函数均可给多行投影矩阵，按行返回各窗或多窗差的区间。
tail_error 同时给物理观测与冻结投影矩阵，逐行返回报告。共用时间推进
或矩阵对证明，各带符号投影仍先求和再界定误差。

按上列命令复算，uniform_m 和 arbitrary_m 均依次列出理想离散遗漏项
五窗及第三窗减第二窗。在 x = 200 mm 端面，以 (73,56) mm 为 y,z 中心，
有理裁剪各三角形，按子三角形重心积分仿射权。任意固定非负、积分为一
的响应在每个共同时钟下都给出裁剪顶点值的凸组合，未限制峰值。

2 × 0.4 mm 小区在同一三角形内，均匀响应等于中心点。只在较小 y 半区
均匀响应时，多窗差为 [−0.300,−0.275] pm，较大 y 半区为 [0.386,0.407]
pm，均覆盖整个原时钟矩形。8 × 4 mm 大区有六个裁剪顶点，只用四角会
遗漏最低差值所在的对角交点 (72,58)。第四窗即便均匀响应，也由小区的
[0.770,1.023] pm 变至 [−1.338,−1.073] pm。仅讨论合成观测的截断贡献，
真实标定、网格误差与物理总信号符号仍须另查。

### Peak sensitivity and a feasible reversal / 峰值灵敏度与可行反号

Use `os_physics.modal_aperture.capped_minimum(areas, values, cap, steps=64)`.
Give positive triangle area fractions summing to one and three scalar
values per triangle defining an affine field g. Assume a nonnegative
response density with mean one and peak ≤ C = cap. The minimum interval
encloses the smallest weighted mean of g. Its upper end is attained
by the returned trial. Apply this separately to lower and upper fields
when the vertex data are intervals.

For threshold t compute closed sublevel area F(t) and integrated positive
part H(t) = ∫ max(t−g,0) on unit area. A lower bound is t−C H(t).
The sublevel integral is t F(t)−H(t). Bisect exactly to bracket area
1/C. For returned levels l,h and upper_weight w use density
C[(1−w) 1(g≤l) + w 1(g≤h)]. Choose w to give unit mass, even on flat
triangles. Fewer steps preserve feasibility but may widen the bracket.

The preceding panel replay gives `cap` for the third minus second
omitted contribution. Lower vertex endpoints supply a positive guarantee
for every clock and density under the specified cap. Upper endpoints
supply one density with negative contrast at every clock. Reconstruct it
from `triangles` indexing `contrast_vertices` from zero, upper endpoints
as stored binary64 values, `negative_trial_at`, `levels_m` and
`upper_weight`. The small panel remains positive through 1.0457 and
has a negative trial by 1.0746. The large panel gives 1.3165 and 1.3380.
The gaps are unresolved. These are synthetic bounds, without evidence
of actual sensor peak sensitivity.

上列函数输入总和为一的正面积比例、每三角形三个仿射场值和峰均比上限
C，响应非负且均值为一。minimum 包住最小加权均值，上端有可行响应。
闭下水平集面积为 F，阈值减场值的正部积分为 H，故下界为 t−CH(t)，
集合内场值积分为 tF(t)−H(t)。有理二分夹住目标面积 1/C，按返回的
两个阈值及混合权重用上式重建响应，常值三角形也能精确归一。

测区复算的 cap 针对第三窗减第二窗的遗漏贡献。用顶点下端保证所有
时钟和允许密度下为正，用上端构造全时钟为负的单一密度。triangles
从零编号索引 contrast_vertices，上端按存储双精度值取，结合
negative_trial_at、levels_m 和 upper_weight 可重建。小区峰均比不超过
1.0457 保正，上限 1.0746 已有负例，大区相应为 1.3165 和 1.3380。
中间范围未决，未标定真实探头峰均比。

### Full readout and initial indication / 总读出和示值初态

For a full prediction use `count=0` in certify and tail_error and pass
all columns. Both projectors are the identity so no spectral gap is
required, even with repeated frequencies. The positive spectrum check
still applies. For a first-order lag, averages and clock_averages accept
`initial` in readout units at the first drive time, as a scalar or one
entry per projection. A separate two-state exponential propagates the
decaying indication and its reset local integral divided by τ. Add that
contribution once per row including the first edge and its derivative.
For initial value I add |I|/τ² and |I|/τ³ to the curvature and third
derivative bounds. For a truncation difference with identical initial
state leave initial at zero.

Run `python -Werror -m benchmarks.base_probe_panel --total` to include
all 180 modes and the original −65 nm indication. With both synthetic
areas and arbitrary static nonnegative normalized response, every
gate and the third minus second contrast remain negative across the
clock rectangle. The larger area gives [−3.591,−3.570] µm for this
contrast. The mechanical readout error allowance before clock variation
is at most 10 pm on this run. At nominal clock the center probe returned
approximately −0.243, −1.538, −5.125, −0.812 and −4.936 µm by both the
ordinary solver and independent 60-digit residues. These lie inside
the small uniform panel intervals. The reversals above concern only
the omitted contribution. No continuum or instrument validation follows.

总量用 count=0 和全部模态列，两投影都是单位阵，重频也无需间隔，
仍查正性。一阶滞后可给 initial，单位同读出，在首个驱动节点取值，
可共用标量或逐投影给定。两状态指数推进衰减初值和每段重置的积分
除以 τ，逐行只加一次，含首端点和导数。曲率和三阶导数界分别加
|I|/τ² 和 |I|/τ³。同初值的截断差仍给零。

上列命令含全部 180 模态与原 −65 nm 示值。两合成测区允许任意固定
非负归一响应，整个时钟范围五窗及第三窗减第二窗均负。大区该差为
[−3.591,−3.570] µm，本机不计时钟变化的力学读出误差界不超过 10 pm。
名义时钟中心点原求解和独立 60 位留数均约为 −0.243、−1.538、−5.125、
−0.812、−4.936 µm，落在小区均匀响应区间内。前述反号仅涉及遗漏项，
未验证连续体或真实仪器。

### Direct dynamic residual / 直接动力残差

With count zero tail_error also checks the full displacement Vq in the
reference physical equation. Keep `normalized_error_m` for the preceding
bound and `direct_error_m` for the new one. `readout_error_m` takes the
smaller of the two. For candidate modal force f and diagonal decay C₀,
the residual premultiplied by Vᵀ is

    VᵀF − Gf − (H−GD)q − (αG+βH−GC₀)q′.

Form each difference exactly before taking absolute values. Bound the
first difference by its largest knot norm. For each mode separately use
the displacement and velocity step bounds above. The resulting residual
norm bound times drive duration divided by √(1−g) bounds the error in
energy norm, since G ≥ (1−g)I. Multiply by the observation dual norm,
bounded by ‖(D−hI)^(−1/2)Vᵀr‖ for physical observation r, since H ≥ D−hI.
Add the discrepancy in the actual modal projection times the component
displacement bounds. This does not require a cut projector. In the
`--total` replay the previous maximum mechanical allowance of 9.999 pm
or less falls below 16.77 fm. Timing and aperture uncertainties remain.

count 为零时另将完整位移 Vq 代回物理方程。保留旧归一化界和新直接界，
读出误差取小者。按上式在取绝对值前先精确计算各差项。载荷差取各节点
范数最大值，位移和速度用各模态自己的阶跃界。由 G ≥ (1−g)I，残差界
乘驱动时长再除以 √(1−g) 界定能量范数误差。再由 H ≥ D−hI 以上列对偶
范数界投影到观测，加上模态读出系数差乘各位移界。此处无须截断投影。
上例完整读出的最大力学余量由不超过 9.999 pm 缩至 16.77 fm 以下。
时钟及测区不确定性仍在。

### Compare multiple truncations / 比较多个截断阶数

Use `os_physics.modal_reduction.scan` with the full arrays from
tail_error and a list of distinct retained counts in place of count.
Give windows and optional τ after decay. Other keywords follow tail_error
and clock_averages. All channels share time parameters and the lag.
Common initial indications cancel. The returned dictionary indexes
each count. A cut through an unresolved cluster gets an unresolved
entry. Other cuts use the same exact congruences and dyadic transitions.
For each projected row `intervals_m` bounds the omitted gate means or
contrasts, including the physical allowance times the sum of absolute
contrast coefficients. No mesh convergence is implied.

Run `python -Werror -m benchmarks.base_probe_cut_scan` or pass
`--counts 120 140 150 160`. Compare peak absolute truncation across
the five gates and third minus second. The unrestricted peak takes the
supremum over fixed normalized nonnegative responses on a panel. A
response can concentrate arbitrarily near any clipped vertex, and no
mixture beats the largest absolute vertex value. The uniform peak
uses one integrated projection.

For the small uniform panel and original clock range the 120-mode peak
is [5.671,5.686] pm, rising to [7.715,7.757] at 140 and [75.11,75.49]
at 150. The nominal first gate by independent 60-digit residues is about
−7.752, +75.121, −73.976 pm at 140,150,160 respectively. Adjacent bands
cancel. For the large unrestricted panel, 170 gives [13.97,14.04] pm
versus [16.16,16.40] at 120. Ranking therefore depends on the sensor.
Counts 90,120,140,150,160,170 form a retrospective comparison, without
a claim of global optimality.

scan 的输入同 tail_error 的全模态数组，把 count 换成不同保留数的列表，
在 decay 后给各窗及可选 τ。各行共用时间参数和滞后，初值相消。
按阶数返回字典。切到未决簇内单独报未决，其他切分共用精确合同积和
整数推进。intervals_m 逐观测行给遗漏窗均值或多窗差，已加力学余量乘
差值系数绝对值之和。未涵盖网格收敛。

上列命令比较五窗及第三减第二的截断绝对峰值。无限制时取固定归一非负
响应的上确界，可任意集中于裁剪顶点，混合不能超过最大顶点绝对值。
均匀响应则用积分投影。小区均匀响应 120 阶为 [5.671,5.686] pm，140 阶
增至 [7.715,7.757]，150 阶增至 [75.11,75.49]。独立 60 位留数的名义
首窗在 140、150、160 阶依次约 −7.752、+75.121、−73.976 pm，反映相邻
频带相消。大区无限制时 170 阶为 [13.97,14.04] pm，低于 120 阶的
[16.16,16.40]。回查六个阶数的排序取决于测区，未断言全局最优。

### Select disjoint bands / 选择不连续频带

In scan, replace any count by a tuple of increasing boundaries. Start
retained and toggle at each boundary. For example (2,4,5) keeps modes
1,2,5. A set is unresolved if any boundary splits an unresolved cluster.
Its omitted response is an alternating sum of suffixes. Add physical
allowances at those boundaries but project all omitted frozen modes
together so their signs survive. The reported gap is the smallest
boundary gap.

`modal_reduction.rank_bands(square, force, projection, keep=..., prefix=..., width=...)`
reserves a low prefix and fills the budget by equal bands. Score each
by the largest across readouts of the sum of projected step bounds
2 |p| B / k with per-mode force variation B including the initial step.
This heuristic ignores cancellation. Run
`python -m benchmarks.base_probe_cut_scan --rank`. Keeping 120 with an
80-mode prefix, width one gives a large-panel unrestricted peak above
36.84 pm and width five above 149.8 pm. Widths ten and twenty return
the original prefix through 120, below 16.40 pm.

For signed nominal contributions use
`modal_reduction.signed_bands(terms, keep=..., prefix=..., width=..., quantum=...)`.
Use one objective per row and one mode per column. Sum each band exactly,
then round once to the nearest integer multiple of a positive quantum.
Enumerate omitted combinations in batches. The cost grows as a binomial
coefficient. Check integer overflow by absolute row sums. Keep both
smallest rounded peaks, including ties. The nominal input rounding
allowance is half a quantum per omitted band. These results alone do
not cover uncertainty in the input terms or clock.

`python -Werror -m benchmarks.base_probe_cut_scan --signed` compares all
125970 ways of keeping the first 80 modes and eight of twenty subsequent
five-mode bands. The objective is the worst absolute truncation among
both panels, their uniform and unrestricted responses, five gates and
the contrast, over the previous clock rectangle. Clipped vertices suffice
for the unrestricted supremum. At nominal clock use midpoints of the
128-bit integral boxes with quantum 1e−18 m. The first and second rounded
peaks are 16.365388 and 26.142252 pm. For **every** alternative subtract
6e−6 pm for rounding, less than 1.71e−10 pm for integration (sum of widths
times maximum absolute projection, including two terms in a contrast)
and less than 0.06322 pm for physical errors (twice the sum of maximum
allowances at all possible boundaries). The nominal clock belongs to the
rectangle. Thus every other selection has a worst peak above 26.07 pm,
whereas the first 120 modes have an upper bound below 16.40 pm over the
whole rectangle. This proves optimality only within this discrete family
for these synthetic objectives. It does not imply optimality for other
band widths, physical sensors, meshes or independent drives.

scan 中可用递增边界元组替换保留数，起始保留，每过一个边界切换一次，
如 (2,4,5) 保留第 1、2、5 阶。任一边界未分离则该方案未决。遗漏响应
是各边界后缀响应的交替和，力学余量逐边界相加，冻结遗漏项一起带符号
投影。报告最小边界间隔。

rank_bands 固定低阶前缀后按等宽组打分，逐读出合计各模态投影阶跃界
再取最大者。此法忽略相消。上列 --rank 例固定前 80 阶，共保留 120 阶，
组宽 1 和 5 的大区无限制峰值分别超过 36.84 和 149.8 pm，组宽 10 和
20 则回到前 120 阶，低于 16.40 pm。

signed_bands 的每行是一项名义目标，每列一个模态。各组精确求和后按
正量子就近舍入一次，分批枚举遗漏组合，按绝对行和排除整数溢出，留下
含并列的前两名。计算量随组合数增长。输入量化余量为每遗漏组半个量子，
不自动覆盖输入及时钟误差。

上列 --signed 例固定前 80 阶，再从 20 个五阶组中选 8 组，共 125970 种。
比较两测区、均匀和无限制响应、五窗及第三减第二差在原时钟矩形内的最坏
截断绝对峰值。名义时钟取 128 位积分区间中点，量子 1e−18 m，前两名
舍入峰值为 16.365388 和 26.142252 pm。对所有备选减去量化余量
6e−6 pm、积分余量小于 1.71e−10 pm（宽度乘投影绝对最大值求和，含差值
两项）和力学余量小于 0.06322 pm（所有可能边界的最大余量之和乘二）。
名义时钟在矩形内，故其他方案最坏峰值均超过 26.07 pm，连续前 120 阶
在全矩形低于 16.40 pm。只在该离散族及这些合成目标内证明最优，
未推广至其他组宽、实测、网格或独立激励。

### Exchange individual modes / 单阶替换

Set `exchanges` in signed_bands for an exact number of replacements
relative to retaining the first keep modes. The low prefix is fixed.
For each possible group entering the retained set subtract its terms
from the original omitted sum before adding contributions of the
displaced modes. Every intermediate remains a subset sum. With m
exchanges at most 1+4m boundaries are needed. Thus the sum of that
many largest boundary allowances bounds every candidate in the family.

`python -Werror -m benchmarks.base_probe_cut_scan --exchange` fixes the
first 80 and retains 120 of 180, now with width one. The same two
panels, clock rectangle and objective give the following one-based
mode indices and bounds in pm. Each alternative floor uses its family's
second nominal peak minus the rounding, integration and physical
allowances. The selected bounds include the whole clock rectangle.

| Exchanges / 替换数 | Choices / 组合数 | Remove / 移出 | Add / 加入 | Selected peak / 入选峰值 | Other choices / 其余下界 |
|---|---|---|---|---|---|
| 1 | 2400 | 92 | 169 | [13.083,13.117] | >13.414 |
| 2 | 1380600 | 116,117 | 128,168 | [7.216,7.351] | >7.728 |

For both families the rounding allowance is 0.000030 pm and the integral
allowance below 1.71e−10 pm. Physical allowances are below 0.08706 pm
and 0.12461 pm respectively. Both selections improve on the contiguous
prefix with no exchanges. These results apply only to the stated
replacement counts on this synthetic instrument and drive.

给 signed_bands 的 exchanges 指定相对连续前 keep 阶恰好替换多少组，
低阶前缀固定。先从原遗漏和减去新保留各项，再加被移出项，确保中间
结果仍是子集和。替换 m 组至多有 1+4m 个边界，取这么多个最大边界
余量之和即可覆盖全族。

上列命令固定前 80 阶，在 180 阶中保留 120 阶，每组仅一阶。沿用两测区、
时钟范围及目标。表中从 1 编号，峰值单位 pm。其余方案下界由名义次优
峰值减去量化、积分和力学余量得到，入选方案覆盖时钟全域。量化余量
0.000030 pm，积分余量低于 1.71e−10 pm，力学余量分别低于 0.08706 和
0.12461 pm。两者均优于不替换，但仅限该合成仪器、激励和指定替换数。

### Change the transverse drive independently / 分别改变横向激励

Use `modal_reduction.drive_envelope(intervals, domain="ball")` for
linear superposition of fixed histories. Flatten each scan's
`intervals_m` in the same order and stack to shape (histories,
objectives, 2). Match the sensor, time domain, physical model and
retained subspace across histories. A gain multiplies a whole history.
Use zero initial conditions for the omitted motion. Common initial
sensor indications cancel.

For each scalar objective the maximum absolute response over gains in
the Euclidean unit ball is the Euclidean norm of its coefficient vector.
For independent gains in [−1,1] (`domain="box"`) use its one-norm.
Taking the closest and farthest absolute interval endpoints, with zero
included when spanned, brackets each norm. Return the maximum lower
and upper bounds squared in m². For the reported lower objective use
the ray through the closest point, normalized to unit Euclidean length
for the ball, or the returned signs for the box. This single choice
guarantees the lower bound across the entire clock rectangle. A zero
ray gives only the trivial bound. Upper box endpoints need not occur
at the same clock.

各次 scan 使用相同观测、时钟范围、物理模型与保留子空间。将每次
intervals_m 按相同顺序展平并叠成（激励数，目标数，2）。每个增益
乘整段时程，遗漏模态从静止开始，传感器共同初值相消。单位球内
最大绝对读数等于系数的二范数，各增益独立在 [−1,1] 时等于一范数。
逐分量取区间内最小和最大绝对值，返回峰值平方界，单位 m²。
下界见证在整个时钟矩形有效，球内取最近点方向并归一化，方盒用
返回的符号。全零方向仅给出零下界。上界各分量不一定能同时实现。

Run both synthetic replays with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`.
The two histories are the y and z columns of the mixed P1 drive above.
Keep the five windows, gate 3 minus gate 2, both panels, unrestricted
nonnegative static response, 0–20 µs offset and ±100 ppm rate. Replay
the previous exchanges by index on the original 5×3×2 grid and with
the tetrahedral partition reflected across the z midplane. The latter
changes connectivity, so the same indices can represent different
physical modes. Report the entire peak in pm. Gate indices start at
zero, 5 denotes the contrast. The replay prints approximate rays for
the ball. Use the returned fractions for the exact witness.

```sh
python -Werror -m benchmarks.base_probe_drives
python -Werror -m benchmarks.base_probe_drives --mirror z
```

| Grid / 网格 | Exchanges / 替换数 | Unit ball / 单位球 | Unit box / 单位盒 |
|---|---|---|---|
| Original / 原 | 0 | [24.97,25.58] | [33.32,34.12] |
| Original / 原 | 1 | [23.27,23.86] | [31.88,32.66] |
| Original / 原 | 2 | [7.28,7.34] | [7.36,7.49] |
| Mirror / 镜像 | 0 | [192.12,196.70] | [206.82,211.66] |
| Mirror / 镜像 | 1 | [200.76,205.44] | [250.50,256.05] |
| Mirror / 镜像 | 2 | [141.62,145.05] | [156.66,160.40] |

One exchange improves the original grid but worsens the mirror on both
domains. For the original prefix the fourth gate at (77,54) mm with
gains (+1,−1) alone exceeds 33.32 pm, twice the mixed drive's peak.
Two exchanges help both grids, with very different magnitudes. These
are truncation comparisons on two discrete models, without continuum
or measurement error, and do not establish optimality under new drives.

把原合成混合脉冲按 y、z 两列分开。沿用五窗、第三减第二、两个
测区、任意归一非负静态响应、时偏 0–20 µs 和钟率 ±100 ppm。
在原 5×3×2 网格及 z 中面镜像剖分上按序号套用上节方案，连接关系
改变后相同序号不保证同一物理模态。表为绝对峰值，单位 pm。
窗编号从零起，5 为窗差。球内方向打印近似值，精确方向取函数返回分数。两域下单替换在原网格改善，在镜像网格
反而变差。原网格连续前 120 阶取 (+1,−1)，仅 (77,54) mm 第四窗
已超过 33.32 pm，比原混合峰值的两倍还高。双替换在两个网格都有
改善，量级不同。仅比较离散模型内的截断误差，未涵盖连续体或
测量误差，未证明独立激励下最优。

### Choose common indices under several drives / 多激励共同选阶

Call `modal_reduction.drive_bands(terms, domain="ball", ...)` with
the same budget, prefix, band width, quantum and optional exchange
count as signed_bands. Supply signed contributions indexed by objective,
drive and mode. Stack readouts and mesh variants as objectives when
their mode counts and retention rule agree. At each objective, sum
omitted terms over modes before finding the worst gain direction.
The outer maximum ranges over scalar objectives. The same gain vector
need only realize one such worst objective, so this order is exact
for peak error. It need not be exact for a joint RMS loss.

Each band sum is rounded once per component before enumeration. For
b omitted bands and d drives the vector rounding error in each
component is at most ε = b quantum/2. The error of the peak is at most
√d ε for the ball or d ε for the box by the reverse triangle inequality.
`allowance_squared` is the square of that allowance. Compare square
roots of `rounded_peak_squared` and `second_peak_squared` before applying
it. The integer search rejects possible overflow including the sum
of squared drive components. It cannot detect integration or subspace
error in the input terms.

drive_bands 沿用 signed_bands 的保留数、固定前缀、频带宽度、量化单位
和可选替换数。按目标、激励、模态输入带符号贡献。模态总数与选阶
规则相同的网格可沿目标轴叠加。每项目标先求遗漏模态之和，再取最坏
增益方向。绝对峰值只需有一个目标实现最坏值，多项联合均方根不适用。
逐带逐分量求和后量化。遗漏 b 组、d 项激励时，每分量误差至多
ε = b quantum/2。反三角不等式给出峰值误差上界，球内 √d ε，
方盒 d ε。返回值是量化峰值、量化次优峰值和误差上界各自的平方，
应开方后再加减。检测整数平方和等溢出风险，不含输入项本身的
积分和子空间误差。

Run `python -Werror -m benchmarks.base_probe_drive_design --exchanges 1 2`.
On the two grids above use 60-digit pole residues at the nominal clock
to propose bands. Each modal mean is converted to binary64 and projected
before quantization at 10⁻¹⁷ m. For each gain domain pool both grids and
all objectives above. Use the first 80 fixed, 120 retained and the same
replacement counts as before. Quantized nominal peak and runner-up in pm,
modes numbered from one.

| Gains / 增益 | Remove / 移出 | Add / 加入 | Peak / 峰值 | Next / 次优 |
|---|---|---|---|---|
| Box / 盒 | 95 | 127 | 48.54531 | 53.06141 |
| Ball / 球 | 95 | 127 | 38.54803 | 39.76910 |
| Box / 盒 | 113,114 | 125,144 | 28.46199 | 28.51642 |
| Ball / 球 | 117,119 | 127,130 | 21.80398 | 24.84720 |

The quantization allowance is 0.00060 pm for the box and below
0.00043 pm for the ball. Nominal screening does not prove full-clock
optimality. Verify proposed boundaries with
`benchmarks.base_probe_drives.study(mirror, counts=[...])` on each grid.

以上命令在两网格上联合筛选，保留 120 阶、固定前 80 阶。名义时钟下
以 60 位留数法算各模态响应，转为双精度并投影，以 10⁻¹⁷ m 量化。
上表模态从 1 编号，峰值和次优单位 pm。量化余量方盒 0.00060 pm，
单位球低于 0.00043 pm。两域双替换方案不同。名义筛选不证明全钟域
最优，每个网格仍需以上一节方法验证。

After both full-clock scans, the joint maximum across grids lies in
the following intervals (pm). The double replacements separate on the
ball. Their box intervals overlap, leaving the ranking unresolved.
两网格分别做全钟域复算后，跨网格最大峰值区间如下，单位 pm。
两种双替换在球内可排序，在方盒内区间交叠，优劣未决。

| Remove / 移出 | Ball / 球 | Box / 盒 |
|---|---|---|
| 95 | [38.47,39.47] | [48.04,48.98] |
| 113,114 | [26.61,27.50] | [28.39,29.33] |
| 117,119 | [21.66,21.92] | [28.16,28.76] |

```python
from benchmarks.base_probe_drives import study
cuts = [(94,95,120,126,127), (112,114,120,124,125,143,144),
        (116,117,118,119,120,126,127,129,130)]
for mirror in ("", "z"):
    for row in study(mirror, counts=cuts):
        print(row)
```

### Preserve one clock across drives / 让多路激励共用一个时钟

Use `affine=True` in clock_averages or scan. Each result row now gives
(C,U,R,E) with response C + Uu + Rr up to absolute error E. For scan
read `affine_m` in place of `intervals_m`. Write offset and rate as
their midpoints plus half-ranges times u and r in [−1,1]. Derivatives
of the normalized gate supply the two signed terms. Keep all integration,
Taylor and mechanical allowances. For signed contrasts the common
primitive numerator divided by 1 + γr, where γ is the relative rate
half-range, supplies an alternative remainder. After removing the
affine response the numerator error grows by at most γ(|U|+|R|).
Divide by 1−γ and take the tighter of this bound and the weighted
sum of individual remainders.

Pass (drive, objective, 4) to
`modal_reduction.clock_drive_envelope(rows, domain="box")` or use
the default ball. Use identical clock ranges across all histories.
An interior vector is a convex combination of the four affine corner
vectors plus a common remainder box. Convexity of each norm therefore
bounds the peak by the largest corner upper bound. The lower gain
witness applies at the specified corner only. The actual maximum may
be interior. Compare `python -m benchmarks.base_probe_drives --affine`
against the preceding interval replay, optionally with `--mirror z`.

clock_averages 或 scan 指定 affine=True 后，各读数返回 (C,U,R,E)，
scan 的字段为 affine_m。时偏和钟率分别为中点加半宽乘 u、r，
两个归一坐标各在 [−1,1]。读数为 C + Uu + Rr，绝对误差至多 E。
对归一曝光积分求导并保留两项符号。窗差共用原函数时，持续时间
公因子为 1 + γr，γ 为钟率半宽除以钟率中点。扣除一次项后分子
余量至多再增 γ(|U|+|R|)。除以 1−γ 后与逐窗余量加权和取小值。
积分、泰勒和力学余量均保留。

clock_drive_envelope 输入形状（激励数，目标数，4）。各路使用同一
钟域。内点一次近似向量为四角的凸组合，再统一加余量盒，由范数凸性
可用四角上界的最大值覆盖全域。下界增益见证只在返回的角点成立，
真实最大值可能在内部。上列命令也可加 --mirror z。

In `test_modal_shared_clock.CommonClock.test_opposing_step_and_triangle`
an omitted undamped 1 rad/s oscillator from rest receives a 1 m/s²
step and a triangular drive starting at 1.5 m/s² and falling to zero
at 1 s. For t > 1 s the unit-gain displacement primitives in SI units
are t−sin t and 1.5(−sin t−cos t+cos(t−1)). For the 2.3–2.5 s gate,
±0.1 s offset and ±1% rate, the independent box-gain peak enclosure
changes from [2.218,2.534] m to [2.385,2.448] m. A 101×101 clock grid
using both exact primitives gives 2.40605 m, a sampled comparison.

上列测试中，从静止开始的无阻尼 1 rad/s 振子承受 1 m/s² 阶跃和
从 1.5 m/s² 线性降至 1 s 时为零的激励。1 s 以后两路位移原函数
如上。2.3–2.5 s 窗、时偏 ±0.1 s 和钟率 ±1% 下，独立方盒增益
峰值界由 [2.218,2.534] m 缩至 [2.385,2.448] m。用解析原函数在
101×101 时钟网格上采样得 2.40605 m。

### Scan a set of drive histories / 批量核对激励时程

Use `modal_reduction.scan_histories` like scan with loads and force
stacked along a new leading history axis. For example, for two histories
and one contrast use the following after supplying the same model,
times, readout and clock options as in scan.

```python
from os_physics.modal_reduction import scan_histories, clock_drive_envelope
reports = scan_histories(m, k, square, modes, cuts, times, loads, read,
                         force, projection, decay, windows, tau,
                         affine=True, **options)
for cut in cuts:
    if not any("unresolved" in report[cut] for report in reports):
        rows = [report[cut]["affine_m"][0] for report in reports]
        print(cut, clock_drive_envelope(rows))
```

This computes the full pencil certificate once. It does not share a
load-error allowance between drives. To project any exact row onto
the candidate basis, clear row denominators, multiply integers and
divide by the product of the two scales. This avoids reducing a
fraction at every summand. The original grid's six load rows and
twelve readout rows give the same 3240 rational entries as direct
fraction products.

scan_histories 的 loads 与 force 各增加一个最前面的时程轴，其他
参数同 scan。上例取每路第一个读出，使用同一模型、时间、传感器和
钟域。完整矩阵束只核对一次，逐激励保留各自载荷误差。向候选基投影
时先逐行通分，整数相乘后除以行分母和基分母的乘积，避免每个求和项
单独约分。原网格 6 行载荷和 12 行读出共 3240 个有理数，与逐项
分数乘积相同。

Repeat the two double replacements above with
`study(mirror, counts=cuts[1:], affine=True)` on each grid. For removing
113,114, the maximum across grids is [27.457,27.498] pm on the ball and
[29.243,29.317] pm on the box. Removing 117,119 gives [21.780,21.896]
and [28.478,28.561] pm respectively. The nominal box winner therefore
loses to the ball winner by at least 0.682 pm on the full clock box.
The first box witness occurs on the reflected grid at (77,54) mm, gate
four, gains (−1,+1), offset 20 µs and +100 ppm. The second occurs
on the original at (77,58) mm, gate four, gains (+1,−1), offset 0
and −100 ppm. Other choices remain unranked on the full clock domain.

两网格各按上面命令复算双替换。去 113,114 时跨网格最大峰值球内
[27.457,27.498] pm，方盒 [29.243,29.317] pm。去 117,119 时分别为
[21.780,21.896] 和 [28.478,28.561] pm。名义方盒首选在全钟域方盒中
反而比名义球首选高至少 0.682 pm。两个方盒见证都在第四窗，前者为
镜像网格 (77,54) mm、增益 (−1,+1)、时偏 20 µs 且 +100 ppm，后者为
原网格 (77,58) mm、增益 (+1,−1)、时偏 0 且 −100 ppm。未在全钟域
排除其他方案。

### Bound coupling at a modal cut / 用跨界耦合估计子空间误差

The same `modal_pencil.certify`, `tail_error` and reduction scans
now also use a block residual. In the notation above let G = VᵀMV,
H = VᵀKV, D be the candidate diagonal, g and h the defects from I and
D, and L = 1−g. Let Q select the first c coordinate columns and use
subscripts 1,2 for the low and high blocks. Use the previous full
spectrum error ε. The original test required δ = D[c+1]−D[c]−2ε > 0
(one-based). See the stronger test below.
Set B = G₁₁⁻¹ᐟ² H₁₁ G₁₁⁻¹ᐟ² and W = G¹ᐟ² Q G₁₁⁻¹ᐟ².

For A = G⁻¹ᐟ² H G⁻¹ᐟ², the residual AW−WB is the product of G⁻¹ᐟ²,
the stacked blocks 0 and H₂₁−G₂₁ G₁₁⁻¹ H₁₁, and G₁₁⁻¹ᐟ². Hence
its norm is at most (‖H₂₁‖ + ‖G₂₁‖ (D[c]+h)/L)/L. Bound block norms
by the square root of the product of maximum absolute row and column
sums. The top eigenvalue of B is at most D[c]+ε. The high spectrum
of A lies at least δ above it. Project the residual onto those high
eigenvectors and divide the bound by δ using the separated Sylvester
equation. This controls the sine of the angle to W.

To compare W to Q, write C = G¹ᐟ². The equation
C₂₂ C₂₁ + C₂₁ C₁₁ = G₂₁ gives ‖C₂₁‖ ≤ ‖G₂₁‖/(2√L) since both
diagonal blocks are at least √L I. Thus the high coordinate block
of W has norm at most ‖G₂₁‖/(2L). Add this to the previous angle
bound by the projector triangle inequality. Use the smaller result
between this and the earlier global estimate. In particular a block
diagonal defect contributes zero angle even when it changes frequencies.

沿用原接口。G、H 是候选基中的质量和刚度矩阵，D 为候选频率平方
对角阵。g、h 是 G 对单位阵、H 对 D 的误差界，L = 1−g。Q 取前
c 个坐标，低高块下标为 1 和 2。原检查要求扣两倍全谱误差 ε 后间隔
δ 为正。归一化后低阶 Ritz 基 W 和小矩阵 B 如上。残差 AW−WB
的中间因子低块为零，高块为 H₂₁−G₂₁ G₁₁⁻¹ H₁₁。用绝对行和、
列和最大值乘积的平方根界定块范数。B 的最大特征值不超过
D[c]+ε，距真实高谱至少 δ。投影到高谱并用分离谱 Sylvester
方程，得到残差界除以 δ 的夹角正弦界。

还需从 W 回到坐标基 Q。质量矩阵平方根两个对角块的最小特征值
均不小于 √L，由上述平方关系可得 W 的高坐标块范数至多
‖G₂₁‖/(2L)。用投影三角不等式加上此项，再与原全局界取小值。
块内误差仍影响频率，质量与刚度均无跨界耦合时不会引入子空间转角。

### Separate a cut with block quotients / 逐块检验切分间隔

For each principal block define rᵢ(X) as the sum of absolute off-diagonal
entries in row i **within that block**. Use

* U = maxᵢ (Hᵢᵢ+rᵢ(H))/(Gᵢᵢ−rᵢ(G)) on the low block,
* T = minᵢ (Hᵢᵢ−rᵢ(H))/(Gᵢᵢ+rᵢ(G)) on the high block.

The global positivity checks imply positive numerators and denominators.
Bounding 2|xᵢxⱼ| by xᵢ²+xⱼ² gives upper and lower bounds on the two
Rayleigh quotients. By min-max, λ[c] ≤ max eig(B) ≤ U and λ[c+1] ≥ T.
The trial spaces need only have complementary dimensions. Intersect
these bounds with D[c]+ε and D[c+1]−ε respectively. Use the resulting
positive difference for the Ritz residual above. The global projector
estimate may also use the improved high edge minus D[c] if positive.
A nominal tie or nonpositive certified gap remains unresolved. The
forced-response operator defect still uses the whole spectrum. Multiple
histories and bands share the same calculation per boundary.

对每个主块，rᵢ 只计块内第 i 行非对角元绝对值之和。全谱正性检查
保证上式分子、分母为正。交叉项用两平方和控制，得到低块 Rayleigh
商上界 U 和高块下界 T。极小极大原理只需两个试探空间维数互补，
无需在质量内积下互相正交。将 U 与 D[c]+ε 取小，T 与 D[c+1]−ε
取大，所得间隔用于上节 Ritz 残差。改进的高端下界减 D[c] 若为正，
还可用作全局转角界分母。名义重根或间隔下界非正仍未决。受迫响应
仍使用全谱算子误差，多个时程与频带复用同一边界计算。

With synthetic D=(2,3,4) s⁻², the first entry shifts by +0.75 and the
last pair rotates through sine s=100/2501. At c=2 the global gap bound
is −0.5 s⁻². The block bound is 1−2s² s⁻² and the projector bound
s√(1−s²)/(1−2s²) is below 0.05. The test also checks a 1 N step and
unit-duration exposures at eleven start times. No continuum or measured
validation follows. 合成三阶例首阶偏差使原全谱间隔下界为负，末两阶
旋转后，块间隔下界约 0.9968 s⁻²，转角正弦上界小于 0.05。另核对
1 N 阶跃与 11 个起始时刻的一秒曝光。未验证连续体或实测精度。

```sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=.:tests python -Werror -m unittest test_modal_coupling test_modal_pencil test_modal_histories test_modal_reduction test_modal_shared_clock test_modal_drives
```

### Recheck fixed common-clock witnesses / 复算两个共钟见证

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_witness A
python -Werror -m benchmarks.base_probe_witness B
```

These synthetic checks freeze the gain signs, vertex, mesh and retained
bands from the earlier two-exchange search. Use the fourth shutter
[0.004, nextafter(0.004,+∞)] s, shifted by 0–20 µs with a rate error
within ±100 ppm. Combine the two drive coefficients before maximizing
the affine response magnitude. The absolute affine maximum over the
rectangle is |a|+|b|+|c|. Subtract and add the sum of both remainder
radii to bound the peak, clipping the lower bound at zero. The signed
witness uses one fixed corner. The script independently checks each
frozen drive against 60-digit pole residues at all corners and the
center without including mechanical error in that check.

| Case / 方案 | Mesh, vertex (y,z) mm / 网格和顶点 | Gains (y,z) / 增益 | Corner offset, rate error / 时偏、钟率误差 | Frozen corner pm / 冻结角点 | Peak interval pm / 峰值区间 |
|---|---|---|---|---|---|
| A | z mirror (77,54) | −1,+1 | 20 µs, +100 ppm | 29.280604 | [29.2538,29.3061] |
| B | original (77,58) | +1,−1 | 0 µs, −100 ppm | 28.518495 | [28.4920,28.5476] |

Against 28318e2 the new gap lower bounds increase by about
1.98–2.24 × 10⁻⁶ s⁻² over the sixteen cuts. The mechanical allowances
decrease by less than 10⁻¹³ pm each, negligible next to the frozen
clock radii of 0.02334 and 0.02438 pm (rounded up). These two fixed
objectives do not bound other vertices or establish an optimal design.

合成复核固定两次替换搜索中的增益、顶点、网格和保留频带。第四窗
取 0.004 s 和下一浮点数，共同时偏 0–20 µs，钟率误差 ±100 ppm。
先合并两路的仿射系数，矩形上绝对峰值即三个系数绝对值之和。用
两路余量之和向两侧扩展，下界截到零。另取表中角点算有符号读数。
四角和中心各以 60 位极点留数独立复算两路冻结响应，比较时未计入
机械误差。相对 28318e2，16 处分界的间隔下界增加约
1.98–2.24 × 10⁻⁶ s⁻²，累计机械误差界各缩小不到 10⁻¹³ pm，
远小于冻结时钟余量 0.02334、0.02438 pm。固定目标不覆盖其他顶点，
不能据此宣称最优。原有留出失败和 p=4 记录保留。

### Subdivide one common clock / 细分共同钟域

Call `modal_reduction.scan_clock_cells` with the inputs to
`scan_histories`, explicit offset and rate ranges, and
`divisions=(offset_count, rate_count)`. The iterator yields exact
`offset_s`, `rate` pairs and `reports` for each closed rectangle.
Affine output is on by default here. The mechanical estimates apply
over the whole drive and are reused. Each cell gets a fresh expansion
at its center. Combine histories on the **same cell** using the local
normalized coordinates. For a fixed gain vector, sum signed affine
coefficients and weight the radii by absolute gains. For variable
gains use `clock_drive_envelope` within each cell. Take the maximum
of the lower bounds and the maximum of the upper bounds separately
over all cells. Never omit an unresolved choice from a claimed bound.

使用 `scan_histories` 的输入，指定时偏、钟率范围和两个方向的等分数
`divisions`，调用 `modal_reduction.scan_clock_cells`。每次返回精确端点
`offset_s`、`rate` 和本格 `reports`。这里默认输出仿射形式。全时段
机械误差可复用，时钟项在各格中心重新展开。同格各路共用局部归一化
坐标。固定增益时有符号合并系数，余量按增益绝对值相加。可变增益时
逐格用 `clock_drive_envelope`。峰值下界、上界分别在所有格上取最大。
未决选阶不能丢弃后再声称覆盖。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for c in A B; do
  for n in 1 2; do
    python -Werror -m benchmarks.base_probe_cells "$c" --divisions "$n"
  done
done
```

For the fixed A witness, splitting both axes in two reduces the peak
interval to [29.2746, 29.2863] pm. The largest frozen radius falls
from 0.02334 to 0.00303 pm (rounded up). The mechanical allowance
remains below 0.00277 pm. The independent 60-digit residue checks
cover five clocks per cell per drive, counting shared corners again.
Only the fourth gate is bounded here. In a separate unit-step test,
the one-second gate centered at 2+offset s peaks **inside** [0,2] s
at offset π−2 s with mean 1+2 sin(0.5) for response 1−cos(t).

固定 A 见证的两轴各二等分后，峰值在 [29.2746, 29.2863] pm 内，
最大冻结余量从 0.02334 降到 0.00303 pm（向上取整），机械项仍低于
0.00277 pm。每格每路取五个钟设置独立复算 60 位极点留数，共享角点
重复计数。这里只约束第四窗。另以单位阶跃响应 1−cos(t) 检验，窗长
一秒，中心在 2 秒加时偏，最大均值 1+2 sin(0.5) 出现在 [0,2] 秒内部
的 π−2 秒时偏处。

### Bound the whole omitted waveform / 选阶后的整段波形误差

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_modal_wave
```

Use `modal_reduction.scan_waveforms` with the stacked drive data of
`scan_histories`, without windows or clock inputs. Pass an optional
first-order lag `tau` in seconds and positive integer `subdivisions` per
linear drive piece. For a resolved cut, take
`reports[history][cut]["waveforms"][readout]`. Each `samples_m` pair
encloses the signed full minus retained reading at its `times_s` knot.
Interpolate both limits linearly and expand both sides by that piece's
`interpolation_m` at interior times. `peak_abs_m` bounds the continuous
absolute peak. `witness_s` gives the knot for its lower bound. Keep
unresolved cuts separate.

For a frozen mode from rest let V be the initial absolute forcing plus
the total variation of the piecewise linear force. Superpose unit steps.
The velocity of the step response solves the free oscillator with unit
initial velocity, so energy bounds acceleration by V and velocity by
V/ω. A first-order filter with cancelling initial memory preserves the
acceleration bound. Its output acceleration is also the difference of
raw and filtered velocities divided by τ, bounded by 2V/(ωτ).
Sum the smaller bounds times absolute projection weights to obtain C.
For spacing h the chord error is at most Ch²/8. Add the uniform mechanical
allowance once via the knot intervals. This argument needs no bound on
the curvature of the mechanical discrepancy. A knot's distance from
zero provides a lower witness. The largest endpoint magnitude plus
the chord allowance bounds the entire piece.

For the synthetic diagonal unit-mass system with squared frequencies
(¼,1,4) s⁻² and unit steps and readout weights on modes 2 and 3,
keep the first two modes. From 0 to 6 s, the omitted response
(1−cos(2t))/4 peaks at 0.5 m. Six equal pieces give
[0.45976,0.58477] m and 48 give [0.49929,0.50125] m. With τ=0.5 s the
48-piece interval is [0.42663,0.42859] m. A separate root solve on the
closed-form filtered step gives about 0.426772 m. The script also checks
the low prefix alone and the lowest plus highest modes. Numerical
reference values and dense sampling are checks. The bounds are for
the supplied discrete mechanical system during its drive only.

使用 `scan_histories` 的多路载荷输入调用 `modal_reduction.scan_waveforms`，
去掉窗口和时钟参数，按需指定一阶滞后 `tau`（秒），每个线性载荷段等分
`subdivisions` 份。对可解析的切分，按历程、切分、`waveforms`、读出
索引取结果。`samples_m` 给出各 `times_s` 时刻全阶减保留项的有符号
区间。段内线性插值上下端点，再各向外扩展对应的 `interpolation_m`。
`peak_abs_m` 包围整段绝对峰值，`witness_s` 给出下界对应时刻。保留
未决切分。

从静止开始，冻结模态的初始力绝对值加总变差记作 V。单位阶跃响应的
速度满足初速度为一的自由振子方程。由能量和阶跃叠加，加速度和速度
绝对值分别不超过 V 和 V/ω。初始示值抵消时，一阶滤波保留加速度界，
且由滤波前后速度之差另得 2V/(ωτ)。取较小值乘各模态投影权重绝对值
再求和得 C。间距 h 内弦线误差至多 Ch²/8。全时段机械余量在节点区间
内计一次，无需假定机械误差本身的曲率。区间到零的距离给出下界，
两端最大绝对值加弦线余量覆盖整段。

合成对角单位质量系统平方角频率为 (¼,1,4) s⁻²，后两阶施单位阶跃，
读出权重均为一。保留前两阶，0–6 秒遗漏响应 (1−cos(2t))/4 的峰值
为 0.5 m。六段得 [0.45976,0.58477] m，48 段得 [0.49929,0.50125] m。
加 0.5 秒滞后后，48 段得 [0.42663,0.42859] m。由滤波闭式解独立求根
约为 0.426772 m。另核对仅保留最低阶和保留首末阶两例。密采样和数值
求根仅作检查，范围限给定离散机械系统及驱动时段。

### Signed omissions on one clock / 共钟有符号截断差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_signed_wave --subdivisions 8
python -Werror -m benchmarks.base_probe_signed_wave --subdivisions 32
python -Werror -m benchmarks.base_probe_signed_wave --subdivisions 32 --local
```

Use `modal_reduction.waveform_range(waves, weights, interval_s)` with
resolved `scan_waveforms` outputs to bound a signed sum at the same
unknown physical instant. Its closed interval may be a single point.
All traces must cover that interval. For fractional position u in one
piece, the chord remainder is at most 4u(1−u) times `interpolation_m`.
Use the original scan output since a generic uniform error budget need
not have this shape. On the union grid the upper envelope for each sign
is a sum of concave quadratics. Maximize each over each clipped piece,
including an interior vertex when present. `range_m` encloses the signed
sum. `peak_abs_m` encloses its absolute peak, witnessed from below at
`witness_s`. A shared time preserves cancellation even across different
grids. Mechanical and interpolation uncertainties are added absolutely.

For lagged scans, `local=True` also uses the left state of each piece.
For modal velocity v, forcing slope s, squared frequency k and damping d,
v−s/k solves the free oscillator. Energy bounds the unit-displacement
response by one and the unit-velocity response by 1/√k. For d² ≥ 4k the
latter is also bounded by 2/d by convolving the two decaying exponentials,
including repeated roots. Thus |v−s/k| ≤ R from the starting velocity
and acceleration bounds. With indication y and lag τ, y′ is a convex
average of the starting y′ and intervening v. This gives
|y″| ≤ (R+max(R,|y′(start)−s/k|))/τ. Use the smaller of this and the
original global bound per mode and piece. No derivative of the mechanical
error is required.

The synthetic A and B cases retain the two vertices, signed drive gains,
modal bands and 3.5 ms lag in `base_probe_witness.CASES` and its panel
problem. The two base components are combined exactly before propagation.
A−B compares two different omissions. It is not the response difference
of two mounts under identical loading. The first interval spans the full
0–40 ms drive. The other two map the **start** of gate 4 or 5 separately
through rates [0.9999,1.0001] and offsets [0,20] µs. These are instant
readings. Different starts need not attain their bounds under one clock.
The 60-digit pole check sums the two drive responses separately and
compares against the frozen envelopes without the mechanical allowance.

用 `modal_reduction.waveform_range(waves, weights, interval_s)` 对
`scan_waveforms` 已解析的波形在同一未知物理时刻做带符号求和。
闭区间可以是单点，各波形都须覆盖。各段内相对位置 u 处，弦线余量
至多为 `interpolation_m` 的 4u(1−u) 倍。须用扫描原始输出，普通
一致误差界未必满足该形状。合并时间节点后，两种符号的上界均为
凹二次式之和，逐段截取并计入内部顶点。`range_m` 包围有符号值，
`peak_abs_m` 包围绝对峰值，`witness_s` 是下界见证时刻。共用时刻
保留不同网格间的相消，机械及插值余量仍按绝对值相加。

滞后读数可选 `local=True`，用各段起始状态收紧。给定模态速度 v、
力斜率 s、平方角频率 k、阻尼 d，v−s/k 满足自由振子方程。由能量
得单位初位移及单位初速度的位移界分别为 1 与 1/√k。若 d² ≥ 4k，
两个衰减指数的卷积另给出后者上界 2/d，重根也适用。由起点速度及
加速度可得 |v−s/k| ≤ R。示值导数 y′ 为段初值与随后 v 的凸平均，
故 |y″| ≤ (R+max(R,|y′(段初)−s/k|))/τ。逐模态逐段取它与全程界
的较小值，无需控制机械偏差导数。

合成 A、B 沿用 `base_probe_witness.CASES` 与面板例的顶点、带符号
增益、模态切分及 3.5 毫秒滞后，两路基座驱动先精确合成。A−B 比较
两种截断误差，不能解释为相同载荷下的支架响应差。首行覆盖 0–40
毫秒驱动，后两行分别对第四、五窗起点施加速率 [0.9999,1.0001]
与偏移 [0,20] 微秒，计算瞬时值，两个起点的极值未必能在同一钟下
同时达到。独立 60 位留数计算先分别求两路响应再相加，扣除机械余量
后核对冻结波形。

| P1 peak magnitude, pm / 截断绝对峰值（皮米） | A | B | shared A−B / 共钟差 |
|---|---|---|---|
| 8 | [46.84,61322.00] | [32.80,47953.79] | [35.82,109256.93] |
| 32 | [47.23,3863.33] | [33.29,3008.23] | [37.19,6848.15] |
| 32 local / 局部 | [47.23,112.97] | [33.29,55.48] | [37.19,144.93] |

With local curvature and 32 pieces per load interval the signed A−B
range at the fourth start is [−1.222,3.010] pm. At the fifth it is
[−1.621,−0.371] pm, also negative with separate clocks. The full peak
bounds remain wide. No mesh or held-out prediction is certified here.

每段 32 等分并用局部曲率，第四窗起点的 A−B 有符号范围为
[−1.222,3.010] 皮米，符号未决。第五窗起点为 [−1.621,−0.371]
皮米，独立钟下也为负。全程峰值仍宽，未验证网格或留出预测。

### Adapt the omission grid / 自适应细分截断差波形

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_signed_wave --subdivisions 8 --local --target-pm 1
python -Werror -m benchmarks.base_probe_signed_wave --subdivisions 8 --local --target-pm 1 --tail
```

In `scan_waveforms`, add the physical times `knots_s` to the initial
grid. Here these are both extremes of each gate start under the clock
uncertainty above. With `interpolation_target_m` set to ε, take the
largest curvature bound C across resolved readouts and cuts on each
piece of duration h within a drive history. Choose the least positive
integer n satisfying Ch²/(8n²) ≤ ε, capped by `max_split` (default 64).
Propagate again on the resulting grid, retaining the smaller of parent
and child curvature bounds for each trace. Both cover the same frozen
waveform on that child. Inspect `interpolation_m` even after refinement.
The benchmark counts remaining excesses in `over_target`. Mechanical
and endpoint arithmetic allowances are separate. The second run omits
only the suffix above mode 144 for A and 130 for B. Subtracting two
absolute peaks cannot isolate an interior band's signed contribution.

在 `scan_waveforms` 初始网格插入 `knots_s` 指定的物理时刻，此处为上述
时钟下各窗起点的最早和最晚时刻。以 `interpolation_target_m` 为 ε，
每路驱动历程每片取已解析读数及切分中的最大曲率界 C。片长 h，取满足
Ch²/(8n²) ≤ ε 的最小正整数 n，再用 `max_split` 限制（默认 64）。
新网格重新推进，每条波形取原片及子片曲率界中较小者，两界均适用于
子片上的同一冻结波形。仍应检查 `interpolation_m`，脚本的
`over_target` 报告超标片数。机械和端点算术余量另计。第二次仅遗漏
A 第 144 阶及 B 第 130 阶之后的尾部。绝对峰值相减不能分离中间频带
的有符号贡献。

### One clock for both starts / 两起点共用一只钟

Both commands above also report `clock`. For each start, subtract the
B omission from A at one physical instant. Then subtract the fourth
result from the fifth. The four corners and center are possible clock
settings. To cover the entire offset and rate rectangle, split each
axis into eight equal parts. In each cell, map each start to its time
interval and bound its signed contrast there. Subtract the intervals
and take the hull over cells for `change_pm`. The starts may vary
independently inside each cell, so the enclosure may still be loose.
`independent_pm` lets them use different clocks across the full box.
Point checks locate the original bracketing piece by binary search.
No extra interpolation or sample thinning is used.

上述两命令另报 `clock`。每个窗起点在同一物理时刻算 A−B 截断差，
再算第五窗减第四窗。四角和中心为可行时钟。为覆盖全部时钟，把
偏移、速率各八等分。每格内分别映射两个起点的时间区间，计算各自
有符号差的范围，再做区间减法。取所有格的包络得 `change_pm`。
每小格内仍允许两起点独立变化，界可能偏宽。`independent_pm`
允许两个起点各用全域内不同的钟。点查用二分定位原片，无额外插值
或采样删减。

### Exact clock domain for the chord envelopes / 弦线包络的精确时钟域

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_signed_wave --subdivisions 8 --local --target-pm 1
```

Read `clock.polygon` beside the original 8×8 cover. A common rate r
and offset d map the two distinct labels x < y to (rx+d, ry+d), a
parallelogram over the clock rectangle. Split it at all knots of either
trace along each axis. On each resulting polygon the upper envelope
for each sign of the fifth minus fourth contrast is a sum of two
concave quadratics, one per physical time. Three exact point bounds
per axis recover each quadratic. Test vertices, stationary points on
edges and the interior stationary point. A flat direction permits a
boundary maximum. The rational `rate_ppm` and `offset_us` strings in
`lower_clock` and `upper_clock` invert the map at the two envelope
extrema. Their `change_pm` intervals replay both signs there. The
clocks are feasible. The error allowances need not attain their bounds
simultaneously. These are instantaneous contrasts of two omission
errors, not integrated gate readings.

将 `clock.polygon` 和原 8×8 覆盖对读。速率 r、偏移 d 对两个不同
标签 x < y 给出 (rx+d, ry+d)，整个钟域映为平行四边形。沿两轴
按两条波形的全部节点切分。每个子多边形内，第五减第四起点截断差
的正负两种上包络各为两个凹二次式之和，每个时间轴上用三个精确点界
恢复二次式。逐一检查顶点、边内驻点与内部驻点，有平坦方向时边界
也能取到最大值。对包络极值反解时钟，`lower_clock` 和 `upper_clock`
以有理数字符串给出速率偏差 ppm 与偏移微秒，并在该钟下回算两侧界。
时钟可行，误差余量未必同时取到。这里只比较两种截断误差的瞬时差，
不对应窗积分。

### Integrating overlapping gates / 重叠窗积分

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_signed_gates
python -Werror -m benchmarks.base_probe_signed_gates --target-pm 1/4
PYTHONPATH=.:tests python -Werror -m unittest test_modal_wave_gates
```

Use `os_physics.modal_wave_gates.waveform_gates(waves, weights, windows_s,
contrasts, rate=(r,s), offset_s=(d,e))` on the preceding traces. Each row
of `contrasts` weights **means** of one common weighted sum of waveforms.
Return one rational interval in metres per row. Keep the original binary
gate ends distinct, even when separated by one floating-point step.

Split overlapping labels at their endpoints and add the weights divided
by label duration on each piece. At the box center, integrate both chord
envelopes exactly, including the parabolic allowance. Moving a cut
transfers the same waveform integral between neighbors. Multiply the
weight jump by the cut displacement and the range over its swept strip.
The resulting upper numerator for either sign is a maximum of affine
functions. After division by positive clock rate, each linear fraction
is bounded at clock corners. This applies to the bound, not necessarily
the waveform. When the endpoint strips overlap, use the instantaneous
range over the swept piece times its label length instead. This can lose
correlation but avoids dividing independent strip errors by tiny widths.

输入沿用前节两条波形；每行对同一个加权波形的各窗**均值**加权，
输出每行一个有理区间（米）。保留原相邻二进制窗端。按标签端点
分段，将重叠各窗的权重除以各自标签时长后相加。钟域中心处积分
弦线及抛物余量。移动分界时，两边共用同一波形，按权重跳变、
移动距离和扫过区间的值域估计转移量。两个符号的上界分子均为
若干仿射函数的最大值，除以正钟速率后各线性分式可在四角取界。
此性质不保证真实读数极值出现在四角。两端扫过区域交叠时，改用
整片扫过值域乘以标签片长，避免超窄窗端误差相减再除小量。

At 1 pm target, `divisions=8` covers the common clock rectangle by
64 cells. For the signed A−B omissions the five mean intervals in pm
are [−19.24754, −17.27431], [−6.36744, −4.43784], [−6.93815, −5.75837],
[−0.07585, 0.88462], [−1.00731, −0.99972]. Gate 5 minus 4 stays
negative [−1.89165, −0.92436]. Gate 3 minus 2 spans zero
[−2.46979, +0.57887] even though the four corners and center all give
negative frozen contrasts by independent 60-digit residue integration.

1 pm 目标下两轴各八等分覆盖共钟域，上列依次为 A−B 截断差五窗均值
范围，单位 pm。第五减第四仍为负，第三减第二仍含零，即便 60 位独立
留数积分给出的四角与中心冻结读数差均为负。

At 0.25 pm target, **9 of 376** pieces for A exceed it under the
64-child cap (maximum 0.314880 pm rounded up), against 0 of 311 for B.
Keep the actual allowances. Gate 3 minus 2 is then negative even on
one clock box [−1.38247, −0.49556] pm. With 8×8 cells it lies in
[−1.38086, −0.49688] pm and gate 5 minus 4 lies in
[−1.89165, −0.92436] pm. Gate 4 alone still straddles zero. For each
target all 35 checks of frozen gate means and contrasts at the five
clocks fall inside the corresponding envelopes after removing mechanical
allowances to within one reported ulp. Endpoint arithmetic uncertainty
can grow with refinement. The earlier suffix-only fifth gate remains
unresolved.

0.25 pm 目标下每片最多分 64 份，A 的 376 片中仍有 **9 片超标**，
最大 0.314880 pm（向上取整），B 的 311 片均未超标。保留实际余项。
第三减第二在整个钟域单盒已为负，分成 8×8 后为 [−1.38086, −0.49688]
pm，第五减第四仍负，第四单窗仍跨零。每档五个钟各七项冻结窗积分
及对照均未漏界，机械余量扣至所报数字一个末位以内。加密可增大
端点运算余量。原仅截尾部的第五窗未决仍保留。

### Same points on an independent space / 独立空间中的同位置读数

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_signed_space
```

Take the center clock (nominal rate, +10 µs) and the **full** A and B
responses. Keep the respective transverse gains, end coordinates,
(0, 0.8, 0.6) axis, piecewise linear drive, lag and gate labels. The
same initial indication cancels. Compare the two P1 meshes above with
a single clamped tensor Legendre space of degrees (2p,p,p), using all
modes. For the common Ritz space, opposite drives allow summing the
two point rows before projection. Integrate at 60 decimal digits by
residues. On gates 1–3 a separate six-state matrix exponential agrees
within 2.8e−8 pm for the same modal data.

取名义速率和 +10 µs，共钟下计算**全模态** A−B。固定两路横向增益、
端面位置、测轴、分段线性驱动、滞后和窗标签。相同初始读数相消。
将前述两张 P1 网格与同一固支张量勒让德空间比较，阶次 (2p,p,p)。
后者两驱动互反，可先将测点行相加。60 位留数积分与同模态六状态
矩阵指数在前三窗相差小于 2.8e−8 pm。

| Space / 空间 | 3 − 2 (µm) | 5 − 4 (µm) |
|---|---:|---:|
| P1 | 15.474172 | 22.232812 |
| Ritz 2 | 16.604504 | 23.817229 |
| Ritz 3 | 16.594888 | 24.052444 |
| Ritz 4 | 16.623015 | 24.047901 |

Changing from Ritz 3 to 4 moves these two contrasts by +28.13 and
−4.54 nm, much more than the P1 modal omissions. These are synthetic
spatial differences at one clock. They give no continuum error bound
and leave the two failed holdouts and earlier p=4 failure in place.

Ritz 三次到四次两窗差分别变化 +28.13 和 −4.54 nm，远超 P1 的模态
截断差。仅为单钟设置的合成空间差异，不能界定连续体误差。原两留出
及 p=4 失败保留。

### Restarting a refined waveform / 细分波形的状态重启

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_signed_gates --target-pm 1/4 --max-split 128 --restart
python -Werror -m benchmarks.base_probe_signed_path
```

`scan_waveforms(..., restart=True)` carries a second enclosure from rest
on the original grid, including drive knots and inserted times. Each split
parent takes one direct transition to its right edge as well as the child
steps. The next parent starts from the direct transition. This limits how
far child interval widths propagate. It preserves displacement, velocity
and filter memory through the drive. The recorded right endpoint still
comes from the final child, so its radius need not shrink. Both enclosures
contain the same physical state. The chord uses the recorded endpoints
and a curvature bound valid for that state. No additional physical reset
or tolerance is introduced.

初始网格保留载荷折点及插入时刻。启用 `restart=True` 时，每个有细分的
父区间同时走一大步和多小步，下一段从大步传来的位移、速度和滤波记忆
继续。这样限制了子步区间宽度的累积。右端记录仍来自末子步，其半径
未必减小。两路包络包含同一物理状态，弦线仍用记录端点及该状态适用的
曲率界。没有物理清零，也没有放宽容差。

For the full response, `base_probe_signed_path.trace(p, samples_s)` accepts
physical times in [0, 0.04] s, with `p=None` for the two P1 meshes or a
positive Ritz degree. It returns the filtered A−B series in metres and
checks the five-state matrix exponential at each drive knot and 20 ms
against independent 60-digit residues rounded to binary64. The command
uses 161 equally spaced times. Peak reports retain the sign at the largest
sampled magnitude. These samples give no bound between times.

全响应可传入 [0, 0.04] 秒内的物理时刻，`p=None` 选两张 P1 网格，正整数
选 Ritz 阶次。返回滤波后 A−B 的米制时序，在驱动各折点和 20 ms
对照五状态矩阵指数与转为双精度的独立 60 位留数。命令均匀取 161 点，
按绝对值选峰并保留符号，未界定采样之间的峰。

On this grid the full P1 signal peaks at +25.00747 µm at 22.75 ms.
Ritz 3 and 4 peak at +30.21733 and +30.25461 µm at 26.25 ms.
Both largest sampled discrepancies occur at the final time of 40 ms.
Ritz 4 exceeds P1 by 12.66749 µm and Ritz 3 by 123.69 nm there.
The spot checks on identical modal inputs differ by less than 5.5e−8 pm.
The common time model does not resolve the large spatial discrepancy.

全模态 P1 在 22.75 ms 采得峰值 +25.00747 µm，Ritz 3 和 4 在
26.25 ms 为 +30.21733 和 +30.25461 µm。两项最大采样差均在末时
40 ms，Ritz 4 高于 P1 达 12.66749 µm，高于 Ritz 3 达 123.69 nm。
同模态抽查的时间解相差小于 5.5e−8 pm，空间差异仍大。

### A fixed square on the end face / 端面上的固定方形测区

```sh
python -m pip install scikit-fem
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_brick_path
```

Keep the same synthetic A−B drive, filter and 161 physical times. At
x = 200 mm, take the component along (0, 0.8, 0.6) at (y,z) = (77,54)
and (77,58) mm, then repeat with uniform 4 mm squares centered there.
Opposite drives give a **sum** of observation rows under A's drive.
Use scikit-fem to assemble 2n × n × n Q2 bricks with consistent mass,
including the moving clamp columns in the inertial load. The measurement
integrates each intersected quadratic trace and returns metres. Width
zero uses point interpolation. All 108 and 600 modes enter for n=1,2.

仍取合成 A−B 驱动、滤波和 161 个物理时刻。在 x = 200 mm 端面，
沿 (0, 0.8, 0.6) 测量 (y,z) 为 (77,54)、(77,58) mm 的两点，再换成
分别以这两点为中心的 4 mm 边长均匀方形。两驱动相反，在 A 驱动下
将两观测行**相加**。scikit-fem 组装 2n × n × n 三向二次六面体，
惯性载荷保留一致质量的夹端列。逐格积分二次迹，输出米，零宽取点插值。
n=1、2 分别使用全部 108、600 模态。

| n | Sample peak time / 采样峰时 (ms) | Point / 点 (µm) | Square / 方形 (µm) | Largest signed square − point by magnitude / 面减点最大绝对差处带符号值 (pm) |
|---:|---:|---:|---:|---:|
| 1 | 25.25 | +29.348616 | +29.348535 | −130.63 at 13.50 ms |
| 2 | 26.00 | +30.122263 | +30.122314 | −187.75 at 16.25 ms |

The largest sampled n=2 minus n=1 differences occur at 28.75 ms,
+1.319994 µm for points and +1.319906 µm for squares. Both exceed the
effect of switching to finite area. The residue checks at knots and
20 ms differ from matrix exponentials by less than 5.8e−8 pm at the
same modal inputs. These spot checks do not bound space or time errors.
The original 64-step chain failure and unresolved fourth omission gate remain.

两档网格的最大采样差均在 28.75 ms，点测 +1.319994 µm，面测
+1.319906 µm，均超过改用面积读数的影响。同模态下驱动折点及
20 ms 的留数与矩阵指数相差小于 5.8e−8 pm。抽查不能界定时空误差，
原 64 链失败和第四截断窗未决仍保留。

### Aperture shifts on individual gates / 各窗面测与点测之差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.base_probe_brick_gates
```

With scikit-fem installed, compare the same squares and points on
the Q2 meshes and on global Legendre spaces. Fix the central clock
(+10 µs and nominal rate). Integrate the full modal responses by
60-digit residues at rationally shifted labels, including gates 4
and 5 with adjacent binary64 endpoints. Integrate each Ritz aperture
by a product Gauss rule. The table gives the change in A−B when both
points become squares, in pm.

安装 scikit-fem 后运行。同一方形和点测分别用 Q2 网格与全局勒让德
空间计算。固定共钟 +10 µs 和名义速率，用有理数平移窗标签，60 位留数
积分全部模态，包括两端为相邻双精度数的第四、五窗。Ritz 方形读数用
高斯乘积积分。下表为两点都换成方形后 A−B 的变化，单位 pm。

| Space / 空间 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| Q2 n=1 | −1.985 | −9.732 | −13.464 | −0.670 | −80.699 |
| Q2 n=2 | −0.033 | +1.101 | −8.909 | +0.140 | +82.010 |
| Ritz p=3 | +3.702 | +8.720 | +8.277 | +6.263 | +137.691 |
| Ritz p=4 | −2.182 | −10.769 | −23.635 | −7.818 | +80.975 |

The fourth gate's aperture shift changes sign on **both** refinement
paths. On gate 5 the two larger spaces differ by just 1.035 pm but
the Q2 sign reverses with refinement. On gates 1–3 the area and point
means checked against matrix exponentials differ by less than 2.8e−8 pm
for fixed modal data. This synthetic calculation leaves spatial error
and the earlier modal omission bounds separate.

第四窗的面测改变量在两条加密路径上都反号。第五窗两较大空间只差
约 1.035 pm，但 Q2 加密反号。前三窗面测和点测均值与同模态的矩阵
指数对照相差小于 2.8e−8 pm。合成空间差异与原模态截断界仍分开看待。

### Direct aperture differences / 直接计算测区差

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_cubic
```

Form the square-minus-point observation row before projecting onto
all modes. Use continuous quadratic and cubic nodal elements on the
same 2n × n × n cells. Assemble by products of one-dimensional integrals,
sharing the elastic block formulas with the global Ritz calculation.
The base drive includes the consistent mass columns for the prescribed
clamp. The five gates and clock stay fixed. This command requires no
scikit-fem. The Q2 shifts differ from the preceding independent scikit-fem
results by less than 1.1e−8 pm. The following Q3 shifts are in pm.

先将方形与点的观测行相减，再投影到全部模态。相同 2n × n × n 网格上
采用连续二次、三次节点元。以一维积分乘积组装，与全局 Ritz 共用弹性
分块公式。基座驱动保留夹端一致质量列。五窗与时钟不变。此命令无需
scikit-fem。二次元对前述独立 scikit-fem 的读数差小于 1.1e−8 pm。
下表为三次元的面减点读数，单位 pm。

| n | Modes / 模态数 | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 288 | +1.0147 | +5.5977 | +10.5836 | −0.7993 | +101.8073 |
| 2 | 1764 | +0.0009 | +0.0506 | −38.1033 | +0.1186 | +52.3051 |

Gates 3 and 4 change sign. The fifth gate remains positive but changes
by about 49.5 pm. For gates 1–3 direct matrix exponentials agree with
residues within 1.6e−13 pm for these fixed signed rows. Spatial accuracy
remains unresolved even with this small integration discrepancy.

第三、四窗反号，第五窗保持正值但变化约 49.5 pm。同一有符号观测行下，
前三窗矩阵指数与留数差小于 1.6e−13 pm。空间误差仍未确定。

### Aperture change throughout the pulse / 整个脉冲中的测区改变量

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_path`
samples filtered A−B for a 4 mm square minus the point every 0.25 ms
from 0 to 40 ms. The Ritz calculation uses analytic Legendre integrals
for the mass, stiffness and drive, with rational aperture endpoints.
Both methods use all modes, the same signed projection and lag.
The table reports signed changes at the largest sampled magnitude.
The independent 60-digit residues at drive knots and 20 ms agree with
the matrix exponential within 6.8e−13 pm for these modal data.

对滤波 A−B 的 4 mm 方形减点读数，自 0 至 40 ms 每 0.25 ms 采样。
Ritz 质量、刚度和驱动采用勒让德解析积分，测区端点用有理数。
两种方法均保留全部模态、相同投影符号和滞后。表中取采样绝对值最大
时的有符号变化。驱动折点与 20 ms 处同模态 60 位留数和矩阵指数
相差小于 6.8e−13 pm。

| Space / 空间 | Time / 时刻 (ms) | Change / 变化 (pm) |
|---|---:|---:|
| Q3 n=1 | 12.25 | +171.00 |
| Q3 n=2 | 16.50 | −520.04 |
| Ritz p=3 | 12.50 | +168.68 |
| Ritz p=4 | 16.25 | −366.10 |

Q3 n=2 minus Ritz p=4 reaches −166.09 pm at 16.75 ms.
These sampled extrema leave continuous peaks and spatial error open.
两较大空间在 16.75 ms 相差 −166.09 pm。以上为合成采样极值，
连续峰值及空间误差仍待定。

### A shared clock on gates 4 and 5 / 第四、五窗共钟

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_clock`
uses one offset in [0,20] µs and one rate error within ±100 ppm for
both gates. Split the offset into eight intervals. On the image of
each gate use a secant line through two matrix-exponential readings.
Averaging the line gives its value at the transformed midpoint.
Keep the label endpoints as rationals through that transformation.
Subtract the offset and rate coefficients before taking absolute values.

对两窗共用 0 至 20 µs 偏移和 ±100 ppm 速率误差。偏移分八段，
每段按各窗映射的时间范围取两端矩阵指数读数作割线。窗均线性项
等于映射中点处的值，变换时保留有理数标签。相减后才对共用偏移
与速率的系数取绝对值。

For each rest-start mode with squared frequency λ and nonnegative damping,
let V be the initial force magnitude plus total force variation.
Energy of the differentiated oscillator bounds acceleration by V
and speed by V/√λ. The lagged signal's second derivative is bounded
by V and also by 2V/(τ√λ) from the lag equation. Sum the smaller bound
times absolute modal weights and multiply by the squared secant span
over eight. This covers linear interpolation in exact arithmetic on
the frozen modal data. Numerical endpoints and arithmetic are unchecked
for rounding. The following estimated ranges in pm are rounded out for display.

对静止起始的非负阻尼模态，令 V 为初始力绝对值加力的总变差，
λ 为角频率平方。求导后的振子能量给出加速度界 V、速度界 V/√λ。
滞后信号二阶导数受 V 和 2V/(τ√λ) 两者约束。各模态取小者乘以
观测权绝对值后求和，再乘割线跨度平方的八分之一。只覆盖固定
模态数据下精确算术的插值误差，未计端点计算和浮点误差。
以下范围以 pm 为单位，显示时向外取整。

| Space / 空间 | Gate 4 / 第四窗 | Gate 5 / 第五窗 | Shared 5−4 / 共钟差 |
|---|---|---|---|
| Q3 n=1 | [−0.941,−0.659] | [100.494,103.112] | [101.423,103.783] |
| Q3 n=2 | [0.089,0.148] | [51.666,52.929] | [51.519,52.839] |
| Ritz p=3 | [6.009,6.513] | [137.018,138.349] | [130.996,131.848] |
| Ritz p=4 | [−7.844,−7.791] | [80.764,81.173] | [88.555,89.017] |

With a single offset interval the Q3 n=2 fourth-gate estimate spans
−1.012 to +1.249 pm. Subdivision separates its sign from Ritz p=4.
The synthetic aperture shift remains sensitive to space and does
not establish the sign of a modal omission or a continuous-body response.

偏移不细分时 Q3 n=2 第四窗估计为 −1.012 至 +1.249 pm。细分后
与 Ritz p=4 符号相反。合成面减点读数仍依赖空间，也不能据此判定
模态截断误差或连续体响应的符号。

### Common sensor translation / 两测区共用平移

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_position`
moves the two points and their 4 mm squares together in y and z,
each within ±1 mm. The same translation and clock apply to both gates.
The centers start at (77,54) and (77,58) mm on x = 200 mm.
Each aperture stays within one element. Its integrated observation
row is polynomial in the translation, through degree 3 per axis on Q3
and through degree p on Ritz. Interpolate tensor Bernstein coefficients,
propagate all their signed rows together, then enclose each clock
cell by the convex hull of its control intervals. Keep common weights
through subtraction. The bounds below include secant error as above
and omit assembly, floating-point and continuum errors.

两点及各自 4 mm 方形同时沿 y、z 平移，每轴 ±1 mm，两窗共用平移量
和时钟。初始中心位于 x = 200 mm 端面的 (77,54)、(77,58) mm。
测区保持在单格内，积分观测行对各平移分量为多项式，Q3 至三次，
Ritz 至 p 次。插值得到张量 Bernstein 系数，共同推进其有符号响应。
相减时保持共同权重，各时钟段取系数区间的凸包。下表含上述割线误差，
不含组装、浮点及连续体误差。单位 pm。

| Space / 空间 | Gate 4 / 第四窗 | Gate 5 / 第五窗 | Shared 5−4 / 共用差 |
|---|---|---|---|
| Q3 n=1 | [−1.021,−0.585] | [98.899,104.848] | [99.816,105.537] |
| Q3 n=2 | [0.088,0.152] | [41.628,62.996] | [41.477,62.907] |
| Ritz p=3 | [5.792,6.715] | [135.750,139.705] | [129.744,133.201] |
| Ritz p=4 | [−8.773,−6.869] | [68.687,92.806] | [77.429,99.749] |

The two finer spaces still disagree in sign at gate 4 and have
disjoint estimates at gate 5. For the single-cell formula use `radius_mm`
from 0 to 2. At 2 mm the lower square just touches z = 50 mm.
两较细空间第四窗仍反号，第五窗范围仍分离。单格公式可设
`radius_mm` 为 0 至 2，取 2 时下方测区恰触 z = 50 mm。

### Crossing a knot during registration / 定位变化跨过格界

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.base_probe_aperture_position import study
print(study("Q3", 2, radius_mm=12., divisions=2))
PY
```

The synthetic position study accepts a radius up to 21 mm in each
direction. Split the shared translation box at each shift where either
point or an aperture edge meets an interior cell boundary. Within
each piece a translated integral can have a moving endpoint, so its
degree can reach four on a cubic mesh. Use degree-four Bernstein
controls for both sensors on these pieces.

合成位置对照允许两轴各最多 21 mm 的偏移半径。任一点或方形边缘
触及内格界时切分共同平移区间。分片内平移积分的端点可能移动，
三次网格的积分结果可达四次，两测区在这些分片上均用四次
Bernstein 控制系数。

For ±12 mm the Q3 n=2 cuts along z are −10, −8, −6, −4 and −2 mm.
With two common offset intervals and the same rate error, gate 5
changes sign between two actual placements. Its estimate is
[100.46,102.70] pm at (−12,−12) mm and [−105.15,−103.84] pm at
(+12,−12) mm in (y,z). These are square-minus-point shifts of A−B.
Gate 4 remains indeterminate on these boxes. The whole-box interval
[−105.15,424.91] pm on gate 5 need not be attained at either endpoint.
The prior spatial and rounding limitations still apply.

半径 12 mm 时 Q3 n=2 在 z 平移 −10、−8、−6、−4、−2 mm 处切分。
共钟偏移分两段，速率误差同上。第五窗 A−B 面减点在实际偏移
(y,z) = (−12,−12) mm 处估为 [100.46,102.70] pm，在 (+12,−12) mm
处为 [−105.15,−103.84] pm，两者反号。第四窗未定。第五窗全域估计
[−105.15,424.91] pm 的端点未必可达，空间和浮点限制同上。

### Where does gate 5 cross zero? / 第五窗的零点在哪里？

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_root`
holds z translation at −12 mm and moves both sensors from −12 to
+12 mm in y. Neither square crosses a knot on this line. Differentiate
the Bernstein observation rows before modal projection and bound
the slope with the same two clock cells and secant rule. Subdivide
the displacement reading's coefficients by de Casteljau averages,
excluding intervals of strict sign. Retain unresolved intervals through
depth 12 and report their hull. A strictly signed slope with opposite
endpoint signs implies one crossing per clock for exact modal inputs.

固定 z 平移 −12 mm，两个测区共同沿 y 从 −12 至 +12 mm 移动。
此线上方形均未跨格。先求 Bernstein 观测行导数，再投影到模态，
同样用两段共钟与割线法估计斜率。对位移读数的系数用 de Casteljau
平均细分，排除严格同号的区间，深度 12 时保留未决区间并取凸包。
固定模态精确算术下，若斜率严格同号且端点反号，则每个时钟有
唯一零点。

| Space / 空间 | Slope / 斜率 (pm/mm) | Possible y / 可能零点 (mm) |
|---|---:|---|
| Q3 n=1 | [−0.378,−0.185] | None / 无 |
| Q3 n=2 | [−9.049,−8.314] | [−0.053,0.147] |
| Ritz p=3 | [−0.240,0.114] | None / 无 |
| Ritz p=4 | [−13.982,−5.719] | [4.089,4.184] |

Both larger spaces suggest a unique zero across all clocks, separated
by more than 3.94 mm. The smaller spaces predict no zero. This synthetic
comparison excludes rounding and spatial error, so the physical crossing
remains unresolved. 两较大空间均提示各时钟下零点唯一，位置范围相隔
超过 3.94 mm。较小空间均无零点。合成对照未计浮点与空间误差，
实际过零位置仍未确定。

### How many crossings occur at a cell interface? / 跨格时有几个零点？

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_vertical`
fixes y translation at +12 mm and varies z from −12 to +12 mm.
Use gate 5, the same offset halves, ±100 ppm rate and all modes.
Check one-sided derivatives within each piece and keep the point
and square on the same translation. On two pieces a bound on the slope
across the entire piece includes zero. Restrict the derivative controls
to the interval still containing every possible root of that piece.
There the derivative stays strictly negative. Strictly opposite endpoint
signs and a strict derivative over the surviving interval imply one
crossing per clock in that piece.

固定 y 平移 +12 mm，z 平移 −12 至 +12 mm。沿用第五窗、偏移两段、
±100 ppm 速率与全部模态。逐段核单侧导数，点与方形共用平移。
两段的整段斜率范围含零，将导数控制系数限制到仍可能含全部零点
的子区间后，斜率严格为负。端点反号且所有可能零点所在区间导数
严格同号时，该段对每个时钟仅有一个零点。

| Space / 空间 | Possible z / 可能零点 (mm) | Local slope / 局部斜率 (pm/mm) |
|---|---|---|
| Q3 n=2 | [−8.355,−8.308] | [110.30,118.34] |
| Q3 n=2 | [−7.588,−7.529] | [−87.21,−80.28] |
| Q3 n=2 | [−4.660,−4.616] | [89.21,95.78] |
| Q3 n=2 | [−3.158,−3.100] | [−64.36,−58.54] |
| Q3 n=2 | [8.981,9.649] | [2.52,2.73] |
| Ritz p=4 | [10.031,10.413] | [4.17,4.28] |

The four extra Q3 crossings occur near the two point crossings of the
z = 50 mm interface, at shifts −8 and −4 mm. Neither Q3 n=1 nor Ritz
p=3 has a zero. The fixed modal estimates exclude rounding errors and
give no continuum count. 合成 Q3 多出的四个零点靠近两点分别穿过
z = 50 mm 格界的位置，即平移 −8 与 −4 mm 附近。Q3 n=1 和
Ritz p=3 均无零点。固定模态估计未计舍入，连续体根数未定。

### Check the crossings directly / 直接复算过零位置

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_residues`
fixes the central clock (+10 µs, zero rate error). Keep the same
binary64 eigenpairs and modal forcing. Use 60-digit lag residues
between the rationally shifted adjacent labels for gate 5. Reconstruct
the full tip displacement along the readout axis before measuring A
and B. Compute Q3 interval means with Simpson integration split at
50 mm and global means by Legendre primitives. At fixed y shift +12 mm
bisect each sign-changing segment in z for 45 iterations.

固定中央时钟（+10 µs，速率无误差），沿用双精度特征对与模态驱动。
对第五窗相邻标签施加有理时间平移后，用 60 位留数计算滞后响应。
先重建读数方向的整个端面位移，再测 A 和 B。Q3 的区间均值用
50 mm 处分段的辛普森积分，全局均值用勒让德原函数。固定 y 平移
+12 mm，每个 z 端点反号的分段二分 45 次。

| Space / 空间 | z translations at crossings / 过零平移 (mm) |
|---|---|
| Q3 n=2 | −8.332109, −7.558034, −4.638058, −3.128206, 9.305448 |
| Ritz p=4 | 10.215560 |

All six lie inside the respective clock estimates above. Bisection
alone can miss touches and multiple roots. The extra digits check
the time and observation algorithms on fixed synthetic modal data.
They do not resolve spatial or eigensolver error.

六个值均落在上文对应时钟估计范围内。二分法本身可能漏相切和多根。
额外精度用于固定合成模态数据下的时间和测区算法核验，未解决空间
或特征求解误差。

### Why are there four extra crossings? / 为何多出四次过零？

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_kink`
keeps the full Q3 n=2 solution and decomposes the signed readout.
Write the square-minus-point row as a y average of the z mean minus
its central z value, plus the y mean minus point at that central z.
For the first part let J be the right minus left slope of the
y-averaged trace at z = 50 mm. Subtracting J(z−50)₊ leaves a continuous
slope there. The contribution to the 4 mm mean minus point at c is
J max(0,2−|c−50|)²/8 in mm coordinates. Keep the second part and all
other terms in the remainder. This identity only splits the readout.

保留 Q3 n=2 完整解，将面减点分为两项。先在 y 平均后求 z 均值减
中心值，再加中心 z 处的 y 均值减点。对第一项，记 y 平均后在
z = 50 mm 的右斜率减左斜率为 J。扣除 J(z−50)₊ 后该处斜率连续。
按 mm 坐标，中心 c 处 4 mm 均值减点的这一项为
J max(0,2−|c−50|)²/8。第二项和其他项全部保留在余项中。
这是原读数的恒等分解。

For gate 5 at y shift +12 mm, the jump term contributes
[118.72,125.42] pm at each of z shifts −8 and −4 mm and vanishes
at −10, −6 and −2 mm. The remainder stays between −96.99 and
−32.55 pm for the whole [−10,−2] mm range under the same shared
clock estimates. Thus the two jump contributions account for the
four additional sign changes in this discretization. Keep all five
Q3 crossings. A smooth continuum reading remains unresolved.

第五窗 y 平移 +12 mm 时，跳跃项在 z 平移 −8 和 −4 mm 处各贡献
[118.72,125.42] pm，在 −10、−6 和 −2 mm 处为零。相同共钟估计下，
整个 [−10,−2] mm 内余项为 [−96.99,−32.55] pm。两个跳跃项足以
解释这组离散中的四次额外反号。保留 Q3 全部五个零点，
连续体读数仍未决。

A unit slope jump check initially missed the 1e−14 absolute criterion
by reaching 4.99e−14 in binary64. The vertical Simpson rows and
Bernstein interpolation now use 60 digits before rounding. The same
test passes. 单位斜率跳跃对照初次双精度误差达 4.99e−14，
超过 1e−14 判据。竖向辛普森积分与 Bernstein 插值改用 60 位后
再舍入，原判据通过。

### Change the trial space at the join / 改变格界试解空间

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_splines`
keeps the Q3 n=2 mesh and the previous vertical translation. With
z normalized to [−1,1], use the four global cubics' monomials and
positive-part powers (z₊)ᵏ with c < k ≤ 3. Orthonormalize their nodal
values and embed this basis at every x,y station of each component.
Transform mass, stiffness, base drive and both sensor rows consistently
and solve all modes anew. C0 spans the original nodal space. Its clock
estimates may vary slightly because the modal basis and the absolute
sums in the interpolation allowance can change.

固定 Q3 n=2 网格和前述竖向平移。z 归一化到 [−1,1]，使用零至三次
单项式和 (z₊)ᵏ，c < k ≤ 3。节点值正交化后，将这组基嵌入各位移
分量的每个 x,y 位置。同变换质量、刚度、基座激励和两个观测行，
重新求解全部模态。C0 张成原空间，模态基及插值余项中的绝对值和
可能改变，时钟范围会有微小变化。

| z continuity / 连续性 | Modes / 模态 | Gate 5 zeros / 第五窗零点数 | At z shift +12 mm / 终点 (pm) |
|---|---:|---:|---|
| C0 | 1764 | 5 | [5.94,7.91] |
| C1 | 1512 | 1 | [10.26,12.07] |
| C2 | 1260 | 0 | [−3.28,−1.55] |
| C3 | 1008 | 0 | [−16.29,−15.16] |

The C1 crossing lies within [6.883,7.472] mm. Enforcing continuity
removes degrees of freedom and changes the displacement field.
The counts describe fixed synthetic modal estimates. Continuum root
count, rounding and space errors remain open. C1 零点位于
[6.883,7.472] mm。提高连续性同时减少了自由度并改变位移场，
根数仅描述固定合成模态估计，连续体根数、舍入和空间误差仍未定。

### Equal dimension, different knots / 同自由度与不同结点

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_knots`
fixes all 1764 degrees of freedom in number. Keep the x and y spaces,
physical drive and gate-5 translation path. Use seven cubic B-splines
in z with three internal knots, retaining the same mass density.
Reassemble each basis, integrate squares by spline primitives and
split at all point and edge crossings. The triple knot at 50 mm
recovers the earlier continuous Q3 space.

固定为 1764 自由度。保持 x、y 空间、物理激励、第五窗平移路径及
质量密度。z 方向用七个三次 B 样条和三个内部结点。对各组重新
组装，用样条原函数积分方形测区，在点和边缘跨结点处切分。
50 mm 三重结点复现此前的连续 Q3 空间。

| Knots / 结点 (mm) | Gate 5 crossings / 第五窗根数 | Last possible z / 最末根范围 (mm) |
|---|---:|---|
| 50,50,50 | 5 | [8.978,9.652] |
| 25,50,50 | 1 | [7.686,8.429] |
| 50,50,75 | 1 | [−2.589,−0.468] |
| 25,50,75 | 1 | [5.916,6.385] |
| 42,50,58 | 1 | [8.759,9.532] |

For (50,50,75), two possible intervals touch at −2 mm.
Both one-sided slopes are positive and the outer readings have
opposite signs, so they contain one shared crossing per clock.
Reversing the knot sequence about mid-height moves this crossing by
more than 8.15 mm even with the same continuity at 50 mm. The
synthetic calculation leaves spatial and floating-point errors open.

(50,50,75) 的两段可能区间在 −2 mm 相接，两侧斜率均正且外端读数
反号，因此合并后每个时钟有一根。关于中面镜像结点后，50 mm 处
连续性保持相同，根仍移动超过 8.15 mm。以上合成结果未界定空间
和浮点误差。

### Reflect the complete problem / 镜像整个问题

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_reflect`
maps (25,50,50) mm to (50,50,75) mm. Reverse the z index, negate
the z component of each vector, reflect the base acceleration and
readout direction and evaluate both footprints at 100−z mm.
Parameterize slopes by the original shift. Compare maximum absolute
entry differences divided by the corresponding original array maximum.

将 (25,50,50) mm 映射到 (50,50,75) mm。反转 z 索引，所有向量的
z 分量取反，基座加速度和测轴同时镜像，两测区改在 100−z mm 求值。
斜率仍对原平移参数求导。下表为各数组最大绝对差除以原数组最大
绝对值。

| Operator / 算子 | Relative difference / 相对差 |
|---|---:|
| Mass / 质量 | 2.57e−16 |
| Stiffness / 刚度 | 2.90e−16 |
| Uniform load / 均匀激励 | 3.29e−16 |
| Driven load / 实际激励 | 3.08e−16 |
| Signed sensor controls / 有符号观测控制系数 | 1.03e−12 |
| Shift derivative controls / 平移导数控制系数 | 8.06e−12 |

Leaving both the observation coordinates and axis unchanged increases
the last two differences to 1.008 and 1.919. Changing knots alone in the
previous comparison thus does not test full reflection symmetry. These
synthetic checks precede the eigensolve. They provide no bound on the
root locations. 保持测点坐标与测轴不变时，末两项分别增至 1.008
和 1.919。上例只改结点，未同时镜像整个问题。合成检查限于特征
求解前的算子，不提供零点位置误差界。

### Rational reflection check / 有理镜像核验

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_rational`
uses rational Cox–de Boor recursion and cubic Simpson integration
split at every internal knot. On each common z interval evaluate the
signed row at five rational shifts. Apply the exact inverse Bernstein
matrix before differencing for the slope. For knots (25,50,50) mm
and the reflected (50,50,75) mm the transverse coefficients agree
exactly after reversal. Their binary64 expansions with the mirrored
axis also agree after the component and index transformation.

在每个内部结点处分段，用有理 Cox–de Boor 递推和辛普森积分计算
三次样条。每个共同 z 分段取五个有理位置，乘精确 Bernstein 逆矩阵后
差分求导。(25,50,50) mm 与镜像 (50,50,75) mm 的横截面系数反序后
完全一致。转为双精度并乘镜像测轴后，经分量和索引变换仍一致。

| Compared to rounded rational rows / 与有理行舍入值相比 | Values / 值 | Slopes / 导数 |
|---|---:|---:|
| Original spline calculation / 原样条计算 | 9.35e−13 | 3.62e−12 |
| Reflected spline calculation / 镜像样条计算 | 5.89e−13 | 7.56e−12 |

These relative discrepancies use the same normalization as above.
They arise before solving any modes. The rational check leaves previous
floating-point results intact and does not enclose the propagated
readings. 相对差按上文归一化，在模态求解前已经出现。有理对照
保留原浮点结果，未界定后续读数误差。

### Does truncation move the same zero? / 模态截断使同一个零点移动多少？

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_modal`
solves both reflected problems independently. Use the rounded rational
rows, gate 5, y shift +12 mm, z shifts from −12 to +12 mm and a
common clock (two cells over 0–20 µs, ±100 ppm). Retain all frequencies
up to and including the stated cutoff. Propagate the omitted modes
separately and also propagate the original floating observation minus
the rounded rational observation on all modes.

分别求解镜像前后两个模型。采用舍入后的有理观测行，第五窗 y 平移
+12 mm，z 平移 −12 至 +12 mm，共钟偏移 0–20 µs 分两格，速率
±100 ppm。保留不超过截止频率的模态，另算其余模态的贡献。
用全部模态传播原浮点观测行减去有理行舍入值的差。

For a fixed clock, let F be the full reading, G the truncated reading,
u and v their respective roots. Then u−v = −(F−G)(v)/F′(ξ)
for some ξ between u and v. Restrict the Bernstein tail to the
possible v interval and the slope to the hull of both root intervals.
Return null unless there is one unique root per model in a single
common segment with full slope separated from zero throughout that hull.

固定时钟下，完整读数 F 与截断读数 G 的根分别为 u 和 v。按中值定理，
u−v = −(F−G)(v)/F′(ξ)，ξ 在两根之间。将尾项 Bernstein 系数限制到
v 所在区间，导数限制到两根区间的凸包。仅当每个模型各有唯一根、
两根区间位于同一分段且凸包内完整斜率严格同号时给出位移，否则返回 null。

The first 20 kHz cutoff retained all 1764 modes and was rejected.
The two full solutions each have one root per clock in [7.686,8.429] mm.
The previous independent Ritz p=4 result [10.031,10.413] mm remains
at least 1.602 mm away. Across both mirrored cases the floating
observation correction stays within ±0.000000581 pm. These synthetic
estimates omit rounding and continuum error and leave gate 4 open.

初试 20 kHz 截止保留全部 1764 模态，程序拒绝该输入。两组完整解
每个时钟各有唯一根，均落在 [7.686,8.429] mm。与前述独立 Ritz p=4
结果 [10.031,10.413] mm 至少差 1.602 mm。两模型的浮点观测行修正
均在 ±0.000000581 pm 内。合成估计不含舍入和连续体误差，第四窗仍未决。

| Cut / 截止 Hz | Kept / 保留 | Tail over path / 全路径尾项 pm | Full minus truncated root / 完整根减截断根 mm |
|---:|---:|---|---|
| 300 | 113 | [−2.126,0.160] | [0.062,0.386] |
| 1000 | 1032 | [−0.043,0.051] | [−0.00462,0.01526] |

The ranges cover both mirror runs. At 300 Hz the separate root
intervals overlap but the common-clock shift is positive. At 1000 Hz
its sign remains unresolved. 范围覆盖镜像前后两组结果。300 Hz 时两根各自
的范围虽有重叠，共钟位移仍为正。1000 Hz 时方向未定。

### Aperture correction across the drive / 全时段测区修正

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.base_probe_aperture_history
```

Use the original 25/50/50 mm knots, same signed drive, y shift +12 mm
and common z shift −12 to +12 mm. Sum the two 4 mm square means minus
their point values. Common initial readout offsets cancel. Search for
the largest absolute filtered correction over physical time 0–40 ms,
including all input ramps and free decay. Each tail uses exactly those
modes above its cutoff. The search allows every fixed shift at every
time. It does not model moving sensors or add clock uncertainty.

沿用原 25/50/50 mm 节点、有符号激励、y 平移 +12 mm 和共同 z 平移
−12 至 +12 mm。两处边长 4 mm 的方形测区均值分别减去中心点值再求和，
共用的读出初值相消。物理时间 0–40 ms 含全部激励及自由衰减，求滤波后
修正绝对值的峰值。尾项仅取高于截止频率的模态。每一时刻覆盖所有固定
平移位置，未模拟运动传感器或附加时钟偏差。

On each linear drive segment advance displacement, velocity, lagged
displacement, force and force slope together by matrix exponential in
steps up to 20 µs. For modal force variation V including the initial
step, oscillator energy for the differentiated equation gives
|q″| ≤ V and |q′| ≤ V/ω. Thus the lagged curvature is bounded by
V min(1, 2/(τω)). Sum with absolute observation weights and multiply
by h²/8 for the time interpolation allowance. Bisect each spatial
quartic and its allowance three times. Subsegment endpoints give
attained witnesses. The control hull plus the allowance gives the upper
estimate, excluding arithmetic and spatial modelling errors.

各线性激励段用矩阵指数同步推进位移、速度、滤波读数、力和力斜率，
步长不超过 20 µs。V 为含初跳的模态力总变差，求导后的振子能量给出
上述速度与加速度界。滤波后曲率界按观测权重绝对值求和，再乘 h²/8
覆盖时间插值误差。各空间四次多项式和误差项一起对半细分三次。
子段端点给出可取样值，控制系数凸包加插值误差给出上估计。
不计舍入和空间建模误差。

| Modes / 模态 | Absolute peak / 绝对峰值 pm | Witness / 样值 pm | t (ms) | z shift / 平移 mm |
|---|---|---:|---:|---:|
| All / 全部 | [698.622,700.481] | −698.6223 | 16.54 | −3.25 |
| >300 Hz | [44.552,45.536] | −44.5528 | 7.60 | −3.25 |
| >1000 Hz | [0.434,0.506] | −0.4347 | 4.50 | −9.75 |

Even the 300 Hz tail witness exceeds the gate 5 absolute upper estimate
by a factor of twenty. These synthetic results leave the fourth gate,
the Ritz discrepancy and the continuum error open. 300 Hz 尾项样值绝对值
已超过同一尾项第五窗上估计的二十倍。合成结果，第四窗、Ritz 差异与
连续体误差仍未解决。
