# Relative motion over irregular footprints / 不规则测区的相对运动

    os-physics --analysis patch_motion studies/patch_motion.json --fields relative

Use a planar P1 surface and two independently triangulated footprints
with opposite winding to the surface, in one right-handed xyz frame.
Supply displacements in m by time, node and component. The [overlap](overlap.md)
rule integrates the squared error of a uniform small rigid fit exactly on
each clipped triangle. Inspect coverage per face, coplanarity discrepancy
(default tolerance 1e−10 m), rotation condition number and residual vector
RMS. Missing area beyond the overlap tolerance (1e−10 of any face) or
unresolved rotation leaves relative motion null.

Translations refer to area centroids. Subtract the reference translation
and its rotation crossed with the centroid separation at each sample.
Window statistics integrate the linear interpolant componentwise.
In the synthetic example z slopes at the end are 2 and 8 nm/m. The
additional 6 nm/m acts over 1/3 m from the hinge to the sensor centroid,
giving 2 nm relative motion and −6 nrad about y. A linear ramp halves both
means. No finite rotations, curved surfaces or temporal reconstruction
above the sampled bandwidth are assumed.

在同一右手系给出平面一次三角网格和两个独立剖分的测区，测区绕序与原面相反。
位移按时间、节点、xyz 分量排列，单位 m。按均匀面积拟合小刚体运动，检查逐面覆盖、
共面误差、转动条件数和残余位移向量均方根。任一面漏覆比例超过 1e−10 或转动
无法分辨时相对量置空。逐时扣除基准质心平移与基准转角叉乘两质心间距，再分量
积分时间线性插值。合成折面末时刻附加斜率 6 nm/m，测区质心距折线 1/3 m，
相对 z 位移 2 nm，绕 y 转角 −6 nrad，全窗均值各减半。未模拟大转角、曲面或带外波形。

## Sampling / 高频采样

Add `"frequencies_Hz": [1000]` to patch_motion or area_history for
per-window single-tone diagnostics. For unit amplitude, compare the
interpolant with a continuous sinusoid of unknown phase. The complex
mean gain uses [real, imaginary] relative to the window center.
The modulus of its difference from sinc(f × duration) gives the worst
absolute mean error. The two eigenvalues of the difference of sampled
and continuous cosine/sine covariance matrices give the signed range
of variance errors. Multiply by amplitude and amplitude squared,
respectively. These are separate extrema. Multiple simultaneous tones
also have cross terms. This diagnostic cannot infer unknown frequencies.

Run `python -m benchmarks.patch_sampling`. At 1 kHz the synthetic
2 nm cosine over two periods has zero mean and √2 nm standard
deviation. One synchronous sample per period produces 2 nm and zero.
At two samples the mean recovers but the standard deviation is only
1.155 nm. At 32 samples it reaches 1.410 nm.

两类分析均可加 frequencies_Hz 指定待查频率。逐窗以窗中心为相位原点，
计算单位振幅单频在未知相位下的最大均值绝对误差，以及插值减连续波的
方差误差范围。后者取正余弦协方差差矩阵的两个特征值。分别乘振幅和振幅平方，
极值未必同相，多频并存还需交叉项。合成 1 kHz、2 nm 余弦整两周期标准差为
√2 nm，同步每周期一点得到零，两点均值虽已正确但标准差仅 1.155 nm，
32 点为 1.410 nm。不能从采样结果反推未知频率。

## Nodal sensitivity / 节点灵敏度

Either footprint can include nonnegative relative `gains` in its own
node order. At least one must be positive. Geometric coverage is still
required everywhere. The fit, centroid and RMS now use piecewise linear
sensitivity. A positive seven-point cubic rule integrates the weighted
squared error on each intersection. The reported effective area is
the integral of gain divided by its peak, in m².

    jq '.sensor.gains=[0,0,1]' studies/patch_motion.json | os-physics --analysis patch_motion - --fields sensor/centroid_m,relative/mean_m

任一测区可按自身节点顺序指定非负相对灵敏度 gains，至少一项为正。
仍检查完整几何覆盖。以分片线性灵敏度加权质心、刚体拟合和残差均方根，
每个交叠三角形采用七点三次精确积分。有效面积为灵敏度积分除以峰值。
上例局部 x 方向线性增益使形心距折线从 1/3 m 增至 1/2 m，
全窗相对 z 位移均值从 1 nm 增至 1.5 nm。

## Coherent tones / 相干多频曝光

    os-physics --analysis coherent_exposure studies/coherent_exposure.json

Specify signed cosine and sine amplitudes (m) for each frequency in Hz
with zero phase at the first sample. The example combines 1 and 3 kHz
cosines with opposite coefficients at a 4 kHz sample rate over 1 ms.
The continuous variance is 1 nm². Linear interpolation gives zero
because the two sampled sequences cancel. Summing only their diagonal
variances would predict 2/3 nm². Reversing the second coefficient gives
4/3 nm² sampled variance, with the same continuous value.

The continuous reference integrates sum and difference frequencies.
The sampled calculation integrates the interpolated segments including
partial ones. Each matrix entry is a covariance over the window, in m².
The total variance sums the entire matrix. cross_m2 includes both
off-diagonal halves. Error is sampled minus continuous. Near cancellation
or very short windows, small signed roundoff remains possible. Use a
short list of prescribed, phase-locked tones. Matrix storage is quadratic
in tone count. This does not identify unknown spectra from observations.

按首个采样时刻定义各频率的正余弦有符号系数，单位 m。合成例在 1 ms 内以
4 kHz 采样，1 和 3 kHz 余弦系数相反。连续方差 1 nm²，样本逐点相消，
插值方差为零，只加对角项会得到 2/3 nm²。反转第二项系数后，连续方差不变，
采样方差变成 4/3 nm²。连续参照积分和频、差频，采样侧分段积分并裁剪首尾。
协方差矩阵全部元素之和为方差，cross_m2 含上下两半非对角项，误差为采样减连续。
近相消或极短曝光可能出现有符号舍入误差。存储量按频率数平方增长，
限少量已知相干分量，不从观测反演未知谱。

## Position and gain / 安装位置与灵敏度

Run `python -m benchmarks.patch_placement`. A synthetic 9.5 mm triangular
patch on a 20 mm coupon translates across a slope change. Moving left
1 mm changes the mean y rotation from −300 to −282.74 nrad for uniform
gain and to −297.03 nrad for a linear ramp. Final residuals are 0.122
and 0.041 nm, respectively. Independent strip moments use the affine
transverse centroid of the triangle. Moving right 1 mm instead loses
0.125 mm². Neither reading is reported. Offsets are prescribed cases,
without occurrence probabilities.

20 mm 合成试片上直角边长 9.5 mm 的三角测区左移 1 mm 后跨过折线。
全窗绕 y 平均转角从 −300 nrad 变为均匀响应的 −282.74 nrad 或线性响应的
−297.03 nrad，末时残差分别为 0.122 和 0.041 nm。利用横向截条质心随 x
线性变化，另作一维积分对照。右移 1 mm 则漏覆 0.125 mm²，两种读数均不输出。
仅指定位置扰动，未赋予概率。

## Separate planes and clocks / 异面异步曝光

Run `os-physics --analysis patch_array studies/patch_array.json --fields sensors/side/relative,sensors/side/simultaneous`.
Supply one reference and named sensors. Each patch faces its own coplanar
surface, all in the same undeformed xyz frame and common time origin.
Each record has its own knots and boxcar. Transport the reference small
rotation to each weighted centroid before subtracting exposure means.
`relative` uses the actual shutters. `simultaneous` substitutes the sensor
window on the reference history, or is null outside its time span.
Incomplete patches retain coverage and suppress affected comparisons.
Optional frequency audits are per record and its own shutter.

合成共同刚体运动为每秒沿 x 平移 1 nm、绕 y 转动 3 nrad。
侧面重心 (1,1/3,1/3) m 的速度为 (2,0,−3) nm/s。
两窗中心相差半秒，异步相对量为 (1,0,−1.5) nm，转角差为
(0,1.5,0) nrad，同窗对照为零。所有平面使用统一未变形坐标系和时钟原点，
各自给出采样时刻、曝光窗和反向共面测区。漏覆不作相对比较，基准记录
不含测区曝光窗时不外推同窗值。逐窗频率检查不能恢复未知信号。

## Paired coherent sampling / 双通道相干采样

Run `os-physics --analysis paired_exposure studies/paired_exposure.json`.
Use scalar displacements projected to the same direction and point first.
Each channel follows the coherent_exposure input convention except that
all cosine and sine terms now refer to one common epoch_s (default 0 s).
Pair equal fractional shutter positions, from 0 to 1, even for unequal
durations. The mean is the difference of exposure means. The variance
describes this pairing, not simultaneous motion or repeated measurements.
Matrices list negated reference terms then sensor terms. Error subtracts
continuous statistics from interpolated ones.

先将位移投影到同一点同一方向。两组余弦和正弦系数共用 epoch_s 相位原点
（默认 0 秒）。按各窗相同比例进度配对，矩阵先列取负的基准项，再列测量项。
均值为两窗均值之差，方差仅对应此配对，不表示同时运动或重复试验的不确定度。
示例两窗错开一整周期，共同 1 kHz、1 nm 余弦的连续差恒为零。
基准每周期采一次恒得 1 nm，测量每周期采两次线性插值成三角波，
虚假差均值 −1 nm、方差 1/3 nm²。仅核查给定频谱。

### Short windows / 极短曝光

For products involving fewer than 0.05 cycles in a window, the
continuous covariance uses Legendre orders 1–12. Omitting the constant
term avoids subtracting nearly equal second moments. A unit cosine
centered at its maximum has variance approaching (π f Δt)⁴/45.
Cancellation in sampled values and sums of opposing tones can still
limit relative accuracy. This correction does not supply missing samples.

若任一项窗内不足 0.05 周期，连续协方差用 1–12 阶勒让德展开，
先去掉常量。以峰值为窗中心的单位余弦方差趋近 (π f Δt)⁴/45。
离散样本和反相多频求和仍可能损失相对精度，未补足缺失采样。

For equal cycle counts the continuous total combines centered amplitudes
before squaring. Sampled totals sum the interpolated signals at each knot
first. Near cancellation the original per-tone covariance matrix may
lose the residual if summed directly. Read variance_m2 for the total.
Slightly different cycle counts remain distinct.

窗内周期数相同时，连续总方差先合并窗中心振幅再平方，采样总方差先逐节点
合并插值信号。强相消时直接累加原逐频协方差矩阵可能丢失余量，请取
variance_m2。周期数略有不同仍分开计算。

### Close tones / 近频相消

For coherent and paired exposures, if either variance falls below 1e−5
of its sum of individual variances, mpmath recomputes both totals and
their differences at 70 decimal digits from binary64 inputs. Per-tone
matrices stay double precision. Use the totals directly. This numerical
trigger cannot recover frequency differences lost on input or certify
bandwidth. Run `PYTHONPATH=.:tests python -m unittest test_coherent_exposure`
for a 3 Hz pair separated by 2⁻³⁸ Hz against product-identity integration.

连续或采样方差低于对应各项方差之和的十万分之一时，按双精度输入
用 70 位十进制精度重算两种总量及差值。协方差矩阵仍用双精度，
强相消时请直接取总量。不能恢复输入时已舍入的频差或证明带宽足够。
合成对照用积化和差的逆变换独立积分。

## Simultaneous signed combinations / 多测区同步投影

Add this top-level field to `studies/patch_array.json` for the
`patch_array` analysis.

```json
"projections": {"height": {"window_s": [0.5, 1], "weights": {"side": [0,0,1]}}}
```

Give each contributing sensor its own dimensionless xyz vector in the
common frame. Over this explicit interval, independent of the individual
shutters, remove the reference translation and rotation transported to
each centroid. Sum signed dot products over the merged time grid. Outputs
include individual contributions in sensor order, their time covariance
and the total's mean and temporal standard deviation. Linear interpolation
is exact for the supplied piecewise linear records only. Here common rigid
motion gives zero within roundoff. Missing space or time coverage leaves
that combination unresolved.

每项组合可含多个测区，权向量按公共坐标系给出，无量纲且不自动归一。
显式同步时间窗独立于各自曝光窗。逐质心扣除基准刚体运动后求有符号
投影之和。按输出测区顺序读取分量及时间协方差。合成刚体例结果在
舍入误差内为零。仅对分段线性记录积分，时空漏覆保留未解。

### Sampling budget / 采样误差预算

```python
from os_physics.exposure_sampling import interpolation_budget
print(interpolation_budget(times_s=[k/8 for k in range(9)], window_s=[0,1],
                           frequencies_Hz=[1], amplitude_bounds_m=[1e-9]))
```

For each projected scalar, supply peak amplitude bounds in m at given Hz
and a bound in m/s² on all remaining acceleration over the bracketing
samples (default zero). The linear interpolation error for a tone is
bounded by its acceleration limit times the product of distances to the
two knots divided by two. Use twice its amplitude instead on segments
where this improves the peak bound. Three-point Gauss integration gives
the mean and RMS of the summed envelopes, bounding errors in the mean
and temporal standard deviation by the triangle inequality. This is an
analytic estimate with floating-point evaluation, excluding measurement
and spatial errors. No bandwidth inference from aliased records.

对投影标量给定各频率峰值上界，并约束包围采样段上所有剩余运动的
加速度（默认零）。线性插值误差用两端距离之积乘加速度上界的一半，
逐段峰值还可用两倍幅度限制。对总包络和平方作三点高斯积分，
均值与均方根分别限制均值误差和时间标准差误差。例中 1 Hz、1 nm
每周期八段，峰值误差上界约 0.0771 nm。未计测量及空间误差，
不能从混叠记录推断带宽。

### Axis and lever-arm registration / 测轴与力臂定位误差

Add `"registration": {"cone_rad": 0.01, "datum_m": 0.001, "sensor_m": 0.0002}`
inside a named projection. Each fixed weight may rotate independently by
up to the cone angle while keeping its length. Each sensor lever endpoint
may move within a ball of radius sensor_m. The datum error is one shared
vector of length at most datum_m. All three limits default to zero.
The axis-only mean range uses exact spherical-cap extrema. For nominal
axes the datum contribution depends on the vector sum of the weights.
The combined enclosure adds the chord-length bound for changes of
direction acting on the offsets. Only the transport arms change, with
fitted histories held fixed. Remeshing, moving the footprint on the field
and time-varying misalignment are excluded.

在同窗投影内按上例给出三个可选上限。各测轴长度固定，可在锥角内独立
偏转。各测区力臂端点有独立球形误差，基准端点共用一次球形误差。
仅轴向误差时用球冠极值，标称轴下共同基准误差取决于权向量之和，
联合范围另加方向变化与位置误差的交叉上界。拟合时程保持不变，
不含测区在物理场上滑移、重新划网或随时间变化的偏差。

### Paired footprint and clock offsets / 测区与时钟联合错位

```python
from benchmarks.bridge_projection import case
from os_physics.patch_motion import placement_study
data = case()
rows = placement_study(array=data, scenarios={
    "nominal": {},
    "later": {"sensors": {"low": {"clock_s": 0.01}}},
    "moved": {"sensors": {"high": {"offset_m": [0, 0.01, 0]}}}})
```

Each named hypothesis can shift the reference and any named sensors.
Translate the footprint and its sensitivity in the undeformed plane,
leaving the mesh and sampled values fixed. Add clock_s to the record
timestamps. Reclip each patch and refit the motion before evaluating the
original common projection intervals. No individual shutter outputs,
extrapolation, timing probabilities or continuous search. The example
uses full-face patches and full records, so the two changes expose
different missing coverage. Supply in-plane shifts on valid geometry.

每个方案可同时移动基准和若干测区。沿原平面平移测区及灵敏度，
网格与位移记录值不变，时间戳加上 clock_s。重新裁剪并拟合，
仅在原共同投影窗内计算。示例覆盖整面及整段记录，延迟和移动
分别暴露时间、空间漏覆。只对给定方案比较，不外推或推断概率。

### Continuous clock correction / 连续时钟修正

```sh
python -m benchmarks.patch_drift | os-physics --analysis patch_placement - --fields drift/projections/opening/mean_m
```

Each reference or sensor change accepts clock_pairs_s, strictly increasing
[local, common] seconds covering its record. Interpolate displacement in local
time at every added clock knot before mapping to common time and adding
clock_s. Integrate on the fixed common shutter. In this synthetic stress
case the clocks agree at both ends, but 0.75 s reads 0.875 s. The two
linear intervals average 2.5 and 3.5 nm with durations in ratio 3 to 1.
The result is 2.75 nm versus nominal 3 nm. No clock identification or
correction for unobserved vibration is implied.

基准及各测区可给 clock_pairs_s，按本地秒、公共秒成对输入，两列严格递增且覆盖记录。
先按本地时间线性插入时钟折点，再映射至公共时间并叠加 clock_s，按固定公共窗积分。
合成放大示例两端对时，中点 0.75 s 对应 0.875 s，两段均值 2.5 和 3.5 nm 按时长
3 比 1 加权得 2.75 nm，标称为 3 nm。未辨识时钟或补偿未采到的振动。

### Local strain / 局部应变

```sh
os-physics --analysis patch_strain studies/patch_strain.json
```

Use an in-plane xyz axis (normalized internally) on the same opposing
triangulations as patch motion. For each P1 face express the axis as a
combination of its edges. Apply those coefficients to edge displacement
differences and project along the axis. This total small strain includes
thermal expansion and cancels infinitesimal rigid motions. It does not
recover transverse gradients or predict gauge bonding effects. The output
gives dimensionless face histories, normalized sensitivity integrals,
spatial standard deviation at knots and the temporal standard deviation
of the averaged signal over the common window. Optional clock_pairs_s
works as above. Incomplete patches return coverage only.

合成方片两半末时刻分别为正负 2 微应变。均匀测区读零，空间标准差仍为 2 微应变。
按 x 线性加权，两半积分权重为 2/3、1/3，末值为 2/3 微应变，整窗均值为 1/3 微应变。
输入面内方向自动归一，用两边向量分解方向，将同一系数用于位移差再沿轴投影。
总小应变包含热膨胀，消去微小刚体运动，未恢复厚向梯度或模拟粘贴效应。
输出无量纲逐面历程、归一权重、逐时空间标准差及平均读数在公共窗内的时间标准差。
可按上节修正时钟。覆盖不足不出读数。

### Quadratic displacement / 二次位移

For straight P2 faces also pass mid_edges (pairs of surface vertex indices)
and mid_displacement_m (time × edge × xyz, metres). Remap the solid's edge
indices to the extracted surface and keep the matching midpoint histories.
Either edge order works. Each contributing edge must occur once. The
derivative of the quadratic displacement varies linearly within a face.
corner_strain gives its values on each parent face at the three vertices,
local_strain the sensitivity-weighted mean over its clipped portion.
Zero-weight faces are omitted for P2. The cubic rule integrates the squared
strain times linear gain. With displacement x² µm for numerical x in metres
on the unit square and gain x, the final mean is 4/3 microstrain and the
spatial standard deviation is √2/3 microstrain. Vertex-only interpolation
would give 1 and 0. Reproduce with
`PYTHONPATH=.:tests python -m unittest test_patch_quadratic`.

直边二次三角形另给 mid_edges（表面端点编号对，顺序不限）和 mid_displacement_m
（时刻、边、xyz，米）。从实体提取表面后重编边索引，同步保留中点位移，每条参与边仅一次。
应变面内线性变化，corner_strain 给出各原面三个顶点的单侧值，local_strain 为裁剪后
按灵敏度加权的面均值。二次模式略去零权面。三次积分覆盖应变平方乘线性增益。
单位方片上 x 按米取数，位移 x² 微米，增益 x，末时刻均值 4/3 微应变，
空间标准差 √2/3 微应变。仅插值顶点则为 1 和 0。

### Solid to gauge / 从实体到应变测区

```sh
python -m benchmarks.solid_gauge | os-physics --analysis patch_strain - --fields mean_strain,spatial_std
```

Call os_physics.patch_motion.solid_surface with the fixed undeformed solid
nodes, selected outward triangles, frame and solid result snapshots. It
renumbers vertices and matches P2 edges by endpoint pair for each state.
The caller must preserve vertex identities across states. This example
uses two static states and assumes a linear temperature ramp over 1 s.
On a 10 mm cube with compatible symmetry constraints, the final rise
is 1000 z K (z in metres). Free y strain is 0.02 z. Linear gain rising
from zero at 3 mm to one at 9 mm puts the weighted mean height at 7 mm
and its standard deviation at √2 mm. Thus final spatial spread is 28.284
microstrain and window mean 70 microstrain. Two bricks per axis with
P1 give only 61.286 microstrain. The thermal ramp is prescribed.

传入未变形实体节点、选定的外向三角面、坐标系和各时刻结构结果，solid_surface
自动重编号，每帧按端点配对二次边。调用者须保证各帧顶点身份不变。10 mm 方块
采用相容对称约束，两静态解间假设 1 秒线性升温，末温升为 1000 z K（z 以米计），
自由 y 应变为 0.02 z。增益从 3 mm 的零线性升至 9 mm 的一，加权高度均值 7 mm，
标准差 √2 mm。末时刻空间标准差 28.284 微应变，整窗均值 70 微应变。
每轴两格的线性四面体仅给 61.286 微应变。温场为指定输入。

### Finite response time / 有限响应时间

```python
from benchmarks.solid_gauge import case
from os_physics.patch_motion import strain
print(strain(**case(), readout=dict(tau_s=.25))["readout"])
```

After clock correction, the optional signed signal y follows
τ dy/dt + y = strain on the common clock. Supply positive tau_s and
optionally initial_strain at record start (defaults to the first signal).
Propagate through the pre-shutter record. Integrate the exponential
response exactly on each linear interval and check interior extrema at
input-output equality. The synthetic ramp gives 43.590 microstrain mean
and 105.641 microstrain at the end. This assumes a single pole and
neglects gauge loading, noise and unrecorded input variation.

按公共时钟修正后，一阶示值满足 τ dy/dt + y = 应变，tau_s 为正。
initial_strain 为记录起点示值，默认等于首个应变值。先推进开窗前的状态，
逐段解析积分，输入等于示值时检查段内极值。合成斜坡的示值窗均值为
43.590 微应变，末值为 105.641 微应变。忽略应变片载荷、噪声与未记录的变化。

### Pose on the gauge / 同场位姿与应变

```sh
python -m benchmarks.solid_gauge | python -c 'import sys,json; print(json.dumps(dict(json.load(sys.stdin),pose=True)))' | os-physics --analysis patch_strain - --fields mean_strain,pose/mean_m,pose/mean_rad
```

Set `pose: true` to fit small rigid motion on the same covered patch using
the same gains and corrected clock. Translation is at the weighted
undeformed centroid in frame coordinates. Rotation is right handed.
Residual RMS at each knot retains nonrigid motion. With quadratic elements
a 4 × 3 Gauss rule on each clipped triangle integrates degree five
(squared quadratic displacement times linear gain). The optional electrical
filter applies only to strain. Missing coverage suppresses both readings.
The synthetic ramp gives 70 microstrain and +0.35 µm along y on average.

设 `pose: true`，在同一测区、权重和校正时钟下拟合小刚体运动。
平移取未变形加权中心处的全局分量，转角按右手系，逐时刻均方根残差
保留非刚体形变。二次位移平方乘线性增益为五次，逐裁剪三角形用
4 × 3 高斯点积分。电路滤波只适用于应变，覆盖不全时两类读数均缺失。
合成升温的曝光均值为 70 微应变，沿 y 平移 +0.35 微米。

### Does a clock correction add a sample? / 对时会增加采样吗？

Add `"frequencies_Hz":[0,0.5,1]` and `"clock_pairs_s":[[0,0],[0.5,0.75],[1,1]]`
to the ramp. The mean becomes 52.5 microstrain. In `sampling`, standard
gains and variance errors assume straight interpolation between original
acquisitions **in common time**. With clock pairs, `local_mean_gain` gives
the actual local interpolation rule (real, imaginary, phase zero at window
center). `worst_clock_difference` compares these gains and
`local_worst_mean_error` compares the latter to continuous exposure, each
maximized over phase for a unit sinusoid in common time. At 0.5 Hz they
are 0.25 and about 0.684. At 1 Hz both endpoints coincide in phase and
the mean error can reach 1. These diagnostics apply to individual linear
pose or strain components before filtering. They do not infer spectra.

给升温输入添加上述频率和时钟表，均值变为 52.5 微应变。常规增益和方差误差
按原始采样点之间在公共时间上线性插值计算。给定时钟表时，另报本地插值
复增益（曝光中心为相位原点，实部、虚部）、两种插值的最大均值差和本地
插值相对连续曝光的最大均值误差。按公共时间单位正弦遍历相位，0.5 Hz
两项误差为 0.25 和约 0.684。1 Hz 两端同相，均值误差仍可达 1。
只适用于滤波前各线性位姿或应变分量，不能由此反推频谱。

### A compensated channel / 应变补偿读数

```sh
python -m benchmarks.gauge_channel | os-physics --analysis patch_strain - --fields channel
```

With `pose` enabled, set `channel.axis` to the readout direction (normalized),
`arm_m` from the weighted center to the nominal readout point in frame axes,
and `strain_gain_m` to the signed calibration per unit strain. The channel
sums projected translation, projected rotation cross arm and calibrated
unfiltered gauge strain. It models a specified linear instrument response.
It does not reconstruct local elastic displacement away from the center.
The 3 × 3 temporal covariance in m² integrates the piecewise linear traces
over the common shutter and retains cross terms. It excludes sensor noise.
The example cancels +0.2625 µm with −0.2625 µm. A quiet output alone cannot
establish a stationary mount.

开启位姿后，指定读数方向、从加权中心到标称读数点的全局力臂和每单位
应变的有符号标定系数。平移投影、转角叉乘力臂的投影和未滤波应变的
标定贡献相加。这是假定的仪器线性响应，不能代替偏心处弹性位移场。
同窗逐段积分得到三项时间协方差（平方米），包含交叉项，不含传感器噪声。
算例中 +0.2625 与 −0.2625 微米相消，仅凭输出稳定不能断定支承静止。

### Solid readings / 实体读数

After installing this revision, use fresh paths for the input and project.
安装当前提交后，选用新的输入和项目路径。

```sh
python benchmarks/solid_readings.py > ../cube-input.json
os-physics --analysis solid_gauges ../cube-input.json --fields gauges/top/mean_strain,gauges/side/mean_strain,snapshots/1/residual_N
python -m os_physics.project ../cube-input.json --settings studies/solid_readings_settings.json --revision "$(git rev-parse HEAD)" --record ../cube-project.json
python -m os_physics.project ../cube-project.json
```

Use [solid](solid.md) arguments in `structure`. Each entry of `states`
overrides the common defaults for that local time only. Allowed keys are
`delta_K`, `loads_N`, `gravity_m_s2`, `tractions` and `prescribed_m`.
Use one static solve per time, without inertia or history transfer. Each
named gauge selects exterior `triangles` by solid vertex index and takes
the patch, axis, shutter and optional strain settings above. Supply any
`clock_pairs_s` once at the top level. Snapshots retain full fields on
the original grid. Only gauge histories add clock knots. Check coverage
before using readings.

The prescribed final gradient is 1000 K/m along z. With free strain
20 µstrain/K and a linear ramp from zero, the window mean at height z is
0.01 z for z in metres. The top is at 10 mm and the side is centered at
5 mm. Halving all final `delta_K` values in a copy of the input should
halve both means. Replay checks saved scalars against the same method.

`structure` 使用实体求解参数。每个本地时刻在公共参数上单独覆盖上述
五类载荷或指定位移。逐时静力求解，不含惯性和状态传递。各测区用
实体顶点编号选择外表面三角形，再给定测区、测轴、曝光和可选应变参数。
时钟表仅在顶层给一次。完整场保留原时间点，只有读数插入校时折点。
先检查覆盖。沿 z 最终梯度 1000 K/m，从零线性加载，自由膨胀系数
每开尔文 20 微应变。以米计高度 z，曝光均值为 0.01 z。顶面高 10 mm，
侧面中心高 5 mm。复制输入并将末时刻温差减半，两处均值应同步减半。
项目回放只按同一方法检查保存的标量。

### Strain response in the channel / 补偿通道的应变响应

```sh
python -m benchmarks.gauge_channel | python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),readout=dict(tau_s=.25))))' | os-physics --analysis patch_strain - --fields channel/mean_m,channel/filtered
```

Supplying both `channel` and `readout` adds a filtered channel summary.
The original history and covariance remain unfiltered. Only strain passes
through the single pole. Rigid motion is instantaneous. Integrate from the
first corrected time, including the pre-shutter period. The mean uses
the analytic ramp response. For variance, integrate centered linear and
exponential terms analytically on segments longer than one time constant.
On shorter segments use 12-point Gauss integration of the stable response
to avoid cancellation. In the synthetic clock example the unfiltered
mean vanishes. With a 0.25 s time constant the channel averages +109.494 nm
with temporal standard deviation 61.659 nm and ends at +262.025 nm.

同时给出 channel 和 readout 后，新增滤波通道摘要。原历程与协方差
仍为滤波前结果。仅应变经过单极点，刚体运动瞬时响应。从首个校正时刻
开始计算，包含曝光前状态。均值用斜坡解析响应，方差在长于一个时间
常数时逐段解析积分，较短段用 12 点高斯积分避免相消。合成时钟算例
原均值为零；时间常数 0.25 秒时，均值 +109.494 纳米，时间标准差
61.659 纳米，末值 +262.025 纳米。

### Two instruments on one solid / 同一实体上的两只仪表

```sh
python -m benchmarks.solid_pair | os-physics --analysis solid_gauges - --fields pairs/height
```

Use `pairs` to name comparisons, each with `reference` and `sensor` gauge
names. Differences are sensor minus reference along their specified
strain axes. Use parallel axes for like components. The simultaneous
baseline uses the sensor shutter for both. Compare the raw and indicated
means both with that shutter and with the original shutters. Each
instrument retains its own filter and initial state. An omitted filter
is instantaneous. The indicated difference is the sum of these terms
(in microstrain for this synthetic example).

| Term / 项 | Value / 数值 |
|---|---:|
| simultaneous_strain · 同窗原始差 | 75 |
| shutter_effect · 仅改变曝光 | 50 |
| response_effect · 仅改变响应 | 3.564025 |
| interaction · 交互项 | −9.345563 |
| indicated_strain · 最终示值差 | 119.218461 |

Poses remain unfiltered. Transport reference rotation to the sensor
centroid before subtracting. Original shutters give +0.5 µm along y,
which vanishes with matching shutters. Inspect `missing` if coverage
fails. Without both pose fits, the strain comparison can still succeed.

用 pairs 指定基准和测量仪表名称。按各自应变轴取测量值减基准值，
比较同一分量时选平行轴。以测量仪表曝光窗为共同窗口，分别比较原始值
与示值、原窗与同窗。各自保留响应时间和初值，未给滤波器时瞬时响应。
表中前四项相加为示值差，单位微应变。位姿不滤波，把基准转角传到
测量中心后扣除。原窗沿 y 差 +0.5 微米，改为同窗后消失。覆盖不足时
检查 missing。未同时拟合两处位姿时仍可比较应变。

### Independent gauge triggers / 独立触发采样

```sh
python -m benchmarks.solid_sampling | os-physics --analysis solid_gauges - --fields pairs/height/sampled
```

Set increasing `sample_times_s` per gauge in corrected seconds inside its
closed shutter interval. Each trigger samples instantaneous strain and
the continuous instrument response, including pre-shutter history. The
shutter gates sampling without resetting the filter. Samples carry equal
weight even at irregular spacing. With both schedules present, subtract
their indicated means (119.994488 µstrain here). The difference from the
continuous shutter result is `sampling_effect` (+0.776027 µstrain).
For a simultaneous comparison evaluate both responses at sensor triggers,
even outside the reference shutter. Their difference averages 78.376942
µstrain with population standard deviation 21.065286 µstrain.
`timing_effect` is the independent minus simultaneous result. Unequal
sample lists have no pointwise pairing. The model assumes piecewise
linear strain between corrected knots, static equilibrium at load states
and ideal triggers. It cannot recover missed vibration.

各表在校正后的曝光闭区间内分别指定严格递增的 sample_times_s（秒）。
逐点读取原始应变与连续响应，保留窗前状态，开窗不重置滤波器。
即使间隔不等也逐样本等权。两表均给出采样表时，独立示值均值之差
为 119.994488 微应变，比连续曝光差高 0.776027 微应变。同步对照在
测量表触发时刻重算基准响应（允许超出基准曝光窗），逐点差的均值
78.376942 微应变，总体标准差 21.065286 微应变。timing_effect 为独立差
减同步差。不同采样表不逐项配对。假定各载荷状态静力平衡、校正折点间
应变分段线性、触发瞬时，无法恢复漏采的振动。

### Strain on a vibrating support / 振动支承应变

```sh
python -m benchmarks.base_gauges --steps 32 | os-physics --analysis base_gauges - --fields pairs/axial/sampled
```

Use the [base history](solid_modes.md) structure and acceleration inputs
with the gauges and pairs above. The P1 solid starts at rest. Pose uses
motion relative to the translating base. The full history is in
`response`. The base solver advances modes under linear acceleration
segments. The gauge interpolates strain linearly between output times,
then applies the filter, shutter and independent triggers. Refine
`times_s` even when the acceleration is constant.

In the synthetic tetrahedron both vertical faces have axial strain
−2.5(1−cos ωt)/ω² for ω² = 12000 s⁻² under 1 m/s² base acceleration.
With τ = 5 ms, r = ωτ, replace cos ωt by
(cos ωt + r sin ωt + r² exp(−t/τ))/(1+r²) for the exact indication.
Moving the three triggers from 10, 30, 50 ms to 20, 40, 60 ms produces
−3.867594 microstrain, while simultaneous differences vanish.
With 32, 64, 128 and 256 uniform steps the differences are −3.909595,
−3.869384, −3.870316 and −3.868429 microstrain. Errors need not decrease
at every refinement. Keeping only two transverse modes misses the axial
response entirely. These are ideal point samples without noise.

输入基座加速度历程与上文测区、配对参数，线性四面体从静止启动，
位姿相对平移基座，完整响应见 response。模态按分段线性加速度推进；
测区对输出节点之间的应变作线性插值，再滤波、曝光与独立采样。
即使加速度恒定也要加密时间。合成四面体两竖面轴向应变相等，解析式
见上。5 毫秒时间常数下，三次触发从 10、30、50 毫秒延至 20、40、60
毫秒，解析均值差为 −3.867594 微应变，同步差为零。32、64、128、256
步结果如上，误差未逐次单调减小。只保留两个横向模态会完全漏掉轴向
响应。未计噪声或采样孔径。

### Can interpolation change the decision? / 插值误差会改变判断吗？

Run `python -m benchmarks.base_gauge_bounds --steps 128 200 --limit 4e-6`.
For this axial step only, the absolute second derivative of strain is
bounded by 2.5 s⁻². Linear interpolation therefore costs at most
2.5 h²/8 for maximum spacing h in seconds. Both faces see the same
error. Multiply by the integral of the absolute difference of the two
mean filter kernels. Equal time constants make the sign fixed between
successive triggers. At 200 steps the indicated difference is −3.86870
microstrain. The summed individual bounds of 0.15217 leave the 4
microstrain limit unresolved. The joint bound of 0.12136 puts it
within the limit. This covers interpolation only, assuming exact modal
knots, identical strain and known clocks. It excludes roundoff.

仅对上述轴向阶跃，应变二阶导数绝对值不超过 2.5 s⁻²。最大步长为
h 秒时，线性插值误差不超过 2.5 h²/8。两面共用同一误差，再乘两个
均值滤波核之差的绝对值积分。时间常数相等时，相邻触发之间核差不
变号。200 步示值差为 −3.86870 微应变，单表界相加为 0.15217，无法
判定 4 微应变门槛。联合界为 0.12136，可判定未超限。仅计插值，
假设模态节点值精确、应变相同、时钟已知，未计舍入误差。

### Unequal bandwidth and missing modes / 异带宽与模态截断

```sh
python -m benchmarks.base_band --steps 128 --delay-s .001 --tau-s .012
python -m benchmarks.base_band --emit 3 | os-physics --analysis base_gauges - --fields pairs/diagonal/sampled
```

Apply 1 m/s² on each axis of the same synthetic tetrahedron. Measure
along (1,0,1) and (0,1,1), normalized. Each strain is half the sum of
the transverse and axial solutions above with ω² = 4000 and 12000 s⁻²
respectively. These follow from shear and constrained axial stiffnesses
G/6 and (λ+2G)/6 divided by the 20 kg free-node mass. Both transverse
modes are retained together. Only the three-mode case includes axial motion.

Start with both clocks at 10, 30, 50 ms and both lags at 5 ms. Changing
the second lag to 12 ms adds 72.74332 microstrain to its mean relative
to the first. Then delaying its triggers by 1 ms adds −10.36298.
Interaction is this timing effect minus the timing effect at equal lags.
Dropping axial motion changes the final analytic difference by −7.71576
microstrain, compared with −8.40516 before delay. At 128 steps the
full interpolation bound is 0.09262 microstrain. For unequal lags the
two exponentials can cross once between triggers. Split at that zero
before integrating the absolute difference. The clock shift is prescribed,
not inferred. The analytic comparison checks this discrete solid only.

同一合成四面体三个方向各加 1 m/s²，沿归一化的 (1,0,1)、(0,1,1)
读数。应变为横向与轴向解之和的一半，角频率平方分别为 4000 和
12000 s⁻²。保留成对横向模态，第三模态补入轴向响应。初始均在
10、30、50 毫秒触发，时间常数均为 5 毫秒。第二表时间常数改为
12 毫秒，示值差增加 72.74332 微应变，再延迟 1 毫秒则减少
10.36298。交互项比较改变带宽前后的延时效应。截去轴向模态后，
错时与同步解析差分别少算 7.71576 和 8.40516 微应变。相邻触发之间
两指数核至多相交一次，按交点分段积分核差绝对值，128 步全模态
插值界为 0.09262 微应变。时差为指定输入，解析对照仅限该离散体。

### Trigger tolerances / 触发公差

```sh
python -m benchmarks.base_band --emit 3 --offset-s .001 | os-physics --analysis base_gauges - --fields pairs/diagonal/sampled/independent_offset_range
```

For either `solid_gauges` or `base_gauges`, add `sample_offset_s: [-0.001, 0.001]`
to a gauge with `sample_times_s`. The interval must contain zero and keep
every sample in its shutter. One offset shifts all that gauge's triggers
in the common time frame after clock conversion. The shutter and filter
history stay fixed. Each gauge reports the extrema and attaining offsets in
`samples/offset_range`. The pair assumes independent offsets between gauges.
A gauge without bounds stays fixed. Do not use this range as an attainable
interval for a shared clock.

The sampled mean changes slope at shifted knots. Between them its input
is linear, so the filtered mean can turn once where input equals output.
Checking these points gives 41.67448 to 83.06565 microstrain for the
interpolated 128-step example. This excludes modal and interpolation
errors. The CLI pair's `timing_effect` moves the reference onto the sensor
grid for comparison. The benchmark's `timing` moves the sensor while
fixing the reference, so the two decompositions differ for unequal lags.

两种实体读数均可给有采样时刻的测区设置上述偏移区间。区间须含零，
移时后仍在曝光窗内。时钟换算后，同一表所有触发共用一个偏移，
曝光窗和滤波历程固定。单表输出极值与对应偏移，未指定公差的表固定。
两表按独立偏移合成差值范围，共用时钟时端点未必可达。移位后的节点
之间，均值输入为线性，滤波均值至多有一个输入等于输出的转折点。
128 步插值历程得到 41.67448 至 83.06565 微应变，未计模态与插值误差。
命令行 timing_effect 以第二表网格同步第一表，算例 timing 则固定第一表
移动第二表，异带宽时两种分解会有差异。

### One shared trigger clock / 共用触发时钟

```sh
python -m benchmarks.base_band --emit 3 --offset-s .001 | os-physics --analysis base_gauges - --fields pairs/diagonal/sampled/shared_offset_range
```

Put `shared_offset_s` on the pair to slide both trigger trains together.
The interval must include zero and respect both shutters. This is a
separate scenario from the individual tolerances above. With ±1 ms the
range narrows to 62.36288–62.38121 microstrain. The maximum occurs at
+0.61769 ms. Between shifted history knots the derivative of the
difference is a constant plus up to two decaying exponentials. Split
at its possible turning point before finding its roots. This retains
two extrema even if the derivative has equal signs at both endpoints.
The results apply to the interpolated signal, subject to floating point
precision. The clock rate is fixed.

配对参数 shared_offset_s 让两组触发整体同移。区间须含零且不越过任一
曝光窗。与单表公差分别计算，不叠加。共用 ±1 毫秒时，示值差收窄到
62.36288 至 62.38121 微应变，最大值在 +0.61769 毫秒。相邻移位节点
之间，差值导数为常数加至多两项衰减指数。在导数可能转向处拆段求根，
以免端点同号漏掉两个极值。仅针对插值信号，受浮点精度限制，未计钟速变化。

### Stress-free gradient control / 无应力梯度对照

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.solid_compatible --divisions 1 2 3 4`.
The final displacement in metres is 0.02 (xz, yz, (z²−x²−y²)/2) with
coordinates in metres and coefficient in m⁻¹. It satisfies all fixed
components and its symmetric gradient equals the thermal strain. Stress
vanishes. For the centered square of half-width h the in-plane second
and fourth moments are h²/3 and h⁴/5. Compare solved minus analytic
readings with errors after injecting analytic nodal motion, including
midside values for P2. At n=1 P1 interpolation gives the correct top
mean strain but misses mean z by −220 nm. The P1 solve instead errs by
+224.62 nm. P2 represents the field exactly in exact arithmetic. Neither
the small P2 roundoff nor agreement on strain checks a clamped assembly.

运行上述命令，末态位移为 0.02 (xz, yz, (z²−x²−y²)/2)，坐标用 m，
系数用 m⁻¹。各固定分量满足约束，对称梯度等于热应变，故应力为零。
半宽 h 的方形测区中心二阶、四阶矩分别为 h²/3、h⁴/5。比较求解读数
减解析值与注入解析节点位移后的误差，P2 也注入边中点。n=1 时 P1
插值顶面平均应变正确，但 z 均值偏低 220 nm，P1 求解反而偏高
224.62 nm。精确算术下 P2 可表示该场。小舍入误差或单一应变吻合
都不足以验证实际夹持装配。
