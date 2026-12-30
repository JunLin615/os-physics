# Modal correlation / 模态相关性

```sh
python -m os_physics.correlate studies/correlation.json
python -m unittest discover -s tests -p test_correlate.py
```

```python
import json
from os_physics.correlate import correlate
with open("studies/correlation.json") as f:
    report = correlate(**json.load(f))
print(report["observations"]["second"])
```

The [study](../studies/correlation.json) compares a synthetic two-element
cantilever with rounded synthetic mode ratios and illustrative frequency
intervals. The second shape gives MAC ≈ 0.99994, yet the predicted frequency
is 0.438 Hz above the observation, outside its ±0.05 Hz interval. It remains
a candidate under the separate 0.5 Hz model allowance. No experimental data
or acceptance criteria are implied.

* Supply a runnable [frame](frame.md) or [solid_modes](solid_modes.md)
  model with `metadata.source` and sufficient modes. Give its right-handed
  frame name in `metadata.frame` for planar frames or `frame` for solids.
  The outer `source` labels observation provenance. Keep the model, channel
  map and observation source together with results.
* Each channel maps a zero-based node to a sensor position `point_m` and a
  signed unit `direction` in the common frame. Use xy for frames, xyz for
  solids. `tolerance_m` bounds node distance. There is no spatial interpolation.
  Use at least two independent channels. Project translations only, excluding
  frame rotations. Supply real mode amplitudes in consistent units and
  channel gains. Every observed shape names exactly those channels.
* With observed vector a and predicted vector b, MAC = (a·b)²/((a·a)(b·b)).
  It is unchanged by overall sign or scale. A zero projected prediction
  gets null. Each array follows `predicted_Hz` order. `error_Hz` is predicted
  minus observed. `within_uncertainty` compares the absolute error with
  `uncertainty_Hz`, a supplied interval half-width without a probability model.
* Zero-based candidates meet `min_mac` and the sum of observation half-width
  and `model_error_Hz`. Only one unshared candidate with no other predicted
  frequency within `cluster_Hz` receives `unique_candidate`. Multiple, shared
  or clustered candidates remain ambiguous. No candidates means unmatched.
  All limits are study inputs. Include full repeated eigenspaces, because
  their individual shapes depend on the solver basis. This pairwise screen
  cannot identify omitted modes or establish a subspace match. Check
  sensor placement, nodal lines, modal truncation and mesh sensitivity.

示例对比合成悬臂梁的有限元振型和取整后的合成参考振型。二阶 MAC 约 0.99994，
频率偏差 +0.438 Hz 超出观测区间 ±0.05 Hz，在另设的 0.5 Hz 模型容差下仍是候选。
示例未用实测资料，限值由使用者按研究目的给定。

内层模型需指定 `metadata.source`，外层 `source` 标注观测来源。平面模型使用
`metadata.frame`，实体使用 `frame`，须与观测坐标系一致。各通道指定从零开始的
节点编号、传感器位置（米）和有符号单位方向，按距离容差核对。平面取 xy，实体取
xyz，仅投影平移，不插值。至少需要两个独立通道，观测振型逐一按通道名填写，
采用一致单位和增益的实数幅值。

MAC 不受振型整体符号或尺度影响，预测投影为零时返回空值。频差为预测减观测，
`within_uncertainty` 单独核对观测区间半宽，不假定概率分布。候选还需满足 MAC
下限和观测半宽加模型容差的频差限制。索引从零开始。多个候选、共用候选或
`cluster_Hz` 内的密集模态标为歧义，无候选则未匹配。重根振型取决于求解基底，
应保留完整重根空间。逐对筛选无法核实子空间匹配。请检查测点位置、节线、
截断与网格敏感性。

## Repeated modes / 重根子空间

Run `python -m os_physics.correlate studies/shear.json`. Optional named
`subspaces` select equal counts of predicted indices and observed names.
Include all returned neighbours within `cluster_Hz` and request extra modes to
check truncation. Frequency screening stays separate. Fit real translational
channels with equal weight, excluding `holdout`. SVD keeps singular values
above `rank_rtol` times each matrix maximum. Use raw solver projections and
divide each observation by its maximum absolute training amplitude (zero
training columns remain invisible). Rank loss suppresses angles and prediction.
`resolved` means full rank with extra channels. `saturated` means a full
basis spans all training channels and zero angles carry no discrimination.
Ascending principal angles in radians compare spans under basis rotations.
Apply training least squares coefficients unchanged to held channels.
Errors are prediction minus observation in normalized amplitude units.

合成四面体 10.06584 Hz 二重剪切模态，观测基旋转并在 a 注入 z 分量 0.02。
三通道主角为 0 和 atan(0.02/√2) 弧度。仅用 x、y 拟合时通道饱和，角度必为零，
留出 z 的预测减观测仍为 −0.02。观测按各自训练通道最大绝对幅值归一化，
预测沿用求解器尺度，等权实数投影。两侧各按最大奇异值乘 rank_rtol 截断，
秩不足时角度与留出误差为空。指定等量预测序号与观测名，保留 cluster_Hz
内全部邻根，额外求解邻阶排查截断。频率另行检查，满秩不代表实验验证。

### Sensor arrays and noise gain / 阵列与噪声增益

```sh
python benchmarks/modal_array.py
python benchmarks/modal_array.py --emit | os-physics --analysis correlate - --fields subspaces/edge
```

For order=2 solid_modes, channels may refer to original vertices or to
the appended [midpoints](solid_modes.md#quadratic-inertia-and-compliant-roots--二阶惯性与柔性支承).
To average a finite footprint, supply direction and a nonempty taps
array in place of a single node and point_m. Each tap gives node, point_m
and nonnegative weight. Weights must sum to one. Check every location
against tolerance_m and report the largest offset per channel.

For full-rank subspaces with held channels, holdout_transfer maps
training_channels in order to holdout in order. holdout_noise_gain is
the Euclidean norm of each row, giving predicted standard deviation for
independent unit-variance training errors at fixed normalization. It
excludes noise in the held observation. For correlated training errors
use H C Hᵀ with this transfer H and training covariance C.

On the [public geometry](solid_modes.md#public-cantilever-and-mode-identity--公开悬臂与振型辨识),
compare local modes 6–8 to synthetic end translation and twist fields.
Two central three-tap channels leave rank two. Adding the right edge
gives rank three but saturates the training space. The predicted left z
is approximately twice center z minus right z, amplifying independent
noise by 2.236. With all four channels the largest principal angle is
1.18e−5 rad. Rigid end fields are synthetic and do not validate the model.

二阶实体振型可用原顶点或追加边中点。单点也可换成 direction 和非空
taps 列表，每项给 node、point_m 与非负 weight，权重和须为一。逐点
检查坐标，报告每通道最大偏差。满秩留出时 holdout_transfer 按训练
通道和留出通道顺序提供预测矩阵 H。holdout_noise_gain 为各行二范数，
假定固定归一化后训练噪声独立且方差为一，不含留出观测噪声。相关训练
噪声协方差 C 可用 H C Hᵀ 传播。

公开几何配合成端面平动和扭转场，对照本地第 6–8 阶。中心两路三点
阵列秩为二，加右缘后秩为三但饱和。预测左缘 z 约为两倍中心 z 减
右缘 z，独立噪声放大 2.236 倍。四通道最大主角 1.18e−5 rad，非实测。

### Shared measurement errors / 共享测量误差

```sh
python benchmarks/modal_noise.py --emit | os-physics --analysis correlate - --fields subspaces/shared/holdout_error_std,subspaces/independent/holdout_error_std
```

In a subspace group, optional channel_noise specifies channels (all names
in matrix order) and covariance (in squared raw shape units, common to
all observations). Use positive variances and a positive semidefinite
matrix with a positive definite training block. The training block
whitens both subspaces before computing rank, angles and the least
squares prediction. Pairwise MAC and frequency screening stay unchanged.
For prediction matrix H and joint noise factor L, propagate
H L_train − L_held. This includes measurement errors on the held side
and cross-channel covariance, without using held measurements to fit.

holdout_error_covariance and holdout_error_std use **raw** amplitude
units squared and raw amplitude units, respectively. holdout_error
still uses the normalized shapes. To compare errors on the raw scale,
multiply each normalized error by its observation's maximum absolute
training amplitude. Uncertainty in normalization and model mismatch
are excluded. The synthetic array uses 0.01 independent standard
deviation on each channel and a 0.03 common offset on the z channels.
The left prediction error has standard deviation 0.02449, compared with
0.07746 if the same marginal variances are treated as independent.

子空间组可给 channel_noise，以 channels 列全部通道名和矩阵顺序，
covariance 为各观测共用的原始振型幅值协方差。要求正方差、整体半正定、
训练块正定。仅用训练块白化子空间后求秩、主角和最小二乘预测。
逐对 MAC 与频率筛查不变。以联合噪声因子 L 传播 H L训练 − L留出，
包含留出端误差及交叉协方差，不用留出读数拟合。

holdout_error_covariance 和 holdout_error_std 按原始幅值尺度报告。
holdout_error 仍归一化，乘该观测训练通道的最大绝对幅值可还原。
不含归一化本身的不确定度及模型偏差。合成阵列各通道独立标准差 0.01，
各 z 通道另有共同偏移标准差 0.03。左端预测误差标准差 0.02449，
保持各通道方差却忽略相关性时为 0.07746。

### Plan an array before measuring / 测量前比较阵列布局

```sh
python benchmarks/array_layouts.py --emit | os-physics --analysis modal_design - --fields layouts
```

Use `os_physics.modal_design.solve(**study)` with a solid_modes model,
a common frame, source, channels and tolerance_m as above. layouts names
subsets of channels. noise_m2 gives channels and covariance as above in
physical displacement units squared. target lists zero-based modes.
Include every returned neighbor within cluster_Hz and compute extra
modes to check the upper gap. upper_neighbor_returned flags that coverage.
Target rank uses singular values above rank_rtol times the largest after
whitening each layout. Deficient layouts report null gains.

Assume a simultaneous displacement snapshot. In whitened coordinates,
let A and B collect the target and other returned mode columns. Least
squares noise RMS is the Frobenius norm of A⁺ and worst directional
standard deviation its spectral norm, both in m √kg for the mass-normalized
basis. leakage_gain is the spectral norm of A⁺B and per_mode_leakage_gain
lists its column norms in other order. A gain above one permits a unit
norm of omitted modal amplitudes to produce a larger false target
amplitude. No bound covers uncomputed modes. The scores exclude temporal
filtering, response priors and uncertain mode shapes.

On the public cantilever geometry, select modes 6–8 of nine. Assume 1 nm
independent noise and 2 nm shared z noise. Four end sensors give noise
RMS 1.338e−10 m √kg and leakage gain 2.004. Adding four middle sensors
gives 7.850e−11 and 1.845. Even this layout passes substantial unwanted
motion into the fit. These are design assumptions without measured data.

modal_design 使用 solid_modes、公共坐标系、来源和上述传感器格式。
layouts 指定各组通道，noise_m2 给通道顺序及位移协方差 m²。target
用零基序号，须含 cluster_Hz 内已返回邻根。增加额外模态核对上界。
按各布局白化后以 rank_rtol 相对最大奇异值判秩，缺秩时增益为空。

假设同时采样。白化后目标和其余已算模态的观测矩阵为 A、B。A⁺ 的
弗罗贝尼乌斯范数和谱范数分别给幅值噪声均方根和最差方向标准差，
单位 m √kg。A⁺B 谱范数表示其他模态泄漏的最大增益，列范数按 other
排列。未计算模态、时间滤波和振型不确定性不在内。公开几何选九阶中
第 6–8 阶，独立噪声 1 nm，z 共享噪声 2 nm。四个端部通道的噪声均方根
为 1.338e−10 m √kg，泄漏增益 2.004，增加四个中部通道后为 7.850e−11
与 1.845。仍有明显泄漏，未实测。

### Timing a free decay / 自由衰减测量时序

```sh
python benchmarks/ringdown_layout.py
python benchmarks/ringdown_layout.py --emit | os-physics --analysis modal_design - --fields layouts/tip,layouts/center
```

Optional ringdown in modal_design takes ordered, nonoverlapping windows_s
in seconds from release, and a common damping_ratio ζ in [0,1).
Average the exact free response over each rectangular exposure. For
each mode with undamped angular frequency ω estimate both initial q
and v/ω, in m √kg. The contribution is exp(−ζωt) times
[q cos(βωt) + (ζq + v/ω) sin(βωt)/β], β=√(1−ζ²).
Noise covariance applies to each window average. Errors between windows
are independent by default. The leakage metric includes both coordinates
of every other returned mode. Frequencies, damping and clocks are known.
There is no forcing after release.

For the previous example use 16 exposures, ζ=0.01 and 16 ms between
starts. Lengthening each exposure from 1 ms to 1/69 s keeps the end
array rank at six while its noise RMS rises from 1.041e−10 to 1.033e−8
m √kg and leakage gain from 0.916 to 90.5. The longer exposure nearly
cancels the desired motion. Noise per window was held fixed.

modal_design 的 ringdown 可给释放后有序不重叠的 windows_s 和公共
阻尼比 damping_ratio。各矩形曝光按上式精确平均，估计每阶初始 q 及
v/ω。窗口内按给定平均读数协方差计噪声，窗口之间默认独立。泄漏同时覆盖
其他已算模态的两个坐标。假定频率、阻尼及时间已知，释放后无外激励。
合成例 16 窗、阻尼比 0.01、间隔 16 ms。在每窗噪声不变时曝光由
1 ms 加长至 1/69 s，端面阵列仍为秩六，但接近整周期相消，噪声均方根
从 1.041e−10 升至 1.033e−8 m √kg，泄漏增益从 0.916 升至 90.5。

### Reconstruct displacement / 位移重建

```sh
python benchmarks/sensor_reconstruction.py --emit | os-physics --analysis modal_design - --fields layouts/pair/fit
```

For modal_design, readings_m maps channel names to displacement lists,
one value per window or one for a snapshot. Supply all training channels
in every requested layout. Extra readings are held for comparison.
Full-rank fits give initial_m_sqrt_kg in target order, with coordinate
order given by coordinates. covariance_m2_kg uses the flattened order,
mode first. Modal signs and bases within a repeated cluster are arbitrary.
Compare predicted_m on physical channels instead. prediction_std_m
propagates training noise alone. If readings exist, error_m is prediction
minus reading and error_std_m includes same-window noise correlation with
that channel. Each fit gives whitened_residual_squared and residual
degrees_of_freedom. A rank-deficient fit is null. No omitted modal
energy, systematic offset or model uncertainty is included in noise.

The synthetic two-axis free decay is generated independently by a matrix
exponential. Inject +1 and −2 nm offsets in training x and y. With an
assumed independent 1 nm standard deviation the whitened residual squared
is 34.64 for 12 degrees of freedom. The (x+y)/√2 held channel has up to
0.399 nm absolute error. The (x−y)/√2 channel is predicted without
supplying readings. Offsets are deterministic here.

readings_m 按通道给位移列表，每窗一个值，静态快照给一个。所有布局的
训练通道均须提供，额外读数留作比对。满秩时初始幅值按目标模态、再按
坐标排列，协方差按相同顺序展平。重根基底与振型符号不唯一，应优先
比较物理通道。prediction_std_m 只计训练噪声。有读数时另给预测减读数
及其标准差，含同窗相关项。缺秩时 fit 为空。未计漏模、系统偏移或模型
不确定性。合成双轴自由衰减由矩阵指数独立生成，训练 x、y 加 +1、−2 nm
固定偏移。假定独立标准差 1 nm，12 个剩余自由度的白化残差平方和 34.64，
留出的和通道最大误差 0.399 nm，差通道未提供读数仍可重建。

### Calibrated CSV traces / 传感器 CSV 标定与曝光

```sh
python benchmarks/sensor_csv.py
python benchmarks/sensor_csv.py --emit | os-physics --analysis modal_design - --fields sensor_logs/y,layouts/pair/fit/channels/sum
```

Use sensor_logs in place of readings_m with ringdown. Each channel needs
its own source label, inline csv_text, time_column, value_column, raw_unit
and four calibration values. Use a comma-separated header and increasing
finite timestamps. Set t = tick × seconds_per_tick + clock_offset_s in
seconds since release and displacement = (raw − zero_raw) × m_per_unit
in metres along the declared sensor direction. A negative gain reverses
polarity. For local files build csv_text with Path.read_text. Include
only shareable traces when saving or sharing projects.

Each log must cover every window. Supply max_gap_s to refuse interpolation
across larger sample intervals touching a window interior. Output includes
coverage_s, window_max_gap_s and the exact averages of the piecewise linear
recording. The same conversion is available via
`os_physics.sensor_log.reduce_logs(windows_s, logs)`. The modal fit uses
continuous window averages. Input noise_m2 applies after averaging. Clock,
gain and interpolation errors and cross-window correlations from shared
samples are excluded from it.

The example uses a 0.3 ms timestamp offset and reversed polarity on y.
With 2, 1 and 0.5 ms sample spacing the maximum error of the unmeasured
(x+y)/√2 trace is 4.188, 1.047 and 0.262 nm against independent continuous
matrix-exponential averages. Synthetic, noiseless calibration example.

ringdown 可用 sensor_logs 替代 readings_m。每通道给来源、内嵌 CSV、
时间列名、读数列名、原始单位和四个校准参数。逗号分隔，时间严格递增，
按上式转换到释放起点的秒数及沿声明方向的米数，负增益可校正反极性。
每个日志须覆盖所有曝光。可给 max_gap_s，拒绝窗内跨过更大采样间隔
的插值。输出覆盖、各窗最大采样间隔与分段线性记录的精确平均。模型
仍按连续运动求平均，noise_m2 是平均后的噪声，不含时钟、增益、插值
误差及共享采样造成的跨窗相关。合成 y 通道加 0.3 ms 时间偏移并反极性。
采样间隔为 2、1、0.5 ms 时，未测和通道相对独立矩阵指数连续平均的
最大误差分别为 4.188、1.047、0.262 nm。无实测。

### Acquisition uncertainty / 采集不确定度

```sh
python benchmarks/log_uncertainty.py --emit | os-physics --analysis modal_design - --fields layouts/pair/fit/channels/sum
```

Optionally put uncertainty in a sensor log. Supply any nonempty subset
of sample_std_raw (independent sample errors), zero_std_raw,
relative_gain_std (fractional scale change) and clock_std_s (one timing
offset). Each of the last three applies to the entire channel. Assume
independence across sources and sensors and from baseline noise_m2.
Avoid counting acquisition noise twice. The estimator still weights by
noise_m2 alone. Use small uncertainties and ensure extra coverage for
possible timing shifts.

For each trace, integrate linear sample basis functions to form W.
With gain g, zero and sample errors enter through −g and g W. Fractional
gain scales the window means. A positive clock shift moves a sample
later, so the derivative of an average on [a,b] is (z(a)−z(b))/(b−a).
Return the first-order window covariance_m2, including shared samples
and common calibration. This allocates a dense matrix per uncertain
trace. log_covariance_m2_kg adds to nominal initial covariance.
combined_prediction_std_m and combined_error_std_m include both sources
and account for a sensor's own use in training. Goodness of fit and
layout noise scores use only baseline weights. The synthetic example's
first sum-channel prediction SD increases from 0.515 to 3.634 nm.

每份日志可给 uncertainty，含独立逐样本误差 sample_std_raw 和整条
记录共用的零位、相对增益与时钟标准差 zero_std_raw、relative_gain_std、
clock_std_s。各误差源、各传感器与基础 noise_m2 互相独立，避免重复
计入。拟合权重仍按基础噪声。假定小扰动，时间覆盖需留余量。分段
线性基函数的积分保留共享采样相关性。正时钟偏移使样本推迟，平均
值导数为首末位移差除以时长。每条有不确定度的记录输出稠密一阶
窗口协方差，初态另给附加协方差，合并预测和残差标准差含训练复用
相关项。合成首窗和通道预测标准差从 0.515 增至 3.634 nm，未实测。

### Temporal correlation / 跨窗相关

`python benchmarks/window_noise.py --emit | os-physics --analysis modal_design - --fields layouts/pair/fit/whitened_residual_squared`

With ringdown, optionally supply a top-level window_correlation R in
window order. It must be symmetric positive definite with unit diagonal.
For window averages assume Cov(yᵢ,yⱼ) = Rᵢⱼ noise_m2.covariance.
Whiten time and training channels separately for observability, leakage
and fitting. Predictions use the original windows. Prediction-minus-reading
variance includes cross-window training correlations, even at held-out
channels. Additional log uncertainty still propagates at fixed weights.
This assumes separability across channels and windows and a known dense R.
On the synthetic biased shear pair, assuming Rᵢⱼ = 0.8^|i−j| lowers the
whitened residual squared from 34.64 to 8.76 without removing the offsets.

自由衰减可在顶层按窗口顺序给对称正定、单位对角的 window_correlation。
假定各窗平均读数间协方差等于对应相关系数乘 noise_m2.covariance，
时间与通道可分离。设计和拟合分别对白化后的时间与测点计算，按原窗口
预测，训练及留出误差保留跨窗相关。日志附加误差仍在固定权重下传播。
合成双轴例相邻相关系数设为 0.8，随间隔指数递减，白化残差平方和
从 34.64 降至 8.76。偏置仍在，相关矩阵须另行确定。

### Unknown zero and drift / 未知零位和漂移

`python benchmarks/sensor_baseline.py --emit | os-physics --analysis modal_design - --fields layouts/pair/fit/channels/x/drift_m_s`

Optional fit_baseline in a ringdown study fits one independent constant
per training channel ("constant") or also a linear drift ("linear").
For a rectangular average the linear term uses the window midpoint from
release. Project these whitened time columns out before computing rank,
noise, leakage and motion. Rank threshold uses the largest singular value
before projection to reject roundoff in a fully confounded design.
Each nuisance coefficient consumes one residual degree of freedom.
Training channels report zero_at_release_m and, when fitted, drift_m_s.
predicted_m always describes physical motion. error_m compares this
prediction with raw readings, retaining the negative baseline. Reported
standard deviations cover stochastic readout errors, excluding offset
uncertainty as an extra random source. No held-out baseline is fitted.

自由衰减中可给 fit_baseline，每个训练通道分别估计零位（constant）或
零位加线性漂移（linear）。矩形窗用中点时间。白化后先投影消去这些列，
再估计模态，秩阈值参考投影前最大奇异值，防止全混淆时把舍入误差
当成信号。每个额外参数消耗一个残差自由度。predicted_m 只含运动，
error_m 仍与原读数比较，保留负的基线项。标准差仅计随机误差，不另加
零位随机源。留出通道不拟合基线。合成例恢复 x 通道 1 nm 零位及
400 nm/s 漂移，和通道留出峰值误差从 3.15 nm 降至舍入量级，初态噪声
均方根从 4.79 增至 6.13 nm √kg。只覆盖指定趋势模型。

### Parameter mismatch / 频率和阻尼偏差

`python benchmarks/ringdown_bias.py --emit | os-physics --analysis modal_design - --fields layouts/tip/parameter_bias/stiffer/initial_bias_gain`

Optional named parameter_cases each specify a positive common frequency_scale
and a replacement damping_ratio for true target motion. Keep shapes, mass,
physical initial position and velocity fixed. The estimator remains nominal.
For its weighted inverse G and change ΔA in the whitened training matrix
(after baseline projection), initial_bias_gain is the spectral norm of GΔA.
For each physical channel with nominal response H, peak_error_per_sqrt_kg
is the largest row norm of HGΔA − ΔH. Multiply by the norm of the initial
state [q,v/ω_nominal] in m √kg for the worst absolute error in metres.
Each channel can have a different worst state. Rank-deficient layouts return
null. These are discrete scenarios on target modes alone, excluding stochastic
noise and omitted modes. They do not estimate parameter probabilities.

自由衰减可给多组 parameter_cases，指定全部目标频率的正倍率和实际阻尼比。
固定振型、质量和初始位移及速度，用标称估计器处理偏差后的信号。初态
误差增益为最坏范数比。各通道峰值系数乘标称初态范数（m √kg）给出该
通道最坏位移误差（m），最坏方向可不同。二阶悬臂面片合成例频率高
1% 时，两中心通道初态误差增益 30.20，四端部通道 0.376。秩不足返回
空值。仅指定情形内的目标模态，不合并随机噪声和漏模，未赋予概率。

### Known single-channel loss / 已知单通道失效

`python benchmarks/layout_loss.py --emit | os-physics --analysis modal_design - --fields redundancy/best`

Optional redundancy enumerates count-element subsets of candidates.
max_layouts limits the number of intact combinations. Each unique reduced
set is evaluated once with its own training covariance. Require positive
definite training covariance for all sets. Only layouts retaining full
rank intact and after any one known channel loss compete. Minimize the
largest initial-state noise standard deviation over these cases, keeping
the first exact tie in candidate order. best is null when none qualify.
leakage_gain and optional scenario bias are diagnostics outside this
objective. No candidate readings are needed beyond those used by named
layouts. This does not detect faulty readings or cover multiple losses.

redundancy 从 candidates 中选 count 个通道，max_layouts 限制完整组合数。
每个不同的失效后子集只评价一次，须有正定训练协方差。只保留完整及
任一已知单路缺失时都满秩的组合，按最坏初态噪声标准差最小选择，
完全并列时取候选顺序中首个，无可行解则 best 为空。仅命名拟合需要
相应读数。未处理失效检测和多路同时失效。合成二阶悬臂 8 选 4 共
70 种布置，含删路共计算 126 个不同集合。选出 y、right、left、mid_y。
失去 left 后最坏标准差约 1.15 nm √kg。失去 right 时漏模增益达 23.84，
应另行核查，优化目标未计漏模及参数偏差。

### Joint error under loss / 失效后的联合误差

```sh
python benchmarks/layout_loss.py --joint 4
python benchmarks/layout_loss.py --joint 5 --emit | os-physics --analysis modal_design - --fields redundancy
```

Set omitted_ratio = r ≥ 0 for a shared initial state budget. For target
state x and omitted state r y assume ‖x‖² + ‖y‖² ≤ B², in nominal
coordinates (B in m √kg). The largest target error is B times joint_gain,
the spectral norm of [G ΔA, r G A_other,true]. G is the nominal estimator.
Use the same whitening and baseline projection throughout. Each parameter
case now also shifts all returned omitted modes for this joint calculation.
The layout reports the maximum across those cases and nominal leakage.
This ellipsoid gives no bound for modes outside the model or independently
saturated budgets. Noise remains separate.

Optional redundancy.max_joint_gain constrains intact and every known single
loss before minimizing noise. With illustrative r=0.1 and limit 0.5 all
70 four-sensor layouts fail despite full rank. One of 56 five-sensor
layouts passes, with worst gain 0.3941 after losing right.

设 omitted_ratio = r ≥ 0。以标称初态坐标给目标 x、遗漏模态 r y 共同预算
‖x‖² + ‖y‖² ≤ B²，B 单位 m √kg。初态最大误差为 B 乘 joint_gain。
用标称估计器，对目标和遗漏模态同时变频和改变阻尼，取各情形和标称
漏模中的最大增益。不含未返回模态、各自独立用满的预算和随机噪声。
可设 redundancy.max_joint_gain 限制完整及每种单路缺失，再最小化噪声。
合成例取 r=0.1、上限 0.5。四通道 70 种虽满秩却全部超限，五通道
56 种有一种满足，失去 right 时最坏增益 0.3941。

### Sampling a resonance band / 共振频段采样

```sh
python benchmarks/ringdown_sampling.py
python benchmarks/ringdown_sampling.py --emit 4 | os-physics --analysis modal_design - --fields frequency_Hz,redundancy/within_joint_limit
```

For a ringdown parameter case, sample_times_s models a common grid of
ideal point samples from release onward, strictly increasing and covering
all windows. Average its linear interpolant exactly like a CSV recording.
The estimator assumes continuous exposure. Evaluate peak channel error
against true continuous means. Joint error includes this sampling effect
on omitted modes. Cases are hypothetical and independent of any imported
readings. No analog filtering, jitter or pre-release motion is assumed.

For the synthetic 68.84–69.22 Hz cluster, even with unchanged parameters
the tip layout's initial bias gain is 0.201, 0.253, 0.148, 0.0625 and
0.0158 at 16, 8, 4, 2 and 1 ms sample spacing. The first two rates
are below twice the cluster frequency. Their apparent three feasible
five-channel layouts fall to one on refinement. Attenuation and phase
can also reduce leakage. Check the full returned band (here up to
114.22 Hz), grid alignment, rate and exposure before choosing a layout.

在 parameter_cases 中可给 sample_times_s，从释放起非负严格递增，
覆盖全部窗口，所有通道同时理想点采样。按 CSV 的分段线性插值取平均，
估计器仍按连续曝光拟合，通道峰值误差与真实连续均值比较。联合误差计入
漏模的采样偏差。这是独立于导入读数的假设工况，未计模拟滤波、抖动和
释放前运动。合成约 69 Hz 模态群即使参数无偏，16、8、4、2、1 ms
采样间隔下端面四通道初态偏差增益分别为 0.201、0.253、0.148、0.0625、
0.0158。前两组采样率低于模态群频率两倍，五通道可行解看似有三种，
加密后只剩一种。衰减和相位也可能削弱漏模。需检查全部返回频段
（此例至 114.22 Hz）、采样相位、采样率和曝光时间。

### Analog front end / 模拟前端

`python benchmarks/ringdown_sampling.py --emit 1 --lowpass 100 | os-physics --analysis modal_design - --fields layouts/tip/parameter_bias/unchanged,redundancy/within_joint_limit`

A sampled parameter case can set lowpass_Hz to a positive −3 dB frequency.
All channels share a first-order displacement filter before sampling.
For input exp(pt), rate a = 2π lowpass_Hz and output initially equal
to the release displacement, the output is
(a exp(pt) + p exp(−at))/(a + p). Keep the transient even when the
mechanical velocity is nonzero at release. The nominal estimator still
assumes continuous unfiltered averages. With the synthetic cluster and
1 ms spacing, 100 Hz cutoff raises the tip initial bias gain from 0.0158
to 0.5703 with unchanged mechanics. None of the five-channel layouts
passes the joint limit. No electronics noise model or stopband guarantee.

采样工况可给正的 lowpass_Hz（−3 dB 频率）。所有通道在采样前经过
同一一阶位移低通，初值等于释放时位移。保留起始瞬态，估计器仍按
未滤波连续均值计算。合成模态群在 1 ms 采样间隔、力学参数不变时，
100 Hz 截止使端面初态偏差增益从 0.0158 升至 0.5703，五通道方案无一
通过联合门槛。未模拟电子噪声，不能据此保证阻带抑制。

### Channel timing offsets / 通道采样偏差

`python benchmarks/ringdown_sampling.py --emit 1 --lowpass 400 --right-ms .5 | os-physics --analysis modal_design - --fields redundancy/best/channels,redundancy/within_joint_limit`

A sampled parameter case may give sample_skew_s by channel. Actual
sample time equals sample_times_s plus that channel's offset, zero by
default. Actual times must remain nonnegative. Evaluate filtered motion
at actual times, then interpolate on the original timestamps as if the
error were unknown. This models a residual bias after calibration.
It does not correct CSV clocks. Channel covariance acts on the resulting
measurements. The joint limit includes shifted omitted modes.

With 1 ms spacing and a 400 Hz pole, delaying right by 0.5 ms reduces
the feasible five-channel count from three to one. The surviving layout
omits right. These are fixed offsets over the record, excluding drift
and random timing jitter.

采样工况可按通道给 sample_skew_s，实际采样时间为时间戳加偏差，未列通道
偏差为零。实际时刻须非负。按实际时间取滤波后位移，再按原时间戳插值，
模拟校准后仍未识别的偏差。此项不校正 CSV 时钟。先按通道生成响应再
处理通道协方差，遗漏模态也受偏差影响。1 ms 间隔、400 Hz 截止时，
right 晚采 0.5 ms 使五通道可行数从三降至一，剩余方案避开了 right。
只计整段固定偏移，未计漂移和随机抖动。

### Clock drift and electronics / 时漂和电子噪声

```sh
python benchmarks/clock_noise.py
python benchmarks/clock_noise.py --emit -500 4 | os-physics --analysis modal_design - --fields redundancy/best
```

For each sampled scenario, sample_drift_ppm by channel changes the actual
time to (1 + ppm × 10⁻⁶) t + skew, relative to release. Timestamps used
for interpolation stay fixed. Optional sample_std_m gives independent,
zero-mean displacement noise per ADC sample after the analog filter.
Unlisted channels default to zero drift and zero additional noise. For
interpolation matrix W, a channel contributes σ² W Wᵀ to window covariance,
including shared samples. Propagate at the nominal estimator weights.
Avoid double counting this noise in noise_m2. These hypothetical errors
do not modify imported logs or use their additional uncertainty.

Set top-level state_budget_m_sqrt_kg = B with omitted_ratio to rank by
worst initial-state RMS error. For each case sum the squares of B times
joint_gain, noise_rms_m_sqrt_kg and adc_rms_m_sqrt_kg, then take the
square root. Include nominal leakage with base noise. Minimize the maximum
over scenarios, intact and all single losses after any joint gain filter.
Without B the original worst directional noise objective remains in use.
RMS is an expectation over additive noise, not a confidence limit.

For the synthetic 1 ms, 400 Hz study with B = 1 nm √kg, the worst RMS
goes from 0.303 to 0.369 nm √kg with −500 ppm and 4 nm sample noise
on right. At 10 nm the optimum excludes right. The assumed drift is
constant and the ADC noise white. No stochastic timing jitter is modeled.

采样工况可按通道给 sample_drift_ppm，实际时间为 (1 + ppm × 10⁻⁶) t
加固定偏移，时间原点为释放时刻。sample_std_m 为模拟滤波后各采样点
独立零均值位移噪声的标准差，未列通道两项均默认零。按原时间戳插值，
保留相邻窗口共用样点产生的协方差，权重固定。避免与 noise_m2 重复。
不改变导入日志，也不合并日志的附加不确定度。

顶层同时给 omitted_ratio 与 state_budget_m_sqrt_kg = B 时，按最坏初态
均方根误差选型。各工况的 B 乘联合增益、基础噪声均方根和采样噪声均方根
平方和开根，计入标称情形、完整配置和任意单路失效。未给 B 仍按原最坏
方向噪声选择。均方根不表示置信上限。合成 1 ms、400 Hz、B 为 1 nm √kg
时，right 加 −500 ppm 和 4 nm 采样噪声使最坏值从 0.303 升至
0.369 nm √kg。10 nm 时最优方案避开 right。只计恒定速率误差和白噪声，
不含随机时钟抖动。

### Shared and local jitter / 共用与独立采样抖动

```sh
python benchmarks/exposure_jitter.py
python benchmarks/exposure_jitter.py --emit 4 0 350 | os-physics --analysis modal_design - --fields redundancy
```

For sampled parameter cases with omitted_ratio, specify nonnegative
shared_jitter_s and/or channel_jitter_s (a map by channel). At every
recorded tick, add a common random sign times the shared amplitude and
a separate random sign times each local amplitude to actual sample times.
Signs are equiprobable, independent across ticks and independent of ADC
noise. Keep timestamps and exposure endpoints fixed. Every realization
must preserve nonnegative, increasing sample times. This discrete model
does not cover Gaussian jitter, correlated drift or random exposure edges.

Evaluate all four sign pairs for each channel after analog filtering.
Expand in the mean, shared sign, local sign and their product. Combine
shared effects across channels before squaring, keeping shared samples
across windows. For random initial error map D acting on the budget
coordinates, joint_gain² is the largest eigenvalue of E[DᵀD]. It enters
both loss filtering and budgeted RMS. mean_joint_gain and jitter_gain
separately use E[D] and D − E[D]. Their maximizing directions can differ.
Channel peaks and initial_bias_gain describe the mean response only.

Synthetic 1 ms sample spacing, 400 Hz pole, −500 ppm and 4 nm sample
noise on right, joint limit 0.30, five of eight channels. With 350 µs
shared jitter, 1 ms exposure admits one layout. Independent jitter of
the same amplitude admits none. At 4 ms both admit one with worst RMS
0.362 and 0.369 nm √kg respectively. At 8 ms even the jitter-free case fails.

采样工况给 omitted_ratio，并可给非负共用幅度 shared_jitter_s、按通道给
channel_jitter_s。每个采样时刻在实际时间上叠加等概率正负偏移，一项
各路共用，一项各路独立。各时刻相互独立，与电子噪声独立。记录时间戳
和曝光边界固定，所有组合均须使实际采样时刻非负且严格递增。限双点分布，
不覆盖高斯或有色抖动及随机曝光边界。

对每路四种符号组合逐一求滤波后响应，展开为均值、共用项、独立项及乘积项。
跨通道先合并共用项再平方，保留窗口间共用样点。预算坐标上的随机初态误差
矩阵为 D，joint_gain 的平方为 E[DᵀD] 最大特征值，参与失效筛选和均方根
计算。均值和波动分项可能对应不同最坏方向。通道峰值与 initial_bias_gain
只计均值。合成例 1 ms 采样间隔、400 Hz 低通、right 为 −500 ppm 和 4 nm
采样噪声，联合上限 0.30。八选五、曝光 1 ms、350 µs 共用抖动时有一种
可行，同幅独立抖动时无解。曝光 4 ms 时各有一种，最坏均方根分别
0.362、0.369 nm √kg。8 ms 时即使无抖动也不可行。

### Clock correlation and exposure timing / 时钟相关性与曝光边界

```sh
python benchmarks/clock_memory.py
python benchmarks/clock_memory.py --emit .5 50 | os-physics --analysis modal_design - --fields redundancy
```

Set a sampled case's jitter_correlation = ρ in [−1,1] for stationary
symmetric sign chains. At each recorded tick, each sign independently
stays the same with probability (1+ρ)/2. Shared and local chains are
mutually independent. At lag d their correlations are ρᵈ, and a product
of shared and local signs has correlation ρ²ᵈ. Count all recorded ticks,
including those skipped between windows. This describes correlation per
sample even on uneven grids. The default ρ=0 recovers independent ticks.

In the same parameter case, optional exposure_windows_s replaces the
actual integration boundaries in recorded seconds. Preserve the count
and order of nominal windows. The estimator keeps nominal times. Peak
channel bias compares with continuous motion averaged over the specified
actual windows. For sampled cases use those boundaries on the interpolant
with the same timestamp convention as before. These boundaries are fixed
within each scenario. Explore simultaneous sample clock and exposure
errors by varying both inputs. Unknown fitted baselines still use nominal
midpoints. No extra physical drift of the displacement baseline is injected.

In the previous synthetic 4 ms study with independent 350 µs per-channel
jitter, changing ρ from 0 to 0.5 eliminates the sole feasible layout.
Delaying both exposure edges 50 µs restores it at ρ=0.5 (0.369 nm √kg
worst RMS). At ρ=0.9 neither timing passes. The nominal estimator is
unchanged throughout. A shift can partly cancel other errors.

采样工况给 jitter_correlation = ρ（−1 至 1）。共用与各路独立符号均为
对称平稳马尔可夫链，每拍以 (1+ρ)/2 概率保持上次符号，链间独立。
间隔 d 拍的相关系数为 ρᵈ，共用项和独立项乘积的相关系数为 ρ²ᵈ。
按记录拍数计，保留窗口间跳过的采样点，默认 ρ=0。

同一工况可用 exposure_windows_s 指定实际积分边界，单位为记录时钟秒，
窗口数量与顺序不变。拟合仍用标称时刻，峰值偏差对照实际窗口内的连续
运动均值。对采样信号则按实际窗口积分插值曲线。边界在各工况内固定，
可与采样误差同时改变。拟合基线仍用标称中点，未额外注入位移零点漂移。
上述合成例曝光 4 ms、各路独立 350 µs 抖动时，ρ 从 0 变成 0.5 后
唯一可行方案消失。两边界同推迟 50 µs，ρ=0.5 时又有一种可行，最坏
均方根 0.369 nm √kg。ρ=0.9 时两种时序均不可行。时移可能抵消其他误差。

### One trigger for samples and exposures / 采样与曝光共用触发

```sh
python benchmarks/shared_trigger.py
python benchmarks/shared_trigger.py --emit 100 -100 | os-physics --analysis modal_design - --fields redundancy/best
```

In a sampled parameter case with omitted_ratio, give trigger_s with signed
offsets sample, open and close in seconds. Draw one equiprobable ± sign
for the entire record, independently of clock jitter and electronics.
Add the signed sample shift to all actual sample times. Add the signed
open and close shifts to all integration boundaries on the timestamp grid.
For example a positive sample and negative open move in opposite directions.
Both cases must preserve ordering, coverage and nonnegative times. The
nominal estimator stays fixed.

Condition on each sign, recompute exposure weights, ADC variance and
clock moments, and average the two second moments before maximizing
over the initial state. trigger_gain is the norm of half the difference
between conditional mean error maps. jitter_gain includes that component
and the within-trigger clock variance. A trigger acts across the full
record. It does not renew at individual windows.

Repeat the 4 ms, ρ=0.5, 50 µs delayed example with sampling starting at
0.5 ms. No trigger perturbation leaves one feasible layout. A ±100 µs
sample offset alone or moving both edges in the same direction by that
amount leaves none. Opposite edge shifts restore one with worst RMS
0.3693 nm √kg. This cancellation is specific to the synthetic inputs.

采样工况给 omitted_ratio 和 trigger_s，内含以秒为单位的有符号 sample、
open、close。整段记录共用一个等概率正负号，独立于逐拍抖动与电子噪声。
分别平移实际采样时间和记录时钟上的两个曝光边界，各种组合都须保持
时间非负、顺序和覆盖范围。标称估计器固定。按触发符号分别重算积分权重、
电子噪声和时钟矩，先平均二阶矩再对初态取最坏值。trigger_gain 为两个
条件均值误差矩阵半差的范数。jitter_gain 包含触发和逐拍时钟波动。

沿用 4 ms、ρ=0.5、曝光延迟 50 µs 的合成例，采样从 0.5 ms 开始。
不加触发偏差有一种可行，采样偏移 ±100 µs 时，边界固定或两边界同向
等幅移动均无解。两边界相对采样反向等幅移动则恢复一种，最坏均方根
0.3693 nm √kg。抵消只适用于当前假设，未覆盖逐窗更新触发的情形。

### Very small channel contrasts / 极小通道差分

For nearly singular correlation matrices (smallest eigenvalue at most
√ε times the largest), training and propagation use one training-first
LDL factorization. Compute pivots on the exact symmetric average of
represented entries, then round square roots and factors. This can be
expensive for large arrays. An indefinite represented covariance is
rejected even if its negative pivot is small. Duplicate held channels
are allowed when the training block is positive definite.

For two channels with independent variance 10⁻¹⁸ m² and common variance
(0.05 m)², subtract the stored off-diagonal from the diagonal. The result
is about 0.86736 × 10⁻¹⁸ m². Factorization cannot recover variance lost
when forming the input. Subsequent solves and rank checks still use
floating point.

相关阵最小特征值不超过最大值的 √ε 倍时，训练与传播共用按训练通道
优先排序的 LDL 分解。按已表示条目的对称平均值精确计算主元，再舍入
平方根与因子，大阵列成本较高。拒绝负主元，即使其很小。训练块正定时
允许重复的留出通道。两通道独立方差 10⁻¹⁸ m²、共模方差 (0.05 m)²，
存储后对角减非对角仅约 0.86736 × 10⁻¹⁸ m²。分解无法恢复输入时的
损失，后续求解与秩判断仍受浮点影响。

### Ringdown residuals / 振铃残差

With two independent shear directions and two nondegenerate windows, four
state components interpolate four training readings. A parallel holdout
shares all but one spacing of the 0.05² m² noise variance with x. Its
prediction-minus-reading SD is √(2 spacing(0.05²)) m, about 0.931 nm,
even at window correlation 0.8. Subtracting rounded variances gave
1.317 nm on NumPy 2.6.0. For cancellation-prone rows the fit now
subtracts responses to the same channel and time innovations before
squaring. The switch at √machine epsilon times the sum of variances
changes the evaluation method only. Each such row revisits all windows.
SVD and whitening errors remain. Synthetic check from checkout
`PYTHONPATH=.:tests python -m unittest test_ring_contrast`.

两剪切方向、两非退化窗口下四个状态量恰好插值四个训练读数。
平行留出测点与 x 的协方差比 0.05² m² 方差小一个浮点间距。
即使窗间相关系数为 0.8，差值标准差也应约为 0.931 nm，原算法在
NumPy 2.6.0 下得到 1.317 nm。差方差不超过方差和乘机器精度平方根时，
逐行回看全部窗口，把相同通道和时间噪声的响应先相减再平方。
仅切换算法，未改判据。仍有白化与奇异值分解误差。上述为合成对照。

### Acquisition contrasts / 采集误差差分

For `sensor_logs`, the fit keeps sparse per-channel maps from independent
samples, zero, gain and clock errors to window readings. When the combined
residual variance is small relative to log terms, it subtracts the measured
window from the prediction weights before applying those maps. This costs
an extra sparse product per contributing channel and affected window.
The estimator remains fixed and the clock model is first order.
`PYTHONPATH=.:tests python -m unittest test_acquisition_contrast` exercises
a synthetic 50 mm zero uncertainty and two interpolated windows at
correlation 0.9. Direct variance subtraction left 0.931 nm instead of zero
for x on NumPy 2.6.0. An independent holdout still adds its own error.

CSV 拟合保留各通道独立采样、零位、增益和时钟误差到各窗读数的稀疏映射。
合成残差方差相对采集项很小时，先从预测权重中扣除当窗观测，再逐通道
施加映射。每个受影响窗口对每个相关通道增加一次稀疏乘法。估计器固定，
时钟为一阶近似。合成压力测试取 50 mm 零位不确定度、两窗相关系数 0.9。
原方差相减在 NumPy 2.6.0 下给本应抵消的 x 留下 0.931 nm。
独立留出通道仍计入自身观测误差。

### Conditioning of window noise / 时间窗噪声条件数

For a three-window Toeplitz correlation with first row
(1, 0.9999999800000002, 0.9999999200000032) = (1,a,b), the last conditional
variance is (1−b)(1+b−2a²)/(1−a²). Using exact binary inputs gives SD
5.33000e−8, versus 4.94216e−8 with ordinary Cholesky on NumPy 2.6.0.
After Cholesky, a LAPACK reciprocal 1-norm condition estimate at or below
√machine epsilon triggers the same rational elimination as for channel
noise. Failed Cholesky also gets this check. All window pivots must be
positive. The estimate can miss cases. Rational arithmetic can be slow
for long dense records and cannot restore input precision. Synthetic test
`PYTHONPATH=.:tests python -m unittest test_window_condition`.

上述三窗托普利茨相关矩阵，按已存二进制数精确计算的第三窗条件标准差为
5.33000e−8，NumPy 2.6.0 普通分解得 4.94216e−8。分解失败或 LAPACK
估计的 1 范数条件数倒数不超过机器精度平方根时，改用通道噪声的有理消元。
各窗主元必须为正。估计可能漏检，长稠密记录的有理计算可能很慢，
无法恢复输入前损失的精度。以上为合成对照。

For exactly equal off-diagonal entries and arbitrary diagonal, the
rational fallback reduces D + c11ᵀ by one row with pivot d+c (d is the current entry of diagonal D) and updates
c to dc/(d+c). This uses linearly many rational updates and still writes
a dense square factor. A single differing off-diagonal entry disables this shortcut.
General eigenvalue screening and dense solves still cost cubic work.
Run `PYTHONPATH=.:tests python -m unittest test_exchangeable_noise`.

仅要求非对角元全部相同，允许各通道独立噪声不同。每步 d 为 D 当前对角元。
有理更新次数线性增长，仍输出稠密平方阵。非对角单项差一格也退回通用算法。
一般特征值筛查和稠密求解仍有立方成本。

### Long stationary records / 长平稳记录

For ill-conditioned ringdown windows whose represented correlation is
exactly symmetric and constant on each diagonal, the nonuniform lag
case uses integer Schur recursion. Forward and backward conditional
covariances scaled by leading determinants take quadratic arithmetic
operations. Integer lengths can grow with record length. Only the final
root entries are converted through 40-digit arithmetic to binary64.
This leaves the condition screen and strict positive pivot requirement
unchanged. A one-spacing mismatch can require the general factorization.
It cannot recover noise lost before input, or guarantee accurate fits.

病态振铃窗若存储相关矩阵严格对称、每条对角线各自恒定且非对角项不全相同，
用顺序主子式缩放前后向条件协方差，以整数递推，算术操作次数为二次量级，
整数位数仍可能随记录变长。仅最后根因子经 40 位十进制精度转双精度。原条件
筛查与严格正主元要求不变。相差一个浮点间距也可能改走通用分解。不能恢复
输入前丢失的噪声，也不保证拟合精度。

### Uneven windows / 非等距时间窗

For a dense ill-conditioned correlation outside the common and stationary
cases, the fallback now uses integer elimination on the exact symmetric
average of stored entries. At step k the trailing block contains bordered
minors scaled from the original binary inputs. Each new diagonal must be
positive. Integer lengths grow and arithmetic counts remain cubic. The
fast condition screen and the subsequent binary64 fit are unchanged.

病态稠密相关矩阵不满足共模或平稳结构时，对存储项的精确对称平均进行
整数消元。用加边子式避免每步约分，仍严格要求正主元。运算次数仍为
立方量级，整数位数可能增长。前置条件数筛查和后续双精度拟合不变。

For a rectangular moving average of width 2³⁵ sampled at ticks i²,
successive differences have variance 2(2i+1)/2³⁵. Compare the factor
against rational elimination on the same synthetic inputs.
以 i² 为采样时刻、2³⁵ 为矩形滑动平均宽度，可按上述相邻差分方差
核对合成序列，并与逐项有理消元比较。

```sh
PYTHONPATH=.:tests python -m unittest test_dense_window test_lag_root test_window_condition
```

### Fitting large zeros / 大零偏拟合

```sh
python -m benchmarks.window_fit_precision --offset-m 1
```

Use an intentionally large synthetic x-channel zero. Eight shear ringdown
windows use a noise covariance generated separately by rectangular
averaging at ticks i² with width 2^bits. Fit independent intercepts and
predict (x+y)/√2 without its readings. For constant or linear baselines,
subtract each channel's first reading before whitening when all values
have matching signs and are within a factor of two. Restore intercepts
after fitting. This preserves the nuisance space while avoiding loss
during scaling. The reference solves a two-state oscillator with stiffness
to mass ratio 4000 s⁻² and a joint intercept at 60 decimal digits on the
same stored readings. At 53 bits one run gave squared whitened residual
5.382178 against 5.382173 (previously 5.218016). Rounding at input, the
condition screen and fitted motion still require independent checks.

合成 x 通道故意加入 1 m 零偏。八个剪切振铃窗的噪声另按 i² 时刻、
宽度 2^bits 的矩形平均生成。各自拟合截距，留出 (x+y)/√2。
常数或线性基线下，若通道各值同号且均在首值的半倍至两倍之间，
白化前先减首值，拟合后恢复截距。独立参照按刚度质量比 4000 s⁻²
和相同存储读数，用 60 位十进制精度联立求解。53 位算例白化残差
平方和由 5.218016 变为 5.382178，参照约 5.382173。仍需核对输入
舍入、条件数筛查和运动估计，不能据此认证其他工况。

### Interleaved correlations / 交错相关

Set two independent pairs (0,2) and (1,3) to correlations 1−10⁻⁸ and
1−2×10⁻⁷. The exact reciprocal 1-norm condition number is about 5×10⁻⁹
from the first pair. One LAPACK estimate was 4.29×10⁻⁸, above the
√ε screen. After this first screen, check diagonal dominance or compute
all inverse columns X and use the defect ‖I−CX‖₁ to assess the inverse
norm. Ambiguous cases use the existing exact-pivot fallback. The added
dense check costs cubic work and quadratic storage. It remains a numerical
screen. Run `PYTHONPATH=.:tests python -m unittest test_window_screen`.

交错两对相关窗 (0,2)、(1,3) 的相关系数分别为 1−10⁻⁸、1−2×10⁻⁷，
一范数条件数倒数约 5×10⁻⁹。某次 LAPACK 估计为 4.29×10⁻⁸，漏过
原有 √ε 筛查。首筛通过后，再看对角占优，必要时用全部逆列和逆缺陷
复核。可疑时沿用精确主元路径。新增稠密检查需立方工作量和平方存储，
仍是浮点筛查。

### Different acquisition grids / 异步采集

In modal_design parameter_cases, sample_times_s also accepts a map with
one increasing array per channel, including holdouts. Each covers all
exposures. Apply skew, rate and independent sign jitter to physical
sample times while retaining nominal interpolation weights. Correlation
counts steps on that channel's original grid, including skipped samples.
For shared_jitter_s use a common array or provide shared_ticks. A shared trigger_s
can still shift all records together. The estimator retains its nominal
window model and baseline. This evaluates sensitivity, without fitting
clock offsets to readings.

Run `python -m benchmarks.window_async`. On the synthetic two-mode shear
fit, coarsening y from 1 to 4 ms raises ADC RMS from 8.969 to 13.341
nm √kg but lowers jitter gain from 0.01815 to 0.01524. The test independently
differences out the constant baselines and integrates linear hats.

sample_times_s 可按通道（含留出）给出各自覆盖全部曝光的递增时刻。
偏移、漂移与独立抖动作用于实际采样，插值沿用标称时刻。相关步数按各自
原序列计算，计入跳过的样点。非零 shared_jitter_s 需共用数组或提供 shared_ticks，
trigger_s 可整体平移不同序列。标称拟合不反演时钟。上述合成双剪切模态
算例将 y 采样周期从 1 改到 4 ms 后，ADC 均方根由 8.969 增至
13.341 nm √kg，抖动增益由 0.01815 降至 0.01524。用差分消去常数
基线与独立帽函数积分复核，未验证任意病态拟合。

### Jitter smaller than a time spacing / 小于时间间距的抖动

For the two-sign model, each exponential starts at the earliest of
the four sample instants. A clock with amplitude h contributes factors
1 + expm1(2 p h)/2 and expm1(2 p h)/2 for mean and sign contrast at
pole p. Multiply the factors before combining the oscillator and filter.
This preserves small contrasts when adding h directly to the timestamp
would round it away. Phase and cancellation between poles remain subject
to floating point error. See tests/test_clock_contrast.py for an 80-digit
check with and without filtering.

双符号模型从最早采样时刻展开指数项。各时钟按上述公式分别求均值
与符号系数，先相乘再组合振子和滤波器。即使直接加到时间戳时会被
舍入抹去，也可保留微小抖动贡献。相位舍入与极点间相消仍可能影响
结果。测试用 80 位十进制分别核对带滤波与无滤波的四种符号组合。

### Shared clock ticks / 共用时钟计数

When each channel has its own sample_times_s and shared_jitter_s is
positive, supply shared_ticks by channel. Give one strictly increasing
sequence of nonnegative signed 64-bit integers per record, one tick per
sample. The same tick denotes the same random sign even with different
sensor delays. For ticks [0,3] and [0,1,3], the first channel's common
and local correlations are ρ³ and ρ, so the product term uses ρ⁴.
The index mapping is supplied by the study and cannot be inferred from
timestamp proximity. See tests/test_shared_ticks.py for a direct
covariance check.

分通道采样且有共同抖动时，shared_ticks 按通道给出各样点的计数，
逐路严格递增，使用非负有符号 64 位整数。相同计数共用同一随机符号，
允许测量延迟不同。两路计数 [0,3] 和 [0,1,3] 下，第一路共同与局部
相关分别为 ρ³ 和 ρ，乘积项相关为 ρ⁴。计数映射由使用者指定，
不能靠时间戳接近程度判定。

### Local linear baselines / 各通道线性基线

Run `python -m benchmarks.window_local`. In the synthetic two-axis
case, shorten both exposure and ADC clocks together, holding per-sample
noise fixed. Fit a separate intercept and slope per channel. The check
uses 80-digit matrix exponentials, a joint GLS fit including both
nuisance columns and exact linear-hat moments on clipped intervals.
Only the ADC contribution is compared. At nominal duration the mixed
clock RMS is 16.294 nm √kg. At 1/100 duration it is 0.01004 m √kg.
At 1/1000000 the original rank screen rejects the fit. A reference
inverse at high precision does not make the measurement usable.

合成双轴算例同步缩短曝光与采样时刻，单次采样噪声不变，各通道分别拟合
零位和斜率。用 80 位矩阵指数、含两列基线的广义最小二乘与分段线性帽函数
积分独立核对 ADC 贡献。异步均方根从 16.294 nm √kg 升到百分之一时长的
0.01004 m √kg。百万分之一时长触发原有秩筛查，高精度求逆不能说明仪器可用。

For a linear baseline and ω times the last window end at most 0.125,
the estimator forms the oscillator series through degree 13 starting
at degree two. The fitted baseline absorbs the first two terms. Average
each power by its divided difference before whitening. Keep the original
design for rank scaling. In the 1/10000 mixed-clock example this reduced
the observed ADC RMS relative discrepancy from about 3.1e−7 to 4.1e−13
on one stack. Physical signal differences and clock bias still involve
separate subtractions.

线性基线下，角频率乘末窗终点不超过 0.125 时，拟合矩阵用二至十三阶
振子展开，前两项由基线吸收，白化前按幂函数差商求窗均值。秩判据尺度
仍取原矩阵。万分之一时长的异步例中，一套数值环境下 ADC 均方根相对
偏差绝对值由约 3.1e−7 降至 4.1e−13。物理信号差和时钟偏差仍有独立相消。

### Clock bias in a short linear fit / 短窗线性拟合的时钟偏差

Run `python -m benchmarks.window_bias` with one BLAS thread.
For two synthetic shear channels the reference uses 80 decimal digits,
matrix exponentials at both jitter signs, piecewise linear sampling hats
and a simultaneous fit of displacement, scaled velocity, intercept and
slope. The gain is the largest singular value of the initial-state error
map, dimensionless. It excludes random variance.

With unchanged windows, no filter and a fitted linear baseline, the
constant and linear Taylor terms of the mean sampled motion are affine
in nominal time even with skew and drift. Remove them before subtracting
the nominal mean if both angular spans are at most 0.125. This changes
the bias calculation only. Timing covariance and rank screens stay in
place. See below for changed windows and filter transients.

用单线程运行上述命令。合成双剪切通道的独立对照使用 80 位矩阵指数、
两种抖动符号、线性采样帽函数，同时拟合位移、缩放速度、截距和斜率。
偏差增益是初态误差映射的最大奇异值，无量纲，不含随机方差。
固定曝光窗、无滤波且拟合线性基线时，时钟偏移与漂移下均值的常数和
一次项仍可被基线吸收。两种角跨度均不超过 0.125 时，先去掉这两项
再作差。变窗和滤波见下。计时协方差与秩判据不变。

At 1/10000 duration the mixed-clock reference is about 2.582936e−6.
On stack A the relative discrepancy fell from about 41.7 to 1.2e−6.
At 1/1000000 the rank screen still rejects the fit.
万分之一时长的异步参考增益约 2.582936e−6，A 环境的相对偏差绝对值
从约 41.7 降至 1.2e−6，百万分之一时长仍因秩不足拒绝拟合。

### Filter startup and unequal shutters / 滤波初态与变窗

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.window_bias --scale .0001 --cutoff 25
python -m benchmarks.window_bias --scale .0001 --varying
python -m benchmarks.window_bias --scale .0001 --varying --cutoff 1e6
```

For the same short-record test, a first-order low-pass starts at the
release displacement. Filter the oscillator's terms of degree 1 through 13
before interpolating samples. The constant survives unchanged and the
linear term has a transient that cannot be discarded. Without a filter,
retain the linear response to the change of each midpoint. The synthetic
varying case shortens alternate shutters by 1/8 and 1/4 at the closing edge.
An independent 80-digit three-state exponential gives mixed-clock bias
gains about 6.44009, 1.74641e6 and 5.22112e6 respectively (two states
without the filter). These are conditional fit sensitivities on this mesh,
excluding jitter variance and omitted modes. No new rank acceptance.

沿用上述短窗条件，一阶低通初值等于释放时位移。先滤波振子的 1 至
13 次项，再对采样插值。常数保持不变，一次项有不可丢弃的瞬态。
无滤波时保留各窗中点变化对应的一次响应。变窗合成例交替提前
原窗宽的 1/8 和 1/4 关窗。独立的 80 位三状态矩阵指数（无滤波为
两状态）给出的异步偏差增益依次约为 6.44009、1.74641e6、5.22112e6。
只表示此网格上拟合的条件敏感性，不含抖动方差和遗漏模态，秩判据不变。
