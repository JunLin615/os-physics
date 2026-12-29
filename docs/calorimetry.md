# Coolant calorimetry / 流体量热

```sh
os-physics --analysis calorimetry studies/calorimetry.json
```

Call `os_physics.calorimetry.solve(**study)`. Set increasing interval
boundaries times_s. Each of inlet, outlet and rate is a separate CSV log.
Supply source, raw_unit, csv_text, time_column and value_column. For a
local file in Python use `Path(path).read_text(encoding="utf-8-sig")`.
Calibrate with time = tick × seconds_per_tick + clock_offset_s and
value = (raw − zero_raw) × scale. Temperature scale is K_per_unit.
For rate use W_K_per_unit (e.g. specific heat divided by 1000 when
recording g/s). Require positive temperatures, nonnegative capacity
rates and full coverage. Optional max_gap_s rejects an excessive raw
sample interval overlapping the study. Check coverage before use.

For a single shared mass flow with constant specific heat, integrate
G(t) × (T_out(t) − T_in(t)) exactly for piecewise linear signals.
Keep all asynchronous sample knots and interval boundaries. Positive
means net enthalpy carried away. Fluid storage can make this different
from wall heat. By default no compensation for probe lag, time-varying fluid
properties, mass accumulation or variable-flow transit delay.
Optional model must be a thermal case with identical time boundaries.
Compare the selected zero-based stream_index (default 0) with the logs.
predicted_minus_log_J includes modeling and sampling errors.

In the synthetic case, G = 1+t W/K and the temperature rise is 2t K.
The integrated energy is 5/3 J then 23/3 J. A separate one-chamber
6 W heater model with midpoint flows differs by +0.11227 and −2.07973 J.
Neither log nor model is a measurement.

入口、出口、热容流率分别读取独立 CSV 文本。时间按时标乘每刻秒数加时钟
偏移，读数按原值减零点后乘比例。摄氏温度零点取 −273.15，温度转为 K。
流量记录若用 g/s，比例取比热除以 1000。要求完全覆盖，可限制最大插值
间隔。保留各通道时刻并逐段精确积分热容流率与出口减入口温差的乘积。正值
表示流体净带走焓，因储热可不同于壁面传热。仅适用进出质量流率一致、比热
恒定的情形，默认未校正探头时延。可在相同区间与指定热网流路对照，差值为
模型减记录。算例两段能量为 5/3 与 23/3 J，均为合成，未实测。

## Correlated uncertainty / 相关不确定度

```sh
os-physics --analysis calorimetry studies/calorimetry.json --fields uncertainty
```

Supply uncertainty.source and nonnegative standard deviations. Omitted
components are zero. inlet_sample_K, outlet_sample_K and rate_sample_W_K
are independent per calibrated sample. inlet_bias_K and outlet_bias_K
are constant over each record with bias_correlation in [−1,1].
rate_bias_W_K is one common additive error, rate_relative_gain one
fractional error multiplying the nominal rate. Other errors are mutually
uncorrelated, with zero means and the flow group independent of the
temperature group. Clock, lag parameter and model uncertainty are excluded.

On each segment integrate pairs of linear shape functions using the
matrix Δt/6 × [[2,1],[1,2]]. An interval's random energy deviation has
two linear terms plus a bilinear product in independent rate and
temperature errors. The latter contributes product_covariance_J2,
already included in covariance_J2. This is exact for the stated error
model, including shared samples at adjacent intervals. No Gaussian
distribution is required. The total standard deviation is the square
root of the sum of every covariance entry. Output storage grows
quadratically with the number of reporting intervals.

For the synthetic case, interval standard deviations are 0.11822 and
0.29124 J. Their covariance is 0.028743 J², giving a total standard
deviation of 0.39533 J. tests/test_calorimetry.py also enumerates all
64 sign combinations for six independent sample errors.

在校准后单位下给逐样本独立标准差、整段固定偏差的标准差、进出口固定偏差
相关系数，以及流率的相对增益标准差。误差均值为零，除指定相关外不相关，
流率与温度两组独立。利用分段线性形函数乘积积分，保留流率误差乘温差误差
的二阶贡献，已计入总协方差。完全相同的两侧温度偏移抵消。相邻区间共用
样本会引入相关，合计标准差取全部协方差元素之和的平方根。算例为 0.39533 J。
未包含时钟、探头时延或模型误差，权重未经实测标定。

## Probe response / 探头响应

```sh
python -c 'import json; c=json.load(open("studies/calorimetry.json")); c["outlet"]["response_s"]=.5; print(json.dumps(c))' | os-physics --analysis calorimetry - --fields total_J,probe,uncertainty/total_std_J
```

A probe may specify nonnegative response_s = τ, the calibrated time
constant of a linear first-order sensor. State its basis in source.
Use T_fluid = T_probe + τ dT_probe/dt on each linear segment.
For the segment with mean capacity rate G, add
G × (τ_out ΔT_out − τ_in ΔT_in) to the energy. This handles changes
of slope even inside reporting intervals. The derivative can jump
at sample knots. The report preserves uncorrected values. Covariance
also includes the response correction, holding τ fixed.

The synthetic outlet ramp with τ = 0.5 s adds 1.5 and 2.5 J, taking
the total to 13.3333 J with standard deviation 0.48968 J. This is
a sensitivity case. Noise can be amplified and coarse samples can
miss short transients. No pure transport delay, higher-order sensor
or flowmeter response is modeled. Reject nonpositive inferred temperatures.

入口、出口探头可分别给出一阶时间常数 response_s。按线性插值段计算
流体温度等于探头温度加时间常数乘探头温度变化率。直接积分修正项，
斜率可在样点跳变。保留原始热量，协方差包含修正，但时间常数视为已知。
上例假设出口 0.5 s，分段增加 1.5 与 2.5 J，合计 13.3333 J，标准差
0.48968 J。噪声可能放大，稀疏采样可能漏掉快速变化。不处理纯输运延迟、
高阶探头或流量计动态，校正后温度非正时拒绝。

## Independent bath calibration / 独立温浴标定

```sh
python benchmarks/probe_fit.py | os-physics --analysis calorimetry - --fields calibration,total_J
```

For each probe choose either a fixed response_s or an entry under
probe_calibration keyed by inlet or outlet. Describe an independent
known bath step from initial_K to final_K at elapsed time zero, with the
probe initially equilibrated. Provide converted readings_K on increasing
nonnegative times_s, known independent noise sigma_K, positive
response_bounds_s and source. Optional holdout lists zero-based indices.
The initial and final bath values and step time are assumed exact.

Fit T_final + (T_initial − T_final) exp(−t/τ) + b with least squares
in bias and log response time, starting at the geometric midpoint of
the bounds. Reject bound hits or rank loss with relative singular
threshold rank_rtol (default 1e−10). Inspect the reported residuals
(predicted minus recorded), singular values, chi-square and withheld
RMSE before relying on the fit. Local rank does not guarantee global
uniqueness. Subtract fitted b from the corresponding field log and
use fitted τ for the response correction.

Fit covariance order is bias (K), response (s). calibration.covariance_J2
propagates the local covariance including its off-diagonal, conditional
on nominal field readings and independent calibration runs. This is
separate from uncertainty, which holds fit parameters fixed. Do not
double-count bias. See the combined uncertainty below.

The synthetic 10 K step recovers 0.2 K and 0.5 s. The final point
deliberately shifted by +0.4 K is held out. The resulting energy is
12.53333 J with 0.10286 J standard deviation from step calibration alone.

给 inlet 或 outlet 单独指定 probe_calibration，不能同时给该探头固定时间
常数。假定已知温浴在零时刻跳变，初始已平衡。输入转换后的开尔文读数、
独立标准差、响应时间正上下界、来源，可按零基序号留出样本。拟合常值温偏
和时间常数对数，碰界或秩不足时拒绝。校准后先减温偏再补偿响应。协方差
顺序为温偏 K 和时间常数 s，保留交叉项。标定与现场日志的不确定度均单独
报告，合并值见下文，勿重复计入温偏。合成 10 K 温浴恢复 0.2 K、0.5 s，
人为增加 0.4 K 的末点只作留出检验。总量 12.53333 J，单独标定不确定度
0.10286 J。无实测，不包含参考温浴或时钟误差。

### Joint uncertainty / 合并不确定度

```sh
python benchmarks/probe_fit.py | os-physics --analysis calorimetry - --fields joint_uncertainty
```

With both field uncertainty and independent bath calibrations, read
joint_uncertainty for the combined covariance. In addition to the two
conditional contributions, it includes interaction_covariance_J2.
For each independent column (db, dτ) of the fit covariance factor, the
outlet energy sensitivity integrates G × (−db + dτ dT/dt). Reverse
the sign for the inlet. Propagate field noise through each sensitivity
and sum their covariance matrices. This includes products involving
rate noise, probe sample noise and fitted response time. It assumes
zero-mean independent calibration and field error groups and uses the
local covariance of each bath fit. Reusing the same data to fit and
evaluate breaks independence.

The example gives a total standard deviation of 0.481225 J. The sum
of all interaction covariance entries is 1.09519e−5 J². An analytic
ramp with 32 sign combinations checks the joint covariance independently.

同时给现场误差与独立温浴标定时，joint_uncertainty 在两项条件协方差之上
另含交互项。按标定协方差分解的每个方向，计算流量乘以温偏、响应修正灵敏度
并传播现场误差，计及流量、探头样本和标定时间常数的乘积。使用各标定局部
协方差，要求标定与现场记录独立。示例合计标准差 0.481225 J，另以 32 组
符号组合独立检验，未实测。

## Clock offsets and drift / 时钟偏移与漂移

```sh
python benchmarks/calorimeter_clock.py | os-physics --analysis calorimetry - --fields total_J,clock_study/total_mean_J,clock_study/total_std_J,clock_study/clock_covariance_J2
```

Supply clock_study with source and samples of known joint probability.
Each sample has a positive probability and clocks mapping any subset of
inlet, outlet and rate to corrections of the already calibrated times t.

    t_new = t + offset_s + (t − pivot_s) × drift_ppm × 1e−6

Omitted corrections default to zero. All probabilities sum to one.
The boundaries stay fixed. For every sample check coverage and gaps
again, rebuild the union of knots, and evaluate probe corrections and
field uncertainties. A failed sample raises an indexed error. Keep
padding at both ends of the raw logs. Calibration runs use a separate
reference clock. Assume field noise and fit parameters independent of
the clock settings. Top-level results use the nominal clocks.

clock_covariance_J2 describes the variation between conditional energy
means. within_covariance_J2 averages conditional covariance over clock
samples. Their sum includes timing, field and calibration contributions.
In the synthetic example, the outlet has offsets of −50, 0 and +50 ms
and shares drift with the flowmeter. Within 0.1–1.9 s, the nominal
11.772 J becomes 11.772018 J on average with total standard deviation
0.504791 J. No timing record was measured.

按联合概率给出各通道在已校准时间上的附加偏移、漂移和基准时刻，未给出
的修正为零。积分边界固定，每个样本重新检查覆盖和间隔，重建插值节点并
重算探头修正及不确定度。原始记录两端应留余量，异常样本直接报序号。
独立标定试验使用参考时钟。总协方差为条件均值的时钟协方差加条件协方差
加权平均。合成例出口与流量计共用漂移，出口另有 ±50 ms 偏移，积分窗口
0.1–1.9 s，合计标准差 0.504791 J。未实测。

## Variable specific heat / 变比热量热

```sh
python benchmarks/fluid_log.py | os-physics --analysis calorimetry - --fields fluid,coolant_J,total_J
```

For a single-phase fluid at fixed pressure, provide fluid.source and
fluid.csv_text with T_K or T_C in ascending order and positive cp_J_kgK.
Use rate.kg_s_per_unit in place of W_K_per_unit. This accepts **mass**
flow, not volume flow. Integrate the piecewise linear specific heat
to get a continuous piecewise quadratic specific enthalpy. Split the
time intervals at every table crossing of either probe and integrate
mass flow times outlet minus inlet enthalpy by two-point Gauss
quadrature. This is exact for the specified interpolation within
roundoff. Both original and corrected temperatures must remain inside
the table. No extrapolation, pressure corrections or phase changes.

Fixed response_s and clock_study remain available. Probe fitting and
analytical field covariance currently require the constant-cp model.
A [thermal stream](thermal.md) can use the same table and prescribed mass flow.
Supply it explicitly in both inputs.
In this synthetic example the tabulated result is 10.065191 J over
2 s compared to 9.333333 J for a constant 4000 J/(kg K).
tests/test_fluid_log.py checks both signs against independent nested
quadrature, and constant properties with response correction.

给定定压单相流体的来源和两列 CSV（递增 T_K 或 T_C、正 cp_J_kgK），流率
通道改用 kg_s_per_unit 换算质量流量。按分段线性比热积分得焓，在进出口
穿越表格温度节点时分段，再对质量流量乘焓差作二点高斯积分。原始和响应
修正后的温度都须在表内。可用固定探头时间常数与时钟情形，暂不支持变比热
时的探头拟合和解析协方差。可在热网对照中显式给定相同比热表和质量流率。合成例两秒合计
10.065191 J，常比热时为 9.333333 J。未计压变与相变，无实测。

## Shared fluid table and time grids / 同表核账与时间网格

```sh
python benchmarks/fluid_audit.py
python benchmarks/fluid_audit.py --emit 8 8 | os-physics --analysis calorimetry - --fields predicted_minus_log_J,fluid_study/predicted_minus_log
```

Set aggregate_model to true to sum the thermal ledger over a finer
model grid. The window must match and every reporting boundary must
occur exactly on that grid. model_steps counts intervals per report.
Vary log samples and model steps independently. A backward Euler ledger
uses end temperatures. The log integrates interpolated temperatures.

Optional fluid_study takes source and samples, each with positive
probability and a complete fluid table. Probabilities sum to one.
Clocks are fixed by default. When comparing a model, require identical nominal
fluid inputs including source, then replace the selected stream's table
and the log table together for each sample. Other streams stay nominal.
Inspect interval covariance and total standard deviation separately
for coolant, predicted and predicted_minus_log. Subtract within each
sample to retain common errors. Results depend on the supplied scenarios
and exclude measurement noise and table interpolation bias unless modeled.

The synthetic 1 g tank has a 1 g/s flow and 10.5 W heater. Specific
enthalpy rises by 10500 (1−exp(−t)) J/kg with t in seconds. The exact
two-second export is 10.5 (1+exp(−2)) J. At eight samples and steps per
second, log and model errors are −0.01248 and +0.17394 J respectively.
A shared ±2% specific heat scale gives 0.23817 J residual standard
deviation. Here the enthalpy response is invariant to the scale.
For prescribed outlet temperature the two errors can instead cancel.

设置 aggregate_model 后可将热网细步账本求和，窗口一致且每个报告边界
须精确落在模型网格上。后向欧拉用步末温度，量热日志按插值温度积分。
分别改变采样和时间步。fluid_study 提供来源和若干完整比热表，正概率
合计为一。默认时钟固定，名义表及来源须一致。每个样本同时替换日志和指定
流路的表，其余流路不变。先逐样本相减，再统计差值协方差。只计所给
情形。合成单腔 1 g、1 g/s、10.5 W，两秒流体净带走 10.5 (1+exp(−2)) J。
每秒采样和计算各八次时，两项误差分别为 −0.01248、+0.17394 J。
共同 ±2% 比热比例误差使差值标准差达 0.23817 J。固定出口温度时可以
完全抵消。无实测。

## Separate feed meters / 分支量热

```sh
python -m benchmarks.feed_logs | os-physics --analysis calorimetry - --fields coolant_J,predicted_J
python -m benchmarks.feed_logs --biased | os-physics --analysis calorimetry - --fields predicted_minus_log_J,sum_absolute_feed_residuals_J,feeds
```

With one outlet probe and a common fluid table, replace inlet and rate
by feeds, an object with at least two named entries. Each contains
its own inlet and rate channels. Match names to unique source strings
on the selected [thermal mixer](thermal.md) when comparing a model.
Clocks and probe parameters are fixed by default. Each asynchronous integration
uses its own time knots and the shared outlet. The outlet flow is
assumed equal to the instantaneous sum of inlet flows. There is no
mass accumulation, leakage or independent outlet meter. The signed
enthalpy gains add. Read mass_kg and predicted_minus_log_kg per branch.
fluid_study applies one common table to all feeds before summing.

The synthetic 310 K outlet receives 300 and 320 K feeds at 1+t and
3−t g/s with t in seconds. Each gram gains 10.5 J or loses 11.5 J.
The two one-second totals are −13 and +9 J. With --biased the logs
overstate the rates by 1/10.5 and 1/11.5 g/s. The net residual still
vanishes while sum_absolute_feed_residuals_J is 2 J each second.
Such disagreement flags compensation and alone cannot identify a
faulty meter. No measurements were used.

一个出口探头与共用比热表时，用 feeds 替代入口和流量，按名称提供至少
两组独立的 inlet、rate 记录。模型对照按合流各支路唯一的 source 匹配。
默认固定时钟与探头参数。逐路异步积分，共用出口温度，假定出口流量始终等于
各支路之和，无质量积累、泄漏或独立出口流量计。逐路检查质量和能量差。
fluid_study 同步替换所有入口的表。合成例出口 310 K，300 和 320 K 两路
分别为 1+t、3−t g/s，每克吸热 10.5 J 或放热 11.5 J，两秒逐段合计 −13、
+9 J。--biased 将流量分别提高 1/10.5、1/11.5 g/s，总差仍为零，但每秒
各路能量差绝对值之和达 2 J。仅凭抵消现象无法定位仪表故障，无实测。

### Independent discharge and gain fit / 独立出口流量与增益辨识

```sh
python -m benchmarks.meter_fit | os-physics --analysis calorimetry - --fields mass_balance,predicted_J
```

For named feeds, supply mass_balance.outlet_rate in the same calibrated
mass-flow log format as rate. The diagnostic integrates all inlets minus
the independent discharge on their joint time grid. It reports signed
interval differences and the largest absolute cumulative excursion
with its sign and time. A rate difference crossing zero can put this
peak between samples. Leakage, inventory changes, instrument bias or
timing error can all break closure. Check these before interpreting
heat. The independent outlet only checks the constant-inventory
assumption. Original heat readings still use the sum of inlet rates.

Optional mass_balance.fit uses weighted least squares for constant
multipliers of the calibrated feed rates in feed_order. The design
columns are logged feed masses per interval, the target is independent
discharge mass. Supply source and positive sigma_kg (scalar or per
interval) for independent discharge errors. Treat inlet logs as exact
apart from the unknown gains. Reserve zero-based holdout intervals.
Inspect singular_values, chi_square and holdout_rmse_kg. Insufficient
rank at relative threshold rank_rtol (default 1e−10) or a nonpositive
gain gives a status without corrections. Vary the feed proportions for
identifiability. adjusted_coolant_J uses fitted gains. gain_uncertainty
propagates their covariance through the branch energy matrix at nominal
fluid properties. fluid_study separately uses original gains. Neither
includes temperature noise or correlations from shared discharge samples.

Synthetic 5% high and low meters have zero net two-second imbalance
but a −50 mg peak at 1 s. Three training intervals recover factors
1/1.05 and 1/0.95. The fourth interval closes within roundoff. At
10 mg independent discharge uncertainty per interval the adjusted
total energy has a 1.23749 J standard deviation from gain fitting alone.

在分支量热中用 mass_balance.outlet_rate 提供独立出口流率记录，格式同
rate。按联合时间网格积分各入口之和减出口，报告逐段偏差和累计偏差绝对值
最大时的带符号结果与时刻，包括段内流率差过零点。检查泄漏、存液量变化、
仪表和时钟后再解释热量。主结果仍按入口合计流量计算。

可给 fit 的来源和独立出口质量标准差 sigma_kg（标量或逐段），按入口各段
质量加权最小二乘拟合常数乘数。入口除未知增益外视为准确，按 feed_order
排列。holdout 可指定零基留出段。若秩不足或增益非正，仅报告状态；需改变
流量比例以辨识。增益协方差按名义比热传播至修正能量，另列的 fluid_study
仍按原增益计算。未计测温噪声及出口共用样本的相关性。合成 ±5% 流量偏差
两秒合计抵消，但一秒时累计差为 −50 mg。前三段恢复 1/1.05 和 1/0.95，
末段留出偏差为舍入量级。逐段独立 10 mg 假设下，增益拟合导致合计能量
标准差 1.23749 J。无实测。

### Shared outlet samples and fluid tables / 出口共用样本与比热表

```sh
python -m benchmarks.meter_joint | os-physics --analysis calorimetry - --fields mass_balance/fit,fluid_study/adjusted_coolant,fluid_study/predicted_minus_adjusted
PYTHONPATH=.:tests python -m unittest test_meter_joint
```

In mass_balance.fit specify sample_sigma_kg_s for independent discharge
sample errors. Use this alone or add a separate independent interval
component sigma_kg. Integrate linear interpolation weights to construct
the interval covariance, including off-diagonals. Fit by generalized
least squares. holdout_covariance_kg2 follows holdout order and includes
samples shared between training and validation. When the training
covariance is numerically singular, inspect singular_mass_covariance
and use fewer intervals or more independent readings. Correlated fitting
uses dense interval matrices.

With a successful gain fit, fluid_study also reports adjusted_coolant
and, for a model, predicted_minus_adjusted. Each table changes the
branch energy matrix E. Average E Cov(gains) Eᵀ over the tables, then
add the covariance of the corresponding means. This retains products
of table and gain errors. It assumes independent fluid and discharge
errors. The model uses prescribed flows independent of fitted gains.
Original log results and nominal-table gain statistics remain available.

At 0.04 g/s synthetic sample noise and 0.5 s spacing, consecutive
interval masses correlate by 0.5. The held-out residual has standard
deviation 20 mg. Including the ±2% specific heat scale gives 1.75229 J
standard deviation for adjusted heat and 1.75046 J for model minus
adjusted heat. The test enumerates all 32 discharge sign combinations
and both tables, with a separate normal-equation solution.

在 mass_balance.fit 中可用 sample_sigma_kg_s 给定独立出口流率样本误差，
可单用或叠加独立区间质量误差 sigma_kg。积分线性插值权重得到区间协方差，
按广义最小二乘辨识。留出残差协方差按留出顺序排列，计入与训练共用的
样本。训练协方差数值奇异时须检查时间分段和独立采样数。相关拟合使用
稠密区间矩阵。拟合成功后，fluid_study 还给出按增益修正的能量及模型
减修正值。对各表的增益传播协方差取平均，再加条件均值间协方差，保留
两者交互项。假定出口噪声和比热表独立，模型规定流率不依赖拟合结果。
合成样本标准差 0.04 g/s、间隔 0.5 s，相邻区间质量相关系数 0.5，留出
残差标准差 20 mg。加入 ±2% 比热后，修正热量与模型差值的合计标准差分别
为 1.75229 和 1.75046 J。独立正规方程与 64 种组合交叉检验，无实测。

### Can we tell the direction of net heat? / 净热量方向可判吗？

```sh
python -m benchmarks.probe_direction both | os-physics --analysis calorimetry - --fields total_J,fluid_study/direction,fluid_study/adjusted_direction
PYTHONPATH=.:tests python -m unittest test_probe_direction
```

Each fluid_study sample can add probe_shifts. Give common_K for all
probes, inlet_K for all inlets, outlet_K for the outlet and feeds_K
for additional named inlet shifts. Omitted shifts are zero. Each
shift is a constant or a pair of values at the window start and end
interpolated linearly in seconds. Add the shifts to calibrated probe
readings before response correction. Only the fluid table changes in
the model. Include any dependence between drift and table in the joint
samples. table_covariance_J2 now covers variation across those samples.

Set fluid_study.deadband_J to a nonnegative energy tolerance B.
Each direction array lists reporting intervals followed by the **whole
window**. For original gains, positive_probability counts Q > B and
negative_probability counts Q < −B under the supplied probabilities.
unresolved_probability counts |Q| ≤ B. Inspect both signs even when
nothing falls in the deadband. Use B above numerical roundoff.

With a successful meter fit, adjusted_direction reports conservative
one-sided probability lower bounds. Treat fitted gain means and
covariance as the conditional moments, independent of drift and table.
For each scenario with mean μ above B and variance V, Cantelli gives
a lower bound (μ−B)² / ((μ−B)² + V) for positive transport. Otherwise
use zero. Reverse the sign to bound negative transport. Average bounds
over scenarios. A small lower bound alone does not establish reversal.
No Gaussian noise assumption is needed.

Try nominal, common, relative and both in the command. Equal total
masses from 300 and 320 K leave at 310.455 K. Two seconds give just
+0.012281 J. With synthetic cp = 1000 + 10(T−300) J/(kg K), a common
shift c changes the sum by 0.0364 c J. An additional outlet ramp from
0 to d K adds 0.008 [(1104.55 + 10 c)d/2 + 5d²/3] J. For equiprobable
c = ±1 K and d = ±0.02 K with B = 0.001 J, all four scenarios give
negative then positive transport, but two totals have each sign.
With discharge noise, the two interval sign lower bounds exceed 0.995.
The full-window sign remains uncertain. All inputs are synthetic.

各 fluid_study 情形可给 probe_shifts。common_K 用于全部探头，inlet_K
用于各入口，outlet_K 用于出口，feeds_K 按名称给入口附加量。各项相加，
取常数或窗口首末的两个值，按时间线性插值，在响应补偿前加到已校准读数。
热网只替换比热表。可用联合情形表示表与温漂的相关性。

给定非负 deadband_J 后，direction 各数组依次为逐段和全窗结果。统计大于
门槛、小于负门槛及落在中间含端点的概率。即使中间概率为零，也须检查正负
两侧是否都有情形。建议门槛大于舍入误差。增益拟合成功时，假定其均值与
协方差可信且独立于表和温漂，adjusted_direction 用单侧切比雪夫不等式
逐情形估计两方向概率下界并加权。下界低本身不能证明反向。

命令可选 nominal、common、relative 或 both。300 与 320 K 两路总质量相等，
出口 310.455 K，名义两秒仅 +0.012281 J。共同偏移 ±1 K，出口另从零漂至
±0.02 K，设门槛 0.001 J。四种等概率情形均先负后正，但累计量两正两负。
计入流量标定误差后，逐段相应方向概率下界都超过 0.995，全窗方向仍未定。
上述数字均由合成输入计算。

### Asynchronous meter and probe clocks / 流量与差温异步时钟

```sh
python -m benchmarks.flow_clock both | os-physics --analysis calorimetry - --fields total_J,fluid_study/direction,fluid_study/samples
PYTHONPATH=.:tests python -m unittest test_flow_clock
```

For joint timing, temperature and table scenarios, put clocks inside
each fluid_study sample and omit the separate clock_study. Use the
same offset_s, drift_ppm and pivot_s on calibrated times. A single
inlet accepts inlet, rate and outlet. With multiple feeds, nest inlet
and rate under feeds and then the feed name. Use outlet for the common
temperature and outlet_rate for independent discharge. Pad the logs.
Timing changes precede physical-time probe shifts and lag compensation.
Keep the model on its original time grid.

Recheck coverage and gaps, integrate again and refit meter gains for
each changed time base. Interval mass covariance from shared discharge
samples also changes. Inspect fit_status before using adjusted outcomes.
If any required fit fails, adjustment_status is incomplete_fits and
the adjusted summary is omitted. The clock probabilities are inputs.
Fitting mass balance cannot identify the cause of an imbalance.

In the synthetic ramp, cold and warm feeds are 1+t and 3−t g/s. Their
temperatures start 20 K apart and both rise at 0.1 K/s. Set mode rate
for a ±5 ms cold meter offset, temperature for a ±25 ms outlet probe
offset or both for their independent combinations. All modes include
+200 and −150 ppm drift of outlet temperature and discharge about 1 s.
With a cold offset δ seconds, the inferred flows sum to 4−δ g/s.
Both fitted gains equal 4/(4−δ), even though only one inlet clock is
shifted. Before gain adjustment the timing standard deviations of net
heat are 0.11002 J and 0.02209 J separately. With a 0.001 J deadband
the temperature offsets alone leave both totals positive. The meter
offsets alone switch the sign. These are illustrative assumptions.

在 fluid_study 各情形中加入 clocks，勿同时给独立 clock_study。按校准
时间施加 offset_s、drift_ppm 和 pivot_s。单入口通道为 inlet、rate、
outlet。多入口在 feeds 下按名称分别指定 inlet、rate，共用出口温度为
outlet，独立出口流量计为 outlet_rate。预留记录余量，先校时，再按物理
时刻施加温漂和探头响应修正。模型时钟不动。重新检查覆盖和间隔、积分、
计算出口样本共用的协方差并拟合增益。任一所需拟合失效时，保留原始结果，
不汇总修正结果。时钟概率来自输入，质量闭合无法单独定位误差来源。

合成例冷热流率为 1+t 和 3−t g/s，温度相差 20 K，同以 0.1 K/s 上升。
rate 模式冷流量计偏移 ±5 ms，temperature 模式出口温度计偏移 ±25 ms，
both 为两者独立组合。各模式出口温度和流量计绕 1 s 分别漂移 +200 和
−150 ppm。冷路时钟偏移 δ 秒时，两路都拟合出 4/(4−δ) 的增益。修正前
两种偏移单独引入净热量标准差 0.11002 和 0.02209 J。在 0.001 J 门槛下，
仅温度时偏仍均为正，仅流量时偏则有正有负。未实测。

### Joint gain and meter timing fit / 增益与流量计时偏联合辨识

```sh
python -m benchmarks.flow_delay | os-physics --analysis calorimetry - --fields mass_balance/fit/gains,mass_balance/fit/offsets_s,mass_balance/fit/holdout_rmse_kg,fluid_study/adjusted_coolant/total_mean_J,fluid_study/adjusted_coolant/total_std_J
PYTHONPATH=.:tests python -m unittest test_flow_delay
```

Set mass_balance.fit.offset_bounds_s to an object mapping **each** feed
name to [low, high] seconds. Positive offset moves the meter timestamps
later, after any scenario clock adjustments. Keep the discharge clock
as the reference. Pad each inlet rate log over the full allowed range.
The unknowns are positive rate multipliers followed by additive meter
timestamp corrections in seconds, each group in feed_order. Matrix
columns follow the same order. The correction represents a relative
timing discrepancy. A clock bias and physical transit delay cannot
be distinguished by this fit.

Use independent variations in each rate. For rate r and offset d,
integrate r over [a−d,b−d]. Its offset derivative is r(a−d)−r(b−d).
Whiten mass residuals on training intervals only and fit by bounded
least squares starting at gains of one and offset midpoints. Inspect
singular_values, rank, chi_square and held-out mass errors. Bound hits,
rank loss and solver failure give statuses without adjusted heat.
The fit is local. Periodic signals can have multiple minima.

Reintegrate each shifted rate against the temperature logs. The energy
derivative integrates minus the rate slope times the enthalpy rise.
parameter_uncertainty propagates the full local gain and timing
covariance. With fluid_study, each scenario uses its own corrected
logs. Direction bounds then depend on linearized moments. Verify them
before use near bounds, at low signal or with poor conditioning.

The synthetic example uses eight training seconds then two independent
validation intervals. It recovers gains 1/1.12 and 1/0.91 and timestamp
corrections +40 and −60 ms. Each inlet supplies 23 g, at 300 and 320 K
respectively. At outlet 310.455 K the ten-second total changes from
+53.200 J to +0.070616 J. Independent 10 mg interval uncertainty gives
2.4443 J local standard deviation, so a small held-out residual alone
does not establish direction.

在 mass_balance.fit.offset_bounds_s 中按各入口名称给定时偏秒数上下界。
正号将流量计时间戳后移，在情形校时后施加。以出口流量计为参考，入口记录
须覆盖全部允许时偏。参数先列增益再列时偏，各组按 feed_order 排列。无法
区分物理输运时延和钟差。各支流宜独立变化，用平移后区间积分拟合质量平衡，
偏移导数为区间起点流率减终点流率。仅用训练段拟合，初值为单位增益和时偏
界限中点。碰界、秩不足或未收敛时不给修正量热。局部辨识可能有多解。

按修正时间重积分，以负流率斜率乘焓差求时偏灵敏度，传播增益和时偏的联合
局部协方差。此时方向下界依赖线性近似。合成例前八秒拟合，后两段留出，
恢复增益 1/1.12、1/0.91 和时偏 +40、−60 ms。两侧各 23 g，入口 300 和
320 K，出口 310.455 K。十秒热量从 +53.200 J 修正为 +0.070616 J。按逐段
独立 10 mg 误差，局部标准差达 2.4443 J，留出残差虽小仍难判定方向。无实测。

### Periodic ambiguity and withheld pulse / 周期多解与留出脉冲

```sh
python -m benchmarks.periodic_delay | os-physics --analysis calorimetry - --fields mass_balance/fit/training,mass_balance/fit/validated
python -m benchmarks.periodic_delay --periodic | os-physics --analysis calorimetry - --fields mass_balance/fit/attempts
PYTHONPATH=.:tests python -m unittest test_periodic_delay
```

For the delay fit add search with at least two offset_starts_s entries.
Each entry maps every feed to an initial offset inside its bounds.
Specify max_chi_square on the training data, max_holdout_rmse_kg on
the reserved intervals, deadband_J and sigma_multiplier. These are
nonnegative study inputs. attempts preserves every start, its status
and any fitted parameters, including rejected fits. Indices are
zero-based. Repeated convergence to one solution carries no extra
weight. The search cannot guarantee all minima have been found.

training keeps converged interior full-rank fits passing the training
threshold. validated also requires the holdout threshold. Each envelope
covers the same full history, intervals followed by their total. Across
accepted starts take the smallest and largest heat after subtracting
and adding sigma_multiplier times each local standard deviation.
Report a direction only if this whole range clears the deadband.
no_accepted_start yields no direction. The band is a sensitivity
check, without a probability guarantee. Use independent data for
further validation after choosing among fits. For fluid_study see
each sample's search separately. No probabilities are assigned to
optimizer starts and no single gain-adjusted mean is inferred.

The synthetic cold flow repeats every four seconds. The first eight
seconds support +0.04 and +4.04 s cold meter corrections. With
--periodic, both also predict the last four seconds and both give
−13.4304 J over 12 s. The default adds a 3 g triangular cold pulse
in the withheld portion. Now the two totals are +18.7302 and
−13.4304 J. The long offset misses 1.5 g in two of four intervals,
giving 1.06066 g RMSE. A 30 mg limit keeps only the shorter offset.
Its two-standard-deviation total range is +9.313 to +28.148 J.
Thresholds and input logs are synthetic.

在时偏拟合的 search 中给至少两组 offset_starts_s，各按入口名给界内初值。
指定训练卡方上限、留出质量均方根误差上限、热量判断门槛和局部标准差倍数。
attempts 按原顺序保留每次尝试及失效状态。training 按训练阈值筛选收敛、
满秩且未碰界的解。validated 另按留出阈值筛选。两者均报告完整历程，逐段后
附合计。对各保留解的热量加减指定倍数局部标准差后取总范围，整体越过门槛
才判方向。无合格解时不判。该范围无概率保证，有限初值不能保证找全多解。
用留出段筛选后需另取独立数据验证。各比热表情形分别查看 search，不按
初值次数分配概率。

合成冷流量周期四秒。前八秒同时支持 +0.04、+4.04 s。纯周期留出时两者
均通过，十二秒合计 −13.4304 J。默认在末四秒增加 3 g 三角脉冲，两解分别
预测 +18.7302 和 −13.4304 J。长时偏漏掉两段各 1.5 g，留出误差 1.06066 g，
超过假设的 30 mg。短时偏通过，两倍局部标准差下合计范围 +9.313 到
+28.148 J。无实测。

### Final validation and mixed inventory / 最终验证与混合存液量

```sh
python -m benchmarks.tank_validation | os-physics --analysis calorimetry - --fields mass_balance/fit/validated/indices,mass_balance/fit/attempts/0/test_rmse_kg,mass_balance/tank
PYTHONPATH=.:tests python -m unittest test_tank_validation
```

Add test_intervals under mass_balance.fit.search to reserve final
intervals separate from holdout. Both sets use zero-based indices.
Fit on the remainder. Screen starts with holdout, then read test_rmse_kg
on untouched discharge intervals. Selection never uses test errors.
Shared samples can still correlate these sets. Inspect the reported
covariance blocks, including holdout_test_covariance_kg2.

Optional mass_balance.tank checks an adiabatic, perfectly mixed liquid
inventory M with fixed inlet temperatures and prescribed linear rate
segments. Give source, initial_K, inventory_bounds_kg and independent
outlet noise sigma_K. Use consecutive final test intervals and direct
outlet temperature readings at every interval end. Assume calibrated
temperature channels without lag at the outlet or scenario shifts.
For each screened flow fit, hold the corrected rates fixed and estimate
log inventory from training temperatures. The specific enthalpy obeys

    M dH/dt = Σ ṁ_i(t) [H_i − H(t)].

Use an integrating factor on each linear segment and quadrature of
the weighted input. In stiff segments, input terms attenuated by
more than exp(−50) are discarded. Invert the table for temperatures.
errors_K are predicted minus observed. Report the local sensitivity
rank for all gains, offsets in seconds and log inventory, using the
training temperature rows alone and stacked with the whitened mass
rows. The default relative rank threshold is 1e−8. This diagnoses
local identifiability only. The inventory estimate conditions on
the chosen flow calibration.

In the synthetic 16 s run, use 8 s for fitting, 4 s to reject the
periodic alias and 4 s for a separate final pulse sequence. An
independent DOP853 integration of the temperature equation gives an
8 g inventory, with final temperature RMSE below 1e−8 K. Temperature
alone gives rank 4 of 5 because scaling all flows and inventory
together preserves the response. Adding the discharge measurements
gives rank 5. Changing the last observation by 1 K raises the final
RMSE to 0.5 K without changing inventory or selection.

在 search 下用 test_intervals 留出最终验证段，和用于筛选的 holdout
不重叠。两者都不参加拟合，最终段也不筛选。共用样本仍可能引入相关，
可检查交叉协方差。可选 mass_balance.tank 针对绝热完全混合、入口温度
恒定的单相液体。给来源、初温、存液量上下界和独立出口测温标准差。最终
段须连续至末尾，各段末直接测温，不含出口时延或额外温漂情形。按筛选后
流量和时偏，逐线性段积分比焓方程，用训练温度拟合存液量对数。检查所有
增益、时偏和存液量对数的局部灵敏度秩。估计条件为流量标定已知。

合成例依次用 8、4、4 秒拟合、筛选和验证，独立温度方程复算恢复 8 g，
最终均方根误差低于 1e−8 K。流量和存液量同比变化时温度不变，单用
温度秩为 4，加入出口质量记录后为 5。末个读数增加 1 K 后最终误差达
0.5 K，筛选与存液量不变。局部秩不保证全局唯一，无实测。

### Is wall temperature worth measuring? / 壁温观测有何用？

```sh
python -m benchmarks.tank_wall both | os-physics --analysis calorimetry - --fields mass_balance/tank/attempts/0
PYTHONPATH=.:tests python -m unittest test_tank_wall
```

Add wall to mass_balance.tank to fit inventory M, wall capacity C,
liquid-wall conductance G and outlet probe response τ together.
Use positive capacity_bounds_J_K, conductance_bounds_W_K and
response_bounds_s pairs. Start all three temperatures at initial_K.
Leave outlet.response_s unset. The outlet records now represent probe
temperature. Top-level calorimetry still uses those readings directly.
Use the tank result for inferred liquid temperature. The tank dynamics
are externally insulated with constant inlet temperatures.

    M dH(T)/dt = Σ ṁ_i [H_i − H(T)] − G (T − W)
    C dW/dt = G (T − W)
    τ dP/dt = T − P

Optionally supply wall_K at all interval ends with wall_sigma_K.
probe_intervals and wall_intervals select only training observations
by zero-based interval index. They default to all training intervals.
Full logs are still required. The fit uses independent reported noise
and forward sensitivities of these equations in log(M,C,G,τ) order.
Start at geometric midpoints of the bounds. Inspect rank and singular
values of noise-scaled training sensitivities at the fitted solution.
Failure to converge, bound hits and rank loss suppress parameter
estimates. Local covariance and test parameter standard deviations
condition on the flow fit and omit future observation noise, model
error and uncertainty of the initial temperature.

Compare sparse (three outlet readings), dense (eight outlet readings)
and both (three outlet plus five wall readings). The sparse case
cannot resolve four parameters. With 0.02 K assumed noise, dense
and both recover 8 g, 6 J/K, 2 W/K and 0.4 s from a separate synthetic
temperature-domain RK45 trace. Final probe RMSE is below 1e−7 K.
The smallest singular value rises from 1.19 to 2.08 when including
wall data. Peak test parameter standard deviation falls from 0.270
to 0.169 K for the **liquid** but rises from 0.0585 to 0.0680 K for
the **probe**. This comparison holds the number of training readings
fixed. It does not compare equipment costs.

在 mass_balance.tank 中加入 wall，给壁热容、液壁热导及出口探头时间常数
的正上下界，连同存液量一并拟合。三者初温相同，外界绝热。出口记录为探头
温度，不再另设 response_s。主量热结果仍使用原始探头读数，推断液温请看
混合箱结果。可给逐段末壁温 wall_K 及独立标准差 wall_sigma_K。按零基
probe_intervals 和 wall_intervals 选取训练读数，仍提供完整日志。对存液量、
壁热容、热导、响应时间的对数积分灵敏度方程。协方差和验证段参数标准差
仅计热学参数估计误差，给定流量标定，不含未来读数误差、初温或模型偏差。

合成输入由独立温度方程 RK45 生成。sparse 三个出口读数不足以辨识四参数。
dense 八个出口读数和 both 三个出口加五个壁温均恢复 8 g、6 J/K、2 W/K
与 0.4 s。假设测温标准差 0.02 K，加入壁温后最小奇异值由 1.19 升至
2.08。验证段液温预测的最大参数标准差由 0.270 降至 0.169 K，探头预测却
由 0.0585 升至 0.0680 K。训练读数总数相同，未比较设备成本，未实测。

### Reconcile transport and storage / 输运与储热核账

```sh
python -m benchmarks.tank_wall both | os-physics --analysis calorimetry - --fields mass_balance/tank/attempts/0/ledger/test
python -m benchmarks.tank_wall both --samples-per-s 8 | os-physics --analysis calorimetry - --fields mass_balance/tank/attempts/0/ledger/test
PYTHONPATH=.:tests python -m unittest test_tank_ledger
```

Each successful wall fit has a ledger with interval values, test totals
and full-window totals. Original CSV records stay intact. raw_log_J
retains the input log integral, and meter_adjusted_J uses the same
outlet temperatures with fitted feed gains and times. exported_J
integrates the fitted **liquid** enthalpy. Positive means net export.
Add liquid_storage_J and wall_storage_J to check the insulated system
imbalance. wall_transfer_J integrates G (T − W) and should equal wall
storage. Count that transfer only once.

The following differences sum to raw_log_J minus exported_J.

- meter_difference_J compares the input integral with meter adjustment.
- probe_residual_J compares meter-adjusted observations with the model
  probe sampled on the outlet log grid including the window boundaries.
- sampling_J compares that interpolated probe with continuous response.
- lag_J compares continuous probe and liquid enthalpy transport.

raw_direction uses the search deadband alone. model_direction widens
the modeled energy by the selected multiplier times local thermal
parameter standard deviation. For totals, sum storage sensitivities
before applying the covariance. This preserves shared fit errors.
It excludes flow calibration uncertainty, model discrepancy and
initial-condition uncertainty. Forward model agreement must be
checked on independent data.

On the four held-out seconds of the synthetic example the original
integral is +15.873 J. Adjusting the meters gives −6.601 J, and the
liquid model gives −5.857 J. Liquid and wall gain 1.986 and 3.871 J.
An independent temperature integration checks both storage terms.
Sampling at 8 Hz instead of 1 Hz changes sampling_J from −0.3785
to −0.00652 J. The −0.3653 J response effect remains. Thermal
parameter standard deviation is 0.3828 J for this test window.

成功拟合的壁体模型另给 ledger，逐段、最终验证段及全窗分别统计。原 CSV
与主量热读数不改。净带走为正。液温模型出口净输运加液体与壁体储热应为
零。壁体吸热通量积分用于复核壁体储热，勿重复计入。原始量热减模型净输运
分解为流量标定差、探头观测与模型采样差、采样插值差和探头动态差。原方向
仅按门槛判断，模型方向另计局部热学参数标准差倍数，合计先加灵敏度再传播
协方差。未计流量拟合、初态和模型误差。

合成末四秒原始 +15.873 J，流量计修正后 −6.601 J，拟合液温给出 −5.857 J。
液体和壁体分别储热 1.986 和 3.871 J。独立温度方程交叉核对。采样从 1 Hz
提高到 8 Hz，采样偏差由 −0.3785 降至 −0.00652 J，探头滞后仍为 −0.3653 J。
验证段局部热学参数标准差 0.3828 J。无实测。

### Shared errors after thermal refitting / 热学重辨识后的共同误差

```sh
python -m benchmarks.tank_joint | os-physics --analysis calorimetry - --fields mass_balance/tank/attempts/0/ledger/test/joint,mass_balance/tank/attempts/0/ledger/total/joint
python -m benchmarks.tank_joint --refit
```

Set mass_balance.tank.wall.joint_uncertainty to true to obtain
joint summaries for the final test and the whole window. Read
the 3×3 matrices in order of raw log energy, meter-adjusted energy
and modeled liquid export. The main log retains its original meter
settings. The fitted meter and modeled liquid share gain and timing
errors. Training probe errors also enter the measured log. Sum the
flow, probe and wall covariance contributions once. A contrast such
as adjusted minus export subtracts twice the cross covariance from
the sum of variances. direction applies the same multiplier and
deadband to each marginal standard deviation.

The discharge fit acts through both the liquid response and the
thermal parameters. With training residual Jacobians A in log thermal
parameters and B in meter parameters, the local refit derivative is
−pinv(A) B. Integrate the forward sensitivities including the negative
slope of each time-shifted meter. Use the same meter coordinates for
diagnostics and fit propagation. For each logged probe reading,
integrate cp times flow times its interpolation weight, splitting at
table crossings. Include the same reading when it enters the thermal
fit. Assume independent calibrated outlet temperature samples with
sigma_K, independent wall readings with wall_sigma_K and independent
discharge errors as specified in the mass fit. Timing and gain errors
are correlated through that fit. This is local Gauss–Newton propagation
at fixed delay selection. Exclude uncertain inlets, initial states,
table and model discrepancy. Compare scenarios individually.

In the synthetic test window the liquid export standard deviation
rises from 0.3828 J to 0.7804 J. Direct and refit flow contributions
of 0.0538 and 0.6263 J combine to 0.6801 J. The meter-adjusted log
and export have covariance +1.2043 J². Their difference has standard
deviation 1.1733 J versus 1.9456 J if treated as independent. At
two standard deviations the held-out model direction stays negative,
but the full-window direction is unresolved. The --refit command
perturbs each training mass by ±0.01 standard deviation and reruns
all 16 fits. Compare with flow_covariance_J2. Entries agree within
2e−6 J² on this example.

启用 mass_balance.tank.wall.joint_uncertainty 后，在最终验证段和全窗
分别给出原始量热、流量标定后量热及模型净输运的 3×3 协方差。流量拟合
既直接影响输运，又改变热学再拟合。按同一组增益和时偏传播两条路径，
对共用出口测温样本也保留日志积分和训练的交叉项。各测温样本假定独立，
采用给定的探头和壁温标准差。限固定时延解附近的一阶近似，不含入口、
初态、物性和模型偏差。

合成验证段净输运标准差由 0.3828 增至 0.7804 J。流量直接作用与重拟合
分别贡献 0.0538、0.6263 J，合计 0.6801 J。标定量热与模型净输运协方差
为 +1.2043 J²。二者差值标准差为 1.1733 J，若当作独立则为 1.9456 J。
取两倍标准差，验证段仍为负，全窗未定。--refit 对八个训练质量分别施加
正负 0.01 倍标准差并完整重拟合，流量协方差逐项差小于 2e−6 J²。无实测。

### Which initial temperatures matter? / 哪些初温值得测量？

```sh
python -m benchmarks.tank_initial liquid | os-physics --analysis calorimetry - --fields mass_balance/tank/attempts/0/initial_study/test,mass_balance/tank/attempts/0/initial_study/total
python -m benchmarks.tank_initial --verify
python -m benchmarks.tank_initial --screen
```

With wall.joint_uncertainty enabled, supply initial_study under tank
with source and samples. Each sample has positive probability, and
optional liquid_K, wall_K and probe_K at the start. Omitted values
default to initial_K. Keep all three in the table range. Probabilities
sum to one. Each selected meter fit is held fixed across startup states.
Refit the four thermal parameters on training observations, accounting
for distinct initial wall storage and probe response. Combine mean
conditional covariance with covariance of conditional means. No
probability is inferred from residuals. Check chi_square and final
probe errors before interpreting any scenario. A failed fit suppresses
the combined result and retains the per-sample statuses.

The synthetic screening compares full-window export. Independent
0.02 K observation noise gives 0.419 J local standard deviation.
Scaling the entire cp table by ±2% changes export by ±0.085 J in
magnitude. Opposite 2% changes of its endpoints leave one fit unresolved
and shift the other by −1.588 J, so this shape error is not bounded.
Changing the common initial temperature by ±0.1 K changes export by
as much as 2.153 J and gives large residuals. Separately applying
±0.1 K to liquid, wall or probe gives respective spans of 1.882,
1.381 and 0.0018 J. This comparison depends on assumed error sizes.

With equiprobable liquid starts at 309.9 and 310.1 K the modeled
held-out mean is −5.770 J with 0.960 J joint standard deviation.
The full-window result is −4.405 ± 2.842 J (one standard deviation).
At twice these deviations the test direction stays negative and the
full-window sign is unresolved. The verification command integrates
temperature and exported heat independently using each refitted
parameter set and the prescribed synthetic rates.

启用 wall.joint_uncertainty 后，在 tank 下给 initial_study 的来源和样本，
各样本给正概率及可选的初始液温、壁温和探头温度。缺省取 initial_K，
均在表内，概率合计为一。对每种初态用训练记录重新辨识四个热学参数，
合并条件协方差均值与条件均值间协方差。不按残差改概率，先检查卡方和验证
测温偏差。出现未解时保留各情形状态，停止汇总。

合成全窗净热量对照中，独立 0.02 K 测温误差给出局部标准差 0.419 J。
比热表整体 ±2% 变化影响约 0.085 J。两端反向变化 2% 时一例未解，另
一例偏 −1.588 J，尚无法限定表形误差。共同初温 ±0.1 K 影响最大达
2.153 J 且拟合残差较大。相同幅度分别改变液体、壁体、探头初温，两情形
差值为 1.882、1.381 和 0.0018 J。排序依赖假设。仅液体 309.9、310.1 K
等概率时，验证段 −5.770 J，联合标准差 0.960 J。全窗 −4.405 J，标准差
2.842 J。两倍标准差下验证为负、全窗未定。--verify 另以温度方程和规定
流量独立积分各情形热量。无实测。

### What stopped the cp fit? / 比热表扰动为何触界？

```sh
python -m benchmarks.tank_shape --emit -0.02 | os-physics --analysis calorimetry - --fields mass_balance/tank/attempts/0/diagnostic
python -m benchmarks.tank_shape
python -m benchmarks.tank_shape --floor 1
```

For unresolved wall fits, diagnostic records optimizer termination,
active bounds, rank or convergence failures, candidate values in SI and
the gradient of half the training chi-square in log parameters. The
candidate carries no fitted covariance or heat ledger. This also applies
within initial_study. A tilt of −0.02 raises cp at 290 K by 2% and
lowers it at 330 K by 2%. The Jacobian retains rank four but wall
capacity reaches its 2 J/K lower bound with a positive gradient
(+0.00833). The default study retains that failure and omits the mixture.

For sensitivity only, lowering the floor to 1 J/K gives 1.98335 J/K
and reduces chi-square from 4.56240 to 4.56233. With equal probability
on opposite tilts and fixed starts, add between-table variance to mean
joint variance from meters and thermometry. Test and total exports
are −5.861 ± 0.902 J and −4.336 ± 2.994 J (one standard deviation).
The table alone contributes 0.415 and 1.485 J respectively. At twice
the combined deviations only the test sign is resolved. These local
approximations ignore truncation near bounds and model error.

Reset the synthetic vessel to 310 K for a separate 295/325 K inlet run.
Keep prescribed rates and fitted parameters, integrate temperature
directly and compare with nominal truth. For negative and positive tilts
respectively, probe RMS errors at 13–16 s rise from 0.107/0.091 K
(300/320 K feeds) to 0.167/0.143 K. Full-run heat errors are +3.357
and −3.775 J. The wider inlet span exposes model bias despite small
changes in training cost. No measured validation or new fit uses this run.

壁体未解时 diagnostic 保留终止信息、触界方向、秩或收敛问题、SI 候选值
和训练卡方一半对对数参数的梯度。初态研究也保留诊断，不给候选解配协方差
或热账。290 K 比热升 2%、330 K 降 2% 时仍满秩，但壁热容触及 2 J/K
下限，梯度 +0.00833。默认研究保留失败，不汇总。仅作敏感性比较，改下限
至 1 J/K 后得到 1.98335 J/K，卡方从 4.56240 微降至 4.56233。

固定初态，反向扰动两例等权，表形标准差分别为 0.415、1.485 J。将表间
方差与流量及测温联合方差均值相加，留出 −5.861 ± 0.902 J，全窗
−4.336 ± 2.994 J（一个标准差）。两倍范围仅留出能判负。局部近似未含
近界截断或模型偏差。另从 310 K 开始独立积分温度方程，保持流量和拟合
参数，入口由 300/320 改为 295/325 K。两例在 13–16 秒相对标称真值的
探头均方根误差从 0.107/0.091 增至 0.167/0.143 K，全窗热量误差
+3.357、−3.775 J。扩大温差更容易辨别表形偏差。未用新记录拟合，均为合成。

### Shared wall calibration / 壁温计共同偏移

```sh
python -m benchmarks.tank_bias | os-physics --analysis calorimetry - --fields fluid_study/tank_summary
python -m benchmarks.tank_bias --floor 1 | os-physics --analysis calorimetry - --fields fluid_study/tank_summary
```

In each fluid_study sample, optional wall_shift_K adds the same
correction to every recorded wall temperature, including test readings.
The initial state stays fixed unless an initial_study is supplied.
Use wall_sigma_K for independent errors and keep this common offset
out of that noise budget. With joint_uncertainty, tank_summary multiplies
each scenario probability by its initial-state weights if present.
Failed fits or no validated meter solution count toward failed_probability.
Multiple validated meter solutions count toward ambiguous_probability.
Either prevents pooling. When all fits succeed, scenario_covariance_J2
captures differences between scenario means, including starts.
Add within_covariance_J2 for the reported total covariance across raw,
adjusted and modeled liquid export. The direction rule uses the search
multiplier and deadband.

The synthetic four equally weighted combinations of ±0.01 K wall
correction and opposing 2% cp tilts leave 25% unresolved at 2 J/K.
Dropping this failure would favor the positive tilt two to one.
Only in the separate 1 J/K sensitivity run do all four fit. Modeled
test and total export then give −5.860 ± 0.902 and −4.338 ± 2.992 J
(one standard deviation). These are assumed probabilities and local
conditional uncertainties. No empirical failure frequency is implied.

fluid_study 各样本的 wall_shift_K 同时加到训练和验证壁温记录上。初态
另由 initial_study 指定。wall_sigma_K 只给独立误差，避免重复计入共偏。
启用 joint_uncertainty 后，tank_summary 按情形概率与初态概率的乘积
汇总。热拟合失败或没有有效流量解归入 failed_probability，多个有效流量解
归入 ambiguous_probability。任一非零均不合并。全部成功时，情形间协方差
（含初态）加条件协方差均值，得到原始、标定和液体模型热量的总协方差。
方向沿用时延搜索的倍数与死区。

合成壁温修正 ±0.01 K 和两种比热表反向扰动 2% 等权组合，2 J/K 下限时
25% 未解。删除失败例会把正、负表形权重改为二比一。另设 1 J/K 下限
才全部成功，留出与全窗模型热量分别 −5.860 ± 0.902、−4.338 ± 2.992 J
（一个标准差）。概率为假设，条件误差为局部近似，无实测。

### Does wall heat loss change the decision? / 壁面漏热会改变判断吗？

```sh
python -m benchmarks.tank_bath --leak .01 | os-physics --analysis calorimetry - --fields mass_balance/tank/attempts/0/ledger/total
python -m benchmarks.tank_bath --leak .01 --omit | os-physics --analysis calorimetry - --fields mass_balance/tank/attempts/0/ledger/total
python -m benchmarks.tank_bath --omit | os-physics --analysis calorimetry - --fields mass_balance/tank/attempts/0/diagnostic
```

Optional mass_balance.tank.wall.bath specifies source, constant
temperature_K and nonnegative conductance_W_K. Keep the bath within
the table so the passive system stays in range. Omission means insulated.
The wall receives heat from the liquid and loses G(Twall − Tbath)
to the bath. Positive bath_loss_J leaves the vessel. Export plus bath
loss plus both storage changes should vanish each interval. The loss
and its derivatives enter the energy balance and export covariance.
This assumes known bath properties and excludes their uncertainty.

At 300 K and 0.01 W/K, independent synthetic temperature integration
gives 1.608 J bath loss in 16 s. The fitted export is −5.269 ± 1.292 J
(one joint standard deviation). Assuming insulation on the same data
yields −4.613 ± 2.962 J. At two standard deviations this changes the
decision from negative to unresolved. At 0.04 W/K omission instead
drives capacity to its upper bound, with training chi-square 172.94.
These outcomes depend on the chosen excitation and bounds.

可选 mass_balance.tank.wall.bath 给来源 source、表内恒温 temperature_K
及非负热导 conductance_W_K。表内限制使被动系统温度保持在范围内，默认绝热。
壁体从液体吸热，按热导乘壁温减浴温的温差向外散热。bath_loss_J 正值表示
流出。逐段净输运、漏热与两项储能变化之和应为零。联合传播包含漏热对拟合
参数和流量的导数，未计入热浴边界本身的不确定度。

300 K、0.01 W/K 时独立合成温度积分给出 16 秒漏热 1.608 J，拟合净输运
−5.269 ± 1.292 J（联合标准差）。相同记录按绝热拟合得到 −4.613 ± 2.962 J。
两倍标准差下从负变为未定。0.04 W/K 时漏掉热浴使壁热容触及上限，训练卡方
172.94。结论依赖激励和给定边界，未实测。

### Shared wall and bath fit / 多热浴联合辨识

```sh
python -m benchmarks.tank_baths | python -m os_physics.tank_baths
```

Call `os_physics.tank_baths.solve(**data)` with the generated schema.
Repeat the same inlet temperatures and calibrated mass rates (one row per
inlet, linear between knots), starting liquid, wall and probe at initial_K.
Supply wall and probe readings at interval ends with independent known
standard deviations sigma_K in that order. The five positive shared
parameters are liquid inventory, wall heat capacity, liquid-wall conductance,
probe time constant and wall-bath conductance. Bounds exclude insulation.
Fit log parameters from the geometric midpoint. Training excludes the
entire holdout. Each bath_shifts_K row adds corrections in training order
followed by the holdout, with a full refit. Conditional log covariance
uses the whitened tangent matrix in parameter_order. Rank counts singular
values above rtol times the larger of unity and the leading value. A bound,
deficient rank or optimizer failure leaves an unresolved candidate. No
scenario probabilities, meter, initial state or fluid uncertainty are inferred.

The independent temperature ODE supplies noiseless synthetic data with
temperature-dependent specific heat. At 300 and 320 K the enthalpy solver
recovers 6 J/K and 0.04 W/K. With assumed 0.02 K errors their local log
standard deviations are 0.046 and 0.035. At 296 K the 16 s liquid export
is −9.945 J and bath loss +8.844 J. Moving the training baths apart by
0.2 K each yields chi-square 0.000234 for 64 readings, yet loss conductance
falls to 0.03921 W/K and held-out export shifts by +0.111 J. This bias
depends on the assumed temperature errors. The fit is local.

每次试验给定相同的入口温度、逐入口分段线性质量流率和三节点共同初温。
逐段末记录壁温与探头温度，sigma_K 按此顺序给出独立标准差。使用正数
边界的几何中点起步，联合拟合液体质量、壁热容、液壁热导、探头时间常数和
壁浴热导的对数，绝热情形不在范围内。bath_shifts_K 每行依次修正训练和
整组留出浴温，逐行重拟合。留出数据不参与训练。条件对数协方差按
parameter_order 排列。秩阈值为 rtol 乘以首奇异值和 1 中的大者。触界、
缺秩或优化失败时只给候选解。不估计情形概率、流量、初态和物性误差。

独立温度方程生成变比热无噪声合成记录。300 和 320 K 下焓法恢复
6 J/K 和 0.04 W/K，假设 0.02 K 读数误差时局部对数标准差为 0.046、
0.035。296 K 留出 16 秒净输运 −9.945 J、漏热 +8.844 J。训练浴温分别
向外偏 0.2 K，64 项读数的训练卡方仅 0.000234，但热导降至 0.03921 W/K，
留出净输运偏 +0.111 J。偏差取决于温标假设，未实测。

#### Predicted total heat / 留出总热量

For each fit, sum the gradients over the full holdout before propagating
the shared parameter covariance. In heat_order the totals are net liquid
export and bath loss. Both are positive outward. The optional positive
probabilities vector sums to one. With any unresolved probability the
summary omits pooled moments. Otherwise it adds the average conditional
covariance to the covariance between scenario means. The example assigns
0.5, 0.2 and 0.3 to nominal, common +0.2 K and spread bath corrections.
The two totals are −9.896 ± 0.239 and +8.769 ± 0.319 J (one standard
deviation), with covariance −0.07565 J². Ignoring their anticorrelation
would inflate uncertainty in the net storage change. This predicts
physical heat conditional on known flows, without noise from holdout sensors.

先对整个留出窗口累加梯度，再传播共用拟合参数的协方差。heat_order 依次为
液体净输运与热浴漏热，流出为正。可选 probabilities 取正且和为一。任一
情形未解则保留未解概率，不合并。全部求解时合并条件协方差均值和情形间
协方差。示例赋予标称、共同升高 0.2 K 和拉大训练浴温差三种情形
0.5、0.2、0.3 权重，留出热量分别为 −9.896 ± 0.239、+8.769 ± 0.319 J
（一倍标准差），协方差 −0.07565 J²。忽略负相关会高估总储能变化的不确定度。
给定流量，预测物理热量，未加留出仪表噪声。

#### Joint input errors / 联合输入误差

```sh
python -m benchmarks.tank_inputs | python -m os_physics.tank_baths
```

Optional `input_corrections` pairs one object with each row of `bath_shifts_K`.
Use `rate_factors` for a positive multiplier per inlet shared across runs,
`initial_shifts_K` for additive liquid, wall and probe offsets in that order
per run (holdout last), and `fluid` for a replacement specific heat table
with its source. Omitted keys retain nominal inputs. Rows encode joint
hypotheses. Weights are supplied, with no likelihood update. This excludes
time-varying flow errors and temperature readout drift.

A common flow multiplier f and specific heat multiplier k leave all
temperatures invariant when inventory scales by f and wall capacity and
both conductances scale by fk. Every term in the liquid and wall energy
balances scales by fk. Probe lag stays fixed. Independent information on
the absolute scale is essential even with multiple baths and conditional
rank five. The synthetic second row uses f = 1.02 and k = 1.03. Export
moves from −9.945 to −10.448 J with indistinguishable temperatures.
Two further rows combine opposing inlet errors, tilted tables, initial
offsets and bath shifts. At equal weights export variance is 0.05681 J²
within scenarios plus 0.31117 J² between them. An independent temperature
ODE checks the third holdout given its fitted parameters.

可选 `input_corrections` 与 `bath_shifts_K` 逐行配对。每行可给跨试验
共用的逐入口正倍率 `rate_factors`、按试验排列的液体、壁和探头初温
加性修正 `initial_shifts_K`（留出排最后），以及注明来源的替代比热表
`fluid`。缺省沿用标称输入。联合情形权重由使用者指定，不按似然更新。
未覆盖时变流量误差及测温漂移。

流率同乘 f，比热同乘 k，若液体质量乘 f，壁热容和两个热导乘 fk，
液体和壁热平衡各项均乘 fk，探头时间常数不变，所有温度不变。
多浴条件秩为五仍需独立绝对尺度依据。合成第二行 f = 1.02、k = 1.03，
净输运由 −9.945 变为 −10.448 J，温度无法区分。另两行同时改变入口
相对流率、比热斜率、初温与浴温。四行等权时净输运方差由条件方差均值
0.05681 J²及情形间方差 0.31117 J² 组成。
给定第三行拟合参数，以独立温度方程核对留出预测。

#### Weighing and known heat / 称重与已知热输入

```sh
python -m benchmarks.tank_scale | python -m os_physics.tank_scale
python -m benchmarks.tank_scale --unheated | python -m os_physics.tank_scale
python -m benchmarks.tank_scale --unweighed | python -m os_physics.tank_scale
python -m benchmarks.tank_scale --unheated --unweighed | python -m os_physics.tank_scale
```

Call `os_physics.tank_scale.solve(**data)` for the shared time grid, inlet
temperatures, nominal cp table and rates, training baths and holdout above.
Use fixed initial and bath temperatures without scenario corrections. At knot i
all inlet rates have the same unknown multiplier f d^sᵢ where s is the supplied
`drift_shape` and d is `drift_gain`. Linearly interpolate the corrected rates.
The true cp is k times the table. Divide both energy equations by fk. Fit
liquid mass over f, wall capacity and both conductances over fk, probe lag,
and d. Use positive bounds on these combinations as in the generator.
A known training heater adds one parameter fk via the forcing P/(fk).
Supply exact nonnegative power deposited directly in liquid per interval
as `heater_W` in each run (default zero). To stay inside the cp table, the
smallest allowed flows at both endpoints must carry this power at the
upper table temperature. A heated holdout requires heated training.

| Exact input / 精确输入 | Absolute quantities identified given local full rank / 局部满秩下的绝对量 |
|---|---|
| Neither / 无 | Only normalized heat and relative gain / 归一化热量、相对倍率 |
| Liquid `inventory_kg` / 液体质量 | f and corrected flows / 流率倍率及修正流率 |
| Heater / 入液功率 | fk and heat / 热量倍率及热量 |
| Both / 两者 | Also k / 另得比热倍率 |

The generated 8 g case fits 64 noiseless synthetic wall and probe observations
at two baths. At local rank seven it recovers f = 1.02, d = 1.04 and k = 1.03.
For the third bath, 56 J input gives 39.410 J liquid net export, 9.161 J
bath loss, 5.379 J liquid and 2.050 J wall storage. The generator integrates
a separate temperature equation and accumulates both outgoing energies.
`holdout.heat_over_fk` replaces `holdout.heat` without heating. In either
block the covariance uses full-window net export and bath loss, in that order,
in the same normalization. Conditional linearized standard deviations are
0.311 and 0.281 J with both anchors and independent 0.02 K sensor errors.
`gain_std` includes drift and scale correlation. Single-start log fits from
geometric bound centers cannot prove uniqueness. Constant s is confounded
with f and results in an unresolved fit. Arbitrary drift, heater efficiency,
mass uncertainty and cp shape errors are outside this study.

`os_physics.tank_scale.solve(**data)` 共用上述时间、入口、标称比热和流率、
训练及留出浴数据，固定初温与浴温，不加情形修正。各入口在第 i 个节点同乘
f d^sᵢ，再线性插值。s 由 `drift_shape` 给出，d 为 `drift_gain`。比热为
表值的 k 倍。两条能量方程除以 fk，拟合液量除以 f、壁热容与两热导分别
除以 fk、探头时间常数及 d。正数界限见生成器。各次试验按区间给定精确
入液电热功率 `heater_W`，非负，缺省为零。训练时加热，方程出现 P/(fk)，
可增拟 fk。为防越出物性表，两端最小许可流率在表温上限均须能带走此功率。
只在留出加热无法推断 fk，程序拒绝该输入。

合成 8 g 例以两浴 64 个无噪声壁温、探头示值拟合，局部秩七，恢复
f = 1.02、d = 1.04、k = 1.03。第三浴输入 56 J，液体净输运 39.410 J，
漏热 9.161 J，液体和壁储热分别为 5.379、2.050 J。独立温度方程生成观测
并积分两项流出热量。未加热时只报 `holdout.heat_over_fk`。热量协方差
对应同一尺度全窗净输运和漏热。双锚点、独立测温标准差 0.02 K 时，线性化
条件标准差分别为 0.311、0.281 J。倍率标准差含漂移和尺度相关性。单一几何
中心初值不能证明唯一；常量 s 与 f 混淆，保留未解。未覆盖任意漂移、
加热效率、称重误差和比热形状误差。

#### Correlated mass and power errors / 称重与入液功率联合误差

```sh
python -m benchmarks.tank_scale --anchors | python -m os_physics.tank_scale
```

With both anchors, supply optional `anchor_scenarios` rows of positive
[probability, actual/nominal liquid mass, actual/nominal deposited power].
Probabilities must sum to one. Each pair (u,v) applies across all times
and runs independently of sensor errors. The same temperatures follow
when f scales by u, k by v/u, and wall capacity, conductances and all
heat terms by v. This exact symmetry leaves probabilities unchanged.
All original fields remain nominal. Bounds apply to the nominal fit,
so the equivalent physical fk bounds scale by v. In `anchors`, read
`values` in input order and columns in `order`. Covariance entries use
products of column units. Add within-scenario linearized fit covariance
to between-scenario covariance. The example uses equal weights on
(0.99, 0.96) and (1.01, 1). Export becomes 38.622 ± 0.845 J (one standard
deviation). Heater minus export minus bath loss has standard deviation
0.168 J including their correlations. Individual anchor refits check the
transformation with the same solver. Unknown power timing or heat
diverted into the wall needs a different model.

双锚点时可给 `anchor_scenarios`，每行依次为概率、实际液量与标称值之比 u、
实际入液功率与标称值之比 v，均取正，概率和为一。跨试验全程共用，与测温
误差独立。f 乘 u，k 乘 v/u，壁热容、热导及各项热量乘 v 后温度不变，概率
无需更新。原字段仍为标称结果。界限按标称拟合，等效实际 fk 界限乘 v。
`anchors.values` 行对应输入，列按 `order`，协方差用对应单位乘积，包含
情形内线性化拟合误差和情形间差异。合成例等权取 (0.99, 0.96)、(1.01, 1)，
净输运为 38.622 ± 0.845 J（一倍标准差）。考虑相关性，入液电热减去净输运
和漏热的标准差为 0.168 J。逐情形重拟合仅为同求解器核对。未覆盖功率时序
误差或加热器直接向壁分流。

#### Time-varying heater efficiency and drift mismatch / 时变加热效率与漂移失配

```sh
python -m benchmarks.tank_drift
python -m benchmarks.tank_drift --emit | os-physics --analysis tank_scale - --fields holdout/input_J,holdout/heat
```

In each training or holdout run, optionally supply two arrays of fractions
in [0,1], one value per interval. With electrical input P = `heater_W`,
`heater_efficiency` η (default 1) deposits ηP in the tank and `wall_share`
w (default 0) directs wηP to the wall. The liquid receives (1−w)ηP.
Bypass (1−η)P never returns. The defaults retain the deposited-liquid
convention. `holdout.input_J` records electrical, liquid, wall and bypass
energy per interval when either option is supplied. `heat.heater_J` counts
liquid plus wall. Any common power factor in `anchor_scenarios` scales
both deposits together. Excitation requires positive deposited power.
A conservative check bounds wall temperature above the table ceiling
using peak wall input, minimum conductances and the hottest permitted
liquid, then checks the worst return flux even during heater-off intervals.
This can reject otherwise feasible inputs.

训练浴与留出浴均可逐段给两组 [0,1] 分数。电功率 P 为 `heater_W`，
`heater_efficiency` η 缺省 1，`wall_share` w 缺省 0。液体得 (1−w)ηP，
壁得 wηP，旁路 (1−η)P 不回流。缺省沿用直接入液约定。给任一数组时，
`holdout.input_J` 逐段列电能、入液、入壁及旁路能量，`heat.heater_J`
只计入液和入壁之和。共用功率倍率同时缩放这两项。只有正沉积功率才算激励。
按最大入壁功率、最小热导和液温表上限估计壁温上界，即使断电后也检查
回热能否被流体带走。该保守判据可能拒绝可行输入。

For the noiseless synthetic case, an independent temperature ODE generates
the data. Heater efficiency rises in training and falls in the holdout.
Of 56 J electrical, 44.42669 J enters liquid and 6.28831 J enters the wall.
Net export is 33.75809 J. Each row changes one assumption and refits the
same 64 training temperatures. The imposed 0.02 K errors only set weights
and conditional linearized uncertainty.
合成无噪声数据由独立温度方程生成。训练时效率上升，留出时下降。
电能 56 J，入液 44.42669 J，入壁 6.28831 J，净输运 33.75809 J。
逐项改变假设后重拟合同一组 64 个训练温度。假设的 0.02 K 测温误差
只用于权重和线性化条件标准差。

| Assumption / 假设 | χ² | Rank / 秩 | Export error / 净输运误差 J | Conditional σ / 条件标准差 J |
|---|---:|---:|---:|---:|
| Specified / 给定真值形状 | <1e−12 | 7 | <1e−8 absolute / 绝对值 | 0.175 |
| Linear drift shape / 线性漂移形状 | 1.65 | 7 | +0.012 | 0.176 |
| η = 0.9 | 57.17 | 7 | −0.946 | 0.183 |
| w = 0 | 1700.07 | 7 | +1.275 | 0.268 |
| Constant drift shape / 常量漂移形状 | 22.78 | 6 | unresolved / 未解 | — |

Full rank can coexist with bias above five conditional standard deviations.
The efficiency and wall share schedules are prescribed. Estimating both
freely would need additional evidence for absolute power.
局部满秩仍可能出现超过五倍条件标准差的偏差。此处效率与分流均为给定
时序。若同时自由估计，绝对功率尺度仍需独立约束。

#### Which power readings constrain efficiency? / 哪些功率读数能约束效率？

```sh
python -m benchmarks.tank_power
python -m benchmarks.tank_power --emit | python -m os_physics --analysis tank_scale - --fields rank,efficiency,power_residual_sigma
```

Use `efficiency_fit` in place of both prescribed `heater_efficiency` and
`anchor_scenarios`. For each run (training then holdout) and interval,
`weights` gives nonnegative coefficients summing to one. Their dot product
with fitted fractions `eta_0`, `eta_1`, … gives the interval efficiency.
Set positive increasing bounds up to one on each fraction. Sharing columns
shares parameters across runs. By default wall share stays fixed. The table check
assumes unit efficiency throughout.

Each row of `readings` gives zero-based run and interval, independently
observed total deposited power in W and positive standard deviation in W.
Use [] for no readings. All power rows enter the fit, including any in the
holdout. Only the holdout **temperatures** are withheld. Errors are assumed
independent. `power_residual_sigma` gives predicted minus observed divided
by standard deviation. Total χ² includes `power_chi_square`. Export and
bath loss covariance includes local efficiency uncertainty and correlation
with thermal parameters. It excludes uncertainty in the chosen basis.

用 `efficiency_fit` 替代指定效率和锚点情形。`weights` 按试验（先训练后留出）、
区间、参数排列。每段以非负且和为一的权重对 `eta_0`、`eta_1` 等取加权平均。
各参数给正递增界限，上限不超过一。共用列即可跨试验共享参数。分流默认已知，
按效率一检查物性表范围。`readings` 每行给从零起的试验号、区间号、
独立观测的总沉积功率和正标准差（W），无读数给空数组。所有功率读数参与
拟合，留出的是第三浴温度。假定误差独立，`power_residual_sigma` 是预测减
观测再除标准差，总 χ² 包含功率项。净输运和漏热协方差含效率参数局部误差
及其与热参数的相关性，未含基函数选择误差。

The synthetic case above uses separate profiles for training and holdout,
linear between knots on the interval midpoint grid. Sample deposited power
at (0,0), (2,0), (2,12) with assumed σ = 0.04 W. No noise was added.
合成例沿用上节独立温度方程。训练两浴共用一条曲线，第三浴另用一条，
区间中点网格上分段线性。功率取 (0,0)、(2,0)、(2,12)，假定标准差
0.04 W，未加噪声。

| Knots per profile / 每条曲线节点数 | Rank / 秩 | Export error / 净输运误差 J | σ / J |
|---|---:|---:|---:|
| 1 | 9/9 | +0.453 | 0.251 |
| 2 | 11/11 | <1e−8 absolute / 绝对值 | 0.257 |
| 2 without (0,0) / 去掉 (0,0) | 10/11 | unresolved / 未解 | — |
| 3 | 12/13 | unresolved / 未解 | — |
| 3 adding (2,6) / 加测 (2,6) | 13/13 | <1e−8 absolute / 绝对值 | 0.245 |

A constant per profile gives power χ² = 220.5 despite full rank.
Removing the training reading allows training efficiency and fk to
scale together. Two holdout readings cannot identify three independent
holdout coefficients. Rank tests are local and do not establish uniqueness.
每条曲线取常数时虽满秩，功率 χ² 达 220.5。去掉训练浴功率读数，
训练效率可与 fk 同比例变化。留出浴两个读数无法确定三个独立系数。
局部秩检验不能证明唯一。

### Common power-meter zero / 功率计共同零偏

Set `efficiency_fit.fit_zero` to true to model each reading as total
deposited watts plus one unknown constant zero and independent Gaussian
error. Whiten by the specified standard deviations. Project the residual
and efficiency Jacobian orthogonally off the inverse-noise vector.
This removes one effective observation. Reported rank refers to the
remaining parameter columns. On an unresolved fit `profiled_zero_W`
is only a candidate. For a resolved fit `zero_std_W` combines conditional
meter variance with propagated parameter covariance. Gain errors and
zero drift are excluded.

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.tank_zero`. An unmodelled
+0.16 W offset gives a near-zero residual yet overestimates synthetic
holdout transport by 0.723 J. Freeing the offset drops rank to 10/11.
Adding a heater-off reading at 0.02 W standard deviation restores rank
11/11, with linearized transport standard deviation 0.273 J. Heater-off
means zero deposited power by assumption. Holdout temperatures are
reserved, while some holdout power readings enter the fit.

令 efficiency_fit.fit_zero 为真，沉积功率观测共用一个加性零偏，误差独立。
按标准差白化后，从残差和灵敏度中投影去除共同零偏方向，有效观测少一个。
秩按余下参数列计。未解时零偏仅为候选，已解时标准差含条件方差和参数传播。
不含增益或零点漂移。合成 +0.16 W 共偏若忽略，残差近零仍高估留出净输运
0.723 J。拟合共偏时秩为 10/11，补一次已知零沉积的停热读数后恢复到 11/11，
净输运线性化标准差 0.273 J。留出温度，仍取部分留出段功率读数。

### Fit wall deposition / 估计壁面分流

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.tank_split
python -m benchmarks.tank_split --emit | python -m os_physics --analysis tank_scale - --fields rank,wall_share/2,wall_share_std/2,profiled_zero_W
```

Supply `efficiency_fit.wall_weights` in place of every prescribed
`wall_share`. Use the same run and interval dimensions as `weights`,
with independent nonnegative basis rows summing to one and bounds
0 < lower < upper ≤ 1 on `share_0`, `share_1`, … . Each row times the
share coefficients gives the fraction of **deposited** watts reaching
the wall. The remainder heats liquid. The table guard takes separate
upper bounds for the two inputs at unit efficiency. Fitted `wall_share`
and its local `wall_share_std` are dimensionless per run and interval.
Uncertainty in the share enters transport and loss covariance through
the coupled temperatures. Total deposited power has zero direct
sensitivity to this split.

用 `efficiency_fit.wall_weights` 替代各浴指定的 `wall_share`。试验和区间
维度同 `weights`，分流可用不同基函数。各行非负且和为一，对分流系数
`share_0`、`share_1` 等加权得到壁面分得的沉积功率比例，余量进入液体。
各系数给正递增界限，上限不超过一。物性表检查在效率为一时分别取两路
输入上界。按试验和区间输出无量纲比例及局部线性化标准差。分流通过
耦合温度影响输运和漏热协方差，对总沉积功率没有直接影响。

The synthetic zero-offset study above with a heater-off reading gives
the following results when wall deposition is also unknown. The independent
temperature equations prescribe a common linear decrease from 0.1575 to
0.0825. Holdout temperatures are excluded. Local standard deviations
condition on the selected basis. A full rank alone cannot validate that basis.

沿用上节含停热读数的合成共偏算例。独立温度方程设各浴壁面比例均从
0.1575 线性降至 0.0825。留出浴温度不参与拟合。标准差以所选基函数
为条件，局部满秩无法证明基函数适用。

| Share basis / 分流模型 | Rank / 秩 | Holdout export error / 留出输运误差 J | σ / J |
|---|---:|---:|---:|
| Shared constant / 共用常数 | 12/12 | +0.217 | 0.378 |
| Shared linear / 共用线性 | 13/13 | <1e−8 absolute / 绝对值 | 0.382 |
| Separate holdout line / 留出浴独立直线 | 13/15 | unresolved / 未解 | — |

Training wall and probe temperatures constrain the shared split. Total
power readings alone leave both holdout-only coefficients unobserved.
训练浴壁温和探头温度能约束共用分流。单凭总功率观测无法确定留出浴
独有的两个系数。

### Missing pulse shapes / 漏掉的脉冲形状

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.tank_mismatch` generates
independent temperature ODE observations. In the third bath only, add
a triangular change to efficiency (−0.06 peak), wall share (+0.06), or
both. The tent vanishes at intervals 0 and 12, where deposited power is
observed, and peaks at 6. All four cases have identical fit inputs and
rank 13/13. Predicted minus integrated export errors are respectively
+1.3003, +0.1641, +1.4572 J versus a control within 1 nJ. The local
0.382 J standard deviation excludes this shape uncertainty.

A third power sample at interval 6 exposes the linear efficiency error
(power χ² = 96). Adding an efficiency knot without that sample gives rank
13/14. Adding both fits all power samples but leaves 0.0432 K wall RMSE
and +0.1569 J export error. The fitted segments interpolate the powered
intervals, with the last segment extending to 15 after heating stops.
Holdout temperatures never enter calibration. The power samples do.
Use `--emit | os-physics --analysis tank_scale -` for the joint two-meter
case. All values are synthetic.

运行上述脚本。只在第三浴的效率、壁面分流比例或两者上叠加三角变化，
第 6 段分别达 −0.06、+0.06，在功率采样段 0、12 为零。独立温度方程
积分生成观测。含无扰动对照的四种情形拟合输入完全相同，秩均为 13/13。
预测净输运减积分值依次为 +1.3003、+0.1641、+1.4572 J，对照差小于 1 nJ。
局部标准差 0.382 J 未含形状误差。第 6 段补功率读数使线性假设的功率
χ² 达 96。仅补效率节点时秩 13/14。两者都补可重现功率，但壁温均方根
误差仍有 0.0432 K，净输运仍偏高 0.1569 J。末段拟合延伸至停热后的
第 15 段。留出温度不参与拟合，功率读数参与。全部为合成对照。

### Direct heater deposition on the wall / 壁面直接吸热功率

In `tank_scale`, optionally add `wall_readings` next to `wall_weights`
inside `efficiency_fit`. Each row gives zero-based run index (holdout
last), zero-based interval, direct heater power deposited on the wall
in W and positive independent standard deviation in W. The predicted
reading is electrical power × efficiency × wall share, before heat
exchange with the fluid and surroundings. By default supply an independently
zeroed meter. Only total-power readings use `fit_zero`. Both sets of
readings enter calibration, including in the holdout run. Inspect
`wall_power_residual_sigma` and `wall_power_chi_square` separately from
the total-power diagnostics. Do not double count correlated readings.

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.tank_wall_meter
python -m benchmarks.tank_wall_meter --emit | os-physics --analysis tank_scale - --fields rank,wall_power_chi_square,holdout/wall_rmse_K
```

The synthetic third bath above now has its own wall profile. With just
two wall readings the three-knot run was unresolved (16/17 and the
50-evaluation limit reached). With three readings a two-knot model
fits numerically but gives wall χ² ≈ 247. Three knots recover the
synthetic export within 1 nJ with rank 17/17. The shape between
observations still depends on interpolation. This is a noiseless
comparison to an independent numerical integration.

在 `efficiency_fit` 内与 `wall_weights` 并列给出可选 `wall_readings`。
每行依次给从零起算的试验编号（留出排最后）、从零起算的时段、直接沉积
于壁面的加热功率和独立正标准差（均为 W）。模型为电功率乘效率乘壁面
分流比例，尚未计入与流体和环境的换热。默认壁面功率计已独立校零，仅总功率计
使用 `fit_zero`。两组功率读数均参与标定，包括留出试验。相关读数不可当作
独立信息重复使用。壁面标准化残差与 χ² 单独输出。上例第三浴独立拟合
壁面分流，两次壁面观测时三节点未解，秩 16/17 且达到 50 次求值上限。
三次观测时两节点虽可拟合，壁面 χ² 约 247。三节点时秩 17/17，与独立
积分净输运差小于 1 nJ。无噪合成对照，观测之间的形状仍依赖插值。

### Correlated power readings / 功率观测相关性

For known Gaussian error correlations across pulses and meters, put
`power_correlation` inside `efficiency_fit`. Supply a symmetric positive
definite correlation matrix with unit diagonal in the order of
`readings` followed by `wall_readings`. Keep the marginal standard
deviations in W in the rows. This replaces independence among power
readings only. Temperature errors remain independent of them.
Whitening precedes fitting the common zero of the total meter.
In this mode the two residual arrays are Cholesky innovations in input
order. Wall contributions are conditional on total readings. Their
separate χ² values sum to `joint_power_chi_square`. Use the joint value
for comparisons. Omission retains the independent calculation.

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.tank_correlated`.
Changing all off-diagonal correlations from 0 to 0.75 lowers the local
export standard deviation from 0.342 to 0.307 J under the matching model.
The wrong wall shape instead gives joint power χ² of 268 and 1071.
The readings are synthetic and noiseless. Changing the assumed noise
model reweights contrasts. No correlation was estimated from data.

在 `efficiency_fit` 内可选给出 `power_correlation`，按总功率读数在先、
壁面直接功率读数在后的顺序输入对称正定、对角为一的相关矩阵。
各行仍给边际标准差（W）。仅改变功率观测间的独立假设，与温度误差仍独立。
先白化，再拟合总功率表共同零点。此时两组标准化残差为依输入顺序计算的
Cholesky 新息，壁面项以总功率为条件。两组 χ² 之和为
`joint_power_chi_square`，用于整体比较。省略矩阵沿用独立计算。

运行上述脚本将所有非对角相关系数从 0 改为 0.75。正确形状下净输运
局部标准差从 0.342 降至 0.307 J，壁面形状错误时联合功率 χ² 从 268
升至 1071。合成读数未加噪声，改变假设只改变对比量权重，未从数据估计相关性。

### Two drifting meter baselines / 双表零位和漂移

Inside `efficiency_fit`, use `fit_zero` for the total meter and
`fit_wall_zero` for the wall meter (both default to false). For either
enabled meter, optionally add `meter_time_s` or `wall_meter_time_s`,
respectively. Give one finite time per corresponding reading in input
order, spanning at least two times. Use seconds relative to a fixed
origin across runs, including downtime. Each meter then reads deposited
power plus its own zero in W plus slope in W/s times that time.
Omitting times fits a constant zero. This model assumes stable gains,
a linear baseline without resets and known error covariance.

QR projects the whitened residual and derivatives off these columns.
Each fitted column consumes one effective observation. Rank describes
the remaining physical fit. Inspect `profiled_zero_W`, `profiled_drift_W_s`
and their `profiled_wall_*` counterparts. For fits using wall zero or
drift, `baseline_covariance` follows `baseline_order` in the indicated
units and includes local parameter uncertainty. Unresolved candidates
have no covariance or holdout prediction.

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.tank_meter_drift
python -m benchmarks.tank_meter_drift --emit | os-physics --analysis tank_scale - --fields rank,profiled_wall_drift_W_s
```

In this synthetic case, two total-meter heater-off samples are fixed.
With 0, 1 and 2 wall-meter heater-off samples the ranks are 15, 16 and
17 of 17. Only the last recovers the injected offsets (+0.16, −0.06 W)
and slopes (+2, −1 mW/s) and agrees with independent temperature
integration within 1 nJ on export. Ignoring both slopes still gives
full rank but joint power χ² = 24.14 and export error +0.333 J.
Power data include the test bath. Its temperatures are withheld.

在 `efficiency_fit` 中分别用 `fit_zero` 和 `fit_wall_zero` 开启总表、
壁面表零位拟合，默认均关闭。开启后分别可给 `meter_time_s`、
`wall_meter_time_s`，与对应读数逐行对齐，全程相对固定原点计秒，
包括停机时间，至少两个不同时刻。示值等于沉积功率加各表零位（W）
和斜率（W/s）乘时间。省略时间只拟合常量零位。假定增益不变、
线性漂移、无中途重置、误差协方差已知。白化后用 QR 消去基准项，
每项消耗一个有效观测。秩按剩余物理参数计算。涉及壁面零位或漂移时，
按 `baseline_order` 返回含局部参数不确定度的基准协方差。未解只报候选，
不报协方差及留出预测。

上述合成算例固定总表两次停热读数，壁面表停热读数由零次增至两次，
秩依次为 15、16、17（共 17）。最后一组恢复零位和漂移，净输运与
独立温度积分差小于 1 nJ。忽略两表漂移仍满秩，联合功率 χ² 为 24.14，
净输运偏高 0.333 J。留出浴功率参与拟合，温度仅用于检验。

### Power standards and slope changes / 功率基准与斜率变化

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.tank_references
python -m benchmarks.tank_references --emit | os-physics --analysis tank_scale - --fields rank,parameters/meter_gain,parameters/wall_meter_gain
```

Add positive ranges for `meter_gain` and/or `wall_meter_gain` to
`bounds` to fit constant dimensionless gains (default one). Each multiplies
only the physical input to that meter. The additive zero and drift remain
in indication units. In `efficiency_fit`, set `drift_breaks_s` or
`wall_drift_breaks_s` to strictly increasing known times inside the
corresponding meter's time span. Each adds a continuous term
`drift_change_i_W_s * max(time_s - break_i_s, 0)` with zero-based index
and the corresponding meter prefix. Slope changes are fitted jointly
with zero and initial slope. No jumps or unknown break times are inferred.

For each meter append optional `references_W` or `wall_references_W`
rows [exact input, indication, positive standard deviation] in W.
These external calibration inputs do not heat the tank. Order times,
correlations and residuals by total readings, total references, wall
readings, wall references. In this synthetic study both meters have
zero inputs at 3.5, 25 and 55.5 s and a slope break at 25 s. Adding
an 8 W total standard then a 1 W wall standard at 30 s raises rank
from 17 to 18 to 19 of 19. Only the last resolves both gains (1.04,
0.94) and recovers export within 1 nJ of independent ODE integration.
The holdout excludes temperatures only. Rank and covariance are local.

在 `bounds` 给总表和壁面表的 `meter_gain`、`wall_meter_gain` 正值范围
即可分别拟合常数增益，缺省为一。增益只乘真实输入，零位和漂移按示值
单位相加。在 `efficiency_fit` 用 `drift_breaks_s`、`wall_drift_breaks_s`
给出各表时间范围内部严格递增的已知折点。每个折点后增加斜率改变量
乘经过秒数，编号从零起。基线连续，不估计跳变和折点时间。

`references_W`、`wall_references_W` 的每行依次为非负准确输入、示值、
正标准差，均用 W。外部标定功率不进入热账。时间、相关矩阵、残差均按
总表读数、总表基准、壁面表读数、壁面表基准排列。合成双表在 3.5、
25、55.5 秒均有零输入，25 秒改变斜率。30 秒依次增加总表 8 W、壁面表
1 W 基准，秩从 17 增至 18、19（共 19）。仅最后恢复两表增益 1.04、
0.94，净输运与独立温度积分差小于 1 nJ。仅留出温度，秩及协方差为局部结果。

### Independent power checks / 独立功率留出

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.tank_checks
python -m benchmarks.tank_checks --emit | python -m os_physics.tank_checks
```

Call `os_physics.tank_checks.solve(study=..., standards_W=..., checks=...)`
with a tank_scale study. Each scenario replaces the actual input W of all
calibration references (total then wall, including zeros). Indications and
times stay fixed. Scenarios can represent shared errors. Each is refitted
separately, with no probabilities assigned. Unresolved fits omit predictions.

Each withheld row is [meter, interval, external W, time s, indication W,
positive sigma W]. Use "total" or "wall". For an independent exact external
input set interval to null. For a new measurement in the last bath use a
zero-based interval and null external power (wall needs fitted shares).
Include these readings only in checks. Other last-bath power readings can
still train the model. Use the same clock, gains and baseline law, including
any extrapolation. Check noise must be independent across checks and from
training. The local prediction covariance adds this noise to the propagated
fit covariance, retaining gain, drift and deposition correlations. With
profiled baselines, tank_scale returns a joint square root F in `joint_order`
as `joint_factor` (covariance F Fᵀ). The joint score is the squared
Mahalanobis distance of predicted minus observed indications. It supplies
no acceptance threshold or guarantee of nonlinear coverage.

In this synthetic case raising both nonzero calibration inputs 2% leaves
both new bath indications unchanged, yet net export rises 0.6460 J versus
independent ODE integration. At 35 s the separate 4 and 0.5 W standards
show −81.57 and −9.22 mW errors. Raising only the wall input 2% changes
export by −0.02246 J. Removing wall excitation leaves rank 18/19.

输入 `study` 为 tank_scale 案例。每行 `standards_W` 依次替换总表、壁面表
全部标定输入（含零点，单位 W），示值与时刻保持不变。可表达共同误差，
逐情景重拟合，不指定概率，未解时保留诊断并省略预测。

`checks` 每行给表名（total 或 wall）、末浴区间编号、外部功率 W、时刻 s、
示值 W、正标准差 W。独立准确外部功率对应空编号，末浴新增示值给从零起
编号和空外部功率，壁面需拟合分配比例。留出示值仅放此处，其余末浴功率
仍可参训。沿用同一时钟、增益、基线及其外推，留出噪声相互独立且独立于
训练数据。预测协方差含示值噪声和局部拟合误差，保留增益、漂移和功率的
相关性。消去基线时 tank_scale 按 joint_order 提供协方差平方根 joint_factor。
联合得分为预测减示值的马氏距离平方，未给判定门槛或非线性覆盖保证。

合成例中双表非零标定输入同增 2%，两项末浴留出示值不变，净输运比独立
常微分方程积分高 0.6460 J。35 秒独立 4 和 0.5 W 基准分别偏 −81.57 和
−9.22 mW。仅壁面标定输入增加 2%，净输运偏低 0.02246 J。壁面标定激励
降至零后秩为 18/19，未解。

### Shared training and check noise / 训练与复核共用噪声

Pass `joint_correlation` to `os_physics.tank_checks.solve` for correlated
indications. Use all training powers in their existing order (including
standards), then all check rows. The leading block must equal the training
correlation. With `return_power_response=True`, tank_scale returns the
local change of log parameters then profiled offsets per unit whitened
power innovation. Projecting this response onto check indications removes
both cross terms from prediction-minus-observation covariance. The checks
never enter the fit. Keep temperature errors independent and standard inputs
fixed per scenario. The joint score uses the unconditional residual
covariance and a local linearization.

提供训练和复核示值的联合相关矩阵，先列原有功率训练行（含基准），
再列复核行。左上块须与训练相关矩阵一致。按白化功率扰动计算对数参数和
零漂项的局部响应，从预测减观测的协方差扣除两个交叉项。复核值不参与拟合。
要求温度误差独立，各情景基准输入固定。联合分数使用无条件局部近似。
运行 `PYTHONPATH=.:tests python -m unittest test_tank_checks` 核对三点校准插值。

## Blind third bath / 整浴留出

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.tank_blind` to exclude
all eight third-bath indications and both temperature histories from
training. The standards are external calibrations. The additional zeros
are separate readings at the same 50 s instrument age. All power readings
have pairwise correlation 0.3. With separate third-bath profiles and
extra zeros the example exhausts the evaluation budget at rank 13/19.
With shared linear profiles but no extra zeros the rank is 11/13.
Adding those zeros gives rank 13/13. The fit transfers a rising efficiency
to a bath where it falls. Training chi square is below 1e−12 but the held
power score is about 817. Exported heat exceeds the independent synthetic
ODE by 0.600 J, within one local standard deviation (0.680 J). That
agreement alone misses the time-dependent error.

第三浴八项示值（含停热）和两条温度记录全部留出。基准独立施加，
新增零输入读数取同一仪表时龄 50 秒，功率示值两两相关 0.3。
末浴单独设参数且补零点时耗尽迭代预算，秩 13/19。共用线性规律但不补
零点时秩 11/13，补后 13/13。模型把效率上升规律迁移到实际下降的
合成浴，训练卡方小于 1e−12，留出功率分数约 817。净输运比独立
ODE 高 0.600 J，虽在局部标准差 0.680 J 内，仍遗漏时变误差。
