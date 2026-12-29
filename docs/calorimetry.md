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
