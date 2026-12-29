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
from wall heat. No compensation for probe lag, time-varying fluid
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
恒定的情形，未校正探头时延。可在相同区间与指定热网流路对照，差值为
模型减记录。算例两段能量为 5/3 与 23/3 J，均为合成，未实测。
