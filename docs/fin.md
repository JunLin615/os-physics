# Temperature downstream of a thermometer / 温度计下游的温度

```sh
os-physics examples/fin.json --fields temperature_K,radius_K
```

Take the near sensor location as x=0 and the insulated end as x=L.
By default boundary_K is the **physical** boundary temperature at
times_s, linearly interpolated between knots starting at t=0. The
physical boundary is prescribed independently of any probe. Supply uniform diffusivity α=k/(ρc)
and distributed loss γ=hP/(ρcA) in s⁻¹ with perimeter P and area A.
For excess over constant ambient solve u_t=αu_xx−γu, without downstream
heating. Read at position_m strictly inside length_m. The initial
absolute profile is initial_K plus the sum of initial_modes_K[n] times
sin((n+½)πx/L), starting at n=0. A boundary jump at zero is allowed.
The synthetic example gives 301.120817 K at 5 s, including about
1.058635 K from the boundary and .062182 K from the initial state.

For d=position_m use the [causal kernel](fin_holdout.md) with decay γ.
Image pair j has distances 2jL+d and (2j+2)L−d with common sign
(−1)^j. Integrate each linear segment with the zeroth and first kernel
moments. For γt below .0001 the first moment uses the cubic expansion
of exp(−γs), whose absolute factor remainder is at most .0001⁴/24
for 0≤s≤t. The uniform start uses the complementary lossless step
response times exp(−γt). Each initial sine decays separately.

radius_K adds these conservative allowances at each time.

* Omitted images after image_pairs pairs. Bound each absolute mass by
  exp(−x²/(4αt)) and sum geometrically using the first omitted ratio
  in each sequence. This can be very loose at late times. Increase
  image_pairs and inspect the radius.
* Uniform absolute error boundary_error_K on the whole interpolated
  input including between timestamps, plus initial_error_K on the
  initial profile multiplied by exp(−γt), by comparison.

The radius excludes arithmetic and series evaluation roundoff, the
small-loss Taylor remainder, uncertain coefficients and model error.
Work is quadratic in knot count per image pair. This forward calculation
uses no measured data. See the [separate scored records](fin_holdout.md).

近路位置为零点，末端绝热，读数在杆内。边界输入为从零时刻开始按段
线性插值的物理温度，不带探头滞后。等截面、恒定热扩散率和分布散热
率按上式给出，环境恒温，下游无热源。初温为常数加上述半整数正弦
级数，允许起点边界突变。合成算例 5 秒约 301.120817 K。

每组镜像含两项，符号逐组交替，按核的零阶与一阶矩对线性段积分。
均匀初态用无损阶跃的补量乘散热衰减，各模态独立衰减。半径相加计入
遗漏镜像绝对质量几何界、含样点间的边界误差及随散热衰减的初场误差。
长时间可增加镜像组数检查尾界。每组工作量随采样数平方增长。半径
不含浮点舍入、小散热泰勒余项、物性与模型误差。实测对照另见上链。

## Exact sample ticks / 整数采样时钟

```sh
python -c 'import json; print(json.dumps(dict(json.load(open("examples/fin.json")),clock_Hz=100)))' | os-physics - --fields temperature_K
```

Optional positive integer clock_Hz requests a dense convolution grid.
Each time must equal an integer tick divided by this rate. Missing
ticks require no additional measurements. Superpose the initial step
and slope changes using the integrated ramp for each signed image.
For N ticks and P image pairs, boundary work is O(PN + N log N)
with O(N) storage. Use the default segment method for sparse or
off-grid times. Both methods are causal mathematically. FFT roundoff
can leak into earlier outputs and is outside radius_K. Compare methods
before interpreting very small signals.

可指定正整数采样频率，时间须恰为整数计数除以频率。缺失计数仍按
原相邻记录线性插值。由首值阶跃和斜率跳变叠加响应，按完整计数长度
分配内存。稀疏或非整数时钟宜用默认逐段方法。快速卷积舍入可能影响
早期极小信号，未计入半径。

## Independent spatial check / 独立空间级数复核

```sh
python -Werror -m benchmarks.fin_spatial ../50ss1.csv ../50ss2.csv --modes 384
```

Use the [same two previously scored files](fin_holdout.md), **only**
TC2 as boundary. Start at ambient and fix d=7.8 mm, L=143 mm,
k=15 W/(m K) and the preceding nominal h/k. This compares two
calculations of a prediction, without scoring any far sensor.

For a linear boundary excess a with slope b, lift the solution by
a S + b ∂S/∂γ where S=cosh(μ(L−d))/cosh(μL), μ=√(γ/α).
At positive γ this exactly solves the forced segment. In the residual
sine series q=(n+½)π/L, λ=γ+αq², factor out 2αq/(Lλ) sin(qd).
The remaining coefficient starts at −a(0), receives Δb/λ at every
slope jump including the first, and decays by exp(−λΔt) per segment.
Read just before the next slope change. Each contribution has decayed
for at least the shortest segment. Bound the omitted series by absolute
initial amplitude and total slope variation, using the first omitted
exponential ratio as a geometric majorant. This tail excludes roundoff.

仅以两次已用近路记录作边界，初态取环境温度。每段用稳态解及其对
散热率的导数消去线性边界，再逐个正弦模态推进。斜率变化引入的
系数在下一读数前至少衰减一个最短步长，以斜率总变差及首项指数比
控制尾和。这里只比较两种预测计算，不对远路评分，也未认证浮点误差。

## A lagged internal reading / 杆内滞后示值

```sh
os-physics examples/fin.json --fields temperature_K,thermometer
```

The optional thermometer has a positive lag_s and an independent
initial_K. A first-order sensor with rate β=1/lag_s reads the continuous
local temperature without loading the rod. At 5 s the example's probe
reads 300.832802 K while the material reaches 301.120817 K. At 10 s
the probe is warmer. Supply initial_error_K inside thermometer for
uncertainty in its starting reading. The outer initial_error_K still
applies to the rod. modes defaults to 256.

This calculation is independent of the image approximation. For each
spatial frequency q above, normalize by the steady sine coefficient
2αq/(Lλ). The normalized thermal state minus boundary excess a obeys
x′=−λx−a′, x(0)=Uλ/(αq²)−a(0), U=initial_K−ambient_K. Filter x
from zero together with this equation on each linear segment, including
coincident rates. Restore the separately filtered boundary times S.
Add the specified initial sine modes analytically and the free detector
decay. This avoids interpolating sparse output temperatures.

With N retained terms, Q=(N+½)π/L, J=|U−a(0)|+|U|γ/(αQ²) and
maximum preceding slope magnitude V, each omitted filtered x is bounded
by (βJ+V)/λ. Multiply by ≤2/(Lq) and compare the midpoint sum of
1/q³ to its integral. This gives the absolute tail bound (βJ+V)L²/(π³αN²) at
positive times. The sensor radius adds its own decaying initial error
and the two rod error allowances times 1−exp(−βt). It excludes lag
uncertainty, parameter errors and roundoff.

可选 thermometer 为无热负载一阶探头，时间常数为正，初始示值与
杆初温分别给定。例中 5 秒示值约 300.832802 K，低于杆温，10 秒
反而高于杆温。按连续温场在各线性段内同时推进模态与探头，可处理
重合极点。单独滤波边界项，再加指定初始模态与探头自由衰减。
默认保留 256 项。用上式逐项控制余项，再按凸函数中点和与积分比较。
示值半径另加探头初值误差衰减项及两种杆温误差经滤波后的上界，
不含时间常数、物性及舍入误差。杆温镜像截断不进入独立示值计算。

### Sensor exposure over each interval / 每段探头曝光

```sh
os-physics examples/fin.json --fields thermometer/indicated_K,thermometer/interval_mean_K,thermometer/interval_radius_K
```

Index i of interval_mean_K averages the indicated temperature from
times_s[i] to times_s[i+1]. For a wider aligned exposure, weight by
duration. Insert extra times by interpolating the **boundary** on its
original segments to place arbitrary shutter edges. The solver averages
the cascade exponentials and the lifted boundary ramp analytically.
For z=βΔt the ramp increment has mean weight
½−(1−(1−exp(−z))/z)/z, evaluated by series near zero. The last
interval of the example spans 10 to 50 s and averages 300.196246 K.
A straight line through the sensor endpoints would give 300.475134 K.
The radius uses the whole-interval modal bound and mean error weights.

第 i 项为第 i 到 i+1 个时刻之间的示值均温。跨段按时长加权，任意
快门边界可在原边界温度折线上插点。解析平均级联指数及边界斜坡，
小参数处用级数。算例最后 40 秒示值均温约 300.196246 K，若仅连
两端示值则约 300.475134 K。半径采用全段模态界及误差权重均值。

## A lagged boundary thermometer / 近端探头反算

```sh
python -c 'import json; print(json.dumps(dict(json.load(open("examples/fin.json")),clock_Hz=100,boundary_lag_s=.2)))' | os-physics - --fields temperature_K,thermometer/indicated_K
```

For positive boundary_lag_s=τ interpret boundary_K as offset-corrected
indications A of a nonloading first-order probe. Assume its true signal
is linear between samples. The implied physical boundary A+τA′ may
jump at every change of slope. At the first knot the given reading
initializes that sensor. The internal point remains continuous.
The synthetic 5 s material temperature is now 301.135084 K with
300.870966 K indicated by the internal sensor. The original example
still defaults to a prescribed physical boundary.

This inverse operation amplifies noise. boundary_error_K must bound
the **reconstructed physical input** across whole segments. It is
not a sample tolerance on A. For adjacent readings uncertain by e,
linear true indications and exact lag, (1+2τ/min Δt)e suffices.
No automatic offset, smoothing or calibration fit is applied.

In the internal sensor calculation change the thermal residual at
each slope jump by −τΔA′, including the initial jump from zero slope.
In the modal tail bound replace V by (1+2τβ)V. Indeed the extra forcing
is −τ times the derivative of the slope extended by zero before startup.
Applying the sensor filter first gives magnitude ≤2τβV, since the
filtered slope and slope each have magnitude ≤V. The remaining thermal
kernel has mass ≤1/λ. With equal lags and all initial excesses zero,
the internal indication recovers the physical transfer of A by
commutation. This identity does not recover the true material history.

正的 boundary_lag_s 将近端输入解释为去零点后的一阶探头示值，段内
线性。物理边界按示值加时间常数乘斜率反算，斜率改变处可跳变。反算
会放大噪声，边界误差须覆盖反算后的物理输入。若示值确为线性段且
时间常数准确，可按上式放大样点误差。内部探头计算在斜率跳变时更新
热模态残量，尾项中的斜率界按上式调整。零初始超温、两路滞后相同
时，由线性滤波交换性恢复示值传递，不代表杆温与示值相同。

## Distance-dependent modal remainder / 随位置变化的模态尾界

At 512 terms the example's absolute truncation allowance is 410.1 µK.
At x=7 mm the solver reduces this to about 3.057 µK before adding
input and startup uncertainties. No additional terms are solved.

For Q≥√(γ/α), sum the signed sine series **inside** each time integral.
Partial sums of consecutive sin(qd) have magnitude at most
1/sin(πd/(2L)). At any nonnegative thermal age s the multiplier
2αq exp(−λs)/(Lλ) decreases for q≥Q. This remains true with the
extra 1/q² factor on the uniform initial correction. Separate that
term from U−a(0) before taking absolute values. Summation by parts
therefore replaces the series by the first omitted multiplier times
the sine bound. Integrating exp(−λ₀s) costs at most 1/λ₀ for
λ₀=γ+αQ². The filter itself has mass at most one and density at most β.
Use the smaller of absolute_factor_s above and

    2αQ / (L λ₀² sin(πd/(2L))).

The same estimate covers every time in the interval, including during
an exposure. Near the driven boundary or before monotonicity holds
the absolute estimate can still be needed. Neither accounts for
floating-point evaluation errors.

当首个遗漏波数进入单调区时，在时间积分内先对带符号正弦求和。
连续正弦和受上述正弦倒数限制。将初值修正中的反平方项单列后，
每个热龄下各乘子都单调递减，分部求和取首项，再积分热衰减。
取新旧系数较小值，靠近边界或未进入单调区仍可用原界。算例中
512 项的截断半径从 410.1 µK 收紧至约 3.057 µK，仍需另加输入和
初始误差。该界覆盖整段曝光，不含舍入。

## Equal endpoint readings, different exposures / 两端读数相同，曝光不同

```sh
python -Werror -m benchmarks.fin_hidden --quadrature
python -Werror -m benchmarks.fin_hidden --quadrature --position-m .0078
python -m benchmarks.fin_hidden --emit early | os-physics - --fields thermometer
python -m benchmarks.fin_hidden --emit late | os-physics - --fields thermometer
```

Assume only 0 and 200 ms are sampled. A synthetic instantaneous boundary
sensor sees 300 K at both times. Between them the boundary rises in a
nonnegative triangular pulse, peaking at 50 or 150 ms with 100 ms base.
An internal sensor 0.5 mm away starts at 300 K with 20 ms time constant.
For each unit pulse compute intervals for the final indicated rise and
the duration-weighted mean. Set a common target to 90% of the smaller
lower endpoint response. By linearity, dividing by each positive unit
response gives a matching pulse height in the reported interval.
The emitted cases use central response estimates.

Both end at about 300.066493 K but the early-minus-late mean lies
between .12320 and .12322 K allowing for series truncation. No future
samples are constrained. This shows why a near continuous band requires
evidence beyond the endpoint data. It is not a result on the rod records.

At 7.8 mm, 1024 modes leave both endpoint signs unresolved. A separate
half-line integral filters the triangular input first and then integrates
the heat kernel, also using the integrated filtered triangle for the mean.
For unit pulses the endpoint estimates are 3.96e−11 and 1.44e−20 K.
The omitted-image bound uses unit input and filter mass. Quadrature
error estimates are not certificates. Keep the unresolved output.

仅在 0 和 200 ms 采样。近端瞬时温度计两次均读 300 K，区间内有
底宽 100 ms、峰值时刻 50 或 150 ms 的非负三角脉冲。内侧 0.5 mm
处探头时间常数 20 ms。按单位响应的正下限确定共同目标，由线性性
反求幅值区间。两例末值同约 300.066493 K，曝光均温差约 .12321 K。
不约束后续时刻。说明仅有端点读数不足以确定连续偏差带。
7.8 mm 时保留 1024 模态未决，另按先滤波再卷积的次序积分，得到
上述极小估计。求积误差未认证。全部为合成算例。

### Bounding the 7.8 mm response / 约束 7.8 mm 响应

```sh
python -Werror -m benchmarks.fin_hidden_bounds --cells 4
python -Werror -m benchmarks.fin_hidden_bounds --cells 512
python -Werror -m benchmarks.fin_hidden_bounds --cells 2048
```

Use the decimal design constants directly with 45-digit mpmath intervals.
Work in rises before adding ambient. Split heat-kernel age into equal
cells. The kernel increases because d²/(4α)>γt²+3t/2 up to 200 ms.
Filter the input triangle first. The response increases on the rising
ramp. On the declining ramp the input minus response can only cross
zero from positive to negative, and after switch-off the response
decays. Bound the minimum by endpoints. Bound the maximum by endpoints
when the derivative signs exclude a peak, otherwise by unity. The
time-integrated response is increasing. Multiply the resulting ranges
by the kernel range and cell width. Include all omitted images via the
geometric tail above. The interval library itself has not been audited.

At four cells a positive lower endpoint is unresolved. At 512 the
early and late unit endpoint rises lie in [3.79,4.15]×10⁻¹¹ and
[1.22,1.71]×10⁻²⁰ K respectively. The mean-to-end ratios lie within
[.0372,.0448] and [.0081,.0160]. For the same positive endpoint rise
below both bounds the two means therefore differ, in this exact model.
This does not imply that the difference is measurable. The previous
modal resolution failure remains.

按十进制设计值直接计算超温区间，避免加回环境温度丢失小量。按热龄
等分，核在此区间内递增，滤波三角响应单峰，累积响应递增。用端点和
导数符号包络，未排除峰值时取单位上界，计入镜像尾项。四格仍未决，
512 格时两个单位末值及均值与末值之比如上。理想模型下同一足够小的
正末值对应不同均值，未证明可测性，未审计区间库。保留模态未决。

### Matching successive samples / 连续多窗采样

```sh
python -Werror -m benchmarks.fin_train --windows 8
python -m benchmarks.fin_train --emit early | os-physics - --fields thermometer
python -m benchmarks.fin_train --emit late | os-physics - --fields thermometer
```

In the 0.5 mm synthetic model above, let E and L be the sequences of
indicated rises sampled at positive multiples of 200 ms after one unit
early or late pulse. Start indexing at zero. Give early pulses heights
0.05 times the cumulative sum of L, and late pulses 0.05 times the
cumulative sum of E. Each sum is the sampled response to a repeated
unit pulse. By comparison with a constant 1 K rise it lies in [0,1],
so both boundary speeds are at most 1 K/s. The two sampled records agree
for any prefix in the exact linear model by commutativity of causal
convolution, E * L * ones = L * E * ones. No future pulse is needed to
match the current sample. Both boundary readings are always 300 K at
sample times. The first exposure difference is 0.05 times the late
endpoint gain times the early mean gain minus 0.05 times the early
endpoint gain times the late mean gain. The unit ranges above give
a positive difference. Emitted heights and later exposures use nominal
modal values. Stopping both trains breaks the identity at the next sample.

在上述 0.5 mm 合成模型中，早脉冲高度取晚脉冲单位列车截至本窗的
示值升温乘 0.05，晚脉冲同理交换。比较原理给出高度不超过 0.05 K，
故斜率绝对值不超过 1 K/s。因果卷积可交换，精确模型中任意有限前缀的
两路端点示值相同。八窗名义计算中均值差从 2.094 增至 2.774 mK，
共同停激后下一采样差约 0.437 mK。此例没有限制折角加速度、热功率或
实际采样带宽，也没有说明能隐藏 0.1 K 偏差。

## Measured or prescribed ambient history / 给定环境温度历程

```sh
python -c 'import json; print(json.dumps(dict(json.load(open("examples/fin.json")),ambient_K=[300,300,301,302,303,302,300])))' | os-physics - --fields temperature_K,ambient_rise_K,thermometer/interval_mean_K
```

Alternatively supply one absolute ambient temperature per knot. Interpolate
linearly, uniformly in space. Boundary temperatures and thermometer states
remain absolute. Use the first ambient value as a fixed reference and add
the distributed source γ(ambient(t)−ambient(0)). At 5 s in this synthetic
example the additional contribution is 0.308511 K and the total temperature
is 301.429328 K. A scalar ambient keeps the original outputs.

With q=(j+½)π/L and r=γ+αq², filter the ambient change by r/(s+r)
and weight by 2γ sin(qd)/(Lqr). Filter those modes continuously for a
thermometer, including its interval means. The absolute omitted weights
after N=`ambient_modes` (default 256) sum to at most γL²/(απ³N²)
by the midpoint bound for the convex inverse cube. Multiply by the
running maximum absolute ambient change for `ambient_truncation_K`.
The returned field and sensor radii include this term. Thermometer
truncation factors in seconds still describe the boundary calculation
alone. By default the ambient history is treated as exact.

环境也可按时间结点逐一给出绝对温度，空间均匀、段内线性。边界和
探头仍用绝对温度。以首个环境值为固定基准，另算分布热源的模态响应。
合成例在第 5 秒增加约 0.308511 K，合计 301.429328 K。默认保留 256
个环境模态，和探头边界模态数分别控制。按三次倒数凸函数的中点界，
将遗漏权重上界乘以历来最大环境温差，计入温度、示值和曝光半径。
默认环境历程无误差。标量环境且无误差时保持原输出。

### A band around the ambient / 环境误差带

```sh
python -c 'import json; print(json.dumps(dict(json.load(open("examples/fin.json")),ambient_error_K=.2)))' | os-physics - --fields ambient_radius_K,thermometer/ambient_interval_radius_K
```

Give a nonnegative constant or one magnitude per knot. The linearly
interpolated bound must cover **all** times, including any interpolation
error. The actual deviation may change sign between knots. Keep the
absolute boundary and initial states fixed when varying ambient.
The heat equation and sensor have positive responses, so drive the
zero-state system by the upper envelope. Add its modal tail and cap
the result by the running maximum bound times 1−exp(−γt), the insulated
uniform-body comparison. Apply the cap at the right endpoint for an
interval mean. The additional allowances are listed separately and
already included in the total radii.

输入非负常数或各结点的误差幅度，按段线性插值形成的包络需覆盖整段
误差。真实偏差可在段内变号。固定绝对边界与初态，按热方程和探头的
正响应，用上包络驱动零初态，计入模态尾界，再用绝热均温体的响应
限制上界。区间均值取右端上界。单列的环境误差项已包括在总半径中。

### Error before inversion / 反算前的示值误差

```sh
python -c 'import json; print(json.dumps(dict(json.load(open("examples/fin.json")),boundary_lag_s=1.5,indication_error_K=.1,indication_start_error_K=0)))' | os-physics - --fields indication_radius_K,thermometer/indication_radius_K
```

Use `indication_error_K` for a uniform bound e on the entire near
indication relative to the nominal polygon. The deviation f must be
absolutely continuous. Its derivative need not have a specified bound.
A smaller initial magnitude e₀ may be given by `indication_start_error_K`,
default e. Keep the initial rod and downstream sensor fixed. The
resulting contributions are included in the radii and shown separately.
Reserve `boundary_error_K` for additional physical boundary errors.
A tolerance only at knots is insufficient unless interpolation is known.

Let G be the positive boundary kernel with steady gain g. The peak sum
of lossless image densities is P = 6^(3/2) exp(−3/2) α / √(4π)
times [π/(2L sin(πd/(2L)))]², summing inverse squares over d+2jL
for all integers j. Loss decreases each peak. Set m=min(g,Pt).
For near lag a the material response is G*(f+a f′). Integration by
parts charges at most 2P e for the derivative, including its initial
boundary term, since each image is unimodal. Thus use (m+2aP)e at
positive times. The initial material state contributes zero here.

For internal lag b and its filter E, compare filtering that bound
with the identity G*f + (a−b) E*G*f′ − f(0) G*exp(−t/b).
The latter costs at most (m+2|a−b|P)e + min(m,bP)e₀. Use the smaller
bound and its right endpoint for each exposure. In the example the
5 s contributions are 0.06689 K for the rod and 0.04180 K for the
sensor. No assertion of attainable extremes or measured precision.

输入 indication_error_K 时，要求整段近路示值相对名义折线的偏差绝对
连续且幅值受限，不需要给出其导数界。首值可单独指定更小的误差界。
只给结点误差时仍需插值依据。分部积分对每个镜像计入峰值和起点项，
滤波后另按滞后差和起点误差计算，两界取小。假设杆与远端探头的
初态不随此误差改变。各贡献已计入总半径，额外的物理边界误差才用
boundary_error_K。合成例 5 秒时杆温和远路示值分别增加约 0.06689
和 0.04180 K 的误差半径。

### Exposures between knots / 跨结点曝光

```sh
python -c 'import json; x=json.load(open("examples/fin.json")); x["thermometer"]["windows_s"]=[[1.23,4.56],[3,6]]; print(json.dumps(x))' | os-physics - --fields thermometer/windows
```

Each pair gives start and end times in seconds inside the history.
Windows may overlap and need not follow the material clock ticks.
The example means are 300.347848 and 300.705676 K. Insert the union
of edges in the continuous thermometer calculation, retaining each
original segment's boundary slope for lag inversion. Average the
subinterval means and radii using positive duration weights. Additional
cuts can affect the tightness of the bounds. The original material
history, sampled indications and original interval means are unchanged.
The windows use exact times and rectangular weights.

按起止时刻输入曝光窗，单位秒，需完全位于记录内。允许重叠和非整数
计数时刻。连续探头计算插入各窗边界，反算滞后时保留原分段斜率，
再按时长加权各段均值和误差半径。分段可影响界的松紧度。原杆温、
探头示值和原区间均值保持不变。仅计确定时刻的矩形曝光。

### Shifting a whole window / 整窗触发偏移

```sh
python -c 'import json; x=json.load(open("examples/fin.json")); x["thermometer"].update(windows_s=[[1.23,4.56],[3,6]],window_shift_s=.01); print(json.dumps(x))' | os-physics - --fields thermometer/windows
```

Optional `window_shift_s` bounds the absolute shift of both edges
together. Every shifted window must remain inside the record. Keep the
nominal mean and add `shift_radius_K` to its radius. The example adds
about 2.739 and 2.960 mK respectively. Each window is bounded separately.

By comparison bound the material temperatures using the extrema of
the reconstructed boundary, ambient and initial profile including
their allowances. Add the uniform downstream bound for near indication
errors. Include the possible internal sensor starts in this range.
For span R and lag b the indicated speed is at most V=R/b.
For a window of width W the derivative of the shifted average is
the endpoint difference divided by W. Bound the initial absolute
difference D using both endpoint radii. Its increase at displacement
s is at most 2V|s|. Integrating gives an additional radius at most
δ min(V, R/W, (D+Vδ)/W) for shift budget δ. This covers the entire
shift interval. Independent edge errors and rate drift are excluded.

两端同移，所有可能的窗都需在记录内。取含误差的杆温和探头初温总
跨度 R，示值限速可取跨度除以滞后时间。移动平均的导数为两端示值
差除以窗宽，按两端误差和限速覆盖连续偏移。示例两窗总半径分别增加
约 2.739 和 2.960 mK。逐窗给界，不含独立边缘误差或时钟速率漂移。

### Can a delayed window resolve a rise? / 延迟曝光能分辨温升吗？

```sh
python -c 'import json; x=json.load(open("examples/fin.json")); x["thermometer"].update(windows_s=[[1,4],[1.1,4.1]],window_shift_s=.01,window_pairs=[[1,0]]); print(json.dumps(x))' | os-physics - --fields thermometer/contrasts,thermometer/windows
```

Give pairs of zero-based window indices, first minus second. Each pair
uses **one** sensor history and **one** common trigger offset. The
synthetic delay of 0.1 s gives +19.464 mK with a total radius of 7.199 mK.
Adding individual radii would give about 194 mK. Separate acquisitions
with independent offsets cannot use this comparison.

For signed density w equal to the difference of the two normalized
rectangles, integrate subinterval means against w and their radii
against |w|. Identical windows cancel. For a shared shift of magnitude
at most δ the additional error is bounded by δV∫|w| with V as above.
Also take the derivative of the pair at zero by summing endpoint
values against negative jumps in w. Include endpoint errors with
absolute coefficients. Multiply this derivative bound by δ and add
δ²V/2 times the sum of absolute jumps. Use the smaller shift allowance.

下标从零起，每对按前窗减后窗计算，指列表中给出的次序。两窗共用
同一示值历程和同一触发偏移。先合并两窗归一化权重，按带符号权重
算差，按绝对权重计误差。对共同偏移再合并各边的导数系数，同时
检查全程限速界。例中延迟 0.1 秒后，温差约 +19.464 mK，半径约
7.199 mK。独立触发的两次采集不能套用此结果。

### A common rate error / 共用时钟速率误差

```sh
python -c 'import json; x=json.load(open("examples/fin.json")); x["thermometer"].update(windows_s=[[1,4],[1.1,4.1]],window_shift_s=.01,window_rate_ppm=100,window_pairs=[[1,0]]); print(json.dumps(x))' | os-physics - --fields thermometer/contrasts
```

Optionally map every nominal aperture edge x to (1+r)x+s, with
|r|≤ρ=`window_rate_ppm`/10⁶ below one and |s|≤δ=`window_shift_s`.
The underlying heat history keeps its own physical clock. Require all
possible exposures inside it. With nonzero rate budget the combined
timing contribution is `clock_radius_K`. The example still gives
+19.464 mK, with total radius 7.2494 mK rounded up.

Let J be negative jumps of the signed nominal shutter density w, and
F its integral against the indicated history y. Multiply the shifted
mean by 1+r to remove the width normalization. Its difference from
the nominal integral is the sum of J times integrals from x to
x+s+rx. Hence the mean change times 1+r has linear terms
s Σ Jy(x) + r(Σ Jxy(x)−F). Include the endpoint and nominal errors.
The remainder costs at most V/2 Σ |J|(δ+ρx)² for speed bound V.
Divide the bound by 1−ρ and intersect with the direct allowance
V∫|w(t)|(δ+ρt) dt from transporting each time. Independent edge
jitter and nonuniform rates are outside this calculation.

同一速率和偏移作用于各曝光边界，热历程时钟固定。将变化后的均值
乘以 1+r 消去窗宽变化，再合并各边缘的积分。计入端点和原均值误差，
余项由示值限速控制，再与逐时刻位移界取小。示例在 ±100 ppm、±10 ms
下温差仍为正。未计独立边缘抖动和非均匀速率。

### A finite thermometer footprint / 有限宽度测温区

```sh
os-physics examples/fin_width.json --fields temperature_K/4,thermometer/indicated_K/4,thermometer/truncation_K/4,thermometer/contrasts
```

Set thermometer.width_m to the full axial width W of an unloaded
uniform probe centred at position_m. The whole span must lie strictly
inside the rod. Width zero keeps the point model. Only the sensor
averages in space. The material temperature and its radius are still
at the centre point. With a 4 mm footprint, the synthetic 5 s indication
rises from the point value 300.83280 K to 300.86960 K while the centre
material remains at 301.12082 K. The delayed mean exceeds the earlier
one by about 20.755 mK with a 5.745 mK allowance.

Each sine at wavenumber q picks up sin(qW/2)/(qW/2), including the
initial and ambient modes. Average the two exponentials of the steady
lifting analytically. Exposures and clock comparisons use the same
averaged history. Use the nearest endpoint for the pointwise distance
bound on inverse indication error and for the earlier signed tail
bound. A second tail estimate uses

    2α [csc(πa/(2L)) + csc(πb/(2L))] / (LW (γ+αQ²)²),

where a,b are the spatial edges. Integrating the sine replaces q sin(qd)
by (cos(qa)−cos(qb))/W. Bound each cosine partial sum separately as
for the point case. The remaining exponential multiplier divided by
γ+αq² decreases for all positive q. This estimate works even when Q is
below √(γ/α). At 512 terms the example truncation allowance at 5 s is
about 0.021 µK. Input uncertainties remain. No transverse variation,
probe heat capacity in the rod equation or nonuniform weighting is
modelled.

用 thermometer.width_m 给出均匀探头的轴向全宽，中心为 position_m，
两端严格在杆内。零宽恢复点模型。只对探头示值、曝光和相关读数作
空间平均，材料温度仍取中心点。合成例全宽 4 毫米，5 秒示值由点模型
300.83280 K 升到 300.86960 K，中心材料仍为 301.12082 K。延迟窗
比前窗高约 20.755 毫开尔文，半径约 5.745 毫开尔文。

各正弦模态乘上对应的正弦积分因子，稳态提升项对指数直接积分。
反算示值误差及原有距离尾界用最近端点。另将正弦积分为两端余弦差，
分别约束部分和，剩余乘子在全部正波数上递减，故上式不要求首个
遗漏波数超过散热尺度。512 项时 5 秒的截断半径约 0.021 微开尔文，
输入误差仍在。未计横向变化、探头对杆的热负载及非均匀响应。

### Two spatial averages / 两个轴向平均测区

```sh
os-physics examples/fin_pair.json --fields far_K,steady_gain,image_radius_K,radius_K
```

Use fin_pair for two unloaded, instantaneous, uniform axial sensors.
The near centre is x=0, the far centre d=position_m and the insulated
tip L=length_m. Specify full widths 2a and 2b. Require a<L and
0<d−b<d+b<L. The entire rod from −a to L is initially at the fixed
ambient temperature, with constant properties, distributed loss and
no interior sources. The near average is supplied as a continuous
piecewise linear temperature history. The calculation tests downstream
compatibility. It does not guarantee an upstream drive could produce
the given history. The synthetic example gives 301.06456 K at 5 s.
A uniform near_error_K of 10 mK adds about 5.250 mK to the radius.

For Laplace variable s write q=√((s+γ)/α). Excess temperature on this
source-free region transforms to a multiple of cosh(q(L−x)). Averaging
at x over half-width a multiplies it by sinh(qa)/(qa). Equal widths
therefore give the same transfer as point sensors at the centres.
Split the far span into ceil(b/a) equal pieces of half-width r≤a.
At each piece centre c, the transfer is

    H = cosh(q(L−c))/cosh(qL) · (a/r) sinh(qr)/sinh(qa).

Both factors have nonnegative impulse response. The second is a
scaled heat transfer from the driven end a to r with zero temperature
at zero. Both have mass at most one. Average H at s=0 to obtain
steady_gain. Multiply the ordinary signed tip image sum by the width
expansion with distances (2j+1)a−r and (2j+1)a+r and weights ±a/r.
When r=a use unity directly. Integrate each linear history segment
as in the point kernel.

Truncating at P tip pairs and J width pairs multiplies H by
(1−(−1)ᴾ exp(−2PLq))(1−exp(−2Jaq)). The second factor is absent
at r=a. Bound the three omitted terms using the total mass of H
and erfc(x/√(αt)) for x=PL, Ja and PL+Ja, respectively. Multiply by
the largest absolute nominal excess so far. The bound excludes
roundoff and the small-loss series error. Very unequal widths may
require many terms or suffer cancellation. Check sensitivity before
using small differences.

fin_pair 需要两个无热负载、瞬时均匀平均的轴向测区。近端中心为零，
远端中心为 d，末端 L 绝热。两路全宽为 2a、2b。从 −a 到 L 无内部
热源，初态等于恒定环境温度。给定近端均温折线，求远端均温，不保证
上游存在实现该输入的驱动。合成例 5 秒为 301.06456 K，近端全程
误差 10 毫开尔文另加约 5.250 毫开尔文。

对拉普拉斯域的双曲余弦温场作空间平均。等宽时平均因子抵消。
将远端等分为不宽于近端的若干段，每段传递按上式分为两个正响应，
后者相当于一端固定零温的杆内传热乘以比例。宽度因子按两列指数
展开，与末端镜像组合。按截断因子展开所得三项分别用互补误差函数
与稳态增益给界。未计舍入及小散热级数误差。宽度相差过大时注意
计算量与相消。

### Footprint sensitivity on long histories / 长历程的测区宽度敏感性

```sh
python -Werror -m benchmarks.fin_footprints ../50ss1.csv ../50ss2.csv --pairs 128
python -Werror -m benchmarks.fin_footprints ../50ss1.csv ../50ss2.csv --emit .003 | os-physics - --fields far_K/3634,radius_K/3634
```

Use clock_Hz in fin_pair for integer ticks as in the point calculation.
Evaluate the signed image responses to a step and a ramp once on the
whole grid, then convolve the ramp response with changes in slope.
This costs storage proportional to the last tick number. For either
method, cap each omitted delay factor of distance 2x by its infinite
time mass exp(−2x√(γ/α)). Floating point errors remain separate.

Use the [two scored runs](fin_holdout.md), taking only TC2 changes
from its first value as near input. Add 300 K and use a hypothetical
ideal 5 Hz clock, 143 mm remaining rod, 7.8 mm spacing, 2 mm near
width, 15 W/(m K) conductivity, and the same nominal h/k as in the
independent spatial check. No downstream observations enter the
comparison. This is a counterfactual under the prescribed interpolation,
ambient start and sensor model, without an instrument calibration.

| Far width / 远端全宽 | Change from 2 mm at largest absolute difference / 相对 2 毫米的最大绝对变化处，保留符号 |
|---|---|
| 1 mm | −8.657 / −8.403 mK |
| 3 mm | +14.447 / +14.024 mK |
| 4 mm | +34.714 / +33.698 mK |

At 128 width pairs, the largest differences occur at 726.8 and 409.2 s
respectively. Reducing to 64 pairs changes the 3 mm first result by
about 2.19 µK, within the 2.22 µK combined image allowance. In the
4 mm case the far sensor splits into two equal-width transfers.

fin_pair 可按整数时钟一次计算全网格的阶跃及斜坡响应，再卷积斜率
增量。内存随末次计数增长。两种方法均以含损失的无穷时间质量进一步
限制每个遗漏延迟因子。按已评分两条记录中第二路相对初值的变化，
叠加 300 K，假定 5 Hz 等间隔、近端全宽 2 毫米，比较不同远端测区。
未使用远端观测评分。128 组宽度镜像下，两次最大绝对变化分别在
726.8 与 409.2 秒。首组 3 毫米例减到 64 组镜像变化约 2.19 微开尔文，
在镜像半径内。未计浮点舍入，未据此识别真实测区。

### Separate footprint gain and delay / 分开测区增益与延迟

```sh
python -Werror -m benchmarks.fin_footprints ../50ss1.csv ../50ss2.csv --pairs 128
python -Werror -m benchmarks.fin_footprints ../50ss1.csv ../50ss2.csv --pairs 128 --emit .004 | os-physics - --fields point_comparison/matched_change_K/103
```

With compare_point=true return the point response and the finite
response minus the point response scaled by the ratio of steady gains.
All responses are rises above ambient. For the inputs above and a 4 mm
far footprint, matching the steady gains changes the largest absolute
differences from 34.714 and 33.698 mK to 10.435 and 10.341 mK at
20.6 and 19.6 s. Even in this idealisation gain alone does not reproduce
the transient. These widths are hypothetical.

Normalise both impulse responses to unit mass. When b<a the finite
response follows the point response through the normalised width
filter above. When a<b the point response follows the finite response
through the same filter with the widths swapped. Its mean delay at
zero loss is D=|a²−b²|/(6α), by expansion at s=0. Loss multiplies
the density by a decreasing exponential before normalisation, so
the mean cannot increase. For a ramp from ambient a wider far sensor
therefore gives a nonnegative matched change and a narrower sensor a
nonpositive one. The late unit ramp at zero loss approaches (b²−a²)/(6α).

For the earlier response let G be its steady gain and P the sum of
point image peak bounds averaged over its subspans. The intervening
width filters have mass at most one. The normalised output derivative
is bounded by the running input slope extrema including zero, extended
by the signed initial step times P/G on the corresponding side.
Multiply by D and the finite steady gain to bound the nominal matched
change, reversing signs if the finite sensor follows the point sensor.
A continuous input error e costs at most 2e times the finite gain
times min(1,DP/G). This follows from the earlier kernel's absolute
variation ≤2P. The same error drives both models. matched_radius_K
includes that contribution and both image truncations. Identical
footprints cancel exactly. Rounding remains excluded.

启用 compare_point 后比较相对环境的温升。将点响应按稳态增益比
缩放，再从有限测区响应中扣除。4 毫米例两条记录最大差由 34.714
和 33.698 毫开尔文降到 10.435 和 10.341 毫开尔文，出现在 20.6
和 19.6 秒。只改增益仍未消除瞬态差异。

两核归一化后，远端较窄时有限测区响应等于点响应再经宽度滤波，
远端较宽时顺序相反。无损时该滤波平均延迟为 |a²−b²|/(6α)，
有损时按递减指数重新加权，平均延迟只减不增。对先行响应，以输入
斜率极值和首值阶跃给出变化率界，再乘平均延迟上界及有限测区稳态
增益。共同输入误差按先行核总变差给界，与两项镜像误差一并计入。
等宽时差值严格抵消，未认证舍入。

### One sensitivity profile across readings / 多次读取共用测区分布

`os-physics examples/fin_sensor.json` uses the same uniform near sensor,
initial condition, free downstream region and truncation rules as fin_pair.
Each far bin [left_m, right_m, min_mass, max_mass] has uniform sensitivity
within its span. Coordinates start at the near centre. Use ordered,
nonoverlapping bins strictly inside (0,L). Gaps contribute zero. Masses
are fractions of the total response, sum to one and stay fixed over time.
Optional centroid_m limits their weighted mean position.

Each contrast gives signed weights on the absolute far temperatures in
sample order. For each bin combine its fin_pair temperatures using those
weights and its error radii using their magnitudes. Optimise the resulting
lower and upper objectives separately. The output mass fractions are
exact optimisers of the relaxed bounds using the computed floating point
values. radius_K is **already included** in value_K. Common histories need
not realise all the error signs. Different contrasts need not attain
their extrema together.

For a maximum, fill from the minimum masses in descending score order
up to each cap. If the centroid misses its interval, adjust scores by a
linear function of position towards the violated face. As the price
increases, only pair crossings can change the ordering. At a crossing,
reverse the positional tie break to obtain both limiting centroids.
Mix those optima to hit the face. This attains the bound from the
adjusted scores because the active constraint holds at equality. The
price search and mixing use rational arithmetic. The image evaluation
still excludes floating point and small-loss approximation errors.

For the synthetic example the change from 5 to 10 s lies in
[−0.37555,−0.30304] K rounded outward. Combining the separate bounds
would give [−0.38243,−0.29612] K. This uses a hypothetical calibration.

近端测区、初态、下游无热源及截断条件同 fin_pair。远端各行给出相对
近端中心的左右坐标（米）与响应份额上下限。各段按位置排序、互不重叠、
严格位于 (0,L) 内，段内灵敏度均匀，间隙无响应。各份额总和为一，
全程不变。可用 centroid_m 限制加权平均位置。每行 contrasts 按时序
给出温度组合系数，对误差用绝对系数。每段用 fin_pair，再对同一组
份额分别求上下限。value_K 已包含 radius_K，所列份额使放松后的界
达到极值，误差符号和不同组合的极值未必能同时实现。

最大化时先从下限起按得分降序分配至上限。重心越界时向需要移动的
方向加入位置线性项。得分交点处按位置正序和逆序处理并列，混合两个
最优分配使重心恰好落在边界，达到线性项给出的界。此步用有理数，
镜像温度仍未计浮点和小散热近似误差。合成标定例 5 至 10 秒温差约
[−0.37555,−0.30304] K，分开取界则为 [−0.38243,−0.29612] K。

### Quantised thermal histories / 量化温度历程

`os-physics examples/fin_quantum.json --fields contrasts/2`

In fin_sensor, quantum_K specifies a full nearest-rounding step at
each near sample. Actual values may vary by half a step in either
direction. Interpolate **those same** uncertain knots linearly. This
assumes a calibrated conversion to kelvins with no clipping. It does
not model stale updates, independent interpolation error or thermal
lag. A separate near_error_K adds a continuous uniform error budget.

For a signed far contrast, fin_pair now accepts knot_weights (one row
of sample weights per contrast). Each knot_sensitivities row is the
derivative of that contrast with respect to the near knots for the
truncated kernel. The direct path transposes each segment integral.
On clock_Hz grids convolve the reversed contrast with the ramp
response, difference at consecutive knot ticks to price slope changes,
then transpose the slopes. Include the initial step separately.

For fixed masses sum the bin derivatives before taking the one-norm
and multiplying by half the quantum. This is knot_radius_K. If the
masses can vary, use a sum of the individual one-norms weighted by
the common profile. At the returned optimum the excess over using the
same knot errors everywhere is profile_relaxation_K. This upper bounds
how much the relaxed choice of signs costs for that objective. Include
a separate image allowance for the unknown perturbation via the
per-sample image_fraction times half the quantum. All contributions
are included in radius_K. The synthetic 0.1 K step gives a radius of
5.824 mK for the 7 to 8 s change versus 32.711 mK adding the two
radii. Roundoff is excluded.

quantum_K 为近端最近舍入的完整步长，逐点允许半步误差，真实折线
通过同一组扰动后的节点。假设换算到开尔文且不饱和，不含漏更、滞后
或另加的插值误差。near_error_K 可另加全程误差。fin_pair 给定
knot_weights 后返回截断核的节点灵敏度。直接算法逐段转置，等距网格
将逆序系数与斜坡响应卷积，在节点处差分后转置斜率，另计初始阶跃。

各段份额固定时先按份额合并灵敏度，再取一范数乘半步长。份额未知时
对各段分别取范数后加权。返回的极值分布上两者之差是放松误差符号
的代价上限。扰动的镜像截断误差按 image_fraction 另计，均已包含
在 radius_K 内。合成例 0.1 K 量化下，7 至 8 秒温差半径约 5.824 毫
开尔文，分别相加则为 32.711 毫开尔文。未计舍入计算误差。

For histories already expressed as ambient plus changes from the first
printed value, set subtract_initial=true. The same unknown initial rounding
is subtracted at every knot. Subtract the sum of the sensitivities from
the initial coefficient before taking absolute values. The initial change
is then exactly zero. Use a full quantum in the image allowance.

```sh
python -Werror -m benchmarks.fin_quantum ../50ss1.csv ../50ss2.csv
python -Werror -m benchmarks.fin_quantum ../50ss1.csv ../50ss2.csv --emit | os-physics - --fields contrasts/2
```

Repeat the long-history assumptions above for the two scored near traces
with a 4 mm far span, giving the upstream and downstream halves 55% and
45% of the response. Assume only 0.01 K display rounding. From 20 to
20.2 s the calculated changes including rounding are [15.629,15.837]
and [15.480,15.688] mK rounded outward. The radius is about 0.1033 mK
versus 7.5212 mK adding the separate radii. These conditional predictions
use no far observations. They leave the original failures unchanged.

若近端输入已是环境温度加上相对首个显示值的变化，则置
subtract_initial=true。初始系数减去灵敏度总和后再取绝对值，
镜像误差用完整量化步长。沿用前述两条已评分记录近端历程与理想
5 Hz 时钟，远端 4 毫米分两半，分别占 55% 和 45%。只假定 0.01 K
显示舍入。20 至 20.2 秒计算温差分别为 [15.629,15.837] 和
[15.480,15.688] 毫开尔文，半径约 0.1033 毫开尔文，分别相加
约 7.5212 毫开尔文。未取远端读数评分，原失败保留。

### Two first-order receivers / 两个一阶测温探头

```sh
os-physics examples/fin_lag.json --fields contrasts/2
python -Werror -m benchmarks.fin_quantum ../50ss1.csv ../50ss2.csv --lags-s .8 1.2
python -Werror -m benchmarks.fin_quantum ../50ss1.csv ../50ss2.csv --lags-s 1.2 .8
```

In fin_pair and fin_sensor set near_lag_s and far_lag_s for unloaded
first-order probes N and F, initially at ambient. The input polygon is
the **near indication**. The output is the far indication. A positive N
requires F>0 and an ambient first knot to avoid a differentiated input
step. With rounding, use subtract_initial for that initial constraint.
For this model a kink can require an instantaneous change in physical
temperature at the near span. Existence of an upstream heating process
that produces the input is an independent question.

In the Laplace domain multiply each spatial transfer H by
(1+Ns)/(1+Fs) = q+(1−q)/(1+Fs), q=N/F for F>0. Equal lags cancel.
A slower near thermometer gives a signed kernel. Multiply the input
and image error bounds by q+|1−q| since the extra first-order filter
has unit mass. Keep the same steady gain. The point comparison in
fin_pair requires equal lags.

Let m,p be the cumulative mass and first age moment of an image
kernel, and β=1/F. Define D as its convolution with exp(−βt).
The filtered step is m−D. The filtered ramp is the unfiltered ramp
minus F(m−D), giving the filtered first moment p−tD+F(m−D).
For distributed loss γ≥β evaluate D by multiplying the cumulative
mass at loss γ−β by exp(−βt). Otherwise the two shifted erfc terms are
complex conjugates. At positive t, x=d/(2√(αt)), evaluate

    D = exp(−x²−γt) Re erfcx(x + i√((β−γ)t)).

The quadrature and independent Laplace inversion tests include both
branches. Floating point error is excluded, especially cancellation
for F far longer than the observation window. The 0.8 and 1.2 s
synthetic case gives [−0.12831,−0.11608] K for the change over 7 to 8 s.

近远端均为无热负载的一阶探头，初始处于环境温度。近端输入折线为探头
示值。若近端时间常数 N 为正，要求远端时间常数 F 为正，首点严格为
环境温度，有量化时用首差。拐点可对应物理温度跳变，不保证有上游热源
能产生该输入。两端时间常数相等时抵消。否则按上式混合原空间核和再经
一阶滤波的空间核。近端更慢时系数异号，输入和镜像误差界乘绝对系数
之和，稳态增益不变。点探头对照仅适用于两端时间常数相等。

按滤波后的阶跃和斜坡响应求质量与一阶矩。分布损失率不低于滤波速率时
平移损失率计算 D；否则利用共轭对及上式的缩放余误差函数。独立积分和
拉普拉斯反演覆盖两支。未计浮点误差，尤其注意时间常数远大于观测窗时
的相消。合成例取 0.8 和 1.2 秒，7 至 8 秒温差约为
[−0.12831,−0.11608] K。

In the two rounded-record scenarios above, N=0.8 and F=1.2 s give
[15.511,15.698] and [15.439,15.626] mK over 20 to 20.2 s. Exchanging
the lags gives [15.759,15.997] and [15.479,15.717] mK. Only the first
trace separates the choices under display rounding alone. These are
counterfactual responses, not evidence of measured time constants.

上节两份近端首差输入取 N=0.8 和 F=1.2 秒，20 至 20.2 秒的变化为
[15.511,15.698] 及 [15.439,15.626] 毫开尔文，交换时间常数则为
[15.759,15.997] 及 [15.479,15.717] 毫开尔文。仅计显示舍入时，只有
首份的两种假设区间分离。两组时间常数均为假设。

### Continuous lag ranges / 连续时间常数范围

```sh
os-physics examples/fin_lag_range.json --fields ranges_K,cells
python -Werror -m benchmarks.fin_quantum ../50ss1.csv ../50ss2.csv --lags-s .8 1.2 --lag-radius-s .01 --lag-cells 2
python -Werror -m benchmarks.fin_quantum ../50ss1.csv ../50ss2.csv --lags-s 1.2 .8 --lag-radius-s .01 --lag-cells 2
```

With lag_cells, fin_sensor takes a closed near and far range, each for
one constant over the whole record and profile. Require a positive lower
far limit, an ambient initial indication and initial subtraction for
quantised knots. Output ranges_K in contrast order, including each
cell's interpolation allowance. The synthetic 7 to 8 s difference with
10 ms lag radii lies in [−0.12903,−0.11543] K rounded outward.

At fixed profile and knot errors, response is affine in N. It suffices
to bound its two endpoints. Split F into the requested cells [u,v].
Write E_j=(1+Fs)^(−j) and E_0=1. Twice differentiating the transfer
with respect to F gives, on the time derivative of the indicated input,

    2 H/F [q(E_1−E_2)+(1−q)(E_2−E_3)].

These are differences of normalised gamma densities. Their L¹ norms
are 2/e and 4/e² by splitting at ages F and 2F. Use the greatest
admissible polygon slope, including a full quantum on each difference.
For additional continuous error of unknown slope, multiply the expression
by s and use s E_j=(E_(j−1)−E_j)/F. This gives at most
8(q+|1−q|)/F² times that error before the spatial kernel.

Bound the spatial kernel mass by the steady point gain at the leftmost
bin edge. The subspan width filters have mass at most one and all
centres lie downstream. Similarly, the point-image peak sum P at that
edge bounds half the total variation of H. For weights c_i the mass
of the signed combination is bounded by the smaller of

    gain Σ|c_i|,   gain |Σ c_i| + 2P Σ |Σ_(j≤i) c_j| Δt_i.

The second follows by differencing adjacent kernel translates and
leaving the net weight on the final sample. Multiply this bound by
the temporal curvature bound and (v−u)²/8 for the chord error.
Endpoint extrema may use different profiles and signs, which gives
an outer interval. No interpolation across different records or
time-varying lag is assumed.

设置 lag_cells 后输入近、远时间常数区间，每个常数全历程、全测区
共用。远端下限须为正，初态为环境温度，有量化时取首差。按温差组合
次序返回已含插值余项的范围。各时间常数半径 10 毫秒时，合成例
7 至 8 秒温差范围约 [−0.12903,−0.11543] K。

近端常数仅需两端点。远端逐格按上式求二阶导数界，两个归一化伽马
密度差的绝对积分分别为 2/e、4/e²。折线斜率计入相邻点最大量化差，
其他无斜率限制的连续误差再按传递函数乘 s 后的绝对质量控制。
空间核质量、总变差分别由最上游边缘的点增益、镜像峰值和的两倍控制。
将相邻时刻的平移核相减，以前缀权重绝对值乘间隔，末点保留净权重。
与逐点绝对值求和取小者，再乘时间曲率和格宽平方的八分之一。
端点可分别取不同误差与测区分布，所得为外包。未涵盖时变时间常数。

For the 20 to 20.2 s changes above, 10 ms radii and two far cells
give [15.505,15.705] / [15.436,15.630] mK in the two runs. With the
lag centres exchanged the ranges are [15.750,16.007] / [15.476,15.720]
mK. Maximum interpolation charges are 0.496 and 1.560 µK, respectively.
The first record still separates the two lag boxes under the stated
rounding and ideal timing assumptions.

同一时段取 10 毫秒半径、两格远端时间常数，得 [15.505,15.705] /
[15.436,15.630] 毫开尔文。交换中心后为 [15.750,16.007] /
[15.476,15.720] 毫开尔文。两档最大插值余项约 0.496 和 1.560 微开尔文。
上述舍入与理想时序假设下第一份仍分离。

### One moving clock across the thermal convolution / 全热卷积共用时钟扰动

```sh
os-physics examples/fin_timing.json --fields contrasts/2
for j in 100 500; do
  for lags in '.8 1.2' '1.2 .8'; do
    python -Werror -m benchmarks.fin_quantum ../50ss1.csv ../50ss2.csv --prefix --lags-s $lags --lag-radius-s .01 --lag-cells 2 --jitter-us "$j"
  done
done
```

For fin_sensor give clock_uncertainty with jitter_s ≥ 0 and modes_s,
a list of vectors in seconds with one entry per knot. Each vector
has its own unknown scalar coefficient in [−1,1], fixed throughout
the record. Add independent jitter at each knot within ±jitter_s.
Move the input and output times **together** and use elapsed time
from the moved start. A rigid time offset cancels. All allowed clocks
must preserve strict ordering. Keep the first indication at ambient,
using subtract_initial for quantised histories. clock_Hz applies to the
nominal grid only. With lag_cells also enlarge gaps in the translation
cost and reduce them in the slope bound.

Write the nominal input x, its knot shift δ extended by linear
interpolation, and S and K for the spatial and receiver step and
impulse responses. For a sample at t the perturbed output rise is

    ∫₀ᵗ S(t−u+δ(t)−δ(u)) x′(u) du.

This follows by changing variables from actual to nominal time in
the convolution with the slope. The Jacobian cancels the rescaling
of each slope. Linearisation therefore integrates K times x′(u)
times the relative shift. Use image masses and first moments for
both endpoint weights. fin_pair with knot_weights and
timing_derivatives=true returns these signed time sensitivities in
K/s. Apply contrasts and timing modes before taking absolute values.

For each prefix let D bound the shift span by the sum of the mode
ranges plus twice the jitter. Let ρ<1 bound the absolute shift slope,
L bound the input slope including rounding and V bound ∫|K′| by twice
the image peak sum times the lag factor. The second-order remainder is
bounded by V L D² min(1, 1/(2(1−ρ))). At fractional shift θ the
change of variables on ages costs at most 1/(1−θρ), integrated
against 1−θ on [0,1]. For the linear timing term add the image tail
fraction times D times the largest nominal slope.

For the mixed term between knot rounding and time shift, write Q for
the full quantum and B for Q over the smallest gap. Per reading a
direct bound is B D times the kernel mass bound. Alternatively centre
the shifts so |δ|≤D/2. The target part integrates the rounding derivative
by parts and costs at most V Q D/2 per unit absolute weight since the
initial perturbation vanishes. Group all input parts as one signed
sum of kernel translates acting on δ times the rounding derivative,
then charge the preceding translation norm times B D/2. Use the smaller
bound. clock_remainder_K includes this mixed term, the Taylor allowance
and timing image tails. Extra continuous near error is covered by its
uniform gain at any times. None of this bounds floating point error.

在 fin_sensor 中以秒给出时钟向量，各乘全程固定的 [−1,1] 系数，
再逐点加独立抖动。近端折线节点和远端观测共同移动，从移动后的
起点计时，固定平移完全抵消。任一允许时钟须严格保序。初值等于环境，
量化时用首差。clock_Hz 只作用于标称网格。联合时间常数区间时同时
放宽平移界中的间隔、缩小斜率界中的间隔。

对斜率卷积从真实时刻换回标称时刻，雅可比与斜率缩放抵消，
得到上式。冲激响应乘标称斜率和相对时移，按质量和一阶矩积分，
在温差组合及模式内先合并再取绝对值。二阶余项由核总变差、折线
最大斜率和时移跨度平方控制。对分数位移 θ 的换元代价用
1/(1−θρ) 限制，其中 ρ 是时移斜率绝对值上限。

时间与量化的混合项可逐点按斜率误差乘时移跨度计算，或将时移居中后
对目标时移分部积分，对输入时移保留多时刻有符号的核平移组合，
两种界取小。clock_remainder_K 含混合项、二阶余项及时移的镜像
截断误差。未计浮点误差。

The commands verify both file hashes and keep only the causal prefix
through 20.2 s. The earlier per-reading mixed bound alone gave overlapping
first-run intervals at 100 µs, [15.4810,15.7291] and [15.7181,16.0400]
mK. Using the smaller bound gives [15.4889,15.7212] and [15.7335,16.0236]
mK, a gap near 12.45 µK. At 500 µs they overlap again, [15.4233,15.7868]
and [15.6649,16.0925] mK. Both jitter budgets give overlapping enclosures
on the second record. Overlap alone does not demonstrate attainable
equality. No jitter level was measured.

命令核验两文件后仅取至 20.2 秒的因果前缀。首份在 100 微秒抖动下
只用逐点混合界时区间仍重叠，约 [15.4810,15.7291] 与
[15.7181,16.0400] 毫开尔文。取两种界中较小者后约为
[15.4889,15.7212] 与 [15.7335,16.0236] 毫开尔文，间隙约 12.45
微开尔文。500 微秒时再次重叠，第二份两档均重叠。外包重叠本身
不证明存在相同温差，抖动值均为假设。

### Does the overlap contain attainable responses? / 重叠中是否存在可达温差？

```sh
for j in 100 500; do
  python -Werror -m benchmarks.fin_jitter_witness ../50ss1.csv ../50ss2.csv --jitter-us "$j" > "w$j.jsonl"
done
```

Use the same 102 elapsed samples. Compare scenario A (0.8,1.2 s)
and B (1.2,0.8 s), with lag radii 10 ms. Give A and B **independent**
allowed jitter and rounding errors. For each lag corner choose clock
shifts by signs of the time derivatives, increasing the A contrast
and decreasing B. Recompute the knot sensitivities on the moved grid.
Use 0.4999 of a display step times each preferred sign to avoid ties.
Retain each chosen shift and rounding vector. Re-evaluate directly
on the moved times, then maximise the inward margins over the corners.

At fixed chosen lags, initial_margin_K is the lower bound on B−A with
zero shifts and zero rounding errors. reversal_margin_K bounds A−B
from below at the chosen perturbations. Positive margins at both ends
bracket equality by continuously scaling those perturbations from zero.
All intermediate inputs are allowed. This tests equality of a single
change, not the whole record. Lack of a bracket is inconclusive.

| Jitter / 抖动 | Run / 记录 | Initial / 初始 (µK) | Reversed / 扰动后反向 (µK) |
|---|---|---:|---:|
| 100 µs | 1 | 258.69 | −15.24 |
| 100 µs | 2 | 61.43 | 183.22 |
| 500 µs | 1 | 258.69 | 114.38 |
| 500 µs | 2 | 61.43 | 310.76 |

For an independent numerical check, each equal-width subspan needs
only point propagation. Filter the input polygon first using the
elementary exponential response to each straight segment. Integrate
against both retained point-image densities by adaptive quadrature
over the fractional position in every segment. This avoids complex
erfc, transposes and cumulative kernel differences. Selected changes
agree within 5e−14 K. Both calculations use the same image truncation.
The quadrature estimator is diagnostic. Rounding error is not certified.

仍取前 102 点，允许两种滞后假设各自选取抖动与舍入误差。对每个滞后
角点按时移导数符号选时钟，再在实际移动后的网格求节点灵敏度，
按符号取 0.4999 步避开舍入边界。各组保留时移与舍入向量，直接正算，
在角点中选最有利的内侧界。固定所选时间常数，从无扰动到该扰动连续
缩放。上表初始 B−A 与末端 A−B 的下限均正时，必存在该次温差相等
的中间情形。未括住不等于不存在。此处不要求两个情形共用扰动，
也不证明整条记录相等。另将折线先作一阶解析滤波，再按各段相对位置
自适应积分两个保留的点镜像核。两算法相差小于 5e−14 K，均有相同
镜像截断，未认证浮点误差。

### Lag sensitivity on the same input / 同一输入上的时间常数敏感性

```sh
os-physics examples/fin_lag_change.json --fields primary_K,baseline_K,ranges_K
for j in 100 500; do
  python -Werror -m benchmarks.fin_quantum ../50ss1.csv ../50ss2.csv --prefix --lags-s 1.2 .8 --lag-radius-s .01 --lag-cells 2 --jitter-us "$j" --swap-baseline
done
```

For fin_sensor add baseline_lags_s = [near, far]. Use two numbers
for a fixed comparison, or two closed intervals with lag_cells.
Return the primary contrast **minus** the baseline contrast on the
same rounded near indications, clock and far sensitivity. Subtract
the two signed sensitivity rows before bounding knot errors, jitter,
timing modes and bin masses. Keep image allowances, extra continuous
input errors and nonlinear remainders separate, even for identical
pairs. Thus the resulting bounds can be wider than the attainable
differences.

For intervals, interpolate each model independently in its own far
lag, with its own near endpoints. A difference of two interpolants
is a convex combination of four paired corner differences by taking
the product of their interpolation weights. Add the two chord error
bounds. This covers independent choices of the two constant lag pairs
but keeps the same data in every comparison. The number of paired
cells grows quadratically with lag_cells. In the synthetic example
the two marginal intervals for the 7 to 8 s change overlap, while
the paired change lies in [7.136,15.565] mK.

fin_sensor 可另给 baseline_lags_s 两个常数，使用 lag_cells 时给两个
闭区间。主方案减基准方案，两者共用近端示值、时钟、舍入误差及远端
测区份额。先减灵敏度再计误差。镜像、额外连续输入误差和非线性余项
仍独立计入，即使方案相同也可能得到非零半径。两个远端时间常数独立
插值，其权重相乘便得到四个配对角点的凸组合，再加两个插值余项。
配对格数随 lag_cells 平方增长。合成例两个 7 至 8 秒边际区间重叠，
但配对差为正，约 [7.136,15.565] 毫开尔文。

For B minus A in the two scored prefixes, sharing the errors gives
[207.50,343.77] and [7.34,124.20] µK at 100 µs, [201.12,350.54]
and [1.53,130.07] µK at 500 µs. Thus even a bracketed equality with
separately varied inputs need not imply equality on one waveform.
The small second lower bound excludes floating point, physical
input and model errors. No measured lag preference follows.

两条近端记录共用各自扰动时，B 减 A 在 100 微秒抖动下为
[207.50,343.77] 和 [7.34,124.20] 微开尔文；500 微秒时为
[201.12,350.54] 和 [1.53,130.07] 微开尔文。允许两组独立扰动时
可达相同示值变化，不代表同一波形也可达到。较小下限未计浮点、
物理输入与模型误差，不能推断真实时间常数。

### A separate integration budget for each witness / 见证独立积分误差

```sh
for j in 100 500; do
  for n in 4 8 12; do
    python -Werror -m benchmarks.fin_jitter_integral ../50ss1.csv ../50ss2.csv "w$j.jsonl" --jitter-us "$j" --order "$n"
  done
done
```

Generate w files with fin_jitter_witness above. Read only the lag
pairs and perturbations, check their bounds, then rebuild both the
unperturbed and moved traces. Ignore all reported temperatures and
margins. This check neither differentiates the image kernel nor uses
the supplied clock derivatives. Both subspans have exactly the near
width, so only the two point transfer paths at each centre are needed
before the tip truncation.

Integrate over age, splitting at ramp knots. Drop ages below 1 ms,
charging the lossless erfc mass of each path. Dropping all later
image pairs is equivalent to one delay factor of distance 2L on
the complete transfer, so charge erfc(L/√(αt)). Use the largest input
amplitude times q+|1−q| for both costs. A negligible 10⁻²⁹⁰ amplitude
allowance is included for very small tails.

On each remaining panel of centre c and half-width h use the disk
radius r=min(c/2,F), bisecting until h/r≤1/3. The image kernel modulus
is bounded by substituting c−r for age in its algebraic denominator
and distributed loss, and 1/(c+r) for inverse age in the Gaussian.
For the filtered ramp with slope s and transient amplitude B at the
centre, add r|s|+|B| expm1(r/F) to its centre magnitude. Multiply the
two bounds to get M. For n-point Gauss quadrature both the integral
and the positive rule are exact on the Taylor polynomial through
degree 2n−1. Charge both remainders with 4hM(h/r)^(2n)/(1−h/r).

At order 4, the second record's initial margin is unresolved at both
jitter levels. Order 8 brackets both reversals at 500 µs and the second
at 100 µs. The largest change radius falls below 1.36 nK at order 8 and
0.060 pK at order 12. These analytic budgets exclude floating point
errors, including quadrature nodes, weights and filter state updates.
A negative reversed margin cannot exclude a better witness.

使用上节的 w 文件，只读时间常数、时移和舍入扰动，检查范围后独立
重建温差，不采信保存的预测。对扩散年龄分段积分，首毫秒及遗漏镜像
按无损核累积质量控制。每段在半径为中心年龄一半和远端时间常数中
较小者的复圆盘上界定核与滤波折线模长。二分到半宽至多为半径三分
之一，将泰勒余项同时计入积分与正权高斯求积。四阶时第二记录两档
初始间隙均未决。八阶时 500 微秒两份、100 微秒第二份均括住反转，
最大温差半径小于 1.36 纳开尔文，十二阶小于 0.060 皮开尔文。未计
浮点误差，含节点、权重及滤波递推。某个见证未反转不代表不存在。

### Can one probe cool another? / 探头会影响另一支吗？

```sh
os-physics examples/fin_loaded.json --fields probes/1/exposure_K,probes/1/contact_J,rod_residual_J
```

`fin_loaded` takes left-end power in W on each time interval, an
insulated tip and a constant ambient. Both rod and probes start at
ambient. Temperatures are **excesses** in K. Use axial conductance
times length kA in W m/K, capacity per length in J/(m K) and positive
lateral conductance per length in W/(m K). Give each isothermal bead
its total heat capacity C, total contact conductance g over an axial
interval and a conductance b to ambient through its wires. The rod
loses g(T(x)−B)/width W/m under this contact, where B is the bead
temperature. Thus C B′ = g(mean(T)−B)−bB. Contacts may overlap and
each draws its own heat. A bead can return heat as the rod cools.

输入分段常数左端功率，远端绝热，环境恒定。杆和探头初始与环境等温，
全部温度为超环境温度 K。给出 kA（W m/K）、单位长度热容（J/(m K)）、
正的单位长度侧面热导（W/(m K)）。每个等温探头给出轴向区间、总热容
C、均布接触总热导 g 和通向环境的引线热导 b。区间内杆每米损失
g(T(x)−B)/区间宽度 W/m，探头温度 B 满足上式。允许区间重叠，独立
计算各自换热。冷却时探头可向杆回热。

Use equal cell-centred volumes, conductances kA/Δx, and apportion g
by exact overlap length with each piecewise constant cell. Dense
generalized eigensolution and exponential integration of every mode
give knot values (rod mean, span mean `surface_K` and `bead_K`) and
interval means of B (`exposure_K`). Split a power plateau to specify
a read window. Energies are per interval. Positive contact heat enters
the bead, positive side and lead heat leave for ambient. Each residual
is net input minus storage change. Small residuals test bookkeeping,
not spatial accuracy.

均匀有限体积中心间热导为 kA/Δx，按各常值单元重叠长度分配接触热导。
稠密广义特征分解后逐模态指数积分。节点输出杆均温、接触区平均杆温
和探头温度，每段输出探头平均示值。细分同一功率平台即可指定测量窗。
能量逐段给出，接触热以进入探头为正，侧面和引线散热以流向环境为正，
残差为净输入减储热变化。收支相符不能判定空间误差。

Synthetic 20–20.2 s far exposures for 150/300/600 cells are
1.053433/1.053471/1.053482 K. Set only `probes[0].lead_W_K` to zero
and obtain 1.073224/1.073358/1.073394 K. No radial spreading, lead
storage, electronics, measured timing or fitted contact data here.
This does not rescore the measured runs.

合成例 150/300/600 格远端 20–20.2 s 平均示值如上。仅取消近端引线
散热使远端也升温约 20 mK。未计径向扩散、引线储热和电路，未使用实测
时序或标定接触数据，不重评实测留出。

### Heating and sensing at multiple ports / 多端加热与测温

```sh
os-physics examples/fin_impedance.json --fields real_K_W/0/2/0,imag_K_W/1/2/0
```

`fin_impedance` uses the same loaded fin in steady or sinusoidal
operation. At each frequency the complex matrix (real and imaginary
parts in K/W) maps powers entering the left end, tip and beads, in
that order, to the temperatures there. Rows measure, columns heat,
with exp(+i 2πft) convention. A zero-power end is insulated. An empty
probe list gives the bare rod. For a calibration with electrical bead
heating, include only power actually deposited in the bead.

沿用上节探头模型。各频率给出复热阻矩阵实部和虚部（K/W），端口顺序为
左端、右端、各探头。列为注入功率，行为温度，约定 exp(+i 2πft)。端点
不加热即绝热。探头列表为空可计算裸杆。若用电热自校，只计实际沉积在
探头内的功率。

Split at all contact edges. On a segment of length d let g be the
vector of local contact conductances integrated over d, k the axial
coefficient kA, H=d(h+i 2πfc)+sum(g) with side loss and capacity per
metre h,c. The local particular temperature is g·B/H for bead phasors
B. After subtracting it, endpoint shape functions are hyperbolic
sines with mean tanh(z/2)/z, z²=Hd/k. Use these means for the bead
balance and exact endpoint fluxes for the rod. This removes the cell
grid. Very short segments or extreme conductances may still make the
linear solve ill-conditioned.

按接触边界分段。段长 d 内各接触热导组成向量 g，轴向系数 k=kA，单位长
侧热导和热容 h,c。令 H=d(h+i 2πfc)+sum(g)，B 为探头温度相量，减去
特解 g·B/H 后，两端形函数为双曲正弦，均值 tanh(z/2)/z，z²=Hd/k。
按此均值及端部热流联立求解，无需空间网格。极短分段或极端热导仍可能
导致病态。

The synthetic first bead sees 80.162430 K/W at DC and
25.793478−35.975420i K/W at 5 mHz from the left port. With
`fin_loaded`, times [0,10000] s and power [1] W, 150/300/600 cells
give 80.129956/80.154298/80.160396 K at the final time.
合成例左端激励的首探头直流及 5 mHz 响应如上，另用上节有限体积法
计算 1 W 恒功率至 10000 秒对照。无实测校准或浮点误差认证。

### Two shunts predict a third / 两档引线热导预测第三档

```sh
os-physics examples/fin_wire.json
python -m unittest discover -s tests -p test_fin_wire.py
```

For the same linear apparatus, ambient, input power and reference
phase, change only a single bead's known conductance b to ambient.
Supply that bead B and another reading X as [real, imaginary, radius]
in K above ambient at DC (imaginary zero) or a single frequency.
Use independently calibrated measurements. A timing uncertainty t
adds 2|centre| sin(π min(ft,1/2)) to each radius. This covers phase
rotation, assuming the phasors are otherwise correctly demodulated.
Shared errors may make these independent disks conservative.

同一线性装置、环境、热源和相位基准下，只改变一个探头至环境的已知
热导 b。输入该探头 B 和另一读数 X，均用 [实部,虚部,半径] K 表示
超环境温度，直流时虚部为零。使用独立标定读数。给定对时误差 t，
按上式扩大圆盘半径，只涵盖相位转动，假设其余解调正确。独立包络
处理共用误差时可能偏宽。

For the zero-shunt system's response and impedances,
B=B₀−Zbb bB and X=X₀−Zxb bB. Interpolate **1/B and X/B**,
which are affine in b. With real interpolation weights u,v,
the predicted readings are AB/D and (uBX+vAY)/D for observations
(A,X),(B,Y), D=uB+vA. Bound the perturbed numerator minus the
nominal prediction times the perturbed denominator by triangle
inequalities, then divide by a lower bound on |D|. A zero-containing
bead or denominator disk returns unresolved. Extrapolating to b=0
leaves the bead attached. Altered contacts, uncalibrated conductances,
different ambient offsets or changed drive invalidate the comparison.

无引线热漏时的响应和热阻满足上式，故按热导对 1/B 和 X/B 线性插值。
预测分子减去名义预测值乘分母，按三角不等式包络，再除以分母模下限。
探头或分母圆盘含零则未决。外推至零引线热导仍保留探头；接触改变、
热导未标定、环境偏置不一致或激励变化时不可直接使用。

Synthetic point-contact Green function check (test above) at 1 and
3 mW/K predicts 5.479228 K remotely at 2 mW/K. Linear interpolation
of temperature gives 5.529334 K. For finite contacts use the first
column of `fin_impedance` at 5 mHz times 0.1 W, same shunts, rounding
components to six decimals. The example assumes ±2 ms timing and
1 µK reading disks. It predicts 0.75229749−2.61786815i K with
178.4 µK radius containing the direct third calculation. These
are conditional calculations without floating-point certification.
合成点接触解析核对及有限接触复算如上。后者用 0.1 W、5 mHz，
分别假设 ±2 ms、1 µK 误差，预测圆盘包含直接计算的第三档。
没有实测校准或浮点误差认证。

### Continuum exposure with probe feedback / 探头反馈下的连续体曝光

```sh
os-physics examples/fin_gate.json --fields windows/0
python -m unittest discover -s tests -p test_fin_gate.py
```

`fin_gate` keeps the loaded contacts, exact spatial segments and
initial ambient. The left-end drive is zero outside `times_s`.
Each [left,right] in `windows_s` may cross any power changes.
Output means follow probe order. For the 20–20.2 s window, the
second bead reads 1.053485854 K. With the first lead conductance set
to zero, it reads 1.073406016 K. At 600 cells the corresponding
`fin_loaded` change is 19.912001 mK versus 19.920162 mK here.

沿用连续分段解和带负载探头。初始与环境等温，时段外左端输入为零。
每窗可跨多个功率跳变，按探头顺序给出平均超温。合成例首窗第二探头温升
及仅取消第一探头引线散热的结果如上。600 格有限体积与连续体的差值
预测相差约 8 µK。

For each age t>0 invert Z(s)/s², the **integral** of a unit step
response. Apply signed power jumps and difference the two gate
edges. With N=`nodes`, μ=0.3N, h=2.5/N, use q=st=μ(1+ix)² on
x=jh, −N≤j≤N. The contour passes right of zero and all negative
poles, and exp(q) decays on the tails. The ramp integrand is
t exp(q) μ(1+ix) Z(q/t)/(π q²).

For ports 0,j set M=√(Z₀₀(0) Zⱼⱼ(0)). The positive symmetric
thermal energy form (conduction, side, contacts and leads) controls
point traces in one dimension and bead values. In its orthonormal
basis diagonalizing heat capacity, Z is a sum of cross products of
port coefficients times λ/(λ+s) for positive decay rates λ. Absolute
cross products sum to at most M by Cauchy–Schwarz. On x→x+iy with
a=1−y>0 each multiplier is bounded by |a+ix|/a, by minimizing its
inverse magnitude over positive λ. Hence the integrand divided by
tM is bounded by exp(μ(a²−x²))/(π μ a³).

For each sign of the nonzero Fourier aliases of the infinite
trapezoid sum, shift the Fourier integral to y=0.8 or −1.5 for
decay and sum the geometric series. Integrate the Gaussian bound
beyond Nh for omitted samples. The total bound per tM is

```text
[Σ_y exp(μa²) √(π/μ) / (a³ (exp(2π|y|/h)−1))
 + exp(μ(1−(Nh)²))/(μNh)] / (πμ).
```

`inversion_bound_K` sums with absolute jump weights and divides
by gate length. It excludes roundoff and input/model uncertainty.
At 24 and 32 pairs, the example's first far means differ by about
0.1 pK despite much smaller analytical truncation terms. More nodes
increase cancellation. Narrow late windows can also lose digits.

按每个功率跳变反演单位阶跃响应的积分 Z(s)/s²，再取窗端差。正定热能
形式控制一维点值和探头温度，按容量对角化，交叉系数绝对值之和不超过
两端直流自热阻的几何平均 M。复平移后用上式界定各模态因子和高斯尾。
无限梯形求和的正负频率混叠项分别平移后按几何级数求和，截断项用尾部
积分包络。误差按各项 tM、功率跳变绝对值加权后除以窗长。只界定解析
反演误差，未计浮点、输入和模型误差。24 和 32 对节点的远端首窗读数
相差约 0.1 pK，已超过各自截断项。过多节点和晚期窄窗均可加剧消减。

### Wire storage at fixed DC loss / 直流热导相同时的引线储热

```sh
os-physics examples/fin_gate.json examples/fin_wire_mass.json --fields windows/0,windows/2
```

In `fin_gate` and `fin_impedance`, a bead may specify total
`lead_capacity_J_K` C and total `lead_side_W_K` H (both default
zero). For a uniform wire, axial conductance b=`lead_W_K` is kA/L,
positive when C or H is present. Fix its far end at ambient.
The heat equation on normalized length gives input admittance
b z coth(z), z²=(H+sC)/b. Use b at z=0. This passive line adds
another positive energy and capacity form to the inversion argument.
Only wires with matching H/b and C/b can be combined
by simply summing all three parameters in general. Do not use the
real-shunt calibration with varying unmodelled wire dynamics.

两种连续体入口可给各探头添加均匀引线总热容 C 和总侧热导 H，默认零。
轴向热导 b=kA/L，有储热或侧散热时须为正，远端恒为环境温度。按归一化
长度的一维热方程求输入热导如上，零点取极限 b。反演推导中增加引线的
非负热能和容量项。一般只在 H/b、C/b 均相同时可直接相加三项参数合并
引线。引线动态改变时不能直接套用实热导两档标定。

At H=0, the DC response is independent of C. In this synthetic
comparison 30 mJ/K of wire on the first bead lowers the far mean
from 1.053486 to 1.035901 K at 20–20.2 s but raises it from
0.416002 to 0.422087 K at 120–480 s. The low-frequency expansion
b+sC/3 suggests adding 10 mJ/K directly to the first bead instead.
That approximation gives 1.033624 K in the first gate.
H=0 时直流结果与 C 无关。合成例首支引线增加 30 mJ/K 使远端早窗降温、
晚窗升温。若按低频展开仅给首珠附加 C/3，远端首窗仍低估约 2.28 mK。

### Separate contact, bead and wire / 区分接触、探头和引线

```sh
os-physics examples/fin_contact.json
```

Supply a separate nonloading reading S of the **actual loaded** span
mean and a simultaneous bead reading B, as their excess ratio S/B.
Use a DC interval and a harmonic disk [real, imaginary, radius].
Include calibration and division errors in these inputs. Both B
denominators must exclude zero. The optional relative timing radius
in seconds expands only the harmonic disk by its rotation chord.
Independently bound the axial lead conductance b in W/K. Use one
uniform lead, no lead side loss, fixed ambient tip and no bead
heater. Common time shifts of a pair cancel.

独立无扰测量**已加载**区间的平均超温 S，同步读取探头超温 B。
给出直流比值 S/B 区间和交流比值圆盘 [实部, 虚部, 半径]，已涵盖标定
和相除误差，两分母均应排除零。可另给相对时间误差秒数，按弦长扩大
交流圆盘，共同时偏抵消。引线轴向热导 b 需独立给界。仅适用单根均匀
引线、无侧面漏热、远端恒为环境温度、探头本身无源。

Let D be the DC ratio minus one. Then g=b/D and
(S/B−1)/D = F(x)+iy, with x=ω C_wire/b, y=ω C_bead/b and
F(x)=√(ix)coth(√(ix)). Its expansion
1+Σₙ 2ix/(π²n²+ix), n≥1, has strictly increasing real part
for x≥0 and imaginary derivative bounded in magnitude by
Σₙ 2/(π²n²)=1/3. Bisect the real interval, then apply this
Lipschitz bound from its midpoint in x to constrain y.
If D straddles zero the scale remains unresolved. Without b,
scaling all three thermal parameters and b equally preserves the
ratios. Outer bounds discard correlations and do not prove
feasibility. Floating-point errors are excluded. Near F=1,
roundoff in the real part can dominate the inferred wire capacity.

直流比值减一为 D，接触热导 g=b/D。上式级数实部严格递增，按实部
二分反求 x；在 x 区间中点用虚部导数界 1/3 包络 y。D 跨零时未决。
缺少 b 时所有热参数同比缩放保持不变。外界忽略相关性，不能证明
可行，未计浮点误差，F 接近 1 时尤其难反求引线热容。

The synthetic case with b=1±0.01 mW/K, 0.1 Hz and ±0.5 ms
bounds g to 9.890–10.111 mW/K, bead capacity to 3.873–4.129 mJ/K
and lead capacity to 29.492–30.513 mJ/K. Generate the nominal
ratio with g=0.01 W/K, C_bead=0.004 J/K and C_wire=0.03 J/K.
合成例用上述名义值生成比值。结果未用于实测杆件标定。

### Which exposure belongs to a delayed read? / 延迟读取对应哪个曝光窗？

```sh
os-physics examples/fin_timed.json
```

`fin_timed` takes the inputs of [fin_flag](fin_holdout.md#a-single-pending-read-flag--只保留一个待读标志)
in `timer` and the physical parameters of `fin_gate` in `rod`.
Power knots are signed integer microseconds from timer tick zero.
Each contrast term [row, bead, start offset µs, width µs, weight]
uses zero-based indices. Gate start equals the chosen read instant
plus the offset. Use several terms on the same row for shared timing.
The gate offsets and widths themselves are assumed known, with no
additional sample hold.

输入上述定时器和连续体模型，功率节点相对第零次触发用有符号整数微秒。
每项为 [行号, 探头编号, 起点偏移微秒, 窗宽微秒, 权重]，下标从零开始，
读取时刻加偏移给出窗起点。同行共用时刻，假设偏移和宽度已知，没有
额外的保持过程。

A nonnegative heat input preserves nonnegative excess temperatures:
at a zero minimum neither diffusion nor thermal exchange can cool a
component below ambient. Therefore each positive step response
and its sliding mean are nondecreasing (subtract time translates).
Split signed drive jumps and use opposite time extrema for negative
weights. Include the analytical inversion budget at each endpoint.
Bisect the widest read range among requested rows and recompute
jointly feasible schedules on both sides, stopping at `partitions`
or fixed times. `outer_K` covers the union. The low and high traces
are attainable timing witnesses with their own contrast intervals,
not guaranteed optimizers. As with fin_gate, floating-point error is
outside this budget.

非负热源保持超温非负，因为温度在零最小值处不会因扩散或换热继续降温。
将时间平移的阶跃相减可知正阶跃响应及滑动均值非减。按功率跳变与权重
乘积的符号取端点，并计解析反演误差。每次对指定行中最宽读取范围二分，
两边各自重算可行时序。达到分区数或指定时刻固定后给出联合外界及两个
可行见证，未必最优，未计浮点误差。

For the synthetic second bead, compare the final two 100 ms gates
before row 1. One partition allows −7.888 to 23.585 mK in the
outer calculation. Separating the two trigger branches gives
7.774 to 7.932 mK. Both branches still fit the last timestamp.
合成例比较第 1 行读取前最后两个 100 ms 窗。单区间外界跨零，
分开两种触发后为正。两种仍均符合末行校时。

### Uncertain contact and wire properties / 接触与引线参数区间

```sh
os-physics examples/fin_phasor_range.json --fields real_K_W/2/3/0,imag_K_W/2/3/0,radius_K_W/2/3/0
```

Give `fin_impedance` one `probe_ranges` dictionary per bead.
Replace selected positive conductances and capacities by [low,high]
intervals containing the nominal specification. Omitted parameters
are fixed. The example rounds the preceding calibration bounds
outward, mapping bead heat capacity to `capacity_J_K`. For each
matrix entry the extra output gives a complex disk radius in K/W.
At 0.1 Hz the second bead's response to left heating is
0.0547404+0.3163913i K/W with radius 0.002069 K/W rounded up.
Both components remain positive under these variations.

每个探头提供一个区间字典，指定含名义值的正热导和热容上下限，
其余参数固定。例子将前述合成标定外界向外舍入，探头热容对应
capacity_J_K。每个复热阻元素给出一个圆盘半径。0.1 Hz 左端激励下
第二探头的实部、虚部在给定范围内均保持为正。

Work before spatial condensation. Write A=K+iωC and A′=A+D
for nominal and perturbed forms. In H′=K′+ωC′ energy units,
the inverse of A′ has norm at most √2 by rotating through −π/4.
Let E include each changed form with its largest absolute parameter
change (capacities multiplied by ω). Then |vᵀDu| ≤ √(E[v] E[u])
and E ≤ η H′, with η the largest change divided by the corresponding
lower limit. Apply the identity

    A′⁻¹ − A⁻¹ = −A⁻¹ D A⁻¹ + A⁻¹ D A′⁻¹ D A⁻¹.

For nominal unit port solutions u,v the impedance difference is
therefore bounded by (1+√2η)√(E[v] E[u]). To bound E, weight the
entire dissipation of each contacted interval by its largest contact
fractional change. Obtain that dissipation from the real part of
the endpoint and bead heat fluxes paired with conjugate temperatures.
Wire dissipative and storage energies follow from the real and
imaginary parts of its admittance times squared bead amplitude.
This includes the nonlinear remainder. No floating-point guarantee
or uncertainty in geometry, rod properties, timing or power.

空间消元前取热导与频率乘热容之和作为能量形式。相位旋转 −π/4
后可得扰动逆算子范数上界 √2。各变化项按参数最大绝对变化组成
E，η 为最大变化与对应下限之比的最大值。由上式和柯西不等式得到
包含余项的界。每个接触段按最大相对接触热导变化乘整段耗散，
由两端与探头处的热流和共轭温度内积实部求得。引线耗散与储热项
用输入热导实虚部和探头温度幅值平方求得。未计浮点、几何、杆材、
时序和热源误差。

### Shared calibration across delayed gates / 延迟测量窗共用标定

```sh
os-physics examples/fin_gate_range.json examples/fin_timed_range.json
python -c 'import json; print(json.dumps(dict(json.load(open("examples/fin_timed_range.json")), nodes=18)))' | os-physics - --fields outer_K
```

Use the same `probe_ranges` in `fin_gate` or inside `fin_timed.rod`.
For a gate add `parameter_bound_K` to the nominal inversion budget.
For a timed contrast the parameter bound is included in the outer
limits and witness intervals. Each timing extremum is chosen by
monotonicity, valid for every parameter choice. At those times keep
all signed ramp terms for a given bead on the same thermal system.

在 fin_gate 或 fin_timed 的 rod 中给出同一组参数区间。单窗将参数项
与名义反演项相加；时序温差外界和见证区间已含两项。先按所有参数均
成立的单调性选取时序端点，再将同一探头各带符号项按同一系统处理。

Group ramp ages t within a factor of two of the largest remaining
age T. Use s=(1+ix)²/T and h=(8/N²)^(1/3). For each port use
the sum of signed coefficients times exp(st) **before** taking
the magnitude and multiplying by the resolvent difference bound.
In the preceding energy proof rotate by −arg(s)/2. In K+|s|C
energy the inverse bound becomes √(1+x²). The real part of
(1−ix) times complex thermal work now gives the full energy.
Weight the wire energy by its largest fractional parameter change.

Apply the previous ramp tail and alias bounds separately to both
systems, with μ=t/T and time prefactor t, hence t/μ=T.
If every conductance is at least a fraction m of nominal (m≤1),
the new DC port scale is at most M/m by energy ordering. Nominal
gate integration still uses its original contour. Bounds cover
parameter effects and quadrature in exact arithmetic only.

以最大剩余时龄 T 为准，合并 [T/2,T] 内各时龄。同一端口先求带符号
系数乘 exp(st) 的和，再取模乘复热阻变化界。能量推导旋转负半相角，
改用 K+|s|C，逆算子界如上。引线按最大相对参数变化计。两系统分别
使用原反演尾项和混叠界，μ=t/T。各热导至少为名义值的 m 倍时，新
直流尺度不超过 M/m。仍未计浮点和模型误差。

With 32 pairs the far 20–20.2 s single gate has a parameter radius
of 5.586 mK rounded up. The two 100 ms gates with the same
calibration and uncertain trigger give a contrast in
[7.716,7.990] mK. At 18 pairs the bound [−52.482,68.173] mK
leaves the sign unresolved. This is synthetic and assumes identical
parameters throughout, with no measurement rounding.
32 对节点的单窗参数半径如上。合成双窗共用参数且读取时刻不确定，
32 对时外界为正，18 对时仍跨零。未计示值舍入。

### From bead heat to displayed codes / 从探头温度到显示码

```sh
os-physics examples/fin_codes.json
```

`fin_codes` uses the timed model with integer contrast weights
summing to zero. Assume a constant ambient, an ideal Type T
junction, a constant exactly compensated reference, rectangular
**voltage** averaging and one nearest rounding of absolute Celsius
(ties either way) to the given quantum. All gates are checked against
the Type T domain using a conservative positive-system bound.
Additional digital filtering, uncompensated drift or rounding
temperature differences directly require separate models.

沿用时序模型，对比权重为和为零的整数。假设环境恒温、理想 T 型接点、
参考端恒温且补偿精确，先矩形平均电压，再对摄氏温度按指定量子做一次
最近舍入，平局两侧均可。用正系统外界检查温度域。额外滤波、补偿漂移
或直接舍入温差需另行建模。

For a unit heat step at positive age a the change over width d is
bounded by M times the maximum of exp(−λa)(1−exp(−λd)), namely
d/(a+d) times (a/(a+d))^(a/d). Use 1 for a window crossing onset.
Use the previous spectral DC scale M enlarged by 1/m, add absolute
step contributions and cap by the full power span times this scale.
This bounds each temperature span R throughout its gate. The Type T
curve is convex, with curvature below 0.5 µV/K² and slope above
15 µV/K (see test_type_t). By the variance bound R²/4 the excess
of the voltage-based indication over the temperature mean lies in
[0,min(R,R²/240)] in numerical kelvin. Include this signed effect
and half a count per reading before restricting to the integer
contrast lattice.

阶跃经过 a 秒后，窗宽 d 内各模态变化系数最大值如上，跨越起点时取 1。
用经参数区间放大的直流尺度，按阶跃绝对值相加并以全功率范围限制，
得到窗内温差上界 R。T 型曲线凸，按曲率、斜率及方差上界 R²/4 得到
电压平均后示值高出温度平均值的界。按权重符号计入，再考虑各半码
舍入误差并限制在整数格点。

Synthetic 25.004 °C ambient and 0.01 K quantum give an analog
contrast in [7.713,7.994] mK but either zero or one displayed
count. The two timing witnesses at nominal parameters yield
[2606,2605] and [2604,2604]. The low/high labels describe the
thermal witnesses, not an ordering of rounded readings. In general
code intervals are outer limits. Here each replay gives singletons,
so both outcomes occur in the model. No floating-point certification
or identification of a specific instrument.
合成例未舍入温差为正。按名义参数回放两条热时序，显示码各自唯一，
可得到一码或零码之差。low/high 指热时序见证，显示码次序可不同。
一般区间只给外界，未计浮点，也不代表实际仪器。

### One relative clock across calibration tones / 多频标定共用一个相对时偏

```sh
os-physics examples/fin_delay.json
python -c 'import json; a=json.load(open("examples/fin_delay.json")); a["tones"].pop(); print(json.dumps(a))' | os-physics -
```

Use `fin_contact` assumptions with several independent harmonic disk
observations of S/B and one delay d. The recorded ratio is the
physical ratio multiplied by exp(+i 2πfd). For each delay subinterval
rotate back at the midpoint and expand each disk by its maximum
rotation chord. Take b=1 in the single-frequency inversion to
intersect the two capacity-to-conductance ratios **before** applying
the common lead range. Discard empty intersections. Bisect remaining
cells until width ≤ resolution_s and join adjacent cells. Each
branch gives an outer cover. Its extremes need not be attainable.
The optional trial evaluates one parameter set and one delay directly
against every original disk, reporting radius minus distance.
This assumes pure relative timing without frequency-dependent phase
distortion and omits floating-point errors.

沿用单频接触标定假设，多频 S/B 示值共用相对时偏 d，符号如上。
每个时偏区间按中点反向旋转，按最大弦长扩展。先以单位引线热导
求两个热容与热导比，跨频取交后再乘共同热导区间。排除空交，二分至
指定分辨率并合并相邻格。各支路只给外界。可另将一组参数和时偏直接
代回每个原圆盘，输出半径减距离。假设无额外频率相关相位畸变，
未计浮点误差。

The synthetic 1 and 2 Hz readings retain four branches in ±2 s.
The 14.3 ms trial and shifts by −2, −1 and +1 s all fit.
Adding 0.1 Hz leaves one branch inside [14.160,14.466] ms.
The original trial still fits. These are separate calibration
observations and provide no clock estimate for the rod logs.
合成例 1 和 2 Hz 留下四支，14.3 ms 及其三种整秒平移均可行。
加入 0.1 Hz 后只余一支，包含原见证。不能据此推断实测杆件时钟。

### Calibration with lateral heat loss / 引线侧散热标定

```sh
os-physics examples/fin_side.json
python -c 'import json; a=json.load(open("examples/fin_side.json")); a.update(side_ratio=None,side_cells=1,trial=None); print(json.dumps(a))' | os-physics -
```

For both `fin_contact` and `fin_delay`, optionally specify
`side_ratio` as limits on h=H/b for the uniform lead above.
For the delay search subdivide this interval with `side_cells`.
Each retained delay cell must have some common lateral-loss cell
whose outer bounds overlap across frequencies. A trial supplies
`lead_side_W_K` in W/K, default zero.

For F(z)=√z coth(√z), replace b/g in the DC equation by bF(h)/g
and the AC line factor by F(h+ix). In the partial fractions
1+Σ 2z/(π²n²+z) the real part increases with x≥0 at fixed h≥0
and the complex derivative is bounded by 1/3 for Re z≥0.
Enclose the DC factor by its endpoint values and enlarge the AC
disk by one third the cell half-width before inverting at the
central h. Independent ladder checks use 512 sections.

两个标定入口都可指定均匀引线侧热导与轴向热导比 h 的上下限。
时偏搜索可再将此区间分格，同一格必须使跨频外界有交。直接代回时
给出实际侧热导 W/K。直流和交流引线项按上式修正。级数实部关于
非负 x 严格递增，右半平面导数模不超过 1/3。按端点包络直流因子，
交流圆盘增加格半宽的三分之一后按中心 h 求逆。另用 512 段链路核对。

This separate synthetic case uses H=0.5 mW/K. With h in [0.4,0.6]
and 16 cells the retained delay range is inside [14.031,14.594] ms,
including the 14.3 ms trial. Forcing insulation leaves no branch in
the prescribed 13–16 ms search. No measured wire loss was supplied.
独立合成例 H=0.5 mW/K。上述区间 16 格保留 14.3 ms 见证；若强制
绝热则指定的 13–16 ms 内无解。尚无实测引线热漏。

### Asynchronous calibration samples / 异步标定原始示值

```sh
os-physics examples/fin_tones.json --fields calibration
```

`fin_tones` takes separate single-frequency runs with span and bead
rows [start s, end s, temperature mean K, error K, timing radius s].
Use one clock per run before the relative phase correction. Each
rectangle can shift in time without changing width. Equal endpoints
denote point readings. Fit a constant plus Re(P exp(iωt)) through
the exact rectangular means using a pseudoinverse. The two channels
may have different schedules and gains from averaging.

设每次为单频稳态，输入两组不同步的 [开始秒,结束秒,平均温度 K,
误差 K,时移半径秒]。同次先按共同时间坐标，另由标定求相对相位。
等端点表示瞬时读取。用常数项和正弦余弦项的矩形平均组成矩阵，
伪逆求相量。允许整窗平移，宽度已知。

Each gate shift adds at most its sinc gain magnitude times the
rotation chord times the unknown phasor amplitude. Weight errors
by the magnitudes of the complex pseudoinverse columns. For
estimated P and actual P* this gives |P−P*| ≤ a+b|P*|, hence
radius (a+b|P|)/(1−b) for b<1. Rank loss, b≥1 or a bead disk
containing zero leaves the calibration unresolved. A positive
residual excess flags disagreement with the assumed signal model.
Ratio disks and optional fin_delay results are conditional outer
bounds only. A trial matching disks need not fit every raw sample.
Floating-point errors are excluded.

时移按矩形频响模、旋转弦长及未知振幅乘积限界。以复伪逆列模
加权并按上式消去未知振幅。秩不足、b≥1 或分母含零时未决。
残差超量为正提示单频假设不符。比值及可选时偏结果均为条件外界，
试值符合比值圆盘不能证明逐点符合。未计浮点误差。

The synthetic example uses 20% and 8% cycle windows, independent
1 µs shifts and 2 µK input errors. The retained delay lies within
14.160–14.454 ms. 合成例两窗各占周期 20% 和 8%，时移和误差如上，
不可视作实测时序。

### Joint check of raw gates / 原始窗联合核对

```py
import json
from os_physics import solve
with open("examples/fin_tones.json") as stream:
    case = json.load(stream)
case["check_raw"] = True
print(solve(case)["raw_trial"])
case["runs"][0]["span"][0][2] += 60e-6
print(solve(case)["raw_trial"][0])
```

For each tone with resolved disks, constrain both phasors by the
trial transfer. Allow two independent DC offsets (AC test only,
check the independent DC calibration separately). Each jitter arc
has exact cosine extrema including internal turning points. For the
projected phasor, bound the shifted minus nominal gate by these
extrema minus its nominal signal. Inflate this interval by the gate
gain magnitude times the rotation chord times the phasor disk radius.
This gives linear strips in the two offsets and complex bead phasor.

给定试值传递比，每频率共用一个复振幅，两路各有独立常数项。
这里只检验交流，另查独立直流标定。按投影相量求时移弧上的
余弦极值（含内部转折），扣除名义值，再按窗增益模、旋转弦长
与相量半径的乘积扩大，即得两偏置与复振幅的线性约束。

Minimize the maximum strip excess. The fitted candidate is a
`witness` only if its own arcs meet every reading interval with
positive numerical margin, assuming independent gate shifts.
A nonnegative normalized combination of inequalities from the LP
dual bounds excess from below using projected DC and bead bounds
for residual coefficients. A positive floor beyond a roundoff
guard excludes this trial. Otherwise leave the result unresolved.
This is floating-point evidence, with guard len(rhs) times machine
epsilon times max absolute right-hand side, without verified rounding.
If a ratio is unresolved the raw fit is omitted.

最小化最大超差后，按候选相量重新计算每窗可达区间。假设各窗
时移独立，逐窗都有正裕量才作见证。对偶非负归一权合并不等式，
剩余系数按直流和探头投影界扣除；下界大于舍入保护量时可排除此
试值，否则无见证时仍未决。浮点保护量如上，无严格舍入保证。
若比值未决则不拟合。合成例三个频点均有见证。测区首窗人为增加
60 µK 后，比值圆盘仍通过，1 Hz 原始窗超差下界约 2.23 µK。

### Joint delay and clock rate / 共同时偏与钟速

```sh
os-physics examples/fin_clock.json --fields clock_cover
```

Optional `clock_cover` in `fin_tones` fixes bead, lead and contact
properties as in a calibration trial. Every run uses one epoch and
the same relation from logged bead time t to span time
(1 + rate_ppm × 10⁻⁶)t − delay_s. Frequencies are in the span
clock. The bead jitter radius is in logged seconds. Keep original
timestamps across runs. The top-level run projections and optional
`calibration` still assume nominal rates. Read `clock_cover` for
the separate two-dimensional AC test.

给定探头、引线和接触物性，共用同一计时原点。频率按测区时钟，
探头记录的两端和时移按上式换算。各次采样不能自行重置时间。
顶层投影与可选标定仍假定名义钟速，另看 clock_cover 的二维
交流约束。

Bisect until both requested widths are reached. For each cell,
scale the entire bead gate at the midpoint rate. Carry midpoint
delay in the transfer ratio. If h and k are the delay and fractional
rate radii, every shifted sample differs in time by at most
h + k(max(|start|,|end|) + jitter). Add the corresponding rotation
chord to the projection feedback and its product with the amplitude
bound to the raw strips. This bound follows by integrating pointwise
error and survives even a central sinc null. Discard the whole cell
if any run excludes it. A midpoint witness checks every gate at the
same clock parameters. Unresolved cells can contain no solution.
Widths are in s and ppm. Fine searches near rank loss can be costly.

逐格按长边相对指定分辨率二分，中点按整窗缩放与传递比时偏计算。
每窗内任一点的时差上界如上，其旋转弦长加入投影反馈，乘振幅上界
后加入原始窗约束。即使中心窗整周期平均为零，也保留此项。任一次
排除整格则丢弃，中点见证要通过所有频率各窗。未决格可能无解，
秩不足时细分代价可高。分辨率分别为秒与 ppm。

The synthetic case moves the second run forward by 5 s (ten cycles),
then divides the bead timestamps by 1.00001. The installed example
retains 16 cells within 8.75–11.25 ppm and 14.29625–14.30375 ms.
No cell midpoint supplied a witness in this run. Setting both
intervals to points [10,10] and [0.0143,0.0143] gives a witness.
合成例第二次前移十周期至第 5 秒附近，探头时标除以 1.00001。
保留范围如上，格中点均未决。将区间设为上述两个单点可核对生成值。

### Common material segment / 共同物性线段

```py
import json
from os_physics import solve
with open("examples/fin_clock.json") as stream:
    case = json.load(stream)
clock = case["clock_cover"]
clock.update(delay_s=[.0143]*2, rate_ppm=[10]*2, contact_W_K=.00999,
             material_path=dict(end=dict(contact_W_K=.01001), resolution=1/256))
print(solve(case)["clock_cover"])
```

Use `material_path` when independent evidence supports linear
interpolation between two sets of thermal properties. `end` overrides
any of the five probe parameters at fraction 1. Other properties
stay fixed. The same fraction applies to every frequency. The
fraction resolution is dimensionless. Joint subdivision retains
clock and material correlations. A retained box can be infeasible.

若独立证据支持两组物性之间的线性插值，end 给出终点处发生变化的
探头参数，其余不变。每个频率使用同一无量纲插值分数，分辨率为
resolution，和两项时钟参数一起细分。保留格可能无解。

Let b, g, H, C and D be centre lead conductance, contact conductance,
side loss, lead capacity and bead capacity. A prime denotes slope in
fraction. Write z=(H+iωC)/b, F=√z coth(√z), R=(bF+iωD)/g.
For fraction radius h the ratio change is bounded by

    h (|b'F + iωD' − g'R| + |H' + iωC' − b'z|/3) / min(g).

This follows by adding and subtracting the new lead conductance
times F at the centre, then using |dF/dz| ≤ 1/3. Common proportional
scaling cancels. Inflate each nominal span strip by this bound times
the bead amplitude bound and span gain magnitude. The shifted
component was already bounded by the span projection. The synthetic
example above retains four cells within [9.99984375,10.00015625]
mW/K at a fixed clock, with unresolved midpoints.

上式以中心物性计算，撇号为对分数的导数，分母用本格最小接触热导。
先加减新引线热导乘中心 F，再用其导数界。等比例缩放项抵消。
测区名义约束按此界乘探头振幅上界与测区增益模扩大，时移增量
已由测区投影控制。上例为合成输入，固定时钟，保留上述接触热导
范围内四格，格中点未决。

### Heat returning from a lead / 引线回热

```sh
os-physics examples/fin_storage.json --fields probes/0
PYTHONPATH=tests python -m unittest test_fin_storage
```

In `fin_loaded`, use the same total lead capacity C, axial
conductance b and total side loss H as in `fin_gate`. Supply
`lead_cells` n for each C>0. Each centre carries C/n and H/n,
with axial links nb and half steps 2nb at the bead and at the
fixed ambient end. Both end links remain for n=1. With C=0
omit n. The massless line uses the static admittance exactly,
including side loss. Its tip flux per kelvin of bead excess is
b z / sinh(z) with z²=H/b. The remaining loss is b z tanh(z/2).

fin_loaded 可用与 fin_gate 相同的引线参数。热容大于零时另给
正整数 lead_cells 分格数。每格中心分摊热容和侧热导，相邻格热导
为 nb，两端半格为 2nb，单格也保留两端。零热容省去格数，按上式
计算静态端部和侧向损失。

Positive `lead_J` enters the lead from the bead. For distributed
leads, subtract `lead_storage_J`, `lead_tip_J` and `lead_side_J`
to obtain `lead_residual_J` each interval. Massive leads include
`lead_mean_K` at the time knots. Refine lead and rod separately.
In this synthetic full-span case the rod mean closes exactly.
At 4–8 s the first probe gets 3.953 mJ back from its lead while
5.782 mJ escapes at the tip (32 cells). Maximum absolute bead
gate errors versus continuum inversion across six intervals are
31.15, 7.98, 2.01 and 0.50 mK at 8, 16, 32 and 64 wire cells.

lead_J 以从珠流入引线为正。分布引线每段扣除储热、端部和侧向散热
得到残差。有热容时另报时点均温升。杆和引线要分别加密。全长接触
合成例中杆均温方程闭合，32 格引线在 4–8 秒内向探头回送 3.953 mJ，
同时端部散热 5.782 mJ。六段平均珠温相对连续体反演的最大绝对误差
随引线加密如上。

### Probe self-heating and reciprocal pulses / 探头自热与互易脉冲

```sh
os-physics examples/fin_drive.json --fields windows
PYTHONPATH=tests python -m unittest test_fin_drive
```

For `fin_loaded` and `fin_gate`, optional `bead_power_W` has one
row per bead with one net heat input per power interval. Retain
`power_W` for the left boundary. Use zero for inactive channels.
A positive entry heats that bead directly. `fin_loaded` adds
`drive_J` per bead to its energy balance. `fin_gate` superposes
the corresponding columns of the impedance matrix and adds
inversion and optional parameter bounds in absolute value across
sources. These are prescribed powers with linear thermal feedback.
Temperature-dependent electrical dissipation needs a separate model.

可选 bead_power_W 每珠一行，每时段一个净入热功率，正值加热。
左端仍按 power_W 输入，无激励填零。离散模型珠热平衡加入 drive_J。
连续体按阻抗矩阵对应列叠加，反演与可选参数界跨源按绝对值相加。
功率预先给定，传热线性反馈；随温度变化的电耗需另建模型。

A synthetic 1 mW, 2 s pulse at bead 1 gives bead 2 means of
28.73 µK at 0–2 s and 1.678 mK at 10–12 s. Interchanging drive
and measurement gives the same cross response by reciprocity
even with different bead capacities and a distributed lead.
合成例第一珠 1 mW 加热 2 秒，第二珠早、晚窗如上。即使两珠热容
不同且有分布引线，交换输入输出后交叉响应仍互易。

The same bead histories can be supplied next to `power_W` in
`fin_timed` and `fin_codes`. Each positive unit step at any
thermal port is monotone by heat equation positivity. Carry the
sign of each jump into the common timing cover. Group parameter
errors by drive port, then add bounds across ports. For Type T
voltage averaging, add temperature spans across sources before
applying the curvature bound. Use the combined extrema to check
the temperature domain. Replay each candidate with all drives.

fin_timed 和 fin_codes 的 bead_power_W 也与 power_W 并列。
正单位阶跃响应按热方程正性单调，各次跳变按符号传入同一时序
外界。物性误差按源分组再叠加。Type T 电压平均先加各源温度
跨度再取曲率界，合并极值后检查温域，候选按全部驱动重放。

```py
import json
from os_physics import solve
with open("examples/fin_codes.json") as stream:
    case = json.load(stream)
case.update(power_W=[0.], bead_power_W=[[.001],[0.]],
            times_us=[0,2000000], quantum_K=.001,
            terms=[[1,0,-100000,100000,1],[1,0,-200000,100000,-1]])
print(solve(case))
```

Synthetic example with a 1 mW drive on bead 1. The second logged
read can fall near 200 or 400 ms. Adjacent 100 ms gate differences
have an outer range of 6–15 counts. Two nominal timing histories
give disjoint count ranges [7,8] and [14,14].
合成例首珠加热 1 mW，第二次记录可在约 200 或 400 ms。
相邻两段 100 ms 之差的外界为 6–15 码。两条时序按名义物性
重放，码差区间互不相交。

### Lead material order / 串接引线的物性顺序

```sh
os-physics examples/fin_sections.json
PYTHONPATH=tests python -m unittest test_fin_sections
```

For `fin_impedance`, `fin_gate` and the timed and coded models,
replace all scalar lead fields by `lead_sections` in order from
bead to fixed ambient. Each section has positive axial conductance
b and optional nonnegative heat capacity C and side loss H, using
the same field names and SI units as the uniform lead. Temperature
and axial heat flux are continuous at each join. A pure contact
resistance can be represented by a massless insulated section.

上述连续体入口可将单根参数替换为 lead_sections，从珠到恒温端
顺序填写，每段有正轴向热导 b，可另给非负总热容 C 和侧热导 H，
沿用单段字段和单位。连接处温度和轴向热流连续。无热容、无侧漏
的一段可表示纯接触热阻。

Starting from the terminal admittance above, fold each preceding
section into load Y. With d=H+sC and u=tanh(√(d/b))/√(d/b)
(use u=1 when d=0), the input admittance is

    (Y + d u) / (1 + Y u / b).

To vary section properties, give `probe_ranges[j].lead_sections`
as one range dictionary per section, using {} for fixed sections.
Use the largest fractional change per property across the entire
wire in the energy estimate. The largest possible variation may
therefore be overestimated for a short uncertain section.

从末段向珠逐段递推上式。分段区间按相同顺序逐段给字典，固定段填
空字典。引线能量估计对各物性分别取全线最大相对偏差，不确定段
很短时外界可能偏宽。

Both orders of the synthetic example have 1 mW/K static conductance
and 30 mJ/K total storage. Reversing the two sections raises the
other bead's 20–20.2 s mean from 1.027436 to 1.046347 K and lowers
its 120–480 s mean from 0.425738 to 0.418441 K.
合成例两种顺序直流热导和总热容均相同。交换前后两段，另一珠早窗
温升增加约 18.9 mK，晚窗减少约 7.3 mK。

### Reciprocity without known gains / 未知通道增益的互易核对

```sh
os-physics examples/fin_reciprocity.json
PYTHONPATH=tests python -m unittest test_fin_reciprocity
```

For one cycle of at least three matched ports, use `forward` rows
(A reads B's heating, B reads C's heating, C reads A's heating)
and `reverse` rows in corresponding pair order (B reads A, C
reads B, A reads C). Give [rise K, hard error K] or
[real K, imaginary K, disk radius K] per row. Remove backgrounds.
Use a fixed linear system, identical drive shape and read gate
across port exchanges, or a single common frequency and phase
reference. Each heater must act on the same spatial weighting as
its corresponding sensor. Include probe loading in all runs.

至少三端口构成闭环。正向按 A 读 B 加热、B 读 C、C 读 A 顺序，
反向按同一对换向，即 B 读 A、C 读 B、A 读 C。逐行填扣除背景的
[温升,硬误差] 或 [实部,虚部,圆盘半径]，单位 K。固定线性系统和
加载，交换时保持驱动波形和曝光窗一致，频域共用频率和相位基准。
同一端口施热和测温空间权重应匹配。

If Mᵢⱼ=gᵢ Hᵢⱼ aⱼ and Hᵢⱼ=Hⱼᵢ, each fixed source amplitude a and
read gain g occurs once in each product. Their ratio must equal
one, including phase. Sum log magnitudes and wrapped phases to
avoid product overflow. A disk radius r around z adds at most
asin(r/|z|) of phase uncertainty. Magnitude and phase ranges can
overestimate joint feasibility. A zero-containing or numerically
unresolved input gives `unresolved_zero` with zero-based row
indices. If exponentiation exceeds range, read `log_magnitude`
instead of null endpoints. The floating guard is heuristic.

稳定且可按源和接收端分离的增益在两个乘积中各出现一次。
互易时正反向乘积之比应为一，含相位。对数模避免乘积溢出。
复圆盘相位误差如上，模和相位分开可能偏宽。含零或数值上接近
含零则未决，行号从零起。模端点超出浮点范围时查自然对数模。
浮点保护量为经验值。

A synthetic three-node system has K=4I−J mW/K with all-ones J.
Using heater powers (1,2,4) mW and gains (1,2,3) gives products
0.5×2×0.75 and 0.5×1.5×1, both 0.75 K³. Increase only the first
forward reading by 40%. With ±2% per reading, the ratio lies in
[1.24166874,1.57852086]. This excludes the joint assumptions.
It cannot identify the cause. Unknown windows, nonseparable timing
or nonlinearity could invalidate the test. Passing cannot validate
the material model.

合成三节点每对及各节点到环境的热导均为 1 mW/K。原乘积均为
0.75 K³，首个正向读数加 40% 后，逐项 ±2% 时上式区间排除一。
只排除互易且校准稳定分离这组假设，不能定位原因。未知窗、不可
分离时钟或非线性均可破坏前提。未排除也不能证明物性模型成立。

### 304 reference and timing / 304 参考物性与时延

```sh
python -m benchmarks.fin_304 --save ../reference304.json
os-physics ../reference304.json
PYTHONPATH=tests python -Werror -m unittest test_fin_304
```

Use a new output path. The [NIST S30400 reference fits](https://trc.nist.gov/cryogenics/materials/304Stainless/304Stainless_rev.htm)
give k=15.1273 W/(m K) and c=470.527 J/(kg K) at 293.15 K.
Use the common 4–300 K data domain only. NIST lists fit errors
relative to data of 2% and 5% respectively. They do not bound
an unknown specimen. The study freezes properties for small
perturbations near 293.15 K. Density 8030 kg/m³, 150 mm length,
3.175 mm diameter and side convection 40 W/(m² K) are assumed.
Compare with k=3.74382 and c=502 from the [earlier effective
calculation](fin_holdout.md#model-and-results--模型与结果) under
the same synthetic conditions. No held-out records are read.

使用新输出路径。NIST 参考拟合在 293.15 K 给出上述导热率和比热，
只取两列共同数据域 4–300 K。2% 和 5% 是相对原数据的拟合误差，
不能当作未知样件硬界。固定参考点物性作小扰动计算，密度、尺寸和
侧换热均为假设。另一组采用旧计算的有效导热率和比热，同样放入
合成工况。不读留出数据，不外推到 50 °C。

For left-end harmonic input and insulated tip, compare 14 mm to
7 mm. Ideal point thermometry gives cosh(q(L−.014))/cosh(q(L−.007))
with q²=(hP+iωρcA)/(kA), perimeter P and area A. The loaded ratio
uses two 2 mm spans with bead dynamics and the first probe's lead.
At 0.01 Hz the ideal and loaded principal delays are 8.882 and
7.905 s for the reference. Treating the difference as clock delay
would introduce a spurious −0.976 s shift.

For loaded ratio R, arg[R(2f)/R(f)²] cancels a common relative
delay and is insensitive to constant positive gain. It is
0.27627 rad for the reference versus 0.59309 rad for the effective
comparison at f=0.01 Hz. A 1200-cell rod with 200 lead cells checks
the first value within 0.0001 rad even with an added 1.7 s delay.
Clock drift, frequency-dependent phase and contact uncertainties
can change this comparison. It neither identifies the specimen
nor justifies a new holdout protocol.

左端谐波输入、末端绝热，比较 14 与 7 mm 处响应。理想点温度比
如上；加载时各取 2 mm 接触带并计珠和首珠引线动态。参考组在
0.01 Hz 的主值时延由 8.882 s 变为 7.905 s，这一差异不能直接归于
时钟。二次频率相位扣除两倍基频相位可消去共同相对延时，不受
固定正增益影响。两组相差约 0.317 rad。1200 格杆与 200 格引线
独立校核，另加 1.7 s 延迟。钟漂、频变相位、接触不确定性仍有
影响。不能据此确定样件物性或改变留出方案。

### Asynchronous loaded channels / 异步加载双通道

```sh
os-physics examples/fin_channels.json --fields loaded_cover
PYTHONPATH=tests python -Werror -m unittest test_fin_channels
```

In `fin_tones.loaded_cover`, supply `rod` as for `fin_impedance`
without frequencies. Every tone uses left-end excitation alone.
`channels` lists the zero-based bead indices corresponding to the
two raw row groups `span` and `bead`, respectively. Here both
groups record bead temperatures. As above, map logged second
channel times to first channel times by a common rate and delay.
The positive `gain_ratio` is the first readout gain divided by
the second. Its subdivision width is `resolution_gain`. Each
tone may have its own unknown complex drive and DC offsets.

按 fin_impedance 输入杆与探头，频率从各次原始窗取得，仅左端
谐波驱动。channels 按 span、bead 顺序给出珠编号（从零起），
两组都读珠温。第二组时标仍按共同钟速和时偏换到第一组。增益比
为首路除次路，共同正值，分辨率为 resolution_gain。各次驱动复幅
与常数偏置独立。

The physical ratio is the quotient of the two loaded transfers
from the left boundary. Optional probe ranges give an outer disk
per tone, reported as [real, imaginary, radius]. A denominator
disk containing zero leaves that tone unresolved. Within a gain
cell use one relative gain correction across the first channel's
rows. Expand its product with the uncertain second phasor around
the projected value. Enlarge each strip by the product of radii
times nominal transfer and gate gain magnitudes. Multiply thermal
disk error by maximum gain ratio and the second amplitude bound.
Different tones may relax the same gain within a cell differently.
A midpoint witness rechecks all rows at the nominal transfer and
the same central gain and clock.

加载传递比按左端输入的两个响应相除。可选探头范围产生各频点的
外圆盘，分母含零时该频点未决。每次采样的首路各窗共用相对增益
修正，与次路投影相量误差的交叉项按半径乘积扩大约束，热传递误差
按最大增益与次路振幅界扩大。各频率在同一增益格内可有不同松弛，
中点见证另以相同增益和时钟、名义物性逐窗核对。

The synthetic 304 example uses 1 mW drive at 0.01 and 0.02 Hz,
20 K offsets, independent 1 µK errors and 10 µs gate shifts.
Setting delay, rate and gain intervals to [0.12,0.12] s, [20,20]
ppm and [1.02,1.02] gives a witness. Freezing the rate at zero
instead excludes this point. At the generating clock, substituting
the earlier effective properties excludes even gains in [0.5,3].
合成例参数如上，生成点可行，固定零钟漂时该点被排除。在生成时钟
下代入旧有效物性，增益比放宽到 [0.5,3] 仍排除。未据实测做判断。

### Rod parameter ranges / 杆参数区间

For the continuum models above, `rod_ranges` goes next to
`probe_ranges` and accepts intervals containing nominal
`axial_W_m_K`, `capacity_J_m_K` and `side_W_m_K`. All lower
limits must be positive. Omit any fixed property. Keep geometry
and drive fixed. The bounds also reach `fin_tones.loaded_cover.rod`,
`fin_timed.rod` and `fin_codes.rod`.

在上述连续体入口与 probe_ranges 同级输入 rod_ranges。轴向、
单位长度热容和侧向参数可分别给出含名义值的正区间，固定量省略。
几何与驱动固定。加载采样、时序和码值入口也可在 rod 内给出。

For each interval's harmonic thermal work the real part is rod
and contact dissipation, while the imaginary part is ω times rod
capacity energy. Apply the largest relative change among axial,
side and local contact terms to the first and the rod storage
change to the second. At DC drop storage. On the tilted inversion
contour, weight the whole interval energy by the largest of all
these changes. Include each new interval in η and each conductance
in the DC floor from the earlier estimate.

谐波下分段复热功实部为杆与接触耗散，按轴向、侧向和局部接触
热导相对变化的最大值加权。虚部为角频率乘杆的热容量能量项，
按杆热容的相对变化加权。直流不计储热。反演轮廓上整段能量按
上述变化最大值加权。同步更新扰动余项和直流热导下限。

```py
from benchmarks.fin_304 import case, reference
from os_physics import solve
model = case(*reference(293.15))
model["rod_ranges"] = {k:[model[k]*(1-u),model[k]*(1+u)]
                       for k,u in (("capacity_J_m_K",.05),("axial_W_m_K",.02))}
for matrix in solve(model)["radius_K_W"]:
    print([row[0] for row in matrix[2:]])
```

Assuming hypothetical ±5% and ±2% intervals gives remote response
radii below 3.437 and 2.784 K/W at 0.01 and 0.02 Hz. These are
scenario limits, without a specimen confidence statement.
上述 ±5% 和 ±2% 为假设研究区间，远端热阻半径如上，不能当作
样件的置信区间。

### Relative port uncertainty / 相对端口误差

Add `response_ratio=[3,2,0]` to the preceding fin_impedance case
for bead 2 divided by bead 1 under left heating. In general give
[numerator, denominator, drive] in matrix port numbering. Each
frequency returns [real, imaginary, radius] or null for unresolved
denominator. With nominal ratio r, take the difference of the
two output port solutions with coefficients (1,−r) before computing
perturbation energy. Symmetry gives the change in Zₐd−rZᵦd.
Divide its bound by the denominator magnitude lower limit.
Use the tighter of this and separate bounds. The example's two
radii decrease from 0.2042/0.2898 to 0.1386/0.2181. Loaded clock
fits also use these bounds.

上例加 response_ratio=[3,2,0] 即左端激励下第二珠除以第一珠。
端口按矩阵编号，依次指定分子、分母、激励。逐频率给实虚部和
半径，分母未决返回空值。以名义比值 r 先将两观测端口解按
(1,−r) 组合，再求扰动能量。由对称性得到分子扣除 r 倍分母
的变化界，再除以分母模下界，与分开估计取较小者。加载时钟
入口也采用此界。

### One loaded rod for every tone / 跨频共用加载杆

Set a positive `material_resolution` in `fin_tones.loaded_cover` to
subdivide the rod and probe intervals above, including individual
lead sections. For each box, evaluate all frequencies at the same
parameter midpoint. Enclose each complex transfer ratio separately
within this box and test the raw exposures over the whole clock
and gain domain. Discard a box if any tone excludes it. Otherwise
bisect the interval with largest (upper − lower)/lower until all
such widths meet the requested resolution. Then refine the common
clock and gain. Cost can grow rapidly with the number of intervals.

在 fin_tones.loaded_cover 中设置正的 material_resolution，即可细分
杆与探头参数，包括各段引线。所有频率共用一组物性中点，逐频率
计算该格内的响应比圆盘，先在时钟和增益全范围检查原始曝光。
任一频率排除即可去掉该格。否则二分相对宽度（宽度除以下限）
最大的区间，直至均达到指定分辨率，再细分共同钟速、时偏与增益。
同时改变多个参数可能显著增加开销。

```py
import json
from pathlib import Path
from os_physics import solve
data = json.loads(Path("examples/fin_channels.json").read_text())
cover = data["loaded_cover"]
cover.update(delay_s=[.12]*2, rate_ppm=[20]*2, gain_ratio=[1.02]*2,
             material_resolution=.01)
c = cover["rod"]["capacity_J_m_K"]
cover["rod"]["rod_ranges"] = {"capacity_J_m_K":[.9*c,1.1*c]}
report = solve(data)["loaded_cover"]
print(report["visited"], len(report["cells"]))
for cell in report["cells"]:
    print([x/c for x in cell["rod_ranges"]["capacity_J_m_K"]])
```

At fixed timing and gain, 31 box checks leave four candidate
intervals spanning 0.9875–1.0125 times nominal heat capacity per
length. Each cell reports its own parameter ranges and ratio disks.
The outer report retains the original nominal disks. Only a
`witness` verifies the midpoint against the windows. Surviving
boxes can still contain incompatible parameters. Near zero the
denominator may remain unresolved. This is a synthetic small-signal
comparison at the frozen 293.15 K reference.

固定时序和增益，检查 31 格，保留四格，覆盖名义单位长度热容的
0.9875 至 1.0125 倍。每格给出局部参数区间和响应比圆盘，外层
仍报告原始名义值的圆盘。只有 witness 表示中点满足各窗，保留格
内仍可能存在不相容参数，分母近零仍可未决。仅限 293.15 K 固定
参考物性的合成小信号对照。

```sh
PYTHONPATH=tests python -Werror -m unittest test_fin_material_cells test_fin_304
```

With synthetic readings regenerated at 0.9 and 1.1 times nominal
capacity for the two tones respectively, each tone admits its own
generating point. The unsplit disks retain the joint case but the
shared subdivision excludes it. An independent 1200-cell rod and
200-cell lead check both ratios inside the generating box.
两频分别用 0.9 和 1.1 倍热容重新生成数据，逐频保留各自生成点。
未细分时联合未决，共用参数细分后排除。另用独立 1200 格杆与
200 格引线核对两频复比值均落入包含生成参数的格所给圆盘。

### Gain and phase of two readout filters / 双路读出滤波的增益与相位

An optional `loaded_cover.filters` places a unity-DC first-order
low-pass after each loaded bead and before exposure averaging.
For example, add the following to the preceding cover before
calling solve. Use physical seconds for both time constants,
including zero for bypass. The two intervals are independent,
but all tones use the same pair of time constants.

可在 loaded_cover.filters 中设两路直流增益为一的一阶低通，
位于各加载珠温之后、曝光平均之前。以下设置可在上例调用
solve 前加入。均用物理秒，零代表直通。两路时间常数各有
区间，所有频率共用同一对时间常数。

```py
cover["filters"] = dict(span_s=[0.,2.], bead_s=[.3,.3], resolution_s=.05)
```

For span and bead time constants a and b the multiplier on the
thermal ratio is R = (1 + iωb)/(1 + iωa). Subtract the midpoint
ratio R₀ times the perturbed denominator from the perturbed
numerator. The disk radius is at most
ω(Δb + |R₀|Δa)/√(1 + ω²a_min²) with half-widths Δ.
Multiplying two disks includes the product of their radii.
The common static gain and clock corrections still apply.
Each retained cell includes both filter intervals, subdivided
to at most `resolution_s`. The reported `transfer_ratio` always
describes the thermal system alone.

设首、次通道的时间常数为 a、b。热响应比再乘上 R，记其中点值
为 R₀。从扰动后分子中扣除 R₀ 倍扰动后分母，以两区间半宽
按上式求半径。两圆盘相乘时保留半径乘积。共同静态增益和时钟
修正仍适用。每个保留格列出两路滤波区间，宽度至多为
resolution_s。transfer_ratio 仍只给出热系统响应。

```sh
PYTHONPATH=tests python -Werror -m unittest test_fin_filters
```

The synthetic control integrates both filter ODEs and their outputs
starting 50 time constants before the first window. With the 293.15 K
reference and a = 1.2 s, b = 0.3 s, the original 120 ms, 20 ppm and
1.02 gain give a witness. Bypassing both filters or setting the rate
error to zero excludes the fixed combination. With a = 0.4 and 1.6 s
at the two frequencies, each tone fits alone. The full [0,2] s box
is unresolved. Both halves are excluded. This comparison assumes
steady tones and stable single poles, without measured calibration.

合成对照从首窗前 50 个时间常数开始，独立积分两路滤波微分方程
及输出。293.15 K 参考下，a = 1.2 秒、b = 0.3 秒，120 毫秒、
20 ppm、增益比 1.02 有见证。两路直通或钟速误差改成零均排除
该固定组合。两频分别取 a = 0.4 和 1.6 秒，各自可行，共用
[0,2] 秒未决，对半分后两格均排除。仅限稳态谐波与稳定单极点，
未实测校准。

### Correlated drift between runs / 多次实验间的相关漂移

Use `loaded_cover.filters.drift` when independent calibration gives a
known direction of change in gain ratio and filter times. For run j
add `progress[j] * amount * changes` to the shared baseline triple
(gain ratio, span seconds, bead seconds). Supply one progress in [0,1]
per run, in input order. It can represent elapsed calibration time
divided by the full campaign duration. The dimensionless amount is
shared across runs. The whole domain must preserve positive gain and
nonnegative times. Omit drift for the constant model.

若独立标定给出了增益比与滤波时间的共同变化方向，可按下例输入。
每次实验在共同基线三元组（增益比、首路秒、次路秒）上加
progress[j] × amount × changes。进度按实验输入顺序给出，各在
[0,1] 内，例如距标定起点的时间占总时长的比例。无量纲系数
amount 由所有实验共用。整个范围都须保证增益为正且时间非负。
省去 drift 即为常量模型。

```py
cover["filters"] = dict(
    span_s=[1.2,1.2], bead_s=[.3,.3], resolution_s=.05,
    drift=dict(progress=[.5,1.], changes=[.04,.6,-.2],
               amount=[-1.,1.], resolution=.125))
```

Each cell gives baseline intervals and `filters.amount` at the requested
resolution. For each run, add the absolute scaled slope times the
amount radius to each baseline radius. Use the resulting intervals
for the filter disk and gain strips. Correlation within a cell can
be lost. A midpoint witness evaluates one common amount. Each run
must reach steady oscillation under its own constant settings.
This excludes changes during exposure and transients after switching.

每格报告基线区间与按 resolution 细分的 filters.amount。逐次计算时，
各基线半宽增加进度乘斜率的绝对值乘系数半宽，由此求滤波圆盘和
增益约束。格内关联可能丢失，中点见证使用单一共同系数。假定每次
实验都在各自固定设置下达到稳态振荡，未覆盖曝光内变化与切换瞬态。

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=tests python -Werror -m unittest test_fin_filters
```

For the synthetic 293.15 K reference in `examples/fin_channels.json`,
regenerate the windows with a 0.5 mW left drive and time-domain
integration of both filters. Use the preceding drift input with
baseline gain 1.02, 120 ms delay and 20 ppm rate error. An amount of
+0.75 gives a witness and zero is excluded. Allowing ±0.1% in both
rod heat capacity per length and first lead conductance at material
resolution 0.0011 retains the generating point. With +0.75 and −0.75
respectively the individual runs fit, but no common amount survives.
The thermal transfer is shared with the generator. Only the filter
and exposure calculation is independently integrated here.

以 fin_channels.json 的 293.15 K 合成参考物性，左端驱动 0.5 mW，
用两路滤波的时域积分重新生成读数。按上例漂移设置，基线增益比
1.02、延迟 120 ms、钟速误差 20 ppm。系数 +0.75 有见证，零被排除。
杆单位长度热容和首条引线热导各允许 ±0.1%，材料分辨率 0.0011
仍保留生成点。分别取 +0.75 和 −0.75 时，逐次可行，联合排除。
本例仅滤波及曝光独立积分，生成数据和反算共用热响应求解器。

### Can spatial error reject the calibration? / 空间误差会误排标定吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_drift
PYTHONPATH=tests python -Werror -m unittest test_fin_drift
```

Repeat the drift experiment with a separate cell-centred finite
volume network. Each bead draws heat from every covered rod cell.
The first bead drives a distributed wire terminated at ambient.
Integrate past sinusoidal temperatures against the exponential
filter kernel by Gauss–Laguerre, then average by Gauss–Legendre.
Keep the 293.15 K reference, 0.5 mW drive and +0.75 drift amount.
The middle column compares all 24 windows with the continuous
thermal solution at fixed drive, using the same readout quadrature.

另用格心有限体积热网重做上述漂移实验。两珠各自从覆盖的杆格吸热，
首珠连接末端恒温的分布引线。用高斯–拉盖尔积分卷积过去的谐波温度
和指数滤波核，再用高斯–勒让德积分取窗均值。固定参考 293.15 K、
驱动 0.5 mW、漂移系数 +0.75。中列为同一读出求积下，固定驱动与
连续热解相比 24 窗中的最大绝对差。

| Rod / lead cells 杆格 / 引线格 | Max difference 最大差 (µK) | Inferred +0.75 反算 |
|---|---:|---|
| 150 / 25 | 15.611 | excluded 排除 |
| 1200 / 25 | 1.085 | witness 见证 |
| 150 / 200 | 15.420 | excluded 排除 |
| 1200 / 200 | 0.245 | witness 见证 |
| 4800 / 800 | 0.0153 | witness 见证 |

Even at 1.085 µK the ratio fit admits the generating calibration.
It fits the unknown complex amplitude and channel offsets against
the original 1 µK and 10 µs radii. Zero drift is excluded throughout.
At 4800/800 cells, opposite amounts +0.75 and −0.75 each fit alone
and are jointly excluded. These synthetic differences give no
rigorous discretization bound.

最大差为 1.085 µK 时仍有见证，因为响应比拟合容许调整未知复振幅及
通道偏置，各窗仍用原 1 µK 和 10 µs 半径。全部排除零漂移。4800/800
格时，两次分别取 +0.75 和 −0.75 各自可行，联合排除。这些合成差值
不能作为严格离散误差界。

### Switching inside an exposure / 曝光中切换滤波设置

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_switch
PYTHONPATH=tests python -Werror -m unittest test_fin_switch test_fin_drift test_fin_filters
```

```py
from os_physics.fin_switch import window_response
response = window_response(.01, [(3.,15.),(31.,43.)], [9.,37.],
                           [(1.02,1.2),(1.035,1.425),(1.005,.975)])
```

Multiply each complex average by the channel input phasor in K and
take its real part. Windows and switch instants are physical seconds.
For each (gain g, time constant τ in seconds), τ y′ + y = g exp(st),
s = 2πif. Start in steady oscillation. At a switch retain the old
output minus the new particular solution g exp(st)/(1+sτ) as the
initial decaying correction. A direct path (τ = 0) follows the input
times gain immediately. Split windows at switches and integrate both
terms. Apply gain to AC only, with DC added after filtering.

窗与切换时刻均用物理秒。复均值乘通道输入复温幅（K）后取实部。
按上式先以首段参数达到稳态，切换时以上段末值减新段特解作为指数
衰减项初值。时间常数为零时立即直通并乘增益。按切换时刻分窗，
分别积分谐波和衰减项。增益仅作用于交流，直流在滤波后另加。

Use the preceding synthetic rod and lead, 293.15 K reference and
0.5 mW harmonic drive. Convert bead times to 1.00002 t − 0.12 s.
Switch the preceding drift amount from 0 to +0.75 to −0.75 at the
centres of span windows one and three in each run. Generate the
24 target readings with independent real time integration (DOP853)
from 50 initial time constants before the first reading. Compare
the same continuous rod transfer and a separate 4800/800 cell network.
Fit one free complex drive and two constant offsets per run by linear
programming to minimise the maximum absolute residual. Times are fixed.

沿用上述合成杆及引线、293.15 K 参考和 0.5 mW 谐波驱动。次路时刻换为
1.00002 t − 0.12 秒。每次实验在首路第一、三窗中点将上述漂移系数
从 0 切至 +0.75 再切至 −0.75。首读前 50 个初始时间常数起独立积分
实数滤波和曝光方程，生成 24 窗目标值。比较共用连续杆热响应和独立
4800/800 格热网。固定时刻，每次用线性规划调整一个复驱动与两路常量
偏置，使最大绝对偏差最小。

| Max residual µK / 最大偏差，固定 → 拟合 fixed → fitted | 0.01 Hz | 0.02 Hz |
|---|---:|---:|
| Preserve state / 连续 | <0.001 → <0.001 | <0.001 → <0.001 |
| Network, preserve state / 热网连续 | 0.0134 → 0.0030 | 0.0152 → 0.0038 |
| Reset to periodic / 重置至稳态 | 24.13 → 10.50 | 47.84 → 20.93 |
| No drift / 无漂移 | 154.67 → 82.98 | 204.17 → 131.75 |

These numerical differences use 1 µK for comparison only. They do
not include timing intervals, material uncertainty, switching of
thermal loads or a rigorous error bound. The steady cover is unchanged.
此处仅以 1 µK 作数值对照，未考虑时刻区间、材料不确定性或热载荷
切换，未给出严格误差界。原稳态区间检验不变。

### Continuous drift and lead feedback / 连续漂移与引线反馈

```py
from os_physics.fin_switch import ramp_response
response = ramp_response(.01, [(3.,15.), (31.,43.)], [7.,11.,35.,39.],
                         [(1.02,1.2), (1.035,1.425), (1.035,1.425), (1.005,.975)], 512)
```

Supply increasing physical times in seconds and positive (gain, τ in s)
pairs. Interpolate both linearly between knots and hold the ends fixed.
Approximate each changing interval by the requested number of equal steps
with midpoint parameters. The preceding analytic filter retains its state
across steps even outside exposures. Return complex means for unit harmonic
input as above. Refine the step count for each application.

按物理秒递增输入各节点时刻与正的增益、时间常数（秒）。两参数分别
线性插值，两端外保持常值。变化段按指定份数等分，各片取中点参数。
沿用上节解析滤波并在曝光外继续传递状态。返回单位谐波输入的复均值，
使用时应独立加密。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_ramps
PYTHONPATH=tests python -Werror -m unittest test_fin_ramps test_fin_switch test_fin_drift test_fin_filters
```

Use the same synthetic drive, clocks, windows, 293.15 K reference and
fit as above. Replace both jumps by four-second ramps centred at the old
switches. Independent real DOP853 integration starts in the initial periodic
state and splits at knots and window edges. For 8, 32, 128, 512 steps per
ramp the maximum absolute discrepancy in µK at fixed drive is respectively
0.01439, 0.000898, 0.0000561, 0.00000351 at 0.01 Hz and
0.11006, 0.006785, 0.000424, 0.0000265 at 0.02 Hz.

沿用上节合成驱动、校时、曝光窗、293.15 K 参考及拟合方法。将两次跳变
各改为以原切换点为中心的四秒线性过渡。独立实数 DOP853 积分从初始
周期态出发，在节点及窗端点分段。上列两频固定驱动最大绝对窗差（µK）
分别对应每坡 8、32、128、512 片。下表各次只改变一项，连续坡用 512 片。

| Max µK, fixed → fitted / 最大偏差，固定 → 拟合 | 0.01 Hz | 0.02 Hz |
|---|---:|---:|
| Both ramps 0.5 s early / 同时提前 | 12.57 → 5.47 | 14.68 → 6.47 |
| Both ramps 0.5 s late / 同时推迟 | 12.65 → 5.51 | 13.61 → 5.90 |
| Instant changes / 瞬切 | 3.55 → 1.56 | 9.74 → 5.84 |
| Zero lead capacity / 引线无热容 | 969.43 → 258.80 | 918.54 → 233.09 |
| Remove lead / 去引线 | 2159.89 → 545.53 | 1520.83 → 349.92 |

Vary one assumption at a time using 512 steps for ramps. Recompute both
bead temperatures after changing the near lead from 0.03 J/K to zero
at 0.001 W/K, or removing it. Even the far channel changes by 145.47
and 75.89 µK at fixed drive for the capacity change alone. Filter drift
does not heat the rod. These discrete contrasts share a thermal solver
and give neither timing bounds nor a calibration of measured data.

近测点引线热容由 0.03 J/K 改为零并保留 0.001 W/K 热导，或移除该
引线后，都重新求解两测点温度。仅消去热容时，固定驱动下远路两频
最大变化也达 145.47、75.89 µK。滤波漂移不反向加热。各离散对照共用
热求解器，不给出时刻误差界，未用于标定实测数据。

### Two frequencies on one clock / 两频共用校时

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_joint_clock
PYTHONPATH=.:tests python -Werror -m unittest test_fin_joint_clock test_fin_ramps test_fin_drift test_fin_switch
```

Use the preceding synthetic ramps, 293.15 K reference, continuous rod
and DOP853 for the targets. Invert with a separate finite-volume rod
and lead, using 512 midpoint steps per ramp. Transform bead window
edges to (1 + rate_ppm × 10⁻⁶)t − delay_s. Keep span times fixed and
move both ramps together by shift_s on both channels. Share these three
parameters across frequencies. Try delays 0.10 to 0.14 s every 0.01 s,
rates 0 to 40 ppm every 10 ppm and shifts −0.5, 0, +0.5 s. At each point
fit a separate complex drive and two offsets per frequency as above.
Use the larger of the two fitted maximum absolute residuals. Indices
into grid start at zero. Each row contains both fitted drives and offsets.

沿用上节合成连续漂移、293.15 K 参考、连续杆和 DOP853 生成目标。
反算采用独立有限体积杆和引线，每坡 512 片。按上式换算近路窗边界，
远路时刻固定，两路两坡同步平移。两频共用延迟、速率和坡偏移，按
上述网格共试 75 组。每组逐频独立拟合复驱动和两零位，取两频最大
绝对残差的较大者。grid 从零编号，各行保留两频拟合参数。

| Generating clocks (s, ppm) / 输入时钟 | Cells rod/lead / 杆与引线格数 | Separate minima µK / 分频最小值 | Joint minimum µK / 联合最小值 |
|---|---:|---:|---:|
| Both / 共用 (0.12, 20) | 1200/200 | 0.04789, 0.06063 | 0.06063 |
| Both / 共用 (0.12, 20) | 4800/800 | 0.00299, 0.00378 | 0.00378 |
| (0.11, 0), (0.13, 40) | 1200/200 | 0.04788, 0.06063 | 2.06272 |
| (0.11, 0), (0.13, 40) | 4800/800 | 0.00299, 0.00378 | 2.11562 |

With a common generating clock both meshes give three joint fits within
1 µK at delay 0.12 s, shift zero and 10, 20 or 30 ppm. On the fine mesh,
shifting by −0.5 or +0.5 s leaves at least 5.84 or 5.57 µK on this grid.
With distinct generating clocks no grid point meets 1 µK jointly.
The best joint fit then uses (0.11, 0) and zero shift. These finite
comparisons cannot exclude clocks between samples or validate measured data.

共用输入时钟时，两档网格各有三组联合残差在 1 µK 内，均为 0.12 秒
延迟、零坡偏移、10、20 或 30 ppm。细网格提前或推迟半秒，网格内
最小残差分别仍有 5.84 和 5.57 µK。输入时钟不同时，联合最优取
(0.11, 0) 和零坡偏移，无一组达到 1 µK。不能排除采样之间的时钟，
也未据此验证实测数据。

### Continuous common clock / 连续共钟域

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_clock_domain
PYTHONPATH=.:tests python -Werror -m unittest test_fin_clock_domain
```

Keep the preceding targets and two independent finite-volume meshes. Allow
all delays [0.10,0.14] s, rates [0,40] ppm and common ramp shifts [−0.5,0.5] s.
Integrate the complex filter and its area by DOP853 between knots. For
shift h evaluate exp(sh)y(t−h), s = 2πif. The shift derivative without the
phase factor is d = sy−y′. For gain g and time constant τ it satisfies

    τd′ + (1+τ′)d = τ′sy − g′ exp(st).

The initial d vanishes. Since |y| ≤ max g, bound |d| by the largest
(|τ′s|max g + |g′|)/(1−|τ′|) on the ramps. Apply exponential decay for
windows wholly on a plateau. With D bounding |d|, V bounding |y′|,
w the minimum duration, H the shift radius and C the largest clock
displacement at either edge, the mean changes by at most DH+VC.
For a first-order expansion use remainder

    D(|s|+2/w)H²/2 + 4DHC/w + 2VC²/w.

The shift curvature uses the boundary difference of d. For the mixed and
clock curvature integrate d′ and y″ by parts against the affine edge
displacement and its square. Their endpoint sums plus total variations
are bounded by 4C and 4C² respectively. Scale both bounds by the modulus
of the port temperature at 0.5 mW.

对每频消去两通道常量后，取中心复驱动两列最小奇异值 σ。以 0.5 mW
为单位，中心单位实驱动对目标的逐窗差为 e，逐窗变化界向量为 v，
允许残差为 L。若拟合可行，驱动相对单位实驱动的偏差模至多为

    R = (‖|e|+L‖₂ + ‖v‖₂)/(σ−‖v‖₂).

This follows by projecting away both offsets and using the triangle
inequality (positive denominator required). Add Rv to the Taylor remainder
to cover the discarded drive × timing variation. Solve both frequencies
together by linear programming with free drive corrections and offsets.
Exclude only when the relaxed residual exceeds L by over 10⁻⁶ µK.
The LP value is conditional on the proposed L. A tangent-only fit seeds
the search and is always evaluated again with the nonlinear response.

固定上节目标及两档独立有限体积网格。对延迟、速率和坡偏移连续分盒，
用平移后的复滤波解及积分求窗均值和导数。上式 D 为坡偏移导数界，
V 为时间导数界，w 为最短窗宽，H 为坡偏移半径，C 为窗两端最大校时
变化。分部积分得到二阶余项，再加 Rv 覆盖驱动与校时交叉项。共用
三个时钟参数、逐频放开复驱动和两零位，线性放松超过 L 加 10⁻⁶ µK
才排除。仅用切线得到的候选另外按非线性响应复算。

| Cells / 格数 | Shared input µK / 同钟 | Split input best tried µK / 异钟最小试值 | Smallest rejected LP µK / 排除叶片最小放松值 |
|---|---:|---:|---:|
| 1200/200 | 0.06064 | 1.05286 | 1.00783 |
| 4800/800 | 0.00379 | 1.05670 | 1.01163 |

At L = 1 µK the common input passes at the centre. With split inputs
each mesh visits 23 boxes and rejects all 12 leaves. The fine mesh trial
uses delay 0.11363465 s, rate 0 ppm and shift 0.01004158 s. Check
`best`, `leaves` and `remaining`. Pending boxes without a fitting trial
leave the answer open. These are numerical exclusions using floating-point
ODE, linear algebra and LP solves. Integration, roundoff, material and
spatial errors are outside the bounds. The best trial need not be optimal.

1 µK 下同钟中心可行。异钟两档均查 23 盒、排除全部 12 叶，细网格
试值对应 0.11363465 秒、0 ppm、0.01004158 秒。试值未证明最优。
预算耗尽且仍有未查盒、无可行点时保留未决。浮点排除未包住积分、
舍入、空间及材料误差。仅合成 293.15 K 参考，不作实测推断。

### Does spatial error explain the split clocks? / 空间误差能解释异钟吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_clock_residual
PYTHONPATH=.:tests python -Werror -m unittest test_fin_clock_residual test_fin_clock_domain
```

Keep the preceding generated AC readings fixed, including their numerical
error. Fit the same two drives and four offsets with independent Galerkin
rod and lead fields and polynomial filter integration. Use the 293.15 K
synthetic fixture in examples/fin_channels.json. The frequencies, windows
and clock domain are unchanged. The stored thermometer readings in that
file do not enter the fit.

`benchmarks.fin_galerkin.ports(rod, frequency, degree)` returns complex bead
temperatures per watt at the left end and absolute radii in K/W. Split at
every contact edge and at most every 5 mm. Use four elements on each
unit-length wire, grounded at its far end, linear endpoint shapes and
integrated Legendre bubbles. The real part of the harmonic weak form is
the conductive energy, including the side loss h and distributed contact
penalties. Bound the error in this energy norm by the dual residual.

* On the rod use the strong residual L² norm divided by √h. At each node
  multiply the absolute flux imbalance by √(1/(Lh)+L/k), from the mean
  and the integral of the derivative. L and k are length and axial coefficient.
* A bead with uniform contact conductance G over width b has trace factor
  √(1/G+1/(bh)) by separating mean temperature and contact jump. Apply
  this to the bead balance and again to convert energy error to bead error.
* The wire trace factor is 1/√W by the grounded end, W the axial conductance.
  Multiply each element residual L² norm by √(element length/W).
  Sum these contributions and internal flux jumps with the rod terms.
  Degree p+1 Gauss integration is exact for the squared polynomial residual.

For an affine filter, subdivide each ramp or plateau into steps at most
half its smallest time constant. On each step match powers 0 through 15
in τy′+y = g exp(st) with a degree 16 polynomial. The residual is bounded
by the unmatched degree 16 coefficient against g times the degree 15
exponential polynomial, plus max(g)|sΔt|¹⁶/16! for the exponential tail.
The same maximum residual bounds the state error by positive relaxation
from an exact periodic start. Integrate the polynomial for the mean.

For port z with radius r and filter error δ, use E = 500(r max(g)+|z|δ)
in µK for both endpoints and the mean. Replace the port modulus by |z|+r
in the clock variation and remainder above. Add E to variation relative
to the computed centre, and E(1+H(|s|+2/w)+4C/w) to the remainder for
the computed centre and derivatives. This includes both endpoint-minus-mean
terms in the rate derivative. The drive correction multiplies the enlarged
variation. For each trial add max(E) times the fitted drive magnitude
relative to 0.5 mW to its maximum residual.

固定上节连续杆及 DOP853 生成的交流读数，保留生成端数值误差。只取示例的
几何、材料、频率和窗，不取其中的温度观测。独立有限元沿接触边缘分段，
杆段最长 5 mm，接地引线四段。以导热能量约束杆内强残差、界面通量跳跃、
引线和珠体热账，按上式由接触宽度和热导转换为珠温误差。滤波每步不超过
最小时间常数的一半，16 次多项式逐阶匹配，利用正时间常数下的衰减，
用最大方程残差控制温度及窗均值。把两种误差同时传给盒中心、导数、
驱动交叉项和实际试值。以下取两测点中较大者。

| Hz | p4 / p8 / p12 radius K/W · 半径 | p12 vs continuum K/W · 与连续解差 | 1200/200 and 4800/800 vs p12 K/W · 两档有限体积差 |
|---|---|---|---|
| 0.01 | 0.4353 / 2.77e−7 / 2.61e−10 | 1.78e−14 | 4.56e−4 / 2.85e−5 |
| 0.02 | 1.0852 / 2.69e−6 / 2.28e−10 | 2.52e−15 | 4.91e−4 / 3.07e−5 |

Using p12, the shared input trial at the centre gives 1.35e−7 µK including
the allowance. Split inputs give a trial at 1.05696 µK. Of 23 visited
boxes all 12 leaves exclude 1 µK, smallest conditional LP 1.01189 µK.
The time truncation estimate alone is at most 4.80e−13 µK. The largest
complex difference from DOP853 at the centre and two opposite corners is
1.41e−10 µK. The truncation estimate excludes floating point, LP error,
target generation and material uncertainty. This numerical comparison
does not establish an optimum or validate a measured instrument.

p12 加计误差后，同钟中心试值 1.35e−7 µK，异钟试值 1.05696 µK，
23 盒中 12 叶全排除 1 µK，最小条件放松值 1.01189 µK。单计滤波截断
至多 4.80e−13 µK，中心与相对两角对 DOP853 的最大复数差为 1.41e−10 µK。
截断估计不含浮点、线性规划、目标生成和材料误差。未证最优，未作实测判断。

### How much material uncertainty fits the clock budget? / 材料变化能占多少时钟余量？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_clock_material
PYTHONPATH=.:tests python -Werror -m unittest test_fin_clock_material
```

Keep the same two synthetic split clocks and nominal target material.
Allow independent relative changes up to ε in rod axial conduction,
heat capacity per length and side loss in the fitted instrument. Hold
geometry, probes and leads fixed. Compute the nominal harmonic response
and all eight corners by p12. For each bead take the largest absolute
change from the computed nominal response plus the corresponding corner
residual allowance. Add the following allowance to cover the interior.

Use the nominal energy with squared norm K + ωM (conductance and heat
capacity forms). For a relative parameter vector x, the inverse R(x)
of the harmonic operator has norm at most D = √2/(1−ε) from dual to
energy space by rotation through −π/4. An operator increment B for v−x
has norm at most ‖v−x‖∞ by Cauchy–Schwarz on the three energy terms.
Average the identity

    R(v) = R(x) − R(x) B R(x) + R(x) B R(v) B R(x)

over independent corner coordinates v with mean x. Linear terms cancel.
The expected squared maximum difference is at most the sum of the three
variances, at most 3ε². Multiply 3ε²D³ by the nominal left-point and
bead trace factors above to get the K/W allowance. Pass the combined
radius through the same filter and clock calculation. This discards
correlations in the port errors between windows and frequencies.

At the generating clocks compare each original target against the real
part of the independent p12 and polynomial-filter prediction, adding its
nominal residual. The largest discrepancy allowance A is 1.350e−7 µK.
A fit within 1 µK for ideal nominal targets requires ≤1+A µK against the
generated data. For a trial add A to its residual including model error.

保持异钟合成目标为标称材料。拟合侧仅允许杆的轴向导热、单位长度热容和
侧面散热分别相对变化 ±ε，几何、探头、引线固定。八角点分别以 p12 求解，
按测点取相对标称计算值的最大复数差模（各自先加残差）。内部点按上式
使用均值等于该点的独立角点分布，逆算子一次项抵消，二次项以三坐标
方差和及旋转能量界控制，再乘输入端与测点的迹因子。滤波与时钟搜索
沿用前节，各窗各频率未保留材料误差相关性。按生成时钟用独立标称计算
复核原目标，计入残差后取最大值 A。对理想目标的 1 µK 门槛，原数据上
必要条件为不超过 1+A µK，实际试值则另加 A。

| ε (ppm) | Max filter allowance / 最大滤波读数预算 µK | Boxes visited / excluded / pending · 已访 / 排除 / 待判 | Smallest excluded LP / 最小排除值 µK | Trial upper / 试值上界 µK |
|---|---|---|---|---|
| 0.1 | 0.001522 | 23 / 12 / 0 | 1.010639 | 1.058480 |
| 1 | 0.015223 | 25 / 13 / 0 | 1.000245 | 1.072181 |
| 10 | 0.152745 | 128 / 51 / 27 | 1.000001 | 1.187692 |

The last row is unresolved at this budget. Its minimum refers only to
excluded leaves. All results remain conditional on floating arithmetic
and the numerical LP. These illustrative variations are independent of
the 293.15 K fixture's applicability to other temperatures or materials.

末行在给定预算下未决，最小值仅对应已排除叶盒。以上仍未包浮点与
线性规划误差。示例扰动幅度不能用于把 293.15 K 算例外推到其他温度或材料。

### One rod for both runs / 两次试验共用一根杆

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_material import compare
for e in (1e-5, 1e-4, 1e-3):
    row = compare(e, coherent=True)
    box = row["generated"]
    print(e, row["trial_upper_uK"], box["visited"], box["excluded"],
          box["pending"], box["smallest_excluded_lp_uK"])
PY
```

Use a single set of eight nonnegative weights summing to one in the LP.
The independent corner distribution above uses the same weights for both
frequencies and both beads. The LP allows arbitrary weights, which still
covers every rod in the box. It does not assert each mixture is physical.

For each nonzero computed nominal port, represent its relative change u
by the weighted corner shifts plus a disk of radius t (maximum vertex
residual plus the interior allowance, divided by nominal modulus).
Let η be the largest corner shift modulus plus t. For the nominal port,
write the exact window as z+d, with z the computed box centre and |d|≤C
including filter error. Use C+η(|z|+C) in the drive bound |D−1|≤r.
The port contribution is D u (z+d). Put the weighted shifts times z in
the LP. The remaining terms cost at most (t+rη)|z|+(1+r)ηC. Retain
the nominal filter and clock remainder and rC. Trial upper values still
use separate error radii. The new condition affects exclusion only.

把八个角点的非负权重之和限定为一，两频率、两测点、全部测窗共用。
上节独立角点分布满足这些条件，允许任意权重放宽了必要条件。混合可行
未必对应实际材料。以标称复响应为基准，各测点相对变化由加权角点变化
及半径 t 的误差盘表示。用最大角点变化模加 t 得 η。标称中心读数 z 的
变化界 C 计入滤波误差，驱动偏差界 r 采用放大后的 C+η(|z|+C) 求出。
仅把角点变化乘 z 纳入线性规划，另加上述交叉项和余量。试值继续逐窗
计入独立误差。

| ε (ppm) | Visited / excluded / pending · 已访 / 排除 / 待判 | Smallest excluded LP µK / 最小排除值 | Trial upper µK / 试值上界 |
|---|---|---|---|
| 10 | 23 / 12 / 0 | 1.002498 | 1.193997 |
| 100 | 128 / 56 / 17 | 1.000001 | 2.534421 |
| 1000 | 128 / 0 / 129 | — | 22.049374 |

At 10 ppm all leaves conditionally exclude a fit within 1 µK. The other
two cases remain unresolved. Floating-point and LP error remain outside
the budget. 10 ppm 条件下所有叶盒均排除 1 µK，另两组未决，仍未包浮点
和线性规划误差。前节逐窗独立放宽的未决结果保留。

### Check the assembled clock LP / 复核已组装的时钟线性规划

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_material import compare
for e in (1e-5, 1e-4):
    box = compare(e, coherent=True, check_lp=True)["generated"]
    print(e, box["visited"], box["excluded"], box["pending"], box["smallest_excluded_lp_uK"])
    print(max(a["upper_uK"]-a["lower_uK"] for a in box["audits"]))
PY
```

For each visited box retain the numerical optimum and rationally
reconstructed lower and upper bounds, reported outward in µK. Use the
lower bound for exclusion. Clip the three timing increments and
normalize nonnegative corner weights. The maximum signed violation
of the represented constraints at that point bounds the optimum above.

For a lower bound subtract the two signed marginal proposals per row.
In each run project this vector exactly off the four free drive and
offset columns using a rational Gram solve. If dependent, use zero
for that run. Select the positive or negative constraint according
to each corrected sign and weight by its magnitude. Verify the free
coefficients vanish. Minimize the sum over the clock box by subtracting
the absolute coefficients times the half widths. The minimum over
material mixtures adds the smallest corner coefficient. Divide by the
sum of weights, or use zero when all vanish. This needs no feasibility
or optimality guarantee from the LP solver.

逐盒保留数值最优值及有理重组后向外舍入的上下界，排除仅使用下界。
试值限制在时钟盒内，角点权重非负归一化，再求最大约束违反量作为上界。
下界从每行正负两项的对偶建议值作差，经有理 Gram 投影消除每次试验的
四个自由驱动及零位系数，相关时该组改用零。按校正后的符号选择约束，
取绝对值加权，并复核自由系数为零。时钟盒取最坏角点，混合项取最小
系数，再除以总权重。总权重为零时下界取零。

For 10 and 100 ppm the largest LP bracket widths in this run are below
6.3e−13 and 5.8e−13 µK. Counts and conclusions in the previous table are
unchanged. This covers the represented LP only. Floating-point formation
of its coefficients, clock subdivision, thermal bounds and trial fits
remain outside this check. The LP upper bound need not be achievable by
a physical rod.

10 和 100 ppm 两组本次最大区间宽分别低于 6.3e−13 和 5.8e−13 µK，
上表计数和结论不变。仅覆盖已表示的线性规划，不包系数组装、时钟分盒、
热学界与试值拟合的浮点误差。放松问题上界未必对应实际杆体。

### Recover one admissible rod / 复算一个可行的杆体

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_clock_trial
PYTHONPATH=.:tests python -Werror -m unittest test_fin_clock_trial
```

Use the tangent LP only to propose a common clock and material. Average
its corner signs with normalized nonnegative weights. Convert those
three relative changes to rod coefficients and check their represented
values against the requested box using rational arithmetic. Move an
outward-rounded coefficient one float toward nominal when needed.
Clip the clock to its domain. Solve this one rod afresh at both
frequencies by p12 and polynomial filter integration. Refit each drive
and both channel offsets, keeping all 24 windows and the shared clock.
Add both the actual fitted drive times the model allowance and the
nominal target budget. Cross-check each window by independent continuum
transfer and DOP853 using the same drive and offsets.

用切线放松问题建议共用时钟和角点权重。取非负归一化权重下的平均角点
符号，求同一杆体的三个系数。用有理数核对表示后的系数确在指定范围内，
向外舍入时朝标称值移动一个浮点数间距。时钟限制在原域内，按候选杆体
重新计算两频率 p12 及多项式滤波。保留全部 24 个窗及同一时钟，每频率
重新拟合驱动与两个零位。按实际拟合驱动计入模型余量，并加上标称目标
预算。另以独立连续模型、DOP853、相同驱动与零位逐窗交叉核对。

| ε (ppm) | Delay / 延迟 s | Shift / 平移 s | Trial upper / 试值上界 µK |
|---|---|---|---|
| 10 | 0.113764 | 0.008962 | 1.048480 |
| 70 | 0.114473 | 0.001885 | 0.997597 |
| 100 | 0.114800 | 0.004773 | 0.975843 |
| 1000 | 0.117361 | −0.003411 | 0.831017 |

All four rate corrections are zero. The 70 ppm trial decreases axial
conduction and side loss by about 70 ppm and increases capacity by
about 70 ppm. Use the full precision outputs for replay. The previous
100 and 1000 ppm unresolved searches are retained. Here `budget=0`
runs no subdivision. Inspect `material_trial.upper_uK` separately
from `generated`. The latter still describes the conservative box-wide
trial and exclusion search. These are synthetic witnesses under the
same arithmetic assumptions. No material tolerance or minimum change
is inferred for an actual instrument.

四组速率修正均为零。70 ppm 组轴向导热和侧向散热各减约 70 ppm，热容
增约 70 ppm。复算用完整精度输出。前述 100 和 1000 ppm 未决搜索保留，
本命令 budget=0 不分盒，单独查看 material_trial.upper_uK。generated 仍为
全材料盒统一误差的试值与排除搜索。以上为相同浮点假设下的合成见证，
不推断实际仪器的材料公差或最小改变。

With the default 128 visits, run
`benchmarks.fin_clock_material.compare(e, coherent=True, check_lp=True, trial=True)`
for e in (5e−5, 6e−5, 6.5e−5). At 50 ppm all 36 leaves (71 visits)
exclude 1 µK conditionally, smallest checked LP 1.00005877 µK. At 60
and 65 ppm, 17 and 19 boxes remain pending, trial upper values 1.006072
and 1.001835 µK. 默认 128 盒预算，50 ppm 时 71 盒 36 叶均条件排除
1 µK。60 和 65 ppm 分别剩 17 和 19 盒待判，两组试值也未过门槛。

### Frequency-dependent trace factors / 随频率变化的迹因子

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_material import compare
for e in (6e-5, 6.4e-5, 6.5e-5, 6.72e-5):
    row = compare(e, coherent=True, check_lp=True, trial=True, sharp=True)
    box = row["generated"]
    print(e, box["visited"], box["pending"], box["smallest_excluded_lp_uK"],
          row["material_trial"]["upper_uK"])
PY
```

Only change the trace factors in the interior remainder of the
material hull. In the nominal K+ωM norm the rod contributes axial
conduction k and effective loss H = h+ωc. Write λ = √(H/k). Evaluation
at the left endpoint has representer cosh(λ(L−x))/(kλ sinh(λL)) by
integration by parts. Its squared norm T is coth(λL)/(kλ). The squared
norm at x is cosh(λx) cosh(λ(L−x))/(kλ sinh(λL)) ≤ T. Thus the average
over a contact of width b has squared norm at most min(T,1/(bH)).
Use √T for the input and √(1/G+min(T,1/(bH))) for a bead, with the
contact jump estimated separately in the same energy.

仅改材料凸包内点余量的迹因子。标称能量 K+ωM 下，杆体等效散热项为
H=h+ωc，令 λ=√(H/k)。分部积分可得上述左端取值的表示函数，其范数
平方 T 为端点函数值，也是内部点范数平方上界。宽度 b 上均值的范数平方
再与 1/(bH) 取小。输入端因子为 √T，测点另计接触温差并按上式合并。

| ε (ppm) | Visited / pending · 已访 / 待判 | Smallest excluded LP µK / 最小排除值 | Trial upper µK / 试值上界 |
|---|---|---|---|
| 60 | 49 / 0 | 1.000631 | 1.006072 |
| 64 | 67 / 0 | 1.000038 | 1.002683 |
| 65 | 128 / 21 | 1.000001 | 1.001835 |
| 67.2 | 128 / 19 | 1.000001 | 0.999970 |

Under the preceding numerical assumptions the 64 ppm box excludes a
fit within 1 µK while a specific 67.2 ppm rod fits. The 65 ppm case
remains unresolved. Minimum LP values refer only to excluded leaves.
沿用前述数值假设，64 ppm 盒条件排除 1 µK，67.2 ppm 已有具体合成见证。
65 ppm 仍未决。最小排除值仅指被排除的叶盒。

### Rechecking the floating trial field / 复核浮点试解

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_clock_space
```

For the synthetic rod in fin_channels.json, each line gives frequency
(Hz), polynomial degree, the original floating residual radii and the
new radii for both probes (K/W). At p12 the 0.01 Hz pair changed from
about 2.608e−10 to 2.612e−10 K/W and the 0.02 Hz pair from 2.279e−10
to 2.271e−10 K/W on one stack. The original estimate omitted roundoff.
The new check can be smaller because it re-evaluates a cancelling
residual. It also works with a deliberately perturbed trial in
test_fin_clock_space.

Use `audited_ports(rod, frequency, degree)` for positive rod coefficients,
uniform contacts and scalar grounded leads as in fin_galerkin. Rebuild
the conforming trial on exact subdivisions of the binary input spans.
Treat the endpoint values and bubble coefficients as exact binary
numbers. This accounts for errors in assembling and solving the spatial
system without requiring a discrete condition number. In Legendre
coefficients rᵢ the squared L² norm of a cell residual is
Δx Σ |rᵢ|²/(2i+1). Include flux jumps and bead equations. Apply the
same real energy estimate as above, bounding square roots upward by
integer arithmetic. At a fixed trial the residual is affine in π, so
the larger dual bound at the two ends of a 40-decimal bracket suffices.
This check alone leaves material interpolation, target generation,
filter integration and clock LP assembly subject to their previous
assumptions.

每行依次列出合成频率（Hz）、阶数、旧浮点残差半径及新半径（两测点，
K/W）。p12 在 0.01 Hz 下约从 2.608e−10 增至 2.612e−10，0.02 Hz
下约从 2.279e−10 降至 2.271e−10。旧值未计舍入，重新计算有相消的
残差也可能变小。另用故意改坏的系数和全杆接触带引线解析解检验。

audited_ports 沿用正杆参数、均匀接触、标量接地引线模型。按二进制
输入端点精确等分，在连续试函数上将端值和内部系数作为精确有理数。
因此空间组装和求解误差都进入余量，无需估算矩阵条件数。单元残差的
勒让德系数 rᵢ 给出平方积分 Δx Σ |rᵢ|²/(2i+1)，另计通量跳跃和测珠
平衡式。用整数运算向上包围平方根，沿用实部能量界。固定试解后残差
对 π 为仿射，覆盖 π 的小数点后 40 位区间两端取较大对偶界即可。
材料插值、目标生成、滤波积分及钟差线性规划组装仍保留此前假设。

### Variance of the material increments / 材料扰动方差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_material import compare
for e in (6.5e-5, 6.6e-5, 6.72e-5):
    row = compare(e, coherent=True, check_lp=True, trial=True, sharp=True,
                  audit_space=True, variance=True)
    b = row["generated"]
    print(e, b["visited"], b["excluded"], b["pending"], b["smallest_excluded_lp_uK"],
          row["target_allowance_uK"], row["material_trial"]["upper_uK"], flush=True)
PY
```

Set `audit_space=True` to recheck the nominal rod, all vertices and
the fitted rod with the continuum residual above. For a corner use
the exact product of each binary coefficient by 1 ± ε, rounding only
to obtain a trial field. The hull calculations that combine these
radii and the subsequent filter and timing LP assembly still use floats.

Set `variance=True` for the following sharper interior bound.
In the nominal energy inner product, let Aᵢ represent each of the
three positive rod forms including its nominal coefficient (and ω
for capacity). Their sum is at most I. In the increment B, each
Aᵢ is multiplied by an independent centred scalar with variance at
most ε², and by i for capacity. For any fixed u,

    E ‖Bu‖² ≤ ε² Σ ⟨u,Aᵢ²u⟩ ≤ ε² Σ ⟨u,Aᵢu⟩ ≤ ε² ‖u‖².

The same holds for B*. Apply Cauchy–Schwarz to the two outer factors
of the second-order resolvent term, with fixed input and output
solutions at x. Bound the middle R(v) uniformly by D. This replaces
3ε²D³ by ε²D³ before the trace factors. Independence is needed for
the constructed distribution at each physical x. The LP can still
relax its weights to arbitrary common convex combinations.

audit_space=True 对标称、八角点及拟合所得杆均复核上节连续体残差。
角点系数按二进制输入乘 1 ± ε 的精确乘积，仅在求试解时取整到浮点数。
余量合并、滤波和时钟线性规划组装仍用浮点。

variance=True 在标称能量内积下将三个杆体正半定项记为 Aᵢ，包含各自
标称系数，热容另乘 ω，三项之和不超过 I。扰动 B 中各项乘独立零均值
随机系数，方差至多 ε²，热容项另乘虚数单位。对固定 u，按上式先取
平方范数期望，伴随 B* 同理。对二阶余项中固定在 x 的输入、输出解用
柯西不等式，中间逆算子统一用 D，故乘迹因子之前的 3ε²D³ 收紧至
ε²D³。独立性仅用于对每个实际材料 x 构造角点分布，线性规划仍可放宽
为任意一组共用凸权重。

| ε (ppm) | Visited / excluded / pending · 已访 / 排除 / 待判 | Minimum excluded LP µK · 已排除叶盒最小值 | Fitted rod upper µK · 试值上界 |
|---|---|---|---|
| 65 | 67 / 34 / 0 | 1.000181645 | 1.001835 |
| 66 | 128 / 56 / 17 | 1.000001147 | 1.000987 |
| 67.2 | 128 / 53 / 23 | 1.000001136 | 0.999970 |

The synthetic target allowance is 1.352e−7 µK. At 65 ppm the strengthened
bound conditionally excludes 1 µK. At 66 ppm neither test decides.
The concrete 67.2 ppm fit survives independently of the unfinished box
search. Keep the previous 65 ppm result with 21 pending boxes for
comparison. Different search paths need not visit the same boxes.

合成目标余量约 1.352e−7 µK。65 ppm 用新界可条件排除 1 µK，66 ppm
两项均未决，67.2 ppm 虽未搜完仍有独立的相容试值。旧 65 ppm 的
21 盒待判保留作对照，不同搜索路径的叶盒未必相同。

### Check signed LP rows at fixed filter inputs / 固定滤波输入复核约束组装

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_material import compare
row = compare(6.6e-5, budget=1, coherent=True, check_lp=True,
              sharp=True, variance=True, check_assembly=True)
print(row["generated"]["audits"][0])
PY
```

The synthetic 66 ppm root LP gives approximately
[0.39180919103409, 0.39180919103470] µK on one stack. One visit leaves
the fit unresolved. This command checks assembly alone with floating
spatial inputs. Add audit_space=True to check spatial trials as well.

With check_assembly and check_lp, take the binary complex responses,
Jacobians, variation and error bounds, material hull, targets, timing
box and limit as supplied. For one run let P remove a separate constant
per channel. Put X = P [Re z, −Im z], L = (XᵀX)⁻¹Xᵀ and δ = target − Re z
in µK. Compute Lδ rationally. Bound ‖L‖ above from the two eigenvalues
of the Gram matrix. For a unit-drive variation vector bounded componentwise
by v including the material terms, write c = ‖L‖ ‖v‖. The departure r of
the fitted complex drive from one satisfies

    r ≤ ‖Lδ‖ + ‖L‖ √n limit + c(1+r).

Require c < 1. Apply the resulting bound to the cross terms. For each
row include the largest rounding discrepancy among its eight complex
products after taking the real part. The weights are a convex combination.
Convert both rational right sides upward, then check the LP as above.
This still assumes upstream filter, hull and timing box bounds.

66 ppm 合成根盒单次访问得到约 [0.39180919103409, 0.39180919103470]
µK，未决。此例空间输入用浮点，另加 audit_space=True 可复核空间试解。
开启 check_assembly 和 check_lp 后，固定二进制响应、导数、变化与误差界、
材料凸包、目标、钟差盒及限值。P 按通道分别去均值，X 为投影后的两列
驱动矩阵，L 为其左逆，δ 为目标减标称实部。精确计算 Lδ，用二阶格拉姆
矩阵特征值包围左逆范数。v 包含材料影响，驱动偏离量 r 满足上式。
要求 c 小于一，再将 r 上界用于交叉项。每行计入八个复乘积实部最大的
舍入差，因为角点权重构成凸组合。两个有理右端均向上舍入，再检查
已组装的线性规划。上游滤波、材料凸包和钟差分盒仍另计。

### Cover every timing endpoint / 覆盖钟差盒全部端点

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_material import compare
for e in (6.4e-5, 6.5e-5, 6.6e-5):
    row = compare(e, coherent=True, check_lp=True, trial=True, sharp=True,
                  audit_space=True, variance=True, check_assembly=True, cover_time=True)
    b = row["generated"]
    print(e, b["visited"], b["excluded"], b["pending"], b["smallest_excluded_lp_uK"],
          row["target_allowance_uK"], row["material_trial"]["upper_uK"], flush=True)
PY
```

The earlier 64 and 65 ppm exclusions assumed floating timing boxes
covered the whole closed domain. Reading each binary64 value exactly,
the upper delay limit 0.14 exceeds 0.12 + 0.02 by 5/2⁵⁸ s. Similarly,
the two old children of the first delay split miss a gap of 2/2⁵⁹ s.

```py
from fractions import Fraction as Q
print(Q(.14)-Q(.12)-Q(.02))
print(Q(.12+.02/2)-Q(.12-.02/2)-Q(.02))
```

With cover_time=True, enclose both decimal and binary endpoint conventions
at the root. Split the exact parent at its centre. Round the child centre
first, then round the larger required half-width upward. Children may
overlap. Coverage cannot be inferred from the sum of volumes
alone. Clip trial points inward to both conventions. A box too narrow
for a shrinking floating split raises an error.

旧 64 和 65 ppm 排除依赖浮点分盒完整覆盖的假设。按二进制数精确计算，
延迟上端 0.14 比 0.12 + 0.02 多 5/2⁵⁸ 秒，首次延迟分裂的两个子盒间
另有 2/2⁵⁹ 秒窄隙。cover_time=True 将十进制与浮点端点一起包入根盒，
按父盒中心精确切分。先取子盒浮点中心，再将覆盖两端所需的较大半宽
向上舍入。子盒允许相交，仅比较体积和无法判断覆盖。试值向内裁至
两种边界的交集。若浮点切分无法缩小盒宽会报错。

| ε (ppm) | Visited / excluded / pending · 已访 / 排除 / 待判 | Minimum excluded LP µK · 已排除叶盒最小值 | Fitted rod upper µK · 试值上界 |
|---|---|---|---|
| 64 | 59 / 30 / 0 | 1.000160038 | 1.002682 |
| 65 | 67 / 34 / 0 | 1.000180554 | 1.001835 |
| 66 | 128 / 55 / 19 | 1.000001155 | 1.000987 |

These synthetic exclusions at 64 and 65 ppm cover the timing domain
under the remaining filter, material hull and target roundoff assumptions.
Material radii here are binary64 inputs. In particular `6.5e-5` is about
5.7e−21 below the decimal value. The target allowance is about
1.352e−7 µK. The 66 ppm result remains unresolved.

合成 64 与 65 ppm 条件排除已覆盖时钟域。仍依赖滤波、材料凸包及目标
舍入假设。此表材料半径按二进制输入，6.5e−5 比十进制值小约 5.7e−21。
目标余量约 1.352e−7 µK。66 ppm 仍未决。

### Enclose the material hull / 包围材料凸包

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from fractions import Fraction as Q
from benchmarks.fin_clock_lp import _round
from benchmarks.fin_clock_material import compare
e = _round(Q(65, 10**6), 1)
row = compare(e, coherent=True, check_lp=True, sharp=True,
              audit_space=True, variance=True, check_assembly=True,
              cover_time=True, audit_hull=True)
b = row["generated"]
print(e, b["visited"], b["excluded"], b["pending"], b["smallest_excluded_lp_uK"])
for control in row["controls"]:
    print(control["frequency_Hz"], control["remainder_K_W"])
PY
```

For a necessary test round the specified decimal 65 ppm upward to
binary64 before forming corners. For a physical witness use a radius
rounded inward instead. `audit_hull=True` requires sharp traces, the
variance bound, coherent corners and audited space.

Use a lower bound on π and on the resulting effective loss H. In the
trace factor, write coth(x) = 1 + 2/(exp(2x) − 1). Sum 24 positive
Taylor terms for the denominator at a lower bound for 2x. Use rational
products and outward square roots. For each computed nominal complex
response z and corner response q, round the two components of
(q−z)/z to obtain the stored relative column u. Include |q−z−zu|
with the corner residual. Divide the largest such allowance plus the
interior remainder by |z| with outward rounding. The simplex means
that the largest column error covers the whole convex combination.

必要条件检验将十进制 65 ppm 向上取成二进制浮点半径，验证实际试值时
应另取向内半径。audit_hull=True 要求开启频率迹、方差界、共用角点
和空间复核。取 π 与有效散热 H 的下界。用双曲余切的上述恒等式，在
2x 的下界处取 24 个正项之和作为分母下界，乘积用有理数，平方根向外
包围。标称复响应 z 与角点复响应 q 所得相对列 u 在两分量舍入后，复核
|q−z−zu| 并计入该角点残差。取各列最大值即可覆盖凸组合，另加内部
余量，再除以 |z| 向外包围。

At ε = 6.500000000000001e−5 the two synthetic frequencies give
interior allowances of 1.17826e−6 and 9.62827e−7 K/W respectively.
All 34 leaves in 67 visits still exclude 1 µK conditionally, minimum
1.000180554 µK. The filter response, its timing derivatives and target
budget still depend on floating arithmetic.

向外半径 6.500000000000001e−5 下，两频率内部余量分别约 1.17826e−6
和 9.62827e−7 K/W。67 次访问共 34 叶均条件排除 1 µK，最小值
1.000180554 µK。滤波响应、时间导数及目标预算仍依赖浮点运算。

### Filter state between saved windows / 测窗之间的滤波状态

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fin_clock_filter
```

For the span channels, interpret the stored complex Taylor coefficients
on exact equal subdivisions of each binary ramp or plateau. Bound the
periodic initial mismatch using |1+iωτ| ≥ 1. Reduce initial cycles
rationally to [−½,½], then enclose the initial phase by 64 terms.
At each step expand the rotating phase to one degree below the trial,
add the imaginary-axis Taylor tail, and propagate phase error using
unit modulus. Include rounding back onto a 100-bit fractional grid
and the discrepancy between the working angular frequency and 2πf.

Reassemble every coefficient of τy′+y−g exp(iωt) rationally and sum
absolute component errors on the unit interval. Include the tail and
phase allowance. For positive τ, relaxation bounds the state error by
the larger of the initial mismatch and maximum residual, plus all
trial jumps. This also bounds errors in exact averages of the trial.
The floating primitive evaluation and clock derivatives require
additional checks. These diagnostics leave the previous searches intact.

只看长测区通道。按二进制斜坡与平台端点精确等分，将浮点试解系数视作
有理数。周期初态用 |1+iωτ| ≥ 1 核算偏差。先以有理周期约简到
[−½,½]，再取 64 项包围初相。每步旋转相位展开至比试解低一阶，计入
虚轴泰勒尾项，利用单位模传播相位误差，另计小数点后 100 个二进制位
舍入和工作角频率与 2πf 的差异。

逐阶有理重组方程残差，单位区间内求实虚分量绝对值和，计足尾项和相位
余量。时间常数为正，状态误差由初始偏差与最大残差的较大者加试解跳跃
总和控制，也适用于试解的精确窗均值。浮点原函数求值与时钟导数仍待
复核。此诊断不改此前拟合。

At 0.01/0.02 Hz the 186/118 steps gave dimensionless state bounds
4.247e−14/2.310e−14 (rounded up). Earlier leading residual terms
alone were 7.61e−19/1.36e−16. Without initial cycle reduction the
second bound exceeded 10¹². This was a wide bound from expanding
far from zero. 0.01/0.02 Hz 的 186/118 步给出无量纲状态界
4.247e−14/2.310e−14（向上取整）。旧最高阶余量约为
7.61e−19/1.36e−16。初相未经周期约简时，第二组因展开位置远离零而
得到超过 10¹² 的宽界。

### Check exposure primitives / 核对测窗原函数

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fin_clock_window
```

At zero ramp shift, compare the two synthetic span channels against
rational integration of the same trial state. Rebuild each integration
constant by accumulating exact cell integrals. Compare each floating
endpoint value and the mean formed from the two stored primitive
evaluations with the corresponding trial values. The maximum state
error above also bounds the error of the exact trial average.
Numbers below are upper bounds on dimensionless errors before multiplying
by the complex rod response and drive. They exclude timing gradients
and the short probe channels.

零斜坡平移下，两个合成长测区通道对同一试解逐格有理重积分，按精确
单元积分累加重建原函数常数。分别比较浮点端值及原函数作差所得均值
和对应的试解值。试解的精确均值还需计入上节最大状态误差。下表为
乘杆的复响应及驱动前的无量纲误差上界，未计时钟导数和另一类测珠通道。

| Hz | Endpoint defect / 端值计算 | Mean defect / 均值计算 | Endpoint total / 端值总界 | Mean total / 均值总界 |
|---|---|---|---|---|
| 0.01 | 3.45e−16 | 6.27e−16 | 4.281e−14 | 4.309e−14 |
| 0.02 | 2.26e−16 | 9.10e−16 | 2.333e−14 | 2.401e−14 |

### Check the clock derivatives / 复核时钟导数

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fin_clock_jacobian
```

`Check(run, index, span, port).errors([delay_s, ppm, shift_s])` bounds
the errors in the complex mean (µK), delay derivative (µK/s), clock
rate derivative (µK/ppm) and common ramp shift derivative (µK/s).
Use the synthetic two-run conventions with 0.5 mW drive and a specified
binary complex port in K/W. Each row refers to one exposure. The command
selects the span channels at [.12,20,.25] with port 1−0.5i. At 0.01 and
0.02 Hz the maximum mean bounds were 3.233e−11 and 1.759e−11 µK, shift
bounds 7.344e−12 and 7.985e−12 µK/s. The other two derivatives vanish
for this channel. See test_fin_clock_jacobian for a separate periodic
bead control with nonzero delay and rate derivatives.

Evaluate transformed endpoints and trial integrals rationally. With
state radius r and transformed window width w, use 2r/w for the
endpoint slope error and 2r(|a|+|b|)/(10⁶w) for the ppm term, where
a,b are recorded times. Include ωr in the shift derivative and bound
the frequency defect separately. Enclose the shift phase after exact
cycle reduction, apply the fixed port, and compare with the actual
floating responses. These are errors at the chosen clock settings.
Spatial uncertainty and variation across a timing box remain separate.

按两次合成试验约定，指定二进制复端口（K/W），驱动 0.5 mW。每窗依次
输出复均值（µK）、延迟导数（µK/s）、速率导数（µK/ppm）、公共斜坡平移
导数（µK/s）的误差界。命令选 [.12,20,.25] 和 1−0.5i 端口。两长测区
均值误差上界最大为 3.233e−11 和 1.759e−11 µK，平移导数分别为
7.344e−12 和 7.985e−12 µK/s。此通道另两导数为零，测试另以测珠周期解
核对非零延迟与速率导数。

变换后端点和试解积分用有理数复核。状态半径 r、窗宽 w 时，端点斜率
误差用 2r/w，速率项用 2r(|a|+|b|)/(10⁶w)，a,b 为记录时刻。平移项
再计 ωr 和频率误差。按周期约简并包围平移相位，乘固定端口，和实际
浮点结果比较。仅适用于指定时钟点，空间不确定性和盒内变化另计。

### Audit the complete timing search / 联合复核时钟搜索

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_clock_enclosure > ../clock65.json
python - <<'PY'
import json
with open("../clock65.json") as f:
    row = json.load(f)
print({k: v for k, v in row.items() if k not in ("audits", "remaining")})
PY
```

`benchmarks.fin_clock_enclosure.exclude(ppm="65", budget=128)` tests
a necessary condition. Use a decimal string for the relative material
radius in ppm. Keep the rod, frequencies, four channels, knots, ramp
settings, recorded times and generating clocks at their binary input
values. The generating clocks are (.11 s, 0 ppm) and (.13 s, 40 ppm)
with zero shift. The drive is 0.5 mW. Compare ideal nominal targets to
one shared rod and one shared timing triple with free complex drive
and channel offsets per run. Errors here are componentwise absolute
errors in the real readings. The test does not establish a feasible fit
when boxes remain.

For each channel, bound the distance from the generated data to the
ideal targets by the computed discrepancy, audited centre error and
500 times nominal port radius times peak gain. Enlarge the 1 µK limit
by the largest such distance. On the fitted side audit the reference
port filter at each box centre and charge each Jacobian error times
the corresponding half-width to the Taylor remainder. Use the timing
variation bounds above with rational ramp slopes and an upper bound on
plateau decay from a positive 24th-order exponential sum. Include the
centre error in both variation and remainder. Apply the audited material
hull once. Use the outward timing cover and the rational row and LP
checks. Keep the additional 10⁻⁶ µK guard on the lower bound.
`audits` includes every visited box. `remaining` lists unresolved boxes.

On the two synthetic runs, 65 ppm rounded outward gave a target allowance
of 1.35596e−7 µK and 34 excluded leaves in 67 visits, none pending.
The smallest excluded lower bound was 1.0001805536 µK. The largest
assembled LP bracket width was below 4.71e−12 µK on this stack. This
excludes 1 µK under the stated rod, filter and clock model. It gives
no measured material tolerance. Previous 66 ppm searches and 67.2 ppm
trial readings are separate evidence.

用十进制字符串指定材料半径（ppm）。杆参数、频率、四通道、斜坡节点
及设定、记录时刻和生成时钟均按输入二进制值。以 (.11 秒, 0 ppm)、
(.13 秒, 40 ppm)、零平移、0.5 mW 生成两组合成目标。比较理想标称目标
与一根共用杆、一个共用时钟三元组，逐次试验允许自由复驱动和通道零位。
检验各实部读数绝对误差均不超过 1 µK 的必要条件。仍有待判盒时不证明
有可行拟合。

各通道以生成数据与标称计算值之差加中心误差界及 500 倍标称端口半径
乘最大增益，覆盖理想目标。按最大余量增大门槛。拟合侧逐盒复核参考
端口滤波，三个导数误差分别乘半宽计入泰勒余项。整盒应用前述变化界，
斜率用有理数，平台衰减用正项指数和取至 24 阶求上界。中心误差同时
计入变化界和余项，材料凸包只计一次。时钟域向外包围，复核有理约束
组装和线性规划，保留下界额外 10⁻⁶ µK 余量。audits 包含全部访问记录，
remaining 列出待判盒。

向外包围 65 ppm 后，目标余量约 1.35596e−7 µK。67 次访问得到 34 个
排除叶盒，无待判，最小下界 1.0001805536 µK。本次数值栈的已组装
线性规划区间最宽小于 4.71e−12 µK。仅在上述合成杆、滤波和时钟模型下
排除 1 µK，不能推断实测材料公差。此前 66 ppm 搜索和 67.2 ppm 试值另列。

### Replay an admissible rod and clock / 复核可行杆与时钟

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fin_clock_witness
```

The fixed synthetic candidate in benchmarks/data/fin_clock_witness.json
comes from the material_trial of
`benchmarks.fin_clock_material.compare(6.72e-5, budget=0, coherent=True, trial=True, sharp=True, cover_time=True)`.
Store one coefficient triple, one (delay s, rate ppm, shift s) triple
and one complex drive [real, imaginary] in mW plus two offsets in µK
(span, bead) per run. The binary material radius used for the proposal
is slightly inside the decimal 67.2 ppm limit. Check coefficient and
timing membership before computing the four channels.

Compare directly against the ideal split-clock targets above using the
same run data. Let v be the computed filter times 500 with error e, z the
computed port with radius r and d the complex drive divided by 0.5 mW.
Compute Re(dzv) plus the offset using rational arithmetic. Charge
|d| ((|z|+r)e + r|v|) for each of the two responses. Add these radii
for the signed candidate-minus-target interval. The 24 readings give
a maximum absolute error between 0.9999694471 and 0.9999699677 µK.
Together with the 65 ppm exclusion this brackets the required material
variation for the stated synthetic model. The 66 ppm question remains
open. A failed trial alone cannot exclude a different fit.

固定合成试值保存在上列文件，来自上述 material_trial。两次试验共用
三个材料系数和同一组（延迟秒、速率 ppm、平移秒），各次另有复驱动
[实部, 虚部]（mW）及两个零位（依次长测区、测珠，µK）。生成试值的
二进制半径略小于十进制 67.2 ppm。先核验材料和时间边界，再按相同
数据与上节理想异钟目标直接比较。

令 v 为滤波值乘 500，误差 e，端口 z 的半径为 r，d 为复驱动除以
0.5 mW。用有理数核算 Re(dzv) 加零位。两侧分别计入上式误差，相减时
余量相加。24 个读数的最大绝对误差在 0.9999694471 至 0.9999699677 µK
之间。与 65 ppm 排除结果共同约束合成模型需要的材料变化。66 ppm
仍未决，试值失败不足以排除其他拟合。

### Normalize by the bead port / 以测珠端口归一

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_enclosure import exclude
row = exclude("66", normalize_drive=True)
print({k: v for k, v in row.items() if k not in ("audits", "remaining")})
PY
```

For each frequency let a and b be the complex relative material changes
at the bead and span ports. Since each run has a free complex drive D,
use D′ = D(1+a). In the two channel equations this leaves changes zero
and (b−a)/(1+a). This reparametrization requires a nonvanishing bead
response and the same free drive across the two channels. Do not apply
it directly to a known or restricted drive.

Keep the same corner weights across frequencies. Denote the stored
bead and span columns by Aᵢ and Bᵢ, with residual radii r and s. Store
the rounded difference Cᵢ and bound |Bᵢ−Aᵢ−Cᵢ| by e. With
η = max |Aᵢ| + r < 1, the new span tail is bounded by

    (r + s + e + η max |Cᵢ|)/(1−η).

This follows by subtracting (1+a) times the weighted columns from
the numerator before division. Propagate the two new port ranges
through the existing continuous timing test.

逐频记测珠和长测区材料相对变化为 a、b。因两通道共用一个自由复驱动
D，可改用 D′ = D(1+a)，相对变化变为零和 (b−a)/(1+a)。要求参考端口
不为零，且同次试验共用自由驱动。驱动已知或受限时不可直接套用。

两频共用原角点权重。原列 Aᵢ、Bᵢ 的余量半径为 r、s。保存相减后
浮点列 Cᵢ，令 e 包围 |Bᵢ−Aᵢ−Cᵢ|。在分子内先减去加权列乘 (1+a)，
再除以分母，η = max |Aᵢ| + r < 1 时得到上式。将新范围传入原连续
时钟检验。

At 66 ppm this normalized synthetic test excludes all 38 leaves in
75 visits. The smallest LP lower bound was 1.0000460378 µK with the
same 1.35596e−7 µK target allowance. The largest LP bracket width was
below 2.26e−11 µK. The earlier unnormalized results with 17 and 19
pending boxes remain recorded above. Together with the 67.2 ppm
witness, this narrows the smallest admissible material radius to
(66, 67.2] ppm for the stated model. A next test is
`exclude("66.5", normalize_drive=True)`, not run here.

66 ppm 归一化合成检验共访问 75 盒、排除全部 38 叶，最小线性规划下界
1.0000460378 µK，目标余量仍为 1.35596e−7 µK，线性规划区间宽度均
小于 2.26e−11 µK。保留前述未归一时 17 及 19 盒待判的记录。结合
67.2 ppm 试值，给定模型的最小可行材料半径收紧到 (66, 67.2] ppm。
下一项 66.5 ppm 尚未运行。

### Project the free drive before bounding products / 先投影自由驱动再界定乘积

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_enclosure import exclude
row = exclude("66.5", budget=128, normalize_drive=True, project_drive=True)
print({k: v for k, v in row.items() if k not in ("audits", "remaining")})
print(row["audits"][-1], max(a["upper_uK"]-a["lower_uK"] for a in row["audits"]))
PY
```

For one run, let z be the complex nominal windows in µK at unit
normalized drive. Center each channel separately to remove its offset.
Let L be the left inverse of the centered [Re z, −Im z] columns composed
with that centering. Interpret each pair of outputs as a complex number.
Set D₀ = 1 + L(target − Re z). For any admissible drive D, the projected
fit gives

    |D − D₀| ≤ ‖L‖₂ (√n limit + ‖t‖₂ (1 + R)).

Here n counts readings in that run, t bounds each complex window change
at unit drive, and R is the previous bound on |D − 1|. No change is
made to the free drive columns. If the window change is A + e with
A the timing and material columns applied to their respective variables,
keep Re(D₀ A) in the fit. Charge |D₀| |e| plus the displayed bound times
the corresponding t. Compute D₀ and the new columns as rationals,
charging storage error by timing half widths and the largest absolute
corner error before rounding both signed constraints outwards.
The two runs retain shared material weights and timing. In each audit
`drive_bounds` lists the two radii and largest per-row cross terms
per run. These terms omit the separately charged remainder and storage
error. The old calculation remains available with `project_drive=False`.

逐次试验记归一驱动为一时名义复窗值为 z（µK），两通道分别去均值以
消去各自零位。将去均值后 [Re z, −Im z] 的左逆与去均值操作复合为
L，输出两分量组成复数。取 D₀ = 1 + L(目标 − Re z)。n 为该次读数个数，
t 逐项包围单位驱动时的复窗值变化，R 为原 |D − 1| 上界。由投影后的
拟合方程得上式。

驱动自由列不变。将复窗值变化写作 A + e，A 含时钟与材料的线性项，
在拟合中保留 Re(D₀ A)，另计 |D₀| |e| 和上式右端乘该行的 t。用有理数
计算 D₀ 和更新列，按时钟半宽与同一行角点最大绝对误差补入存储误差，
两侧约束分别向外舍入。两次仍共用时钟和材料权重。每盒 drive_bounds
按试验列出两个半径及相应的行交叉项最大值，余项和存储误差另计。
设 project_drive=False 可复算旧方法。

### Audit unfinished clock boxes / 核对未决时钟盒

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_enclosure import exclude
from benchmarks.fin_clock_cover import audit_cover
for order in ("depth", "breadth"):
    row = exclude("66.5", normalize_drive=True, project_drive=True, order=order)
    print(order, row["visited"], row["excluded"], audit_cover(row))
    print(max(r[2] for _, r in row["remaining"]) if row["remaining"] else None)
PY
```

Use `order="breadth"` to visit both sides before descending another level.
Default depth-first traversal keeps the original stack order. For saved
JSON from either order, `audit_cover` checks that the excluded leaves
and the queued boxes together cover the entire timing domain. It starts
from decimal and binary limits, verifies exact rational endpoint inclusion
and splits each visited parent about its recorded center without calling
the box generator. Axis choice uses the same binary weights. Audit rows
without an order key default to depth-first. The check assumes the stated
tolerance and LP bounds, validates their use and the counts, and raises
on a gap. Only `all_excluded=True` indicates complete exclusion.

广度优先在进入下一层之前先访问两侧。默认保留原深度优先栈序。
audit_cover 可读取两种顺序的 JSON 结果，缺少顺序字段时按旧深度优先处理。
从十进制和二进制边界出发，按原浮点权重选轴，绕已记录中心拆分父盒，
以有理端点独立复核覆盖，不调用生成子盒的代码。检验以记录的容差和
线性规划界为前提，复核判据和计数，发现缺口即报错。covered 指已排除叶盒
与待判盒合计覆盖全域，只有 all_excluded 为真才表示全域排除。

For the projected 66.5 ppm synthetic run, 128 visits in depth order
exclude 51 leaves with 27 boxes pending. The last visited box has
maximum product allowances of 0.00008540 and 0.00009075 µK rounded up,
compared with 0.00018629 and 0.00017606 µK around the unit drive.
The earlier unprojected depth run also left 27 boxes, at different
locations. Breadth order with projection excludes 58 leaves with 13
pending in 128 visits. All 50 common box records match between the
two projected traversals. The outward coordinate ranges of those
13 boxes are [0.11437499999999998, 0.11445312499999999] s delay,
[0, 0.3125] ppm rate correction and [0, 0.0029296875] s shift.
These are necessary ranges only. The material interval remains
(66, 67.2] ppm under the same model and tolerance.

合成 66.5 ppm 投影后深度优先访问 128 盒，排除 51 叶，27 盒待判。
末访盒的两次试验最大乘积余量从单位驱动下的 0.00018629 和
0.00017606 µK 降为 0.00008540 和 0.00009075 µK（均向上取整）。
先前未投影时也有 27 盒待判，位置不同。投影后广度优先同预算排除
58 叶，13 盒待判。两种投影遍历共访的 50 盒记录全部相同。广度优先
未决盒按延迟秒、速率修正 ppm、平移秒依次给出上列向外范围。
只表示必要范围。相同模型和判据下材料半径界仍为 (66, 67.2] ppm。

### Refit the two shared drives / 重拟合两次试验的共用驱动

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_clock_polish 66.5
python -Werror -m benchmarks.fin_clock_polish 66.8
python -Werror -m benchmarks.fin_clock_polish 67.065
python -Werror - <<'PY'
import json
from benchmarks.fin_clock_witness import check
with open("benchmarks/data/fin_clock_polished.json") as f:
    print(check(json.load(f)))
PY
```

Start with the timing, drives and offsets of the 67.2 ppm trial.
Place one physical rod near the (−,+,−) corner for axial conductivity
times area, capacity per length and side loss per length. Round
coefficients inward. Fit all 24 synthetic readings in µK at once.
Each frequency has one complex drive shared across channels and two
independent offsets. With z for 0.5 mW and relative complex drive d,
the clock columns are Re(d ∂z/∂t), including the current phase.
Each of three linear minimax corrections can change both drives and
all three timing parameters. Retain the lowest actual maximum residual
including the initial point. The continuum impedance and adaptive ODE
integration only propose settings. Check the saved settings separately
with Galerkin port errors, filter residuals and rational products as above.

从 67.2 ppm 试值的时钟、驱动和零位开始。轴向导热率乘截面积、
单位长度热容和单位长度侧向散热系数按（−、+、−）角点向内舍入，
两次试验共用同一根杆。联合拟合全部 24 条合成读数（µK），
每个频率两通道共用一个复驱动，各有独立零位。以 0.5 mW
响应 z 和相对复驱动 d 构造时钟列 Re(d ∂z/∂t)，保留当前相位。
三次线性极小极大修正同时调整驱动和时钟三参量。含起点在内，
按重算最大绝对误差择优。连续阻抗与自适应积分只用于提议试值，
另用上文的伽辽金端口误差、滤波残差和有理乘积核对保存的设置。

At 66.5 and 66.8 ppm the best floating trials give 1.00047576 and
1.00022163 µK. Neither excludes other settings. The 66.5 ppm clock
(0.11443109 s, 0 ppm, 0.00234150 s) lies inside the enclosing ranges
of the 13 pending boxes. Membership of that envelope does not
establish membership of the union or a feasible fit.
66.5 与 66.8 ppm 浮点试值分别约为 1.00047576、1.00022163 µK，
均不能排除其他设置。上述 66.5 ppm 时钟位于 13 个未决盒的外包围内，
不能据此判定属于其并集或存在可行拟合。

At 67.065 ppm the maximum falls from 1.00189948 to 0.999997154 µK.
The independent check of the saved candidate gives a maximum in
[0.99999693465, 0.99999741715] µK. With the previous conditional
66 ppm exclusion the bracket becomes (66, 67.065] ppm. This refines
the upper end only. The earlier 67.2 ppm fit remains valid.
67.065 ppm 最大残差从 1.00189948 降到 0.999997154 µK。
独立核对保存的试值得最大绝对误差位于上述区间内。
结合已有 66 ppm 条件排除，材料半径夹在 (66, 67.065] ppm，
只收紧上端。保留原 67.2 ppm 试值。

The synthetic slope control in test_fin_clock_polish first gave
0.12778254 µK against a guessed 0.125. That four-reading lower
bound omits the delay floor and cannot be attained. Including the
delay sample gives R ≥ 0.48557/3.8 µK. Freezing the response at the
original timing instead gives R ≥ 1/7 µK from the rate sample,
attained in this control. Local corrections need not attain a bound.
合成斜率对照初算 0.12778254 µK，未达到原猜测的 0.125。
四读数下界遗漏时延下限，加入时延样本后至少为 0.48557/3.8 µK。
若把响应固定在原时钟，另由速率样本得至少 1/7 µK，本例达到。
局部迭代不保证达到下界。

### Partition the material variance / 分段约束材料方差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.fin_clock_cover import audit_cover
from benchmarks.fin_clock_enclosure import exclude
run = exclude("66.5", budget=128, normalize_drive=True, project_drive=True,
              order="breadth", partition=True)
print(run["visited"], run["excluded"], audit_cover(run))
for row in run["audits"]:
    if "parts" in row:
        print(row["centre"], row["full_simplex"]["lower_uK"],
              [part["lower_uK"] for part in row["parts"]])
PY
```

Use the same eight audited material vertices. In the independent
corner construction above, let w be the product of the probabilities
pᵢ of selecting each sign of the (−,+,−) trial corner in the order
axial, capacity, side. If w ≥ a ≥ 1/2 then each pᵢ ≥ a, so
4pᵢ(1−pᵢ) ≤ 4a(1−a). Thus the variance bound on the second-order
remainder may use this factor for every coefficient. Keep all
Galerkin radii and column rounding errors. Physical product weights
satisfy the band constraints even though the LP allows additional
non-product mixtures. The synthetic trial only selects which corner
to partition.

When the full-simplex lower bound is at or below the original
exclusion threshold and within 0.001 µK of it, cover w from zero
to one with cuts at 7/8 and 63/64. This extra-work trigger leaves the
exclusion rule unchanged. The three variance factors are 1, 7/16
and 63/1024. Repeat normalization and projected assembly if enabled.
Both runs share the restricted simplex. For a rational dual vector
with material coefficients c, minimize w c₂ + (1−w) min(j≠2) cⱼ
at the two endpoints of each band (zero-based vertex index).
For the primal bracket clamp w and redistribute remaining mass
before evaluating residuals. Take the minimum across the three LP
optima, retaining the original bracket in `full_simplex`.
The coverage audit checks all bands, variance factors and summary
bounds against the recorded component brackets. A low LP optimum
still cannot prove a physical fit.

仍使用八个已核验的角点。以轴向、热容、侧散热为序，分别选择
（−、+、−）对应符号的概率为 pᵢ，独立构造下该角权重 w 为三者之积。
若 w ≥ a ≥ 1/2，各 pᵢ 都不小于 a，二阶余项的方差因子可由 1 降至
4a(1−a)。保留全部空间半径与列存储舍入。线性规划仍放宽至满足该段
权重的任意凸组合。已有合成试值仅用来选定分段的角点。

全单纯形下界未过原排除阈值且相差不超过 0.001 µK 时，以 7/8 和
63/64 切分完整权重区间，三段方差因子为 1、7/16、63/1024。
只调整何时增加计算，排除判据不变。各段按原选项重算归一与投影，
两频共用权重。对偶式中固定 w 后其余质量给最小系数列，再比较两端点。
原问题候选将 w 限在段内并重分配剩余质量。三段最优值取最小，
另存未分段区间。覆盖复核根据所给分段界检查权重全覆盖、方差因子与
汇总。下界过低仍不能判定实际可行。

In the full-contact scalar control the degree-6 last-band tail was
1.97634e−5 against 3.36676e−5 unpartitioned. The initial expectation
of a tenfold drop failed because of the spatial floor. Degree 12
passes that check. Both degrees retain independent average-response
comparisons as capacity varies.
全长接触解析对照中，六阶末段总余量由 3.36676e−5 降至
1.97634e−5，空间误差使最初的十倍缩减预期失败。十二阶通过该检查。
两阶均保留热容变化下的独立均值对照。
