# Temperature downstream of a thermometer / 温度计下游的温度

```sh
os-physics examples/fin.json --fields temperature_K,radius_K
```

Take the near sensor location as x=0 and the insulated end as x=L.
The input boundary_K is the **physical** boundary temperature at
times_s, linearly interpolated between knots starting at t=0. The
model ignores sensor inertia. Supply uniform diffusivity α=k/(ρc)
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
