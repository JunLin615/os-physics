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
