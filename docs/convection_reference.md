# Convection reference · 对流公开参照

```sh
python benchmarks/convection_reference.py
python benchmarks/convection_reference.py --emit 2 | os-physics - --fields metadata/probe,temperature_K/20,temperature_K/97,balance_W
```

We reconstructed the [NAFEMS problem described by COMSOL](https://doc.comsol.com/6.4/doc/com.comsol.help.models.mph.heat_convection_2d/heat_convection_2d.html)
from its public dimensions and boundary data. The reference temperature at
(x,y) = (0.6,0.2) m is 18.25 °C. Our 0.6 × 1 m cross section conducts at
52 W/(m K), with an insulated left edge, bottom held at 100 °C and
750 W/(m² K) exchange with 0 °C on the right and top. The extrusion is
25 mm deep with insulated ends. The auxiliary mechanical field has zero
thermal strain. The check concerns temperature only.

An independent separated solution uses cos(wx), with z = 0.6w satisfying
z tan z = 0.6h/k. Project the bottom value onto each cosine and multiply
by the vertical solution of Y″ = w²Y, Y(0)=1, kY′(1)=−hY(1).
At the probe, 20 and 40 terms differ by less than 5×10⁻¹⁰ K and give
18.25375654 °C. This comparison is numerical, without a certified tail bound.

| grid / 网格 | end mean / 两端均温 °C | end spread / 两端温差 K | mean minus series / 均值差 K |
|---|---:|---:|---:|
| 3×5×1 | 13.80513 | 0.13630 | −4.44863 |
| 6×10×1 | 17.28246 | 0.05699 | −0.97130 |
| 12×20×1 | 18.00667 | 0.05222 | −0.24709 |
| 24×40×1 | 18.19436 | 0.04088 | −0.05940 |

We average the two z-end vertices at the specified coordinate. A nonzero
spread is a discretization effect since the exact solution is uniform in
depth. Even with heat balance below 2×10⁻¹⁰ W these meshes do not reproduce
the rounded target. The published result and the series are reference
calculations, with no physical measurement.

按上方公开资料重建 NAFEMS 算例。0.6 × 1 m 截面导热率 52 W/(m K)，左侧
绝热，底边 100 °C，顶边及右侧向 0 °C 环境对流，换热系数 750 W/(m² K)。
沿 z 拉伸 25 mm，两端绝热，辅助结构无热应变。仅核对 (0.6,0.2) m 处温度，
公开值 18.25 °C。按上式分离变量，将底边常温投影到余弦基，求得 18.25375654 °C。
20 与 40 项之差小于 5×10⁻¹⁰ K，未证明截断上界。表中取厚度两端顶点平均。
解析解沿厚度均匀，两端温差反映离散误差。热平衡虽好，所列网格仍未达到公开值的
小数精度。均为数值参照，无实测。
