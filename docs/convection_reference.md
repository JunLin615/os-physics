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

## Equal-temperature constraints · 等温约束

```sh
python benchmarks/isothermal.py
python benchmarks/isothermal.py --emit 2 | os-physics - --fields temperature_K/20,temperature_K/97,isothermal/0
```

For linear [assembly](assembly.md) heat problems, isothermal_groups is a list
of disjoint lists of free thermal nodes. Each group shares one unknown
temperature. Exclude prescribed nodes. Initialize each transient group at a
common temperature. Thermal conductivity and heat capacity must be constant
in temperature, without radiative exchange. This models an ideal conductor
or imposed symmetry, with no extra storage. It does not tie displacements.
A sparse Boolean matrix P expands reduced unknowns. Solve with PᵀAP and
Pᵀb, including storage in transient increments. Thus residual_W checks
summed equations per group and ordinary free rows elsewhere. isothermal
reports final and per-interval power from each node into its ideal conductor
and the sum balance_W. A section crossing this ideal link measures only
bulk flow. Account separately for the constraint power.

Through-depth pairing at 24×40×1 removes the end spread but leaves a
−0.06021 K in-plane error. The largest individual link carries 1.198 W.
Equal readings do not validate the mesh. A separate two-node storage
test checks the reduced thermal time constant and signed transfer.

线性 assembly 以 isothermal_groups 给出互不重叠的自由热节点组，每组共享一个
未知温度。勿包含恒温节点，瞬态组内初温须相同。限导热率、热容不随温度变化且
无辐射。可模拟无附加热容的理想导体或已知对称条件，不约束位移。用布尔矩阵
展开约化自由度，按上式合并含储热的节点方程。residual_W 核查组方程及未分组自由行。
isothermal 给出末态和各步从每节点流入理想导体的瓦数与总和。实体截面热流不含
理想连接，跨截面时需另计。24×40×1 厚度配对消除两端温差后，面内误差仍为
−0.06021 K，单条约束最大传热 1.198 W。读数相等不足以证明网格精度。

When heat_sections are also requested, isothermal_cut_W lists each ideal
group's transfer from the negative node partition to its complement.
Groups wholly on one side contribute zero. bulk_plus_isothermal_W adds
these transfers to nodal_cut_W, excluding baths and other interface laws.
It does not change the geometric flux integral. A cut partitions a nonlocal
constraint by membership, without defining a physical path. Both new fields
are null for an initial snapshot, where constraint powers are unknown.
In tests/test_isothermal.py the driven 0.75 W vertex exports 0.375 W by
bulk conduction and 0.375 W by its ideal link in steady state.

若同时给 heat_sections，isothermal_cut_W 按组给出从负侧节点集流向其补集的
约束传热，同侧组贡献零。bulk_plus_isothermal_W 为这些值加 nodal_cut_W，不含热浴
和其他界面定律。几何积分不变。非局部约束按节点归属划分，未指定真实路径。
初始快照不知约束功率，两项为 null。测试中 0.75 W 节点稳态经实体及理想连接
各向外传递 0.375 W。
