# Thermal tables and a cryogenic link · 热物性表与低温导热杆

```sh
os-physics examples/material_table.json --fields steady,storage,residual
python benchmarks/aluminum.py --emit table | os-physics - --fields max_relative
python benchmarks/aluminum.py --emit link | os-physics - --fields sink_W,balance_W
python benchmarks/aluminum.py
```

Read a local CSV as text to keep replay independent of the original path.
For a single-material transient [assembly](assembly.md) with compatible
geometry, times, initial state and boundary conditions, supply both groups.
Use only steady for a stationary analysis. Save the table request as metadata.

```python
from pathlib import Path
from os_physics import solve

request = dict(kind="material_table", source="synthetic coupon A",
               reference_K=283.15, density_kg_m3=2500,
               csv_text=Path("coupon.csv").read_text(encoding="utf8"))
fit = solve(request)
case.update(**fit["steady"], **fit["storage"])
case.setdefault("metadata", {})["material"] = request
result = solve(case)
```

Use increasing T_K or T_C and positive conductivity_W_mK. Optional
capacity_J_m3K is volumetric. Alternatively give cp_J_kgK with a constant
density_kg_m3. At least two complete rows are needed. Select one interval
containing reference_K. Least squares weights all rows equally. Residuals
are fitted minus input in SI at the tabulated temperatures, max_relative
is the largest absolute fractional residual per property. Neither assesses
between-row error. Check the fit before use. The assembly rejects temperatures
outside the interval. The reference here centers each fit independently of
the structural stress-free temperature.

The [NIST 6061-T6 aluminum table](https://trc.nist.gov/cryogenics/materials/6061%20Aluminum/6061_T6Aluminum_rev.htm)
gives log-polynomial conductivity and specific heat over 4–300 K, reporting
0.5% and 5% fit errors against data respectively. We sample the published
curves every 5 K over 80–120 K, assume 2700 kg/m³, and find additional
maximum row discrepancies of 0.703% and 1.746%. For a synthetic insulated
80 mm link of 100 mm² section with ends held at 80 and 120 K, integrating
the original k(T) times area/length gives 4.868660 W. The affine integral
and the total cold-end extraction on eight axial bricks both give 4.864533 W.
This agreement checks total heat only. Mechanical constants are illustrative,
with no thermal strain. No hardware or individual specimen was measured.

将本地 CSV 读成文本随请求保存，便于脱离文件路径复算。按升温排列 T_K 或 T_C
及正值 conductivity_W_mK。体积热容可直接给 capacity_J_m3K，或给 cp_J_kgK
和常密度 density_kg_m3。选取包含 reference_K 的至少两行完整数据，逐行等权
拟合。残差为拟合减输入，按 SI 输出，max_relative 是逐列最大绝对相对偏差，
不能约束行间误差。单材料 assembly 稳态用 steady，瞬态另加 storage，超出表温区
拒算。拟合中心与结构无应力温度各自独立。

上方 NIST 铝材公开曲线相对原数据的导热率、比热拟合误差分别为 0.5%、5%。
在 80–120 K 每隔 5 K 采样，假设密度 2700 kg/m³，线性化另有 0.703%、1.746%
最大行偏差。合成绝热侧壁导热杆长 80 mm、截面积 100 mm²，两端恒温 80、120 K。
原曲线积分 4.868660 W，线性积分和八段实体冷端取热均为 4.864533 W。只核对
总热流，结构参数为示意，忽略热应变，未实测。
