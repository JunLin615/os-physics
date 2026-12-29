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

## Elasticity and dilatometry · 弹性与膨胀仪数据

```sh
python benchmarks/aluminum_motion.py --emit table | os-physics - --fields mechanics/material
python benchmarks/aluminum_motion.py --emit case | os-physics - --fields metadata/end,reaction_N
python benchmarks/aluminum_motion.py
```

For a static [solid](solid.md), include E_Pa and length_ratio in the same
CSV or omit the thermal columns altogether. Supply constant nu and at least
three rows. Use positive length divided by a common datum length, including
the leading 1 when converting from engineering strain. Equally weighted
affine E and quadratic length fits produce mechanics.material. With
d = T − reference_K, fitted length A + B d + C d² gives tangent expansion
B/A and slope 2C/A. The model strain is referenced to the fitted length A.
Use the same reference for mechanical delta_K or assembly reference_K.
Inspect signed fit residuals for both columns. Temperature limits still
apply. Isotropic reversible behavior only.

The NIST link above also reports 1% and 4% fit errors for Young's modulus
and expansion respectively. The benchmark uses its published polynomials
over 80–120 K with assumed ν = 0.33. A synthetic bar with 100 mm² section
has both ends constrained axially and free lateral strain. At 83 and 117 K
(held out of 5 K sampling), direct −area × E(T) × [L(T)/L(100 K) − 1]
gives +1379.143 and −1618.846 N. The fitted tetrahedral reactions differ
by +0.111 and −0.150 N. These differences measure additional approximation
against the correlations. They do not bound specimen error.

静态实体可在同一张表增加 E_Pa、length_ratio 两列，或省略热物性列。另给常数
泊松比 nu，至少三行。长度比是各温度长度除以同一基准长度，工程应变须加一。
等权拟合线性模量与二次长度，按上式归一到拟合的参考长度。将 mechanics.material
用于实体，温差和装配的参考温度须与表一致。检查两列拟合残差及温区，仅限可逆
各向同性模型。上方 NIST 铝材模量与膨胀相关式相对原数据拟合误差为 1%、4%。
假设泊松比 0.33，在 80–120 K 每 5 K 取样。合成杆截面积 100 mm²，轴向固定、
侧向自由，83、117 K 留出反力相对直接代入原曲线偏差 +0.111、−0.150 N。
该差值仅反映额外近似，不能当成试件误差上界。

## Separate mounting temperature · 独立安装温度

```sh
python benchmarks/aluminum_mount.py
python benchmarks/aluminum_mount.py --emit 93 117 | os-physics - --fields structure/reaction_N
```

To keep a fixed tabulation while varying the stress-free state, put
`mechanics.assembly_material` into `structure.materials` in an assembly.
It carries the fit center as `curve_reference_K`. The assembly
`reference_K` specifies mounting temperature. Given normalized fitted
length f(d) = 1 + αd + βd²/2 and shift h = mounting minus fit center,
the expansion from mounting to a temperature d above the fit center is
f(d)/f(h) − 1. The assembly also evaluates the affine Young's modulus
at mounting and renormalizes its fractional slope. Both temperatures
must lie within the same tabulated range. This option assumes isotropic
reversible laws and constant ν. Direct solids still use `mechanics.material`
with the table centered at their stress-free state.

In the same restrained bar, with uniform prescribed temperature and
the table centered at 100 K, the fitted reaction for mounting at 93 K
and heating to 117 K is −2211.647 N, 1.081 N above the original curve
calculation. For 107 K to 83 K it is +2022.019 N, 1.128 N below.
The test also refits the table at each mounting temperature and checks
all displacements and reactions. These are synthetic restraints and
public correlations without specimen measurements.

装配中可将 `mechanics.assembly_material` 放入 `structure.materials`。
它保留表格拟合中心 `curve_reference_K`，装配 `reference_K` 另给无应力
安装温度。按上式用安装长度重新归一，同时更新模量及其相对斜率。
安装温度和实际温度均须在表内，限各向同性可逆材料和常泊松比。
独立实体仍用安装温度处拟合的 `mechanics.material`。

同一限长杆全体均匀控温，拟合中心 100 K 固定。93 K 安装再升至 117 K
得 −2211.647 N，相对原曲线偏高 1.081 N。107 K 安装再降至 83 K 得
+2022.019 N，偏低 1.128 N。测试另在各安装温度重新拟合并对照全部位移
和反力。沿用上方公开曲线及合成边界，未实测。
