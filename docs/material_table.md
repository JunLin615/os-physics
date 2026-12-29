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

## Correlated restraint loads · 限长反力的相关误差

```sh
python benchmarks/curve_budget.py | os-physics - --fields restraint
```

Optional `restraint` uses equal-length arrays of mounting and uniform final
temperatures in K and positive cross sections in m², in coupon order.
The +x end reaction is −area × E(final) × [L(final)/L(mount) − 1]
with no axial motion and free lateral strain. Each named independent,
zero-mean, unit-variance source supplies signed changes in E_Pa and/or
length_ratio (CSV order), mount_K and/or final_K (coupon order). Omitted
columns mean zero. Use columns of a covariance factor for correlated inputs.
The derivative includes both fit maps, final modulus and mounting length.
`shared_N` gives signed force changes per source, whose outer products sum
to covariance_N2. Check that plausible perturbations stay within the fit.
The local approximation assumes exact area and defaults to exact table temperatures. Fit
residuals remain separate, since they do not specify a noise distribution.

For the two cases above the synthetic sources give 12.896 and 23.654 N
standard deviations and −36.014 N² cross covariance. The calibration
source shifts both material columns and mounting temperatures together.
Use the separate held-out discrepancies above to check approximation bias.
No uncertainty estimates here are supplied by NIST.

可选 restraint 按试件顺序给出等长数组 mount_K、final_K 和正截面积
area_m2。限两端轴向固定、侧向自由、均温杆，按上式计算正 x 端反力。
sources 各名称为独立零均值、单位方差误差源。每源给出带符号增量，
E_Pa 和 length_ratio 按表行排列，mount_K 和 final_K 按试件排列，
缺列按零处理。相关输入可用协方差因子的各列。逐源求导包含拟合、
终态模量和安装长度，shared_N 各列外积相加得到 covariance_N2。
仅作一阶传播，假定面积精确，表格温度默认精确，需检查扰动后温度仍在表内。
上述两例在假设误差下标准差为 12.896、23.654 N，互协方差 −36.014 N²。
校准源同时影响两列材料数据和安装温度。误差源均为合成假设，
拟合残差无已知概率分布，另用上节留出温度核查偏差。

### Errors on the temperature axis · 温标误差

```sh
python benchmarks/curve_budget.py --abscissa | os-physics - --fields restraint/shared_N
```

Include `table_K` in a source to shift CSV temperatures in row order
(K increments, also for T_C). Each derivative holds measured values
fixed unless E_Pa or length_ratio increments are supplied too. For either
design matrix X, coefficients b and residual r = y − Xb, solve
XᵀX db = Xᵀ(dy − dX b) + dXᵀr via the pseudoinverse of X. The last term
matters when the fit is imperfect. This propagates uncertainty through
the same equal-weight fit. It does not correct errors-in-variables bias.
Ensure perturbations preserve ordering and bracket the working temperatures.

A 0.2 K common shift of table, installation and final temperatures cancels
to roundoff. Shifting only the table gives +4.087 and −4.148 N. Moving the
95 K row alone gives −4.286 and −1.612 N. These are separate synthetic
error sources. Combined with the original budget they give −46.056 N²
cross covariance. For inverse fits see [coupon replay](identify.md#replay-a-coupon-fit--限长杆回放).

误差源内可增列 table_K，按表格行给温度增量，T_C 输入也按 K 增量。
未给模量和长度增量时保持这两列原读数。按上式对等权拟合求导，
残差项在非精确拟合时也需保留。未校正自变量含噪的估计偏差。
扰动后仍应严格升温且覆盖工作区间。表格、安装、终温同偏 0.2 K 时
一阶影响抵消，仅偏移表格得 +4.087、−4.148 N，仅移动 95 K 一行得
−4.286、−1.612 N。作为独立合成误差源并入上节后互协方差 −46.056 N²。

### Force readout · 测力示值

Optional positive scalar `restraint.force_gain` multiplies the reaction of
every coupon to give indicated_N. For a linear cell with exact sensor temperature, the same factor scales shared_N into
indicated_shared_N and its square scales covariance_N2 into
indicated_covariance_N2. These are conditional on a fixed gain.
[Fit the gain](identify.md#load-cell-gain-and-section--测力增益与截面积)
with an independent calibration to include its uncertainty.

可选正标量 restraint.force_gain 乘以各试件反力得到 indicated_N。
线性测力且测温精确时，带符号扰动乘同一因子，协方差乘其平方，分别得到 indicated_shared_N
和 indicated_covariance_N2。以上均按给定增益计算，另用独立标定读数
辨识增益可计入其不确定度。

With force_gain, optional `tare` holds signed zero_N and drift_N_K,
a positive datum_K and one positive sensor_K per coupon. The unloaded_N
indication is zero_N + drift_N_K × (sensor_K − datum_K). Add this after
gain to obtain indicated_N. Sensor temperature can differ from coupon
temperature. Conditional covariance defaults to exact sensor temperature
and tare parameters. See [calibration comparisons](identify.md#tare-extrapolation--零点外推).

给定 force_gain 时可另给 tare，其中 zero_N、drift_N_K 可正可负，
datum_K 为正，各试件各给一个正 sensor_K。按上式计算零载示值
unloaded_N，加到乘增益后的读数。传感器温度可与试件温度不同。
条件协方差默认传感器温度和调零参数精确。

### Quadratic indication · 二次测力示值

With force_gain g, optional `linearity` supplies quadratic_per_N q and
positive range_N R. For signed reaction F in [−R,R], the indication is
gF + qF² plus any tare. Require g > 2|q|R so sensitivity remains positive.
Inspect nonlinearity_N = qF² and margin_N = R − |F| at nominal force.
No clipping or extrapolation is applied. Check plausible force excursions
against the margins independently.

With tare, each source can include sensor_K increments in coupon order.
For drift d, the unloaded_shared_N effect is d δT. The indicated_shared_N
effect is (g + 2qF) δF + d δT. Use the same source names across loaded
and unloaded observations in [calibration studies](identify.md#range-effects--量程影响).
The covariance assumes fixed g, q and d.

给定增益 g 后，linearity 可选给二次系数 quadratic_per_N 和正量程
range_N。按上式计算带符号反力的示值，要求量程内灵敏度为正。
nonlinearity_N 为二次项，margin_N 为标称余量，超限拒算。应另核查
可能的反力扰动。给定 tare 后，每个误差源可按试件顺序给 sensor_K
温度增量。零载误差为漂移斜率乘温度增量，加载时另加局部灵敏度乘
反力增量。共同校准误差在两类观测中用同一名称。协方差固定增益、
二次系数和漂移斜率。

### Signed reference forces · 双向标准力

```sh
python benchmarks/cell_reference.py --repeat | os-physics --analysis identify - --fields rank,std,holdout/2
python benchmarks/cell_reference.py | os-physics --analysis identify - --fields estimates,std,holdout
```

With linearity enabled, give one signed `standard_N` per coupon.
This substitutes a known reference force for the coupon at the same
cell temperature, leaving physical coupon reactions unchanged.
Use `restraint/standard_indicated_N/0` for the first reference reading.
The calibration range applies to both loads. Source increments in
standard_N and sensor_K yield standard_shared_N. Copy those into shared
for reference readings. Bind `restraint/linearity/quadratic_per_N` using
a positive slope_scales entry in 1/N. The coefficient itself is signed.

For indications y at zero and ±P, compute gain (y₊ − y₋)/(2P) and
curvature coefficient (y₊ + y₋ − 2y₀)/(2P²). Repeating +1500 N alongside
zero gives rank two. Neither factor has a unique estimate. Using both
signs at 1500 N gives rank three and recovers 1.01, −2×10⁻⁶/N and
−1.5 N offset. Assume 0.5 N independent noise, common 0.02% reference
scale and 0.25 K probe standard errors, with loadings fixed at synthetic
truth. Independent ±2200 N points on the same law agree to roundoff
with prediction error SD 1.195 N. At 81 and 117 K the indicated coupon
errors are +2.272 and +0.835 N. The first exceeds three prediction
standard deviations because the budget excludes material approximation
error. Reference agreement alone does not verify the thermal force model.

启用 linearity 后可逐试件给带符号 standard_N，在相同测力温度下用标准力
替代试件，原试件反力保持不变。两类力均须在量程内。标准力和传感器温度
误差源产生 standard_shared_N，按源名称填入对应读数的 shared。曲率系数
允许正负，在 slope_scales 中给正的 1/N 尺度。上式利用零载及 ±P 示值
的奇偶分量分离增益与曲率。零载加两次 +1500 N 仅秩二，无法分离；改为
±1500 N 恢复秩三，得增益 1.01、二次系数 −2×10⁻⁶/N、零点 −1.5 N。
假设独立噪声 0.5 N，共同标准力尺度误差 0.02%、测温误差 0.25 K，
误差系数冻结在合成真值。±2200 N 留出标准力按同一规律生成，偏差近零，
预测误差标准差 1.195 N。81、117 K 留出试件示值偏差 +2.272、+0.835 N，
首例超过三个预测标准差，因预算未含材料近似偏差。仅核对标准力不足以
验证试件热反力。

### Material error or readout error? · 材料偏差还是示值偏差？

```sh
python benchmarks/curve_check.py | os-physics - --fields restraint/check
python benchmarks/curve_check.py --local | os-physics - --fields restraint/check
python benchmarks/curve_check.py --local --limit 1090.5 | os-physics - --fields restraint/margin_N/0,restraint/check
```

With linearity, add `restraint.check` containing source and positive arrays
final_E_Pa, mount_length_ratio and final_length_ratio in coupon order.
Use the same length datum as the CSV. Start with these independent values
in −AE(Lf/Lm − 1). Substitute fitted E, then fitted mounting length, then
fitted final length. The three signed increments sum to fitted minus
reference force. Individual increments depend on the substitution order.
For endpoint loads F and R the same calibrated cell gives an indication
difference (F − R)[g + q(F + R)]. A common tare cancels. A negative
reference_margin_N returns null for that indication difference, retaining
the physical force comparison. Fitted loads outside the range still fail.

After the signed calibration above, hold out 81, 83, 87, 91 and 94 K
from the 5 K sampling of the public correlation. At 81 K after mounting at
95 K, modulus, mounting and final length contribute +0.248, +1.042 and
+0.968 N. The total +2.259 N becomes +2.272 N at the indicator. Narrowing
the fit from 80–120 to 80–100 K changes this to −0.216 N and reduces the
largest absolute indication error from 2.272 to 0.446 N. At 87 K it
worsens from 0.229 to 0.446 N in magnitude. The independent test also
sums 3D assembly reactions at all five temperatures for each interval.

The last command deliberately tightens the working limit after calibration.
At 81 K the local fit passes by 0.091 N while the original correlation
exceeds the limit by 0.124 N. This illustrates a decision reversal at
a selected threshold. These checks neither bound between-point error
nor characterize an individual specimen.

给定 linearity 后，可在 restraint.check 填入来源及按试件排列的终态模量、
安装长度比和终态长度比，长度基准须与 CSV 相同。按上式从独立参照开始，
依次换入拟合的模量、安装长度和终态长度，三项增量之和为拟合减参照的
反力偏差。分项与替换顺序有关。同一传感器的调零项抵消。参照超量程时
保留反力比较并将该示值偏差记为 null，拟合值超量程仍拒算。

沿用双向标定，公开曲线按 5 K 取样，另取 81、83、87、91、94 K 五个
留出温度。95 K 安装、81 K 终态时三项分别为 +0.248、+1.042、+0.968 N，
合计 +2.259 N，对应示值偏差 +2.272 N。拟合区间由 80–120 缩为 80–100 K
后该偏差为 −0.216 N，最大绝对偏差由 2.272 降至 0.446 N，但 87 K 处
绝对偏差从 0.229 增至 0.446 N。测试另复算两温区各五个三维装配反力。
最后一例刻意收窄标定后的工作范围，81 K 局部拟合余量 0.091 N，而原曲线
超限 0.124 N。仅说明特定门槛可导致判断翻转，无法约束点间或试件误差。

### Parameter uncertainty across fit intervals · 不同拟合温区的参数不确定度

```sh
python benchmarks/curve_variants.py | os-physics --analysis identify - --fields estimates,std,within_covariance,between_covariance,holdout
```

Supply `curve_variants` in identify for experiments and forecasts sharing
one material_table restraint CSV and source. Each named interval selects
inclusive zero-based first and last data rows (exclude the header) and
has positive probability. Weights must sum to one. The caller assigns
scenario weights before fitting. No likelihood or holdout adjusts them.
Table loadings are sliced with the CSV. Observation sigma and shared
loadings stay fixed across variants. Ensure each interval includes the
fit center, mounting and operating temperatures. Any invalid or rank
deficient fit stops the comparison. Inspect individual results inside
variants, including profiles or forecasts when supplied.

The combined estimates are weighted means. Total covariance is the
weighted mean of local covariance matrices plus the weighted covariance
of the estimates around their common mean. Holdout errors use the same
rule with prediction variance, including shared measurement effects.
The between term measures sensitivity to the two assumed approximation
choices. It cannot detect a common bias or bound true model uncertainty.

The synthetic study gives equal weights to 80–120 K and 80–100 K fits.
Assume independent 0.5 N noise and a common 5 mK probe error linearized
at the wide fit. Calibrate on 83, 89, 97 K loads. Within and between area
SD are 0.0634 and 0.0417 mm², combining to 0.0759 mm². Estimated area
is 99.9940 mm². Held-out 87 K interpolates the force calibration with
−0.390 N error. 81 and 99 K extrapolate that calibration with +0.940 and
+0.334 N errors. All three temperatures remain **inside both material
intervals**, independent of the CSV data rows. At 101 K the local variant
would be invalid. The test checks dense linear fits in A and A/L(mount)
with independent covariance and prediction contrasts.

在 identify 的 curve_variants 中为同一来源、同一材料表的限长试验及
预测指定各拟合温区。first 和 last 是从零计数的首尾数据行，含两端，
表头不计。各 probability 为拟合前给定的正权重，总和为一。表内扰动
随行截取，观测噪声和共同误差系数保持不变，不按留出结果调整权重。
每段都须覆盖拟合中心、安装和工作温度，越界或秩不足则停止比较。
variants 内保留各段完整结果。参数总协方差由段内协方差加权平均与
各段估计相对加权均值的协方差相加得到。留出误差同理。段间差只反映
所选近似方案的敏感性，无法识别共同偏差或给出误差上界。

合成例取 80–120、80–100 K 各半，独立噪声 0.5 N，共同测温误差
5 mK，按宽区间线性化。在 83、89、97 K 标定反力。面积估计
99.9940 mm²，段内与段间标准差 0.0634、0.0417 mm²，合成 0.0759 mm²。
87 K 为反力标定内插，偏差 −0.390 N；81 和 99 K 为反力标定外推，
偏差 +0.940、+0.334 N。三点均未用于材料采样且仍在两个材料温区内。
若改 101 K 则局部温区越界拒算。测试用独立线性拟合核查协方差和预测误差。

### Common probe bias · 共同测温偏差

```sh
python benchmarks/common_datum.py --mode ignored | os-physics --analysis identify - --fields estimates,std,holdout
python benchmarks/common_datum.py | os-physics --analysis identify - --fields estimates,std,holdout
```

With optional signed `restraint.thermometer_bias_K`, final_K is the
indicated final temperature. Subtract the bias before evaluating both
material laws and checking their ranges. Mount and table temperatures
are already on the reference scale. Bind this bias across the runs that
use the same probe. Observe `restraint/corrected_K/0` with an independent
reference. Include errors shared between this comparison and the load
predictions once. A fitted fixed offset and residual probe uncertainty
are separate effects.

Add +0.25 K to final probe readings in the previous study except at
87 K, which uses an independent setpoint. If ignored, the inferred mount
moves to 95.250 K. The 81 and 99 K load errors remain near +1.01 and
+0.39 N, yet the independent 87 K error reaches +18.83 N with only
0.27 N between-interval SD. Add a 0.01 K independent comparison at
89 K. The inferred bias is +0.25004 ± 0.01118 K (one SD, including
a shared 0.005 K residual probe error) and the independent 87 K error
falls to −0.39 N. The 87 K reading stays out of training.

Using `--mode free` fits the bias without the independent comparison.
For these inputs the optimizer attempts a temperature outside the
material table and the calculation stops. In the constant E, affine
length limit the ambiguity is exact. Loads constrain mount plus bias
and area divided by mounting length. The test checks rank two before
and three after supplying the reference. All inputs are synthetic
or sampled from the public correlation.

可选有符号 thermometer_bias_K 表示终温探头示值减真实温度。由 final_K
扣除该偏差后再检验材料温区和求值。安装与表格温度已用参考温标。
同一探头共用一个偏差参数，另以独立参考观测 corrected_K。固定偏差与
剩余测温不确定度分列，共同误差只计一次。

沿用上例，除独立控温的 87 K 外，各终温示值增加 0.25 K。忽略偏差时
安装温度估计 95.250 K。共用探头的 81、99 K 留出偏差仍约 +1.01、
+0.39 N，独立 87 K 却达 +18.83 N，温区间标准差仅 0.27 N。89 K 增加
一次独立测温，标准差 0.01 K。计入共用探头剩余误差 0.005 K 后估计
偏差 +0.25004 ± 0.01118 K，87 K 留出偏差降至 −0.39 N，未用该点训练。
--mode free 不给独立参考，本例试探越出材料表范围而停止。模量恒定、
长度线性时，载荷只能确定安装温度加偏差及面积除以安装长度。测试验证
补入独立参考前后秩二和秩三。均为合成与公开曲线对照。
