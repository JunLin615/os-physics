# Readout sensitivity after refitting · 重标定后的读数敏感性

Repeat [the paired refinement study](https://github.com/JunLin615/os-physics/issues/685#issuecomment-8211325606)
with a new common calibration for each modal and Q2 pair, then repeat the
[shared energy holdout](https://github.com/JunLin615/os-physics/issues/685#issuecomment-8211246447).
Use the same synthetic calibration observations for all four fits.

从仓根运行。四组共用相同的合成标定观测。每组重新计算两套热场的共同标定，
再用共同能量约束重算全时序与留出。固定 Q2 板，仅细化模态或导线，最后同时细化。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest discover -s tests -p 'test_panel_calibration_grid.py'
d=$(mktemp -d)
python -m benchmarks.panel_mismatch --cells 256 --lags 0 .0029 .003 .0031 > "$d/cal.json"
python -m benchmarks.panel_contact_clock "$d/cal.json" > "$d/a.json"
python -m benchmarks.panel_contact_clock "$d/cal.json" --modes 80 40 > "$d/ma.json"
python -m benchmarks.panel_contact_clock "$d/cal.json" --q2 16 40 16 > "$d/b.json"
python -m benchmarks.panel_contact_clock "$d/cal.json" --q2 16 40 16 --wire-cells 512 > "$d/wb.json"
python -m benchmarks.panel_calibration_grid "$d/a.json" "$d/ma.json" "$d/b.json" "$d/wb.json" > "$d/grid.json"
```

| runs | Modal counts 模态数 | P1 wire cells 导线单元 |
| --- | --- | --- |
| base | 64 × 32 | 256 |
| modal | 80 × 40 | 256 |
| wire | 64 × 32 | 512 |
| both | 80 × 40 | 512 |

Each run keeps the 20 µK reserve screen in `calibration`. The `readout`
fit uses the same pure response columns with zero reserve and gain jumps at
9 and 8 ms. A failed reserve screen can still supply these columns.
Under `readout.neighborhood.causal`, compare `shared_spill` (full schedule),
`shared_holdout` (20 and 60 ms free) and `shared_observed_holdout`
(0.391 and 0.453 K changes, each hypothesis separately and together).
The same 10 nJ budget applies across both grids and all times per hypothesis.
Use `--divisions 32` to refine the 16 tangents.

每组的 `calibration` 单列预留 20 µK 的筛查。即使未通过，只要纯响应表齐全，
`readout` 仍用零预留重拟合，两个假设分别在 9 和 8 ms 换增益。
每个假设跨网格与时刻共用 10 nJ。依次比较全时序、自由留出 20 和 60 ms、
指定变化 0.391 和 0.453 K 的分假设与联合留出。可用 `--divisions 32` 加密默认的 16 条切线。

`differences` encloses changes in optimized extra radii in K using
`root_model_K` intervals. Subtract base for the three refinement effects.
The interaction is both + base − modal − wire. A missing verified bound
leaves dependent differences unresolved. Only a positive **absolute**
margin excludes overlap under the stated assumptions. Signed differences
alone cannot decide separation. These synthetic controls omit continuum
and measurement errors.

`differences` 以 K 给出优化后附加半径的变化。各项用根式模型的上下界作区间运算，
三种细化都减基准，交互项为 both + base − modal − wire。缺少核实界的相关差值保留未决。
只有原余量严格为正才可在给定假设下排除重叠，差值符号本身无法判定。
此合成对照未包含连续体及实测误差。

### Why a holdout can remain unresolved / 留出为何仍未决

If no shared optimum is verified, remove every held row and minimize an
extra radius per retained reading. A pair difference gets twice this
radius. Calibration, clocks, gain limits and energy constraints stay fixed.
A strictly positive optimum in this outer tangent model rules out a
retained fit even before inspecting the held data. The original holdout
and dependent differences remain unresolved.

若未核实共同最优解，移除所有留出行，单独最小化每个保留读数的
附加半径，每对差值使用两倍半径。标定、时钟、增益限值和能量约束
保持不变。若外包切线模型的最优值严格为正，单靠保留读数即可排除
共同拟合。原留出与依赖它的差值仍未决。

In `retained_conflict`, `dual` gives zero-based row indices and rational
weights in the auxiliary problem. Use the original fixed rows and bin
constraints followed by retained pair rows in their original order.
The nonnegative weighted sum cancels all original variables and leaves
coefficient −1 on the added radius. Its negative `weighted_rhs_K` proves
the contradiction at zero radius. `times_s` lists retained times with
nonzero weight. An absent certificate gives no such conclusion.

`retained_conflict.dual` 给出辅助问题从零起的行号和有理权重。先取原固定行
和分箱约束，再按原顺序加入保留时刻的成对差值行。非负加权和抵消所有
原变量，附加半径系数为 −1。右端 `weighted_rhs_K` 为负，证明零附加半径
时矛盾。`times_s` 列出非零权重涉及的保留时刻。没有证书时不能作此判断。

For the four inputs generated at 4dd7e11 above, the 16-tangent retained
radii are 6.556011 and 6.584779 µK for modal and both. Both certificates
use 10, 55 and 100 ms, independently of the 20 and 60 ms observations.

以上述 4dd7e11 生成的四份输入复算，16 条切线下 modal 和 both 的保留半径
分别为 6.556011、6.584779 µK。两份证书均用到 10、55 和 100 ms，
与 20 和 60 ms 的留出观测值无关。

### Do all three times matter? / 三个时刻是否都需要？

After generating the four files above, run the following comparisons.
按前文生成四份输入，在仓根运行。

```sh
for n in 16 32; do
  python -Werror -m benchmarks.panel_calibration_grid "$d"/{a,ma,b,wb}.json \
    --exclude-s .01 .055 .1 --divisions "$n" > "$d/retained$n.json"
done
```

Inspect `runs.modal.readout.neighborhood.causal.retained_comparisons` and
the other three runs. The first comparison omits only the original 20 and
60 ms holdouts. The next three drop one additional reading at a time.
The last drops all three. Keep the full time partition for shared energy,
including cutoffs at omitted readings. Only the retained pair rows count
toward the optimized extra radius. `support_s` identifies times carrying
nonzero dual weight for one verified tangent optimum. `root_model_K`
includes the cost of contracting the radii to the square-root model
at the same energy allocation.

查阅上述路径及其他三组的同名字段。首项仅排除原留出 20、60 ms，
随后各多排除一个时刻，末项同时去掉三个。保留完整的共同能量分箱，
包括被排除时刻的截止点。仅保留的成对读数参与附加半径的优化。
`support_s` 给出一组已核实切线最优解中对偶权重非零的读数时刻。
`root_model_K` 包含固定能量分配时将半径收缩到根式模型的代价。

Synthetic 16-tangent radii in µK, rounded to 0.001 µK.
合成 16 切线附加半径，单位 µK，显示到 0.001 µK。

| run | retained 原保留集 | drop 去掉 10 ms | 55 ms | 100 ms | all three 三者 |
| --- | ---: | ---: | ---: | ---: | ---: |
| base | −17.490 | −42.536 | −50.272 | −111.207 | −167.513 |
| modal | +6.556 | −19.348 | −26.162 | −72.485 | −131.062 |
| wire | −17.464 | −42.513 | −50.231 | −111.357 | −167.458 |
| both | +6.585 | −19.322 | −26.119 | −72.418 | −130.994 |

In the two finer modal fits each of the three times is necessary for
this conflict. The repaired negative upper endpoints allow overlap
in the error envelope. A realizable common physical history remains
unverified. These comparisons leave all original holdout results intact.

在细模态两组中，三个时刻对该冲突均必需。修补后的上端点为负只表明
误差外包允许重叠，物理上能否共用一条可实现历程仍未决。原留出结果保持不变。

### Which direction moves the reading? / 哪一方向改变读数？

Use the same four generated files. The first command rebuilds the direct
100 mW bead pulse at 10, 55 and 100 ms. The remaining commands recompute
the common calibration including the original 20 and 60 ms holdouts.

沿用前文四份文件。第一条重建 100 mW 珠体直接加热在 10、55、100 ms
的读数。其余命令重做共同标定，仍将 20 和 60 ms 用作原留出。

```sh
python -Werror -m benchmarks.panel_axis_response "$d"/{a,ma,b,wb}.json --refine 24 60 24 > "$d/axes.json"
for pair in '80 32' '64 40'; do
  g=${pair/ /}
  python -Werror -m benchmarks.panel_contact_clock "$d/cal.json" --modes $pair > "$d/m$g.json"
  python -Werror -m benchmarks.panel_calibration_grid "$d"/{a,m$g,b,wb}.json --exclude-s .01 .055 .1 > "$d/axis$g.json"
done
for cells in 256 512; do
  python -Werror -m benchmarks.panel_contact_clock "$d/cal.json" --q2 16 40 24 --wire-cells "$cells" > "$d/z$cells.json"
done
python -Werror -m benchmarks.panel_calibration_grid "$d"/{a,ma,z256,z512}.json --exclude-s .01 .055 .1 > "$d/zfit.json"
```

For each hypothesis, keep the selected clocks fixed. Combine the three
step terms before taking extrema over the allowed pair of gains. Each
interval is marginal over gains. Compare a refined grid minus its own
base using Euler inversion and again on a parabolic contour. In
`hypotheses[].effects`, `contour` subtracts Euler from parabolic,
`interaction` is the change in this difference with refinement, and
`modal_interaction` is yz + base − y − z. Failed solves leave affected
contrasts unresolved. These are raw pulse changes at fixed settings.

每个假设固定其所选时钟。先合并三个阶跃项，再对同一对增益求极值，
各时刻的极值可以来自不同增益。分别用欧拉加速和抛物线围道反演，
各做细档减自身基准。`contour` 为抛物线减欧拉，`interaction`
为该差值随加密的变化，`modal_interaction` 为 yz + 基准 − y − z。
失败的相关差值保留未决。以下是固定设置下的原始读数变化。

First hypothesis (0.51), parabolic inversion, rounded µK.
第一假设（0.51），抛物线反演，显示值按 µK 舍入。

| change / 改动 | 10 ms | 55 ms | 100 ms |
| --- | ---: | ---: | ---: |
| modes y 64 → 80 | 5.18…5.72 | 39.60…43.77 | 15.45…17.08 |
| modes z 32 → 40 | 6.53…7.22 | 49.34…54.53 | 18.67…20.63 |
| Q2 x 16 → 24 | 1.74…1.92 | 3.11…3.43 | −0.123…−0.111 |
| Q2 y 40 → 60 | 6.08…6.72 | 44.45…49.13 | 17.42…19.25 |
| Q2 z 16 → 24 | 13.53…14.95 | 97.56…107.83 | 35.66…39.42 |
| wire 256 → 512 | 0.297…0.328 | −0.287…−0.260 | −0.061…−0.055 |

Across both hypotheses the observed contour discrepancies stay below
0.035 nK. Both inversions reuse each grid's transfer model. This check
cannot bound common errors in the model or spatial approximation.

两假设的围道差值绝对值均小于 0.035 nK。两种反演复用各网格的传递模型，
无法据此约束共同模型偏差和空间误差。

Compare the first retained fit after each recalibration. With 256 wire
cells and Q2 16 × 40 × 16 the extra radii for 64 × 32, 80 × 32,
64 × 40 and 80 × 40 modes are −17.490, −7.051, −5.102 and +6.556 µK.
Neither modal direction alone reproduces the positive radius. Increasing
only Q2 z to 24 reverses both endpoint decisions. The 64 × 32 and
80 × 40 mode fits give +2.344 and −19.284 µK. With 512 wire cells
these last two become +2.284 and −19.272 µK. All use 16 tangents.
Continuum separation remains unresolved.

比较各次重标定后的首项保留拟合。导线 256 单元、Q2 16 × 40 × 16 时，
模态数 64 × 32、80 × 32、64 × 40 和 80 × 40 的附加半径依次为
−17.490、−7.051、−5.102 和 +6.556 µK。单独增加任一方向均未达到正值。
仅把 Q2 的 z 向增至 24 单元，两端判定均反转。64 × 32 和 80 × 40 模态分别为
+2.344 和 −19.284 µK。导线 512 单元时后两者为 +2.284 和 −19.272 µK。
均用 16 条切线。连续体能否分离仍未决。

### Which predictions conflict? / 哪两种预测冲突？

```sh
python -Werror -m benchmarks.panel_calibration_grid "$d"/{a,ma,b,wb}.json --pair-controls > "$d/pairs.json"
python -Werror -m benchmarks.panel_calibration_grid "$d"/{a,ma,z256,z512}.json --pair-controls > "$d/pairs24.json"
```

In `readout.neighborhood.causal.pair_controls` compare the original eight
retained times. The four predictions are numbered 0, 1, 2, 3 in order
(0.51 modal, 0.51 Q2, 0.49 modal, 0.49 Q2). Each `pair_support` entry
identifies a left minus right reading and its nonzero rational dual weight
at a verified tangent optimum. Row indices refer to each filtered problem.
Keep all calibration and energy constraints. `same_grid` keeps comparisons
between hypotheses on each grid. `same_hypothesis` keeps comparisons
between grids within each hypothesis. `either` uses their union in one
fit. Only `all` requires one common pulse reading across all four predictions.

比较原八个保留时刻。预测 0、1、2、3 依次代表 0.51 模态、0.51 Q2、
0.49 模态、0.49 Q2。`pair_support` 标出一组切线最优解中左减右的读数对、
时刻和非零有理对偶权重。行号对应各自筛选后的问题。标定和能量约束
全部保留。`same_grid` 比较同网格不同假设，`same_hypothesis` 比较同假设
不同网格，`either` 在同一次拟合中用这两类行的并集。仅 `all` 要求四种预测
共用同一脉冲读数。

With 256 wire cells, 80 × 40 modes and Q2 16 × 40 × 16, the radius
changes from +6.556 µK for all pairs to −18.784 µK for their restricted
union. The full dual uses 2−1 at 10 and 55 ms and 0−3 at 100 ms.
With 64 × 32 modes and Q2 16 × 40 × 24, the corresponding change is
+2.344 to −17.839 µK, using 3−0 and 1−2 respectively. Each positive
result needs comparisons changing both hypothesis and grid. The relaxed
controls cannot establish compatibility of the full predictions.

导线 256 单元、80 × 40 模态、Q2 16 × 40 × 16，全部读数对的半径
+6.556 µK，限为上述两类并集后为 −18.784 µK。完整对偶在 10 和 55 ms
用 2−1，在 100 ms 用 0−3。64 × 32 模态、Q2 16 × 40 × 24 时，
对应半径从 +2.344 变为 −17.839 µK，读数对分别换为 3−0 和 1−2。
两处正值均依赖同时改变假设和网格的读数对。放宽后的结果无法证明
完整预测相容。

### Can one grid fit both hypotheses? / 同一网格能容纳两个假设吗？

Use the earlier `panel_contact_clock` files, one grid per line of output.
沿用前文的标定输入，输出每行一张网格。

```sh
python -Werror -m benchmarks.panel_single_grid --both "$d"/{a,ma,b,z256,wb,z512}.json > "$d/single.jsonl"
```

Refit each grid independently, using that grid throughout both calibration
and the 100 mW direct pulse. The two contact hypotheses share one exact
solid/bead/rejected split. Each has a fixed offset within ±500 µK,
compatible with a common offset check of radius 150 µK. It also has one
pair of gains in the recorded polygon. Keep the selected jumps at 9 and
8 ms, lags at 3.01 and 3.09 ms, and cutoffs at 50.009 and 49.991 ms.
Assume zero spill, no additional timing shifts and one exponential per
lag. With `--both` use identical parameters and readings for Euler and
parabolic inversions of each model. The two methods share each transfer
function.

每张网格独立拟合，同一网格贯穿标定与 100 mW 直接脉冲。两接触假设
共用精确的固体、珠体和拒收分流。各自偏置固定，限 ±500 µK，且须同时
符合半径 150 µK 的共同偏置检查。各用一对符合原限制的增益。跳变固定
在 9、8 ms，滞后时间常数为 3.01、3.09 ms，关断在 50.009、49.991 ms。
转移功率和额外时钟偏差为零，采用单指数滞后。`--both` 要求同一模型的
两种时间反演共用参数与读数，两种方法共用传递函数。

Minimize a single extra radius in K on **both** the four calibration
readings and all chosen pulse readings. The former stay centered on the
original synthetic observations. Each pulse center is free and must lie
within the adjusted radius of every prediction. This is equivalent to
bounding all ordered pair differences by twice that radius. Independently
fit the three times (10, 55 and 100 ms), the eight retained times and
all ten times. No specified 20 or 60 ms value enters the last fit.
For a nonpositive optimum, `readings` contains the midpoint of the
extreme predictions and every prediction in `models` order. Fractions
and errors are rational for the floating-point columns. The optimizer
suggests a basis in µK to separate near ties. The code verifies the
original primal and dual in K. A missing verified optimum stays unresolved.

同时对四个标定读数和所选脉冲读数最小化同一个附加半径，单位 K。
标定中心仍是原合成观测，每个脉冲中心可自由选择，须离每个预测不超过
调整后的半径。等价地，所有有序对差值须不超过两倍半径。分别拟合
10、55、100 ms，八个保留时刻以及十个时刻。末项也未指定 20、60 ms 的
观测值。最优值非正时，`readings` 给出最小和最大预测的中点以及按
`models` 排列的所有预测。分流和误差按浮点列值作有理数复核。
为区分接近的约束，优化器以 µK 建议基，再以 K 核实原问题及对偶。
未核实的最优值仍未决。

Synthetic optima in µK, using both inversions. The triple and retained
fits have the same optimum on each grid. Their witnesses use independently
fitted parameters across grids. On the 64 × 32 grid, for example, the
retained fit gives common rises of about 0.217434, 0.555848 and 0.167636 K
at the three times. The full fit excludes a common record only at these
fixed schedules and assumptions. No continuum error bound follows.

下表列出合成双反演的最优值（µK）。每张网格的三时刻和八时刻最优值相同。
各网格之间独立拟合参数。例如 64 × 32 模态的八时刻解在三个时刻的
共同温升约 0.217434、0.555848 和 0.167636 K。十时刻排除共同读数
仅限上述固定时序和假设，不能据此推断连续体误差界。

| grid 网格 | wire cells 导线单元 | triple, retained 三、八时刻 | full 十时刻 |
| --- | --- | ---: | ---: |
| modal 64 × 32 | distributed 分布式 | −0.899 | +9.197 |
| modal 80 × 40 | distributed 分布式 | −1.359 | +8.756 |
| Q2 16 × 40 × 16 | 256 | −0.912 | +9.188 |
| Q2 16 × 40 × 24 | 256 | −0.843 | +9.239 |
| Q2 16 × 40 × 16 | 512 | −0.929 | +9.172 |
| Q2 16 × 40 × 24 | 512 | −0.859 | +9.223 |

### Moving the pulse edges / 放开脉冲时序

```sh
python -Werror -m benchmarks.panel_clock_envelope "$d"/{a,ma,b,z256,wb,z512}.json > "$d/clocks.jsonl"
```

Start with the single-grid full fit on the primary contour. Let λ be the
verified nonnegative dual weights. In the weighted sum of the original
inequalities all variables cancel except the radius, with coefficient −1.
For a new timing, the same sum gives a lower bound on the required
radius. Add the weighted change of the left sides evaluated at the **new**
gains, and subtract weighted additive error allowances. Minimize that
change over allowed gains and timings independently per hypothesis.
Keep the signs across all times. Here the only pulse rows with positive
weight are hypothesis 1 minus 0 at 20 and 60 ms, and 0 minus 1 at 100 ms.
The calibration inequalities retain their weights.

先对单网格主反演方法取全十时刻拟合。以核实的非负对偶权重 λ 加权原约束，
变量抵消，只剩系数 −1 的附加半径。改变时序后，沿用相同权重，在原下界
上加上按**新**增益计算的左端加权变化，减去加权误差允许量，仍得半径下界。
分别对两假设的允许增益和时序最小化该变化。跨时刻保留符号。
本例有正权重的脉冲行仅为 20、60 ms 的假设 1 减 0 和 100 ms 的假设 0 减 1。
标定约束仍参与。

The pulse lag ranges over each calibrated value ±10 µs. The jump spans
7.5–10 ms, the cutoff spans 50 ms ±9 µs. Use the reported floating-point
endpoints. One set of three times and one gain pair applies throughout
each hypothesis. Check the gain polygon vertices at timing knots. Between
knots use multilinear interpolation. For the collocated unfiltered step
the slope lies in [0,M], M = 2000/41 K/s. A single exponential filter
with minimum time constant τ gives second derivative bounds M/τ in
time and 4M/τ in lag, as in `panel_hull.error`. With maximum gain g and
gain change d, subtract at most

```text
M/(8τ) × (8g Δlag² + d Δjump² + g Δcutoff²)
```

per unit absolute signed weight, using the largest cell widths. Each
linear interpolation remainder is bounded by its second derivative
ceiling times width squared over eight. The other interpolations use
convex weights. The three step coefficients have absolute sum at most
2g. Only the middle coefficient multiplies the jump term.

各自脉冲滞后为标定值 ±10 µs，增益跳变为 7.5–10 ms，关断为 50 ms ±9 µs，
按输出浮点端点计。每个假设在全部读数中共用一套时序和一对增益。
检查时间节点与增益多边形顶点，格内采用多线性插值。同位直接加热的未滤波
阶跃斜率在 [0,M]，M = 2000/41 K/s。单指数最短时间常数 τ 下，时间与滞后
的二阶导数绝对值界分别为 M/τ、4M/τ。各轴线性插值余项按二阶导数界乘最大
格宽平方再除八，其余轴为凸组合。增益上限 g、增益变化上限 d，三阶跃系数
绝对值和不超过 2g，仅中项涉及跳变时刻。每单位绝对权重扣除上式。

Default conditional budgets include ±50 ns per pulse sample, about
1.000075 µK per computed step and 0.090293 nK per calibration column.
Calibration clocks stay fixed. Relocation uses the earlier 3 ppm peak,
10 nJ, 9000 and 5510 W/m², 30 mW imbalance and two physical windows.
Use the longest duration bound from `panel_heater_spill` for every
reading. A sample shift costs at most g M times its magnitude, since
positive and negative groups each have total magnitude at most g.
All numerical error allowances are assumptions, including rounding.
`remaining_K` encloses the computed lower bound. A nonpositive lower
bound leaves separation unresolved.

默认脉冲采样偏差 ±50 ns，计算阶跃误差约 1.000075 µK，标定纯响应列误差
约 0.090293 nK。标定时钟固定。沿用前述 3 ppm 峰值、10 nJ、9000 和
5510 W/m²、30 mW 半区限额及双物理窗口的功率转移模型。各读数均采用
最长时段的能量外包。阶跃系数正负两组各自绝对值和不超过 g，采样偏差
最多按 g M 乘偏差绝对值扣除。数值误差预算均为假设，包含舍入。
`remaining_K` 包围算得的下界，下界非正时分离仍未决。

In file order the lower bounds are about +0.675, +0.234, +0.666,
+0.717, +0.650 and +0.701 µK. With `--lag-cells 1 --jump-cells 2`
instead of 2 and 8, the 80 × 40 result is −18.964 µK and unresolved.
The positive bounds apply separately on each grid, with the stated
single-lag and patch assumptions. They exclude shared readings at
20, 60 and 100 ms together with calibration. They cannot establish
continuum separation or distinguish the hypotheses on the earlier
10, 55 and 100 ms triple.

按文件顺序，下界约为 +0.675、+0.234、+0.666、+0.717、+0.650、
+0.701 µK。把默认的 2、8 格改为 `--lag-cells 1 --jump-cells 2`，
80 × 40 下界为 −18.964 µK，未决。正下界仅在各自网格、单滞后及上述斑块
假设下成立，标定与 20、60、100 ms 已可排除共同观测。无法由此证明连续体
分离，也无法区分前文 10、55、100 ms 的两个假设。

### Does a second lag admit a common record? / 双滞后可以容纳共同读数吗？

```sh
python -Werror -m benchmarks.panel_parallel_probe "$d"/{a,b,ma,z256}.json --both --spread-s .001 > "$d/parallel.jsonl"
python -Werror -m benchmarks.panel_parallel_probe "$d/a.json" --both --spread-s 9.8e-6 .002
python -Werror -m benchmarks.panel_parallel_probe "$d"/{a,b,ma,z256}.json --envelope-s 9.8e-6 > "$d/bound.jsonl"
```

Use two parallel exponential paths with equal weights and lags τ−d and
τ+d, preserving mean delay and DC gain. Each fit uses the same d for
both hypotheses, calibration and pulse. Both lags shift together in the
pulse. The first two commands rerun the fixed-clock fits, with zero
spill and simultaneous Euler and parabolic inversions. Average each
pure calibration column and each pulse coefficient before the fit.
The three selected times here are **20, 60 and 100 ms**. For a common
record inspect the exact rational readings and parameters in `full`.

两路等权并联，时间常数为 τ−d 和 τ+d，保持平均延迟和静态增益不变。
每次拟合的两假设、标定与脉冲均用同一半间距 d。脉冲时两路一起漂移。
前两条命令按固定时钟、零功率转移、双反演共用观测复算。先平均各纯标定列
和脉冲系数，再做拟合。此处三时刻取 **20、60、100 ms**。共同十时刻读数
和参数以有理数见 `full`。

With d = 1 ms all four grids separately admit a common ten-reading record.
For example the 64 × 32 model gives 0.389953462, 0.452239875 and
0.167801100 K at those three times, rounded. Calibration lags are 2 and
4 ms for hypothesis 0, 2.1 and 4.1 ms for hypothesis 1. At d = 2 ms
on this grid the triple still admits overlap (−34.338 µK) while the
full fit excludes it (+16.229 µK) at fixed schedules. At 9.8 µs the
fixed-clock optimum for both selections is +9.196 µK. These examples
do not locate a unique transition.

d = 1 ms 时，四张网格分别允许共同的十时刻读数。64 × 32 模态在三个
时刻约为 0.389953462、0.452239875、0.167801100 K，假设 0 的标定
时间常数为 2、4 ms，假设 1 为 2.1、4.1 ms。同一网格 d = 2 ms 时，
固定时钟的三时刻仍允许重叠（−34.338 µK），而十时刻排除重叠
（+16.229 µK）。9.8 µs 时两者的固定时钟最优值均为 +9.196 µK。
这些结果无法确定唯一转折点。

The last command keeps the previous continuous clock, error and spill
budgets, using 4 lag and 16 jump cells. It covers all d from zero to D.
For each pure calibration history with unfiltered slope bound L the
second derivative in d is bounded by 9L/(8(τ−D)), by averaging the
two lag derivatives. Debit the largest endpoint change and the chord
remainder 9LD²/(64(τ−D)). For the entire unfiltered pulse use the slope
ceiling g M and [the symmetric spread bound](mesh.md#uncertain-separation-of-the-two-paths--双路径间距不确定性).
Apply each debit with the original dual weights. Assumed column errors
must cover both endpoints. This calculation uses only the primary
inverse on each grid.

末条命令沿用前节连续时钟、误差和功率转移预算，滞后与跳变分别划分
4 和 16 格，覆盖零至 D 的全部半间距。对未滤波斜率界为 L 的纯标定历程，
两路径的二阶导数取平均，关于 d 的二阶导数界为 9L/(8(τ−D))。
扣除最大端点变化及弦插值余项 9LD²/(64(τ−D))。整段未滤波脉冲斜率界
取 g M，使用[对称半间距界](mesh.md#uncertain-separation-of-the-two-paths--双路径间距不确定性)。
两种代价均按原对偶权重扣除。标定列的假设误差须覆盖两端点。
此计算仅用各网格的主反演。

| grid / 网格 | d = 1 ms, full optimum / 十时刻最优值 (µK) | D = 9.8 µs, lower bound / 条件下界 (µK) |
| --- | ---: | ---: |
| modal 64 × 32 | −2.057 | +0.976 |
| Q2 16 × 40 × 16, wire 256 | −2.065 | +0.968 |
| modal 80 × 40 | −2.495 | +0.536 |
| Q2 16 × 40 × 24, wire 256 | −2.014 | +1.019 |

These synthetic controls do not identify an actual probe's path spacing,
cover arbitrary response kernels or bound continuum error.
合成对照未确定实物探头的半间距，未覆盖任意响应核，也未约束连续体误差。

### Unequal weights at fixed mean delay / 固定平均延迟下的不等权

```sh
python -Werror -m benchmarks.panel_parallel_probe "$d/a.json" --both --spread-s .001 \
  --fast-weight .25 .5 .75 .375 .625 > "$d/weights.jsonl"
```

For a fast fraction w use time constants τ−2(1−w)d and τ+2wd, with
weights w and 1−w. The separation is 2d and the first moment remains
τ. Changing w therefore changes **both** time constants. Both must stay
positive across the lag drift interval. The same w applies to both
hypotheses, all calibration columns, both inversions and all ten sample
times. The solver combines the represented coefficients with rational
weights before refitting the shared heater split, offsets and gains.
Each line is a separate fit at the stated w and fixed clock settings.
The equal-weight envelope above does not apply to this sweep.

快路权重 w、慢路权重 1−w，时间常数分别为 τ−2(1−w)d、τ+2wd。
两路间距保持 2d，一阶矩保持 τ，改变权重时两路时间常数都变。
整个漂移区间要求两者均为正。两假设、标定各列、双反演和十个时刻共用
一个 w。用有理权重混合浮点计算的系数后，重拟合共同分流、零偏和增益。
每行是固定时钟下对应权重的一次独立拟合。上节等权外包不适用于这组扫描。

In the first three 64 × 32 modal fits the triple and the ten samples
give the same extra radii, +7.837, −2.057 and −7.201 µK respectively.
The first and third pairs have the same variance of path time constants
(0.75 ms²) yet only the third admits a common record. These synthetic
controls do not locate a boundary or measure the probe.

64 × 32 模态前三组的三时刻与十时刻附加半径一致，依次约为
+7.837、−2.057、−7.201 µK。第一、三组的时间常数方差均为
0.75 ms²，其中仅第三组允许共同读数。没有据此定位边界或实测探头。

### Every fast fraction at small spacings / 小间距下的全部权重

```sh
for n in 1 4; do
  python -Werror -m benchmarks.panel_weight_box "$d/a.json" --max-spread-s 9.8e-6 --cells "$n"
done
```

Use the preceding mean-preserving lags for **all** w in [0,1] and d in
[0,D]. Start with the continuous clock calculation (4 lag and 16 jump
cells, primary inversion). For the two offsets H from mean lag τ we have
E H = 0, E|H| = 4w(1−w)d ≤ D and E H² = 4w(1−w)d² ≤ D². Apply the
[lag derivative bound](mesh.md#uncertain-separation-of-the-two-paths--双路径间距不确定性)
to the whole pulse or each calibration column. Taylor expansion cancels
the first derivative. With slope ceiling L, the mixture changes a reading
by at most L min(D, 9D²/(16(τ−2D))). Use the shortest mean over drift
for the pulse. Require τ > 2D.

对全部 w∈[0,1] 和 d∈[0,D]，采用前节保持平均延迟的两路模型。
基线是连续时钟外包，滞后、跳变分别用 4、16 格，仅用主反演。两路相对
平均时间常数 τ 的偏差 H 均值为零，绝对一阶矩至多 D，二阶矩至多 D²。
对整段脉冲或单列标定用滞后二阶导数界，一阶项相消，读数变化至多
L min(D, 9D²/(16(τ−2D)))，L 为斜率上界。脉冲取漂移后最短平均延迟。
要求 τ > 2D。

For calibration also interpolate each path on n equal cells on **each**
side of τ, over τ ± 2D. With spacing h = 2D/n, allow chord error
9Lh²/(64(τ−2D)) plus L times the largest knot rounding error in seconds.
The assumed column error must hold at every evaluated knot. Interpolation
preserves mean lag. For any two paths the occupied knots span at most
2D + 2h. A distribution on these knots with fixed mass and mean is a
convex combination of distributions supported on at most two knots
(two equality constraints). Thus check the center and all pairs of
offsets −ih, jh with i+j ≤ n+2, weighted j/(i+j), i/(i+j).
Take the smaller of this bound and the Taylor bound before charging the
original dual weights. Neither bound assumes monotone response in lag.

标定另取 τ±2D，两侧各分 n 格，格宽 h = 2D/n。弦插值误差按
9Lh²/(64(τ−2D)) 加 L 乘最大节点时间舍入误差。各节点都要满足原标定列
数值误差假设。插值保留均值，非零权重节点跨度至多 2D+2h。分布有总量
和均值两条等式，极点至多占两个节点。因此除中心外，只需检查偏移
−ih、jh 且 i+j ≤ n+2 的节点对，权重分别为 j/(i+j)、i/(i+j)。
与泰勒界取小后按原对偶权重扣除。无需假定响应随滞后单调。

On the 64 × 32 grid n = 1 gives −1.017 µK, unresolved. At n = 4
the weighted calibration and pulse costs are 0.242 and 0.519 µK,
leaving +1.437 µK. This conditionally excludes a common record for the
synthetic box on this grid. It gives no measured range for either time
constant and no continuum error estimate.

64 × 32 网格上 n = 1 给出 −1.017 µK，未决。n = 4 时标定与脉冲
加权代价分别为 0.242 和 0.519 µK，余 +1.437 µK。在此网格和合成假设下
整个参数区间可排除共同读数。没有测得时间常数范围，也没有连续体误差界。

### One record across grids / 跨网格共用一组读数

```sh
python -Werror -m benchmarks.panel_parallel_probe "$d"/{a,ma}.json --shared --both --fast-weight .75
```

Compare `individual` in file order with `joint`. The latter imposes all
calibration and pulse rows simultaneously. One heater split applies
throughout. Each hypothesis retains its own offset and two gains,
shared over grids and inversion methods. Each pulse time has a single
reading across both hypotheses and all grids. In a joint witness the
order of predictions and calibration errors is that of `models`;
`grid_index` starts at zero. A missing fit does not certify separation.

按文件顺序查看 `individual` 的分网格拟合，再对照 `joint` 同时满足全部
标定与补测约束的结果。各组共用一个加热功率分配，每个假设各有一个
零偏及两个增益，跨网格和反演方法共用。每个时刻的读数也在所有网格
和两假设间共用。联合解中预测及标定误差按 `models` 排列，`grid_index`
自零开始。缺少已核实的最优解时仍未决。

At half spacing 1 ms and fast weight 0.75, the two modal grids separately
give −7.201 and −7.639 µK. Their joint optimum is **+6.847 µK**. The
pulse rows of one verified dual use 20, 60 and 100 ms, each comparing a
prediction on 80 × 40 with one on 64 × 32. Thus the individual synthetic
witnesses fail to transfer under the same fixed clocks and zero spill.
This conflict between discrete models leaves the continuum unresolved.

半间距 1 ms、快路权重 0.75 时，两张模态网格各自得到 −7.201 和
−7.639 µK，联合最优值却为 **+6.847 µK**。一份已核实的对偶解中，
脉冲约束用 20、60 和 100 ms，每项均比较 80 × 40 与 64 × 32 上的预测。
在同样的固定时钟及零功率转移假设下，不存在可跨网格共用的合成解。
离散模型间的冲突仍无法判定连续体结论。

### Independent step at the probe input / 探头输入端的独立阶跃

```sh
python -Werror -m benchmarks.panel_probe_step --error-K 1e-8 1e-6 1e-4
python -Werror -m benchmarks.panel_probe_step --error-K 1e-6 |
  python -c 'import json,sys; print(json.dumps(json.load(sys.stdin)["input"]))' > "$d/step.json"
python -Werror -m benchmarks.panel_probe_step --file "$d/step.json"
```

Supply `samples_K` with at least five instantaneous readings from a
uniform positive temperature step **at the filter input**, first sample
at the trigger, exact period `period_s`, independent absolute error
radius `error_K` per sample including rounding. Start in equilibrium.
An unknown constant offset and common positive gain are allowed.
Panel heating, delay before the first sample and finite exposure would
change the model. Applying this directly to the panel pulse is invalid.

输入 `samples_K` 至少五个瞬时读数，来自**滤波器输入端**的均匀正温度阶跃。
初始平衡，触发时取首点，严格等间隔 `period_s` 秒，每点误差半径
`error_K` 包含舍入。允许未知常数零偏和共同正增益。板上加热、首点延迟、
有限曝光都会改变模型，不能直接套用前文板上脉冲。

For poles x < y in (0,1), each exp(−period/τ), successive increments are
A(1−x)xⁿ + B(1−y)yⁿ with positive amplitudes. Use the first four increments
to solve the second-order recurrence for pole sum and product, then
recover w = A/(A+B). A zero determinant includes a single active path.
Later increments test the recurrence without refitting. Calculations use
45-digit mpmath intervals on the represented inputs. Enclosures are
necessary conditions only. Residuals containing zero do not prove a joint
fit. An incompatible later reading rejects the record even if early
parameter ranges are reported.

两极点 x < y 均为 exp(−周期/时间常数)，相邻读数差为
A(1−x)xⁿ + B(1−y)yⁿ。前四个差分的二阶递推给出极点和、积，再由正振幅
求 w = A/(A+B)。单路有效时行列式为零。其后各差分只检验递推，不再拟合。
输入浮点值用 45 位 mpmath 区间运算，只给必要条件。残差含零不保证有联合解。
后续点冲突时，即使输出了前段参数范围，也要排除整条记录。

The synthetic 1 K step uses 2.5 and 4.5 ms, w = 0.75 and 3 ms sampling.
At 1 µK error, the fast fraction lies within [0.717, 0.784] and half
spacing within [0.947, 1.052] ms. At 100 µK the pole calculation remains
unresolved. No instrument record was used.

合成 1 K 阶跃取 2.5 和 4.5 ms、w = 0.75、采样周期 3 ms。
误差 1 µK 下快路权重落在 [0.717, 0.784]，半间距落在 [0.947, 1.052] ms。
100 µK 时极点求解仍未决。未用实测。

### Test candidate lags despite unresolved poles / 极点未决时检验候选时间常数

```sh
python -Werror -m benchmarks.panel_step_box
for w in .25 .75; do
  python -Werror -m benchmarks.panel_step_box --spread-s .001 .001 --fast-weight "$w" "$w"
done
```

Use the independent step above at 100 µK error, or `--file` with the
same input format. Each mean delay is tested separately. Enclose both
exponentials over the specified half-spacing and fraction intervals.
For fixed path times the fast fraction increases the normalized step.
Let each step value lie in [lᵢ,uᵢ], with sample yᵢ, error e and one
positive final amplitude A. A common baseline requires

    yⱼ − e − A uⱼ ≤ yᵢ + e − A lᵢ  for every i,j.

Intersect these constraints on A with rational arithmetic after expanding
the interval endpoints to binary floats. An empty intersection excludes
the box. Swapping l and u gives a sufficient test. A `witness` baseline
and amplitude cover every shape in the box. Otherwise a nonempty outer
range alone leaves the result unresolved. Compare the first five points
and the separate joint refit to all samples.

沿用独立阶跃，误差 100 µK，也可用同格式 `--file`。按平均延迟分别检验。
对半间距和快路权重区间外包两路指数。固定时间常数时快路权重越大，
归一化阶跃越高。上式 [lᵢ,uᵢ] 为该阶跃范围，yᵢ 为读数，e 为误差，
A 为共同正幅值。存在共同基线要求所有成对约束同时成立。区间端点
向外扩成二进制浮点数后用有理数求交，空集排除整个区间。交换 l、u
给出充分条件，`witness` 中的基线、幅值覆盖全部响应。仅外包非空
仍未决。分别查看前五点与全部样点的重新拟合。

For both 3 and 3.1 ms means this synthetic step excludes d ≤ 9.8 µs
for every w. At d = 1 ms, w = 0.25 fails for both means. For w = 0.75
only 3 ms admits a witness. The step error therefore leaves pole recovery
unresolved while still excluding specific hypotheses. This additional
input was absent from the earlier panel experiments.

合成阶跃对 3、3.1 ms 两个平均延迟都排除了所有权重下 d ≤ 9.8 µs 的
组合。d = 1 ms 时，w = 0.25 在两种平均延迟下均冲突，w = 0.75 仅
3 ms 有可行解。极点恢复未决仍可排除具体候选。此前板上实验没有这项额外输入。

### Cover a larger spacing range / 扩大半间距范围

```sh
python -Werror -m benchmarks.panel_step_cover --levels 6 > "$d/cover.jsonl"
```

Use the same independent synthetic step at 100 µK error. Start from
d ∈ [0, 1.4 ms] and w ∈ [0,1]. At each depth bisect both dimensions of
every unresolved rectangle, sharing the same boundary between siblings.
Stop early on an exclusion or a uniform witness. Read `retained` for
all remaining rectangles. The two coordinate intervals in `outer` can
contain excluded combinations. Specify `--file` as above to change the
input. Subdivision cost can grow fourfold per level.

At 3.1 ms mean delay the last 128 rectangles are excluded at depth 6.
At 3 ms, 387 unresolved rectangles remain within d ∈ [0.7, 1.4] ms and
w ∈ [0.390625, 0.921875]. None has a uniform witness. The preceding
point witness at (1 ms, 0.75) lies within this cover. The spacing limit
leaves longer separations unexamined.

同一独立合成阶跃，误差 100 µK。从 d ∈ [0, 1.4 ms]、w ∈ [0,1] 出发。
对未决矩形每层沿两轴各二分，子区间共用边界。若已排除或有覆盖整格
的见证则提前停止。`retained` 为余下各格，`outer` 的两坐标范围可能
含已排除的组合。可按上节用 `--file` 更换输入。成本每层可能增至四倍。

平均延迟 3.1 ms 时第六层排除最后 128 格。3 ms 时还剩 387 个未决格，
位于 d ∈ [0.7, 1.4] ms 和 w ∈ [0.390625, 0.921875] 内。没有整格见证，
前文 (1 ms, 0.75) 的点见证在此覆盖内。更大半间距未经检查。

### Delayed rectangular exposures / 延迟和矩形曝光

```sh
python -Werror -m benchmarks.panel_probe_window
python -Werror -m benchmarks.panel_probe_window --delay-s .001 .001 --width-s .002 .002
python -Werror -m benchmarks.panel_probe_window --delay-s 0 .001 --width-s 0 .002
```

Interpret the same independent step readings with uncertain first start
D ≥ 0 and uniform exposure duration T ≥ 0, both in seconds. Use the same
D and T at every tick of the exact clock. At lag τ, each exponential
tail acquires the factor

    R(τ) = exp(−D/τ) (1−exp(−T/τ)) τ/T

with the continuous limit at T = 0. The two poles are unchanged. For
the apparent fast weight q inferred from successive differences the
physical weight is 1/(1 + (1/q−1) R(fast)/R(slow)). This ratio of
factors decreases with D. As T increases it averages a decreasing
exponential over a longer interval, weighted by the positive slow
tail. It also increases with the fast lag and decreases with the slow
lag. Bound the ratio at common timing endpoints. Unknown baseline
and gain can absorb the change in total tail amplitude.

同一独立阶跃记录，首窗延迟 D 和均匀曝光宽度 T 均非负，以秒为单位，
各点共用，时钟周期精确。各指数尾项乘以上式 R，T = 0 取连续极限。
两个极点不变。差分所得表观快路权重为 q，实际权重为
1/(1 + (1/q−1) R(快)/R(慢))。因子比随 D 递减，也随 T 递减，
因为它以正的慢路尾项为权，对递减指数函数取平均。该比值随快路
时间常数递增，随慢路时间常数递减。用共同计时端点约束比值。
未知零位和增益可以吸收总尾项振幅的变化。

For the same 10 nK synthetic error, immediate snapshots imply a weight
near 0.750 and a mean lag near 3.000 ms. A 1 ms delay and 2 ms exposure
give 0.8075–0.8082 and 2.883–2.886 ms. Allowing all intermediate timing
pairs gives a necessary weight range within [0.7496, 0.8082]. These
are alternative interpretations of one record. The result excludes
pre-trigger windows, clock jitter and varying exposure widths. Use
`--file` for the same JSON format as the independent step above.

合成误差 10 nK，同一记录若即时采样，权重约 0.750，平均滞后约
3.000 ms；若延迟 1 ms、曝光 2 ms，分别落在 0.8075–0.8082 和
2.883–2.886 ms。包含中间所有计时组合的必要权重范围在
[0.7496, 0.8082] 内。未覆盖触发前开始、时钟抖动和逐点变窗。
`--file` 沿用独立阶跃输入格式。

### Variable windows crossing the step / 跨阶跃变窗

```sh
for t in 0 .0001 .0002; do
  python -Werror -m benchmarks.panel_variable_windows --start-radius-s "$t"
done
```

The new synthetic input uses the same path constants and weights but
seven different windows. Its first exposure spans −0.5 to +0.5 ms.
For `--file` supply `samples_K`, `error_K` and one `windows_s` entry
per sample, each [[earliest start, latest start], [shortest, longest]]
in seconds from the step for starts, seconds for durations. A zero
duration is instantaneous. The option expands start intervals on both
sides. Starts and durations can vary independently, without a common
clock or a nonoverlap constraint.

新合成输入保留原时间常数和权重，改用七个不同窗口，首窗从 −0.5 到
+0.5 ms。用 `--file` 提供 `samples_K`、`error_K` 和逐点 `windows_s`，
每项为 [[最早起点, 最晚起点], [最短时长, 最长时长]]，起点相对阶跃，
单位均为秒。时长零为瞬时读数。选项将起点范围向两侧扩大。
各起点和时长独立可变，未施加共同钟差或不重叠条件。

Integrate only the positive ages and divide by the full exposure
duration. The normalized step average at start s and width h increases
with both s and h, by averaging at ages s+hU for uniform U in [0,1].
Use outward response ranges to exclude candidates or verify a uniform
witness as above. Also test a shared amplitude and baseline against
inward response intervals. Each rational `adjustable_witness` target
is attainable by continuity along the diagonal of its window rectangle.
These witnesses require separate timing choices. Missing such a witness
leaves the test unresolved unless the outer problem excludes the fit.

只对触发后的响应积分，除以完整窗宽。均匀 U∈[0,1] 下对 s+hU 处响应
求平均，可知平均值随起点 s 和时长 h 非减。沿用外包范围排除或检验
整域见证。另用向内缩的响应区间检验共同幅值和基线。沿时间矩形
对角线响应连续，`adjustable_witness` 的各个有理数目标均可达到，
但需分别选择计时。未找到此见证且外包不能排除时保留未决。

At 100 µK reading error, 1 ms half spacing and 0.75 fast weight,
100 µs start uncertainty excludes the 3.1 ms candidate. At 200 µs
both 3 and 3.1 ms admit adjustable witnesses. This does not establish
a transition threshold or compatibility under a common trigger shift.

读数误差 100 µK、半间距 1 ms、快路权重 0.75，起点误差 100 µs 时
排除 3.1 ms；200 µs 时 3 和 3.1 ms 均存在调窗见证。未确定临界值，
也未证明共用触发偏差时可行。

### One shift for seven windows / 七窗共用一个偏移

```sh
python -Werror -m benchmarks.panel_shared_start --levels 16
python -Werror -m benchmarks.panel_shared_start --mean-s .0031 --levels 0
```

Use fixed nominal windows as in the preceding example. Add a single
common shift in [−200,200] µs. Set `--shifts-s` for another range.
At each bisection round the shifted starts outward. Independent start
ranges enclose all common shifts in that interval. An exclusion applies
throughout. A uniform baseline and amplitude also apply throughout.
A solution requiring independent start adjustments cannot be carried
over. At the depth limit, check each endpoint and midpoint separately.
A point witness proves existence without resolving its whole interval.

沿用前例的固定标称窗口，加一个共同偏移，默认 [−200,200] µs。
用 `--shifts-s` 改范围。每次二分后起点向外舍入。独立起点范围
覆盖该段所有共同偏移，所以排除和整段统一见证都可沿用。需要独立
调窗的解不能直接沿用。到最大深度时另查端点和中点。点见证只证明
存在，不能确定整段。

For the 3.1 ms mean, no subdivision leaves the question open. Bisecting
once excludes both halves, despite the independent adjustable witness.
For 3 ms, after 16 levels all surviving shifts lie between −3.321 and
+3.345 µs. The union of intervals with uniform witnesses includes
[−3.302,+3.326] µs. Different intervals can use different calibrations.
Six boundary cells remain unresolved. These are synthetic fixed-path
comparisons with no rate drift.

3.1 ms 均值在零层未决，一次二分即排除两半，尽管独立调窗时可行。
3 ms 均值细分到 16 层，余下偏移全在 [−3.321,+3.345] µs 内。
具有整段统一见证的区间并集覆盖 [−3.302,+3.326] µs，各段可用不同
标定。边界六格仍未决。合成对照固定路径，未考虑速率漂移。

### Installed step calibration / 安装版阶跃标定

After installation run from any directory. Use a request file in place
of `-` or call `os_physics.probe_step.solve(request)` in Python. The
dedicated module leaves the archived analysis registry unchanged.
安装后可从任意目录执行。可用请求文件路径代替 `-`，也可在 Python
中调用 `os_physics.probe_step.solve(request)`。独立入口保留原归档分析清单。

```sh
python -m os_physics.probe_step --list
python -m os_physics.probe_step - <<'JSON'
{
  "operation": "infer",
  "record": {
    "samples_K": [300, 300.6457500613077, 300.866062250504, 300.9456733873554,
                  300.9764568269075, 300.9892224375307, 300.99486115092157],
    "period_s": 0.003,
    "error_K": 0.000001
  }
}
JSON
```

Each request contains an `operation`, a `record` and an optional
`options` object. For the first four calls use the equal-period record
above. For the last two replace `period_s` with `windows_s` as in the
variable-window example. Options below are JSON examples. Error and
timing assumptions remain those of the corresponding study above.

每个请求包含操作名、观测记录和可选的参数对象。前四项用上述等周期
记录，后两项用变窗例中的 `windows_s` 替换 `period_s`。下表为参数示例。
误差和时序假设与上文对应算例一致。

| operation | options | Result / 结果 |
| --- | --- | --- |
| `infer` | `{}` | Poles and holdout / 极点与留出 |
| `infer_window` | `{"delay_s":[0,0.001],"width_s":[0,0.002]}` | Common exposure correction / 统一曝光修正 |
| `fit_paths` | `{"mean_s":0.003,"spread_s":[0,0.00001],"weight":[0,1]}` | One parameter box / 一个参数区间 |
| `cover_paths` | `{"mean_s":0.003,"spread_s":[0,0.0014],"weight":[0,1],"levels":4}` | Subdivide spacing and weight / 细分半间距和权重 |
| `fit_windows` | `{"mean_s":0.003,"spread_s":0.001,"weight":0.75}` | Independent windows / 独立调窗 |
| `cover_shift` | `{"mean_s":0.003,"spread_s":0.001,"weight":0.75,"shifts":[-0.0002,0.0002],"levels":10}` | One common shift in seconds / 共同偏移，秒 |

Malformed input exits with status 2. An unresolved or incompatible
physical fit returns JSON normally. Check these fields before using
any parameter ranges. The input above is synthetic.
输入格式错误退出码为 2。物理未决或不相容仍正常输出 JSON，
采用范围前须检查相应字段。上例为合成输入。

### Clock rate and exposure duration / 时钟速率与曝光时长

```sh
python -Werror -m benchmarks.panel_shared_start --mean-s .0031 --rates .99 1.01 --levels 12
python -Werror -m benchmarks.panel_shared_start --mean-s .0031 --rates .96 1.04 --levels 12
python -Werror -m benchmarks.panel_shared_start --mean-s .0031 --rates 1.0328125 1.0328125 --shifts-s .00001875 .00001875
```

For installed `cover_shift` add `"rates":[0.96,1.04]` to options. The
default [1,1] preserves nominal seconds. A shared positive rate r scales
both nominal start t and duration h. Physical start is rt + shift, duration
rh. Scaling both lags by r at zero shift leaves every response unchanged.
The interval search bisects either shift or rate, choosing the larger
upper bound on time displacement. A negative start reverses its rate
endpoints. The outer test relaxes rate and shift correlations. Point
checks preserve them. Uniform witnesses now center the baseline at
fixed amplitude to reduce sensitivity to floating conversion. Exact
rational strings still take precedence over rounded displays.

安装版 `cover_shift` 的 options 可加 `"rates":[0.96,1.04]`，默认 [1,1]。
正速率 r 同时作用于标称起点 t 和时长 h，实际起点为 rt 加偏移，
时长为 rh。偏移为零时，若两路时间常数也按 r 缩放，响应完全不变。
每层按时间位移上界较大的一维二分，负起点须反向取速率端点。
外包放宽速率与偏移耦合，点检保留共同计时。统一见证现在对固定幅值
取可行基线区间中点以减少浮点转换影响，复算仍以有理数字符串为准。

For the same 100 µK synthetic seven-window experiment and ±200 µs
shift, rates in [0.99,1.01] exclude the 3.1 ms candidate. Expanding to
[0.96,1.04] admits a witness near r = 1.0328125 and shift = 18.75 µs.
The half spacing stays fixed at 1 ms. The broad rate assumptions are
sensitivity controls. No hardware clock drift was measured.

同一合成七窗、100 µK 误差、±200 µs 偏移，速率 [0.99,1.01] 时
排除 3.1 ms，放宽到 [0.96,1.04] 则在速率约 1.0328125、偏移
18.75 µs 时出现见证。半间距仍为 1 ms。宽速率范围仅用于灵敏度对照，
没有测量硬件漂移。

### Independent ramp timing / 独立升温时基

For `fit_windows` and `cover_shift`, supply optional `rise_s` in physical
seconds. The uniform source rises linearly from equilibrium to its final
value over that duration, then stays there. Zero preserves the ideal step.
A ramp is a uniform average of delayed steps. With x=max(t,0), the first
two primitives of a single path's normalized step are
F=x+τ expm1(−x/τ) and G=x²/2−τF. Difference F over the rise for point
readings. For exposures take both rise and window differences of G and
divide by both durations. The response remains monotone, so the existing
window extrema and common offset/amplitude checks apply. The affine clock
acts on observation windows only.

可在上述两种调用的 options 内指定物理秒数 rise_s，默认零保留阶跃。
均匀输入从平衡态线性升至终值并保持，等价于对延迟阶跃取均值。
点读数用上式 F 在升温段的差商，曝光再用 G 对升温时长和窗宽取双重
差商。仍为单调响应，可沿用窗端点和共用基线、幅值检验。仿射时钟
只作用于观测窗。

```sh
python -m benchmarks.panel_ramp_clock | python -m os_physics.probe_step
python -m benchmarks.panel_ramp_clock --scale 1.04 | python -m os_physics.probe_step
python -m benchmarks.panel_ramp_clock --scale 1.04 --rise-s .00208 | python -m os_physics.probe_step
python -m benchmarks.panel_ramp_clock --rise-s 0 | python -m os_physics.probe_step
```

Adaptive quadrature generates seven synthetic exposures at 2.5/4.5 ms,
fast weight .75, 2 ms rise, zero shift, 100 µK tolerance. The true case
has a witness. Scaling both lags and clock by 1.04 is excluded at fixed
rise but feasible if rise also scales. An ideal step with original lags
is excluded. These checks do not establish uniqueness or panel accuracy.

独立自适应积分生成七个合成窗口，快慢时间常数 2.5/4.5 ms，
快权重 .75，升温 2 ms，零时移，容差 100 µK。原参数有可行解。
两时间常数和时钟同时乘 1.04 在固定升温时间下被排除，若升温时间
也同比放大则可行。原时间常数配瞬时阶跃被排除。尚不能确定唯一性
或板上准确度。

### Unequal starting states / 不同初态

`initial_fractions` in the same two operations defaults to [0,0].
Supply fast then slow fractions c in [0,1] of the common fitted rise
above the fitted baseline. Hold each path at its starting indication
before zero. At zero release it and let it track the specified input.
Add c exp(−max(t,0)/τ) to the normalized zero-state response before
averaging. The sum may dip within the window parameter box. Enclose
the rising term and decaying term separately. Only the range between
two attained corner values is used for independent adjustable windows,
by continuity. Common clock witnesses still require uniform feasibility.

同两个入口可用 initial_fractions 给出快慢两路初态，各为共用拟合
幅值的 0 至 1 倍，叠加在拟合基线上，默认均为零。零时刻前保持初态，
之后按对应时间常数衰减并叠加零初态响应。总和可能在窗参数区间内部
下探，故分开外包升温与衰减。独立可调窗口只用两角点之间由连续性
保证可达的区间，共同时钟仍需验证整格或同一点。

```sh
python -m benchmarks.panel_ramp_clock --preload | python -m os_physics.probe_step
python -m benchmarks.panel_ramp_clock --preload --reset | python -m os_physics.probe_step
```

Synthetic initial fractions .4 and .1 admit a witness. Assuming zero
on the same data is excluded. Fractions are prescribed, not inferred.
合成初态 .4 和 .1 可行，强制清零被排除。初态由调用者指定，未辨识。

### Cooling after a calibration pulse / 标定脉冲后降温

Supply `pulse_s` to either window operation to start falling at that
physical time after the trigger. It must be positive and at least as
long as `rise_s`. The fall has the same duration as the rise. Omission
keeps the final input constant. The delayed rise is subtracted from the
original response without restarting either path. For uncertain windows
the increasing and decreasing terms are enclosed separately.

两个窗口入口都可用 pulse_s 指定触发至开始下降的物理秒数，须为正且
不短于上升段。下降与上升等时，省略则输入保持终值。从原响应减去延迟
升温项，不重置探头。窗口不确定时分别外包递增与递减部分。

```sh
python -m benchmarks.probe_trapezoid | python -m os_physics.probe_step
python -m benchmarks.probe_trapezoid --off-s .016 | python -m os_physics.probe_step
```

An independent synthetic ODE integrates two paths and their weighted
reading. At fixed clock the first five windows admit both 15.5 and 16 ms
fall starts. All seven admit the true 15.5 ms and exclude 16 ms with
100 µK allowance. This checks a prescribed input, without heat diffusion.

独立合成常微分方程推进两路并积分加权读数。固定时钟下前五窗对
15.5、16 ms 两个下降起点均可行，七窗在 100 µK 容差下保留真实的
15.5 ms 并排除 16 ms。输入已指定，未计热扩散。

### A clock shared by several runs / 多次标定共用时钟

```sh
python -m benchmarks.probe_joint_clock | python -m os_physics.probe_step
python -m benchmarks.probe_joint_clock --offset-s .00005 | python -m os_physics.probe_step
```

In `cover_shift`, each element of `options.companions` has its own
`record` and optional `rise_s`, `pulse_s` and `initial_fractions`.
Omitted companion settings take their normal defaults. All runs use
the primary path constants, weight, rate and shift. Gains and baselines
are independent. A single excluded run eliminates a clock box. A shared
witness needs every run at the same point or throughout the same box.
Read `runs` in primary then companion order. Unresolved boxes may remain.

The synthetic rise and pulse have different amplitudes and baselines.
Both admit zero shift in the first command. Moving only the pulse labels
50 µs earlier still allows separate shifts 0 and +50 µs, yet excludes
all shared shifts within ±100 µs at unit rate. This checks calibration
compatibility conditional on the specified paths and inputs.

cover_shift 的 options.companions 各项含独立 record，可选升温时间、
脉冲时长和初态。省略项按默认值。多次标定共用两路时间常数、权重、
时钟速率和偏移，幅值及基线各自独立。任一次排除即可排除整格。
见证须在同一点或整格对所有记录成立，runs 先主记录再按附加顺序，
仍可有未决格。合成升温与脉冲零点和幅值不同。第一例零偏移可行。
仅将脉冲标签提前 50 µs 后，分开可取 0 和 +50 µs，共同偏移在单位
速率、±100 µs 内全部排除。结论只对指定路径和输入成立。

### Independent lag intervals / 两路独立时间常数区间

```sh
python -m benchmarks.probe_lag_box | python -m os_physics.probe_step
python -m benchmarks.probe_lag_box --fast 1.01 1.02 | python -m os_physics.probe_step
python -m benchmarks.probe_lag_box --slow 1.01 1.02 | python -m os_physics.probe_step
python -m benchmarks.probe_lag_box --slow .99 1.01 | python -m os_physics.probe_step
```

In either window operation, `lag_scales` gives two positive multiplier
intervals for the nominal fast and slow constants, in that order. Keep
path identities and weights even if the constants cross. For each step
the slower response is lower. Averaging over the rise and exposure
preserves that order. Apply this to each component before subtracting
delayed or initial-state terms. Enclosures relax shared parameters.
A uniform witness works for the full lag box, even at a clock point.
Only clock coordinates are subdivided.

At zero shift and unit clock rate, both nominal constants (2.5 and
4.5 ms) can vary by ±10 ppm with one fit per run throughout. Increasing
either by 1–2% while keeping the other within ±10 ppm is excluded.
A ±1% slow interval is unresolved even though it includes the good box.
Synthetic only, conditional on the 0.75 fast weight and prescribed inputs.

两个窗口入口都支持 lag_scales，按标称快慢顺序传两个正倍率区间。
即使时间常数交叉也保留原路径和权重。阶跃响应随时间常数增大而降低，
对升温段和曝光取平均保持此序，先分项包围再减延迟及初态项，外包放宽
共用参数。即使时钟为单点，统一见证仍需在整个时间常数矩形上成立。
只细分时钟坐标。合成零偏移、单位速率、快权重 .75 下，2.5 和 4.5 ms
各 ±10 ppm 时每次标定都有同一组参数覆盖全格。其一增加 1–2%，另一
保持 ±10 ppm 时排除。慢路 ±1% 虽包含可行小格，整格仍未决。

### Partition lag uncertainty / 细分时间常数

```sh
python -m benchmarks.probe_lag_cover | python -m os_physics.probe_step
```

`cover_lags` accepts the same options as `cover_shift`, requiring
`lag_scales` and adding `lag_levels` (default 6). Split the largest
relative width among splittable axes and retain all leaves. Each
feasible leaf contains one shared clock witness for its whole rectangle.
Different leaves may need different clocks and fits. Exclusion requires
every clock box to fail. The depth limits for clocks and lags are
independent and their costs can multiply.

In the ±1% slow, ±10 ppm fast case above the result has eight excluded,
four feasible and four unresolved leaves. The feasible leaves cover
approximately 0.9990625–1.0009375 in slow scale. The unresolved strips
extend to about 0.9984375 and 1.0015625. Inspect the actual stored endpoints
for boundary questions. There is no assumed probability on these boxes.

cover_lags 沿用 cover_shift 参数，须提供 lag_scales，另有 lag_levels
默认六层。按可分方向中相对宽度最大者切分并保留全部终格。每个可行格
给出覆盖该矩形的共同时钟见证，格间允许不同的时钟及拟合结果。排除
要求所有时钟格均失败。时钟与时间常数深度分别控制，成本可相乘。
上例八格排除、四格可行、四格未决。慢路倍率约 0.9990625–1.0009375
有可行覆盖，未决带外缘约 0.9984375、1.0015625。边界以输出值为准，
未赋概率。

### Transfer to a thin heated layer / 迁移至薄层热脉冲

```sh
python -Werror -m benchmarks.probe_lag_transfer --axial 2048 --transverse 192
```

Carry every retained lag rectangle above into the continuous linear-flux
[strip problem](panel_layer_strip.md). Both source and detector occupy
the outer 156.25 µm. Assign the outer half 75% spatial sensitivity.
Separately the fast path has 75% temporal weight. Assume unchanged lags,
equilibrium initial indications, the same fixed clock, unit gain and
zero excess baseline. Average 90–110 ms across switch-off at 100 ms.

Enclose each modal step before subtracting the delayed step. Each step
decreases with lag, so group amplitudes by sign and reverse the endpoints
for negative terms. Add the absolute series tail once because the
normalized filtered pulse stays in [0,1]. The nominal mean is 0.47726649 K
with 0.222 µK truncation allowance. Including all retained boxes gives
about 0.47726396–0.47726903 K. Here even the verified boxes alone have
the same outer hull. Wide boxes can dominate because the turn-on and
turn-off extrema use different lags. Neither endpoint is claimed attained.
Floating roundoff, remaining calibration assumptions and model mismatch
are outside these numerical bounds.

将上例全部未排除格传入连续线性载荷的条带算例。源和探头都在外侧
156.25 µm 层内，外半层空间权重 75%，另有快路时间权重 75%。假定
时间常数保持、起始平衡、固定时钟、单位增益、零超温基线。100 ms
关断，90–110 ms 曝光。各模态按符号分组，分别包围开启和延迟关断的
阶跃再相减。归一化脉冲响应在 [0,1] 内，截断尾项只加一次。标称温升
0.47726649 K，截断半径约 0.222 µK。未排除格外包约 0.47726396 至
0.47726903 K，此例仅取可行格外包也相同。开关项分别取极值可能放宽，
不能断言端点可达。未包浮点舍入、其他标定假设或模型失配。

### One lag over both edges / 开关共用一个时间常数

```sh
python -Werror -m benchmarks.probe_lag_transfer --axial 4096 --transverse 256
```

For x=log τ the exponential lag kernel has second derivative equal
to itself times z²−3z+1, z=age/τ. Its integral is zero and its absolute
integral is at most 6 by the first two moments of a unit exponential.
Subtracting 1/2 from each normalized modal pulse in [0,1] therefore
bounds the absolute curvature by 3, also after exposure averaging.
For each path use the two complete pulse endpoint readings with
linear interpolation error ≤3 Σ|amplitude| (Δx)²/8. Intersect with
the separate-edge bounds, then add the series tail once.

With the same calibration rectangles, the separate-edge width is
4.798 µK and the shared-lag width is 1.102 µK including the 0.0851 µK
tail radius. Keeping only feasible boxes gives 0.764 µK width, which
would discard unresolved cases. There is no rounding guarantee.

以时间常数对数为变量，指数核二阶导为该核乘 z²−3z+1，z 为时间除以
时间常数。积分为零，绝对积分由单位指数分布前两阶矩限至 6。
归一化模态脉冲减去 1/2 后幅值至多 1/2，故曝光曲率绝对值至多 3。
每条路径用完整脉冲两端读数和上述线性插值余项，和分开计算开关的界
取交，再加一次级数尾界。同一批标定格的宽度从 4.798 收至 1.102 µK，
含 0.0851 µK 截断半径。仅保留可行格得 0.764 µK 会丢失未决情形。
未保证浮点舍入。

### How much outer sensitivity changes the decision? / 外半层权重多少会改变判定？

```sh
python -Werror -m benchmarks.probe_depth_choice --axial 2048 --transverse 192
```

At the illustrative 0.4772665 K limit, keep the same calibration leaf for
both spatial endpoints. A strictly separated inner interval [a,b] and
outer interval [c,d] give an increasing affine mixture. Bracket the
crossing by intersecting [0,1] with [(limit−b)/(d−b),(limit−a)/(c−a)]
using rational arithmetic on the computed endpoints. All retained leaves
straddle the limit between the two pure halves. Their crossing hull is
about 0.7499436–0.7500577. At 0.75 this check alone cannot decide.

A zero-width lag control at 256×64 initially caused inconsistent bounds
because neighbouring floats reversed the expected component ordering.
The calculation now takes the hull of both computed endpoints per
component and reports any such reversals, including nominal calculations,
in `endpoint_order_reversals`. This does not certify floating accuracy.

示例门槛 0.4772665 K。内、外半层在同一标定格内计算，若两区间严格
分离，混合读数随外层权重线性上升。以计算端点为有理数按上式夹住
交点。全部未排除格均在两纯半层之间跨越门槛，交点外包约
0.7499436–0.7500577。仅凭该界不能判定 0.75。256×64 的定值滞后
对照曾因相邻浮点端点顺序颠倒而报不一致，现逐项取两个端点外包并
报告逆序（含标称计算）。没有浮点精度保证。

### Two feasible outcomes at the same depth / 同一深度的两个可行结论

```sh
python -Werror -m benchmarks.probe_depth_witness
```

Fix both spatial and temporal fast-side weights at .75 (outer half
for depth), clock rate one and shift zero. Verify both calibration
records again at each parameter point with independent fitted gains
and baselines. Keep the 2.5 ms fast path fixed. Integrate the modal
pulse independently with exponential primitives and 4096×256 counts.
The spatial model and its tail estimate are shared.

| Slow path 慢路 ms | Rise 温升 K | Margin above 0.4772665 K 余量 µK |
|---:|---:|---:|
| 4.49578125 | .47726674908 | +.24908 |
| 4.50421875 | .47726624225 | −.25775 |

Each truncation radius is 0.08510 µK or less. Both signs survive.
With 64×16 neither is resolved. This demonstrates a conditional
ambiguity on synthetic data. No allowance for floating point or
model discrepancy. No transfer of measured rod parameters.

外半层权重与快路权重各 .75，单位速率、零偏移。固定快路 2.5 ms，
分别在两个参数点重新核实两次标定，幅值与基线按次独立拟合。
用指数原函数独立积分模态脉冲，共用空间模型和尾界。4096×256
计数下各截断半径不超过 0.08510 µK，两侧符号保留。64×16 时
均未决。为条件性合成歧义，未包浮点或模型误差，未迁移实测杆参数。

### A further calibration window / 追加一个标定窗口

```sh
python -Werror -m benchmarks.probe_supplement --run 0
python -Werror -m benchmarks.probe_supplement --run 1
python -Werror -m benchmarks.probe_supplement --run 1 --error .00008
```

Compare the same two slow lags. Preserve each candidate's unknown
positive amplitude A and baseline B across the original seven readings
and a further exposure on the same calibration record. For each normalized
response interval [a,b] and observation y ± e impose Aa+B ≤ y+e and
Ab+B ≥ y−e. Enumerate intersections of the rational half planes. Project
all feasible vertices through the further window. The reported gap
subtracts twice the new measurement allowance from the distance between
the two outer bands. Only a positive gap certifies separation.

Use a 250 µs window at 63 starts from −1 to 30 ms every .5 ms. In the
synthetic rise (run 0) even the best sampled bands overlap before new
measurement error. In the pulse (run 1), the best sampled start is
18 ms. The predicted bands are about 296.144177–296.144211 K and
296.144373–296.144407 K. The original ±100 µK leaves a negative gap
of −37.125 µK. A further reading at ±80 µK gives +2.875 µK, conditional
on the same gain, baseline and exact timing. This separates only the
specified pair. No continuous optimum or real sensor performance claim.

对同一对慢路参数，追加窗沿用该次标定七个读数的未知正幅值 A 和
基线 B。按上式建立有理半平面，枚举可行顶点投影至新窗。带间距再减
两倍新增误差，只有正值能确认可分。窗宽 250 µs，起点从 −1 至 30 ms
每 .5 ms 一档，共 63 档。合成升温即使不计新误差，最佳采样档仍重叠。
脉冲最佳档为 18 ms，原 ±100 µK 余量 −37.125 µK，新窗若达 ±80 µK
则为 +2.875 µK。只分离指定两点，假设同增益、同基线、精确计时，
未证连续最优或实际测量能力。

### Unrecorded jitter of the extra reading / 新窗未记录抖动

```sh
python -Werror -m benchmarks.probe_extra_jitter
python -Werror -m benchmarks.probe_extra_jitter --jitter 3.5e-9 3.6e-9 3.62e-9 3.63e-9 3.7e-9
```

Keep all seven original pulse times fixed. Only the further 18 ms start
has an unknown displacement, which may differ between explanations.
Use the outer calibration polygon and enclose the entire added start
range for exclusion. For ambiguity reverse the shape bounds to form
a sufficient inner polygon. At a tested start each vertex permits the
reading interval [Ab+B−e,Aa+B+e]. Interpolate the extreme witnesses
by convexity to produce a common reading for both slow lags.
Rational strings retain each full fit. Without either proof return
unresolved. The witness search samples a few starts only.

只让新增 18 ms 窗的起点未知，两种解释可采用不同实际起点。排除时
用外多边形包住整个起点范围。构造歧义时反置响应端点得到充分可行的
内多边形，按上式求各顶点允许的读数区间，再利用凸性插值还原两套
拟合和同一追加读数。有理数字符串保留精确见证。见证只试少数起点，
不能证明分离也未找到歧义时保留未决。

With ±80 µK on the extra reading, the separate component bounds in #1358
give +0.05175 µK gap at ±3.5 ns, unresolved at ±3.6 ns and a common
reading at ±3.7 ns. At ±5 ns the shared reading is about 296.144291946 K.
Replaying the rational parameters verifies all eight readings in both
explanations. These are synthetic timing assumptions.

新窗 ±80 µK 时，#1358 的分项外包在 ±3.5 ns 仍留 +0.05175 µK，±3.6 ns
未决，±3.7 ns 已有共同读数。±5 ns 时共同读数约 296.144291946 K，
有理参数复核两套解释各八个读数。计时假设均为合成。

After the fall ends, the nonnegative states only decay. If the earliest
possible start is at or beyond that boundary, the shortest earliest
window maximizes the mean and the longest latest one minimizes it.
Use the complete endpoint responses. With the same ±80 µK synthetic
allowance the gap stays positive at ±3.62 ns (about 0.488 nK). At
±3.63 ns the two fits admit a common reading. These figures concern
the specified pair, clock and pulse only.

下降结束后非负状态只会衰减。若最早起点已到该时刻，最早最短窗均值
最大，最晚最长窗最小，按完整响应取端点。相同合成 ±80 µK 下，
±3.62 ns 仍有约 0.488 nK 正余量，±3.63 ns 两组已有共同读数。
只适用于指定参数对、时钟和脉冲。

### Shared affine time for the extra reading / 追加窗与两次标定共钟

```sh
python -Werror -m benchmarks.probe_common_extra --shift-s 2e-9 --shift-cells 8
python -Werror -m benchmarks.probe_common_extra --shift-s 3e-9
python -Werror -m benchmarks.probe_common_extra --rate-ppm .2
python -Werror -m benchmarks.probe_common_extra --gain-ppm 1 --zero-K 5e-7
```

In each explanation apply one affine clock to the seven rise and seven
pulse observations and the further pulse window above. Scale durations
by the rate as well. Each run has its own fitted positive amplitude A
and baseline B. Allow a change g in relative amplitude and z in baseline
for the last window only, giving A(1+g)f+B+z before ±80 µK error.
Use calibration polygons on each continuous clock box for outer bounds.
A positive gap separates the specified slow-lag pair. Overlap alone
is unresolved. At sampled clocks use inner polygons and interpolate
in (A,B,Ag,z) to obtain two fits and a common additional reading.
The JSON fractions permit replay against both ends of every shape interval.

At ±2 ns offset alone one box is unresolved. Eight equal boxes separate
by 48.8 nK. ±3 ns alone or ±.2 ppm rate alone allows a common reading.
With exact timing ±1 ppm amplitude drift alone still separates, but
adding ±.5 µK baseline drift permits ambiguity. These are synthetic
budgets on just two lag hypotheses.

每套解释中两次七窗标定与追加窗共用仿射时钟，窗宽也乘速率。两次各自
拟合正幅值和基线，仅追加窗可按上式改变幅值和零点。连续时钟格用外
多边形包络，正间距才确认可分。离散时钟点用内多边形，在 (A,B,Ag,z)
中插值得两套有理参数与共同读数。仅 ±2 ns 偏移时整格未决，八等分后
正余量约 48.8 nK。单独 ±3 ns 或 ±.2 ppm 速率均有歧义。精确计时
仅 ±1 ppm 幅值变化可分，再加 ±.5 µK 零点变化则有歧义。仅合成两点。

### Equal thermal and sensor rates / 热模态与探头重合

The independent pulse primitive in `benchmarks.probe_depth_witness`
now also covers equal rates. For slow and fast rates s,f set d=f−s.
The integrated unit step is
t+(1/s+1/f)expm1(−st)+(s/f)exp(−st)(1−exp(−dt))/d.
Use t for the last quotient when d=0. A separate 50-digit augmented
matrix exponential checks the 90–110 ms mean on both sides and at
equality. The two 4096×256 margins above are unchanged at shown precision.
The spatial tail allowance still excludes arithmetic roundoff.

独立脉冲积分把两个暂态提出共同慢指数，重合时末项比值取 t。
以 50 位增广矩阵指数核对两侧及重合点的 90–110 ms 均值。
上文两档余量在给出位数内不变，空间截断界仍不含舍入。

### Two continuous path bands / 双路径连续参数带

```sh
python -Werror -m benchmarks.probe_common_extra --fast-ppm .01 --slow-ppm .01 --shift-s 1e-9 --rate-ppm .02 --gain-ppm .1 --zero-K 1e-8
python -Werror -m benchmarks.probe_common_extra --fast-ppm .01 --slow-ppm .01 --shift-s 4e-9
python -Werror -m benchmarks.probe_common_extra --fast-ppm .01 --slow-ppm .01 --rate-ppm .05 --rate-cells 2
```

Expand each scale by the given absolute ppm of unit scale, rounded
outward. Both path scales may vary independently within each hypothesis.
Cover the Cartesian product of offset and rate cells. The first command
leaves about 549 nK between the two outer reading intervals. Separation
is conditional on calibration feasibility. The second admits a common
reading with fixed parameters per hypothesis satisfying both extremes
of every response interval, hence the whole corresponding lag box.
The last gives about 2.015 µK separation. Only these two neighborhoods
are compared. Overlap without witnesses remains unresolved.

两条时间常数的倍率分别按单位倍率的指定 ppm 向外扩张，时钟偏移和
速率同时分格。第一条两组外包读数相隔约 549 nK，可分性以标定可行
为前提。第二条存在共同读数，每套参数都通过所属矩形的区间两端检查，
覆盖整格。第三条间距约 2.015 µK。仅比较这两个邻域，无见证的重叠
保持未决。

### Same clock on the thin layer / 薄层沿用同一时钟

```sh
python -Werror -m benchmarks.probe_common_pulse
python -Werror -m benchmarks.probe_common_pulse --shift-s 0 --rate-ppm .3
```

Take both whole lag boxes at ±.01 ppm per path and the common extra
reading from the preceding construction. Apply each witness clock to
both ends of the nominal 90–110 ms detector exposure. The heat pulse
still ends at physical time 100 ms. Compare **physical filtered rises**
with unit gain and zero baseline, without reusing fitted calibration
amplitudes as thermal loads. Integrate the two-stage primitive at the
shifted endpoints and enclose each continuous path using the log-lag
curvature bound above. Retain the spatial tail, about 85.1 nK at
4096×256. This uses the same spatial series as the unshifted test.

The ±4 ns witnesses give [.477266674, .477266845] and
[.477266146, .477266317] K rounded outward for display. The ±.3 ppm
rate witnesses also give opposite signs relative to .4772665 K.
No allowance here for rounding, clock changes after calibration or
additional target sensor errors. Both are synthetic ambiguities.

沿用整个双路径参数矩形和追加窗共读数见证，将同一时钟作用于薄层
曝光的起止时刻，热脉冲仍在物理时刻 100 ms 截止。比较单位增益、
零基线的物理滤波温升。按移动窗积分，对数时间常数曲率界覆盖整格，
保留同一空间级数尾界。±4 ns 两套结果如上，±.3 ppm 速率两套结果
也分别跨在 .4772665 K 两侧。均为合成歧义，未计舍入、标定后时钟
变化与额外测量误差。

### A residual thermal mode / 残留初温模态

```sh
python -Werror -m benchmarks.probe_common_pulse --initial-K 2.5e-7
python -Werror -m benchmarks.probe_common_pulse --initial-K 4e-7
python -Werror -m benchmarks.probe_common_pulse --initial-K=-4e-7
```

Change only the target shot. Add a transversely uniform initial
temperature A sin(πx/(2L)) relative to the original fixed reference.
The detector paths start matched to the detector's weighted spatial
average. This is an absolute comparison to the original baseline,
without re-zeroing at pulse onset. The mode decays at 0.1(π/2)² per
second. Its filtered average increases with lag for A positive because
the exponential filter samples earlier, warmer history, extended by
the initial value before time zero. Evaluate both lag endpoints and
reverse the contribution bounds for negative A.

The exposure retains about 0.97629 K per kelvin of A. At +250 nK the
second box straddles the limit at the stated truncation. At +400 nK
both boxes are above, at −400 nK both below. These are synthetic
perturbations of a single mode. Other profiles, detector mismatch
at startup and actual precision remain untested.

只改目标脉冲的初场，在原固定基准上叠加横向均匀的第一轴向模态。
两条探头路径均从空间加权初值出发，不在开脉冲时重新校零。正幅时
滞后越大，保留越多较早的高温，故可用时间常数端点控制。每开尔文
模态幅度在曝光中保留约 0.97629 K。+250 nK 时第二格未决，±400 nK
分别使两格同在上侧、同在下侧。仅限单个合成模态。

### Independent thin-layer integration / 薄层独立空间积分

```sh
for n in 24 48 96; do python -Werror -m benchmarks.probe_pulse_images --order "$n"; done
python -Werror -m benchmarks.probe_common_pulse
```

Keep the synthetic shared calibration and both clocks, take each lag
box centre, and set initial rise to zero. Recompute the propagation
without thermal modes. In units of the side length, the Gaussian
standard deviation at age t is √(0.2t). Fold the lateral ramp about
both insulated edges, integrating each slope change over the strip
with a Gaussian second primitive. Along depth, reflect the uniform
1/64 source through the heated face. Integrate over depths 1/64
and 1/128 with equal weights. The factor 2 K/s from the flux gradient
divided by side length and volumetric capacity cancels those halves.
The distant fixed face is omitted (nearest missing image at least
2−2/64 away). Use three slope changes per side by default.

Integrate over square root of age by Gauss–Legendre quadrature,
splitting at shutter and delayed pulse ends. The lagged step primitive
at positive u is u + τ expm1(−u/τ). At order 96 the rises are
0.477266760015 and 0.477266232064 K, both inside the modal intervals
and on opposite sides of 0.4772665 K. The order 48 to 96 change is
below 0.1 pK here. This checks centres only. The change does not bound
quadrature, omitted images, input uncertainty or roundoff.

保留共同标定与两组时钟，各取滞后盒中心，初始温升为零。面内按绝热边界
反射线性坡面，每侧默认保留三个斜率跳点。深度方向把均匀薄层关于受热面
镜像，忽略远端定温面，等权平均全层、外半层。沿扩散时长平方根分段高斯
求积。96 阶两值均落入模态区间，分处门槛两侧。48 到 96 阶变化小于
0.1 pK，仅独立数值核对中心，未认证积分、镜像、输入或舍入误差。

### Bound the independent integral / 独立积分的误差项

```sh
python -Werror -m benchmarks.probe_pulse_bounds --order 8
python -Werror -m benchmarks.probe_pulse_bounds --order 16
```

For the same zero-start synthetic boxes, use age directly. The source
magnitude is at most 64 K/s. Dropping the first picosecond costs at
most 64 pK. At positive ages split at the two interior shutter knots.
On a panel centred at c use complex radius r = min(c/2, τ). Extend
the source evenly across insulated edges and oddly across the sink.
The absolute integral of the 2D complex Gaussian at age z is
|z|/Re(z) ≤ 2/√3 on this disk. Each nonzero shutter primitive continues
analytically on that piece with modulus at most end + τ(2+e), since
its real argument at the centre is nonnegative. Multiply by three
and divide by shutter duration for the shutter factor. For the resulting
integrand bound M and half width h, ρ=h/r ≤ 1/3. Taylor remainder
after degree 2n−1 is ≤ Mρ^(2n)/(1−ρ). The positive Gauss rule integrates
the polynomial exactly. Charge the remainder to both integral and rule,
a factor 4h.

At real nodes the omitted axial copies require displacement ≥2−2/64.
The lateral continuation differs after displacement ≥3 by at most
twice absolute displacement. Apply the two-sided Gaussian tail and
tail first moment at maximum variance, respectively, to the separable
factors. Charge them using total positive weights and shutter ≤1.
The complete temperature rise is bounded by 64 × 0.1 K. The normalized
exponential lag density has log-lag derivative of absolute integral 2/e
(integrate |u−1| exp(−u)). This covers each path to both box endpoints
and all intermediate lags, at the fixed witness clocks.

Order 8 leaves the comparison unresolved. At 16, integration and image
allowances total under 0.065 nK, lag variation under 47.11 nK. Relative
to 0.4772665 K, the intervals are approximately [213,307] and
[−315,−221] nK. These analytic allowances exclude floating arithmetic,
clock changes, nonzero initial fields and physical input errors.

同一合成零初场，舍弃首皮秒代价至多 64 pK。沿扩散时长分段，对完整
镜像核用复圆盘内高斯绝对积分和泰勒余项，同时计积分及正权求积误差。
实节点另按高斯尾概率和尾一阶矩计遗漏镜像。利用指数滞后核对数参数
导数的绝对积分 2/e，把中心扩到整个盒，时钟固定。8 阶未决，16 阶
积分与镜像项小于 0.065 nK，滞后项小于 47.11 nK，两盒仍异号。
不含浮点、改钟、初场或实物误差。
