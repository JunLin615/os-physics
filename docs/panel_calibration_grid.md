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
