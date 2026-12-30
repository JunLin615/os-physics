# Strip depth at fixed physical thickness / 固定物理厚度的测温条带

```sh
export OPENBLAS_NUM_THREADS=1
for n in 16 32 64; do
  python -m benchmarks.panel_layer_strip --nx "$n" --cells "$((n/16))"
done
python -m benchmarks.panel_layer_strip --emit | os-physics - --fields grid_probes/strip
```

The synthetic 10 mm cube starts at 300 K. Clamp x=0, insulate the other
faces except for a signed flux 2e6(y−0.005) W/m² at x=L (y in m).
Read y/L=0.55–0.95 across all z at 10, 55 and 100 ms during heating.
Each uniform outer layer of thickness fL multiplies axial mode j by
sinc((j+½)f), normalized with π. Use the odd cosine coefficients for
the smooth lateral ramp. Bound each omitted axial sinc by
1/(πf(j+½)), then integrate the convex inverse power over midpoint
cells. Bound the lateral remainder by the absolute steady surface sum.
Radii cover series truncation only.

合成算例采用 10 mm 立方体，初温和 x=0 恒温均为 300 K。其余面绝热，
仅在 x=L 加面热流 2e6(y−0.005) W/m²，y 以米计。条带覆盖 y/L 的
0.55–0.95 和整个 z，加热中取 10、55、100 ms。对每层厚度 fL，
轴向半整数模态乘归一化 sinc((j+½)f)。横向用线性载荷的奇次余弦系数。
轴向尾项各 sinc 用 1/(πf(j+½)) 控制，再将凸函数按中点积分放大。
横向用稳态表面绝对和控制。半径只含级数截断。

At 100 ms the surface rise is 0.556193 K. Averaging the sensor over
625 µm gives 0.418576 K. Spreading the source too gives 0.384473 K.
With 20 lateral steps the box series gives 0.384056 ± 0.000303 K.
Grid rises of 0.414151, 0.391955 and 0.386249 K approach this interval.
All three exceed the series enclosure. Holding cells=1 instead changes both
physical layers as the mesh changes. No sensor inertia or calibration data.

100 ms 表面温升为 0.556193 K。仅探头铺至 625 µm 得 0.418576 K，
热源也铺开后为 0.384473 K。横向改为 20 级阶梯，盒级数为
0.384056 ± 0.000303 K。网格值 0.414151、0.391955、0.386249 K
逐渐接近该区间，三次均高于级数区间。若始终只占一格，两层实际厚度
均随网格改变。未计探头惯性，无实测标定。

## Depth sensitivity / 深度响应

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in 16 64; do
  for w in .5 .75; do
    python -m benchmarks.panel_depth_weight --nx 64 128 256 --ny 20 40 --modes 1024 --denominator "$d" --outer "$w"
  done
done
```

Fix source and probe depth L/d. Give the outer half sensitivity w
and the inner half 1−w, each uniform within its zone. Combine the full
box and the outer half-box with coefficients 2(1−w) and 2w−1. For
½≤w≤1 the same convex combination bounds the radii. A single cell
through the layer gives identical grid readings for both boxes.

固定热源和探头厚度 L/d。外半层权重 w，内半层 1−w，各自均匀。
以 2(1−w)、2w−1 组合整层和外半层读数。½≤w≤1 时同一凸组合也能
控制截断半径。一格覆盖全层时两探头在分格解中读数完全相同。

At 55 ms on 256×20 cells with d=16, raising w from ½ to ¾ changes
grid minus smooth from +1.877 to −4.939 µK. On 256×40 cells both
are positive (+73.484, +69.568 µK). With d=64 even w=½ gives
+566.256 and +659.395 µK. Smooth-series radii here are below
0.086 µK. Compare load and grid terms separately. Only the former
uses both series radii. No bound on grid integration or floating point.

55 ms 时，d=16、256×20 格，w 从 ½ 增至 ¾，网格减光滑级数从
+1.877 变为 −4.939 µK。256×40 格则同为正（+73.484、+69.568 µK）。
d=64 时即使 w=½ 也有 +566.256 和 +659.395 µK。光滑级数半径小于
0.086 µK。应分别看载荷差和网格差，前者需合计两种级数半径。
不含网格推进和浮点误差。

## Across switch-off / 跨关断窗

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in 16 64; do
  for s in 1 4 16; do
    python -Werror -m benchmarks.panel_layer_pulse --denominator "$d" --steps "$s" --outer 0 1
  done
done
python -m benchmarks.panel_layer_pulse --nx 16 --denominator 16 --emit | os-physics - --fields grid_probes/half/grid_modal/windows
```

Heat for 100 ms, then coast for 100 ms. Average the indicated temperature
over 90–110 ms with 10 ms lag and 300.001 K initial indication. Use the
same outer weight w throughout. For w below ½ the half-box coefficient
is negative. Take absolute coefficients for radii. The error is affine
in w and the radius convex, so endpoint intervals cover all weights.
Each endpoint error gives [centre, radius] in µK. Ranges give [low, high].

加热 100 ms 再停 100 ms。示值初温 300.001 K、滞后 10 ms，平均
90–110 ms。始终共用外半层权重 w。w 小于 ½ 时半层系数为负，半径用
系数绝对值。误差关于 w 仿射、半径凸，端点区间的包络覆盖整个范围。
端点误差为 [中心, 半径]，范围为 [下限, 上限]，单位 µK。

For the smooth ramp use the 4096×256 cutoff above and integrate each
thermal step filtered at rate b=100/s. For thermal rate a the step
gain is 1−(b exp(−at)−a exp(−bt))/(b−a). Subtract a delayed step.
The pulse and the positive normalized filter give a gain in [0,1],
preserving the steady truncation bounds. The fixed spectrum avoids
coincident rates. Add the decaying initial indication separately.
The 384×384 staircase series gives the load change from smooth.
Grid error compares the full discrete spectrum to that series.
Sampling compares lagged interpolation of sparse exponential saves to
the discrete spectrum. Spatial and total errors compare the latter
spectrum and interpolation directly to smooth, cancelling the common
staircase uncertainty. Radii exclude arithmetic and solver errors.

光滑斜坡按上文截到 4096×256，热模态阶跃增益按上式积分，再减去
延迟阶跃。固定谱避开重根。脉冲与归一化正滤波核给出 [0,1] 增益，
仍可用稳态截断界，初始示值衰减另加。load 为 384×384 阶梯级数减
光滑级数，grid 为分格全谱减阶梯级数，sampling 为稀疏指数保存值
插值再滤波减分格全谱。spatial 与 total 分别用全谱和插值直接减
光滑级数，消去共用阶梯级数误差。半径不含浮点和求解误差。

| Depth µm / 厚度 | Total µK, one step per phase / 每段一步 | 4 | 16 |
|---|---:|---:|---:|
|625|[−12172,−8820]|[375,424]|[349,448]|
|156.25|[−13565,−13431]|[6155,7491]|[3480,3965]|

Synthetic 128×20 grid, w in [0,1]. At 625 µm, changing 4 to 16 steps
adds 71.264 µK for the inner half and subtracts 73.701 µK for the
outer half. A weight near 0.492 hides this change even though both
totals exceed 375 µK there. No asymptotic rate follows.

合成 128×20 格，w 在 [0,1]。625 µm 时从四步到十六步，内半层增加
71.264 µK，外半层减少 73.701 µK。约 0.492 的权重能掩盖该变化，
此处两项总差仍均超过 375 µK。不能据此推断渐近阶。

## Common sensitivity on four grids / 四网格共用响应

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.panel_layer_null --nx 256 512 --ny 20 40 --tolerance-uK 1
```

For the same synthetic window and 625 µm depth, independently
diagonalize the two cell-centred tridiagonal operators. The
dimensionless x diagonal starts at 3 at the half-cell bath and
ends at 1. The insulated y diagonal starts and ends at 1. Interior
diagonals are 2, neighbours −1. Sum the tensor rates, project the
two half probes by overlap length, and use the indicated window
formula above. For saves reuse the engine's linear-trace thermometer.
Arrays of two readings list inner then outer. Smooth arrays list
whole then outer, as used for truncation. A common weight must
satisfy |(1−w)Δinner+wΔouter|≤1 µK on every grid, with Δ the change
from 4 to 16 steps per phase. Intersect the intervals in [0,1].
An empty intersection gives null. This numerical check has no
outward rounding or solver error allowance.

同一合成窗口，厚度 625 µm。独立对角化两个格心三对角算子。
无量纲 x 对角在恒温半格端为 3、另一端为 1，绝热 y 两端为 1。
内部对角为 2，相邻项 −1。两向衰减率相加，按重叠长度投影两个半层，
用上文示值公式。保存点间沿用本仓线性历程测温。两项读数顺序为内、
外；光滑参照与截断半径按整层、外层排列。Δ 取每段十六步减四步，
在 [0,1] 内对所有网格求上式交集，空集输出 null。未包入求解和舍入误差。

The common interval is approximately [0.522753,0.524045].
At its midpoint 0.523399 the four changes have magnitude below
0.90 µK. Yet four-step interpolation exceeds the continuous grid
reading by 76–80 µK. Errors relative to smooth are +60.13, +155.94,
−25.07 and +70.71 µK in 256×20, 256×40, 512×20 and 512×40 order.
Smooth truncation radii are below 0.082 µK. The sign changes even
at fixed probe sensitivity. This check compares only two save counts.

交集约 [0.522753,0.524045]。中点 0.523399 处，四网格变化绝对值均
低于 0.90 µK。四步插值仍超过分格连续时间读数 76–80 µK。相对光滑
参照的差按 256×20、256×40、512×20、512×40 顺序为 +60.13、+155.94、
−25.07、+70.71 µK，光滑截断半径低于 0.082 µK。固定探头响应仍会
换号。仅比较两档保存点数。

## Bound the sampling term directly / 直接限制采样项

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.panel_layer_bound --steps 4 16 64 128 256 --outer .52275 .52405 --parts 32
python -Werror -m benchmarks.panel_layer_bound --steps 4 --outer .52275 .52405 --parts 256
python -Werror -m benchmarks.panel_layer_bound --steps 256 --outer .52275 .52405 --parts 32 --denominator 64
```

For each discrete mode of rate a, the thermal trace on a save
interval of length h is a constant plus a signed multiple of
exp(−at), with t measured from the left save. The exponential is
convex. Its chord minus its value has mean
1+(½+1/z)expm1(−z), z=ah. On a subdivision add the mean of the
linear difference between original and local chords to the scaled
local gap. Thus parts refines the bound with no additional saves.

每个分格热模态在长度 h 的保存段上为常数加有符号系数乘 exp(−at)，
t 从段首计。指数函数凸，弦减原函数的均值如上式，z=ah。分段后，
局部弦差按段首指数缩放，再加原弦与局部弦之差的均值，后者为线性
函数。parts 只收紧界，不增加保存点。

The lagged mean weights an input at s by the integral of the causal
exponential kernel over the window divided by its width. This weight
increases until opening, then decreases to zero at closing. Multiply
the nonnegative gap area by its minimum and maximum on each subdivision,
restore the sign and scale of the mode, and sum. The same two endpoint
weights cover the sensitivity interval by linearity. These are
exact-arithmetic estimates on the synthetic grid with ideal saves.
Spatial, solver and floating-point errors are excluded.

滞后均值对时刻 s 输入的权重为因果指数核在窗口上的积分除以窗宽，
随 s 增至开窗时刻再下降，关窗后为零。用各子段权重最小、最大值乘
非负弦差面积，再恢复模态符号与幅值并求和。由线性，用两个端点覆盖
整个灵敏度区间。只针对合成网格精确保存值，按精确算术推导，不含
空间、求解和舍入误差。

On the 256×20 grid over w in [0.52275,0.52405], four steps and
32 parts give [−30.79,192.91] µK. With 256 parts the same four
steps give [65.04,93.17] µK. With 32 parts and 16, 64, 128, 256
steps the respective intervals in µK are [75.73,80.59], [6.33,6.42],
[1.68,1.71], [0.44,0.45]. At 156.25 µm even 256 steps give
[7.38,7.40] µK. These bounds concern interpolation minus the exact
grid indication. No assumption about successive step ratios is needed.

256×20 格，w 在 [0.52275,0.52405]。每段四步、细分 32 份时界跨零，
细分 256 份后为正。625 µm 时每段 256 步的插值减连续时间分格示值
在 [0.44,0.45] µK 内。156.25 µm 时仍达 [7.38,7.40] µK。各档区间
见上段，无需假设相邻时步变化比例。

## Redistribute saves at fixed count / 固定点数重排保存时刻

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.panel_layer_bound --steps 128 144 --outer .52275 .52405 --parts 8 --denominator 64
python -Werror -m benchmarks.panel_layer_bound --steps 128 144 --outer .52275 .52405 --parts 8 --denominator 64 --graded
python -m benchmarks.panel_layer_bound --nx 12 --ny 7 --steps 8 --denominator 4 --graded --emit | os-physics - --fields grid_probes/half/grid_modal/windows,grid_probes/half/windows
```

For n intervals per phase place heating saves at 100 sin²(πi/2n) ms
for i=0,…,n. During cooling save at 100+10(i/(n−1))² ms for
i=1,…,n−1 and at 200 ms. This uses the known 110 ms closing time.
The last 90 ms has no intermediate saves. To check cancellation,
phase_absolute_upper_uK adds the heating and cooling absolute bias
bounds before taking the worst endpoint sensitivity.

每段 n 个区间，加热按上式在两端加密。降温前 n−1 个区间只覆盖
100–110 ms，最后 90 ms 无中间保存点。该分配依赖已知关窗时刻。
phase_absolute_upper_uK 先将加热、冷却的误差绝对值上界相加，
再对灵敏度两端取最大，检查抵消的影响。

Synthetic 156.25 µm layer on 256×20 cells. At 128 steps per phase
the uniform grid gives [+28.28,+28.60] µK, the graded grid
[−0.727,−0.715] µK. The graded absolute sum bound still exceeds
1 µK at 1.106 µK rounded up. At 144 steps it drops below 0.873 µK,
while the uniform signed interval stays above +22.53 µK. No claim
for other windows, optimality, spatial error or integration errors
in the saved temperatures.

合成 156.25 µm 层、256×20 格。每段 128 步，等距 [+28.28,+28.60] µK，
重排后 [−0.727,−0.715] µK，但分段绝对和上界仍超过 1 µK，向上取整
为 1.106 µK。144 步后降至 0.873 µK 以下，等距有符号区间仍高于
+22.53 µK。未判断其他窗口、最优性、空间误差或保存温度的推进误差。

## One schedule for several windows / 多窗共用保存时刻

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.panel_save_plan --intervals 64
python -Werror -m benchmarks.panel_save_plan --intervals 256
python -m benchmarks.panel_save_plan --nx 12 --ny 7 --denominator 4 --intervals 19 --emit-lag .0097 | os-physics - --fields grid_probes/half/grid_modal/sampling_audit/windows
```

Start with one interval on each side of the switch. For a segment
and a window, the largest filter kernel over time occurs at the
point nearest opening. With p the wait to the window and h the
remaining window span at that point, maximize
exp(−p/τ)(1−exp(−h/τ)) over the allowed lag range. For p>0 clamp
h/log(1+h/p) to the range. Otherwise use its lower endpoint. Divide
by the full window duration, multiply by segment length and cap at
one. This bounds the segment kernel mass for **every** allowed lag.

从关断两侧各一个区间开始。区间中最靠近开窗的点使滤波核最大。
该点到窗口的等待时间为 p，剩余有效窗宽为 h。若 p>0，将
h/log(1+h/p) 限制在滞后时间范围内，否则取最短滞后。上式最大值
除以完整窗宽，再乘区间长度并与 1 取小，即可覆盖全部允许滞后。

Multiply by the absolute modal chord bound from the grid audit.
At each outer sensitivity endpoint sum over intervals, then take the
larger result. Bisect the segment with the largest contribution over
any window and endpoint. This greedy schedule assumes exact grid
saves. It can overestimate by allowing different lags per segment.
No optimality, floating-point or spatial guarantee. The emitted
request checks one lag and returns whole and outer half traces for
the mixture above. The last command uses a smaller grid.

乘以上述分格模态弦差绝对界，在每个外层权重端点分别跨段求和，再取
较大者。每次二分在各窗口及权重端点中贡献最大的区间。假设分格保存
温度精确，允许各段独立取最坏滞后可能放宽界。不保证最优，也未包络
浮点和空间误差。导出单一滞后供求解器复核，整层和外半层按上文
组合。最后一条命令用较小网格。

On the synthetic 128×20 grid at 156.25 µm, w in [½,¾], lag 8–12 ms,
windows 90–110 and 115–150 ms, 64 total intervals give upper bounds
of 59.81 and 54.79 µK against uniform bounds 989.90 and 477.10 µK.
At 256 intervals the planned bounds fall to 3.45 and 3.08 µK.
These compare estimates, not actual signed differences.

合成 128×20 格、156.25 µm、外层权重 [½,¾]、滞后 8–12 ms，
两窗 90–110 和 115–150 ms。共 64 段的误差上界为 59.81、54.79 µK，
等距上界为 989.90、477.10 µK。共 256 段时规划上界降至 3.45、
3.08 µK。此处比较上界，实际有符号差需另算。

## Apply the same lag witnesses on different grids / 同一滞后见证跨网格

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.panel_lag_grid --nx 128 256 512 1024 --ny 20 40 80
python -m benchmarks.panel_lag_grid --nx 64 --ny 20 --emit 0 | os-physics - --fields grid_probes/fast_inner/grid_modal/windows,grid_probes/slow_inner/grid_modal/windows,grid_probes/fast_outer/grid_modal/windows,grid_probes/slow_outer/grid_modal/windows
```

Use the two verified synthetic calibration points from
`benchmarks.probe_depth_witness`. Each time path reads the same depth
profile. Apply the outer-half weight (default ¾) to each path, then
combine fast and slow indications with separate fixed weights ¾ and ¼.
Start each indication at the bath, use the [90,110] ms window and
156.25 µm layer. Compare the smooth ramp to the full cell spectrum
including the lateral staircase load. The grid calculation uses
tridiagonal modes and continuous filtering. The smaller CLI case
returns four uncombined modal readings.

沿用上述脚本核实的两个合成标定点。两条时间路径使用相同的深度响应。
先在各路径上使用外半层权重（默认 ¾），再按独立的快慢权重 ¾、¼ 组合。
示值从浴温开始，窗口 [90,110] ms，厚度 156.25 µm。光滑斜坡与横向
阶梯载荷下的分格全谱比较。分格计算用三对角模态和连续滤波。较小的
命令行算例返回尚未组合的四个分格模态读数。

The table gives rise minus 0.4772665 K in µK. The smooth series
truncation radius is below 0.086 µK. Both calibration points fall on
the same side on each of the twelve grids, hiding the opposite smooth
decisions. The side changes with both mesh counts. This checks two
admissible responses only. No floating-point or calibration-error bound.

| Grid / 网格 | Slow scale / 慢路倍率 0.9990625 | 1.0009375 |
|---|---:|---:|
| Smooth / 光滑 | +0.249 | −0.258 |
| 512×20 | −19.768 | −20.267 |
| 512×40 | +104.134 | +103.634 |
| 1024×40 | −6.440 | −6.945 |
| 1024×80 | +26.097 | +25.592 |

表中为温升减 0.4772665 K，单位 µK。光滑级数截断半径低于 0.086 µK。
十二种网格各自均把两标定点判在同侧，掩盖了光滑参照的异号。两个网格
方向均可改变判定。这里只检验两组可行响应，未包络浮点或标定误差。

### Cover the retained lag rectangles / 覆盖保留的滞后矩形

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.panel_lag_cover --nx 128 256 512 1024 --ny 20 40 80
```

Keep all four feasible and four unresolved rectangles from the
six-level synthetic calibration cover. Use the same scaled lag
at both edges of the pulse and in both spectra. At each lag endpoint
form the grid-minus-smooth difference before bounding variation.
For each unit modal pulse in [0,1], the normalized exponential
filter has a second log-lag derivative with zero integral and L¹ norm
at most six. The filtered pulse therefore has curvature at most
three in log lag. For a log interval width h add 3h²/8 times the
sum of absolute modal amplitudes of both spectra, then account for
the smooth tail once. See shared_K. For independent_K subtract
separate bands within each rectangle before taking the hull.

保留六级合成标定中的四个可行、四个未决矩形。在脉冲两边沿和两种谱
中使用同一个缩放后的滞后。先在滞后端点取分格减光滑，再限制变化。
归一化指数核对数滞后二阶导数积分为零，绝对积分不超过六，故对
[0,1] 内的单位模态脉冲，滤波后对数滞后曲率绝对值不超过三。
对数区间宽 h 时，加入 3h²/8 乘两谱的模态幅值绝对和，光滑截断
再加一次。结果见 shared_K。independent_K 在每个矩形内对独立带
作差再取包络。

The smooth margin relative to the same limit lies in [−0.558,+0.545]
µK. Grid margins on 512×20 and 512×40 lie in [−20.481,−19.560]
and [+103.421,+104.342] µK. All twelve grids have definite signs
over the retained set, three below and nine above. On 1024×40 the
signed grid error narrows from [−7.123,−6.254] µK to [−6.899,−6.479]
µK by sharing the lags. The cover includes unverified combinations.
These bounds exclude rounding and model error.

沿用同一门槛，光滑余量在 [−0.558,+0.545] µK 内。512×20 和
512×40 的分格余量分别在 [−20.481,−19.560]、[+103.421,+104.342]
µK 内。十二个网格在保留集合上均定号，三负九正。1024×40 时共用
滞后使分格差包络从 [−7.123,−6.254] 收紧至 [−6.899,−6.479] µK。
保留集合含未核实组合。未计舍入与模型误差。

### Cancellation across aligned axes / 对齐网格的两方向抵消

Run `python -Werror -m benchmarks.panel_lag_axes`. It recomputes both
verified synthetic witnesses, keeping the same 0.4772665 K limit, and
doubles each cell count separately and together. The cell-centred
fixed/free eigenvectors use a type IV sine transform, the free/free
ones a type II cosine transform. The antisymmetric drive excites only
odd cosines. Rates on an axis of n cells are
0.4 n² sin²(πm/(2n)) per second with half-integer m for sines and
integer m for cosines. Source, half layers and strip are face aligned.

运行上述命令复算两个已核实的合成见证，保持 0.4772665 K 门槛，分别及
同时加倍两轴格数。格心定温/绝热轴用 IV 型正弦变换，双绝热轴用
II 型余弦变换，反对称驱动只激发奇次余弦。各轴 n 格衰减率为
0.4 n² sin²(πm/(2n)) 每秒，正弦取半整数 m，余弦取整数 m。热源、
两半层与条带均对齐格面。

| cells / 格数 | first margin / 首点余量 µK | second margin / 次点余量 µK |
| --- | ---: | ---: |
| 1408 × 60 | +0.236 | −0.270 |
| 2816 × 60 | −14.382 | −14.888 |
| 1408 × 120 | +14.840 | +14.334 |
| 2816 × 120 | +0.222 | −0.284 |

This aspect ratio was selected after a search. The two diagonal grids
both recover the opposite smooth signs. Their changes are only −0.01345
and −0.01418 µK, although each single-axis change exceeds 14.6 µK in
magnitude. The mixed difference is about −0.000303 µK in each case.
The diagonal discrepancies from the smooth central estimates are
smaller than the 0.0851 µK truncation radius, so their error signs are
unresolved. This example gives no general convergence rate.

该格数比经搜索选出。对角两网格均复现光滑解两点异号，变化仅
−0.01345 和 −0.01418 µK，单轴变化量绝对值却都超过 14.6 µK。
两点混合差均约 −0.000303 µK。对角网格与光滑中心估计的差小于
0.0851 µK 截断半径，误差符号未决。本例不提供一般收敛阶。

### Does the absolute error grow? / 绝对误差是否增大？

The same command also reports `parseval_radius_K`. The original
witness radius above uses a surface bound. For positive relative
thickness f the unit-integral layer has squared norm 1/f. Parseval in
the orthonormal fixed/free sine basis gives
Σ sinc²(fm) = 1/(2f), with m positive half integers and normalized
sinc. Cauchy–Schwarz bounds the sum of absolute source/sensor products
by 1/(2√(fg)) for thicknesses f,g. Replacing each modal denominator
by (πn)² and summing n⁻⁵ over integers above N gives a lateral bound
8 G L²/(4 k π⁵ w √(fg) N⁴) with gradient G = 2×10⁶ W/m³,
L = 0.01 m, k = 10 W/(m K), w = 0.4. Keep the smaller lateral
bound and the original axial tail. Combine full and half depth
bounds with absolute coefficients.

同一命令还输出 parseval_radius_K。上文原始见证半径用表面界。相对
厚度 f 为正时，单位积分层平方范数为 1/f。对定温/绝热正交归一正弦
基用 Parseval 等式，正半整数 m 上归一化 sinc(fm) 平方和为 1/(2f)。
用柯西不等式，厚度 f、g 的源和探头系数乘积绝对值之和至多
1/(2√(fg))（略去共同的归一化因子）。模态分母以下界 (πn)² 代入，
对大于 N 的整数求 n⁻⁵ 的和，横向尾界如上。保留较小横向界，轴向
尾界不变。全层和半层按系数绝对值合成。

At 4096 × 256 the new radius is 0.009384 µK. All four diagonal
errors are negative. For each witness use the **same** smooth value s
in both errors. The function |fine−s| − |coarse−s| is monotone
between and constant outside the two readings, so its extrema occur
at interval endpoints. The absolute errors increase by 0.01345 and
0.01418 µK despite unchanged decisions. This excludes floating-point
and model uncertainty.

4096 × 256 时新半径为 0.009384 µK，四个对角误差均为负。每个见证的
两个误差共用同一光滑值 s。|细−s| − |粗−s| 在两读数之间单调，之外
为常数，故区间两端足以求极值。判定未变，绝对误差却分别增加
0.01345 和 0.01418 µK。未含浮点及模型不确定性。
