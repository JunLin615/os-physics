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
