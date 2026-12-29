# A fixed probe across meshes / 跨网格固定测点

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_windows` on the
[grazing coupon](shoe_grazing.md). Hold the probe fixed at (20, 4.916422, 0) mm.
Clip positive signed P1 pressure to 0.25–1 s, interpolating linearly in
time on 48 intervals with [0.53125, 0.546875] s split into 128.
Compare the length of the symmetric difference of the positive intervals.
Interpolate the unique zero along the bottom edge at each sample, requiring
strictly increasing nodal pressures with opposite endpoint signs.

| Grid / 网格 | Sampled front y (µm) / 前沿采样范围 | Positive time (ms) / 正压时长 |
|---|---:|---:|
| 2×2×1 | 4916.42190–4919.274 | 4.702 |
| 4×2×1 | 4847.902–4896.762 | 750 |
| 2×4×1 | 4747.762–4752.581 | 750 |
| 2×2×2 | 4905.090–4908.987 | 750 |
| 4×4×2 | 4667.751–4714.986 | 750 |

Full-coordinate RK45 and condensed DOP853 at relative tolerance 1e−11
differ by about 8 ns on the first grid. They share spatial assembly and
time interpolation. Coarse sampling misses 4.702 ms there, while each
spatial refinement changes the indicator for about 745.298 ms.
No bound on unobserved events or continuum error follows from these
synthetic results. No measurements were used.

对[近切点算例](shoe_grazing.md)运行上方命令，测点固定在 (20, 4.916422, 0)
毫米。取 0.25 至 1 秒的 48 等分，在其中 [0.53125, 0.546875] 秒再等分 128 段，
按空间一次有符号压强和时间线性插值求窗内正压区间，以对称差时长比较。每个采样时刻
要求底边节点压强严格递增且端点异号，再插值求唯一零点。首格完整自由度 RK45 与
凝聚 DOP853 相对容差均为 1e−11，差约 8 纳秒，共用空间装配与时间插值。
首格粗采样漏掉 4.702 毫秒，各空间加密则改变约 745.298 毫秒的判别。
合成结果不限定漏检事件和连续体误差，未实测。

## Interior probe and joint refinement / 内部测点与时空联合加密

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_joint`. Keep the same
bath schedule, gap and observation window, but move inside the face to
(20, 4.89792, 3.7) mm. Compare 2×2×1 and 2×2×2 throughout the transient,
including cooling before the observation. For each mesh, R is the contact
indicator (positive signed pressure) from independently assembled condensed
DOP853 with 64 output intervals per 0.25 s. M uses the same solution sampled
on the step grid. I uses the coupled implicit solver on that grid, starting
with a zero pressure guess. Each uses spatial P1 and linear time interpolation
of pressure before thresholding. Output spacing does not control DOP853 steps.

For X = M or I, integrate (X − R) on the coarse mesh minus (X − R) on
the fine mesh, both signed and in absolute value. The latter can count a
time interval twice for opposite corrections. The sweep uses all window
endpoints, even when event counts differ. Pairwise differences are symmetric
difference durations. A failed implicit solve omits only its dependent
comparisons. Empty sampled windows do not rule out missed positive peaks.

上方命令沿用热浴、间隙和观测窗，测点移至面内 (20, 4.89792, 3.7) 毫米。
在 2×2×1 和 2×2×2 两网格上从冷却开始计算。R 为独立装配的凝聚 DOP853 解，
每 0.25 秒输出 64 段。M 在隐式步点抽取同一解，I 为零压初猜的耦合隐式解。
均对有符号压强先空间一次、时间线性插值，再判断是否为正。输出间距不控制
DOP853 积分步。对 X = M 或 I，沿全部时窗端点分段积分粗格与细格的 (X − R)
之差，分别保留符号或取绝对值。反向修正可使后一积分计入双倍时长。两两比较用
对称差时长。事件数可以不同，隐式失败时只缺相应比较。空窗不能排除漏检。

| Steps per 0.25 s / 步数 | I mesh difference / 隐式跨格 (ms) | I signed / 隐式交互 (ms) | M signed / 抽样交互 (ms) |
|---:|---:|---:|---:|
| 1 | 108.745 | +511.956 | −129.299 |
| 2 | 246.003 | +374.698 | −61.509 |
| 4 | 349.609 | +271.092 | −15.088 |
| 8 | 426.922 | +193.780 | −2.417 |

R gives 129.299 ms on the first mesh and 750 ms on the second. Halving
output density changes the first by 0.121 ms. A full-coordinate RK45
event check gives 129.325 ms on the first mesh, sharing spatial assembly
with R. The large implicit steps mask much of the 620.701 ms spatial
disagreement. This synthetic thickness comparison does not establish
continuum convergence, branch uniqueness or experimental accuracy.

R 在两格分别为 129.299 和 750 毫秒。输出密度减半，首格变化 0.121 毫秒。
共用 R 空间装配的全自由度 RK45 事件复核得首格 129.325 毫秒。
大隐式步掩盖了跨格差异 620.701 毫秒中的大部分。该合成厚度对照未证连续体收敛、
分支唯一性或实测精度。

```sh
OPENBLAS_NUM_THREADS=1 python - <<'PY'
from benchmarks.shoe_restart import coupon, reference
for shape in [(2,2,1), (2,2,2)]:
    model, _ = coupon(*shape, gap_m=5.04e-6)
    run = reference(model["structure"], gap_m=5.04e-6, method="RK45",
                    point_m=[.02,.00489792,.0037], rtol=1e-11,
                    baths=[(.25,290.), (1.,305.)])
    print(shape, [t for t in run["switch_s"] if t >= .25])
PY
```
