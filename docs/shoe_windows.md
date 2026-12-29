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
