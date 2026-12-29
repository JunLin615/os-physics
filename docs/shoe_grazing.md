# A short contact between samples / 采样之间的短暂接触

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_grazing`.
On the synthetic 2×2×1 coupon, set a 5.04 µm gap and change the bath
from 290 K to 305 K at 0.25 s. Watch (20, 4.916422, 0) mm from that
instant through 1 s. In this run the DOP853 event log after the change
was empty. Even the largest signed P1 pressure on a uniform grid of 48
intervals was −4.12 Pa.

Fit a cubic spline to these pressures and search for interior maxima
between nonpositive samples. Check each proposal by repeating the entire
evolution with full mechanical coordinates and relative tolerance 1e−12
instead of the condensed solve at 1e−10. Both runs use the same DOP853
code, mesh and material law. The second run samples the proposed time
and subdivides its original interval [0.53125, 0.546875] s. Output
spacing does not prescribe integration steps.

The spline predicts +0.52058 Pa at 0.539834 s. Direct resampling gives
+0.52046 Pa. With 16, 64 and 256 subdivisions, linear interpolation
between checked sign brackets gives durations 4.624, 4.698 and 4.703 ms.
At 256 subdivisions the two brackets are each about 61 µs wide. Moving
the point by −1 nm in y gives a checked maximum −4.61 Pa and no bracket
pair. That case stays unresolved. This is a numerical sensitivity test.
Interpolation can introduce false peaks or miss entire pairs. The check
does not certify an exact tangent, event count, mesh accuracy or physical
contact. No measurement data are used.

运行上方命令。合成试件网格 2×2×1，间隙 5.04 微米。0.25 秒时热浴由 290 K
改为 305 K，从此刻至 1 秒检查 (20, 4.916422, 0) 毫米处。本次 DOP853 在
切换后没有记录事件，等分 48 段的有符号一次压强采样最高仅 −4.12 帕。

用三次样条寻找两端均非正的采样区间内极大值。初算用凝聚力学解和相对容差
1e−10，复核用完整力学自由度、相对容差 1e−12 从头积分，共用 DOP853 代码、
网格和材料定律。输出采样不指定积分步长。在候选时刻 0.539834 秒样条给出
+0.52058 帕，直接复算为 +0.52046 帕。将原区间 [0.53125, 0.546875] 秒分别
等分 16、64、256 段，再按复核变号区间线性插值，接触时长依次为 4.624、
4.698、4.703 毫秒。末级两个过零区间各宽约 61 微秒。测点沿 y 负向移动
1 纳米后复核最大值 −4.61 帕，未夹出一对根，保留未解。样条可能产生假峰
或漏掉成对事件。仅为数值敏感性对照，不能证明精确相切、事件总数、网格精度
或真实接触。未实测。

[Compare the same probe across meshes / 跨网格比较同一测点](shoe_windows.md)
