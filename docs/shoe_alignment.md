# When a longer step looks better / 大步长为何看起来更准

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_alignment` after installation.
Compare contact on the whole synthetic 100 mm² shoe over 0.25–0.75 s.
The bath changes from 290 to 320 K at 0.5 s. Gap is 5.04 µm. Use
[positive signed pressure area](overlap.md) on each pair's common refinement.
All four histories use spatial P1 fields and linear time interpolation.

| Field / 场 | Mesh / 网格 | Times per bath / 每浴分段 | Method / 方法 |
|---|---|---|---|
| I | 2×2×1 | n | Implicit / 隐式 |
| M | 2×2×1 | n | Independent DOP853 sampled at I knots / 独立积分对齐 I |
| D | 2×2×1 | 8 | Same ODE solution as M / 与 M 共用独立积分解 |
| F | 4×4×2 | 8 | Independent DOP853 / 独立积分 |

For two binary fields let XY denote the integral of |X−Y| over area
and time. For three, XYZ = (XY + YZ − XZ)/2 measures exactly where
X = Z ≠ Y. This is the local cancellation when passing through Y.
The table uses mm² s. JSON uses m² s and includes signed net changes
(second minus first), quadrature estimates and the seed in Pa.

| n | IM | MD | ID | IMD | IF | IDF |
|---|---|---|---|---|---|---|
| 1 | 0.06989 | 0.03020 | 0.07048 | 0.01481 | 0.91253 | 0.07005 |
| 2 | 0.03940 | 0.00719 | 0.03825 | 0.00417 | 0.94390 | 0.03825 |
| 4 | 0.02084 | 0.00144 | 0.02061 | 0.00084 | 0.96154 | 0.02061 |
| 8 | 0.01077 | 0 | 0.01077 | 0 | 0.97138 | 0.01077 |

Matching time knots shows decreasing disagreement IM. Yet IF increases.
At n = 2 nearly all ID disagreement cancels against the 0.98215 mm² s
mesh discrepancy DF. Ranking step sizes by IF alone would favor n = 1.
The independent solver shares geometry and the physical model. Its adaptive
integration steps differ from its output knots. Neither mesh is a continuum
reference. Near zero, cancellation may exhibit roundoff of either sign.
Estimated quadrature errors exclude clipping, interpolation and model errors.
Unresolved trials retain stage and diagnostic. The default zero seed does
not establish branch uniqueness. No measurements are used.

安装后执行上方命令。合成夹具间隙 5.04 微米，0.5 秒时热浴从 290 K 切换至
320 K。取 0.25–0.75 秒内整个 100 平方毫米表面，在两网格公共剖分上按空间
一次、时间线性插值的有符号压强判定正压区。XY 是两接触指示场绝对差的面积
时间积分，XYZ = (XY + YZ − XZ)/2 恰为 X 和 Z 相同而 Y 不同的时空测度，
即经由 Y 时局部抵消的部分。表中单位为平方毫米秒。JSON 用平方米秒，另报
后者减前者的净变化、求积误差估计和初始压强（帕）。

对齐采样点后，随步数增加 IM 下降，IF 却上升。每浴两步时 ID 几乎完全与
0.98215 平方毫米秒的网格差 DF 抵消。若仅按 IF 排序会误选每浴一步。独立
求解与隐式法共用几何和物理模型，积分自选步长，采样仅决定输出。两网格均
不能作为连续体真值。抵消量近零时舍入可使结果微负，求积估计不含裁剪、插值
及模型误差。未解试算保留阶段和诊断。默认零压初值不能证明分支唯一。未实测。

## Thickness and time together / 厚度与时间联合对照

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_split`.
Keep the bath, gap and whole-shoe window above. For each method use
the contact indicator on 2×2×1 minus that on 2×2×2. Denote these spatial
differences by I, M and D for implicit, matched reference, and denser
reference (four steps per bath). Compute A = I − M and B = M − D.
All columns integrate products over area and time, in mm² ms.

| Steps per bath / 每浴分段 | ∫A² | ∫B² | 2∫AB | ∫(A+B)² |
|---|---:|---:|---:|---:|
| 1 | 116.370 | 52.562 | −61.204 | 107.729 |
| 2 | 73.299 | 10.698 | −13.323 | 70.673 |

Recover the cross term by subtracting the first two integrals from
the last. Negative values indicate partial cancellation. The summed
quadrature estimates below 5e−9 mm² ms concern overlap integration alone.
The denser history still interpolates four intervals per bath.
This is a sensitivity study with one initial pressure and two thicknesses.

沿用上文换浴、间隙与全接触面时窗。分别在隐式、同采样参照与较密参照
（每浴四段）上计算一层减两层的接触指示函数差 I、M、D。令 A = I − M
表示步进影响，B = M − D 表示采样影响。表中单位 mm² ms，末列减去
前两项得到交叉项，负值表示部分抵消。求积估计之和小于 5e−9 mm² ms，
仅涉及重叠积分。较密参照仍有插值误差，单初压、两种厚度未证收敛。
