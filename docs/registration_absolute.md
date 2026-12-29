# Fixed detector clocks / 固定探测器时钟

Use the [synthetic Q2 fixture and finite sine drives](solid_modes.md#shorter-pulse-and-exposure--缩短脉冲与曝光).
Install from a checkout and run the following commands. All times passed
via the gate options are microseconds.

使用[合成 Q2 夹具与有限正弦激励](solid_modes.md#shorter-pulse-and-exposure--缩短脉冲与曝光)。
在仓库根目录安装并运行。曝光选项用微秒。

```sh
python -m pip install . scikit-fem
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.registration_absolute --rates 8192 --steps 64 128
python -m benchmarks.registration_absolute --rates 65536 --centers-us 14 --steps 64 128
python -m benchmarks.registration_absolute --n 2
python -m benchmarks.registration_absolute --n 2 --modes 48
python -m unittest discover -s tests -p 'test_registration*.py'
```

Read each projected array in damping, rate, gate pair, drive order. Defaults
are solid stiffness then mass, 8192 then 65536 Hz, translation then twist
for each pair. The loop over widths (4, 20 µs) encloses the loop over near
centers (14, 100 µs). The far gate runs 2 µs later. Override with
`--widths-us`, `--centers-us`, `--lag-us`. The twist starts 1/8 cycle after
translation. Peak accelerations stay fixed while the one-cycle drive gets
shorter. Thus the gates sample different phases across rates.

投影数组依次按阻尼、频率、窗对、激励排列。默认先实体刚度后质量阻尼，
频率 8192、65536 Hz，每对窗口依次为平动、扭转。外层窗宽 4、20 µs，
内层近端中心 14、100 µs，远端晚 2 µs。依次用上述三个选项修改。
扭转比平动晚 1/8 周期。单周期激励缩短时峰值加速度不变，窗口对应相位会变。

The alternatives are C = β Ksolid with β = 2 µs and C = α M with
α = (vᵀ β Ksolid v)/(vᵀ M v) = 87.4361 /s. Compute v once on 8×2×2 cells
from the lowest undamped mode including the spring bed (1089.669 Hz).
This matches dissipation for that velocity shape alone. The mass term
models drag relative to a stationary frame and also damps rigid motion.
Keep both coefficients fixed across grids.

两种阻尼分别按实体刚度、质量比例给出。固定使用 8×2×2 网格含弹簧床的
无阻尼第一振型求上式系数，只匹配该速度场下的耗散。质量项假设相对于
静止系的阻力，刚体运动也耗能。所有网格共用同一对系数。

Start at 4n×n×n cells. A letter increases the associated n by one, so
`xz` means 4(n+1)×n×(n+1). Each contrast is a mixed difference from
the base, e.g. xz − x − z + base. Summing all seven recovers xyz − base.
Subtract the solid contrasts from mass contrasts to test damping sensitivity
of mesh changes. Values in nrad use the nominal 75 mm baseline.

以 4n×n×n 为起点，字母表示对应方向的 n 加一。七项差分之和等于全细网格
减起始网格。质量阻尼差分减实体阻尼差分给出网格变化对阻尼假设的敏感性。
示值单位 nrad，标称基线 75 mm。

* At 8192 Hz, 100 µs near center and 4 µs width, the 24-mode solid
  translation changes from 19.94573 to 19.90762 nrad on 8×2×2 → 12×3×3.
  Mass damping gives 19.81181 on the latter. The mass xz contrast for
  this refinement is −0.001842 nrad, changing to −0.001844 at 48 modes.
* At 8192 Hz, 14 µs and 20 µs width on 12×3×3, the mass twist changes
  from +7.66×10⁻⁷ to −7.67×10⁻⁸ nrad at 24 → 48 modes. Sign unresolved.
* With `--steps`, each step count checks the xyz corner using full
  coordinates, SDIRK and Hermite gate integration. The projected result
  uses exponential propagation and two extra static directions. They share
  Q2 operators and taps. At 65536 Hz, 14 µs and 4 µs width on 8×2×2,
  full minus 24-mode mass translation is +0.00011113 nrad at both
  64 and 128 steps per period. These checks supply neither a continuum
  error bound nor measured damping.

在 8192 Hz、近端中心 100 µs、宽 4 µs 下，24 阶实体阻尼平动由 19.94573
降至 19.90762 nrad，细网格改质量阻尼得 19.81181 nrad。质量阻尼 xz 交互
由 24 阶的 −0.001842 变至 48 阶的 −0.001844 nrad。同频早宽窗细网格质量
阻尼扭转随阶数变号，尚未分辨。指定步数时只对全细角点做全坐标 SDIRK
和 Hermite 曝光积分，减去附加两个静态方向的降阶指数传播结果。65536 Hz
早窄窗 8×2×2 质量阻尼平动差在两档步数均约 +0.00011113 nrad。空间算子与
测点共享，无连续体误差界，阻尼未经实测。

## Can two mode counts agree on the wrong sign? / 两档阶数同号可靠吗？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.registration_higher
# Optional extra check on just the fine grid / 可选的全细网格追加复算
python - <<'PY'
from benchmarks.registration_higher import (setup, match, operators, gates,
                                             integrate, readings, rescale, project)
model, _ = setup(32, 128)
alpha, _ = match(*operators(model, [2]*3)[:3])
m, k, _, load, taps = operators(model, [3]*3)
ops = m, k, alpha*m, load, taps
w = gates([14], [20], 2)*8192
print(integrate(*ops, w, 512, 8192))
print(readings(rescale(project(*ops, 192), 8192), w[0], [0.]))
PY
```

The first command repeats the mass-damped 8192 Hz early wide gate on
**all eight grids**. Each pair is translation then twist in nrad.
`full` uses the largest step count per cycle. `step_minus_finest` and
`projected_minus_finest` subtract this reference on each grid **before**
taking the mixed differences above. Use `--damping solid_stiffness` for
the other law. Set `--modes` and `--steps` to lists of counts.

首条命令在八种网格上复算质量阻尼 8192 Hz 早宽窗。每对数为平动与扭转
示值，单位 nrad。各网格以每周期步数最多的全坐标结果作参照，分别计算
其他步数或模态投影减参照的差，再取空间混合差分。可用上述选项换阻尼、
阶数与步数。

| 12×3×3 method / 方法 | Twist / 扭转 (nrad) |
|---|---:|
| 24 modes / 阶 | +7.661×10⁻⁷ |
| 48 | −7.670×10⁻⁸ |
| 96 | −7.765×10⁻⁸ |
| 192 | +1.480×10⁻⁷ |
| Full 128 steps / 全坐标每周期 128 步 | +6.79981×10⁻⁸ |
| Full 256 | +6.80275×10⁻⁸ |
| Full 512 | +6.80280×10⁻⁸ |

The 48 and 96 mode projections nearly agree but both reverse the
full-coordinate sign. Even 192 modes more than double the magnitude.
At 256 steps the base twist is +1.3752×10⁻⁷ nrad. Adding just the x, y, z
changes predicts a negative fine reading. The xz interaction alone adds
+6.075×10⁻⁸ nrad. All eight full results are positive at both 128 and
256 steps. These are numerical comparisons for shared Q2 matrices and
footprint taps. Independent time and exposure integration cannot certify
the continuum sign or the physical damping model.

48 与 96 阶接近却都与全坐标异号。192 阶虽同号，幅值超过两倍。256 步时
起始网格扭转为 +1.3752×10⁻⁷ nrad，只加 x、y、z 三个单轴改变量会预测为负，
仅 xz 交互就补回 +6.075×10⁻⁸ nrad。128 与 256 步的八个全坐标读数均为正。
时间与曝光独立积分，Q2 矩阵及足迹采样共享。连续体符号和真实阻尼仍未验证。

## Does the detector weighting change the mesh trend? / 探测器权重会改变网格趋势吗？

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.registration_area
python -m unittest discover -s tests -p 'test_registration*.py'
```

Hold the early wide exposure, mass damping and 75 mm scale fixed. Compare
two hypothetical detectors on each full trajectory. The first uses the
nine taps above with tensor weights (¼, ½, ¼) on each axis. The second
averages uniformly inside the same outer bounds on the undeformed top
face. Split at all x and y cell edges, then take the tensor product of
two-point Gauss rules. This integrates each biquadratic Q2 trace exactly
up to roundoff on these affine cells. The nine taps and uniform detector
have equal centroids but different second moments.

固定早宽窗、质量阻尼和 75 mm 标尺，在同一条全坐标历程上比较两种假设。
第一种用九点，每轴权重为 (¼, ½, ¼)，第二种在未变形顶面同样的矩形范围
内均匀平均。按 x、y 网格线切分，每块用两点高斯公式的张量积，在这些
仿射单元上可精确积分双二次迹函数，舍入误差除外。两种采样形心相同，
二阶矩不同。

Use `--levels 2 3` for 8×2×2 then 12×3×3, `--far-mm 26.3 25.6 -5.8 1.45`
for far length, width and center shifts relative to (105, 15) mm.
Read each matrix by sampling scheme (taps, area) then drive (translation,
twist). Subtract the previous mesh at the finest time resolution to get
`mesh_change_nrad`. Subtract the area change from the tap change for
`mesh_sampling_interaction_nrad`. Defaults give the following synthetic
results in nrad, at 256 steps per cycle.

上述选项依次指定网格等级及远端长、宽和相对于 (105, 15) mm 的中心偏移。
矩阵按采样（九点、面积）和激励（平动、扭转）排列。最细时间档读数减去
上一网格相应读数得网格变化，再用九点变化减面积变化得交互项。下表为
默认合成算例，每周期 256 步，单位 nrad。

| Sampling / 采样 | Translation change / 平动变化 | Twist change / 扭转变化 | Fine twist / 细网格扭转 |
|---|---:|---:|---:|
| Taps / 九点 | −1.3783×10⁻⁵ | −6.9490×10⁻⁸ | +6.8027×10⁻⁸ |
| Area / 面积 | +1.4405×10⁻⁶ | −4.1389×10⁻⁸ | +2.4453×10⁻⁸ |

The translation mesh trend reverses. On the finer grid the 96-mode twist
is negative for taps and positive for area. The area projection exceeds
the full twist by 1.63×10⁻⁸ nrad, compared with an absolute 128 to 256
step change of 4.09×10⁻¹¹ nrad. Both projections include two static shapes.
These sampling choices represent distinct assumed sensitivities.
Neither establishes detector calibration or continuum convergence.

平动网格趋势反向。细网格 96 阶扭转九点为负，面积为正。面积投影高于
全坐标结果 1.63×10⁻⁸ nrad，而 128 至 256 步绝对变化为 4.09×10⁻¹¹ nrad。
两种投影均另加两个静态方向。探测器灵敏度分布是假设，未实测标定，
也未证实连续体收敛。

## Can sensitivity hide placement error? / 灵敏度能掩盖安装偏移吗？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.registration_response
python -m benchmarks.registration_response --steps 256
python -m benchmarks.registration_response --n 3
python -m unittest discover -s tests -p 'test_registration*.py'
```

With scikit-fem installed, repeat the full 8192 Hz mass-damped pulse
with a uniform near sensor and a bilinear far sensor. Keep the 75 mm
readout scale. The far 26 mm square moves from (105, 15) to (99, 16) mm.
Add a common `--shift-mm 0.3 -0.4` to both centers for synthetic data.
Try `--corners 0.1 0.3 0.4 0.2` for lower left, lower right, upper left,
upper right in the original xy plane. Only relative gains matter.

安装 scikit-fem 后复算 8192 Hz 质量阻尼全坐标脉冲，近端均匀，远端双线性，
读数标尺固定 75 mm。远端边长 26 mm 的方形测区中心从 (105, 15) 移至
(99, 16) mm，合成数据另给两位置同时加 (0.3, −0.4) mm 偏移。
四角相对灵敏度按原 xy 面左下、右下、左上、右上排列。

```python
from os_physics.area_response import area_response
xy, weights = area_response([.092, .118, .002, .028], [0., .1, .12],
                            [0., .015, .03], [.1, .3, .4, .2])
print(weights @ xy)  # sensitivity centroid in m / 灵敏度形心，米
```

Supply xmin, xmax, ymin, ymax and both grids in metres. Multiply the
field by the sensitivity on each clipped rectangle. This raises the
biquadratic degree to at most three per axis so the two-point rule
remains exact. Tests integrate squared ramps against a corner response
analytically. The benchmark uses `area_basis` to evaluate all four unit
corner responses on one trajectory. Fit their nonnegative mixture with
unit sum by solving least squares on every simplex face. Compare assuming
nominal centers against using the true centers. Inspect singular values
of the three training contrasts against the first corner.

范围依次为 x 下上界、y 下上界，两轴网格与范围均以米计。逐格裁剪后，
双二次场乘灵敏度每轴最高三次，两点高斯积分仍精确。测试以分段平方
斜坡的解析矩核对单角响应。基准在同一历程计算四个单角响应，枚举
单纯形各面，用最小二乘拟合非负、和为一的权重。分别采用标称和真实
中心，输出训练时其余三角相对第一角的响应差矩阵奇异值。

Fit only the first layout at 14 and 34 µs (12 µs width). Freeze weights
before testing the second layout and later gates at 53 and 75 µs (8 µs
width). Far gates lag by 2 µs throughout. Read signed errors by layout,
time block, gate, drive. Each cell below gives the maximum absolute error
in nrad over two gates and two drives for nominal centers.

仅用第一位置 14、34 µs 两窗（宽 12 µs）拟合，冻结权重后检验第二位置
及 53、75 µs 两窗（宽 8 µs），远端始终滞后 2 µs。有符号误差依次按位置、
时段、窗、激励排列。下表使用标称中心，取两窗两激励最大绝对误差，单位 nrad。

| Grid / 网格 | Steps / 每周期步数 | Train / 训练 | Later / 换窗 | Moved / 换位 | Both / 同换 |
|---|---:|---:|---:|---:|---:|
| 8×2×2 | 128 | 8.49e−9 | 0.05961 | 4.62e−5 | 0.05811 |
| 8×2×2 | 256 | 8.58e−9 | 0.05953 | 4.61e−5 | 0.05804 |
| 12×3×3 | 128 | 1.08e−15 | 0.00649 | 3.55e−6 | 0.00582 |

The coarse fit sets the last corner to zero. The finer fit gives
(0.2185, 0.1964, 0.2352, 0.3499) despite near-zero training error.
Correct centers recover the supplied weights by construction, a replay
check. Held-out samples share dynamics and discretization with training.
The magnitude varies strongly with mesh. Continuum convergence, noise
robustness and physical sensitivity remain unverified.

粗网格拟合把末角置零，较细网格训练误差近零却得到 (0.2185, 0.1964,
0.2352, 0.3499)。使用真实中心恢复输入权重属于同实现回放。留出样本
与训练共享动力学及离散，误差量级随网格明显变化。连续体收敛、抗噪性
与实物灵敏度仍未验证。

## Do the fitted weights transfer? / 拟合权重能迁移吗？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.registration_area_transfer --levels 2 3 --steps 128
python -m benchmarks.registration_area_transfer --levels 2 3 --steps 64
```

Keep the same positions, shifts, gates and corner gains as above. Generate
one synthetic observation set using the finer grid with mass damping.
Fit each grid and damping law to that **same** early, first-layout data.
The nominal fit ignores the shift and the corrected fit uses it. Neither
estimates the shift. Freeze the fitted gains before changing layouts,
gates or returning to the reference dynamics.

沿用上节位置、偏移、时窗和四角权重，以较细网格质量阻尼生成一组合成
观测。各网格和阻尼模型都用这同一组第一位置早窗数据拟合。标称组
忽略偏移，修正组直接采用已知偏移，两组均未反求偏移。更换测区、
时窗或换回参照动力学时冻结拟合权重。

In `signed_nrad`, start with the reference reading and change the grid
and damping (`model`), then position (`placement`), then corner gains
(`calibration`). These ordered increments sum to `total` for each
sample. `transfer` keeps the fitted position assumption and gains but
restores reference dynamics. `weights_only` restores the true position
too. `max_abs_nrad` takes maxima separately, which need not add.

从参照读数出发，依次替换网格与阻尼、位置、四角权重，三个有符号增量
逐样本相加为总误差。迁移项恢复参照动力学，保留拟合采用的位置假设和
权重。仅权重项再恢复真实位置。各项绝对最大值分开统计，不保证可加。

Maximum absolute errors in nrad with corrected positions at 128 steps.
The last two columns use both held-out layout and later gates.
位置已修正，每周期 128 步，单位 nrad，末两列均换位置与时窗。

| Grid / 网格 | Damping / 阻尼 | Train / 训练 | Total / 总误差 | Transfer / 迁移 |
|---|---|---:|---:|---:|
| 8×2×2 | Mass / 质量 | 0.000552 | 0.02698 | 0.02068 |
| 8×2×2 | Solid / 实体刚度 | 0.01676 | 0.03841 | 0.14437 |
| 12×3×3 | Mass / 质量 | 1.08e−19 | 3.57e−12 | 3.57e−12 |
| 12×3×3 | Solid / 实体刚度 | 0.01619 | 0.03379 | 0.14437 |

On the fine grid, solid damping puts all weight on the upper right
corner. At 75 µs on the second layout, the translation error combines
+0.07049 nrad from dynamics and −0.08944 from calibration. The partial
cancellation vanishes after transfer (−0.14437 nrad). The near-zero
fine mass result is a replay control. Both laws use the same spatial
formulation and time integrator. Neither represents measured damping.

细网格实体刚度阻尼拟合将全部权重放到右上角。第二位置 75 µs 平动误差
由动力学 +0.07049 nrad 与标定 −0.08944 nrad 部分抵消。迁移后抵消消失，
误差为 −0.14437 nrad。细网格质量阻尼近零误差属于回放对照。各组共享
空间离散方法和时间积分器，阻尼未经实测。

Repeating the fine solid fit at 64 steps changes the joint transfer
maximum by 2.73×10⁻⁷ nrad and selects the same corner. This compares
two step counts only. 细网格实体刚度阻尼改用 64 步重拟合，仍选同一角，
联合留出迁移误差最大值变化 2.73×10⁻⁷ nrad，仅比较两档步数。

### Integrate recorded surface motion / 从表面位移时程计算曝光读数

```sh
os-physics --analysis area_history studies/area_history.json --fields sensors
```

Use a fixed Cartesian frame with x and y along the grid and signed +z
motion in metres. Supply increasing times_s, x_edges_m and y_edges_m.
Index displacement_m by time, y, x. Order 1 uses grid intersections.
Order 2 interleaves midpoints on **both** axes, including cell centers.
Each sensor gives bounds_m (xmin, xmax, ymin, ymax), optional four
nonnegative corners in increasing x within each y row and window_s
inside the record. Gains normalize to unit sum. No extrapolation or
automatic rigid motion removal. Use the same physical datum throughout.

Each instantaneous reading integrates the Q1 or Q2 field over clipped
cells with bilinear sensitivity. Integrating the linear interpolation
of this scalar signal gives its mean and standard deviation in each
rectangular exposure. The latter measures temporal variation of the
area average, excluding spatial variation inside the footprint.
The first synthetic gate has zero mean but √3 nm standard deviation.
The second changes gain and timing and gives 7/3 nm mean. Faster
unresolved motion between samples can alter both quantities.

在固定直角坐标系中按时间、y、x 顺序给出沿 +z 的有符号位移（m）。
时间（s）和两轴单元边界（m）递增。一阶取网格交点，二阶在两轴
均插入中点，含单元中心。每个测区给出 x 下上界、y 下上界，记录内的
曝光起止时刻和可选四角非负灵敏度（每行 x 递增，随后 y 递增）。
权重和归一。不外推或自动扣除刚体运动，请保持同一物理基准。

双线性响应与分片双一次或双二次场逐格积分，所得面积平均读数按时间
线性插值，再求矩形曝光内均值及时间标准差。后者不含测区内部空间变化。
合成首窗均值为零，但时间标准差为 √3 nm。改变响应和时窗后第二窗均值
7/3 nm。采样间未分辨的快速运动可改变两者。
