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
