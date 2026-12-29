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
