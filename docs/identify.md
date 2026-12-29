# Identify support parameters across runs / 跨工况支承参数辨识

After local installation, run from the checkout / 本地安装后在仓库运行

```sh
python -m os_physics.identify studies/support_heat.json
python -m os_physics.identify studies/support_damping.json
python -m unittest discover -s tests -p test_identify.py
```

Python uses `os_physics.identify.solve(**case)` with the same parsed JSON.
For one thermal model with individual thermometer holdouts, see
[calibrate](calibrate.md). Here the split is by **entire experiment**.

Python 调用同一 JSON 解析后的 `os_physics.identify.solve(**case)`。
单热模型逐测点留出见 [calibrate](calibrate.md)。本工具按整组试验留出。

## Two independent synthetic checks / 两个独立合成对照

* The [thermal](thermal.md) node has two supports. With heat P and baths L, R,
  T = (P + G₁L + G₂R)/(G₁ + G₂). At equal bath temperatures only the sum is
  observable. With 9 W and baths (300,300) and (300,306) K, temperatures 303
  and 305 K recover (2,1) W/K. The held-out 6 W run with baths (303,300) K
  predicts 304 K. Given independent 0.05 K sensor errors, the predicted
  reading has standard deviation 0.08079 K, including 0.06346 K from the fit.
  Two training readings leave zero degrees of freedom to estimate noise.
* In the [dynamic](dynamic.md) axial bar, consistent mass gives 1 kg at
  the free degree of freedom and 1.5 kg effective base coupling. At unit
  x base acceleration the relative tip phasor in m is
  −1.5 / (k − ω² + iω(a + bk)) in SI. Total stiffness k includes a 1000 N/m bar.
  One oscillator sees only a + bk even with both quadratures. Training on
  (k, ω) = (1000,30), (4000,60) in N/m and rad/s recovers a = 1/s and b = 0.001 s.
  At (2000,45), the held-out result is 0.00198939 + 0.01074271i m.
  Independent 10 µm errors per quadrature give local a, b standard deviations
  of 0.01010/s and 9.314 µs. The same Rayleigh law across changed supports
  is an assumption. This identifies global coefficients, not local losses.

These are exact analytical inputs with assigned error scales, without added noise
or hardware measurements. Set the second experiment's `holdout` to true to
reproduce a rank drop from two to one in either study.

* [热网络](thermal.md)节点有两条支承热路，温度满足上式。热浴等温时只能
  辨识热导之和。9 W 下两次试验仅改变右侧热浴温度，求得热导 (2,1) W/K。
  留出 6 W 左侧升温工况预测 304 K。假定独立测温标准差 0.05 K，则预测读数
  标准差 0.08079 K，其中拟合参数贡献的标准差为 0.06346 K。训练自由度为零，
  无法从残差估计噪声。
* [轴向振子](dynamic.md)采用一致质量，自由度质量 1 kg，基座耦合 1.5 kg。
  单一刚度下即使同时测量相量实部和虚部，也只能辨识 a + bk。按上式改变
  总刚度并用两个工况恢复 a = 1/s、b = 0.001 s。留出工况相对位移为
  0.00198939 + 0.01074271i m。实虚部各假定 10 µm 独立标准差。
  两次装配共用瑞利定律是假设，结果仅代表整体阻尼，不能定位局部损耗。

均为无附加噪声的解析合成值，未用实测。将第二个工况的 holdout 置为 true，
两个例子的秩都从二降为一。

## Data contract and limits / 数据约定与限制

Save the case with results. Record provenance and the uncertainty basis in
`source`. Assign positive starting values (signed for rotation vectors and material slopes) by name in `initial`. Each experiment
needs a unique `name`, a complete `model`, boolean `holdout`, and `bindings`
from model paths to parameter names. They override model values. Bind constant
thermal `links/i/2` (W/K), `mass_damping_per_s` or `stiffness_damping_s`.
For assembly paths see below. Only tie parameters that represent the same physical quantity. In
`observations`, specify a slash-separated scalar output `path` using zero-based
indices and a `value` and positive `sigma` in the same SI units. Select
temperature_K, history_K, relative displacement or absolute acceleration
(including harmonic real and imaginary parts). Match the model grid, node,
component, base frame and phase convention before fitting.

Training minimizes squared errors whitened by the known noise covariance. Singular
values of the centered finite-difference Jacobian of standardized residuals
in log parameter ratios (radians for rotations, scaled increments for material slopes) must exceed max(rank_atol, rank_rtol × largest) to
count. Inspect these values and vary starting points. Full rank is local.
Covariance uses inverse linearized information transformed to physical units
in `parameters` order. Each holdout uses its own gradient to propagate that
covariance, adding its sensor variance to obtain prediction variance.
`prediction_z` divides predicted minus observed by the resulting standard
deviation. Holdout errors can share parameter uncertainty. At deficient rank
the estimates are one possible solution, covariance is null and prediction
uncertainties are omitted. This approximation assumes known Gaussian
measurement errors independent across runs unless shared terms are supplied and excludes model bias, unknown forcing,
discretization error and nonlinear uncertainty.

请将原始输入与输出共同保存。source 记录来源及误差依据。initial 按名称给正初值，旋转向量和材料斜率允许零和负值。
每个试验给唯一名称、完整模型、布尔 holdout 和路径到参数名的 bindings，覆盖模型中
相应数值。可绑定恒定热导、瑞利系数或下文的装配参数。观测值与正标准差共用 SI 单位，路径按斜线
分隔，从零编号。可选温度、相对位移或绝对加速度，含谐响应实虚部。先核对采样
网格、节点、分量、基座坐标与相位约定。

训练按观测协方差白化残差，对数参数比（旋转向量用弧度，材料斜率用缩放增量）的标准化残差用中心差分求导。奇异值须大于
绝对阈值与相对阈值乘最大奇异值二者中的较大者。满秩仅代表局部可辨识。
逆信息矩阵映回物理单位，按输出参数顺序排列。留出预测按梯度传播参数协方差，
再加观测方差，用总标准差归一化预测减观测的差值。多项预测可共享参数误差。
秩亏时只给一种可能解，协方差为空，省略预测不确定度。默认跨工况独立的高斯测量误差，
不计模型偏差、激励误差、离散误差和非线性不确定度。

## Correlated thermometers / 相关测温误差

```sh
python -m os_physics.identify studies/support_noise.json
python benchmarks/support_noise.py
OPENBLAS_NUM_THREADS=1 python benchmarks/support_noise.py --trials 32
```

Set optional `correlation` per experiment, in observation order. It must
be symmetric positive definite with unit diagonal. Omit for independent
observations. With D = diag(sigma) and correlation C, sensor covariance
is D C D. Cholesky whitening accounts for common noise within each run.
See below for additive shared sensor errors across runs.
Row errors remain marginal. For full rank and a nonempty holdout,
`holdout_chi_square` scores all held-out errors together against the sum
of block-diagonal sensor covariance and propagated parameter covariance.
It includes correlations due to common fitted parameters across runs.
The score is a squared Mahalanobis distance, approximately chi-squared
with one degree per held-out reading under the linear Gaussian model.
Inspect residuals and noise assumptions before interpreting it.

The second command regenerates the noisy fixture. Seed 514 gives fitted
(2.01192, 1.02075) W/K, held-out prediction 303.96871 K, joint score 1.15942.
Each sensor sees a shared and an independent normal component with 80%
and 20% of variance. Each two-sensor mean has variance 0.9σ². Assuming
independence gives 0.5σ², understating parameter variances by 44% here.
Across seeds 514–545 the empirical scatter was (0.02223, 0.03728) W/K.
Mean local standard deviations were (0.02507, 0.04610) W/K and became
(0.01868, 0.03436) W/K ignoring correlation. These 32 synthetic draws
illustrate sampling variation. They cannot establish experimental coverage.

可按观测顺序为每个工况给出对称正定且对角为一的 correlation 矩阵，省略时
默认独立。按 D C D 协方差作 Cholesky 白化。工况间漂移及训练与留出集共用
传感器造成的跨工况误差可用下文的共享项建模。逐行误差仍按边际尺度给出。满秩且有
留出时，holdout_chi_square 是留出误差的联合马氏距离平方，同时计入传感器
误差和共用拟合参数引起的预测相关性。线性高斯假设下近似服从自由度等于
留出读数个数的卡方分布，解释前需核对残差和噪声模型。

第二条命令复现含噪合成输入。每个工况的两次读数共享 80% 方差，其余独立。
均值方差为 0.9σ²，误当独立则为 0.5σ²，本例参数方差会低估约 44%。
第三条命令配对比较 32 组独立合成试验，数值见上。小样本散布不能验证
真实测量中的区间覆盖率。

## Shared offsets and a hidden heat path / 共用偏差与隐蔽热路

```sh
python benchmarks/holdout.py > bypass.json
python benchmarks/holdout.py --control > control.json
python -m os_physics.identify bypass.json
python -m os_physics.identify control.json
```

Optionally add `"shared": {"thermometer": 0.1}` to any observation. Each
name represents one independent standard normal variable across all runs,
with signed coefficients in each reading's units. Omitted coefficients are
zero. Supply local noise only in sigma and correlation. For a few shared
sources the training SVD whitens the low-rank update to local covariance.
With U the loading matrix and R the local block covariance, the full sensor
covariance is C = R + UUᵀ in training then holdout order. For the linearized
map F from training readings to physical predictions on holdout, score
prediction errors using [F, −I] C [F, −I]ᵀ, including both cross terms.
The solver factors this without assembling C. No offset correction is
applied to predictions. `normalized_error` uses local sigma only.
`prediction_std` includes the cross terms. No unknown drift is estimated.

The scalar reference uses T = [P + (2−g)L + R_bath + 300g]/3 in SI with
g = 0.5 W/K bypassing the left support to a 300 K bath. At L = 300 K
all three training runs and a new power setting exactly match a two-link
model with fitted (2, 1) W/K. Raising L by 3 K exposes +0.5 K errors
with both right bath settings. With 0.025 K local and 0.1 K shared standard
deviations the joint score for three holdouts is 258.59, versus zero for
g = 0. These are noiseless synthetic contrasts with assigned noise scales.
Before treating fitted conductance as a design parameter, vary the bath
independently of power and check for parasitic paths. This discrepancy
alone cannot identify the cause.

观测行可选上例 shared。每个名称对应跨工况共用的独立标准正态变量，
系数有符号且与该行同单位，缺省为零。sigma 和 correlation 只含局部噪声。
适合少量共享项。训练白化计入共享方差。留出误差按上式同时计入训练与留出
相关的两个交叉项，prediction_std 也计入，normalized_error 仅用局部标准差。
输出仍为物理预测，不校正偏移，不估计未知漂移。

合成标量解将左支承的 0.5 W/K 热导分流至 300 K 热浴。左浴为 300 K 时，
三次训练与单独变功率的留出试验都与双热路模型完全相符。左浴升温 3 K 后，
两种右浴温度下预测均高出 0.5 K。假定局部与共用标准差分别为 0.025 和
0.1 K，三项留出联合得分 258.59，无分流对照为零。未加随机噪声，无实测。
用于支承选型之前应独立改变热浴温度并排查旁路，单凭残差无法归因。

## Solid support and pulse holdout / 实体支承与脉冲留出

```sh
python benchmarks/bath_fit.py --steps 8 > pulse.json
python -m os_physics.identify pulse.json
python -m unittest discover -s tests -p test_bath_fit.py
```

For [assembly](assembly.md) bind positive `thermal_baths/i/h_W_m2K` or
`structure/foundations/i/` followed by `normal_N_m3`, `tangent_N_m3` or
`stiffness_N_m3`. Read `temperature_K/i`, `history_K/time_index/i` or final
`structure/displacement_m/i/component` in bench xyz, zero-based. Match roles
across runs. Each finite difference solves the entire forward problem.

Synthetic check using a right tetrahedron (legs 1 mm, k=6 W/(m K)).
A 6 mW heater at the origin and baths on z=0 and x=0 at (300,300)
then (300,303) K yield two steady origin temperatures. Uniform traction
(p,0,−p) on the z=0 foundation gives exact translation (p/kt,0,−p/kn)
with zero thermal expansion. Training at p=40 and 20 kPa recovers
h=(24000,12000) W/(m² K), kn=2e12 and kt=5e11 N/m³. Holding out the
second run drops rank from four to three.

An independent holdout reverses p to −30 kPa. Heat for 0.1 s from 300 K,
then switch off and lower only the side bath to 298 K for 0.1 s. Compare
nodes 1 and 3 at both endpoints. The reference integrates the same
spatially discrete equations exactly in time. In mW and K, the three
conducting branches have unit conductance, each bath adds hA(I+11ᵀ)/12
in SI, and each node stores 0.1 mJ/K. The departure from each interval's
equilibrium propagates by exp(−H) for H expressed in mW/K. No noise was
added. With assigned 10 mK and 1 nm standard deviations, changing only
the implicit Euler step count per interval gives

| steps 步数 | final node 3 error K 末温误差 | holdout χ² 留出得分 |
|---:|---:|---:|
| 2 | +0.241763 | 152.631 |
| 8 | +0.069962 | 13.313 |
| 32 | +0.018180 | 0.923 |
| 128 | +0.004589 | 0.059 |

Check time error before attributing a failed holdout to parameter bias.
This control isolates the channels by construction. It does not establish
identifiability for an actual heated strip or validate spatial accuracy.

装配模型可按上述路径绑定正面热导及法向、切向或各向同性支承刚度，读取
节点温度、温度时程及末态 bench 系位移分量，索引从零起。跨试验保持物理
角色一致。每次差分均求完整正问题。

合成直角四面体边长 1 mm，原点加热 6 mW。两次稳态试验仅升高侧浴 3 K，
用原点温度识别两面热导。热膨胀系数为零，底面均匀施力产生上式纯平移，
由两向位移恢复两刚度。留出第二组后秩从四降为三。独立留出反向加载，
加热 0.1 s 后关闭并将侧浴降至 298 K，再过 0.1 s。按同一空间离散的矩阵
指数解生成两时刻节点 1、3 的温度，未加噪声。假定标准差 10 mK 和 1 nm，
仅改变每段步数即得到表中差异。归因参数偏差前要检查时间误差。该解析
控制有意分离各通道，未验证空间精度或实际受热板的可辨识性，无实测。

For observations averaged over a distributed support see
[patch motion / 支承面平均位移辨识](solid.md#patch-motion--支承面平均位移).

## Which holdout probes a missing parameter? / 哪个留出能区分未辨识参数？

```sh
python benchmarks/bath_fit.py --steps 8 > pulse.json
python - <<'PY'
import json
with open("pulse.json") as f:
    study = json.load(f)
study["diagnose_null"] = True
study["experiments"][1]["holdout"] = True
study["initial"].update(base=24000, side=12000, normal=2e12, tangent=5e11)
with open("contrast.json", "w") as f:
    json.dump(study, f)
PY
python -m os_physics.identify contrast.json
```

Optional `diagnose_null` gives `unresolved_log_projector`, the identity
minus the orthogonal projector onto the retained right singular vectors
of the whitened training Jacobian. Columns follow parameter order in log
ratios. This includes missing directions when readings are fewer than
parameters. Each holdout row gives `unresolved_log_gradient`, its physical
gradient projected onto this subspace, and `unresolved_log_sensitivity`,
the gradient norm. Multiply the norm by a small Euclidean log-step radius
for a worst local linear change in reading units. This costs two extra
holdout evaluations per parameter for deficient fits. It gives no error
bar. Compare like units and account for sensor noise, bias and dependence
before selecting a new experiment. A selection set needs independent
validation after reuse.

Here the known synthetic parameters select one solution. Rank is three.
For a log-step radius of 0.01, the missing combination of bath coefficients
changes the warm-side steady reading by up to 6.59 mK to first order, and
the pulse endpoint readings at nodes 1 and 3 by 0.23 and 7.59 mK at
0.2 s. Repeat at other solutions, rank cutoffs and time steps.

可选 diagnose_null 输出训练白化雅可比在对数参数空间的未辨识投影矩阵，
按参数顺序排列，包含观测少于参数时缺失的方向。逐留出行报告投影后的
物理梯度和范数。小对数步长半径乘范数给出一阶最坏变化量，单位随该行，
并非误差条。秩亏时每个参数多两次留出求解。上述合成真值选定一种秩三解，
半径 0.01 下，未分开的热导组合对侧浴升温读数的最大线性影响约 6.59 mK，
对 0.2 s 节点 1、3 分别约 0.23、7.59 mK。改变解、秩阈值和时间步复核。
选观测时需考虑量纲、噪声、偏差及相关性，用于选型后需另做独立验证。

## Discretization bias in bath fits / 热浴辨识的离散偏差

```sh
python benchmarks/bath_bias.py --layers 4 --steps 64 --offset 0.02 > bias.json
python -m os_physics.identify bias.json
```

Use `thermal_baths/i/mean_temperature_K` for the final area mean of the
solid surface facing a bath. In the [two-supported-face control](assembly.md#two-supported-faces--双面支承)
fit one common h to the exact lower-face mean at 0.1 s. Hold out a second
step experiment ending at 0.025 s with the same step size. Compare the same
face temperature and mean z motion against the continuum series. Assign
5 mK independent errors plus a 20 mK offset standard deviation shared across
both temperature readings, and 100 pm independent displacement error.
No added noise. Every late fit is exact to numerical precision with zero
degrees of freedom. The true h is 24000 W/(m² K).

| layers 层 | steps to 0.1 s 步 | fitted h | early error mK | early error pm | χ² |
|---:|---:|---:|---:|---:|---:|
|2|8|23758|−477.65|−1667|4818.02|
|2|64|22254|−322.39|−2355|2693.53|
|4|64|23731|−31.04|−770|63.64|
|8|64|24101|−9.91|−147|3.96|

At four layers, removing the shared offset with `--offset 0` raises the
joint score to 91.64 without changing the fit. The assumed measurement
covariance excludes discretization bias. The same support and input data
can yield different apparent parameter values across meshes.

上述路径读取面向热浴的实体末态面积平均温度。两支承阶跃解析对照中，
用 0.1 s 下表面均温拟合两面共用的 h，真值 24000 W/(m² K)。独立试验
在相同步长下于 0.025 s 结束，留出同一面均温和平均 z 位移。假定独立误差
5 mK 和 100 pm，另有两次温度共用的 20 mK 偏差标准差，未加噪声。
单次拟合自由度为零，训练残差近零，所得热导仍随网格改变。四层时去除
共享项，联合得分升至 91.64，拟合值不变。观测协方差未含离散偏差。

## Separate the two foundations / 分开双面支承

```sh
python benchmarks/bath_asymmetric.py --coverage loaded --layers 4 --steps 64 > confined.json
python -m os_physics.identify confined.json
```

Synthetic 1 mm slab as above, ν=0.25, all x,y displacements suppressed.
Train with baths (307,301) K, bottom then top. Measure both solid face
temperatures (5 mK) and mean bench z motion (100 pm), assigning independent
standard deviations without adding noise. The steady temperature is linear.
In transverse confinement the axial modulus is 84 GPa. With top traction
p along +z and thickness L, tensile stress is
(p/k₁ − Lα(1+ν)ΔTmean/(1−ν))/(L/84 GPa + 1/k₀ + 1/k₁).
Mean z motions are stress/k₀ and (p − stress)/k₁. Constant and linear z
virtual motions give these same force and moment-of-volume identities
for the discrete face averages, even when local motion is inaccurate.

At two layers, coverage **bottom** reads only lower motion at p=0 and
has rank 3/4. **both** adds upper motion. **loaded** instead repeats
the bottom reading at p=100 kPa. Both full-rank designs recover
h=(24000,12000) W/(m² K) and k=(2,5) × 10¹² N/m³ with zero residual
degrees of freedom. Relative local k standard deviations fall from
(7.51,7.59)% with both gauges to (1.14,0.94)% with known loading.
Traction uncertainty and lateral compliance are excluded.

Hold out a separate pulse from 300 K, baths (298,308) K for 50 ms,
then both 300 K for 50 ms, p=0. Subtract two delayed step responses.
For x=z/L, Bi=hL/λ and conductivity λ, expand the initial departure
from the steady line in cos(μx−atan(Bi₀/μ)), with
μ=jπ+atan(Bi₀/μ)+atan(Bi₁/μ), j≥0. Use 16 modes decaying as
exp(−μ²t/0.4 s). Final errors below use loaded training, two cells per
transverse axis and the indicated steps **per interval**.

| layers 层 | steps 步 | bottom mK | top mK | bottom pm | top pm | χ² |
|---:|---:|---:|---:|---:|---:|---:|
|2|8|−67.02|210.56|189.5|−75.8|1952.64|
|2|64|−32.24|152.92|87.8|−35.1|971.59|
|4|64|−10.87|24.33|89.5|−35.8|29.11|
|8|64|−6.44|9.67|40.9|−16.3|5.53|
|8|256|−3.10|5.82|23.9|−9.6|1.79|

一毫米合成板，泊松比 0.25，所有节点横向位移为零。下、上热浴 307、301 K，
稳态温度线性，实体系两面均温和平均 z 位移分别假定独立标准差 5 mK、
100 pm，未加噪声，无实测。上式由轴向应力平衡与厚度积分得到，离散模型
用常数与线性虚位移也能恢复面平均关系，不保证局部位移准确。两层时仅测
下表面位移 bottom 得秩三。补测上表面 both 或改为上表面沿 +z 施加已知
100 kPa 后复测下表面 loaded，均恢复上述四个真值，残差自由度为零。
两刚度局部相对标准差分别约为 (7.51,7.59)% 和 (1.14,0.94)%，未计加载
误差和横向柔度。

独立无载脉冲从 300 K 出发，两浴先为 298、308 K，50 ms 后恢复 300 K
再过 50 ms。按上式取 16 项级数，两次阶跃叠加。表列 loaded 的末态预测
减参考，面内两方向各两格，步数为每段步数。即使稳态参数无偏，瞬态
仍受离散误差影响，下表面位移误差随层数并非单调。该对照不验证倾角。

## Differential slope and shear bias / 差角与剪切刚度偏差

```sh
python benchmarks/bath_slope_fit.py --layers 4 --order 2 > slope.json
OPENBLAS_NUM_THREADS=1 python -m os_physics.identify slope.json
```

For assembly fitting only, the derived observation path
`structure/delta_y_rad/i/j/k` takes three zero-based reference vertices
of increasing x and exactly equal y,z in the structural frame. Each
segment's small rotation about +y is −Δu_z/Δx at the final state.
Report right minus left in rad, allowing unequal lengths. Translation
and constant slope cancel. Check the three coordinates after remeshing.
Set sigma in rad and account for common sensor noise across spans.

Use the [two spans](spatial_budget.md#interior-versus-full-span--中部与全跨)
as separate runs under the same known thermal load. Recreate the
synthetic observations with optional scikit-fem 13.0.0 using
`python benchmarks/bath_hex.py --n 8 --layers 6 --shear 2e14`
and read both hex delta_y_rad values. No noise added. Assume independent
50 nrad errors. Fit only the lower tangential stiffness to the full
span, then check the inner one. Add `--inner` to swap. Tetrahedra use
four cells per in-plane axis. Stiffnesses and local standard deviations
below are in 10¹⁴ N/m³, with true value 2.

| order 阶 | layers 层 | fit span 训练 | estimate | std | holdout error nrad | prediction_z |
|---:|---:|---|---:|---:|---:|---:|
|1|4|full|0.230|0.00284|−3711|−57.01|
|2|4|full|2.385|0.0648|−33.54|−0.48|
|2|4|inner|2.429|0.0675|+34.02|+0.48|

All three fits have nearly zero training residual with zero degrees
of freedom. The quadratic fit to full span misses the synthetic input
by 19% despite the small holdout error. Both spans can share model
bias. With two layers and quadratic displacement, training χ² reached
1398 and the local standard deviation exceeded the estimate by over
four orders of magnitude. Check training error and sensitivity before
interpreting a small prediction_z. None of these uncertainties include
mesh bias or uncertainty of the numerical reference.

仅装配辨识可用上述派生观测路径。按结构坐标系给出从零编号、x 递增、
y 和 z 分别完全相同的三个参考顶点。末态两段绕 +y 转角按 −Δu_z/Δx
取右减左，消去平移和常斜率，允许不等距。重划网格后核对坐标。标准差
用 rad，若两跨度共用传感器须计入相关性。

同一已知热载下分两次试验，仅辨识下表面切向刚度。上表采用独立六面体
的全跨与中部半跨差角，默认全跨训练，加 --inner 切换。未加噪声，假定
独立标准差 50 nrad。四面体面内各四格，刚度与局部标准差单位为
10¹⁴ N/m³，真值 2。三组训练残差近零且自由度为零。二阶全跨拟合
高估约 19%，留出误差却很小，两跨度可共用模型偏差。二阶改两层时
训练 χ² 达 1398，局部标准差超过估值万倍。应先核对训练残差与灵敏度，
再解读留出分数。未计离散偏差和数值参照误差，无实测。

[Weighted thermometers and conductivity bias · 有限面积测温与导热率偏差](assembly.md#finite-thermometers--有限面积测温)

### Joint bath fit with registration error / 双浴联合辨识与定位偏差

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/bath_spots.py --reference  # optional scikit-fem 13.0.0
for option in '' '--shift-um 10' '--no-heater'
do
  python benchmarks/bath_spots.py $option > spots.json
  python -m os_physics.identify spots.json
done
```

Use the same 1 mm cube, free sides and two foundations as the slope experiment.
Synthetic truth in fit order is 24000 and 12000 W/(m² K) for the bottom and
top films, 6 W/(m K) for the solid and 2e14 N/m³ for lower shear. With baths
at 307/301 K, observe full-span bow and two uniform triangular spots on y=0
at z=0.25 and 0.75 mm. Add spot temperatures with both baths at 300 K and
48 mW distributed uniformly on the lower face. Without known heating,
scaling both films and conductivity together preserves all temperatures
and bow. Hold out 298/308 K with inner-half bow, the same spots and an
independently registered mid-height spot on y=1 mm. Temperatures come
from series resistances and exact patch centroids, bow from independent
8×8×6 quadratic hexahedra. Assign 50 nrad and 5 mK independent errors plus
a common 3 mK zero for the original pair across runs. No noise was added.

沿用前述双支承 1 mm 立方体，侧面自由。真值按辨识顺序为下、上浴面热导
24000、12000 W/(m² K)，实体导热率 6 W/(m K)，下支承剪切刚度 2e14 N/m³。
307/301 K 时测全跨差角及 y=0 侧面高度 0.25、0.75 mm 两个均匀三角斑。
双浴同为 300 K 时在底面均布 48 mW 并复测温度。取消加热试验后，三个热参数
同比缩放保持温度与差角。留出 298/308 K 内半跨差角、原双斑与对面独立定位的
中高斑。温度按串联热阻与斑心解析计算，差角用独立 8×8×6 二次六面体。
指定独立误差 50 nrad、5 mK，原双斑另跨工况共用 3 mK 零点，无加噪。

| Common +z shift / 共同偏移 (µm) | Upper / 上浴 | k | Shear / 剪切 (1e14) | Held bow error / 留出差角误差 (nrad) | Independent spot error / 独立斑误差 (mK) | Held χ² |
|---|---|---|---|---|---|---|
| 0 | 12000 | 6 | 2.385 | −152 | 0 | 5.08 |
| 10 | 12734.7 | 6.24 | 2.409 | −104 | +57.14 | 97.38 |

Both 4³ second-order fits have rank four and negligible training residual.
Moving both original spots by 1% of thickness shifts the effective resistance
ratio 1:4:2 to 1.04:4:1.96. Keeping the bottom coefficient fixed preserves
the heater response. The fitted conductivity increases by 4%, yet even the
reversed gradient gives zero error on the original pair. The independent
spot catches this bias at 6.21 predictive standard deviations. The nominal
shear estimate already has 19% discretization bias relative to synthetic truth.
Local uncertainties omit registration and mesh error. No measured validation.

两组 4³ 二阶拟合均秩四，训练残差近零。双斑实际同向偏移厚度的 1%，等效热阻比
由 1:4:2 变为 1.04:4:1.96，保持下浴系数即可保持加热响应。导热率偏高 4%，
反向温差下原双斑仍无偏差，独立斑却差 6.21 个预测标准差。标称剪切刚度估计
已比合成真值高约 19%。局部不确定度未含定位与网格误差，未实测。

## Principal conductivity · 主导热率

```sh
python benchmarks/tensor_fit.py
python benchmarks/tensor_fit.py --emit both | os-physics --analysis identify - --fields rank,estimates,std
```

For assembly, bind conductivity_W_mK/i/principal_W_mK/j with fixed
right-handed orthonormal axes as rows. Positive principal entries keep the
reference tensor positive definite. A temperature slope must still pass
the interval checks at every trial. The scalar binding rejects matrices.
Use heat_sections/name/net_W or snapshots/i/heat_sections/name/net_W for
signed section power observations, with uncertainty in watts.

In a synthetic 10 mm cube, principal values (10,2,4) W/(m K) rotated
45° around z give Kxx=Kyy=6 and Kxy=4. Prescribe exact affine vertex
temperatures. With separate 1000 K/m gradients along x and z, axial
powers −0.6 and −0.4 W constrain only the sum of the in-plane entries
and the third entry. Rank is two, so the individual estimates depend on
the fit and their uncertainties are withheld. A simultaneous x+y gradient
needs the unresolved difference to predict x power. Measuring transverse
power −0.4 W during the x run resolves all three. Assumed independent
2 mW standard deviations give local uncertainties (0.02828,0.02828,0.02000)
W/(m K) and the held-out diagonal drive gives −1 W. No measurements
or uncertainty in the imposed gradients or axes are included.

assembly 的参考导热率可绑定 conductivity_W_mK/i/principal_W_mK/j，固定
主轴，三项为正；有温变斜率时试算仍须全温区正定。标量绑定拒绝覆盖矩阵。
用 heat_sections/name/net_W 或 snapshots/i/heat_sections/name/net_W
读取有符号截面功率，不确定度用 W。合成 10 mm 立方体中主值 (10,2,4)
绕 z 转 45°，指定仿射节点温度。分别沿 x 和 z 加 1000 K/m 梯度，只读
轴向功率时秩为二，面内仅和可辨，不给各项标准差。x 工况再读 y 向
−0.4 W 后满秩，同时施加 x 与 y 梯度的留出工况预报 x 向 −1 W。
假定独立 2 mW 标准差，未实测，未计入主轴和施加梯度偏差。

## Orientation uncertainty · 主轴方向不确定性

```sh
python benchmarks/tensor_axes.py
python benchmarks/tensor_axes.py --emit joint | os-physics --analysis identify - --fields rank,estimates,std
```

Add optional `rotvec_rad` to a principal conductivity. The vector in the
structure frame actively rotates all three nominal axis rows by the
right-hand rule, with angle equal to its norm. This is one axis-angle
rotation. A separate temperature slope stays in the structure frame.
Bind `conductivity_W_mK/i/rotvec_rad/j` to fit a signed component. Check
the nominal frame across runs. `fit_coordinates` reports additive radians
and log ratios for the remaining positive parameters. In these coordinates
the null diagnostics use `unresolved_mixed_*` and depend on that scaling.
Vary the initial guess near the expected orientation. Axis permutations,
periodicity and repeated principal values preclude global uniqueness.

With the preceding synthetic cube at 40° instead of nominal 45°, fitting
the same x and z drives with fixed axes matches training powers yet misses
the diagonal drive's y power by −138.92 mW. Free yaw alone leaves rank
3 of 4. Add y power for a y gradient to recover (10,2,4) W/(m K) and
−5° yaw correction at rank 4. Independent assumed 2 mW errors give local
yaw standard deviation 1.794 mrad and diagonal y prediction −0.924464 W
with 3.464 mW combined standard deviation. Exact synthetic inputs, no
mesh, gradient or model bias included.

在主导热率中可给 rotvec_rad，按结构坐标系中的右手旋转向量主动旋转三行
标称主轴，模为转角。独立温变斜率仍按结构坐标。绑定
conductivity_W_mK/i/rotvec_rad/j 可辨识带符号分量，跨工况核对基准。
fit_coordinates 列出角度增量（弧度）和正参数的对数比，未辨识投影与梯度
用 unresolved_mixed_*，依赖该尺度。请在预期方向附近改变初值，轴置换、
周期性和主值重合会影响唯一性。

上述合成立方体实际为 40°，沿用 45° 拟合 x、z 工况虽无训练残差，斜向驱动
的 y 功率误差达 −138.92 mW。放开绕 z 偏角后四参数仅秩三，加 y 梯度的 y
功率才满秩，恢复 (10,2,4) 和 −5°。假定各读数独立标准差 2 mW，偏角局部
标准差 1.794 mrad，斜向留出 y 功率 −0.924464 W，合成标准差 3.464 mW。
未实测，未计网格、梯度和模型偏差。

## Calorimetry across mixtures · 不同配比的量热辨识

```sh
python benchmarks/storage_fit.py
python benchmarks/storage_fit.py --emit both | os-physics --analysis identify - --fields rank,estimates,holdout/2
```

Bind assembly `capacity_J_m3K/i` at the stated reference temperature,
`capacity_law/slope_J_m3K2/i` or `conductivity_law/slope_W_mK2/i`.
For each fitted scalar slope supply a positive SI increment keyed by
parameter name in `slope_scales`. Its fit coordinate is (slope − initial)
divided by this increment. Rank thresholds and mixed null diagnostics
use those coordinates. Covariance is in physical units. The two laws
can vary independently. Match reference temperatures between specimens.
Invalid trials outside the positive material domain stop the solve.
Use `intervals/i/stored_J` for energy gain, or `sink_J`, `thermostat_J/j`
and `bath_J/j` under that same interval for extraction, in joules.
Thermostat index j follows thermostat_nodes. Avoid double counting coupled
observations derived from one energy balance.

Uniform exact ramps 300→320 and 300→280 K on a synthetic 1 cm³ cube
measure the volume-weighted capacities at 310 and 290 K. Independent
affine-gradient section powers constrain conductivity of A at those
two temperatures. One 1:1 split gives rank 4 of 6. Add a 3:1 split
for rank 6. At 300 K, capacities are (2,3) MJ/(m³ K) with slopes
(+10,−20) kJ/(m³ K²). A conducts at 6 W/(m K) with slope −0.04 W/(m K²).
Assume independent 20 mJ, 2 mW and 10 mK errors. Held-out 1:3 cooling
325→295 K gives −78.75 J with 0.07 J prediction standard deviation.
For a separate 1 mm right tetrahedron of A with a 20 K base step, the
free tip after 0.1 s is 310.164313 K with 0.028518 K prediction standard
deviation. The reference solves the lumped implicit quadratic independently.
This checks the discrete balance only. No measurements or continuum error
bounds. The affine gradients impose every vertex temperature.

assembly 可绑定参考体热容、热容和导热率的标量温变斜率（路径见上）。
每个拟合斜率在 slope_scales 按参数名给正的 SI 增量，斜率相对初值的
变化除以该增量参与秩和未辨识方向计算，协方差回到物理单位。跨试样
须对齐参考温度，试算超出材料正定域会停止。区间储热按增加为正，
汇、控温和热浴按抽出为正，控温下标按 thermostat_nodes 排列。
同一能量平衡推导出的量勿重复当成独立观测。

合成 1 cm³ 立方体从 300 K 均匀升降各 20 K，测得 310、290 K 的体积
平均热容。另在这两个温度用指定所有顶点温度的仿射梯度测 A 的截面
功率。仅等体积时六参数秩四，补 3:1 试样后满秩。两材料参考体热容
(2,3) MJ/(m³ K)，斜率 (+10,−20) kJ/(m³ K²)，A 的导热率 6 W/(m K)，
斜率 −0.04 W/(m K²)。假定独立标准差 20 mJ、2 mW、10 mK，留出
1:3 试样从 325 降至 295 K，储能变化 −78.75 J，预测标准差 0.07 J。
A 的 1 mm 直角四面体底面突升 20 K，0.1 s 后自由尖端 310.164313 K，
预测标准差 0.028518 K。独立二次方程核查集中热容隐式离散平衡，
未估计连续体误差，未实测。

## Weighted readouts · 加权读数

```sh
python benchmarks/section_bias.py
python benchmarks/section_bias.py --emit 4 --mode mean | os-physics --analysis identify - --fields estimates,std,holdout/0
```

An observation may replace `path` with `weights`, a map from paths to
dimensionless nonzero finite coefficients. Paths must have the same unit
and belong to the same experiment. The prediction is their weighted sum
without normalization. A temperature contrast can have either sign.
For instance, a differential thermometer may use

```json
{"weights":{"temperature_K/0":1,"temperature_K/11":-1},"value":-10,"sigma":0.02}
```

Supply sigma, correlations and shared errors for the **combined** readings.
Account for overlapping sensor inputs explicitly. The example uses a
single 2 mW noise scale on each profile's single power measurement.

Sample the [travelling profile](skew_conduction.md) exactly at 10 s on a
straight 1 cm cube with even spacing. Prescribe every vertex and hold
the conductivity slope at +0.08 W/(m K²). This isolates interpolation
bias in the midplane gradient. Infer the 300 K conductivity from midplane
power, holding out an affine gradient of 1000 K/m centred on 300 K.
With four layers, the negative and positive traces separately imply
4.21082 and 3.83046 W/(m K), against a true 4. Averaging powers in the
forward model gives 4.01388 with local standard deviation 0.00744.
The three holdout prediction z scores are −9.84, +7.98 and −0.65.
Even the average misses by 2.59 predictive deviations at two layers.
A symmetric difference helps on this smooth uniform grid. Do not
assume the same cancellation across a heat source, discontinuity or
unequal stencil. Synthetic data, no measured temperature uncertainty.

观测行可用 weights 代替 path，同工况同单位的多条路径各乘非零有限无量纲
权重后直接求和，不自动归一。温差允许负值。标准差、相关性和共享误差按
合成后的读数给出，传感器重叠须自行计入。这里每种温度场只有一次功率
观测，标准差 2 mW。

把行波 10 s 精确温度采样到 1 cm 正立方体等距顶点并全部指定，固定斜率
+0.08 W/(m K²)，隔离温度插值对中面梯度的影响。中面功率辨识参考导热率，
留出中面 300 K 的 1000 K/m 仿射梯度。四层时负、正侧分别给 4.21082、
3.83046 W/(m K)，真值为 4。前向模型对功率取均值后得 4.01388，局部
标准差 0.00744。三者留出标准化预测误差为 −9.84、+7.98、−0.65。
两层时即便均值仍偏 2.59 个预测标准差。对称差分在本例光滑等距网格上
有效，存在热源、间断或不等距时不能假设相同抵消。未实测，未计测温误差。

## Uncertain temperature boundaries · 含测温误差的控温边界

```sh
python benchmarks/gradient_noise.py
python benchmarks/gradient_noise.py --emit 4 | os-physics --analysis identify - --fields parameters,rank,estimates,std
```

Bind a steady thermal or assembly model's `fixed_K/i` to an unknown positive
temperature, and give its thermometer observation and uncertainty. For a
transient assembly use `fixed_K/i/j` with j > 0 in a prescribed history.
The initial temperature stays fixed. Tie vertices on one isothermal surface
to one parameter. Enter each sensor reading only once. Include thermometer
calibration offsets via shared loadings. A freely fitted boundary without
independent data can make a material unidentifiable.

In the preceding section study, fit three temperatures (below, on and
above the cut) with the conductivity. Give each 20 mK independent noise and
a 100 mK calibration uncertainty. Sharing the latter cancels it in the
difference but retains its effect on conductivity at the centre. For area
A and layer thickness d, the fitted reference value is
−2dP/[A(Tupper − Tlower)] − 0.08(Tcentre − 300). The local covariance
agrees with differentiation of this formula. The independent affine
holdout keeps its exact prescribed temperatures.

| Layers / 层数 | k estimate / 估计值 | Exact T / 精确温度 σk | Shared zero / 共同零点 σk | Separate zeros / 各自零点 σk |
|---|---|---|---|---|
|4|4.01388|0.00744|0.01575|0.05836|
|8|4.00347|0.00742|0.02496|0.11470|
|16|4.00087|0.00742|0.04607|0.22837|

All entries after layer count in W/(m K). Closer sensor spacing reduces
interpolation bias here but amplifies thermometer noise. These are local
linearized uncertainties on synthetic readings with no random draws.
Large errors relative to the temperature difference require nonlinear checks.

稳态 thermal 或 assembly 可绑定 fixed_K/i 为待辨识正温度，并添加该测温值
及其不确定度。瞬态 assembly 可绑定控温时程 fixed_K/i/j，j 大于零，初值
保持不变。同一等温面顶点共享一个参数，每个测温读数只计一次，共同标定
偏差用 shared。缺少独立读数的自由边界可能让材料参数失去可辨识性。

在上一节截面算例中同时拟合中面上下和面上三层的温度，假设独立误差
20 mK，标定误差 100 mK。共同零点在温差中抵消，仍会影响中心温度项。
表内除层数外单位均为 W/(m K)，解析求导复核了局部协方差。独立仿射
留出保持精确控温。减小传感器间距可降低本例插值偏差，也会放大测温
误差。合成无加噪，若相对温差的误差较大，须另查非线性。

## Likelihood profiles · 剖面似然

```sh
python benchmarks/weak_gradient.py
python benchmarks/weak_gradient.py --emit 0.2 | os-physics --analysis identify - --fields std,profiles/k/4
```

Optional `profiles` maps fitted names to lists of trial values in physical
units, for example `{"k":[2,4,8,16]}`. Fix just one coordinate per trial
and refit the others from the unrestricted estimates using the same
training covariance. Holdout rows remain excluded. Each solved trial
reports estimates in parameter order and the change in training χ² from
the unrestricted fit. A negative change deserves investigation for a
missed minimum. An unresolved trial gives its reason and carries no score.
If the unrestricted fit is rank deficient and its profile start fails,
retry once from the initial free parameters, keeping the trial value fixed.
`warm_start_error` preserves the first failure and `retry_from_initial`
marks the retry. Evaluations count the successful fit only.
Check multiple starting points. A grid of local optima alone supplies
neither a confidence threshold nor bounds between samples.

On a synthetic 1 cm cube, train on two isothermal faces (0.1 K independent
errors) and one signed through-power reading (0.2 mW error). Keep a 10 K
experiment out of training. For true conductivity 4 W/(m K) and observed
difference D in K, elimination of the two unknown temperatures gives

    Δχ²(k) = [0.01 D (k − 4)]² / [0.0002² + 2 (0.001 k)²].

At D = 0.2 K, local conductivity standard deviation is 2.8302 W/(m K).
Even k = 16 gives Δχ² = 1.125, and the asymptote at high conductivity is
only 2. At D = 2 K the same trial gives 112.49. Full Jacobian rank can
coexist with a poorly constrained high-conductivity tail. No hardware data.

可选 profiles 按参数名给物理单位候选列表。逐次固定一个参数，从原最优值
起重新拟合其余参数，沿用训练协方差，排除留出数据。成功时给全参数和训练
χ² 增量，负增量提示原解可能错过更低目标。未解项保留原因，不给分数。
若原拟合秩亏且以其结果为起点的剖面拟合失败，保持候选值不变，
用自由参数原始初值重试一次。warm_start_error 保留首次失败原因，
retry_from_initial 标明重试，次数仅计成功拟合。
请改变初值检查，离散局部最优表无法自行给出置信阈值或采样点间界限。

合成 1 cm 立方体两端测温独立误差 0.1 K，穿过截面的功率误差 0.2 mW，
留出温差 10 K 的工况。真实导热率 4 W/(m K)，消去两个未知端温即得上式。
观测温差 0.2 K 时导热率局部标准差 2.8302 W/(m K)，即使 k = 16，
χ² 也仅增加 1.125，趋近无穷时增量趋于 2。温差 2 K 时同一候选增量
达 112.49。雅可比满秩仍可能难以约束导热率上侧。未实测。

## Forecast new designs · 预报新设计

```sh
python benchmarks/forecast.py
python benchmarks/forecast.py --emit | os-physics --analysis identify - --fields forecasts,forecast_covariance
```

Optional `forecasts` is a list of new designs. Each requires a distinct
name, model, bindings to fitted parameters, and readings containing
just path or weights. These cases have no observed values and never
participate in estimation or holdout scoring. Rows follow input design
then reading order. The joint forecast covariance uses the product of
the two row units and includes only linearized parameter uncertainty.
It includes covariance between designs using the same fit. No future
sensor noise, forcing variation or model discrepancy is added. For
deficient rank the predictions use one fit, covariance is null and
diagnose_null can expose dependence on unconstrained directions.

With the synthetic left and right conductances above, use a 300 K
left bath and compare 6 W with a 303 K right bath against 3 W with
a 306 K right bath. Both predict 303 K, yet their derivatives with
respect to the two conductances are (−1,0) and (−1,1) K²/W.
Individual standard deviations are 26.35 and 60.09 mK. The covariance
0.00097222 K² gives a difference standard deviation of 48.59 mK
by subtracting twice that covariance from the sum of variances.

可选 forecasts 列出新设计。每项给唯一名称 name、模型 model、已拟合参数
绑定 bindings 及只含 path 或 weights 的 readings。无观测值，不参与拟合
或留出评分。按设计再按读数顺序输出。联合协方差单位为对应两行单位之积，
保留共用参数导致的跨设计协方差，仅含线性化参数不确定度，不含未来测量
噪声、激励变化或模型误差。秩不足时只按一组可能参数预报，协方差为空，
可选 diagnose_null 查看未约束方向影响。

沿用上述双热导，左浴 300 K。比较 6 W、右浴 303 K 与 3 W、右浴 306 K。
均预报 303 K，对双热导的梯度却分别为 (−1,0) 和 (−1,1) K²/W。
各自标准差 26.35、60.09 mK，两者协方差 0.00097222 K²。方差和扣除
两倍协方差再开方，得到温差标准差 48.59 mK。仅合成。

## Thermal load and pointing covariance · 热载与指向协方差

```sh
python benchmarks/rail_forecast.py
python benchmarks/rail_forecast.py --emit 2 2 | os-physics --analysis identify - --fields forecasts,forecast_covariance/0
```

Assembly observations and forecasts accept `structure/chord_y_rad/i/j`,
the signed small-angle rotation −Δuz/Δx between vertices of increasing
x and equal y,z. Also select components 0–2 under structure from
`reaction_N/i`, `mid_reaction_N/i`, `foundation_resultants/i/force_N`
or `moment_Nm`, and `force_sections/name/force_N` or `moment_Nm`,
including their nodal_ variants for sections. Check moment origins,
frames and choice of trace before combining readings.

Transfer the 2 K calibration above to a 10 mm cube supplied 4000 W/m²
at x = L and held at 300 K at x = 0. Let g = 4000/k. With zero Poisson
ratio, E = 70 GPa, expansion coefficients (0,2,1)×10⁻⁵/K, y constrained
on both side rails and x,z fixed at z = 0, the exact displacement is
10⁻⁵g(−z²/2, 0, xz). Only σyy = −2×10⁻⁵ E g x is nonzero.
Top chord, y force and z moment through y = L/2 about (0,L/2,0)
are −100 µrad, −700 N and −4.66667 N m. All scale as 1/k and have
fully correlated local errors (7.075 µrad, 49.53 N, 0.3302 N m).
Quadratic displacements reproduce these and the nodal resultants with
two cells per axis. Linear elements give −57.32 µrad despite a section
force of −700.32 N. Even four cells give −82.51 µrad. The local
parameter covariance excludes that mesh bias. Synthetic only.

assembly 可辨识和预报上列结构读数，包括等 y,z 且 x 递增两点间绕 y 的
小转角 −Δuz/Δx，以及反力、支承合力、截面合力和力矩的各分量。组合
前核对原点、坐标系和截面侧别。将上述 2 K 标定应用于 10 mm 立方体，
x 两端分别控温和加热，侧轨约束 y，底面固定 x,z。按上式解析位移和
应力，顶面弦转角 −100 µrad，中截面 y 力 −700 N、z 力矩 −4.66667 N m。
三者均反比于导热率，局部误差完全相关，标准差 7.075 µrad、49.53 N、
0.3302 N m。每向两格二阶位移复现解析及节点合力矩。一阶虽截面力
−700.32 N，转角却仅 −57.32 µrad，四格仍为 −82.51 µrad。参数协方差
未包含该网格偏差。仅合成。

## Modulus and signed expansion · 弹性模量与带符号热膨胀

```sh
python benchmarks/expansion_fit.py
python benchmarks/expansion_fit.py --emit both | os-physics --analysis identify - --fields estimates,std,covariance,holdout/0
```

In assembly, bind entries under `structure/materials/i`. Use `E_Pa` for
positive isotropic Young's modulus. For thermal strain slope, choose
either scalar `alpha_per_K` or a principal entry
`principal_expansion/alpha_per_K/j` with fixed axes. Provide a positive
increment in 1/K per expansion parameter under `slope_scales`.
The coefficient itself can be negative or zero. If using a temperature
law this varies the reference coefficient and keeps its slope fixed.

A 10 mm synthetic cube has free lateral strain and restrained z length.
A 10 K rise produces 140 N tension on the +z section, determining only
−E αz A ΔT. The free cooling displacement remains ambiguous. Add an
isothermal 1 MPa pressure run with free top and measured shortening
142.857 nm. This gives E = 70 GPa and αz = −2 μ/K. Assigned independent
1.4 N and 1 nm errors give local standard deviations 0.49 GPa and
0.02441 μ/K. Cooling freely by 20 K increases length by 400 nm with
4.984 nm predicted reading standard deviation. Assumes exact dimensions,
pressure, temperature and ideal restraints. No measured data.

在 assembly 的 structure/materials/i 下可绑定正的各向同性 E_Pa，
以及标量 alpha_per_K 或固定主轴的 principal_expansion/alpha_per_K/j。
热应变对温度的斜率可为负或零，按参数名在 slope_scales 给正的 1/K
增量。若有温变定律，仅改变参考系数，保持温变斜率不变。

合成 10 mm 立方体横向自由、z 长度受限，升温 10 K 后 +z 截面受拉
140 N，只确定 −E αz A ΔT，无法区分弹性模量和热膨胀系数。补充等温、
顶面可动的 1 MPa 压缩试验，缩短 142.857 nm，得到 70 GPa 和
−2×10⁻⁶/K。假定独立误差 1.4 N 和 1 nm，局部标准差为 0.49 GPa
和 2.441×10⁻⁸/K。自由冷却 20 K 留出工况伸长 400 nm，预测读数
标准差 4.984 nm。尺寸、压力、温度和约束均视为精确，未实测。

## Alignment across properties · 材料方向错位

```sh
python benchmarks/axis_alignment.py
python benchmarks/axis_alignment.py --emit separate | os-physics --analysis identify - --fields estimates,std,chi_square
```

The same optional active structure-frame `rotvec_rad` convention used
for conductivity applies to `principal_expansion` and `elasticity`
of a solid material. This rotates the expansion coefficients and their
principal slopes together, or the full elasticity frame. For assembly
bind `structure/materials/i/principal_expansion/rotvec_rad/j` or
`structure/materials/i/elasticity/rotvec_rad/j`. Share a component with
the conduction rotation only for the same physical correction. Check
the nominal frames. Support and load coordinates are unchanged.

Use a 10 mm cube with known in-plane principal conductivity (10,2)
W/(m K) and expansion (10,2)×10⁻⁶/K. A 1000 K/m x gradient gives
y power −0.4 sin(2θk) W. For uniform +10 K, the pins suppress y motion
at the x end, so the y end moves 800 sin(2θα) nm in x. At +15° and
−10°, assigned independent uncertainties 2 mW and 4 nm yield local
standard deviations 2.887 and 2.660 mrad. The −20 K holdout gives
+547.23 nm. A common rotation from zero initial guess instead gives
−126.38 nm and training χ² above 14000. Both angles have periodic
aliases. Synthetic exact loads, no measured validation.

实体材料 principal_expansion 与 elasticity 支持与导热相同的结构坐标
主动旋转向量 rotvec_rad。主膨胀系数和其主轴斜率一起转动，弹性则旋转整个
材料坐标系。装配辨识按上列路径绑定分量。只有物理偏转相同时才共享参数，
须先核对各自标称坐标。载荷与支承坐标保持不变。

10 mm 立方体面内导热主值 (10,2) W/(m K)，膨胀主值 (10,2)×10⁻⁶/K。
沿 x 施加 1000 K/m，测 y 功率。再均匀升温 10 K，固定 x 端的 y 位移，
测 y 端的 x 位移。导热和膨胀偏转各为 +15°、−10°，假定独立误差 2 mW
与 4 nm，局部标准差 2.887、2.660 mrad。留出降温 20 K 时预报 +547.23 nm。
若强制同角，从零初值拟合则预报 −126.38 nm，训练 χ² 超过 14000。
两个角均有周期多解。合成精确载荷，未实测。

## Two temperature laws, one force curve · 同一力曲线的两种温变解释

```sh
python benchmarks/softening_fit.py
python benchmarks/softening_fit.py --emit free | os-physics --analysis identify - --fields estimates,std,profiles/b
```

Bind assembly material entries `stiffness_law/slope_per_K` (b) and
`alpha_law/slope_per_K2` (c, append /j for a principal entry). Set
positive increments in slope_scales. The fractional stiffness slope
and reference expansion both have unit 1/K but require distinct names.
For uniform temperature changes d and fixed axial length,

    F = −E₀ A α₀ d (1 + b d) (1 + c d / (2 α₀)).

Exchanging b and c/(2α₀) leaves **every** force unchanged. The synthetic
10 mm cube has E₀ = 70 GPa and α₀ = 10⁻⁵/K. For −20, +10 and +20 K
force tests with 1 N assigned error, starts near (−0.006, 8×10⁻⁸)
and (+0.004, −1.2×10⁻⁷) recover two distinct locally full-rank fits.
Both have negligible training error. The second misses the −25 K free
displacement by −625 nm. Add one free expansion reading at +10 K with
2 nm assigned error. The second start now reaches the first solution,
and fixing b at +0.004/K increases χ² by 2462 even after refitting c.
These are model diagnostics with ideal restraint and exact temperature,
without physical measurements.

装配材料可绑定刚度相对斜率 b 和热膨胀系数斜率 c，后者按主轴时路径
追加 /j。用 slope_scales 指定正的物理增量。刚度相对斜率与参考膨胀
系数虽同为 1/K，须使用不同参数名。端部限长、均匀温差 d 时，交换
b 和 c/(2α₀) 不改变上式中任何温差对应的轴力。10 mm 立方体参考模量
70 GPa，参考膨胀 10⁻⁵/K，按 −20、+10、+20 K 的约束力、1 N 标准差
拟合。两组起点分别收敛到上述两个局部满秩解，训练残差均近零，但第二组
在 −25 K 自由位移上偏 −625 nm。增加 +10 K 的自由伸长测量，假定标准差
2 nm，原第二组起点也收敛到第一解。固定 b 为 +0.004/K 后即使重拟合 c，
χ² 仍增加 2462。合成理想约束及精确温度，无实测。

## Independent temperature slope axes · 独立温变导热主轴

```sh
python benchmarks/slope_axes.py
python benchmarks/slope_axes.py --emit rotate | os-physics --analysis identify - --fields estimates,std,holdout/1
```

For K = K₀ + S(T−T₀), supply the slope tensor in its own principal frame.
Bind `conductivity_law/slope_W_mK2/i/principal_W_mK2/j` for signed
principal values or bind `conductivity_law/slope_W_mK2/i/rotvec_rad/j`
in radians. The increments in slope_scales are always positive. S can
be indefinite while both endpoint conductivities must be positive
definite. The angle of S is generally different from that of K(T).

In a 10 mm cube, K₀ at 300 K is diagonal (10,2,4) W/(m K).
Rotate slopes (0.06,−0.02,0) W/(m K²) by +30° about z. Then Sxx=0.04,
Syy=0, Sxy=√3/50. Apply 1000 K/m x and y gradients with 310 K centre.
Fit three signed powers and the uniform-heating shear from the alignment
study. Assuming the slope shares K₀ axes gives training χ²=300 and
predicts zero transverse power at the 285 K centre holdout. Rotating
the slope independently recovers +30° (local standard deviation 19.76 mrad),
expansion −10°, and +51.96 mW transverse power with 3.61 mW combined
uncertainty. Assume 2 mW and 4 nm independent errors. Synthetic exact
vertex temperatures, no measured samples or global uniqueness claim.

导热率温变斜率 S 可自带主轴。按上述路径绑定带符号主值或旋转分量，
slope_scales 的物理增量取正。S 可不定，温区两端的导热率仍须正定。
S 的方向一般不等于任意温度下导热率的方向。

10 mm 立方体在 300 K 的参考导热率主值为 (10,2,4)，温变斜率主值
(0.06,−0.02,0) 绕 z 转 +30°。给定中心 310 K、沿 x 和 y 各 1000 K/m
的两组梯度，测三个有符号功率，再加均匀加热的剪切位移。强制斜率与
参考导热率同轴，训练 χ²=300，留出中心 285 K 时横向功率预测为零。
独立辨识得到斜率偏转 +30°（局部标准差 19.76 mrad），膨胀偏转 −10°，
留出横向功率 +51.96 mW，合成标准差 3.61 mW。假定独立 2 mW 及
4 nm 标准差，顶点温度精确。合成未实测，不保证全局唯一。

## Shear on thermal reversal · 温差反向时的剪切

```sh
python benchmarks/shear_reversal.py
python benchmarks/shear_reversal.py --emit rotate | os-physics --analysis identify - --fields estimates,std,holdout
```

With explicit `alpha_law/axes`, fit `structure/materials/i/alpha_law/rotvec_rad/j`
separately from reference expansion. The integrated strain for temperature
change d is d A₀ + d² S/2 with each tensor rotated into the structure frame.
Its shear can keep the same sign after temperature reversal.

In the synthetic 10 mm cube, A₀ is diagonal with entries (10,2,4)×10⁻⁶/K.
Rotating S with entries (6,−2,0)×10⁻⁷/K² by +30° gives Sxy = 2√3×10⁻⁷/K².
Three free displacements at +10 K resolve the in-plane slopes and yaw.
Assigned independent 2 nm errors give local yaw uncertainty 3.307 mrad.
A coaxial model fits both normal displacements but misses 346.41 nm of
shear displacement. Under ideal full restraint, shear stress is −G(d) Sxy d².
With E₀ = 70 GPa, ν = 0.23 and fractional stiffness slope −0.006/K,
the +y section x force at +10 and −10 K is −92.658 and −104.486 N
respectively. With independent 1 N force errors the combined uncertainties
are 1.134 and 1.168 N. No measured data, clamp compliance or gradient.

给定独立 alpha_law/axes 后可按上述路径分别辨识膨胀斜率和参考膨胀方向。
两张量各自旋转到结构坐标，积分应变 d A₀ + d² S/2 的剪切项可能在温差
反向时保持同号。合成 10 mm 立方体的参考膨胀为对角阵，斜率主值
(6,−2,0)×10⁻⁷/K² 偏转 +30°。升温 10 K 的三个自由位移可辨识面内斜率
和偏角。假定独立 2 nm 误差，局部偏角标准差 3.307 mrad。同轴模型能拟合
两个法向位移，却漏掉 346.41 nm 剪切位移。完全约束下剪应力为 −G(d) Sxy d²。
温差 +10 和 −10 K 时，+y 截面 x 力分别为 −92.658 和 −104.486 N。假定
独立 1 N 力误差，合成标准差 1.134 和 1.168 N。未实测，未计夹具柔度及梯度。

## Resolve elastic temperature coupling · 温变刚度交叉项辨识

```sh
python benchmarks/matrix_fit.py
python benchmarks/matrix_fit.py --emit stretch | os-physics --analysis identify - --fields rank,estimates,std
```

Bind `structure/materials/i/stiffness_law/slope_Pa_K/j/k` in the upper
triangle (0 ≤ j ≤ k ≤ 5) of the [stiffness derivative](solid.md#independent-stiffness-derivatives--非比例刚度温变).
Give a positive increment in Pa/K in slope_scales. Both symmetric
entries are set together in the derivative's own frame before rotation.
Use the same strain ordering for data preparation and analysis. Every
trial must still have positive definite endpoint stiffnesses.

Consider a 10 mm cube under uniform prescribed strains. E₀ = 70 GPa,
ν = 0, α = 10⁻⁵/K. Only the local xx, yy derivative block is unknown
alongside yaw. At +10 K under full restraint, measure xx, yy and xy
section forces with 1 N independent uncertainty. Equal thermal strains
probe only the two row sums. The fit has rank three of four. Starting
at the exact row sums with zero coupling gives a −9.743 N shear error
at −15 K under −100 µstrain in y. Add +200 µstrain along x at +10 K
to resolve the block (−1, +0.5 diagonal, +0.15 coupling) GPa/K and
+30° rotation. Local coupling and yaw standard deviations are 10.26 MPa/K
and 4.304 mrad. Synthetic prescribed strain, local result, no fixture
or uncertainty in reference properties.

按上列路径给温变刚度导数矩阵的上三角元素，slope_scales 用正的 Pa/K
增量。旋转前按该导数的坐标系成对更新对称项，仍逐次检查温区端点正定。
10 mm 合成立方体参考模量 70 GPa，泊松比 0，膨胀 10⁻⁵/K。辨识局部
xx、yy 子矩阵及偏角。升温 10 K 全约束时，测两法向力和剪力，假定独立
1 N 标准差。等热应变只能测得两个行和，四参数秩三。按真实行和、零交叉
项起算，留出降温 15 K 且 y 向 −100 微应变时剪力偏 −9.743 N。再测升温
10 K 且 x 向 +200 微应变时的三力，恢复对角项 −1、+0.5，交叉项 +0.15
GPa/K，偏角 +30°。交叉项和偏角的局部标准差分别为 10.26 MPa/K、
4.304 mrad。指定应变精确，未计夹具及参考材料参数不确定度，未实测。

## Calibrate a transmitting window · 透射窗标定

```sh
python benchmarks/window_fit.py
python benchmarks/window_fit.py --emit both | os-physics --analysis identify - --fields estimates,std,holdout/0
```

For [transmission](transmission.md) bind signed `dn_per_K` and
`case/materials/name/alpha_per_K` with separate names and positive
increments under slope_scales. Observe the entrance, exit and signed
path terms in metres under samples/i, or aperture piston_m, residual_m/i
and angle_rad/j for total, thickness and thermo_optic under readout.
Snapshot paths may start with snapshots/i. Optical path components are
model outputs. Use independent measurements or account for shared noise
when comparing them.

The synthetic 4 mm pane at index 1.5 warms by 10 K in index 1. Measuring
80 nm net path identifies only dn/dT + 0.5 α. With a 2000 K/m lateral
gradient, the quadratic air prediction is still +16 µrad for every
such pair. Change only the exterior index to 1.25 and the ambiguity
matters. One admissible fit predicts −3.2 µrad against −19.2 µrad.
Adding 800 nm independent thickness change recovers (−8,20)×10⁻⁶/K.
Assume 1 nm path, 4 nm thickness and 0.2 µrad independent errors.
The immersion prediction then gives −19.2 ± 0.302 µrad including sensor
noise. In air the linear and quadratic discretizations give −11.664
and +16 µrad with parameter standard deviations 0.243 and 0.2 µrad.
The uncertainty excludes mesh bias. Exterior index changes are optical
only, with identical temperature and loading conditions. No measurements.

透射窗可绑定 dn_per_K 和 case/materials/name/alpha_per_K，用不同参数名，
在 slope_scales 给正增量。观察各光线的入、出面位移及有符号光程项，或
孔径的活塞、残余和角度。快照路径可加 snapshots/i 前缀。模型分量若非
独立测量须处理共同误差。

4 mm 合成窗折射率 1.5，外界折射率 1，升温 10 K。净光程 80 nm 仅约束
dn/dT + 0.5 α。横向梯度 2000 K/m 时二阶模型在空气中始终给 +16 µrad，
但外界折射率改为 1.25 后，一组可行参数给 −3.2 µrad，实际解析值
−19.2 µrad。加入独立测厚 800 nm 后恢复 (−8,20)×10⁻⁶/K。假定光程、
厚度、角度的独立误差为 1 nm、4 nm、0.2 µrad，留出预报 −19.2 µrad，
含测量的标准差 0.302 µrad。空气中一、二阶各为 −11.664、+16 µrad，
参数标准差仅 0.243、0.2 µrad，未含网格偏差。只改变外界光学折射率，
保持相同热和机械条件，未实测。

## Compare proposed measurements · 比较候选观测

```sh
python benchmarks/window_design.py
python benchmarks/window_design.py --emit | os-physics --analysis identify - --fields rank,designs/thickness
```

Given forecasts, add a list `designs`. Each design has a unique name and
rows. A row selects the zero-based forecast output index and specifies
positive sigma in that row's unit. Optional shared loadings may match
existing calibration sources. A design can also supply a correlation
matrix between its new measurements. Repeated indices represent separate
measurements. Each design independently augments the original training
Jacobian at the same fitted parameters. No predicted value becomes a
training observation. The augmented error model includes shared offsets
across existing and proposed readings. The output for each design reports
rank and singular values. Full rank adds parameter standard deviations
and covariance of all forecast signals, excluding future measurement
noise. This is a local planning estimate. For a rank-deficient baseline,
repeat with different admissible parameter choices before selecting sensors.

With only net path measured in the preceding window, repeating path
leaves rank one. One independent 4 nm thickness instrument gives rank
two and 226.27 nrad parameter uncertainty on the immersed angle. Two
independent instruments reduce this to 195.96 nrad. At correlation 0.9
the result is 223.43 nrad. Synthetic error assumptions only.

给出 forecasts 后可添加 designs 列表。每项给唯一名称 name 及 rows，
各行按 index 选预报输出（从零开始），给同单位正标准差 sigma。可用
shared 关联原标定误差，或给设计内新增观测的 correlation。重复下标
代表多次测量。逐个方案在同一拟合点扩充原训练雅可比，保留跨观测共同
偏差，不把预报值当成观测。返回秩和奇异值，满秩另给参数标准差与全部
预报信号的协方差，不含未来测量噪声。仅局部估计，原拟合秩不足时应换
不同可行参数检查选点。

上例只测过净光程，再测一次仍秩一。增设单个独立 4 nm 测厚通道后秩二，
浸没角度的参数标准差 226.27 nrad。两个独立通道为 195.96 nrad；若相关
系数 0.9 则为 223.43 nrad。均为假定噪声。

## Separate pressure and temperature index changes · 区分压力光学和热光系数

```sh
python benchmarks/pressure_fit.py
python benchmarks/pressure_fit.py --emit both | os-physics --analysis identify - --fields estimates,std,holdout/2
```

Bind `pressure_optic/dn_per_Pa` with a signed initial derivative and
positive slope_scales increment in 1/Pa. The
[pressure model](transmission.md#hydrostatic-sensitivity--静水压力敏感性)
checks the pressure range at each trial. Additional observations include
samples/i/mean_pressure_Pa, samples/i/pressure_path_m and readout/pressure
components. Distinguish stress-free temperature derivative t from
fixed-temperature hydrostatic derivative h. Positive pressure is compression.

For a 4 mm pane, ν = 0, E = 70 GPa, n = 1.5, prescribed axial strain e
and temperature change d, the signed path per thickness between fixed planes is

    t d + (n − ambient_index) e + h E (α d − e)/3.

A free pane takes e = α d. Measure +10 K paths in air for free and
axially locked conditions. These constrain t + 0.5α and t + hEα/3.
Only rank two is possible. One solution at (−5×10⁻⁶, 14×10⁻⁶, 5.102×10⁻¹²)
fits the −8 K locked path exactly too. The −8 K free holdout with exterior
index 1.25 misses by −48 nm. Prescribing e = −100 µstrain at −8 K in
air gives −45.714 nm error against a zero path change. A separate free
thickness reading at +10 K resolves (−8×10⁻⁶, 20×10⁻⁶, 10⁻¹¹) in
1/K, 1/K and 1/Pa. Independent 1 nm path and 4 nm thickness errors
give local h standard deviation 9.49×10⁻¹⁴/Pa and preloaded prediction
standard deviation 1.275 nm including the meter. Synthetic, known E and
imposed strains. No birefringence, deviatoric response or experimental data.

按上述路径绑定定温压力系数 h，初值可带符号，slope_scales 用正的
1/Pa 增量。温度系数 t 指无应力热光系数，压力以压缩为正，试算逐次
检查适用域。可读取平均压力、压力光程及压力分量的孔径读数。

4 mm 窗片在空气中均匀升温 10 K，自由和轴向限长两组光程仅给两个独立组合。
一组错误参数在降温 8 K 的限长留出仍完全吻合，改为外界折射率 1.25 的
自由窗后偏 −48 nm，空气中给定 −100 微应变后偏 −45.714 nm。补充升温时的
独立自由厚度变化才满秩，恢复上述三参数。假定光程 1 nm、测厚 4 nm 独立误差，
h 局部标准差 9.49×10⁻¹⁴/Pa，预压工况含仪表标准差 1.275 nm。合成，模量和
应变已知，未考虑偏应力、双折射及实测误差。

## When force control still misses the modulus · 力控下仍不可辨识的模量

```sh
python benchmarks/pressure_design.py
python benchmarks/pressure_design.py --emit cancel | os-physics --analysis identify - --fields rank,designs/air,designs/immersed
```

Allow E to vary by binding `case/materials/name/E_Pa` in transmission.
In the preceding ν = 0 calibration the independent thermal length and
two paths constrain only t, α and the product hE. At reference temperature,
compress the pane with known axial pressure P = 6 MPa. The hydrostatic
pressure is P/3. For external index nₐ the optical change per thickness is

    (P/E) [hE/3 − (n − nₐ)].

At hE = 0.7, a proposed air path increases rank from three to four.
At hE = 1.5 and n = 1.5 that path vanishes in air for every E along the
unresolved direction. The same proposal keeps rank three. A 56 GPa
solution fits the air reading but misses a holdout at nₐ = 1.25 by
+21.429 nm. That readout or independent shortening both restore rank.
Adding the latter with 4 nm standard deviation recovers E = 70 GPa
(0.817 GPa local uncertainty) and h = 2.143×10⁻¹¹/Pa. Both optical
measurements stay held out in this check. Synthetic ideal loading,
no pressure calibration error or non-hydrostatic index response.

透射窗允许绑定杨氏模量。在上节泊松比为零的例子中，自由测厚和两组热致
光程只确定 t、α 及 hE。参考温度下给 6 MPa 轴压，静水压力为其三分之一。
当 hE=0.7，增加空气中压缩光程可使秩从三升四。若 hE=1.5、窗折射率
1.5，在空气中上式沿不可辨识方向恒为零，增加该读数仍秩三。56 GPa 的
拟合解吻合空气读数，但外界折射率 1.25 时偏 +21.429 nm。换外界介质或
增加独立压缩位移均可恢复满秩。加入标准差 4 nm 的压缩位移，保留两个
光程作留出，恢复模量 70 GPa（局部标准差 0.817 GPa）及压力系数
2.143×10⁻¹¹/Pa。合成理想载荷，未计压力标定误差及偏应力光学效应。

## Load meter and strain gauges · 载荷表与应变片

```sh
python benchmarks/window_gauge.py
python benchmarks/window_gauge.py --emit both | os-physics --analysis identify - --fields rank,estimates,std
```

Bind a positive pressure under `case/anchors/name/pressure_Pa` in a
transmission model. Observe that input directly using
`input/case/anchors/name/pressure_Pa` with an independent pressure
reading in Pa. Give the load a distinct name from modulus. Keep the
same name across experiments only if the actual pressure is shared.
Gauges defined on the underlying part appear under
`strain_gauges/name/strain` for transmission. In assembly use
`structure/strain_gauges/name/strain`. Both also support snapshots/i
prefixes and free_strain, elastic_strain or stress_Pa. Use strain
as a dimensionless fraction. A calculated stress is not an independent
sensor if derived from strain with the same unknown material parameters.

In the cancellation case above, treat applied pressure as uncertain.
A side gauge along z sees −P/E. Without a load meter, scaled pressure,
stiffness and inverse pressure sensitivity still fit all the calibration
observations. A pressure reading alone also leaves rank four of five.
For ν = 0 a transverse gauge adds no information. A 45° gauge sees
half the axial strain. Either the axial or diagonal channel together
with the meter restores rank five. With 60 kPa and 1 microstrain
independent uncertainties, the axial option recovers 70 GPa with local
standard deviation 1.076 GPa. Both air and immersion optical readings
remain held out. Synthetic ideal force and strain sensing.

透射窗可绑定命名面上的正压，用 input/ 前缀观测独立压力表读数，单位 Pa。
载荷与模量用不同名称，跨工况仅实际压力相同时才共用参数。透射窗及装配
均可按上列路径读取应变片，支持快照。应变输入无量纲；由同一应变和未知
材料参数计算的应力不宜作为独立观测。

在上节抵消工况把压力也视为未知。沿 z 的侧贴片给 −P/E，缺少压力表时
同时缩放压力、模量并反向缩放压力光学系数仍符合标定值。只有压力表也
仅秩四。泊松比零时横向片无新增信息，45° 片读出一半轴向应变。轴向或
45° 片与压力表结合均恢复秩五。压力和应变独立标准差 60 kPa、1 微应变
时，轴向方案恢复 70 GPa，局部标准差 1.076 GPa。两种外介质的压力光程
都留出验证，合成理想传感器。

## Unknown Poisson ratio · 泊松比未知时

```sh
python benchmarks/poisson_gauges.py
python benchmarks/poisson_gauges.py --emit lateral | os-physics --analysis identify - --fields fit_coordinates,estimates,std
```

For isotropic elasticity bind `structure/materials/i/nu` in assembly
or `case/materials/name/nu` in transmission. A signed starting value
must satisfy −1 < ν < 0.5. The optimizer and rank calculation use
`nu_logit`, the change in log((1 + ν)/(0.5 − ν)). Estimates, covariance
and profile values use the physical ratio. No slope scale is needed.
Near a stability limit check conditioning and convergence independently.

Relaxing the zero Poisson ratio assumption in the load-meter case
leaves rank five of six. A side gauge parallel to z measures −P/E.
The transverse gauge now resolves ν through +νP/E. A 45° gauge gives
(ν−1)P/(2E). For ν = 0.25 and independent 1 microstrain errors, the
axial plus transverse pair gives local standard deviation 0.01203,
versus 0.02492 for axial plus diagonal. This comparison assumes exact
gauge orientations, uniaxial stress and the synthetic thermal conditions
above. A tilted or bonded gauge may require an additional measurement.

各向同性实体可按上述路径辨识泊松比，初值允许负数和零，须在 (−1,0.5)
内。优化与秩计算采用上述对数比增量，参数、协方差和剖面按物理泊松比给出，
不需另设尺度。临近稳定性极限要核查条件数与收敛性。

放开上例泊松比后仅轴向应变片和压力表使六参数秩五。横向片现在可通过
+νP/E 区分泊松比，45° 片则给 (ν−1)P/(2E)。合成 ν=0.25，独立标准差
各 1 微应变时，轴向加横向的局部标准差 0.01203，轴向加 45° 则为
0.02492。假设单轴受力、贴片方向精确，未计粘接误差，未实测。

### Gauge mounting angle · 应变片安装角

```sh
python benchmarks/gauge_angle.py
python benchmarks/gauge_angle.py --emit rosette | os-physics --analysis identify - --fields rank,estimates,std
```

A planar strain gauge accepts an optional signed `offset_rad`. It rotates
the nominal axis and any rectangular footprint about the center by the
right-hand rule around the outward normal, independent of triangle winding.
All supporting faces must share one oriented plane. Coverage is checked
again after rotation. Bind an explicit scalar in
`case/strain_gauges/name/offset_rad` (transmission) or
`structure/strain_gauges/name/offset_rad` (assembly). Use the same parameter
for a common mounting error. Check alternative branches with a profile scan.
Local rank does not resolve the π periodicity. Keep the starting point
near the surveyed orientation and check the trial footprints stay covered.

On the −y side of the synthetic pane, θ runs from z toward x, so a positive
offset δ gives ε = (P/E)[ν sin²(θ−δ) − cos²(θ−δ)]. With δ = 0.15 rad,
assuming a perfectly aligned pair returns 72.01 GPa and ν = 0.22846.
The air holdout still agrees because the pressure and thickness terms
cancel, while the immersed path is 2.39 nm low. Freeing δ leaves rank
6/7. Adding the 45° reading recovers 70 GPa, ν = 0.25 and δ with local
standard deviation 0.01109 rad. This assumes ideal common rotation and
independent 1 microstrain errors, without adhesive transfer or real data.

平面应变片可给有符号的 `offset_rad`，按外法线右手定则转动名义测量轴，
矩形栅区同步绕中心旋转并重新检查覆盖。支承面必须共面且外法线一致，
不依赖三角形绕序。上述路径显式给角度，多个栅可共享同一辨识参数。
相隔 π 的方向等效，局部秩无法排除多解，初值宜根据安装测量给定，
试算过程也要保证覆盖。

合成玻璃片 −y 面按上式独立生成应变。漏计 0.15 rad 偏角时，两栅给出
72.01 GPa 和 ν=0.22846。压力与厚度项抵消使空气工况仍吻合，浸没留出
光程偏低 2.39 nm。放开偏角后秩为 6/7，加 45° 栅恢复 70 GPa、ν=0.25
和偏角，后者局部标准差 0.01109 rad。假设各栅共同转动、独立误差各
1 微应变，未模拟粘接传递，未实测。

### Gauge zero and apparent thermal strain · 零偏和表观热应变

```sh
python benchmarks/gauge_drift.py
python benchmarks/gauge_drift.py --emit both | os-physics --analysis identify - --fields rank,estimates,std
```

In a gauge definition add, for example,
`"calibration":{"source":"synthetic bridge","zero_strain":3e-6,"drift_per_K":-2e-6,"range_delta_K":[-10,15]}`.
The extra output `indicated_strain` equals total geometric `strain` plus
`zero_strain + drift_per_K * delta_K`. The temperature change is relative
to the structural reference and averaged over the grid. The entire
clipped grid must stay in range, including each triangle corner.
The linear correction models an additive instrument response. It leaves
stresses and geometric strain unchanged. Bonding, gauge factor errors,
self-heating and hysteresis are outside this model.

Bind `calibration/zero_strain` and `calibration/drift_per_K` under the
same gauge paths as the angle above. Both are signed. The optimizer
uses microstrain increments for zero and requires a positive
`slope_scales` entry for drift. Inputs, estimates and covariance remain
in strain and strain/K. A single parameter cannot serve as both material
expansion and gauge drift. Avoid counting a fitted zero again as shared noise.

In the synthetic free coupon at ΔT = 0, 5, 10 K, the gauge measures
only the sum of expansion and drift plus a constant zero. Rank is 2/3.
Locking both x ends at ΔT = 10 K isolates the instrument contribution,
recovering 20 µstrain/K expansion, 3 µstrain zero and −2 µstrain/K drift.
Cooling to ΔT = −10 K in both fixtures is held out. The standard
uncertainty of each slope is 0.1354 µstrain/K given independent
1 µstrain errors, exact temperature and ideal supports.

在应变片中增加上例标定字段后，`indicated_strain` 为几何总应变加零偏和
温漂项，温升相对结构参考温度并按栅区面积平均。裁剪后的每个三角形顶点
都须落在标定温升范围内。上述应变片路径下可分别绑定两个有符号参数。
零偏按微应变增量优化，温漂需给正尺度，输入、结果和协方差均用应变及
应变每开尔文。零偏不要再计作共享噪声。标定不改变实体应力应变，
未含粘接、灵敏系数误差、自热与迟滞。

自由试片升温 0、5、10 K 只能辨识零偏和两个斜率之和，秩 2/3。
补充两端沿 x 限长升温 10 K 后恢复膨胀 20 微应变/K、零偏 3 微应变和
温漂 −2 微应变/K。两种夹持方式各降温 10 K 留出。合成数据假定温度
精确、约束理想、各读数独立标准差 1 微应变，两斜率标准差均为
0.1354 微应变/K，未实测。

### Uncertain stress-free temperature · 无应力参考温度的不确定度

```sh
python benchmarks/gauge_reference.py
python benchmarks/gauge_reference.py --emit common | os-physics --analysis identify - --fields rank,std
```

Bind `reference_K` for assembly or `case/thermal/reference_K` for
transmission as a positive temperature. Prefix either path with `input/`
to include the corresponding thermometer observation once. This changes
the common datum for structural expansion and any gauge drift. With
transmission, that datum also defines the supplied index and optical path
reference. Use only where those references coincide. Separately specified
conductivity and capacity reference temperatures stay fixed. Respect the
temperature domains of all laws throughout the fit.

Each of four training runs has one unknown uniform bath temperature,
shared by its fixed nodes and measured once. A fifth reading measures
the reference at mounting. With independent repeatability of 0.02 K and
a shared additive error of 0.2 K, the offset cancels in each training
temperature difference. Measuring the reference with an independent
probe of the same accuracy removes that cancellation. The local
expansion uncertainty rises from 0.145 to 0.584 µstrain/K, while the
locked cold prediction uncertainty from fitted parameters rises from
2.36 to 11.28 µstrain. The cold baths are independently known exactly.
These synthetic values assume stable offsets. The test also solves
the nine-reading linearized covariance directly in µstrain and K.

上述两种模型的参考温度按正数绑定。加 `input/` 前缀可输入安装时的独立
测温记录一次。此值共同定义结构膨胀和应变片温漂的基准，透射模型还
同时用作折射率和光程变化的基准，须确认实际基准一致。另给的导热率、
热容参考温度仍固定。拟合全过程须满足所有材料和传感器的适用域。

四个训练工况中，每个热浴共用一个未知温度且各测一次，另测一次安装
参考温度。各次重复性 0.02 K，稳定共同偏差标准差 0.2 K。同一支温度计
测量时共同偏差在温差中抵消，改用同精度独立参考温度计后，膨胀系数
局部标准差从 0.145 增至 0.584 微应变/K，限长降温预测的参数标准差从
2.36 增至 11.28 微应变。合成降温热浴假定精确，测试另用九个读数的
线性化方程直接核对协方差，未实测。

## Restraint across temperatures · 限长杆多温度辨识

```sh
python benchmarks/coupon_fit.py --single | os-physics --analysis identify - --fields rank,std
python benchmarks/coupon_fit.py | os-physics --analysis identify - --fields estimates,std,holdout
```

A [material_table coupon](material_table.md#correlated-restraint-loads--限长反力的相关误差)
can bind `restraint/mount_K/i`, `restraint/final_K/i` and `restraint/area_m2/i`
for coupon index i. Observe any such input with prefix `input/`, or use
`restraint/reaction_N/i` and `restraint/free_strain/i`. Keep perturbations
and optimizer trials within the table. The example explicitly transfers
each force loading from shared_N into shared at a fixed nominal point
(96 K and 102 mm²). Do this once for all training and check conditions
with the same source names. Exclude fitted mounting uncertainty from
these sources. Each force has additional independent 1 N standard error.

The single 83 K run starts at one exact solution with rank one and
no unique area or mounting temperature. For training at 83, 97 and 109 K
the estimated mount and area are 94.984 K and 100.205 mm², with local
standard errors 0.074 K and 0.713 mm². Independent synthetic loads use
95 K and 100 mm² in the original correlations. At 117 K the fit errs by
−4.707 N. The shared calibration partly cancels in this prediction error
(standard deviation 2.933 N). The test checks dense generalized least
squares in area and area/L(mount). Unknown force gain would confound the
area. The assumed sensor errors exclude approximation bias.

限长杆的安装温度、终温、截面积按上列路径绑定或加 input/ 前缀观测，
还可观测反力和自由应变。试探点须在表内。上例将 96 K、102 mm² 标称点
的 shared_N 逐项复制到各反力观测的 shared，训练与留出工况共用同名误差源。
安装温度已参与拟合，不再作为共同扰动。另设每次反力独立标准差 1 N。
单独 83 K 从一个精确解开始，秩为一，无法同时确定安装温度和截面积。
用 83、97、109 K 三次读数则估计为 94.984 K、100.205 mm²，局部标准差
0.074 K、0.713 mm²。合成真值使用原相关式、95 K 和 100 mm²。117 K
留出偏差 −4.707 N，公共校准误差部分抵消后预测误差标准差 2.933 N。
测试另用面积与面积除以安装长度比作线性参数复核。未知测力增益与截面积
混淆，误差假设不包括模型近似偏差。

### Replay a coupon fit · 限长杆回放

```sh
work=$(mktemp -d)
python benchmarks/coupon_fit.py > "$work/case.json"
python -m os_physics.project "$work/case.json" --settings studies/record_coupon.json --revision "$(git rev-parse HEAD)" --record "$work/fit.json"
python -m os_physics.project "$work/fit.json"
```

With a matching local installation, replay refits both parameters and
checks rank, held-out error and its standard deviation. The supplied
tolerances check numerical repeatability only.
用与提交匹配的安装版重新拟合两个参数，并核查秩、留出误差及其标准差。
设置中的容差仅用于检查数值重复性。

### Load-cell gain and section · 测力增益与截面积

```sh
python benchmarks/coupon_gain.py --anchor none | os-physics --analysis identify - --fields rank,profiles
python benchmarks/coupon_gain.py --anchor gain | os-physics --analysis identify - --fields rank,estimates,std
python benchmarks/coupon_gain.py --anchor area | os-physics --analysis identify - --fields rank,estimates,std
```

Bind a positive dimensionless `restraint/force_gain` g shared by all
temperatures. Observe `restraint/indicated_N/0` for the first coupon.
For section A the indicated load is proportional to gA. No number of
these thermal loads separates the factors. In the synthetic example the
rank is two for three parameters. Fixing g at 1, 1.02 or 1.04 and
refitting gives the same χ² and gA = 102.209 mm². Ignore individual
area and gain estimates in that case.

Supply a single independent gain measurement at
`input/restraint/force_gain` (1.02 with standard deviation 0.002)
to obtain A = 100.205 ± 0.739 mm². Alternatively measure
`input/restraint/area_m2/0` (100 ± 0.2 mm²) to get g = 1.02209 ± 0.00755.
Both recover rank three. All ± denote one local standard deviation.
For an independent anchor x and p = gA the other factor has variance
Var(p)/x² + p² Var(x)/x⁴ to first order. The test fits p and p/L(mount)
by linear generalized least squares to verify both variances. Frozen
noise loadings, constant gain and zero offset are assumed.

按上列路径绑定各温度共用的正无量纲增益 g，并观测首个试件的示值。
截面积 A 与增益只以乘积出现，增加温度工况也无法拆分。合成三参数
辨识仅秩二，固定 g 为 1、1.02 或 1.04 后重拟合均得相同 χ² 和
gA = 102.209 mm²。此时不能单独解读面积、增益。独立标定一次增益
1.02 ± 0.002 得面积 100.205 ± 0.739 mm²；改为独立测量一次面积
100 ± 0.2 mm² 得增益 1.02209 ± 0.00755。两者均恢复秩三。± 为局部
标准差。测试用线性广义最小二乘拟合乘积及乘积除以安装长度比，
再用上式核查方差。假定噪声载荷固定、增益恒定、无零点偏移。

### Tare extrapolation · 零点外推

```sh
python benchmarks/coupon_tare.py --repeat | os-physics --analysis identify - --fields estimates,std,holdout
python benchmarks/coupon_tare.py | os-physics --analysis identify - --fields estimates,std,holdout
work=$(mktemp -d)
python benchmarks/coupon_tare.py > "$work/case.json"
python -m os_physics.project "$work/case.json" --settings studies/record_tare.json --revision "$(git rev-parse HEAD)" --record "$work/tare.json"
python -m os_physics.project "$work/tare.json"
```

Bind signed `restraint/tare/zero_N` and `restraint/tare/drift_N_K`,
giving the latter a positive N/K scale in slope_scales. Measure
`restraint/unloaded_N/0` independently of `restraint/indicated_N/0`
at the same sensor temperature. The example holds gain and area fixed.
Synthetic zero is −3 N at 95 K and drift is +0.4 N/K. The load cell
visits 90, 95, 100 K while coupons are at 83, 97, 109 K. Without unloaded
references, linear interpolation in inverse mounting length ratio would
require a ratio of 0.995718, below the fitted range. That fit is unresolved.

| Two independent 0.5 N checks / 两次独立零载检查 | Drift / 漂移 (N/K) | Held-out error / 留出偏差 (N) | Prediction error SD / 预测误差标准差 (N) |
|---|---:|---:|---:|
| 95 K twice / 复测 | −0.097 ± 1.518 | −11.022 | 18.073 |
| 90 and 100 K / 两温 | +0.399 ± 0.071 | +1.144 | 19.809 |

The held-out sensor is at 115 K and the coupon at 117 K. The split
checks improve drift precision and reduce this particular discrepancy.
Shared errors cancel less in the prediction contrast, so its standard
deviation rises. The test solves a separate linear generalized least
squares system and propagates the full training and check covariance.
All assumptions are synthetic with exact sensor temperatures and linear
drift extending beyond the calibration span.

按上述路径同时绑定有符号零点和漂移，漂移在 slope_scales 中给正的
N/K 尺度。相同传感器温度下独立取得零载示值和加载示值。假设面积和增益
已知，95 K 零点 −3 N，漂移 +0.4 N/K。试件 83、97、109 K 时传感器为
90、95、100 K。没有零载读数时，按安装长度比倒数线性插值要求长度比
0.995718，低于拟合范围，无法求解。两种标定各有两次独立读数，标准差
0.5 N。留出时传感器 115 K、试件 117 K。两温标定改善漂移精度并减小本例
偏差，但共同误差抵消减少，预测误差标准差略升。测试用独立线性广义最小
二乘复核训练及留出协方差。均为合成输入，假定传感器温度精确、漂移在
标定范围以外仍为线性。

### Gap and compliance / 间隙与柔度

```sh
python benchmarks/stop_fit.py | os-physics --analysis identify - --fields estimates,std,holdout
python benchmarks/stop_fit.py --start-um 3 | os-physics --analysis identify - --fields rank,chi_square
```

Bind explicit `structure/stops/i/gap_m` and `stiffness_N_m3` in
assembly experiments. Both fit in positive log coordinates. Keep a
known zero clearance fixed. Observe normal_force_N, force_N components
or moment_Nm components in `structure/stop_resultants/i` or
`structure/roller_resultants/i`, and energy_J for elastic stops.
Prefix with `snapshots/j/` for selected states (j indexes the returned
list). Force, moment and energy from the same sensor can be redundant.

Independent 1 N synthetic readings at 6 K and 10 K rise recover 1 µm
clearance and 5e12 N/m³, with local standard deviations 4.63 nm and
3.38e10 N/m³. The held-out z moment at 8 K is −3.94906 N m, and the
3 K stop opens. Starting at 3 µm leaves all runs open. The local
Jacobian vanishes and chi-square exceeds 100000 even though the
optimizer terminates. Check multiple starts, load range and residuals.
Near opening the contact law has a kink and local covariance can fail.

装配体以正值对数坐标辨识显式间隙和刚度，零间隙须固定。观测可取导轨或
限位法向力、力及力矩分量，弹性限位还可取储能。快照编号为输出列表下标。
同传感器推得的力、矩和能量可能冗余。合成 6、10 K 两个温升的读数各取
独立 1 N 标准差，反演间隙 1 µm 和刚度 5e12 N/m³，局部标准差分别
4.63 nm、3.38e10 N/m³。留出 8 K 时 z 力矩 −3.94906 N m，3 K 时
开离。初值 3 µm 时全程开离，局部秩为零，卡方超过十万。应核查不同初值、
载荷覆盖和残差，切换点附近线性协方差可能失效。

### Range effects · 量程影响

```sh
for flags in "--linear --repeat" "--linear" "--repeat" ""; do
    python benchmarks/cell_linearity.py $flags | os-physics --analysis identify - --fields holdout/0/error,holdout/1/error
done
```

The synthetic cell adds 3×10⁻⁶ F² N for F in N over ±3000 N. Compare
ignoring this term (`--linear`) with including the known coefficient.
A common probe error of 0.5 K and a 0.3 K component shared with the
material calibration enter both loaded and unloaded readings. Freeze
loadings at nominal 0.4 N/K drift. The cold holdout uses an 81 K coupon
and 82 K sensor, alongside the previous hot holdout. Values are predicted
minus synthetic indication, in N.

| Model / 模型 | Zero checks / 调零 | Hot / 热 | Cold / 冷 | Worst absolute / 最大绝对值 |
|---|---|---:|---:|---:|
| Linear / 线性 | 95 K twice | +1.684 | −6.868 | 6.868 |
| Linear / 线性 | 90, 100 K | −12.379 | −1.980 | 12.379 |
| Quadratic / 二次 | 95 K twice | −11.513 | +6.995 | 11.513 |
| Quadratic / 二次 | 90, 100 K | +1.106 | +2.617 | 2.617 |

Minimizing the largest observed absolute discrepancy selects repeated
checks under the linear model and two temperatures under the quadratic
model. Even the signs reverse. These two synthetic cases do not establish
a general ranking. Compare prediction_std before judging significance.

合成传感器在 ±3000 N 量程内叠加上述二次项。--linear 忽略该项。
共同测温误差 0.5 K，另有与材料校准共用的 0.3 K 分量，均影响加载及
零载读数。按标称漂移 0.4 N/K 固定误差系数。热端沿用上例，冷端试件
81 K、传感器 82 K。表为预测减合成示值，单位 N。若按两次留出偏差
最大绝对值最小选型，线性模型偏向重复调零，二次模型偏向两温调零，
冷热偏差符号也翻转。仅为两例合成结果，应结合 prediction_std 判断。

### Retry detached starts / 脱开初值与重试

```sh
python benchmarks/stop_fit.py --start-um 3 --retry-um 1.1 | os-physics --analysis identify - --fields starts,selected_start,holdout
```

Optional `additional_starts` is a nonempty list of partial overrides
to `initial`, in physical units. Each starts independently. Index zero
is the initial point. The lowest training chi-square wins, with the
first retained on exact ties. Holdouts and forecasts are evaluated
only for the selected solution. Parameter names and coordinate domains
must be valid. A failed forward run, for example outside the fitted
material interval, records its reason. All failures raise an error.
Inspect rank even for solved rows. Multiple starts cannot guarantee a
global optimum. Covariance, profiles and evaluation count in the main
report describe the selected fit only.

`additional_starts` 非空列表中每项用物理单位独立覆盖部分初值。编号零为
原始初值，按训练卡方最小选取，完全相同时保留在先者。只对选中解计算留出
及预测。参数名与坐标域必须有效，越出材料表等求解失败保留原因，全部失败
时报错。合成限位 3 µm 初值停在秩零、卡方约 234795，1.1 µm 初值达到
满秩且卡方接近零。仍需检查各解秩和残差，不能保证全局最优。主报告协方差、
剖面和求值次数均针对选中解。

## Does the probe calibration transfer? / 探头标定能否外推？

```sh
python benchmarks/window_lag_fit.py | os-physics --analysis identify - --fields estimates,std,holdout
python benchmarks/window_lag_fit.py --fraction .25 | os-physics --analysis identify - --fields estimates,std,holdout
```

In transient assembly models bind a positive
`thermometers/name/readout/tau_s` in seconds. Observe
`thermometers/name/readout/windows/i/mean_K` or
`thermometers/name/readout/history_K/i` in kelvin. Supply any
correlation between overlapping observations. See the [passive
readout](assembly.md#thermometer-readout--温度计示值).

Prescribe all nodes starting at 300 K. Train on the second half of a
10 s ramp at +1 K/s. Hold out the second half of a separate 2 s ramp
at −4 K/s. The analytical mean follows by integrating the unit ramp
response t − τ(1 − exp(−t/τ)). With independent assigned 20 mK
standard deviations the pure 2 s probe gives 2.000 ± 0.023 s.
Mixing in 25% of an 8 s response yields 2.907 ± 0.028 s and an exact
training fit, yet overpredicts the withheld reading by 0.153 K
(6.75 prediction standard deviations). One fitted window has zero
residual degrees of freedom. The narrow local interval excludes model
discrepancy. This prescribed-temperature check isolates the indicator.

瞬态 assembly 可绑定上述正时间常数（秒），观测窗口均值或示值历史（K）。
重叠观测的相关性需另行输入。全部节点从 300 K 起，训练用 +1 K/s 升温
10 秒的后半窗，留出用独立 −4 K/s 降温 2 秒的后半窗。解析积分单位斜坡
响应，假设独立标准差 20 mK。纯 2 秒探头估得 2.000 ± 0.023 秒。
混入 25% 的 8 秒响应后，单时间常数拟合得 2.907 ± 0.028 秒，训练残差
仍为零，但留出高估 0.153 K，约为预测标准差的 6.75 倍。单窗拟合无剩余
自由度，局部区间未含模型偏差。该合成对照指定温度，仅检验示值。

## Loaded thermometer / 有热负载的温度计

For thermal networks bind a free transient node's `capacity_J_K/i` (J/K),
`links/j/2` or scalar `convection/k/1` (W/K) in positive log coordinates.
A bath conductance can represent a massless lead to a known temperature.
Use `python -m benchmarks.probe_joint` or
`python -m benchmarks.probe_joint --emit | os-physics --analysis identify - --fields estimates,std,holdout`.
The latter selects the three-parameter fit. DOP853 integrates the same
two energy balances independently of the exponential network solver.
No random noise is added. Standard deviations assume independent 20 mK
errors and exact coupon capacities, powers and baths.

Fit the probe at 10 and 14 s on 2 and 4 J/K coupons after 10 s at 2.6 W.
With no leak the relative local uncertainties on C and G are 1.46% and
2.76%. Omitting a 0.01 W/K lead biases C from 0.4 to 0.565 J/K and G
from 0.2 to 0.285 W/K. On a separate 3 J/K coupon at 4 W for 7 s
with a 295 K lead bath the model reads high by 0.304 K at shutoff
and 0.536 K after another 8 s. Fitting the lead restores both readings
within 0.1 µK but raises local C uncertainty to 5.37%. Local rank
does not establish uniqueness or validate the physical assumptions.

热网络可联合拟合瞬态自由节点热容、连接热导及标量热浴热导（正值对数坐标）。
引线视作接到已知温度的无热容热路。独立 DOP853 生成合成示值，未加噪。
2、4 J/K 试块各加热 2.6 W 共 10 秒，取 10、14 秒示值。假设独立
20 mK 标准差，其余输入准确。漏掉 0.01 W/K 引线时，另取 3 J/K 试块、
295 K 热浴、4 W 加热 7 秒，停热时和再过 8 秒分别高估 0.304、0.536 K。
纳入引线后两处误差小于 0.1 µK，热容局部相对标准差从无漏热的 1.46%
增至 5.37%。仅验证同方程不同积分方法，未证明唯一或实测有效。

### Nonlinear refits / 非线性重拟合

Run `python -m benchmarks.probe_refits` for every fit. Give each of four
training readings an independent equiprobable ±20 mK error, keeping both
holdout values exact. Refit C, G and lead conductance for all 16 combinations.
At shutoff and after cooling the prediction standard deviations are 45.10
and 67.86 mK (local parameter propagation 45.09 and 67.82 mK). In a
separate two-point study shift all assumed bath temperatures together
by ±0.5 K, including the holdout bath, with exact observations.
The final errors are +58.64 and −78.01 mK. These illustrative discrete
distributions give no Gaussian coverage guarantee. An unresolved fit
suppresses the aggregate.

四个训练读数各独立等概率偏移 ±20 mK，留出值固定。16 种组合分别重拟合三参数，
停热和冷却后预测标准差为 45.10、67.86 mK，仅计参数传播的线性近似为
45.09、67.82 mK。另案示值准确，所有工况的假定热浴温度共同偏移 ±0.5 K，
末时刻误差分别为 +58.64、−78.01 mK。离散假设不保证高斯覆盖率，有未解项时不汇总。

### One extra reading / 补测一次

Run `python -m benchmarks.probe_designs` or save the full input and
result via `python benchmarks/replay_instruments.py --case probe_designs --save ../probe-record`.
For the final cold-bath prediction above, one independent 20 mK
measurement after 4 s cooling on the light coupon at a known 310 K
lead bath reduces local prediction uncertainty from 67.82 to 26.16 mK.
Keeping the bath at 300 K and waiting 20 s instead gives 27.69 mK
(light) or 33.63 mK (heavy). Repeating the original light run gives
67.21 mK. The coupon and probe start at 300 K in every run. These
are local design forecasts without future sensor noise or bath bias.
No holdout observation enters the fit.

对冷浴留出末值预测，若补测一次且独立标准差 20 mK，轻试块引线热浴设为
310 K，停热后 4 秒读数，局部预测标准差从 67.82 降至 26.16 mK。
保持 300 K 热浴、停热后 20 秒补测，轻重试块分别为 27.69 和 33.63 mK。
原样重复轻试块仅降至 67.21 mK。探头与试块初温均为 300 K。未计未来
示值噪声和热浴偏差，留出值未参与拟合。

Run `python -m benchmarks.probe_bath_risk --bath-std-K 0.5`. If **only**
the additional 310 K bath has independent setpoint uncertainty, the
ordering reverses above 0.178 K standard deviation. DOP853 gives
0.08693 K of probe change per kelvin of bath change at the synthetic
parameters. Combine this contribution in quadrature with the 20 mK
measurement error, then condition the prediction covariance on that
reading. At 0.5 K the warm option gives 35.40 mK versus 27.69 mK
for the long coast. Use `--emit` to inspect the updated identify input.
This assumes constant coefficients, no common offset, and a local
parameter approximation.

若仅新增 310 K 热浴有独立设定误差，示值对浴温增益为 0.08693，
将其贡献与 20 mK 噪声按方差相加再更新预测协方差。浴温标准差超过
约 0.178 K 后排序翻转，0.5 K 时暖浴方案为 35.40 mK，长冷却方案
为 27.69 mK。假设常系数、无共偏，参数传播为局部近似。

### Two full-rank solutions / 两组满秩解

```sh
python -m benchmarks.probe_twins
python -m benchmarks.probe_twins --emit | os-physics --analysis identify - --fields starts
```

Let A and C be coupon and probe capacities, G their contact conductance
and L the probe lead conductance to a constant bath. For both nodes
starting at bath temperature, the transfer function from coupon power
to probe temperature rise is

    (G/C)/A divided by [s² + (G/A + G/C + L/C)s + (G/C)L/A].

The transformation (C,G,L) → (AL/G, AL/C, L) swaps G/A and L/C
and leaves this response unchanged for **any** power history. The
branches coincide at CG = AL. With A = 2 J/K and L = 0.01 W/K,
two pulse durations recover (0.4 J/K, 0.2 W/K) and (0.1 J/K, 0.05 W/K)
from different starts. Both have rank three. The latter underpredicts
the 4 J/K coupon at 14 s by 0.316 K. The first command reports both
holdouts separately. The CLI selects by training cost only and roundoff
can decide a tie. Keep the holdout separate when comparing predictions.
Include a second coupon in training to break this symmetry and reserve
a third for validation.

试块与探头热容为 A、C，接触和引线热导为 G、L。两者从恒定浴温起步时，
上式中 G/A 和 L/C 对换不改变任意功率历程下的探头温升。CG = AL 时两支重合。
2 J/K 试块取两种脉宽，两个初值分别得到 (0.4 J/K, 0.2 W/K) 和
(0.1 J/K, 0.05 W/K)，引线均为 0.01 W/K，两处均局部满秩。后一支对
4 J/K 试块第 14 秒低估 0.316 K。首条命令分别报告两支留出误差。
命令行只按训练代价选解，舍入即可改变选择。可把第二试块加入训练来
打破这种对称性，另用第三试块验证。

### Second thermometer / 第二只温度计

Run `python -m benchmarks.auxiliary_probe` on the two fixed probe_twins
branches. The extra thermometer draws heat through 0.12 W/K from the
2 J/K coupon. DOP853 generates noiseless readings at 10 and 14 s.
Add 0.25 K to all four channels/times, assume independent 20 mK scatter
and subtract the mean residual to fit a shared offset. At 0.3 J/K
auxiliary capacity the generating branch's squared normalized residual
falls from 625 to effectively zero. The other retains 2801, or 2755
using only simultaneous differences (variance twice the channel variance).
A disconnected extra sensor cannot distinguish them. This compares fixed
hypotheses with known auxiliary properties, without refitting or proving
global uniqueness.

运行上述合成例。第二只探头以 0.12 W/K 接入 2 J/K 试块，热容从
0.03 增至 3 J/K 时，原探头 14 秒示值由 309.898 降至 307.327 K。
独立积分生成两时刻四个读数，加共同示值偏差 0.25 K，假定独立标准差
20 mK，未抽样。在 0.3 J/K 下减去残差均值，生成支与另一支的加权残差
平方和约为 0 和 2801。只取同步差可消去逐时共偏，另一支仍有 2755。
热连接趋零时判别力消失。两支固定，未重拟合或证明全局唯一。

Run `python -m benchmarks.probe_profile` to relax the known auxiliary load.
Fit its capacity (0.001–10 J/K) and contact (0.001–2 W/K) from three log
starts for each fixed primary branch. With unrestricted shared offsets at
10 and 14 s the two simultaneous differences exactly determine two local
parameters. For the synthetic 3 J/K, 0.12 W/K auxiliary, even the wrong
branch matches with 0.826 J/K and 0.0431 W/K. Its inferred offsets are
−0.646 and −1.633 K. Check their plausibility separately. At 20 s the
unfitted auxiliary minus primary difference is overpredicted by 0.163 K.
A constant common offset leaves a weighted training sum of 4.13 on the
wrong branch. These are noiseless comparisons without coverage estimates.

上述命令放开第二只探头热容和热导。每支用三组初值重拟合。若 10、14 秒
各有任意共偏，两次同步差只够局部确定两个参数。生成值为 3 J/K、
0.12 W/K，另一支以 0.826 J/K、0.0431 W/K 也能零残差拟合，但需要
−0.646 和 −1.633 K 共偏，须另核合理性。20 秒留出的辅助减主探头示值差
高估 0.163 K。改为恒定共偏时另一支训练加权平方和为 4.13。未抽样，
未估覆盖率。

### Bilateral mounting offset / 双向支座偏移

```sh
python -m benchmarks.pad_inference | os-physics --analysis identify - --fields estimates,rank,holdout
python -m benchmarks.pad_inference --single | os-physics --analysis identify - --fields rank,holdout
```

Bind explicit `structure/stops/i/rest_m` in an assembly without a gap on
that pad. Fit this signed offset in linear micrometre coordinates, supplying
and reporting metres. Stiffness remains positive and logarithmic. The
synthetic axial bar above uses the signed force (r − 0.24 µm/K × ΔT)
divided by the combined normal compliance. One load leaves rank 1/2.
Loads at +6 and +10 K recover −0.4 µm and 5×10¹² N/m³. The −6 K holdout
predicts +343.396 N. With independent 1 N errors the extrapolation weights
4 and −3 give 5 N parameter uncertainty, rising to √26 N for a new
reading. This assumes known expansion and no force zero error.

装配中没有间隙的双向支座可绑定显式 rest_m。输入和输出用米，内部以微米线性
坐标拟合有符号偏移，刚度仍用正数对数坐标。合成杆仅一个载荷时秩 1/2，
升温 6 和 10 K 两次观测恢复 −0.4 微米与 5×10¹² N/m³。降温 6 K 留出预测
+343.396 N，假设各次独立标准差 1 N，外推权重 4 和 −3 使参数贡献为 5 N，
新示值合计 √26 N。假设热膨胀已知且测力零偏为零。

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.pad_bias` to free
the common force zero b and the axial expansion α. Three noiseless
synthetic FE readings use temperature rises t = 6, 10 and 8 K. Fit
indicated force F₀ + s t + b and independent end motion
0.02 α t + 0.6 (F₀ + s t)/(3.5×10⁸) in SI. Add the motion readings
in the same order. Whiten for assumed independent 1 N and 1 nm errors.
The null projections use coordinates N, N/K, N and ppm/K. Only their
vanishing has a scale-independent interpretation.

The force readings alone identify the indicated line, leaving the actual
force unresolved. One displacement still leaves rank 3/4. Two give rank
4/4, recovering b = 12 N. At −6 K actual force is 343.396 N while the
instrument would indicate 355.396 N. Local propagated standard deviations
of the fitted means are 2.72 and 4.98 N, excluding fresh noise. This
uses fixed elastic modulus, exact temperatures and an absolute motion
datum. A nonpositive inferred pad compliance is reported as unresolved.

上述命令同时放开测力共偏与轴向热膨胀系数。有限元生成升温 6、10、8 K 时的
无噪声合成数据，假设独立误差标准差 1 N 和 1 nm。仅测力可确定仪表示值直线，
无法确定实际力。依次加端部绝对位移，首项秩 3/4，第二项后满秩并恢复零偏 12 N。
降温 6 K 留出实际力和示值各为 343.396、355.396 N，拟合均值局部标准差
2.72、4.98 N，未加新观测噪声。零空间投影数值依赖坐标尺度。假设模量、温度及
位移基准准确，反推支座柔度非正则保留未解。

### An uncertain motion datum / 位移基准误差

`python -m benchmarks.pad_datum` adds a shared 12 nm motion offset. An
unmodelled d metres lets the fitted force intercept rise by d EA/(0.6 L)
while the force zero falls by the same amount. All training predictions
stay fixed. Here the true force prediction is 7 N high despite negligible
residuals and the fitted pad offset is −378.8 nm instead of −400 nm.
Fitting both zeros leaves rank 4/5. In `pad_bias.infer`, set `fit_datum=True`
and give optional independent `reference_m` or `tare_N` pairs (zero reading,
standard deviation). Either breaks that ambiguity. A 2 nm displacement
reference, a 1 N force tare and both together give 2.95, 5.08 and 2.91 N
local standard deviation on the fitted cooling force. See `covariance_order`
for joint rows and columns. These controls assume independent references
and constant offsets during heating and cooling.

上述例子加入共同位移偏移 12 nm。忽略偏移可让实际力截距上移 7 N、测力零点
下移 7 N，训练残差仍近零，支座偏移由 −400 误估为 −378.8 nm。同时拟合两零点
秩为 4/5。设置 fit_datum=True，独立位移或测力参考用（零点读数，标准差）。
2 nm 位移参考、1 N 测力参考和两者合用时，降温实际力拟合均值的局部标准差
分别为 2.95、5.08、2.91 N。联合协方差顺序见 covariance_order。假设参考独立，
升降温期间零点恒定。

### Loaded pad with thermal drift / 温漂与独立加载

Run `python -m benchmarks.pad_drift`. The synthetic 20 mm bar has area
100 mm², zero Poisson ratio, constrained transverse motion at the pad,
and axial expansion only. With true rise T = gain × indicated rise,
axial compliance C = L/(AE(T)), traction resultant P, direction cosine n,
pad stiffness k and signed offset r, solve
u = LαT + C(P + nF), F = k(r − nu). The two instruments add a force
zero plus linear drift with T and a constant displacement datum.
The benchmark checks the uniform solution against 3-D tetrahedra,
then differentiates the analytical readings by complex steps.
Changing gain and inversely scaling α, modulus slope and drift leaves
all mechanical readings unchanged. An independent thermometer breaks
this symmetry. Reorienting the pad assumes unchanged offset and zeros.

Each row reports scaled singular values and null directions in the
listed increments, plus norms of the check gradients projected onto
that null space. Output order is physical and indicated force (N),
physical and indicated displacement (nm). Local standard deviations
use independent 1 N and 1 nm errors, optional 2 nm datum and 0.05 K
reference at indicated +10 K. The check uses −6 K indicated, −150 N,
n = 0.8. With both references, warming at n = 0.6 gives 3489 N local
force uncertainty. Adding 100 N at 0 and 12 K reduces it to 8.61 N.
Two extra runs at n = 0.4 give 2.30 N. Very large linearized spreads
signal ill conditioning and cannot be interpreted as physical intervals.
No global fit, contact loss or experimental validation is assumed.

运行上述命令。合成杆长 20 mm、截面 100 mm²、泊松比零，仅轴向膨胀，
垫端横向受限。真实温升为示值乘增益，模量与测力零漂随真实温升线性变化。
按上式解双向支座反力和位移，与三维四面体独立对照。增益变大时将膨胀系数、
模量斜率、测力温漂同比缩小，力和位移不变。必须另给温度信息才能区分。
改变方向时假设安装偏移及零点不变。输出按所列参数增量缩放的奇异值和
零空间方向、留出读数梯度在零空间的投影范数。顺序为真实力、示值力（N）、
真实位移和示值位移（nm）。假定各次误差独立，标准差 1 N、1 nm，
可加 2 nm 位移基准和示值 +10 K 处 0.05 K 的温度参考。两基准齐备时，
在 −6 K、−150 N、方向余弦 0.8 留出，单方向升温、补两次 100 N 加载、
再补两个方向余弦 0.4 的工况，真实力局部标准差依次为 3489、8.61、2.30 N。
极大线性化误差提示病态，不能作为物理区间。未证明全局唯一，未含开离或实测。

### Profile the displacement reference / 位移基准剖面

`python -m benchmarks.pad_profile` fixes gain at 1.02 and tries three
assumed displacement zeros against noiseless tetrahedral observations
with a 12 nm zero. For each layout and zero it fits the remaining seven
parameters in the analytical solution from two starts (1 N and 1 nm
residual scales). Inspect every termination and bound. The warming-only
attempts reached 500 evaluations even at the correct zero. No predictions
are issued for unfinished, rank-deficient or bound-active attempts.

For the loaded layout, assuming 0 or 24 nm gives χ² below 1e−7 yet
shifts cooling force by +5.54 or −5.54 N. Reorientation raises χ² to
4.98 or 5.00 but leaves +6.20 or −6.28 N error if the wrong zero is
still imposed. Both starts at 12 nm recover the check for both loaded
layouts. More information can expose an inconsistent assumption while
increasing its prediction bias. The sampled profile gives no confidence
limit or global uniqueness guarantee.

上述脚本固定温度增益 1.02，对真实零位 12 nm 的无噪四面体读数分别假设
0、12、24 nm，以 1 N 和 1 nm 缩放残差，从两组初值拟合解析解其余七参。
仅升温时即使零位正确也达到 500 次求值上限。未完成、秩亏或触界均不输出
预测。独立加载后两种错误零位的 χ² 均小于 1e−7，降温反力偏差分别为
+5.54、−5.54 N。加转向工况使 χ² 升至 4.98、5.00，若仍强制错误零位，
反力偏差反而为 +6.20、−6.28 N。两种加载布局在正确零位下两初值均恢复
留出读数。仅为有限剖面对照，不能给出置信界或全局唯一性。

### Moving a pad can change its zeros / 转向重装后的零位

`python -m benchmarks.pad_reseat` uses the loaded design with both
references and allows a new pad rest, force zero and motion datum
after reorientation. It projects their scaled sensitivity columns
out of the stacked observations before evaluating the original
installation's cooling check. The increments are +0.05 µm, +5 N and
+10 nm. One extra run supplies no independent contrast. Two at
3 and 9 K give 6.59 N local standard deviation, down from 8.61 N.
Repeating them under 100 N yields 4.91 N. Adding independent readings
of the three shifts (σ = 2 nm, 1 N, 2 nm) gives 2.71 and 2.23 N.
The ignored case uses tetrahedral reading differences in a linear bias
calculation. Its large residuals argue against unchanged zeros.
All installations share expansion, modulus, gain, stiffness and drift.
No physical remount or nonlinear bias fit was performed.

上述脚本沿用有两项基准的加载布局。转向后安装偏移、测力零点、位移基准
分别增加 0.05 µm、5 N、10 nm。在联合观测中投影消去这三列灵敏度，再算
原安装降温检查。仅一次新试验没有独立对比量。3 和 9 K 各一次使局部
标准差由 8.61 降至 6.59 N，补两次 100 N 加载后为 4.91 N。若另测三项
变化（标准差 2 nm、1 N、2 nm），分别为 2.71、2.23 N。忽略变化的情形
用四面体读数差估计一阶偏差，残差很大。各安装共用膨胀、模量、增益、
刚度和温漂。未实际重装或做非线性偏差拟合。
