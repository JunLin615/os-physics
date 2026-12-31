# Three held-out thermocouples / 三路热电偶留出

[Registration before reading temperatures](https://github.com/JunLin615/os-physics/issues/685#issuecomment-8214162870) ·
[Fit frozen before scoring](https://github.com/JunLin615/os-physics/issues/685#issuecomment-8214212259) ·
[Frozen code](https://github.com/JunLin615/os-physics/blob/129f4c40f6901d3de2bfa05bdf36550502cef85b/benchmarks/fin_holdout.py)

Lauren Tomanek and Daniel Stutts, [Mendeley Data v1](https://doi.org/10.17632/sbcf36976g.1),
15 November 2021, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The input is unchanged. Predictions, differences and summaries here are
our calculations. No endorsement is implied. The [data paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8813594/)
identifies the first SAE-304 test with nominal 50 °C boundary setting
in the 5 m/s series, ordered excess temperatures above ambient, and
open-loop electrical heating. The CSV contains no independent material,
wind, geometry or wattage measurements. The numerical geometry and
material inputs below come from [the authors' V1.0.0 settings](https://github.com/lbtcn6/oneDkhEstimator/blob/V1.0.0/oneDkhEstimator.py#L202-L221).
The series wind value is also labelled a guess in code.

原始数据来自上述两位作者，许可 CC BY 4.0。保留原文件，预测、差值、
汇总由本仓另算。论文说明命名、热电偶按距热源从近到远排列、超环境
温度及开环加热。取 SAE-304、名义 5 m/s、50 °C 设置下的第一次试验。
尺寸、测点和物性数值采用作者代码设置，CSV 本身没有独立风速、几何、
物性或输入瓦数记录。代码中风速也是初猜。未使用作者六路拟合值。

**Data reuse since #2474.** Keep the original frozen 50ss1 and 50ss2
results separate. The later [three-run comparison](#reuse-history) uses
41 rows of 50ss3 for a retrospective whole-run holdout and also trains
on them in the other two folds. It is no longer available for blind testing.
Use an independent source for any new blind evaluation.

**#2474 后的数据使用。** 原冻结 50ss1、50ss2 结果单独保留。后续三次
回顾比较已用 50ss3 的 41 行做整次留出，并用于另外两折的训练。该次记录
已读，不能称为独立盲测。后续盲测须另取真正独立的来源。

## Reproduce / 复算

From the installed checkout use new output paths. The official Download
All archive worked when individual file links returned HTTP 403.
安装当前检出后从仓库根目录运行，使用新输出路径。单文件入口返回 403
时可用官方整包。脚本核对 v1 文件 SHA-256，默认只拟合前三路。

```sh
curl -fLsS https://data.mendeley.com/public-api/zip/sbcf36976g/download/1 -o ../fin-v1.zip
unzip -p ../fin-v1.zip sbcf36976g-1/Raw_Data/50ss1.csv > ../50ss1.csv
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.fin_holdout ../50ss1.csv
python -m benchmarks.fin_holdout ../50ss1.csv --score --save ../fin-errors.csv
```

SHA-256 `79a4ddaf74759d82b4e3d6d133e1c9bf8e050a5aeee91a526005a1ce705d8afa`.
All 4009 rows are used, 0–801.63 s, 4005 intervals of 0.20 s and
three of 0.21 s. The 10-bit PWM setting is 40 throughout. It supplies
no power calibration. Use x=0,7,14 mm only to fit positive P,h,k in
log coordinates by equal-weight least squares. Sample every timestamp.
Start at 1 W, 100 W/(m² K), 15 W/(m K). The measured initial excesses
on those channels are +0.38, −0.11 and −0.36 K. Keep the model initially
at zero excess. No time shifts, offsets, gains or sensor dynamics.

全部 4009 行按实际时间使用，0–801.63 s，4005 段 0.20 s、3 段
0.21 s。PWM 一直为 40，不能换算成瓦。只用 0、7、14 mm 等权最小
二乘拟合正参数的对数，初猜同上。实测初始超温 +0.38、−0.11、−0.36 K，
模型初始超温统一取零。未调时移、零点、增益或探头动态。

## Model and results / 模型与结果

Length 150 mm, diameter 3.175 mm, density 8030 kg/m³ and specific
heat 502 J/(kg K). For area A, perimeter s and control length ℓ,
use nodal capacity ρcAℓ, axial conductance kA/Δx and side conductance
hsℓ. Half lengths at the two ends. Input P at x=0, insulated tip.
The dataset describes constant flux and an insulated boundary. We
approximate the input as a step, omitting the paper's heated-end
transient correction. A common 300 K reference cancels in this linear
system. Fit using the cosine eigenvectors of the 1 mm network with
half endpoint volumes. Predict with the thermal solver's matrix
exponential. The two training calculations differ by at most 2.4e−13 K
in the recorded run. A separate steady check uses
θ(x)=P cosh(m(L−x))/(kAm sinh(mL)), m²=hs/(kA).

长度 150 mm、直径 3.175 mm、密度 8030 kg/m³、比热 502 J/(kg K)。
网络节点容量、轴向导热和侧面换热按上式，端点控制长度减半。按数据集
描述在近端施加恒定热流，远端绝热。这里采用阶跃近似，略去论文的热端
瞬态修正。300 K 仅为线性计算的共同基准。用 1 mm 网络余弦模态拟合，
以本仓网络矩阵指数预测。另用上式独立检查稳态。

Effective P=0.0929503 W, h=39.1085 W/(m² K), k=3.74382 W/(m K).
Training RMSE 0.680, 0.657, 0.698 K. Signed errors are prediction
minus measurement. The saved CSV contains every prediction and error
in K above ambient. Values below use the same parameters throughout.

| x (mm) | Mean error / 均差 K | RMSE K | Final / 末差 K | Max change 1→0.5 mm / 空间 mK | Max Euler vs exponential, original / half step 推进 mK |
|---|---:|---:|---:|---:|---:|
| 21 | +0.25847 | 0.37025 | +0.30630 | 1.015 | 1.664 / 0.835 |
| 28 | +0.29140 | 0.31882 | +0.31073 | 0.600 | 0.717 / 0.360 |
| 35 | +0.32024 | 0.33047 | +0.15322 | 0.355 | 0.314 / 0.157 |

Maximum steady discrepancies across all six sites at 1, 0.5 and
0.25 mm are 44.86, 11.24 and 2.81 mK. The largest transient mesh
change at TC1 is 0.388 K, so refitting under refinement remains open.
At steady state only P/k and h/k enter. The transient gives additional
information conditional on ρc, geometry, input onset and sensor response.
The fit Jacobian in log parameters has singular values 2212, 501 and
112 K. Full local rank does not establish unique material properties.
All three held-out channels have positive mean errors much larger than
their numerical changes. This is a spatial holdout within one measured
run, with possible shared drift. It does not validate another experiment,
a high-speed shutter or a new instrument.

有效参数和训练均方根误差见上。残差为预测减实测，导出文件含逐时预测
和残差。三路留出均有正偏差，明显大于固定参数的细化变化。稳态三档
全测点最大误差为 44.86、11.24、2.81 mK。TC1 瞬态细化最大变化达
0.388 K，尚未重新标定。稳态只约束 P/k 和 h/k，瞬态额外信息依赖
体热容、几何、输入起始及测量响应。对数参数雅可比局部满秩不保证
材料物性唯一。该次同一试验的空间留出已使用，可能存在共同漂移。
不能据此验证另一场实验、微秒快门或新硬件。

## Refit on the training channels / 训练通道重新标定

Use the same 50ss1 file and environment as above. The original spatial
holdout has already been used. Only TC1–3 enter this follow-up.
仍用上面的文件和环境，空间留出已经使用。下列探索只读取前三路温度。

```sh
python -Werror -m benchmarks.fin_refit ../50ss1.csv
python -Werror -m benchmarks.fin_refit ../50ss1.csv --cells 300 --fast-limit --lag-s 0 .2 1 2 5 7.5 10 20 35 40 42 45 50
```

For the original step, 150/300/600/1200 cells give k = 3.74382,
3.74230, 3.74193, 3.74183 W/(m K) and pooled RMSE = 0.67834,
0.68115, 0.68185, 0.68202 K. The zero-lag calculation drops
transient factors below exp(−45) in time blocks. Grid refinement alone
does little for these residuals.

阶跃下四档网格的等效导热率与合并均方根误差见上。无滞后时按时间分块
略去小于 exp(−45) 的瞬态衰减因子。加密不能明显改善残差。

For a mode of rate r, a first-order input rise or a common output lag of
rate b gives the same normalized step response by convolution, assuming
zero initial state. With s=min(r,b), d=|r−b| it is
1−exp(−st)[1+s(1−exp(−dt))/d], using t for the quotient at d=0.
Independent augmented matrix exponentials test both placements.
At 300 cells, refitting P,h,k at fixed lag gives these selected results.
The last column is the smallest singular value of the three log-parameter
residual derivatives, conditional on that lag.

零初态线性卷积可交换。热端一阶起始和所有探头同一阶滞后给出相同读数，
上式在重合极点取极限。另以增广矩阵指数分别验证两种接法。
以下固定 300 格，逐个指定时间常数重新拟合，末列是条件于该滞后
的三个对数参数残差雅可比最小奇异值。

| Lag 滞后 s | P W | h W/(m² K) | k W/(m K) | RMSE K | σmin K |
|---:|---:|---:|---:|---:|---:|
| 0 | .09274 | 39.05 | 3.742 | .68115 | 111.48 |
| 7.5 | .11229 | 47.77 | 4.505 | .59307 | 101.30 |
| 20 | .17793 | 76.91 | 7.064 | .66084 | 75.87 |
| 40 | 1.1826 | 517.88 | 46.01 | .59275 | 14.96 |
| 45 | 4.4799 | 1958.1 | 173.41 | .56739 | 4.02 |

At 50 s the fit runs to k around 8×10⁷ and σmin around 2×10⁻⁵ K
(machine sensitive). Scale P,h,k together to infinity and only the
steady spatial profile times 1−exp(−bt) remains. Solving the discrete
steady recurrence and fitting P/k, h/k and lag gives 0.025881 m K,
11.3038 /m and 46.788 s with RMSE 0.56638 K. This limiting control
beats the listed finite fits. It provides neither a global optimality
proof nor a physical estimate. Independent heater or sensor information
would help constrain the interpretation.

50 秒拟合跑到极大参数，结果受数值影响。将 P、h、k 同比放大到无穷，
仅余离散稳态剖面乘一阶响应。直接用稳态差分递推解拟合两个比值和滞后，
误差甚至小于表中各项。此极限只用于检验辨识歧义，不能推出全局最优
或材料真值。需要独立的加热端或探头信息来约束解释。

## A second measured run / 第二次实测整次留出

[Registration](https://github.com/JunLin615/os-physics/issues/685#issuecomment-8214505179) ·
[Frozen predictions](https://github.com/JunLin615/os-physics/issues/685#issuecomment-8214526251)

Use the same Tomanek and Stutts v1 archive, attribution and license above.
50ss2.csv is the second nominally matching run per the data paper. SHA-256
`00ed8755ff68178f5a401907fdfc8a8d2ac4b1a6c13f1fa86a58e0af70ffb185`.
Predict all 4211 timestamps (0–842.03 s) and six excess temperatures from
50ss1 TC1–3 alone. Same PWM setting 40, no wattage conversion or adjustment.
The first command after extraction uses only the new clock and PWM plus a
file integrity check. Use new output paths.

沿用上文作者、许可、下载与环境。按论文文件命名选择同批第二次试验。
只用第一次的前三路标定。第二次 4211 个时间点六路均留出，PWM 同为
40，不换算瓦数，不调整起点或增益。解压后先验完整性和时钟、PWM，
再读温度评分。输出用新路径。

```sh
unzip -p ../fin-v1.zip sbcf36976g-1/Raw_Data/50ss2.csv > ../50ss2.csv
python -Werror -m benchmarks.fin_transfer ../50ss1.csv ../50ss2.csv --save ../pred48.csv
python -Werror -m benchmarks.fin_transfer ../50ss1.csv ../50ss2.csv --score --save ../scored48.csv
cut -d, -f1-19 ../scored48.csv | cmp - ../pred48.csv
```

| RMSE K | TC1 | TC2 | TC3 | TC4 | TC5 | TC6 | Pooled 合并 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Primary 7.5 s | .34278 | .71359 | .73214 | .43312 | .37500 | .36150 | .51988 |
| Step 阶跃 | .61790 | .73561 | .78989 | .47847 | .39436 | .36798 | .58690 |
| Fast limit 快速极限 | .42638 | .54924 | .58928 | .34531 | .33845 | .34730 | .44443 |

The registered comparison **failed**. The primary beat the step throughout,
but beat the fast limit only on TC1. Primary mean errors (prediction minus
measurement) were +.05215, −.55664, +.49933, +.26592, +.29079, +.31376 K.
See JSON for all means and final errors, CSV for residuals. A limiting
control can transfer well without identifying physical material values.
This run is now used. The same apparatus can share systematic errors.

预登记判据**失败**。主模型逐路和合并均胜阶跃，但仅 TC1 胜快速极限。
上列主模型均差为预测减实测，全部均差和末差见 JSON，逐时残差见 CSV。
极限模型迁移误差较低仍不能辨识材料真值。第二次试验已使用，
相同装置可能共享系统偏差。

## Repeatability on matched clocks / 同时刻重复性

```sh
python -Werror -m benchmarks.fin_repeat ../50ss1.csv ../50ss2.csv
```

This is a post-score analysis of both used records above. The first
4009 timestamps match exactly. Exclude the extra 202 rows of run 2
only here. The six-channel second-minus-first RMS is 0.204865 K.
Decompose each difference into the grand mean (+0.026734 K), centered
time means (RMS 0.193321 K), centered channel means (0.011753 K), and
the remaining interaction (0.061186 K). These components are orthogonal
under equal weighting. A common temporal change dominates, but its cause
cannot be identified from this comparison.

For **any identical prediction** on the two runs, pooled MSE is the
MSE against their midpoint plus one quarter of the mean squared
run difference. Thus the minimum pooled RMS here is 0.102432 K,
attained by using both observations. This retrospective lower bound
is conditional on these two records. It does not estimate independent
noise or future accuracy.

| Model 模型 | Run 2 common times 第二次共同时间 K | Both 两次 K | Against midpoint 对两次均值 K |
|---|---:|---:|---:|
| 7.5 s | .52000 | .50139 | .49081 |
| Step 阶跃 | .58896 | .56434 | .55497 |
| Fast limit 快速极限 | .44467 | .46739 | .45603 |

两次记录都已评分。仅此复查按完全相同的 4009 个时间戳比较，第二次
额外 202 行不参与。第二次减第一次的六路均方根为 0.204865 K。
等权正交分解为总体均值 +0.026734 K、各时刻去总体均值的共同变化
0.193321 K、各通道去总体均值的固定变化 0.011753 K 和交互项
0.061186 K（后三项为均方根）。共同时间变化占主导，成因未明。
任何两次共用的预测，合并均方差等于对两次均值的均方差加两次差值
均方的四分之一。用两次观测均值才达 0.102432 K 下限。该事后下限
只针对这两次记录，不能解释为独立噪声或未来精度。

### Differences between sites / 测点温差

```sh
python -Werror -m benchmarks.fin_contrasts ../50ss1.csv ../50ss2.csv
```

Use the same common timestamps. Subtract the next more distant
thermocouple from the nearer one. These are measured drops in K.
Also subtract each row's six-site mean from every value in that row.
Both transformations remove any additive time history shared by the
six sites. For centered errors the mean square equals 5/12 of the
mean square of all 15 pair differences, an independent algebra check.

| RMS K | Near minus next 相邻温差 | Centered 逐时去均值 |
|---|---:|---:|
| Second minus first 第二次减第一次 | .07697 | .06230 |
| 7.5 s, both 两次 | .66556 | .43974 |
| Step, both 阶跃两次 | .72332 | .48202 |
| Fast limit, both 极限两次 | .61361 | .40057 |

For the 7–14 mm drop, mean prediction minus measurement over both
runs is −1.0394, −1.0239, −1.0435 K respectively. Thus an arbitrary
common baseline cannot explain these errors. A fixed channel effect,
geometry and model mismatch are still confounded. Both records are used.

同上时间戳，近点减相邻远点得温差，另逐时从六路各减六路均值。两种
变换都消去任意六路共用的加性时间序列。去均值误差的均方还可用
全部十五对差值均方乘 5/12 核对。7 至 14 mm 温差两次合并预测减实测
均差依次 −1.0394、−1.0239、−1.0435 K，共同基线不能解释。固定通道
偏差、几何与模型失配仍混淆。两次记录均已使用。

### Is the end profile consistent with equal spacing? / 末段剖面与等距假设相容吗？

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.fin_steady ../50ss1.csv ../50ss2.csv
```

Post-score, using each record's own final 250, 500 and 1000 rows.
For 500 rows the largest change in adjacent drops between equal halves
is .02548 and .04344 K respectively. These diagnostics cannot establish
steady state or bound remaining drift.

For a steady uniform rod with linear side loss and equal spacing Δx,
successive drops d obey d₀+d₂=a d₁ with a=2 cosh(m Δx) ≥ 2,
independent of the end conditions and any common additive baseline.
A site error ≤ e changes this equation by at most 2(a+2)e. Divide
by this coefficient and minimize the largest absolute normalized
residual over z=1/(a+2) in [0,¼]. The signed lines attain their
minimax at an endpoint or intersection. This necessary lower bound
relaxes correlations across equations and allows arbitrary m.

For a separate sensitivity check fix h/k=39.1085/3.74382 per metre,
insulate the tip and allow each nominal position to move independently
within ±s, clipped at x=0. Minimize maximum absolute discrepancy over
nonnegative amplitude and free shared offset. At each trial error all
six allowable offset intervals must intersect. Pairwise inequalities
give amplitude bounds directly. JSON includes fitted positions and
signed prediction errors. Values below are in K for the last 500 rows.

| Run 次 | Necessary lower bound 必要下界 | s=0 | .25 mm | .5 mm | 1 mm |
|---|---:|---:|---:|---:|---:|
| 1 | .26425 | .42035 | .19794 | .08863 | <1e−12 |
| 2 | .26555 | .41730 | .19452 | .08586 | <1e−12 |

两次已用记录分别取末 250、500、1000 行。500 行时前后半段各相邻
温差最大变化分别为 .02548、.04344 K，不能证明稳态或限定残余漂移。
等距均匀杆稳态温差递推消去共同基线。以四个测点系数绝对值和归一化，
对上式 z 求最大绝对残差的最小值，得到任意换热比下必要的单点最大
误差下界。另固定换热比和绝热端，允许各位置独立移动（近端截于零），
通过六个公共零点区间交集求非负振幅与最小最大误差。表中两次各自
拟合，位置公差是假设，未要求共用位置或偏差。可拟合不证明实际错位，
非稳态、通道偏差和模型误差仍未排除。

Fits are independent across runs. Position budgets are hypothetical.
Agreement cannot identify actual placement, channel bias or transient error.

### Two Laplace rates / 两个拉普拉斯参数

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.fin_ratio ../50ss1.csv
```

Post-score TC2 and TC3 (7 and 14 mm), p₁=.02, p₂=.05 /s.
For H(p)=∫₀^∞ exp(−pt)y(t)dt, form the far channel's H(p₂)/H(p₁)
divided by the near channel's. In the uniform zero-initial-state rod,
q²=4h/(kD)+ρcp/k and the insulated-tip solution is proportional to
cosh(q(L−x)). The double ratio cancels common linear time-invariant
heater and sensor transfer functions and constant gains. Individual
lags, clock errors, additive offsets and initial fields need separate
treatment. With h/k=39.1085/3.74382 per metre the predictions are
.601698, .828118 and 1 for k=3.74382, 15 W/(m K) and the fast limit.

For the raw piecewise linear data to 801.63 s the near and far
transform pairs in K s are (285.68221,57.25416) and (79.09390,9.01346).
Subtracting each first value (−.11,−.36 K) gives (291.18221,59.45416)
and (97.09390,16.21346). Assume |y|≤50 K **after** the record in
each scenario for illustration only. Tail allowance 50 exp(−pT)/p
is .00027232 and 3.916e−15 K s rounded up. No measured future bound.
Left/linear/right interpolation gives approximately .56669/.56862/.57054
raw and .81784 for all three after subtraction. The spread does not
bound unsampled motion.

| Linear data assumption 线性插值假设 | Raw 原记录 | Subtract first 减首值 |
|---|---:|---:|
| Tail only 仅尾项 | .56862–.56863 | .81783–.81784 |
| ±.1 K per sample 逐点 | .45347–.68281 | .72509–.91219 |
| ±.1 K constant per channel 各路常数 | .46435–.66530 | .74383–.88862 |
| ±.1 K samples and ±.4 K constants 两者 | unresolved 未决 | .38346–1.18518 |

For nodal weights w evaluate the extrema of H₂−rH₁ by adding or
subtracting ε∑|w₂−rw₁| for independent sample errors and
δ|∑(w₂−rw₁)| for a channel offset. Bound tails independently.
Bisect in r only when both transforms stay positive. Numerical
intervals exclude roundoff. These are hypothetical budgets on the
processed series. Subtraction treats the first value as a fixed
instrument zero and cannot correct an unknown initial temperature field.

第一次已用记录只取 TC2、TC3，按上式用远、近两路各自的变换比相除。
零初态下消去共同线性时不变传递及常数增益，不能消去各路滞后、错钟、
零点或初温场。原记录与减首值在 ±.1 K 逐点假设下分别容许不同候选，
无法判断真物性。把首值当固定零点仅是假设。表中误差加在处理后数据上，
同一测点误差在两参数下共用，常数偏差还在全时段共用。未来绝对温升
50 K 界未经证实，两尾项独立放宽，任一变换不能保证为正则保留未决。
未包括舍入和插值之外的未知变化。

### Same locations across both records / 两次共用测点

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.fin_shared ../50ss1.csv ../50ss2.csv
```

For measured tail means a,b allow a different common datum per record.
Equal amplitude and fixed channel biases require error at least
range(b−a)/4. With no channel bias and any shared shape, let z be the
second amplitude divided by the sum of both nonnegative amplitudes.
Minimize range((1−z)b−za)/2 at line crossings and endpoints on [0,1].
This lower bound cancels the common shape. For a specified amplitude
ratio, bound each site's first-run signal between amplitude times the
two extreme cosh profiles above. A linear program minimizes maximum
error with shared sites and optional shared additive channel biases.
JSON reconstructs the two records from the fitted positions.

For 500 rows and ±1 mm without channel biases, equal amplitudes reach
the 37.600 mK floor. A post-hoc ratio 1.005017 reaches 3.485 mK at
the free-shape bound. Tightening to ±.5 mm at that ratio gives 89.128
mK, or 3.234 mK with ±.1 K fixed biases. Each tail length is refit
separately. Neither actual offsets nor the physical source ratio follow
from these fits.

末段两次各有独立公共零点，位置和可选通道偏差共用。等振幅下逐路
作差消去偏差与形状。无通道偏差时按上式归一振幅求任意形状下界。
固定振幅比再以线性规划求解，输出位置和回代误差。末 500 行在
±1 mm 无通道偏差时，等振幅与事后比值 1.005017 各达到 37.600、
3.485 mK 下界。后者限 ±.5 mm 时需 89.128 mK，另容许 ±.1 K
固定偏差则只需 3.234 mK。各窗长度分别拟合，不能反推真实偏差或功率比。

### Common channel calibration at eight rates / 八个参数共用通道标定

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.fin_rates ../50ss1.csv ../50ss2.csv
```

Use only TC2/TC3 of both used records. Retain the insulated-tip,
uniform rod, fixed h/k, zero initial state, synchronized common
linear response assumptions above. Assume nonnegative true channel
transforms after subtracting fixed offsets. For p=.015, .02, .03,
.04, .05, .075, .1, .15 per second take the finite linear-interpolant
moments a,b = pH. If the raw readings beyond each record have magnitude
≤50 K and nodal errors are ≤e, each moment has allowance
r=50 exp(−pT)+e(1−exp(−pT)). These are hypotheses.

Let l,h bracket the far/near cosh ratio under independent location
changes up to s. A single relative gain g and offsets u,v apply to
both runs. The intervals [b−r−v,b+r−v], [lg(a−r−u),hg(a+r−u)]
and [0,∞) must intersect. Use variables g, gu, v, e and relax ge to
g_max e in the error allowances. Minimize e by linear programming.
Locations, sample errors and tails may vary independently across rows
in this relaxation. A small result cannot establish feasibility.
The table reports numerical lower estimates in K for g within 5% of
one and each offset within ±.5 K. No solver roundoff certification.

| k W/(m K) | s=0 | .25 mm | .5 mm | 1 mm |
|---|---:|---:|---:|---:|
| 3.74382 | .18977 | .14489 | .11255 | .07139 |
| 15 | .13167 | .09567 | .06110 | 0 |
| Fast 快速 | .17840 | .12992 | .09088 | .02998 |

两次已用记录各取 TC2、TC3。沿用等截面绝热端、固定换热比、零初态、
同步共同线性响应假设，并要求去零点后的真实变换非负。假定原读数
未来绝对值不超过 50 K。逐点误差与尾项按上式传播至 pH。两次八档共用
相对增益和各通道零点。位置误差按各行独立放宽，样点和尾项误差也未
强制跨参数一致。以上三段相交是必要条件。将增益乘误差放宽至增益上限
乘误差，以线性规划求逐点误差下限估计。表中相对增益允许 ±5%，零点各
±.5 K。标称位置时三种候选均不满足假设的 .1 K 预算。放宽位置后下限
下降，零值也不代表有共同可行解。未认证舍入，实测物性仍未决。

### One error per sample / 同一点只计一次误差

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.fin_support ../50ss1.csv ../50ss2.csv
```

Reuse the previous ±5% gain, ±.5 K zeros and 50 K future assumptions.
Weight the four families of moment inequalities by nonnegative
multipliers. At zero sample error the minimum combined violation M
occurs at a calibration corner in (g,gu,v). For combined near and
far sample coefficients c,d, the largest compensating change is at
most e(1.05∑|c|+∑|d|). Sum across rates **before** taking absolute
values. Keep separate sample vectors for each run and channel.
A positive M divided by this support per K gives a necessary lower
estimate. The search adds maximizing sign patterns as linear cuts.
It caps the multiplier sum at 10000 after requiring M≥1. Each returned
combination is evaluated directly. A search failure or zero result
does not demonstrate feasibility. Locations and future tails still
vary by row in this relaxation.

| k W/(m K) | s=0 | .25 mm | .5 mm | 1 mm |
|---|---:|---:|---:|---:|
| 3.74382 | .33534 | .15324 | .11256 | .07139 |
| 15 | .18237 | .09568 | .06110 | no combination |
| Fast 快速 | .22178 | .17388 | .10964 | .02998 |

At 32 iterations all nominal-site searches and the first .25 mm case
hit the cap. The 15 W/(m K), 1 mm search had no normalized combination.
The remaining runs stopped on the support tolerance. Numbers are
floating calculations, with no certificate of optimality or roundoff.

沿用上节增益、零点和尾项假设。四类必要不等式取非负组合，逐点先跨
参数合并系数再求绝对值。两次、两路各自独立。标定角点中最小违约量
除以每 K 最大补偿量，给出必要逐点误差下限估计。以逐轮最大化的符号
向量补充约束，要求 M≥1，乘子和不超过一万。表中标称位置三档及
首行 .25 mm 均到 32 轮上限，第二行 1 mm 未找到归一化组合，其余达到
支持函数容差。每套乘子另行回代。未找到组合不能证明可行，位置与尾项
仍逐行放宽，未证明舍入或全局最优。

### A single separation across rates / 共用间距与首值约束

```sh
for n in 1 8 32 128; do
  OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.fin_spacing ../50ss1.csv ../50ss2.csv --cells "$n"
done
```

At zero initial signal and fixed channel zeros the first readings alone
require at least .125 K for TC2 (−.11 and .14 K) and .145 K for TC3
(−.36 and −.07 K). Thus a .1 K budget already fails **if** these initial
conditions apply. Keep the no-first-constraint calculation to expose
the distinct information in the moments. Its zero-state transfer law
still cannot represent an arbitrary nonzero initial field.

Partition the possible shared TC2–TC3 spacing from 5 to 9 mm for ±1 mm
site budgets. At fixed separation the cosh ratio increases toward the tip
because tanh is increasing. Use the widest allowed pair nearest the source
for the minimum and the closest pair nearest the tip for the maximum.
Minimize over cells using the eight-rate LP, optionally adding first-sample
inequalities with the same offset variables. This uses separate moment
allowances, without the shared-sample cuts above.

| k W/(m K) | 1 cell 格 | 8 | 32 | 128 | 128 with starts 加首值 |
|---|---:|---:|---:|---:|---:|
| 3.74382 | .07139 | .13208 | .15317 | .16006 | .18134 |
| 15 | 0 | .10515 | .11043 | .11121 | .14500 |
| Fast 快速 | .02998 | .09544 | .11061 | .11471 | .17962 |

两次首读数仅在真实起始信号为零且各通道零点共用时，才直接给出
TC2、TC3 至少 .125、.145 K 的误差要求。即使不单列首值条件，变换
传递公式仍按零初态。位置各 ±1 mm，可能间距 5–9 mm 等分为若干格，
两次所有参数共用同一格。固定间距时越向绝热端移动变换比越大，故取
最宽且最靠热源的一对为下界，最窄且最靠末端的一对为上界。逐格求解
后取最小误差下限估计（K）。表中末列另用同组零点约束首值。未联用
上节逐点约束，格内位置与尾项仍放宽，数值变化不能当作误差界。

### Uniform initial excess in each run / 分次均匀初温

```sh
for b in 0 .25 .5 1; do
  OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.fin_initial ../50ss1.csv ../50ss2.csv --budget-K "$b"
done
```

For instantaneous sensors and a uniform initial field, split off the
homogeneous Neumann mode. With the same side loss throughout the rod,
its rate is γ=4h/(Dρc). Let U be the initial signal in near-channel
units, a separate unknown for each run. Subtract w p/(p+γ) from both
the near moment scaled by relative gain g and the unscaled far moment,
where w=gU. The first predicted readings are u+U and v+w. Bound
|w|≤gB and impose the first-sample error budget. In the fast limit take
the initial value before the vanishing transient and zero contribution
to each integral. Keep the earlier position, gain, offset and tail
assumptions with 32 common spacing cells.

| k W/(m K) | B=0 K | .25 K | .5 K | 1 K |
|---|---:|---:|---:|---:|
| 3.74382 | .17752 | .08940 | .08643 | .08433 |
| 15 | .14500 | .03671 | .03636 | .03636 |
| Fast 快速 | .17962 | .11102 | .11061 | .11061 |

These lower estimates in K are sensitive to the start assumption.
No inference of actual initial field, lag or conductivity follows.
The relaxation lets errors at different rates vary separately.

假设探头瞬时响应，初温均匀。分离齐次绝热端的均匀模态，侧面换热
使其按 γ 衰减。每次初始信号 U 用近路单位表示，远路为 w=gU。
按上式同时修正两路变换和首值约束，快速极限保留跳变前首读数，
积分中的初温贡献趋零。其余假设沿用前节，间距 32 格。表中逐点
误差下限估计（K）对初态敏感。各变换参数的误差仍独立放宽，
未辨识真实初场、探头滞后或材料物性。

### Couple initial and later sample errors / 首值与变换共用采样误差

```sh
for n in 8 32; do
  OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.fin_joint_errors ../50ss1.csv ../50ss2.csv --cells "$n"
done
```

With B=.5 K, append each first reading as a selector of the **same**
sample vector used for that run's eight moments. Use the nonnegative
combination search above in every spacing cell. The calibration corners
now include both independent uniform starts scaled by g. Re-evaluate
the support of each proposed combination after summing coefficients.
A small independent primal LP perturbs the samples directly to test
the signs and scaling, including the shared first value.

| k W/(m K) | 8 cells 格 | 32 cells 格 |
|---|---:|---:|
| 3.74382 | .11042 | .19575 |
| 15 | .02635 | .03788 |
| Fast 快速 | .13322 | .16933 |

Values are the minimum over cells of the best numerical lower estimate
found in each (K). With 16 cuts, 20/24 and 95/96 searches hit the limit.
The remaining searches met the support tolerance. No convergence claim.
Only the 15 case escapes exclusion at .1 K under these assumptions.
This does not provide a compatible history or identify conductivity.

各次首值与八个变换使用同一采样向量。各间距格分别搜索非负组合，
两次近路初始信号各容许 ±.5 K，乘相对增益后纳入角点。小规模原问题
直接扰动采样值核对符号和缩放。表为各格所得下限估计的最小值（K）。
两档分别有 20/24、95/96 次到 16 轮上限，其余满足支持函数容差。
未证明收敛。仅 15 档尚未被 .1 K 预算排除，仍没有相容历程或物性结论。

### Fit the selected moments and check others / 拟合八档再检查其他参数

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_moment_fit ../50ss1.csv ../50ss2.csv
python -Werror -m benchmarks.fin_moment_fit ../50ss1.csv ../50ss2.csv --nonnegative
```

Exploratory settings after inspecting both records and trying different
gains and spacings. Fix k=15 W/(m K), positions 7 and 14.8 mm, relative
gain .95. Minimize the largest absolute sample correction subject to
the eight transform equalities and first readings, common channel zeros
and separate uniform initial signals within ±.5 K. Use one correction
per run, channel and time bin. Assign each time to its first upper
edge among 100 geometrically spaced values from .1 to 810 s, with an
overflow bin. Interpolate corrected samples linearly and assume the
last corrected reading continues indefinitely. Check by integration
by parts using the slopes. JSON includes corrections and residuals.

The first fit needs .05812 K or less but its driven TC3 signal reaches
−.10678 K in run 1. Constraining both driven channels to be nonnegative
at every sample gives .06610 K or less. In this second calculation,
the fitted pH residuals are below 1e−9 K. Additional p=.005, .01, .2,
.3, .5, 1 per second give maximum absolute residuals .01121 and
.00602 K. Thus this particular fit fails the extra equalities. Both
runs were already used. No new independent observations or physical
input reconstruction. Other fits and tails remain possible.

事后尝试不同增益和间距，固定 k=15、位置 7 和 14.8 mm、相对增益
.95。共用通道零点与各次均匀初始信号均限 ±.5 K。每次每路在各时间格
共用一个采样修正量，最小化最大绝对修正。取 .1 至 810 秒等比 100 档
上边界和超出格，线性插值修正后样本，末值恒定延续。按斜率分部积分
复核。只拟合首值和八档时最大修正约 .05811 K，首次 TC3 扣除零点和
初始贡献后最低 −.10678 K。另要求逐点受热响应非负，最大修正约
.06610 K，八档残差均低于 1e−9 K。追加六档后，两次最大残差分别约
.01121、.00602 K。此解不满足追加等式，不能排除其他解和尾项。
未重建实际热源，未使用新留出。

### Does the entire near history explain the far readings? / 近点历程能解释远点吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fin_causal ../50ss1.csv ../50ss2.csv
for n in 8 16 32; do
  python -Werror -m benchmarks.fin_causal ../50ss1.csv ../50ss2.csv --cells "$n"
done
python -Werror -m benchmarks.fin_causal ../50ss1.csv ../50ss2.csv --cells 16 --k 3.74382
```

Use the same two records, **instantaneous** synchronized sensors,
relative gain .95–1.05, common offsets and run-specific uniform starts
each within ±.5 K. Keep h/k fixed. Assume the true TC2 reading is the
linear interpolant of its corrected samples on the recorded centisecond
clock. No continuation beyond the data is needed. On the part of the rod
downstream of TC2, use TC2 itself as the boundary. For spacing d,
diffusivity α=k/(ρc), m²=4h/(kD) and γ=αm², the half-line kernel is

    K(d,t) = d exp(−d²/(4αt)−γt) / sqrt(4παt³).

Its transform is exp(−qd). Integrate linear segments with the cumulative
mass and first moment in `integrals`, checked against direct quadrature.
For near signal a, offsets u,v, relative gain g and initial near excess U,
the predicted far reading is

    v + g K*(a−u) + g U exp(−γt) erf(d/sqrt(4αt)).

Here * is causal convolution. The last term restores the uniform mode
after removing its near contribution. At zero use v+gU. For distance H
from TC2 to the insulated tip, expand the cosh ratio as
(exp(−qd)+exp(−q(2H−d)))/(1+exp(−2qH)). Sum absolute masses of omitted
images by setting q=m in their unsigned geometric series, with H≥142 mm.

Cover every spacing between 5 and 9 mm. Over a cell [a,b] in distance
the L¹ kernel interpolation error is at most ¾((b−a)/a)². Indeed with
x=d²/(4αt), d² ∂²K/∂d²=(4x²−6x)K. Dropping the loss term makes x
gamma distributed with shape ½, so the integrated absolute factor
is at most 4·¾+6·½=6. Multiply the mass error by the largest absolute
observed near reading plus 1 K for offset and initial excess, then
by 1.05. Allow near sample error e separately using the maximum exact
kernel mass including images. Use the same endpoint mixture across
both runs, relaxing each endpoint's scaled offsets and starts independently.
The LP minimizes e including far errors and both initial constraints.
Every time may use a different favorable near error inside this bound.
No feasible heater history is implied.

At 7.8 mm, k=15 requires about .14190 K even with these relaxations.
For the continuous spacing range the minimum numerical lower estimates
are .10707, .13194, .13816 K at 8, 16, 32 cells. Three dependency stacks
agree at the shown 8-cell precision. At k=3.74382 the 16-cell value
is .47737 K. The .1 K hypothesis fails here even though eight moment
pairs can be fitted at k=15. No roundoff certificate or allowance for
nonuniform starts, channel-specific dynamics or unobserved intersample motion.

沿用两次记录、同步瞬时探头、.95–1.05 相对增益、共用零点和分次均匀
初始信号各 ±.5 K。以修正后 TC2 样点的线性插值作下游边界，无须延拓
末段。上式半无限核按段积分，另用直接求积核对。误差函数项补回均匀
初态。绝热端按镜像展开，对遗漏项取绝对质量和。间距 5–9 mm 全域
按格线性插核，利用二阶导数积分界放宽；两个端点分别放宽标定量，
两次共用混合权。近路误差按最大核质量传播，各时刻可独立取有利值。
上述三种格数下 15 档的下限估计都超过 .1 K，即使八档变换可以拟合。
结果依赖插值、初场和探头假设，未认证舍入，不判断真实导热率。

## Arbitrary initial profiles / 任意有界初场

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --cells 16
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --initial-K 5
```

Keep the preceding spacing, gain, offsets and loss ratio. Replace both
uniform starts by **any** downstream profiles within ±initial_K in near
signal units. With a homogeneous TC2 boundary, positivity bounds their
contributions by initial_K times exp(−γt) erf(d/√(4αt)), taking the
upper cell distance and the limit at zero. This half-line unit solution
is a supersolution on the finite rod because its outward tip derivative
is nonnegative. The comparison includes sign-changing and unresolved modes.
Drop initial compatibility and allow independent signs at each time.
Only the boundary term now needs image and distance interpolation errors.
Superpose steps and slope changes by FFT, checked against segment integration.
Optional near_K bounds additional continuous deviations from the corrected
linear trace, far_K additional errors at far sample times.

For the **already scored** records at k=15 and initial_K=.5 the 16 and
32 cell numerical floors are .13209 and .13809 K. As before these are
necessary budgets under stated assumptions, without roundoff certification.
Changing the relaxation can change the floor in either direction.

沿用上节间距、增益、零点及损失比，把两次初场放宽至近端信号单位下
任意有界分布。零近端边界时，半无限域单位初值解在绝热端外法向导数
非负，故以比较原理控制有限杆任意变号初场，逐时允许独立符号。
不要求初端相容。镜像及间距插值余项仅用于边界项，斜率跳变快速卷积
与逐段积分对照。near_K 可放宽修正近路插值全过程，far_K 放宽远路
样点。两次均为事后检查，15 档、初场 ±.5 K 下两档下限估计仍超过
.1 K，未认证浮点误差。

## Unequal first-order sensors / 不等时间常数

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --lag-s 2 --mismatch-s .02 --slew-only --slew 1 --curvature 2 --skew-s .01
```

Allow both constant time constants in [0,lag_s], their difference within
±mismatch_s. Bound both offset-free initial sensor states (divide TC3 by
relative gain) and the rod by initial_K. Write A for offset-free TC2,
a,b for the two time constants, G for the exact finite-rod boundary
kernel, I for the homogeneous initial-field contribution, and E for the
unit-mass exponential filter of time constant b with zero state. TC3,
after removing zero and gain, equals

    G*A + (a−b) G*E*A′ − A(0) G*exp(−t/b) + E*I + B(0) exp(−t/b).

Indeed the true boundary is A+aA′. For b=0 take the identity filter
and omit both exponential terms at positive times. Thus only the
**difference** multiplies the slew bound. To bound startup for positive
lag cap, split each convolution at half time. The old-age mass of G
is at most memory(t/2), since turning a steady unit boundary off leaves
a profile between zero and one. The other half of G*exp costs at most
the steady gain times exp(−t/(2 lag_s)). For E*I, sum the same memory
and exponential bounds, capped at one. For zero lag cap use only I.

Assume absolute indicated slopes ≤slew K/s, TC2 curvature within each
recorded interval ≤curvature K/s², and TC3 time errors within ±skew_s
on that same physical clock, with the slope bound extending through
the shift. For maximum spacing h allow min(slew h/2, curvature h²/8)
on TC2 plus slew times skew_s on TC3. These are hypothetical budgets,
not instrument specifications. Zero curvature recovers linear segments.
Constraint generation checks all rows after each reduced LP.

两路一阶时间常数均在给定范围内，初始示值去零点及增益后与初场同界。
由近路反算边界，代入远路滤波器得到上式，只有时间常数差乘斜率上界。
启动项按半时刻拆分，稳态单位边界关断后的余量由单位初温解控制。
两路示值限速，近路每段限二阶导，远路可逐点错钟，限速需覆盖偏移时段。
以上均为假设。每轮缩减线性规划后复核全部行。

At 15 W/(m K), 32 cells and ±.5 K starts, equal lags up to 2 s
give .13416 K with linear interpolation and no skew. The command above
gives .11743 K including .011025 K near interpolation allowance.
同一已用数据下，共同滞后不超过两秒、同步线性插值时下限约 .13416 K。
允许相差 20 ms、错钟 10 ms 并放宽近端插值 .011025 K 后仍约 .11743 K。

## Variation of the boundary kernel / 边界核的总变差

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --lag-s 2 --mismatch-s .1 --curvature 2 --skew-s .01
```

Default differential-lag bound. Approximate the observed TC2 polygon
by a trace of slope magnitude ≤s. The least uniform error is
c = maxᵢⱼ(|aᵢ−aⱼ|−s|tᵢ−tⱼ|)/2. Necessity follows from the triangle
inequality. For sufficiency take the maximum of aᵢ−c−s|t−tᵢ| at the
knots and join linearly. Compute c with two running minima.
The true near trace differs from this approximation by ≤c+e+boundary,
where e is the sample budget and boundary includes interpolation.
The smooth part contributes at most steady gain times s to G*E*A′.
For the remainder on the half-line integrate by parts. K starts at
zero and is unimodal, so its variation up to t plus K(t) for the
initial term is at most twice its peak. Dropping loss gives peak
≤6^(3/2) exp(−1.5) α/(√(4π) d²). The exponential filter cannot
increase that norm. Bound images directly by image mass times slew
on the original derivative. Pick one valid affine bound per cell
and run at e=.1 K, retaining the variable e throughout the LP.

At 100 ms mismatch the slew-only estimate .09184 K was unresolved.
Including diffusion smoothing raises the numerical floor to .11434 K
under identical assumptions. This does not establish the actual lag.

对实测近路折线取限速近似，最小一致误差由上式逐对差给出，两次前缀
最小值即可计算。平滑部分用斜率控制；对余量分部积分，半无限核从零
单峰变化，计入初值项的总变差至多为两倍峰值。镜像另用原始限速。
按 .1 K 选择有效仿射界，规划中仍保留误差变量。时间常数相差至多
100 ms 时，仅用限速为 .09184 K，未决；计入扩散平滑后下限估计
升至 .11434 K。实际滞后仍未知。

## Loss and conductivity as independent intervals / 独立散热和导热区间

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --loss .9 1.1
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --loss .9 1.1 --k-range 12 18 --cells 48
```

Here --k sets the reference conductivity k₀, by default 15 W/(m K).
The loss multiplier r scales h₀=k₀·39.1085/3.74382 independently
of the trial conductivity k. Fix ρ,c,D. The half-line kernel depends
on d/√k and h, so scale distances by √(k₀/k), including the tip.
The reported effective_mm is this transformed distance. Allow the
smallest transformed remaining rod length independently in the image
tail. The dataset cannot by itself separate d from k in this half-line
transfer. A finite tip breaks that symmetry in principle.

At each corner evaluate the original primitive with distance multiplied
again by √r and diffusivity r k₀/(ρc). For the interpolation error,
differentiating twice in r gives a nonnegative kernel. Its integral
is the second derivative of exp(−x), x=M d_eff √r, namely
exp(−x)x(1+x)/(4r²). The numerator peaks at the golden ratio.
Add the resulting chord error to the spacing error by successive linear
interpolation. Relax one shared gain and near-zero product per corner.
Use minimum loss for the startup envelope, image tail and mass.
The image bound requires the largest effective spacing below the
smallest effective tip distance. No fitted h or k is claimed.

以 --k 给出参考导热率，--loss 是相对上述参考散热系数的倍率，
与实际导热率分别变化。半无限传递只依赖间距除以导热率平方根和
散热系数，故将间距和剩余杆长同时换算到参考导热率。有限绝热端
原则上破坏此等价性，镜像项按最短换算杆长放宽。散热倍率二阶导
非负，积分可由稳态传递二阶导求得，按黄金分割点取分子最大值。
两方向插值误差相加，角点分别放宽增益与近路零点乘积，两次共用。
启动项及总质量采用最低散热。仅为事后必要条件，不辨识物性。

## Check the linear-program bound / 复核线性规划下限

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --k-range 12 18 --cells 48 --lag-s 2 --mismatch-s .1 --curvature 2 --skew-s .01 --loss .9 1 --dual
# Repeat with --loss 1 1.1
```

For rows Ax≤b and objective cᵀx=e, take any nonpositive row prices y.
Then cᵀx≥bᵀy+(c−Aᵀy)ᵀx. Ignore positive prices and scale the rest
toward zero until the coefficient of e is nonnegative. Minimize each
remaining term over its own relaxed bounds. Each corner gain lies in
[0,1.05], its zero product in [−.525,.525], and the far offset in
[−.5,.5]. The computation uses exact fractions of the **assembled
binary coefficients**, with lower_K rounded downward. No optimality
claim or feasibility tolerance from the solver is needed for this
inequality. It does not cover numerical errors in building A or b.

The support lists nonzero prices. Calibration rows precede sample
rows. Each run contributes its negative block then its positive block
in timestamp order. Row numbers are zero-based. The listed observations
support a joint inequality, without identifying a faulty sensor.

行价仅保留非正项，必要时向零缩放，使预算变量剩余系数非负。其余
各项在独立放宽区间内最小化。对已组装的二进制系数用分数复核弱对偶
下界，向下取整输出，不依赖求解器的最优性或可行容差。组装过程的
数值误差仍未覆盖。非零行价按从零开始的行号列出，先标定行，再按
试验分组，每组负号在前、正号在后。共同支持下界不说明哪支探头有错。

## Are isolated far readings decisive? / 远路孤立点能否改变判断？

Append `--far-outliers 2` to the two commands above. For each parameter
cell, retain the first dual check. Remove both inequalities at each TC3
timestamp it uses, keeping all calibration rows. Repeat twice. This
constructs three inequalities with disjoint sets of far readings.
Even if two arbitrary TC3 samples across both runs are unusable, at
least one inequality survives intact. Take the smallest of their three
lower bounds and then the smallest across cells. A missing check yields
zero, without any inference of feasibility. This greedy construction
need not maximize the bound. TC2, the physical assumptions and clock
model are unchanged. A bad TC2 value could affect many later predictions.

上节两条命令追加 `--far-outliers 2`。在每个参数格中保留首组对偶
不等式，将它用到的 TC3 各样点正负两行同时移出下一轮，再做两轮。
三组远端样点互不重复，故两次试验合计任意两个远端点失效时至少
一组仍成立。先取三组下限最小值，再跨格取最小值。未凑足时返回零，
不代表可行。贪心选择未必最优。此处近端及物理假设不变，近端单个
坏点可能影响多个后续预测。

## One unreliable near sample per run / 每次近路允许一个坏点

Append `--missing-near` to each 48-cell dual command. Keep every
recorded TC2 value in the nominal convolution. For a potentially bad
index i, and each sign σ, the extra height required beyond the normal
sample error is at most the positive part of

    min over adjacent j of [slew |tⱼ−tᵢ| + σ(aⱼ−aᵢ)].

Only the other neighbor is needed at an endpoint. This uses the
physical slew limit, not a bound on corrupted readings. The extra
interpolated deviation lies under a triangular hat of this height,
with area equal to height times half the sum of adjacent durations.
Take the worst height H and area A separately. For the half-line
kernel add A times its peak bound, plus image mass times H. For
the differential-lag variation bound increase the uniform error by
H. This allowance covers one arbitrary bad TC2 reading **in each run**.

With the two loss bands the 48-cell estimates are .102877 and .101386 K.
Adding `--far-outliers 2` gives .098621 and .098144 K, unresolved at
.1 K. No observations were replaced and no individual sample is
classified as faulty.

上节命令追加 `--missing-near`。保留近路原读数做名义卷积。每次仅一个
点可失效，邻点仍有效。按示值斜率上界及相邻读数差逐符号放宽，额外
插值误差由三角帽覆盖。面积上界乘半无限核峰值，高度上界乘镜像质量，
另在滞后变差项计入高度。两档散热率下，仅近路放宽的下限估计仍高于
.1 K；再允许合计两个远端点失效时，48 格下未决。未替换数据，也不
据此判定具体坏点。

## Can both runs share a zero drift? / 两次试验能否共用零漂？

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --k-range 12 18 --cells 96 --lag-s 2 --mismatch-s .1 --curvature 2 --skew-s .01 --loss .9 1 --far-outliers 2 --missing-near --far-drift-K-s 1e-6
# Repeat with --loss 1 1.1
```

Allow additional additive TC3 logger drift D(t) at the **recorded**
time after physical sampling. D(0)=0, with the same unknown constant
offset as before. The rate budget R is in K/s. For each lower-bound
inequality collect the signed far-reading coefficients wᵢ. An unknown
constant drift rate costs at most R |Σwᵢtᵢ|. For arbitrary slopes of
magnitude ≤R the exact worst loss for this inequality is

    R ∫ |Σ_{tᵢ≥s} wᵢ| ds.

Sort times and accumulate backwards, assigning each interval the
adverse slope. Combine weights at equal elapsed times for a shared
drift. For independent drift functions take absolute values before
adding over runs. Report the weakest adjusted inequality among all
required disjoint checks and cells. No reoptimization is implied.
A weak inequality alone cannot establish existence of a drift fit.

远路在物理采样后另加按记录时刻计算的零漂，起点为零，原常零点
不变。限速 R 对每个对偶不等式的最坏影响由上式给出。按时间倒序
累加系数，每段取最不利斜率。共用漂移先合并相同相对时刻，独立
漂移则分别取绝对值再相加。恒速情形对加权时间和取绝对值。跨格和
互不重复样点组取最弱下限。未重新优化，未决不代表存在可行漂移。

At 1 µK/s the weaker of the two 96-cell floors is .100185 K with
shared drift and .099718 K with separate drift. Affine and bounded
variable rates agree at these displayed minima only. The latter
case remains unresolved. The margin excludes assembly roundoff.
两档中较弱下限，共用漂移 .100185 K，分次独立漂移 .099718 K，
后者未决。恒速与变速仅在所示最小值上一致，未计组装舍入。

## Release the near slew assumption / 取消近路限速

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --k-range 12 18 --cells 96 --lag-s 2 --mismatch-s .1 --near-K .011025 --skew-s .01 --loss .9 1 --far-outliers 2 --continuous-near --far-drift-K-s 1e-6
# Repeat with --loss 1 1.1
```

Instead of correcting isolated near knots, assume an absolutely
continuous TC2 indication lying within e+near_K of the measured polygon
at **every** time, after removing the common zero. No TC2 slope or
curvature limit is needed. This band is an assumption, not a consequence
of checking samples. The far slew remains for clock skew. The common
budget e still limits ordinary TC3 sample errors. Compare with the
missing-knot study only after noting the change of hypotheses.

Use integration by parts on every finite-rod image. The lossless peak
density is Cα/x² at distance x, C=6^(3/2)exp(−1.5)/√(4π).
For each sequence beginning at x with spacing 2H, the sum of reciprocal
squares is bounded by 1/x²+1/(2Hx) by integral comparison. Use the
smallest transformed H and the nearest possible first image of each
family. Replace the single peak in the variation argument by this
absolute sum and drop the term using physical near slew. The slope
used for the auxiliary polygon need not bound the unknown true slope.

这里假设近路真实示值绝对连续，扣除零点后在整个时域内与实测折线
的偏差不超过 e+near_K。仅凭样点无法推出该条件。对全部镜像分部
积分，按距离平方倒数求峰值之和并用积分估计余项。近路不限斜率
和曲率，辅助折线斜率仅供构造界。远路仍限速以处理错钟。此处不再
另放宽近路坏点，与上节假设不同。

## Unknown TC3 times without a slope limit / 远路不限速的错钟界

Add `--kernel-skew` to both preceding commands. Keep the entire near
input. Omit only far rows whose time uncertainty extends outside the
near record and report their nominal times. This avoids extrapolation.
The same two arbitrary TC3 faults may occur among the remaining rows.

At the actual far time use the same uniform boundary and differential
lag allowances. Evaluate the decreasing startup envelope at the earliest
possible time. It remains to move the convolution of the **nominal**
near polygon minus the unknown zero from recorded to actual time.
Its derivative is G acting on the known polygon slopes plus the initial
step times G(t). Bound these by the steady gain times maximum absolute
polygon slope and the peak sum times |a(0)|+.5 K respectively. Multiply
by skew_s and the maximum gain ratio. This reasoning permits independent
time errors at each TC3 reading. The TC2 clock is still the reference
and logger drift is still indexed by nominal TC3 time.

上节命令追加 `--kernel-skew`，不再限制 TC3 示值斜率。保留全部近路
输入，远路仅省去可能越出记录的约束并列出时刻，避免外推。实际
采样时刻仍适用统一误差界，启动项取最早可能时刻。仅需移动名义近路
折线扣零点后的卷积，其导数由已知折线斜率的卷积及首值阶跃项组成。
分别用稳态增益和全部镜像峰值之和控制，再乘错钟和增益上界。允许
远路逐点独立错钟，仍以近路为参考钟，记录器零漂按远路名义时刻计。

## Rebuild the LP from spatial modes / 用空间模态重建规划

Repeat the kernel-skew commands with `--spatial-modes 384`. Replace
both boundary and unit-offset columns at every corner with the
[independent segment lifting](fin.md#independent-spatial-check--独立空间级数复核).
Use the shortest effective length as the reference finite rod. For
each loss and run, propagate once per boundary history and project
to all spacing knots. Include the larger of the two loss endpoints'
absolute series tails for the input plus half the unit-response tail.
The spacing and loss interpolation arguments still refer to the
half-line kernel. Pay the image allowance twice, once for the unknown
physical tip and once to undo the finite reference at the corners.

For the two bands the lower estimates after separate logger drift are
.110279 and .110672 K with either assembly. This checks the boundary
calculation. Both assemblies share calibration assumptions, interval
relaxations, an LP solver and the two already scored datasets.
Neither the series truncation bound nor the exact dual arithmetic
covers floating-point evaluation of all coefficients.

上节命令再加 `--spatial-modes 384`，取最短换算杆长，以空间级数
分别重算每个角点的输入响应和单位零点响应。各散热率和各次输入只需
推进一次，再投影至全部间距。取两端中较大的输入尾界加半倍单位响应
尾界之和。插值仍针对半无限域，镜像界需计两次，分别覆盖真实有限端
及参考杆。独立零漂下两档下限估计为 .110279 和 .110672 K。仅边界
响应算法独立，标定假设、放宽、求解器及已用数据均共用。未认证舍入。

## Interpolation from a speed limit alone / 仅由限速约束插值

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --k-range 12 18 --cells 96 --lag-s 2 --mismatch-s .1 --skew-s .01 --loss .9 1 --far-outliers 2 --far-drift-K-s 1e-6 --averaged-slew --slew .5 --kernel-skew
```

Repeat with `--loss 1 1.1`, and with speeds 1 and 0.3 K/s. These are
conditional tests on the same used records. No curvature or independent
continuous band is specified. Only the true TC2 indication must have a
speed bound S. The unknown values at its knots still have their own
measurement budget. The far times may shift as in the kernel test above.

On an interval of width w and true chord slope m, each signed departure
from this chord is bounded above by a nonnegative tent. For the positive
sign the tent is min((S−m)x,(S+m)(w−x)). Its area is
w²(S²−m²)/(4S) ≤ Sw²/4, with zero area for S=0. For a fixed kernel sign
use the corresponding tent. More generally apply this argument to each
positive image density separately, taking its image sign into account.
Extend the density by zero for negative ages. The sum over intervals of
width times supremum is at most the integral plus the maximum spacing H
times total variation. Each density is unimodal. With absolute mass
bound G and sum of peaks P this gives SH(G+2HP)/4, capped by GSH/2.
Only the direct propagation of the chord error uses this bound. For
the lag difference retain the pointwise SH/2 allowance. Timing,
initial conditions, images and calibration follow the preceding test.

只对真实 TC2 示值限速，不要求曲率或直接指定连续带。相对真实端点弦线，
两种符号的偏差各有三角上界。分段面积不超过 Sw²/4。对每个正密度按
镜像符号选取上界，将区间上和与积分的差用总变差控制。仅直接传播项
使用面积界，滞后差项保留逐点 SH/2。远路不限速，仍保留时钟不确定性。

With two arbitrary far outliers in total and 1 µK/s independent Lipschitz
drift, the lower bounds in the two loss ranges are respectively

| TC2 speed limit (K/s) | 0.9–1 (K) | 1–1.1 (K) |
| ---: | ---: | ---: |
| 0.3 | 0.108201 | 0.108849 |
| 0.5 | 0.104328 | 0.104628 |
| 1 | 0.094646 | 0.094847 |

At 1 K/s the 0.1 K question remains open. Values rounded to nearest.
The logged TC2 samples themselves reach about 0.8 K/s. The speed
constraint is on the latent indication before readout error. For
0.3 and 0.5 K/s the minimum sample adjustments to meet the speed limit
alone are 0.05 and 0.03 K in each record (see `envelope`). No instrument
speed has been established. A synthetic pair of identical tent records
gave a zero floor even under chord interpolation with free offsets.
Opposite tents distinguish that interpolation from a speed bound.

两次合计容许两条远路坏点，零漂分别独立且限于 1 µK/s。上表为误差
下限，取最近小数。1 K/s 时 0.1 K 问题未决。原始近路示值斜率达到约
0.8 K/s。限速针对读数误差之前的潜在示值，不能由本表推断仪器规格。

## Local history and old heat / 近期历程与旧热量

Add `--recent` to the preceding commands with `--slew 1`. Keep the same
assumptions. The following refinement applies to the derivative term
multiplied by the lag difference. Split the near derivative at the
first knot at or after 0, 20, 40, 60, 100, 200 or 400 s, skipping absent
cuts. On each suffix apply the preceding slope-approximation argument
to the suffix alone. Integration by parts includes the residual at
the cut. The variation through age t plus the kernel at t is bounded
by twice its peak. All reflected derivatives still use the true speed.

For older derivatives let T be the earliest possible far time minus
the cut. If T ≤ 0 use the full direct gain bound G. Otherwise, for
0 < q ≤ 1, diffusion age plus exponential delay ≥ T requires diffusion
age ≥ qT or delay ≥ (1−q)T. With x=qT, bounding the half-line kernel
by dropping its spatial exponential and freezing the denominator gives

    d_max exp(−γ_min x) / (γ_min √(4πα x³)) + G exp(−(1−q)T/τ_max).

Here distances and diffusivity are in the same transformed coordinate.
With instantaneous response use the diffusion term alone. Cap by G
and multiply by the true speed. Minimize over q and choose among
valid affine error bounds at e=0.1 for each row, retaining their full
budget coefficients. For timing use the full nominal polygon with the
slope-approximation argument and the sum of all image peaks. Add its
initial step separately. Neither change removes early heat or permits
time extrapolation.

对于滞后差所乘的导数项，在多个记录结点分段。近期部分用该段的限速
近似和分部积分，包括切点余项。旧段按扩散时间与探头延迟之和的尾部
概率控制，再乘真实限速。各行按 0.1 K 选取有效仿射界，仍保留预算变量。
错钟项用全段名义折线的限速近似和全部镜像的峰值和，另计初始阶跃。

At 96 cells per loss range with all TC2 readings retained, 1 K/s,
two arbitrary far outliers and independent 1 µK/s drift, the lower
bounds increase from .094646/.094847 K to .103168/.103749 K. This
excludes a 0.1 K budget under these assumptions, subject to the same
numerical qualifications. Allowing one bad TC2 knot per run with
`--missing-near` reopens the question (first range .096469 K).
The weaker result does not exhibit an input explaining the data.

96 格、1 K/s、保留所有近路样点、允许合计两个远路坏点和独立零漂时，
两档下限均超过 0.1 K。再允许每次一个近路坏点，第一档又回到未决。
仍是原两次记录的事后条件分析，未验证整体舍入。

## An isolated excess at a history cut / 分段处的孤立坏点

Add both `--missing-near --spike-area` to the 1 K/s recent-history
experiment. Keep the single unknown bad knot in each run, including
possible endpoints. Clip its true chord error at the knot to the same
sample budget as its neighbours. The remainder is a signed hat of
height at most H and absolute area at most A from `missing_knot`.

For diffusivity α, transformed lower distance d and maximum loss rate γ,
put c=4α/d². A uniform bound D on the absolute direct kernel derivative is

    c/√π [ c max x^(5/2) |x−3/2| exp(−x) + γ (3/2)^(3/2) exp(−3/2) ].

For the maximum evaluate x=(5±√10)/2. This follows by differentiating
the lossless density with x=distance²/(4α age), then applying the product
rule. Zero extension and convolution by any unit exponential preserve
this bound. Integration by parts on the suffix charges AD for the
interior. At its cut, a kernel value v forces at least v²/(2D) mass
at older ages by nonnegativity and the derivative bound. Thus add
H min(peak, √(2D past)), where past includes delay and uncertain
timing. Cap the sum by the previous twice-peak charge. This changes
only the lag mismatch term. The old part still uses actual speed.

在近期历程命令中同时加入上述两项。每次允许一个近端坏点，可能落在
首尾。将超出正常误差带的结点偏差单独线性插值，得到高度至多 H、
绝对面积至多 A 的三角形。直接扩散核导数上界 D 经指数延迟滤波后仍
成立。近期段分部积分的内部项至多 AD。切点核值 v 要求更老部分至少
具有 v²/(2D) 的面积，据此另加切点项，并与旧上界取小。只改变滞后差
项，旧段仍按真实限速控制。属于原记录的事后分析。

## Unequal sampling intervals / 不等采样间隔

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --k-range 12 18 --cells 96 --lag-s 2 --mismatch-s .1 --skew-s .01 --loss .9 1 --far-outliers 2 --missing-near --far-drift-K-s 1e-6 --averaged-slew --slew 1 --kernel-skew --recent --spike-area --centred
```

Repeat with `--loss 1 1.1`. Each signed tent of width w has height
b ≤ Sw/2 and mean b/2. Subtract its mean. The positive and negative
parts now each have area wb/8, regardless of the apex location.
Against any one nonnegative image, the centred integral therefore costs
at most Sw²/16 times the oscillation of that density on the interval.
Sum oscillations using total variation 2P, with P the sum of image peaks.
For the mean term cap widths at h and charge excess at peak density.
The combined bound with maximum width W and absolute gain G is

    S/4 [ h G + P Σ w max(w−h,0) ] + S W² P/8.

Minimize over h=0 and the observed widths, keeping the preceding cap.
This only changes the direct propagation of departure from the chord.
For each run just three intervals span 0.21 s, all others 0.20 s.
For independent drift the two 96-cell floors with the isolated area
correction alone are .099417 and .099620 K. Including centred tents
gives .101002 and .101269 K (rounded). Under the assumed speed this
excludes .1 K even with the specified bad samples. The true speed,
environment and calibration remain unknown. No new holdout was used.

再算另一散热档。每段三角上界减均值后正负面积均为底乘高的八分之一，
所以与核配对只需该段核的极差，再按各镜像总变差求和。均值项按 h
截取宽度，超出部分用峰值计费，遍历零与实际段宽取小。两份记录各仅
三段为 0.21 秒，其余均为 0.20 秒。在两次独立零漂、合计两个远路坏点、
每次一个近路坏点下，仅改坏点项时两档仍未决。再计入分段面积后，
96 格下限分别为 .101002 和 .101269 K。排除 .1 K 依赖假定的近端限速
及上述模型，并沿用浮点组装的限制。没有新留出验证。

## Uniform time-varying ambient / 空间均匀的时变环境

Add `--ambient-K-s .0001` to the preceding two commands. Assume the
reported excess subtracts the instantaneous true ambient from each
absolute thermometer indication. Bound the magnitude of ambient
derivative q in TC2 units. Keep the same initial excess bounds, speed
limit on near excess and independent far drift. This model excludes
a separate lagged ambient reference, spatial gradients and variable
loss coefficients.

The rod excess has distributed forcing −q. The near boundary gains
a q and the far sensor input loses b q, with lag times a and b.
For the direct plus reflected boundary kernel G and homogeneous unit
initial response R, the additional far term is

    E * (a G − R − b δ) * q = [(a−b) E * G − R − b γ E * R] * q.

Indeed R starts at one downstream and R′=−γR−G for positive times
by superposing the boundary needed to sustain uniform exponential
decay. Both G and R are nonnegative. Their masses are g and (1−g)/γ.
For a reflecting tip, g is at least exp(−d√(γ/α)). Bound the distributed
mass using the largest distance and smallest loss rate (the integrated
half-line survival decreases with loss). Bound the remaining terms by
lag_max (1−g) + mismatch_max g using the largest loss rate for the
lower bound on g. The allowance applies at all admissible sample times.

两档命令各加上述选项。假设各绝对温度示值减去同时刻真实环境温度，
环境变化率 q 按近端单位限幅。杆内超温受均匀源 −q，近端边界增加 a q，
远端滤波输入减少 b q。利用单位初温响应与边界核的关系合并同一环境
带来的变化，再对非负核按质量估计。分布源项取最小损失率，其余项用
最大损失率给出边界增益下界。保留近端超温限速及远端独立零漂。
未覆盖环境测温自身滞后、空间梯度或时变换热系数。

## Blind phases on the recorded clocks / 记录时钟的漏采相位

```sh
python -Werror -m benchmarks.fin_band ../50ss1.csv ../50ss2.csv
```

Use **only timestamps** from the two scored files after checking their
hashes. Treat the printed centiseconds as exact point-sample times.
For a steady sinusoid of frequency f reduce 2ft modulo one in rational
arithmetic. Remove the largest circular gap. The remaining shortest
arc of width w can be centred at a zero crossing by a phase shift.
Thus the smallest possible maximum absolute sample is sin(πw/2)
times the amplitude. The reported phase is in units of π.
This concerns one sinusoid at a time.

For an illustrative indicated slew of 1 K/s the 2.5 Hz amplitude is
63.662 mK. Both clocks give w=3/20, with minimum sampled peak 14.862 mK.
At 50 Hz the amplitude is 3.183 mK and **all** samples can vanish.
This exact null relies on the printed timestamp grid. It cannot establish
the acquisition bandwidth, exposure or physical time accuracy.

For comparison use a steady, unit relative gain, finite rod with
nominal loss, k=15, downstream length L−8 mm and spacing d=7 mm.
At s=2πif set q²=M²+s/α. The far-to-near indication ratio is
cosh(q(length−d))/cosh(q length) times (1+s a)/(1+s b) for lags a,b.
The default zero lags give a 2.401 µK far peak at 2.5 Hz. This is
a synthetic transfer calculation with infinite prehistory, independent
of the measured temperatures and the finite-start tests above.

只使用两份已用记录的时间戳，假设百分之一秒网格准确、瞬时采样。
将相位按半周取余，删除圆上最大空隙，把剩余最短弧的中点移到过零处，
得到最大绝对样值的最小值。假设示值限速 1 K/s，2.5 Hz 单一正弦峰值
63.662 mK，最不利相位下两套时钟都只采到最多 14.862 mK。50 Hz 可
全部采零，依赖时间网格假设。名义杆模型、零滞后、无限前史时 2.5 Hz
远路峰值约 2.401 µK。不能据此推断实际带宽、曝光或时戳精度。

## Unknown acquisition windows / 未知采样窗

The [data paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8813594/)
describes custom Arduino acquisition and thermocouple excess readings.
We could not establish averaging widths, relative sampling times or
analog bandwidth from the reported clocks and that description.
To test a hypothetical aperture add `--near-width-s .01 --far-width-s .01`
to the 96-cell centred commands. Each width is a maximum. Assume uniform
rectangular averages centred at the logged near times and at far times
within the skew budget. The near speed limit S must extend over the
first and last windows, even outside the modelled time interval.
Then the near point allowance increases by S times near width / 4.
Far drift here is still attached to the recorded timestamp.

For far width W and skew D, charge timing against the mean absolute
displacement. Its maximum is D if D ≥ W/2, otherwise W/4 + D²/W,
by integrating |D+x| over centred x. This factor applies to the
nominal filtered polygon and its initial step. For support, startup
and old-history mass use the full reach D+W/2. Drop any far window
that could leave the near record. Neither near curvature nor far
speed is required. Different kernels or unknown timestamp conventions
would require different allowances.

论文说明用定制 Arduino 采集热电偶超温，仍无法从这些信息确定实际
平均窗、相对时刻或模拟带宽。上述选项假设矩形窗宽各至多 10 ms。
近路以记录时刻为中心，限速需覆盖首尾窗向记录外延伸的部分。近端
点值预算增加限速乘窗宽的四分之一。远路中心允许错钟，折线计时项
取平均绝对偏移，启动、旧历程和时间覆盖取最大偏移。可能越界的远路
窗仍略去。未假设近端曲率或远端限速，零漂仍按记录时刻计。

### Fixed widths and averaged starts / 固定窗宽与平均初态

Use `--paired-widths` only if the stated widths are fixed and the
system follows the same equations across every full window, including
the portion before the first centre. The initial field and sensor
bounds now apply to averages over the first **far** window, at nominal
time zero. Extend ambient and near speed bounds over the required
history. This assumption differs from bounding the instantaneous start.

Apply the centred far window of width B to every equation. Time
translation commutes with the constant-coefficient rod and both
thermometer equations. The filtered states therefore satisfy the
original dynamics and the far samples see those states directly,
with just the original skew. For a near width A and uniform U on
[−½,½], compare near indications at t+AU and t+BU using the same U.
Their mean difference costs at most S|A−B|/4 by the speed limit.
A V-shaped history attains the bound at its vertex. Equal windows
cancel the aperture charge entirely. This argument preserves any
ambient derivative bound under averaging. It does not apply to
varying widths or arbitrary changes in the initial history.

For a sensitivity test add `--paired-widths --near-width-s .2 --far-width-s .19 --ambient-K-s .0001`
to the two 96-cell centred commands. The widths are hypothetical.
These calculations reuse the scored data.

仅当两路分别保持固定窗宽、且整个窗内包括首个中心之前都满足同一
方程时使用。此时初场和探头初态的界限针对名义零时刻、按远路窗宽
计算的均值。对全系统套用远路窗，常系数方程不变，远路只需考虑
错钟。将两个窗按相同相对位置配对，近路差值上界为限速乘窗宽差
绝对值的四分之一，同宽时此项消失。时变环境导数界在平均后仍成立。
以上窗宽是假设，不能将瞬时初态界直接移作平均初态界。

### Pair the lag term with the same tents / 滞后项也按分段面积计

Add `--lag-area` to the preceding sensitivity test. The departure
from the true chord vanishes at each knot, including every suffix cut.
Integrating this term by parts therefore leaves just the convolution
with the direct kernel derivative and its exponential delay. Keep the
existing spike, knot, reflected and old-history charges separately.

Let P bound the direct kernel peak and D bound its derivative as above.
The two signs of the derivative have combined mass at most 2P and
sum of maxima at most 2D. Their combined total variation is at most 4D.
Indeed the lossless density K₀ has a derivative with one positive
and one negative extremum. Differentiating K=exp(−γt)K₀ gives

    ∫ |K″| ≤ ∫ |K₀″| + γ ∫ |K₀′| + γ ∫ |K′| ≤ 4D₀ + 4γP ≤ 4D,

where D₀ is the lossless derivative bound and P is taken from the
lossless kernel. Splitting signs preserves the total variation, and
averaging delays cannot increase the bounds. Use the centred-tent
calculation with mass 2P and peak parameter 2D. This leaves the sample
budget coefficient unchanged. The model and data remain as above.

真实示值减去真实弦线的差在每个结点为零，所以分段切点没有这部分
的边界代价。对直接核分部积分后，将核导数正负部分分别与三角上界
配对。两者总质量至多 2P，峰值之和至多 2D，总变差至多 4D。指数
延迟平均不增加这些量。样点误差系数不变，另计坏点、旧段和镜像项。

## Are the printed steps real? / 打印时间能识别实际步长吗？

[Tomanek's dissertation](https://scholarsmine.mst.edu/doctoral_dissertations/3161/)
(2022, printed p. 18, Appendix B pp. 100–101, 108, 123–124,
[PDF](https://scholarsmine.mst.edu/cgi/viewcontent.cgi?article=4166&context=doctoral_dissertations),
SHA-256 bbb385559f703892ee61d25b7f635f7901050c7949829acb829f2a7c4e6fd425)
reports type T probes (±0.5 °C), MAX31856 and nominal 200 ms sampling.
Its listing increments a counter after reading channels in order. It
enables only TC1, whereas the files have six channels. Treat this as
a candidate mechanism. No firmware identity, calibration certificate
or bound on sample skew follows.

The active register array starts with 0x98, 0x07. Under the
[MAX31856 data sheet](https://www.analog.com/media/en/technical-documentation/data-sheets/MAX31856.pdf)
(pp. 4, 19–20) this selects continuous conversion, 60 Hz rejection,
disabled internal cold-junction sensing and one T conversion per
reported converter result. Only ten bytes are written in that loop,
so the last two zero entries for the junction are outside it. Check
the reference separately. A converter period does not specify an
effective shutter, bandwidth or the temperature of the terminals.

Run from the installed checkout. The first command tests a binary32
counter increment of 0.2 s followed by adding 0.005 and extracting two
decimal digits as in [AVR serial printing](https://github.com/arduino/ArduinoCore-avr/blob/1.8.6/cores/arduino/Print.cpp#L227-L250).
It reproduces all 4009 and 4211 labels, including the long steps ending
at zero-based indices 1917, 2739, 3558. Thus the 30 ms departure from
ideal time need not represent elapsed-time error. An ideal timer can
entirely miss the 2.5 Hz sine detected at 23.34% of peak in the worst
phase on printed labels.

```sh
python -Werror -m benchmarks.fin_logger ../50ss1.csv ../50ss2.csv
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv --ideal-timer --k-range 12 18 --cells 96 --lag-s 2 --mismatch-s .1 --skew-s .01 --loss .9 1 --far-outliers 2 --missing-near --far-drift-K-s 1e-6 --averaged-slew --slew 1 --kernel-skew --recent --spike-area --centred
```

Repeat with `--loss 1 1.1`. Independent drift floors are .101160 and
.101441 K on ideal ticks. All previous caveats about assembly and
conditional inputs apply. Default runs retain the printed labels.

论文第 18 页给出 T 型热电偶、±0.5 °C、MAX31856 和标称 200 ms。
附录 B 依次读数并累加时间。所列版本仅开一路，不能确认六路实测固件。
寄存器配置指向连续转换、60 Hz 抑制、关闭内部冷端测温、单次转换值。
循环只写前十字节，未写末两项冷端零值。端子温度、实际响应、通道
偏斜和校准仍缺依据。按单精度累加和串口两位输出能复现两份记录
全部标签，三处 0.21 s 未必是真实时差。理想等距时钟可完全漏掉
2.5 Hz 正弦。第二行再换上述损失范围，两档独立漂移下限为
.101160、.101441 K。仅事后条件分析，仍有组装误差，默认保留原时间。

### Drifting reference / 变参考

Add `--reference-K-s .00001` to both ideal-timer commands. This is
a hypothetical additive drift D common to both indications in near
units before relative gain, with D(0)=0 and bounded derivative.
It may differ between runs. For paired windows these conditions apply
to the far-window mean drift. Bound the slew of the near indication
including drift. The separate ambient term describes physical forcing.

Let G be the nonnegative finite-rod boundary kernel, g its integral,
E the normalized far lag, a,b the lag times. Inserting a common offset
into the near prediction leaves the far difference

    D − G * D − (a−b) E * G * D′.

Per unit slew, the first two terms together cost at most the time
integral of 1 minus cumulative G, hence at most t. By the uniform-start
identity above the integrand is R plus γ times cumulative R. Its integral
is bounded by (1−g)/γ + t(1−g), using the lower decay for the first
term and the upper for the second. Add at most the lag mismatch.
Use the latest possible sample time and charge each row separately.
Independent far-drift floors fall to .098737 and .098653 K. Neither
excludes .1 K or constructs a feasible record.

在两档理想时钟命令加入上述选项。假定近端单位下、相对增益之前两路
同时加上从零开始的漂移，逐试验可异，配对窗下针对远窗均值。近端限速
含漂移，真实环境变化另计。共同项先作差再按单位变化率计费，核的
阶跃余量积分不超过时长，也不超过上式给出的初场与损失两项之和，
另加滞后差。各行按最晚可能时刻计。两档均转为未决，不能据此确认可行。

### Triangular sampling / 三角采样窗

Add `--near-triangle --far-triangle --paired-widths --near-width-s .2 --far-width-s .19 --ambient-K-s .0001 --lag-area`
to the two ideal timer commands, omitting reference drift. The two
independent far drift floors are .100131 and .100525 K. The shapes
are synthetic assumptions. No MAX31856 response has been identified.

Each flag replaces just that rectangular aperture by a symmetric
unit-area triangle over the same full width W. Without pairing, mean
absolute displacement at skew s≥0 is s + W max(1−2s/W,0)³/6 by
integrating both sides of the vertex (s alone for zero width).
With the fixed-window assumptions above, match equal quantiles.
Two triangles cost |A−B|/6 seconds. For triangle A and rectangle B,
substitute v=√(2−2p) on the upper half of quantiles p. Both halves
together give the integral of v(1−v)|A−B(1+v)| over [0,1]. Split at
A/B−1 if internal. Equal widths now cost W/12 when shapes differ.

两档理想时钟命令加上所列参数，不加参考漂移。近远路可分别选同全宽、
单位面积、对称三角窗。固定配对假设下按同分位比较，同形三角窗按
宽差的六分之一收费，等宽异形仍须计窗宽的十二分之一。远路独立漂移
两档下限为 .100131 和 .100525 K。形状是假设，未辨识转换器响应。

### Type T junction pair / T 型热电偶双接点

```sh
os-physics examples/type_t.json
echo '{"kind":"type_t","reference_C":25,"compensation_C":0,"indicated_C":26.27080228578538}' | os-physics - --fields hot_C,rise_K
```

Use [NIST Monograph 175](https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nistmonograph175.pdf#page=267)
(Burns et al., 1993, p. 253, tables 9.3.1 and 9.3.2,
SHA-256 b266a62d60fbfbf7b8ee8fe8e642325d2091b15efa77b5c4ce24ce9ca1fed0a2).
The model evaluates the ITS-90 forward functions E in microvolts
and numerically inverts them on −200 to 400 °C. Tests compare six
fixed points at the table precision. Supply actual terminal temperature
reference_C and temperature used for compensation compensation_C.
Give exactly one of hot_C, wire_uV, indicated_C. The ideal wire voltage
equals E(hot) − E(reference). The indicated temperature solves
E(indicated) = wire_uV + E(compensation). The error field compares
indication with hot junction temperature, while rise_K is hot minus
reference. Both temperatures must be inside the supported range.

In this synthetic example the terminals are at 25 °C and the hot
junction at 50 °C. With 0 °C compensation the 1043.7445 µV signal gives
26.2708 °C, although the rise is 25 K. This calculation omits converter
lookup error, dynamics, quantization, material variation and gradients
across terminals. See the [converter reference registers](https://www.analog.com/media/en/technical-documentation/data-sheets/MAX31856.pdf#page=24).
Neither the register contents nor the actual junction temperatures of
the measured runs are known. Do not apply this as a measured correction.

按 NIST 175 第 253 页正向多项式算微伏，在 −200 至 400 °C 反解，
以六个固定点核对。reference_C 为实际端子温度，compensation_C 为
用于补偿的温度，另给热端温度、导线电压、示值之一。示值误差相对热端，
rise_K 为热端减端子。合成端子 25 °C、热端 50 °C、按零度补偿时，
理想示值 26.2708 °C，实际温差 25 K。未计转换器查表、动态、量化、
材料与端子温度不均。原试验的端子温度和寄存器内容未知，不能据此
修正实测记录。

### Reference ambiguity on recorded codes / 记录示值的参考歧义

```sh
python -Werror -m benchmarks.fin_junction ../50ss1.csv ../50ss2.csv --terminal-C 20 25 30
```

Condition on instantaneous indications, zero compensation and constant
terminals at room temperature R. Each code z can arise from excess
E⁻¹(E(z)+E(R))−R. Inverting and converting forward reproduces the same
code for each hypothesized R. This alone cannot identify R. Nonlinear
conversion of averaged indications is outside this check.

At 25 °C the largest absolute changes on TC2 and TC3 are 0.618798 and
0.236823 K. On just these sampled codes an affine approximation can
absorb almost all of each change. Draw the chord between extrema.
If any line has maximum error e, its discrepancy from the chord is
at most e throughout by endpoint interpolation. Hence half the largest
absolute chord residual is a lower bound. Shifting the chord by the
midrange residual gives an upper bound of half the residual range.
Both yield 1.0812 and 0.3229 mK to shown precision.

Add `--terminal-C 25` to both ideal-timer commands with point samples.
Apply **all** sample errors, gains, lag and speed assumptions after
conversion to excess. Separate far-drift floors become .095170 and
.094874 K. The .1 K question in these new units remains unresolved.
This is a conditional reinterpretation, not evidence of actual settings
or a repair of either failed prediction.

假定瞬时读取、零度补偿、端子恒等于室温 R。各 R 都可反解出重现相同示值
的温差，无法单靠示值确定 R。假设 25 °C 时两路最大变化为 0.618798、
0.236823 K。取极值点弦线，最大绝对残差之半为仿射逼近误差下限，平移
弦线可达残差极差之半，两路约 1.0812、0.3229 mK。两档理想时钟点采样
命令加上述参数，所有误差和物理假设作用于换算后的温差，下限 .095170、
.094874 K，仍未决。未更改原数据或两次失败，不支持据此认定仪器配置。

### Two terminals or one? / 两路共用冷端吗？

```sh
os-physics examples/type_t_pair.json --fields shared_difference_K,separate_difference_K
```

Supply two ordered indication intervals, one compensation temperature
and an interval of possible terminal temperatures. Both reported
differences are second minus first **rise above the respective terminal**.
The shared case uses one terminal temperature. The separate case lets
each vary independently within the given range. Indications may vary
independently in either case. The synthetic example gives +0.17892 to
+0.20177 K shared and −0.05475 to +0.43525 K separate.

For fixed indication z, hot temperature H solves
E(H) = E(z) − E(compensation) + E(R). Thus H′(R)=E′(R)/E′(H).
The test checks strictly positive slope and curvature by rational
Bernstein coefficients on 100 °C panels for the stored polynomials.
They join in value and slope at zero. Hence H−R is monotone for
fixed z, and H₂−H₁ is monotone for any fixed pair, since the order
of H₂ and H₁ cannot change. Evaluate both terminal endpoints and
opposite indication corners. The enclosures concern ideal inputs.
The numerical inversion has no directed rounding certificate.

给出两路示值区间、一个补偿温度与端子温度范围。取第二路相对自身端子
的温升减第一路相对自身端子的温升。共用时端子同温，分开时独立变化。
示值误差独立。合成例共用时为 +0.17892 至 +0.20177 K，分开则跨零。
测试用有理数 Bernstein 系数检查斜率与曲率为正，由上式得固定示值的
温升和固定示值对的差都随参考温度单调。只需两端点与相反示值角点。
未计器件误差，求逆未作定向舍入认证。

### Bounded terminal separation / 冷端温差限幅

```sh
python -c 'from pathlib import Path;import json; d=json.loads(Path("examples/type_t_pair.json").read_text());print(json.dumps(dict(d,terminal_difference_K=7.7)))' | os-physics - --fields coupled
```

Limit the absolute difference between the two terminal temperatures.
At fixed opposite indication corners the rise difference varies
monotonically with each terminal alone. In the rectangle clipped by
the limit, check all vertices and both diagonal edges. An extremum
can occur inside an edge. Use panels (default 64) equal segments
per edge and report actual sampled witnesses separately from the
outer interval. The derivative tests above give 15 < E′ < 63 and
0 < E″ < 0.5 in µV and °C units on each smooth piece. In
H″ = (E″(R) − E″(H) H′²)/E′(H) both numerator terms are nonnegative
before subtraction. Hence |H″| ≤ (0.5/15)(63/15)². The first derivative
is continuous at zero. Charge twice this bound times segment length
squared divided by eight, using the first terminal as parameter.
Floating errors remain outside this estimate.

At 7.6 K the synthetic lower bound stays above +1.45 mK. At 7.7 K,
terminals near 20.071875 and 27.771875 °C with indications 12.005
and 12.195 °C give −0.693 mK. This concerns rises above separate
terminals. A common ambient has not been established.

限制两路端子温度之差的绝对值。固定相反示值角点后，差值对单个
端子温度单调，需查裁切矩形的顶点和两条斜边。沿斜边可能有内部
极值。默认各分 64 段，按上式二阶导数界限插值误差，另报可行样点。
合成例限 7.6 K 时下界仍大于 +1.45 mK，限 7.7 K 时可得 −0.693 mK。
仅指各自相对端子的温升差，未确认共同环境，未计浮点误差。

### Voltage averaging / 电压平均

```sh
os-physics examples/type_t_window.json
```

Supply matching lists of times in seconds, hot and reference junction
temperatures in °C, and nonnegative relative weights. Each varies
linearly between knots. Normalize the aperture by its time integral.
Average E(hot)−E(reference) first, then add the fixed compensation
voltage and invert for indicated_C. Compare static_C from the two
weighted mean temperatures. Their difference nonlinear_change_K is
positive 67.94 mK in the triangular synthetic example. The actual
mean temperature difference is 15 K.

Split at either temperature crossing zero. On each part the weighted
voltage has degree at most 15, so eight Gauss points suffice in exact
arithmetic. This assumes the supplied junction histories and the
specified order of operations. It excludes converter lag, clipping,
finite precision and unknown sampling. It cannot establish what the
rod logger averaged.

按秒给严格递增时刻，两端温度用摄氏度，非负相对权重按时间积分归一。
三条曲线在结点间线性。先平均电压差，再加固定补偿电压后反解。
与先平均两端温度所得示值相比，三角窗合成例高约 67.94 毫开尔文，
实际平均温差 15 K。两端过零处分段，加权被积式最高 15 次，每段八点
高斯积分。未计转换器滞后、削顶、数值舍入和未知采样，不能确定原记录
采用何种平均次序。

### Shared errors during an exposure / 曝光内共同误差

```sh
python -c 'from pathlib import Path;import json; d=json.loads(Path("examples/type_t_window.json").read_text());print(json.dumps(dict(d,common_error_K=1)))' | os-physics - --fields indicated_range_C
```

Optional hot_error_K and reference_error_K are independent nonnegative
bounds, scalar or one per knot with linear interpolation. Add a common
error of either sign up to common_error_K (scalar) simultaneously to
both junctions, keeping compensation fixed. The error may vary freely
within the exposure. With positive aperture and increasing E, take
opposite independent extremes. Since E′ increases, the derivative
of E(h+d)−E(r+d) in d has the sign of h−r. Split again where the
junctions exchange order and at shifted zero crossings. A common
error of 1 K gives 40.03731–40.09860 °C, versus 38.09480–42.03318 °C
for independent 1 K errors without a common term. These ideal
pointwise extremes allow switching at a crossing. A constant drift
or a bounded rate may narrow them. Excludes arithmetic error.

两路独立误差限可用标量或逐结点线性插值，另加同时作用于两接点的
共同误差标量限幅。补偿固定，误差可在窗内自由变化。独立误差取
相反端点，共同误差按两路温度高低选符号，另在次序互换及偏移后
过零处分段。共同 1 K 对应 40.03731–40.09860 °C，各自独立 1 K
则为 38.09480–42.03318 °C。若误差恒定或限速，范围可能更窄。
不含舍入误差。

### Repeatability of the drifting reference / 参考漂移的重复性

Save the two ideal-timer fin_memory outputs above (loss .9–1 and
1–1.1, point samples, independent far drift 1e−6 K/s, no reference
charge yet) and run on each trusted JSON file.

```sh
python -Werror -m benchmarks.fin_reference ../low.json --rate .00001 --difference-K .004
```

Retain the same disjoint signed supports. Assume the same rod kernel
and relative gain in both runs. Split D − G*D into (1−g)D and
gD − G*D. The latter costs at most the first moment of G per unit
slew. This moment is the integral of g minus cumulative G, bounded
by the integral of R above, at most (1−g)/γ. Charge each observation
this bound and the lag mismatch separately. For the first term move
each sample to nominal time at its own maximum shift cost. Integrating
the absolute signed suffix sum then prices one common drift history
from zero. Replacing either run by the other costs at most the stated
same-time difference times that run's absolute weights, all multiplied
by 1−g. Use the cheaper direction or independent histories. Keep the
separate far drift indexed by recorded ticks. Only the support arithmetic
is rational after floating point assembly.

On the already scored records the two lower bounds in K are .100899
and .101187 for identical histories, .100146 and .100430 at 4 mK,
.099769 and .100052 at 6 mK. Without a difference limit they are
.098230 and .098505. These fixed supports can be weaker than solving
again. No repeatability or actual bandwidth has been established.

两份已评分实测按上文两档理想时钟输出复算，近端单位下共用漂移从零
开始，限速每秒 10 微开。分离直流损失项与核的一阶矩，前者按时偏
逐行计费，再按有符号后缀和积分。用两试验同一时刻最大差乘较小一组
绝对权重，限制更换漂移历程的代价。滞后差逐行计，远端独立漂移仍按
记录时标。假定两次传热核和相对增益相同。4 毫开时两档都排除 0.1 K，
6 毫开时第一档未决。仅固定支持的条件下限，未证重复性或带宽，
未更改原留出失败。

### One uncertain timer scale / 一个共同计时倍率

Repeat the two point-sample, ideal-timer fin_memory commands, adding
`--seconds-per-nominal-second .999 1.001`. Here the 0.2 s period
is nominal. Assume one constant factor s shared by both channels
and runs, with physical time equal to s times nominal time. A physical
5 m/s series label provides no such clock calibration.

In nominal time the same thermal equation has conductivity sk and
loss sh. Their ratio is unchanged. This ambiguity persists even with
the reflecting tip. In the bound, relax both scaled ranges independently.
Divide lag, mismatch and skew upper bounds by the smallest factor.
Multiply slew limits by the largest factor and curvature by its square.
Charge independent far drift also for displacing each reading by its
physical skew. The saved coefficients and times use nominal units.
Thus the fin_reference command takes `--rate .00001001` for a physical
10 µK/s, keeping `--difference-K .004`. No exposure widths or nonlinear
time warp are covered by this switch.

按两次试验、两路共用固定计时倍率，物理时间等于标称时间乘倍率。
改用标称时标等效于导热与散热同时乘该倍率，有限杆也不能单独辨识。
外包络分别放宽两者，并换算滞后、时偏、变化率及曲率。独立远表漂移
另计物理采样时差。输出为标称时标，参考漂移需按上界倍率另换算。
这里仅假设点采样，不包含窗宽及非线性时标。

The two separate far drift floors are .101000 and .101290 K.
Including the reference term above gives .099985 and .100279 K.
The first loss range is unresolved under this relaxation. The
second still excludes 0.1 K subject to assembly error and assumptions.

两档独立远表漂移下限约 .101000 与 .101290 K，再含上述共同参考为
.099985 与 .100279 K，第一档改为未决。未证真实时钟精度。

Add `--local-loss` to the first clock command before repricing.
The integral of the second derivative of the kernel with respect
to loss decreases with loss, since the integrand is a fixed positive
kernel times squared age and an exponential decay. At the lowest
loss, restrict the golden-ratio maximum to the effective distance
interval of each cell. The first bound improves to .100789 K without
changing the observations or physical ranges. The global calculation
above stays available and its unresolved result is retained.

第一档另开局部损失插值界。对损失二阶导的积分随损失递减，因此在
最低损失处按每格有效距离截取黄金分割点极值。计时及物理范围不变，
下限 .100789 K。保留原全局界的未决结果和原留出失败。

### Can all six channels be stale at once? / 六路能否同时保持旧值？

```sh
python -Werror -m benchmarks.fin_updates ../50ss1.csv ../50ss2.csv
```

Assume synchronous refresh of one six-vector on a fixed period,
read at exact nominal 0.2 s intervals. After each read allow an
arbitrary additive offset common to all six values and rounding to
the nearest 0.01 K (both ties allowed). If no refresh occurred, the
range of the six increments cannot exceed 0.02 K. The two scored runs
each have only ten such edges. For a second hypothesis also require
unshifted held codes on the 1/128 K grid of the
[MAX31856](https://www.analog.com/media/en/technical-documentation/data-sheets/MAX31856.pdf)
(p. 1). In 1/3200 K units the offset intervals at fixed codes have
integer endpoints. Enumerate integer offset differences and intersect
possible first-offset residues modulo 25. This leaves only edges
417 and 2514 in run one and 1742 in run two (later zero-based row).

For period P longer than 0.2 s let r = 1 − 0.2/P. Cumulative missed
updates by row j equal ceil(jr + φ), −1 < φ ≤ 0. Enumerate subsets
of the sparse optional edges. For miss m at j require
m−1−jr < φ ≤ m−1−(j−1)r. Include the final count. Eliminate φ by
pairing every lower and upper bound, using rational arithmetic.
A run of L required updates implies Lr < 1, limiting subset size.
The period suprema in ms are 200.12804 and 200.11142, or 200.09547
and 200.08107 on the grid. These are necessary restrictions under
the stated assumptions. Asynchronous converters, drift after holding,
per-channel corrections or other formatting can invalidate them.
They do not measure bandwidth, exposure or actual elapsed time.

假定六路按固定周期同步刷新并保持，每隔标称 0.2 秒读取，允许逐行
任意共同加性修正，再四舍五入至 0.01 K。若未刷新，六路增量的极差
至多 0.02 K。两试验各仅十处可能。再假设原码在 1/128 K 格点，
按整数区间交集只余第一组第 417、2514 行及第二组第 1742 行
（从零起算）。枚举可能漏更新位置，按上式消去相位，周期上确界
分别由 200.12804、200.11142 毫秒缩到 200.09547、200.08107 毫秒。
异步转换、分路修正和不同打印过程可能破坏前提。不能据此推断实际
带宽、曝光或物理时钟。

Add `--printed` to instead test the labels as exact elapsed times.
Let nᵢ be cumulative refreshes by centisecond tᵢ and x the number per
centisecond. A common phase exists precisely when for each i < j,

    nⱼ − nᵢ − 1 < (tⱼ − tᵢ)x < nⱼ − nᵢ + 1.

For periods above 200 ms every mandatory 20-centisecond edge has
one refresh. On such runs the phase inequalities interpolate, so
only endpoints matter. Branch over optional edges and longer steps,
allowing two refreshes in 21 centiseconds. The period suprema in ms
become 200.12015 and 200.12522, or 200.10024 and 200.09323 with
the grid. The first ungridded maximum decreases. Extra elapsed time
at selected edges can make the previously limiting phase infeasible.

加上述参数把打印时刻另当精确时间。按每对时刻的累计更新次数差
消去共同相位。常规必更新段只需两端，21 个百分之一秒内允许两次。
两次上确界分别为 200.12015、200.12522 毫秒；按格点则为 200.10024、
200.09323 毫秒。局部多出的时间可能排除原相位，不能只按总时长缩放。

### Independent refresh phases / 独立刷新相位

```sh
python -Werror -m benchmarks.fin_stagger ../50ss1.csv ../50ss2.csv
python -Werror -m benchmarks.fin_stagger ../50ss1.csv ../50ss2.csv --fixed
```

Allow separate periodic refreshes with unknown phase and period.
Each channel is read at exact 200 ms intervals, possibly at its own
fixed offset. A post-hold correction changing by strictly less than
0.01 K per interval, followed by nearest-centikelvin rounding, permits
a stale value to move by one printed unit. With a fixed correction
and deterministic printing it must stay unchanged. This test relaxes
the actual correction history and repeated-value consistency across
more than two rows.

At period P above 200 ms the missed refreshes lie on a progression
of spacing q = 1/(1−0.2/P) in tick units. With first miss at d in
[0,q), miss i (from zero) occurs on edge j if j−1 ≤ d+iq < j.
For integer p ≤ q < p+1, use bit sets to check possible paths with
jumps p and p+1. On surviving paths eliminate d by pairing bounds
including the first and last count. The smallest feasible spacing
limit gives a period supremum. The sparse synchronous method above
agrees for every subset of up to seven edges.

Across twelve channel/run pairs the resulting upper limits span
200.45819–200.63593 ms, or 200.33378–200.49423 ms with fixed
corrections. These impose no lower limit on the period. A faster
converter can deliver repeated codes. None of the testing establishes
analog bandwidth or the actual sampling schedule.

允许各路按不同相位和周期刷新，每路自身仍按固定 200 毫秒读取。
保持后修正量每步变化严格小于 0.01 K 时，旧值最多改变一个显示单位；
固定修正及确定性打印则须不变。只放宽检验相邻读数。漏更新的实际
位置等间隔，离散行号增量至多两种，用位集合筛选路径后精确消去初相。
十二组周期上确界为 200.45819 至 200.63593 毫秒，固定修正为
200.33378 至 200.49423 毫秒。不限制更快刷新，不证明带宽或实际时序。

Add `--shared` for one period but independent phases across all twelve
channel/run pairs. Intersect **unions** of open spacing intervals before
selecting a period. The upper limits drop to 200.30558 ms and, with
fixed corrections, 200.21383 ms. For the first calculation q must
exceed 1311/2 ticks. At q=13111/20 the output lists first-miss phases
and skipped edges for each channel. These are witnesses for the relaxed
edge constraints only. They need not describe a single correction
history or an actual clock.

加上述选项只共用周期，十二组相位仍可不同。各组先取可行间隔的并集，
再跨组求交。上确界分别为 200.30558 毫秒、固定修正 200.21383 毫秒。
输出给出一组漏更新初相及行号，只满足放宽后的边约束，不能确认
修正历程或实际时钟。

### Installed period check / 安装版周期检查

```sh
os-physics examples/refresh_period.json --fields exact_sup_s,example_period_s,schedules
python -Werror -m benchmarks.fin_stagger ../50ss1.csv ../50ss2.csv --emit | os-physics - --fields exact_sup_s,period_sup_s
```

Supply positive readings in K under channels_K. Each record uses the
same exact interval_s and has its own phase. All share one periodic
refresh interval. Between two reads holding the same value, an
additive correction can move at most correction_K_s × interval_s,
and each reading can have error_K absolute error. Larger differences
than this drift plus twice the error require a refresh. Use decimal
values as printed after JSON parsing. The search returns the exact
rational supremum in seconds (null if unbounded), a floating version,
and one feasible schedule for these **edge conditions**. Each first
skip and spacing is in read ticks. A skip at x belongs to edge
floor(x)+1. The example permits a period approaching 0.4 s and shows
a 1/3 s schedule. It does not require one physical value that fits
every reading in an uninterrupted hold. If the work_limit on path and
interval processing is exceeded, increase it or shorten the record.
No exclusion follows from a failed search.

For the scored records the emitter adds a constant 273.15 K to the
excesses solely to compare differences. These are not estimates of
absolute temperature. Default half-bin 0.005 K reproduces the previous
one-unit edge test. With --fixed, zero error reproduces exact equality.

各路独立相位、共用刷新周期和固定读取间隔。保持同一码时，两次读数
差不能超过修正限速乘时距加两倍绝对误差。用 JSON 读入后的十进制
表示作有理计算。返回周期上确界（无界时 null）及一组满足相邻条件
的时序。首次漏更新及间距按读取周期计。合成示例上确界 0.4 秒，
示范周期三分之一秒。未要求整段保持对应同一真值。超过计算工作量
限值不作排除。两份实测超温仅为比较差值而平移 273.15 K，不能解释
为真实绝对温度。默认半格误差与固定模式分别对应上述两种边条件。

### Whole holds / 整段保持

```sh
os-physics examples/refresh_hold.json --fields exact_sup_s,schedules
```

Set whole_holds to true to require one value plus a channel-specific
bounded-rate correction throughout each hold. Start from the first
reading interval, expand by one step of drift and intersect with
the next interval. An empty intersection rules out this sequence
of skipped updates. At a refresh the unconstrained new value can
absorb any existing correction. There is no common drift across
channels in this model. The synthetic five-reading staircase has
overlapping adjacent bins but no three consecutive bins intersect.
Its unbounded adjacent-only result becomes a 0.6 s supremum.
For the scored examples the earlier spacing limits exceed two ticks.
Skips are isolated there, so these hold constraints add nothing.

启用 whole_holds 后，同次保持期间要求同一个值加分路限速修正。
示值区间按单步漂移放宽后再与下一示值区间求交，空集排除整段。
刷新后新值不受约束，可吸收已有修正。合成五级台阶逐对相交、
连续三点不相交，周期从无上界收紧至 0.6 秒。已评分例中漏更新
间距下限大于两步，没有连续漏更新，故不再收紧。

### A continuous correction on each code lattice / 原码格点上的连续修正

```sh
python -Werror -m benchmarks.fin_code_phase ../50ss1.csv ../50ss2.csv --rate 1e-5
```

Assume independent correction histories within a shared refresh period,
exact 200 ms read spacing, 1/128 K code spacing, then an additive
correction and nearest-centikelvin printing. Allow both ties. Use
1/3200 K units. Half a printed bin is 16 and the raw spacing is 25.
An isolated hold with identical readings can always fit a correction
step ≤7 because two bins translated by this amount still overlap by
at least 25. Consecutive mandatory updates in each record force the
miss spacing above two ticks. A single refreshed reading fits any
correction by choosing a fresh code. No restriction is put on code
increments or the starting correction.

When a held reading moves by one centikelvin, the correction must
cross the shared bin boundary modulo 25 in the observed direction.
Expand the last reachable correction interval by the allowed drift
until the first read of the new pair. Measure the distance from the
incoming side to the closest translated boundary. Any unused part of
the step can extend beyond that boundary, giving the next interval.
Test these conditions for every candidate schedule before intersecting
periods.

For correction slew 0, 1, 10 and 100 µK/s the two scored records give
joint period suprema 200.26103, 200.26103, 200.27829 and 200.30558 ms.
At zero slew the result differs from deterministic fixed printing
because a tied code can be printed differently on successive reads.
This is a deliberate relaxation. Physical converter phases, starting
references, bandwidth and actual drift remain unknown.

假设每路独立连续修正，共用刷新周期，允许舍入中点两种输出。保持
同一码而示值相差一格时，修正必须沿变化方向穿过相邻显示格的公共
边界。用 1/3200 K 为单位，按模 25 的格点计算到下个边界的最短有向
距离，并保留该步剩余可达区间。限速每秒 0、1、10、100 微开时，
周期上确界如上。零速也允许正好卡在边界时打印不同值，因此与固定
确定性打印结果不同。未证实际固件、带宽及漂移。

### One correction per read / 同次读取共用修正

```sh
python -Werror -m benchmarks.fin_code_common ../50ss1.csv ../50ss2.csv --rate 1e-5
```

Keep distinct refresh phases and one common period. Assume all six
values are read at the same instant, then corrected with the same
additive offset within each run. Split q at every projected interval
endpoint. Within each open subinterval the possible skipped edges are
constant. Try combinations of per-channel schedules, rejecting any
prefix whose chronological union of code changes fails the correction
arc test. Simultaneous opposite changes at the same boundary pin the
correction there on both reads. Different residues at one edge cannot
both occur. The two runs can have different correction histories.

At 10 µK/s the shared-period upper limit decreases from 200.27829
to 200.24588 ms. With zero drift and both ties allowed it decreases
from 200.26103 to 200.23495 ms. These conditional exclusions assume
the code grid and simultaneous reads. They do not identify the logger.

每次试验共用修正，保持不同刷新相位但同时读取六路。按各路可行区间
端点切分漏更新间距，逐路尝试并按时间合并边界约束。同一边的边界
余数不同则排除。相同边界正反同时变化时，两端修正须恰好位于边界。
每秒 10 微开限速下上确界收紧至 200.24588 毫秒，零漂移允许中点
两种打印时为 200.23495 毫秒。仅比较假设。

### Replay the raw code choices / 逐行回放原码选择

```sh
python -Werror -m benchmarks.fin_code_common ../50ss1.csv ../50ss2.csv --rate 1e-5 > ../phase.json
python -Werror -m benchmarks.fin_code_replay ../50ss1.csv ../50ss2.csv ../phase.json --margin 1
```

The replay checks the proposed skipped edges against the phase
inequalities. Independently propagate all reachable correction residues
modulo one raw step on a grid of 2,000,000 units/K. For each possible
increment, intersect the two raw-code intervals for every held change.
Backtrack one correction history per run, then check that every read or
held pair admits a multiple of the raw step. The output supplies the
initial correction and nonzero changes at zero-based rows in grid units.

At 10 µK/s the proposed period 16289/81345 s (200.245866 ms) fits
both records even after shrinking every half-bin by 0.5 µK. The
relaxed supremum above is 200.245881 ms. At zero slew the proposed
4091/20431 s fits both with closed bins. The inward-margin replay
of that schedule fails at rows 2527 and 1410 respectively. This does
not exclude other schedules. The trial permits arbitrary fresh codes
and one shared correction per trial. It imposes no thermal equation,
true bandwidth or hardware identity.

先核对相位，再用每开尔文两百万格的整数位集合逐步传播修正余数。
回溯得到每次试验一条修正历程，并逐行检查原码格点。每秒 10 微开时
候选周期 200.245866 毫秒可同时重现两份记录，即使每个半格向内缩
0.5 微开。零漂移候选用闭区间可行，向内收缩后分别在第 2527 和
1410 行失败。仅限给定时序和修正格点，未排除其他时序。自由更新的
原码不受热方程限制，不能据此推断实际转换过程。

### Fixed clock with uncertain reads / 固定刷新与读取错位

`os-physics examples/refresh_clock.json` checks a specified period. All
groups see the same refresh instants φ+kP, including a refresh exactly
at the read. Each group chooses one time per strictly separated closed
window for all its channels. Different groups choose independently.
Every refreshed channel may take any real value, held until the next
refresh, with independent absolute reading errors ≤ error_K. No code
grid, thermal law, drift or lost updates. Use one group per synchronous
scan, or distinct groups for separately read thermometers. Supply the
clock origin and assumptions in source.

Within each group, keep the earliest possible start s of a constant
suffix by requiring each channel range ≤ twice the error. The earliest
slot at row j is floor((x_j−φ)/P), with x_j the largest of the window
start, previous x and x at s−1 plus P (omit absent terms). This enforces
order and a refresh after every incompatible prefix. Taking earlier
slots cannot hurt later rows. For window end b, exclude phases in
(b,x_j] modulo P if x_j>b. Intersect the remaining arcs over all
groups. Exact fractions use decimal inputs, 0 represented by P. The
example allows (40,190] ms. To replay a witness take the later of
the window start and φ+slot·P. Slot indices can be negative.

安装示例检验指定周期。所有组共用刷新相位，恰逢刷新时读取新值。
组内各路在每个闭时间窗同时读取，窗间严格分离，组间独立选时。
假定更新后任意实值保持不变，各读数误差独立且绝对值不超过 error_K。
各路极差不超过两倍误差的最长后缀给出最早可共用的行，之前一行到
当前行至少刷新一次。依次选最早槽位，剔除超过窗末的相位。返回
左开右闭的精确秒数区间，零相位用周期表示。示例允许 (40,190] 毫秒。
按窗口开始与相位加槽号乘周期的较晚者回放。未计格点、热模型、漂移
及漏刷新。请在 source 写明时间原点和假设。

### Read timing versus refresh timing / 读取时序与刷新时序

```sh
for opts in '' '--labels' '--labels --separate' '--labels --separate --fixed'; do
  python -Werror -m benchmarks.fin_jitter ../50ss1.csv ../50ss2.csv $opts
done
```

Find the smallest integer µs half-width of identical-radius windows
that admits a common refresh phase within each scored run. Moving
every lower endpoint back by r moves every earliest x back by r.
Upper endpoints advance by r. Bisect this monotone test while windows
remain strictly disjoint. The phase and held edges describe one
witness. Nominal centres are 200 ms apart or the CSV times with
--labels. Use ±0.005 K closed bins or exact printed values with --fixed.

At period 200100 µs, nominal synchronous scans need 2301 and 23351 µs.
Using labels gives 151 and 8351 µs. Allowing six independent read
times per label (--separate) gives 1 µs in both runs. At 200245 µs
this last model needs 443 and 508 µs. A tiny nonzero radius permits
reads either side of the same clock edge. No read order, minimum bus
delay or link between timing errors at different rows is imposed.
These are post-score conditional comparisons, without independent
instrument calibration.

逐次试验共用一个刷新相位，二分搜索最小整数微秒半窗宽，限窗间
严格分离。默认等距同步，--labels 改用时间标签，--separate 再允许
每行各路独立选时，--fixed 将闭区间半格误差改为零。200100 微秒
周期下，两次最小半窗宽从 2301 和 23351 微秒变为 151 和 8351 微秒，
再降至各 1 微秒。极小错位就允许各路分处同一次刷新前后。未规定
总线次序、最短延迟及跨行相关性。仅作已评分记录的条件分析。

### Serial thermometers / 顺序扫描

`os-physics examples/refresh_scan.json` uses one window per scan, with
the listed channel order and a minimum time d between successive reads
within that scan. Each channel updates at the same φ+kP. The minimum
span (n−1)d must be less than P and fit each window. At zero spacing
ties are allowed. The two-channel example permits (90,110] ms. Reversing
the order leaves no phase. Output reads are exact fractions in order.

For zero-based column c in [a,b], start from a+cd. Enforce the same
channel's incompatible suffix by advancing a slot from the last excluded
row as above. Also take the maximum with the preceding column's x in
this scan. These x values encode earliest slots, not actual read times.
In fact each earlier slot start can delay the current read by at most
(n−1)d from that start, so cannot itself force a higher slot. For every
column require that its slot start fits by b−(n−1−c)d. Reconstruct
the earliest reads by respecting both slot starts and spacing.

每行各路依次读取，行内相邻读取最少相隔 d，取零时允许同时。
最短扫描时长必须小于刷新周期且不超过每行时间窗。从第 c 路最早
允许时间 a+cd 出发，按本路保持段要求及前一路的槽号下限递推。
每个槽的起点都要为后续各路留足间隔。总间隔小于周期，因此从同一
槽起点累加这些间隔不会进入下一槽。回放输出按读取顺序排列，单位
为秒。两路示例允许 (90,110] 毫秒，反序则无解。

```sh
for rev in '' '--reverse'; do
  for d in 0 100; do
    python -Werror -m benchmarks.fin_jitter ../50ss1.csv ../50ss2.csv --period-us 200100 200245 --labels --spacing-us "$d" $rev
  done
done
```

With a common 200100 µs period and printed labels, minimum integer
read radii in µs are (51,51) in channel order and (101,151) in
reverse at zero minimum spacing. Requiring 100 µs between adjacent
reads raises them to (251,251) and (251,301). The 1 µs independent
read witnesses therefore rely on relaxing order. At 200245 µs and
100 µs spacing the pairs are (1183,1226) and (1153,1348). No actual
channel order or minimum spacing was measured.

按标签取窗中心，读取顺序固定时，前述各路自由选时的 1 微秒结果
失效。假设周期 200100 微秒、相邻最小间隔为零，顺序和逆序所需
半窗宽分别为 (51,51)、(101,151) 微秒。间隔改为 100 微秒时增至
(251,251)、(251,301) 微秒。均为条件分析，未测得采集顺序或间隔。

### How many updates can be lost? / 可漏掉多少次刷新？

Set loss_check=true in refresh_scan. Hold the returned phase and
all read times fixed. A lost tick now means the complete channel bank
keeps its preceding state at a scheduled refresh. Exclude the initial
slot, whose state is free, and count through the final read slot.
For each channel and row, let s be the first row of its longest
compatible suffix. If s>0, require at least one retained tick strictly
after the slot of row s−1 and no later than the current slot. This
suffices because the last retained tick then begins a compatible hold.

The singleton intervals identify all individually indispensable ticks
(forced_ticks). Visit intervals in increasing order of their last tick.
If none of the retained ticks hits the current interval, keep its
last tick. Intervals triggering a choice are disjoint, proving minimal
cardinality of minimum_kept_ticks. Other sets with the same size can
exist. Count individual and joint losses separately.

```sh
python -Werror -m benchmarks.fin_jitter ../50ss1.csv ../50ss2.csv --labels --spacing-us 100 --period-us 200000 200100 200245
```

For the returned 200100 µs serial schedules (251 µs radius) the two
runs can lose up to 6 of 4007 and 1 of 4209 scheduled updates. These
are possible omissions at those witnesses, not evidence of actual loss
or extrema over all phases and read times.

设置 loss_check=true，固定回放相位与逐路读取时刻。每次漏刷新时
整组保持旧值。首槽状态任意，从下一槽计至最后读取槽。最长相容后缀
之前一行与当前行之间至少保留一次更新。单点区间给出不可省的更新。
按右端点排序，每次遇到尚未覆盖的区间就选其末点，触发选择的区间
两两不交，故总保留数最少。示例 200100 微秒时两次最多漏掉 4007
次中的 6 次、4209 次中的 1 次。仅限返回的时序，不能确认实际漏读。

### Variable refresh intervals / 刷新间隔可变

```sh
os-physics examples/refresh_band.json
for opts in '' '--labels' '--labels --fixed' '--labels --upper-us 200245'; do
  python -Werror -m benchmarks.fin_refresh_band ../50ss1.csv ../50ss2.csv $opts
done
```

Use fixed simultaneous read times and arbitrary refreshed vectors
with independent closed error bins. Each interval between bank updates
may change within [L,H]. At time t the most recent update must lie in
(t−H,t], as a tie uses the new state. Start from this full interval.
Across each gap retain the old times and generate successive new times
by adding [L,H] and intersecting with the gap, excluding its left end.
At the next read restrict the union by age and by the earliest possible
start of the constant suffix. The last update must follow the read
immediately preceding this suffix. Intervals remain left-open and
right-closed. Backtrack through intermediate updates for a witness.
The work limit counts propagated intervals. Exhaustion raises an error.

The installed example requires three updates in (0,10], (100,110]
and (230,240] ms. With L=100 ms extra updates cannot fit between
these three. Their successive spacings must be below 110 ms then
above 120 ms, excluding any fixed period in the supplied band.

The benchmark uses integer µs and bisects L with H fixed at 210000.
Nominal 200 ms reads give largest feasible L of 200183 and 200081
µs. Using printed labels gives 200201 and 200093 µs. With labels
and H reduced to 200245, the first falls to 200175. With labels,
H=210000 and zero reading error, the pair is 200057 and 200093.
Each trial allows different clocks within the band. A feasible
schedule places no bound on physical bandwidth.

安装例固定同步读取，允许整组更新间隔逐次改变。最近更新时刻应在
(t−H,t] 内。跨读数间隙保留旧时刻，并反复加上允许的间隔范围，
裁剪到间隙内，再按最大年龄和相容保持段剔除。回溯输出一条刷新
历程。算例前三个必须更新的窗要求前后间隔分别小于 110 毫秒和
大于 120 毫秒，且不能插入额外更新，故范围内恒定周期无解。实测
记录仅用于评分后分析。按时间标签、允许 210000 微秒上限时，两次
允许的最大整微秒下限为 200201、200093。将上限压低至 200245 微秒，
第一次降至 200175。未识别实际时钟或热带宽。

### Faster conversion than reading / 转换快于读取

```sh
python -Werror -m benchmarks.fin_fast_clock ../50ss1.csv ../50ss2.csv --labels
```

The [MAX31856 data sheet, p. 4](https://www.analog.com/media/en/technical-documentation/data-sheets/MAX31856.pdf#page=4)
lists 82 and 98 ms as typical subsequent automatic conversion times
including the cold junction at 60 and 50 Hz rejection respectively.
Use these as alternative fixed periods. The single-channel listing
discussed above disables the internal junction sensor. Neither value
establishes the configuration of the recorded channels.

Read TC1 at the label, then TC2 through TC6 every 100 µs. Keep all
channels on one refresh phase with closed half-bin errors. For every
required update between two reads project their times to slot indices.
The indices change only at endpoint residues modulo the period. Sweep
these phases and minimise retained updates within each interval. First
discard redundant constraints that contain another required interval.

All phases fit both runs for both periods. No individual tick after
the initial slot is compulsory. Nevertheless at 82 ms the first run
needs 4000–4002 retained updates depending on phase. At most 5773–5776
can be omitted. For 98 ms it needs 4001–4002 and can lose 4177–4179.
There may be several opportunities between scans but losing all of
them can contradict the data.

数据手册第 4 页含冷端的连续转换自第二次起典型值为 82、98 毫秒。
仅将其作为两种假设，不能确认原试验模式。按时间标签读第一路，
后续逐路相隔 100 微秒，共用刷新相位。按读取时刻对周期的余数
划分相位区间，逐区间最小化保留次数。两次记录两种周期的全部
相位都可行，无单个更新必不可少，但不能同时全部漏掉。第一组
82 毫秒时至少保留 4000 至 4002 次，具体取决于相位。

### Calibrating a voltage chain / 电压链独立标定

```sh
os-physics examples/type_t_calibration.json --fields gain,reference_C,queries,holdouts,joint_compatible
```

For one unchanged terminal R and positive gain g, assume a measured
voltage y = g(E(T)−E(R)) + b in µV before compensation. Supply closed
ranges for R, g, b (offset_uV), and independently known hot junctions
and voltages (standards). Use the [Type T reference function](#type-t-junction-pair--t-型热电偶双接点)
above. The stored polynomial is evaluated in floating point and the
resulting binary numbers are clipped using rational arithmetic. This
does not bound polynomial, inversion or instrument errors.

Write c=b−g E(R). The intercept lies between b_min−g E(R_max)
and b_max−g E(R_min). Each observation adds two half-planes by
overlapping its reading interval with [g E(T_min)+c,g E(T_max)+c].
At each vertex report a feasible terminal and offset. They need not
be unique. For a query signal the hot voltage is (y−c)/g. This ratio
has its extrema at vertices since g is positive. Recover the possible
terminal range similarly using (b−c)/g intersected with its prior.
A null hot_C means the full voltage range cannot be inverted on the
supported interval. Holdouts are tested individually and together
without changing the training estimates. Errors across readings are
independent within the supplied intervals.

The synthetic 25 and 50 °C standards leave R in about [23.74,26.26]
°C and give [37.074,37.193] °C rounded outward for a 499–501 µV query.
The two synthetic checks at 0 and 75 °C each fit, but cannot both
fit one calibration. The table-point test checks the published
reference scale only. No independent voltage standards for the
scored rods are supplied, and the excess columns are not voltages.

假定各次共用端子温度、正增益和补偿前电压零偏，给出独立已知的
热端温度与微伏读数区间。将零偏与端子热电势合并为截距，在增益和
截距平面逐条裁剪。正增益下，反算热端电势的极值可在顶点取得。
输出顶点处的一套端子与零偏，二者未必唯一。留出分别检查和联合
检查，不回填训练结果。合成例 499–501 微伏对应约 37.074–37.193 °C。
另两次 0 和 75 °C 留出分别相容，联合不相容。多项式与求逆为浮点
计算，未含器件误差。公开固定点仅核对参考尺度，已评分数据没有
这种独立电压标定，不能把温差列当电压。

### Separate calibrations at a common terminal / 独立标定共用端子

```sh
os-physics examples/type_t_common.json --fields independent_K,shared_K,lower,upper
```

Use two independent voltage chains as above with one fixed terminal
temperature throughout the standards and queries. Return second minus
first hot temperature. Errors on the two standards remain independent
even when their names match. The synthetic query changes from about
[−1.811,2.769] K with independent terminals to [0.1377,0.8221] K
with a common terminal. These are outer intervals, with sampled
witnesses reported separately. Supply queries that stay within the
reference polynomial range for all independent fits.

Let r=E(R), h=1/g and z=−c/g. This change maps each gain-intercept
polygon to another polygon because the gain is positive. At fixed r
clip it by b_min h+z ≤ r ≤ b_max h+z. Both clipping lines translate
without rotating, never intersecting inside h>0 unless coincident.
Between the values of r at which a line crosses an original vertex,
the optimal hot voltages y h+z are affine in r. Split at the combined
breakpoints. For each section with endpoint voltage changes u and v,
use panels equal subintervals. Bound linear interpolation error for
the difference of inverse temperatures by
(u²+v²)/(16 · 15³ · panels²), from the Type T derivative bounds above.
This excludes floating point errors and thermal gradients in the block.

两链独立增益和零偏，标定与查询全程端子同温。标准点即使同名也
按独立误差处理。合成例独立端子下热端温差跨零，共用端子后第二路
高出约 0.1377 至 0.8221 K。以增益倒数和负截距除增益为坐标，固定
端子电势后用两条方向固定的直线裁剪。直线经过原顶点时分段，各段
热端电势极值为仿射函数。由逆温度函数二阶导数界计入分格插值误差，
另报取样见证。未计浮点误差或端子块内温差。

### Independent clock checks / 独立校时

Run `os-physics examples/clock_checks.json`. Each true time is
a t + e(t), with one shared positive scale a and a separate residual
per run, starting at zero and Lipschitz with constant r (`rate`).
Each check supplies [nominal seconds, earliest true seconds, latest true
seconds]. Include the exact origin. For every pair i<j the measured
difference interval must intersect [(a−r)Δt,(a+r)Δt]. This also suffices.
At fixed a the minimum of cones from the upper residual endpoints
with slope r lies above every lower endpoint by those pair constraints.
It is itself feasible and maximal. Sweep both ways and check the cone
intersections and final tail. This envelope decreases with a, so take the
lowest feasible scale for the upper extreme and reverse signs at the
highest for the lower. The clock calculation uses rational arithmetic on
decimal inputs. Opposite extrema may require different clocks.

The synthetic end checks admit [0.999999,1.000001] and a worst residual
of 842 µs. To stress the two already scored series, use the command
below for loss pairs 0.9 1 and 1 1.1, setting lo and hi accordingly.

```sh
python -Werror -m benchmarks.fin_memory ../50ss1.csv ../50ss2.csv \
  --ideal-timer --k-range 12 18 --cells 96 --lag-s 2 --mismatch-s .1 \
  --skew-s .01 --loss "$lo" "$hi" --far-outliers 2 --missing-near \
  --far-drift-K-s 1e-6 --averaged-slew --slew 1 --kernel-skew \
  --recent --spike-area --centred --clock-checks examples/clock_checks.json \
  --local-loss >cover.json
python -Werror -m benchmarks.fin_reference cover.json --rate .000010000011 --difference-K .004
```

Move point samples back to the affine grid. Charge slew times the
radius to the near indication and add the radius to the relative far
skew before scaling, including drift at the physical far sample. Assume
the final near slew bound holds throughout both real and projected
histories including any endpoint extension. The rectangular relaxation
and floating point thermal calculations give conditional numerical floors
of 0.100534 and 0.100657 K. No independent logger marks were measured.

合成起止校时按每条记录独立的残差和共同仿射时标建模。残差从零开始，
变化率绝对值不超过 r。任意两点时差区间与模型相交即可，因各上界
的斜率 r 锥面下包络满足所有下界。双向扫过后检查交点和末尾，取共同
时标两端分别求正负极值。这两个极值不必同时达到。示例残差半径
842 微秒。投到仿射网格时按最终近端读数变化率增加误差预算，远端
加相应时偏，含物理采样时刻的漂移。仅限点采样，变化率界须覆盖投影
延长段。两份已评分记录上得到的条件数值下界采用假设校时，未实测时标。

### A thermal history at every refresh / 每次刷新遵循热历程

Run `os-physics examples/refresh_history.json`. With optional history,
refresh_scan samples each named piecewise linear indication at every
scheduled tick and holds it through the next open endpoint. One clock
covers history, reads and updates. Include knots covering one period
before the first window through the last window end. Only the readout
has independent closed ±error_K errors. There are no missed ticks, lag
or post-hold drift in this model. Include any known sensor dynamics
in the supplied indications. This tests a specified interpolant, with
no allowance for thermal discretisation or clock calibration.

For each scan and channel, invert the reading band to a union of closed
update intervals. At fixed phase choose the earliest permitted read,
advancing to the first acceptable tick if necessary. Earlier reads only
leave more room for subsequent channels. Within one scan [a,b] with
spacing d, each earliest read is either a+i d or a tick plus j d, with
i,j between zero and the channel count minus one. The floor at a+i d,
the comparisons against b and the accepted tick sets can only change
at residues of a+i d, b−j d and the interval endpoints modulo the
period. Check these points separately and one interior phase between
cuts. Sum the changes in the number of feasible scans at each cut to
intersect their phase sets. Output phase_intervals in (0,P] with
individual endpoint flags and exact rational seconds. One witness
lists reads and the corresponding updates in channel order.

The synthetic ramps force phase 1/2 s. Raising the first hot reading
by 0.25 K still fits arbitrary held values but rules out this history.
A 0.125 K read error then permits exactly phase 5/8 s.

可选 history 给出各通道指示温度的分段线性历程，需从首窗前一个
周期覆盖到末窗终点。刷新和读取共用该时间轴，每次刷新按插值取值，
无漏更、滞后或保持后漂移，只允许各次独立的绝对读数误差。每窗
先反求各通道允许的刷新区间，再按序选最早可行读取。按区间端点
及窗首后移、窗尾前移整数个最小间距的余数分割相位，单独核对端点
并对所有窗求交。返回有理数秒及开闭标记。合成例唯一相位为半秒，
第一路首次读数提高 0.25 K 后任意保持值仍能符合记录，给定历程却
不再相容。误差设为 0.125 K 时只允许 5/8 秒。未计热史离散与校时误差。

### Independent checks and held readings / 校时点与保持示值联合约束

Run `os-physics examples/held_clock.json`. For each clock_checks run,
optional held data specify a known nominal period and phase in seconds,
a list of [nominal read seconds, kelvin] per channel, independent read
error ±error_K and one piecewise linear indication history in **physical**
seconds. A read uses the latest nominal update at or before it. All
those updates must fall in the run, with full history coverage over
their scale and rate ranges after the independent clock checks. Every
tick is retained. This model allows asynchronous reads on the same
clock but excludes read jitter, post-hold drift and thermal model error.

At each used update intersect all inverse temperature bands with any
independent clock mark there. Each resulting set is a union of closed
intervals. First take their interval hulls. Use the pair constraints
above on every run. To maximise (lower_j−upper_i)/(t_j−t_i) over i<j,
keep the lower convex hull of earlier upper endpoints and find its
tangent to the new lower endpoint by binary search. Negating physical
times gives the opposite constraint. Thus n connected bands take
O(n log n) rational operations. Split disconnected sets and take the
union of the feasible scales, then intersect across runs. With fixed
scale, propagate the reachable time intervals by adding the allowed
physical increments, then intersect at the next observation. Backtrack
one witness, linearly interpolating between the returned nominal and
physical time pairs and extending at the witness scale after the last
point. Exceeding branch_limit (total search nodes across runs, default
10000) raises an error. Unrestricted branching can be exponential.

The synthetic triangular signals allow scales [0.89,0.915] and
[1.085,1.11]. A scale of one fits the independent mark but fails the
joint test. These are compatibility results, not a calibration of the
experimental logger.

在 clock_checks 的 held 中逐次给出名义刷新周期、相位、各通道读取
时刻和开尔文读数。假定不漏更，读到不晚于读取时刻的最近一次刷新。
相位、刷新、读取均按名义时钟，分段线性指示温度按物理时间，需覆盖
校时后时标和速率允许的全部相关刷新时刻。每个刷新点将反求的温度
允许时段与独立校时点求交。先用各时段的区间包络检查时标，用先前
上端点的下凸包求最大割线斜率，反号后同理。对不连通部分分支取并，
再跨记录求交。固定时标下逐段累加允许时差，反推一条可行时钟，
相邻点间线性插值，末点后按所报时标延续。超出分支预算报错。

合成例可行时标为 [0.89,0.915] 与 [1.085,1.11]，时标 1 满足
独立校时但不满足联合条件。未含读取抖动、保持后漂移与热模型误差，
不代表已对实测记录仪标定。

### Slew before the hold / 保持前的变化率

```sh
os-physics examples/refresh_slew.json
python -Werror -m benchmarks.fin_held_slew ../50ss1.csv ../50ss2.csv --period-us 82000 98000 200000
```

Set slew_K_s in refresh_clock for exact read times (zero-width windows).
Each group/channel has its own continuous indication with absolute slope
bounded by S K/s before sampling. All scheduled updates are retained on
one periodic clock, including a tick exactly at a read. Error is independent
after sampling. For one phase let k_i be the tick number of reading y_i.
The least common error radius e is half the largest positive excess
|y_j−y_i|−S P (k_j−k_i) over all pairs i<j within a channel. Indeed the
greatest admissible curve under the upper endpoints is the minimum of
cones with slope S based at y_i+e. The pair test places this curve above
every lower endpoint. The returned indication values may also be linearly
interpolated between distinct ticks and extended constantly at the ends.

For each sign, track the largest forward rise of ±y_i−S P k_i. When
phase passes a read residue modulo P, just that slot decreases by one.
Maintain a tree of minima, maxima and largest rises, joining neighboring
blocks by also checking the right maximum minus the left minimum.
Inspect each channel root per phase cell. Return feasible phases at
the supplied error_K, best and worst required radii and one **minimum**
radius history even if error_K fails. The limiting pair uses zero-based
rows at the returned optimum. The synthetic channels individually fit
zero error, but together need 0.5 K.

Use the printed labels for TC1 and successive 100 µs increments for the
other channels. Translate all excess readings by 300 K for the interface,
which cancels in differences. Assuming S=1 K/s on **all six** indications,
the minimum to maximum required radii over phase are in mK below. TC1
limits a best phase in every case. A 5 mK printing half-bin alone fails.
The independent thermal histories need not satisfy a common heat equation.
These assumptions do not identify the logger mode, ambient correction
or the rate of TC2 alone.

| Period / 周期 ms | 50ss1 mK | 50ss2 mK |
|---|---|---|
| 82 | 13–43 | 33–43 |
| 98 | 17–27 | 17–27 |
| 200 | 25–25 | 25–25 |

对准确读取时刻，假设全部更新保留，各通道在刷新前的连续示值独立
限速 S。读数误差最小半径等于任意同通道两次示值之差的绝对值扣除
S 乘刷新时差后最大正部的一半。以读数上端点为顶点的限速锥下包络
即给出见证。相位越过读取时刻的周期余数后，只有该次更新编号减一，
用树维护正反两个方向的最大增量。即便输入误差不可行，也返回最小
误差下的示值和一组起始编号为零的限制行。合成例两路独立均无需
误差，共用相位时至少需 0.5 K。

对已评分两次记录按标签读取首路，后续每路间隔 100 微秒，超温统一
加 300 K 不改变差分。假设六路均限速 1 K/s，各最优相位均受首路限制，
单靠打印半格 5 mK 不够。表中给出遍历相位的误差半径范围。未施加
共同热方程，不能推断实际采集模式、环境补偿或单独第二路的速率。

### Can a missed update permit a faster apparent rise? / 漏更会让读数看似升温更快吗？

```sh
os-physics examples/refresh_gaps.json
python -Werror -m benchmarks.fin_held_slew ../50ss1.csv ../50ss2.csv --period-us 82000 98000 200000 --max-missed 1
```

Add integer max_missed to the exact-read slew model. At most this many
consecutive ticks can be lost, jointly across the bank. For the supplied
error return feasible phases and a history with the fewest lost ticks.
The synthetic rise [300,300,302] K at 1 s intervals requires a lost
update in the middle at 1 K/s. During the hold the underlying indication
can rise through 301 K. The readout still displays 300 K.

For each phase cell collect all readings at each occupied scheduled
slot k. A retained slot q used there must lie in [k−max_missed,k].
Either the previous retained slot continues, or q occurs after the
previous occupied scheduled slot. In the latter case retain every
unobserved tick before q to minimise the count. A first reading already
stale by n ticks costs n. For each retained slot keep a union of products
of reachable indication intervals. Widen by the elapsed time times the
rate bound, then intersect each interval with all read bands on that
channel. This is exact for independent continuous indications with no
other dynamics. Discard a box only if another at the same retained slot
contains it at no greater cost. Search can grow exponentially. The
work_limit counts read assignments, interval allocations and search
operations, with an exception on exhaustion. The script independently
replays the selected held ticks, slopes and read errors.

对准确读取的限速模型增加 max_missed，限制全组连续允许漏掉的更新次数。
每个有读取的计划时隙要么沿用上一值，要么采用上一读取时隙之后的
更新。首次读到的值若已过期 n 个时隙，也计漏掉 n 次。按实际刷新间隔
和速率扩张各通道允许范围，再与各次读数区间求交。相同更新时刻下，
只有被代价不更大者完全包含的盒子才可丢弃。逐相位求最少漏更次数，
超出工作预算报错。合成升温例漏掉中间更新时，底层示值可以通过
301 K，而显示仍为 300 K。复算脚本另查所选时序、变化率与读数误差。

For the same six-channel assumptions and a closed 5 mK read radius,
allow isolated common losses. For 82 ms, the two scored runs need
at least 1 and 12 lost ticks respectively. At 98 ms the counts are
2 and 3. Neither run fits at 200 ms. These are conditional minima,
without proof of any actual missed update.

沿用六路限速假设，读数半径 5 mK，允许全组漏更但不可连续漏两次。
两条已评分记录在 82 毫秒下至少分别漏 1、12 次，98 毫秒下至少
2、3 次。200 毫秒下均不相容。条件最少次数不能证明确有漏更。

### Transfer on recovered schedules / 在恢复的时序上传热

```sh
python -Werror -m benchmarks.fin_held_slew ../50ss1.csv ../50ss2.csv --period-us 82000 98000 --max-missed 1 > schedules.jsonl
for p in 82000 98000; do
  python -Werror -m benchmarks.fin_held_transfer ../50ss1.csv ../50ss2.csv schedules.jsonl --period-us "$p" --loss .9 1 --cells 96 > "held-$p.json"
  python -Werror -m benchmarks.fin_reference "held-$p.json" --rate .00001 --difference-K .004
done
```

Repeat with loss 1 1.1. Use one selected schedule per run and period,
treating the supplied phase and missing tick numbers as fixed. Read TC2
and TC3 at 100 and 200 µs after each label. They must see the same retained
tick on each row and distinct increasing ticks across rows. Set the time
origin and initial profile allowance at the first such tick, **before**
the first label in these examples. Evaluate the boundary convolution on
the actual update grid, without rounding to centiseconds. The explicit
grid allows up to ten million transfer steps. The example 82 and 98 ms
grids use fewer than eleven thousand.

Use the recent centred tent, local loss and missing knot assumptions
above with k in [12,18] W/(m K), 2 s lag, 0.1 s mismatch, an additional
10 ms far timing allowance, one bad near observation per run and two
bad far observations overall. Allow a 1 µK/s independent far drift at
the retained ticks and a 10 µK/s reference drift with 4 mK difference.
The conditional numerical floors for the two loss ranges are about
0.096646 and 0.096664 K at 82 ms, 0.091283 and 0.091141 K at 98 ms.
The 16-cell first result was 0.076899 K. These estimates exceed the
5 mK used in selecting the schedules but leave 0.1 K unresolved.
They exclude neither alternative schedules nor physics outside this
transfer model. LP coefficients and kernel values are floating point.

选上节各组最少漏更的一套时序，按指定相位和漏更编号恢复近远端刷新，
同一行两路须共用同次更新，跨行严格递增。以首次实际更新为初态时刻，
本例在首个打印标签之前。按刷新周期直接卷积，不舍入到百分之一秒。
另算损失档 1 至 1.1。沿用近期历程、居中三角界、局部损失、每次一处
近路坏点、合计两处远路坏点等假设。允许额外 10 毫秒远端时偏，按
刷新时刻计独立远路漂移。两档条件数值下限在 82 毫秒下约 0.096646
和 0.096664 K，98 毫秒下约 0.091283 和 0.091141 K，超过选时所用
的 5 毫开尔文，但 0.1 K 仍未决。未涵盖其他时序、模型偏差或浮点舍入。

### Kernel layers across irregular gaps / 不等间隔上的核分层

In the recovered schedule command, add `--layer-tents`, then also
`--lag-area`. The same switches work in fin_memory with centred tents.
For one sign let f bound the departure from the true chord, normalised
by S/4. Over a full interval of width w, its integral is at most w².
On a prefix of length x, maximise the tent integral over the apex.
The optimum apex fraction is x/w−(x/w)²/2, giving 4(x−x²/(2w))².
A suffix has the same bound. On a subinterval of length x free to
slide inside the tent, remove two similar end triangles whose bases
sum to w−x. The best remaining area is 2wx−x².

For any threshold h≥0 bound the integral of f−h over **any contiguous
interval** by B(h). Within one gap the maximum is at most (w−h/2)₊².
Otherwise combine a suffix and prefix with the intervening sum of
w(w−h), keeping negative terms. Scan the best left cut by prefix sums.
For each end maximise the prefix bound minus hx on a uniform grid of
32 panels and add w²/(2·32²), since its second derivative is at least
−4. Search 129 thresholds from zero to twice the largest gap plus the
length-weighted mean gap. Every tested threshold gives a valid bound.

Integrate over the superlevel intervals of each nonnegative unimodal
kernel image. With total mass ≤G and sum of peaks ≤P, the allowance
is at most S(hG+P B(h))/4. For the lag term split the derivative into
positive and negative parts. The integral of the component count over
all levels equals half the total variation for a continuous density
vanishing at both ends, by counting the rising and falling crossings.
Use the earlier mass and half-variation bounds 2P and 2D before delay
averaging. A suffix cut at a knot simply clips each interval.

在上一节命令中加 --layer-tents，再加 --lag-area。对单个符号的三角
上界除以 S/4，宽 w 的完整段面积至多 w²，长 x 的前缀或后缀面积至多
4(x−x²/(2w))²，任意同长子段至多 2wx−x²。扣除高度 h 后，对所有连续
区间求积分上界。跨段时前后两端单独计，保留中间各段 w(w−h) 的
负值，用前缀和扫描。端部用 32 格加二阶导数余项。再按卷积核各高度
的超水平区间积分。滞后项将导数按正负分开，各高度区间数的积分
等于总变差的一半，按原有总变差界计入。每个候选 h 都给出上界。

| Period / 周期 | Layers only / 仅分层 K | With lag area / 合计滞后面积 K |
|---|---|---|
| 82 ms | .099559 / .099542 | .100168 / .100198 |
| 98 ms | .098267 / .098047 | .099065 / .098904 |

Pairs use the two loss ranges in the order above. The numerical
exclusion of 0.1 K at 82 ms with lag area is narrow and only for
these schedules and assumptions. At 98 ms it remains unresolved.
No arithmetic enclosure. 两列分别给出两档损失的条件数值下限。
计滞后面积后 82 毫秒仅在所选时序与假设下略超 0.1 K，98 毫秒
仍未决。未认证舍入。

### All retained schedules with bounded age / 更新年龄受限的全部时序

```sh
os-physics examples/clock_labels.json
python -Werror -m benchmarks.fin_held_cover ../50ss1.csv ../50ss2.csv examples/clock_labels.json \
  --period-us 98000 --max-missed 1 --jitter-us 5000 --loss .9 1 --cells 96 > cover.json
python -c 'import json,sys; print(json.load(sys.stdin)["reference"])' <cover.json
```

Repeat with loss 1 1.1 and max-missed 2. Unlike a single selected
schedule, this relaxation covers all phases with nominal age at most
2D=(max_missed+1)·period. Even the two channels can have different
ages. The supplied period is an upper bound. Use printed labels t,
serial spacing s=100 µs, independent read jitter ±J and exact start/end
marks as synthetic assumptions. A retained nominal time for channel
i=1,2 (TC2, TC3) is t+i s+j−u with |j|≤J and 0≤u≤2D. The physical
clock is a t + e(t) with common scale a≤A, residual bound R over
labels and residual rate bound r **also on the extensions outside**
the checked range.

Project to physical time a(t+s−D). The shift cost in seconds is at most

    R + A [D + J + (i−1)s] + r [max(i s, |i s−2D|) + J].

Use this times near slew for TC2, add the TC3 shift to the 10 ms
skew allowance and charge the far drift at physical sample time.
Use the existing affine clock and thermal relaxations, with lag area
and layer tents. Set the initial profile and zero of drift at a(s−D)
relative to the first label. The near indication must satisfy the slew
limit throughout any extension before and after the projected history.
Far rows reaching outside are omitted. Moving this origin changes the
initial assumptions from the fixed-schedule calculation. Both 82 and
98 ms fit the stated age bounds.

With synthetic clock checks and 5 ms jitter, the two loss ranges give
numerical floors of .054162 and .054009 K for at most one consecutive
loss, .031844 and .031536 K for at most two. The 16-cell first check
gave .033508 K. A 5 mK error allowance remains insufficient under
this transfer model. The 0.1 K question is unresolved. These are
conditional calculations on both scored records without full rounding
control or independent instrument timing data.

假定名义更新年龄在 0 和 2D 之间，2D 为周期上限乘最大连续漏更次数
加一的因子。打印标签 t，串行间距 s，两路名义读取时间为 t+i s 加
独立抖动，i 为 1、2。允许两路更新年龄任意不同。假设有精确起止校时，
残差速率界延伸到记录之外。将更新时刻投影至 a(t+s−D)，按上式
给近端示值增加限速乘时间偏差，远端增加偏移与实际采样时刻的零漂。
相对首标签在 a(s−D) 施加初态与漂移起点，故与固定时序例的初态
假设不同。近端限速需覆盖延长段，超出范围的远端时刻删去。

周期上限 98 毫秒，读取抖动 5 毫秒，两档损失下最多连续漏一次时
条件下限约 .054162 与 .054009 K，最多连续漏两次时约 .031844 与
.031536 K。此传热模型下单靠 5 毫开尔文误差仍不足，0.1 K 未决。
未认证舍入，校时仅为合成假设。

### Independent terminal checks during calibration / 标定期间独立检查端子

```sh
os-physics examples/type_t_drift.json --fields gain,queries,holdouts,joint_compatible
```

Use optional terminal_history in type_t_calibration. Give times_s for
every named standard, holdout and query. Independent checks_s_C rows
contain seconds and two terminal temperature bounds in °C. The terminal
reference EMF r(t) stays within the supplied reference_C range mapped
through E and moves at most slew_uV_s in µV/s. This rate is on voltage.
Gain g and offset b remain fixed. Intervals for different observations
are independent. The same instrument and polynomial limitations as for
the constant terminal apply.

Write h=1/g and z=−b/g. A standard with true temperature bounds T₀,T₁
and read bounds y₀,y₁ constrains r to [E(T₀)−y₁h−z, E(T₁)−y₀h−z].
For each lower and upper endpoint pair require lower ≤ upper plus
rate times absolute time separation. These half-planes and the prior
clip the (h,z) polygon. The maximum of lower cones, clipped from below
by the global minimum, realises a path whenever all inequalities hold.

For a query use w=z+r(t). At fixed feasible h, the possible z interval
plus the terminal interval from independent checks gives an interval
of w. Shift each z half-plane by the corresponding terminal endpoint.
Intersect with the cones from all standards, which constrain w directly.
This is sufficient by adding the query time to the same pair test.
The extrema of yh+w and of (E(T)−w)/h for held standards occur at
vertices. The two returned terminal paths in seconds and µV witness
the query extremes. Interpolate linearly in voltage. Holdouts do not
constrain the query. The joint check uses a single drift history.

The synthetic 499–501 µV case gives about 37.02617–37.24087 °C.
With the given independent terminal checks, changing the rate from
zero to 0.2 µV/s makes the two synthetic holdouts jointly compatible.
This demonstrates sensitivity to the drift assumption. No new physical
standard was measured or used on the scored datasets.

给各标准、留出和查询命名并提供各自时刻。独立端子检查每行给秒数
和摄氏温度上下限。假定端子参考电势限速，单位为微伏每秒，增益与
零偏固定。以增益倒数和负零偏除增益为坐标，每个标准点给出端子
电势的仿射上下限。每对下限和上限之差不得超过限速乘时差，得到
标定多边形。下界锥面上包络可给出实际路径。查询时将负零偏除增益
与当时端子电势合并，先按独立端子检查所得范围平移半平面，再交上
标准点给出的限制。冷热端换算仍受原多项式及浮点误差限制。

示例查询约为 37.02617 至 37.24087 °C。返回两条达到端点的电势轨迹，
按电势线性插值。端子速率由零放到 0.2 微伏每秒时，两组合成留出由
联合不相容变为相容。留出不回填查询。仅为灵敏度对照，没有为已评分
记录取得独立实验标定。

### A change on the same voltage chain / 同一电压链上的变化

```sh
os-physics examples/type_t_change.json --fields contrast
```

In terminal_history, request a contrast between two distinct queries,
second minus first. Keep one gain, offset and rate-limited terminal
throughout. The reading errors are independent. At fixed h the two
individually feasible w intervals above also obey

    w₂−w₁ ≤ min(rate |t₂−t₁|, U₂−L₁)

and its reverse. Here [Lᵢ,Uᵢ] is the terminal EMF range from the
independent checks and prior alone. The second bound ensures that
the intervals [wᵢ−Uᵢ,wᵢ−Lᵢ] for z overlap. Each meets the calibrated z
interval already, so all three intersect. The first bound completes
the pair test on terminal rate.

Write Xᵢ=wᵢ+h yᵢ for each hot EMF. Add the independent read intervals
times h to the individual ranges and their difference to the diagonal
band above. This suffices because each w interval is an exact
projection, so any member can be paired with some value in the other
interval. Intersecting with the new intervals Xᵢ−h yᵢ therefore only
requires the individual overlap tests and the diagonal test between
the two new intervals. Eliminate h by pairing each affine lower bound
with each upper bound. The resulting polygon_uV bounds both hot EMFs
together. Sample each edge with panels equal segments. The temperature
difference is monotone in either coordinate separately, so extrema
occur on the boundary. Use the same inverse interpolation remainder
as for two chains. Outside the supported temperature range the voltage
polygon remains available, with null difference_K.

At 1 s separation the synthetic independent bounds span approximately
−0.11911 to 0.31076 K. The shared calculation puts the second query
0.04282 to 0.14949 K higher (rounded outward). This is a calibration
example. It assumes no change in gain or offset and excludes arithmetic
and polynomial error.

在 terminal_history 中指定不同的两次查询，求后一次减前一次，保留
共同增益、零偏及端子电势轨迹。固定增益倒数 h 时，两次合并变量 w
各在单独查询给出的范围内。两者之差同时受端子变化率与独立端子
检查限制。后者保证两次允许的零偏区间相交，连同标定区间即可三者
共交。加上读取区间乘 h 及其差后，逐对比较 h 的上下限消去 h，得到
两个热端电势的联合多边形。沿边分格计算温差，按双链例计反解插值
余项。超出温标范围仅保留电势多边形。合成例间隔一秒，独立温差约
为 −0.11911 至 0.31076 K，联合计算则后一次高出 0.04282 至
0.14949 K。假设增益与零偏不变，未认证多项式和浮点误差。

### Common and different spatial responses / 测区响应相同或不同时

```sh
python -Werror -m benchmarks.fin_held_cover ../50ss1.csv ../50ss2.csv examples/clock_labels.json \
  --period-us 98000 --max-missed 1 --jitter-us 5000 --loss .9 1 --cells 96 \
  --apertures benchmarks/fin_apertures.json > cover.json
```

Repeat for loss 1 1.1 and max-missed 2. Assume fixed symmetric
nonnegative axial sensitivities. Each near or far row specifies the
outer radius in mm and the constant relative density on the bin from
the preceding radius (first from zero). Normalise each sensor separately.
Keep radii below the minimum centre spacing of 5 mm. Assume the same
uniform rod equation extends to the near sensor's upstream edge, with
the initial bound over that enlarged domain. There is no heat source
within this domain other than the modelled distributed term.

First average the field everywhere using the near spatial response.
Reflect the temperature evenly at the insulated tip. Spatial averaging
commutes with the heat equation and keeps the vanishing tip derivative
by symmetry. It also preserves the initial bound. Thus identical fixed
profiles need no change to the previous point calculation. This does
not rely on a uniform or zero initial field.

For different profiles require physical bounds |Tₜ|≤V and |T|≤B
throughout the combined far span, with T the excess above constant
ambient in near signal units. These are separate assumptions from
the near indication slew. The equation implies |Tₓₓ|≤(ρcV+4hB/D)/k.
The symmetric mean at offsets ±x has derivative with respect to x²
bounded by half this curvature. Integrate 2x times the absolute radial
CDF difference between the two profiles. This gives the transport cost
in squared offset, by integration by parts. Split each bin where the
two affine CDFs cross. The constant bound passes through the far filter
and is multiplied by the largest relative gain.

The synthetic profiles have the same 1 mm radius. A 10% central
enhancement balanced by a 10% outer reduction gives 1/40 mm². With
V=1 K/s and B=6 K the spatial allowance before gain is 5.433 or
5.556 mK. The conditional 96-cell floors from the two scored records
are .050393/.050148 K for one possible consecutive loss, .028074/.027675
for two. No probe density or local field bound was measured.

假定固定、对称、非负的轴向灵敏度，各行给出分段外半径（毫米）
及段内常密度，从中心向外，分别归一化。均匀杆及初场界须延伸到
近端探头上游边缘。将温场在绝热端偶延拓，用近端响应沿整杆作
空间平均，仍满足同一方程、绝热条件及初态界。两端响应相同时
点传递无需修改，任意有界初态也适用。

响应不同则另需远端两测区并集上的物理超温及速率界，两者均以近端
单位表示。按热方程给出曲率界。对称平均对偏移平方的导数至多为
曲率界的一半。对两径向累积分布差的绝对值乘 2x 积分，按交点分段，
即可控制空间差异。示例同为 1 毫米半径，远端内外半区分别增减 10%，
代价为 1/40 平方毫米。两档损失下最多连续漏一次的条件下限约
.050393/.050148 K，两次约 .028074/.027675 K。测区与局部温度、
速率界均属假设，未实测。

### Control spatial mismatch from near measurements / 由近端观测限制测区差异

Replace the apertures file above by `benchmarks/fin_near_bound.json`.
Keep the same near and far profiles. Drop the separate local speed
and temperature bounds at the far sensor. Instead assume a lower
bound −I on material excess over the near footprint at all relevant
times. The synthetic example uses −0.5 K in near units. This would
follow from the initial bound and nonnegative heating with a fixed
ambient, but is not known from the scored records.

The near density weighted mean of absolute material excess is at most
the measured maximum plus the common sample error e, 0.5 K offset,
projected time allowance, reference drift, and twice I. Also add
(speed + reference rate) times the sum of the largest sample gap and
largest lag. One missing near reading leaves a good reading within a
full gap even at an endpoint. The lag term follows from inverse
first-order filtering. Write this upper bound as B+e.

To transfer the bound, cut the rod at **each** location y of the near
sensor. Represent the field to its right as the convolution of the
temperature at y with the finite-rod kernel plus a homogeneous start.
Then average the representations in y. For one boundary image at
distance l write x=l²/(4αt). Its absolute second spatial derivative is

    exp(−γt) |2x−3| √x exp(−x) / (2α√π t²).

If all distances are ≥m, the integral over time of their pointwise
supremum is at most 2.63/m². Substitute z=m²/(4αt). For x≥z the
factor |2x−3|√x exp(−x) is bounded by 1 for z≤1, by 0.4 for 1≤z≤3
and by its value at z for z≥3. The stationary points are (3±√6)/2.
Integrate these three bounds to get
2(1+0.8+2·3^(3/2) exp(−3))/√π < 2.63.

For the derivative with respect to squared offset, average curvature
from −u to +u and divide by two. With near radius a and maximum radius
b of both profiles, the direct inverse-square average is bounded by
1/((d−a)²−b²), using the smallest physical spacing in the current cell.
Require a+b<5 mm. Both sequences of reflections, indexed from j=1,
are at least j [2(142−a)−(9+a+b)] mm away for radii in mm. Sum their
inverse squares. Multiply the result including the direct term by
2.63(B+e) and half the squared-coordinate transport cost. Keep the
coefficient of e in the optimisation.

The homogeneous component contributes at most twice the initial
amplitude times exp(−γt), even for a discontinuous start. Split the
far sensor filter at half the earliest possible age to allow its lag.
Keep this additional cost distinct from the initial state already
charged to the matched spatial averages.

The two 96-cell numerical floors are .038937/.037388 K with one
consecutive loss and .016570/.014888 K with two. The 16-cell first
result was .017435 K. These conditional bounds leave 0.1 K unresolved
and exclude floating point error. Use the attached spatial_allowance
to inspect B for each run.

将上节测区文件改为 benchmarks/fin_near_bound.json。取消远端局部
超温与速率假设，另假定近端物理超温全程不低于 −0.5 K。由近端
观测最大值、零偏、时偏、参考漂移、坏点间距和反算滞后限制近端
加权绝对温差均值，加上两倍下界的绝对值，另保留共同样本误差变量。
对近端测区每个位置分别以该处温度为边界表示下游温场，再按近端密度
求平均。把核二阶空间导数绝对值先对距离取上界再对时间积分，最短
距离 m 给出 2.63/m²。对称测区平方偏移的导数按整个对称跨度平均
曲率的一半控制，计入镜像及任意初场经传感器滤波的额外贡献。

相同两档损失下，最多连续漏一次的 96 格条件数值下限约为
.038937/.037388 K，漏两次约为 .016570/.014888 K。0.1 K 仍未决，
未认证舍入及真实测区参数。

### Off-centre far sensitivity / 远端灵敏度偏心

Use `benchmarks/fin_asymmetric.json` in place of the near-bound file.
Keep the symmetric near sensor and the same lower bound. Each far bin
lists left and right offsets in mm from the fixture mark, positive
toward the tip, and a constant nonnegative density. Gaps are insensitive.
The example weights the upstream and downstream halves by 1.1 and 0.9.
The centroid moves −0.05 mm. Shift the entire physical spacing range
from [5,9] to [4.95,8.95] mm **before** the conductivity scaling.
The new point model averages using the near profile at this shifted site.

In coordinates relative to the centroid subtract the near density from
the normalised far density. Its second primitive P starting from zero
vanishes beyond both profiles because mass and first moment cancel.
Twice integrating by parts gives the remaining response difference as
the integral of P times field curvature. Split each bin at eighths.
On an interval of length w, the three quadratic Bernstein coefficients
are P(left), P(left)+wP′(left)/2 and P(right). The integral of |P|
is at most w/3 times their absolute sum. Compute these areas rationally.
Use the previous 2.63/m² bound with the left edge for each direct path
and the maximum absolute centred radius for reflections. Pure translations
have no residual. Keep both centred spans downstream of the near span.
This is a synthetic sensitivity hypothesis, with the same initial-state
and floating-point limitations as above.

改用 benchmarks/fin_asymmetric.json。近端仍对称，远端各行给出
相对安装标记的左右偏移（毫米，朝绝热端为正）和常灵敏度，间隙为零。
上、下游半区密度 1.1 和 0.9 使重心移动 −0.05 毫米。先平移整个实际
间距范围再折算导热率。以此重心为原点，归一化远端密度减去近端密度，
质量差和一阶矩差均为零。二次原函数 P 在测区外为零。分部积分两次，
余差为 P 与温场曲率乘积的积分。各段八等分，以二次 Bernstein 系数
绝对值之和乘段宽的三分之一控制 |P| 的积分。直达路径按每段左端计
最短距离，反射按最大半径。仅平移时余差为零。两测区均须完全位于
近端下游。保持上述初场限制，未认证舍入，未测得该分布。

### One shift between calibration clocks / 标定时钟共同偏移

`os-physics examples/type_t_shift.json --fields shift_s,holdouts,joint_shift_s,queries`

Optional terminal_history.shift_s adds one unknown constant in seconds to
**all** voltage times (including queries and holdouts). Independent terminal
checks stay on the reference clock. Retain the same terminal EMF speed limit
and calibration assumptions. No clock rate error is included. Shift intervals
are closed with rational string endpoints. A holdout reports the subset of
shifts that also admits that observation. The joint run requires one common
alignment, gain, offset and terminal path. No holdout is used for the query.
See below for changes on the same shifted clock.

Split the shift range where a read coincides with a check. The absolute
time differences are affine on every piece. With h=1/g and z=−b/g,
each reading still supplies lower and upper affine limits on the terminal
EMF. Compare every lower limit to every upper limit plus slew times their
separation. This is sufficient by the same cone-envelope construction.
Eliminate z by comparing each lower bound to each upper bound, then clip
a polygon in shift and h. For a query time t add a terminal equality
R(t)=w−z. Eliminate z and shift to obtain a polygon in h,w and optimise
the hot EMF y h+w at vertices. Back substitution supplies one alignment
and terminal trace per extremum. Use short calibration sequences because
elimination can generate many planes. Rational clipping starts after
the floating point Type T reference conversion.

The synthetic 25 °C standard at nominal zero, 25.2 °C terminal check at
zero and 4 µV/s limit exclude all shifts closer to zero than about
2.03454 s. The two checks on voltage separately admit opposite branches.
No shift fits both. The query remains about 37.017 to 37.256 °C.
These are hypothetical calibrations independent of the scored rods.

可选 shift_s 以秒给出共同偏移范围，所有电压时刻加同一偏移，端子
独立检查时刻不动。保持原电势限速、增益与零偏假设，不含时钟倍率误差。
每当读取与端子检查相遇就分段，段内绝对时差为仿射函数。各下界不得
高于任一上界加上限速乘时差，锥包络给出满足这些条件的路径。消去
零偏变量，按偏移与增益倒数裁剪多边形。查询时加入端子电势等式，
再消去偏移，求顶点极值并回代。端点以有理数字符串输出，未认证热电势
换算的浮点误差。约束数可能迅速增长，适用于短标定序列。双次变化量
见下节。示例排除绝对值小于约 2.03454 秒的偏移，两个留出各自
只容许相反支路，联合无解。查询未使用留出。合成例与已评分杆件无关。

### Opposite temperature changes on two clock branches / 两个时钟支路的反向温差

`os-physics examples/type_t_trigger.json --fields shift_s,contrast`

Combine shift_s with the two named queries in contrast. For each
possible ordering keep separate coordinates X,Y for their hot EMFs.
At the first query with reading interval [a,b], the terminal interval
is [X−bh−z,X−ah−z]. Use Y similarly. Add the gain bounds and compare
all terminal intervals as above. Eliminate z, shift and h in sequence,
keeping the strongest constraint for each parallel direction. Bound
the temperature difference on each resulting polygon by the existing
edge interpolation rule. contrast.difference_K is the outer hull.
Use pieces to see gaps. A piece lists shifts possible for its ordering,
not all shifts that attain each vertex. The projection can be expensive
for many calibration points.

The example uses equal measured voltages 250 ms apart. Terminal checks
at −4.1, 0 and 4.1 s imply nearly saturated rise and fall at 4 µV/s.
In a 4.1 s arm the EMF change falls short of the slew limit by only
about 0.1271 µV. The two queries fall on one arm. Their signed EMF
change in that direction is between about 0.8729 and 1 µV. Temperature
change lies in [20.919,23.966] or [−23.976,−20.928] mK rounded outward.
The direction remains unknown. Zero lies inside the hull but neither
branch admits zero. These synthetic checks do not align the rod logger.

对第二次减第一次的温差，在各时序内保留两个热端电势坐标，按电压
读数区间反推端子电势区间，联合增益界与限速条件依次消去零偏变量、
时移和增益倒数。按上述边界插值逐多边形求界。总区间仅为外包，
各支路见 pieces。所列为该时序下可行的偏移，未必每个偏移都能达到
所有顶点。标定点多时消元代价可能很高。

合成例两次等电压相隔 250 毫秒，独立端子检查显示 4.1 秒的上升或
下降段比限速允许的电势变化仅少约 0.1271 微伏。两次读数都落在同一
段，沿该方向电势变化约为 0.8729 至 1 微伏。两支路温差分别约为
[20.919,23.966] 或 [−23.976,−20.928] 毫开尔文，方向未决，两个
支路都不允许零。不能据此推断实测杆件时钟。

### A fixed-terminal residual on independent wire / 独立热电偶的固定端子残差

`type_t_calibration` accepts `diagnose:true` for a fixed terminal.
This returns the smallest extra symmetric reading interval radius e
in µV that would make all **training** rows fit. It never changes
feasible, queries or holdout tests. The radius is uniform but error
signs can differ. This is a diagnostic of the chosen model and priors.

For each row the intercept c lies above y_min−gE_max−e and below
y_max−gE_min+e. Include both intercept priors without e. For every
lower/upper pair their gap at zero e divided by the number of
measurement terms (one or two) is an affine lower bound on e. The
maximum of all these lines and zero is attainable for each gain.
Sort by slope, removing obscured lines from the upper envelope.
The first nonnegative slope or a gain endpoint gives a minimum.
Residuals are rational after the floating point EMF conversion.
Active labels refer to one witness, null denotes a prior. Generating
the lines uses quadratic work in the number of standards.

**Independent measurement comparison.** See Lambda Calibration Ltd,
[certificate 659926, 21 May 2021](https://www.djblabcare.co.uk/djb/data/certificate/691/259201_8-Certificate_May_2021-DJB.pdf),
both pages. This is a separate Type T wire comparison to a reference
PRT, with a 0 °C reference junction. It supplies no information on
the logger, terminal or probes used in the scored rod runs. The
certificate and transcription are not redistributed. Keep both local.
The following is our post hoc analysis after seeing all points.

```sh
curl -fLsS https://www.djblabcare.co.uk/djb/data/certificate/691/259201_8-Certificate_May_2021-DJB.pdf -o ../independent.pdf
python -Werror -m benchmarks.type_t_independent ../independent.pdf ../local.csv
```

For local.csv transcribe the first three numerical columns of each
measurement table in page order, top to bottom. Use applied °C,
calculated °C and measured mV with 3, 3 and 4 decimal places. Use a
leading zero for fractions, ASCII minus, commas without spaces, one
line per row including a final newline, no headers. The script checks
the full PDF and normalised text SHA-256. Do not commit the inputs.

Use applied and measured columns to fit each wire section separately.
Try a positive gain in [0.95,1.05] and offset in [−100,100] µV. Assume
nearest rounding and allow half of the last digit in each column.
Fit the coldest and hottest rows, then check the other three including
the repeat. For all three sections the endpoints fit but **all nine
interior checks fail**, even individually. Using all five rows per
section the extra radii are 3.3867, 3.1934 and 3.6062 µV in table order.
Separately, invert the measured voltage intervals using the reference
curve and compare to the printed calculated temperature intervals.
Only 1 of 15 overlaps. The largest interval gap is about 5.554 mK.
The laboratory conversion algorithm and unrounded inputs are unknown.

The reported expanded uncertainty (0.32 °C, k=2) is much larger than
display rounding. As a separate sensitivity exercise, add its magnitude
to the applied-temperature radius alone. All checks then fit jointly.
This allocation is hypothetical. An expanded uncertainty is neither a
hard limit nor a decomposition of the calibration errors. These failures
of the display-only model do not establish failure of the instruments
or laboratory procedure. No score, threshold or rod data was changed.

固定端子下可设 diagnose 为真，求令所有训练行相容所需的最小额外
电压半径。每行可独立取正负误差。将截距下限和上限逐对比较，零半径
时的差除以该对所含测量项数，得到半径的仿射下界。对所有下界与零
取上包络，在增益范围内求最小值。结果仅作诊断，不改可行性和留出。
活动行中的空值代表先验。参考电势换算后用有理数计算。

上链公开证书是独立 T 型热电偶与铂电阻的实测比较，参考端 0 °C。
按页序逐行抄录各测量表前三个数值列，摄氏度、摄氏度、毫伏依次保留
三、三、四位小数。逗号分隔，无空格或表头，末行换行。程序核验原件
及转录的 SHA-256。文件仅留本地。以下为看过全部数据后的事后分析，
与杆件仪器无关。

每段用最低与最高温度两行拟合，假定增益 0.95 至 1.05，零偏 ±100 微伏。
仅按显示位数允许半个末位误差时，三段端点均能拟合，其余九项各自
均失败。分别用每段全部五行，所需额外半径约 3.3867、3.1934、3.6062
微伏。另将实测电压区间按参考曲线反算，仅 1/15 与所列计算温度
区间相交，最大间隙约 5.554 毫开尔文。原换算算法及未舍入输入未知。
另将扩展不确定度 0.32 °C 的数值全部加在施加温度半径上，则各段均
联合相容。此为假设的敏感性对照，覆盖因子 2 的扩展不确定度不能直接
解释为硬界或误差分配。显示精度模型失败不能据以判定设备或实验室
方法失效。杆件历史评分及门限未动。

### Which voltage conversion could produce the log? / 哪种电压换算能产生该记录？

```sh
os-physics examples/type_t_conversion.json
python -Werror -m benchmarks.type_t_independent ../independent.pdf ../local.csv --conversion
```

Use named pairs of compensated voltage intervals in µV (referenced to
0 °C) and indicated temperature intervals in °C. These are two records
of the same conversion, independent of the temperature applied in a bath.
Compare three candidate display laws.

* reference inverts the forward Type T law numerically.
* inverse_fit evaluates [NIST Monograph 175, Table A9.1](https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nistmonograph175.pdf#page=309)
  in µV. This is a separate approximate polynomial. On each voltage
  half its derivative has only positive Bernstein coefficients (above
  0.016 K/µV). The test checks all coefficients, using the stored values.
* rounded_table evaluates the forward law on integer degrees, rounds
  to nearest µV and interpolates temperature linearly between knots.
  This is a hypothetical table implementation.

Stay in the intersection of the three voltage domains. All three
functions are increasing. Thus for voltage [u,v] and indication [a,b]
a common additive temperature bias must lie in [a−f(v), b−f(u)].
Take the greatest lower and least upper limits L,U. If L>U then even
a constant bias fails. The midpoint minimises the largest remaining
gap and extra_K is max(0,(L−U)/2). This diagnostic includes neither
floating point error nor calibration uncertainty.

Only the rounded table fits the synthetic example with a 10 mK bias.
On the 15 independent pairs above, zero bias overlaps 1, 0 and 3
rows respectively. No constant bias fits across all three sections.
The minimum extra radii after allowing a bias are about 1.330, 8.571
and 6.674 mK. These are post hoc comparisons. They do not identify the
actual conversion or test physical temperature accuracy.

输入相对 0 °C 补偿后的电压区间（微伏）及对应示值区间（摄氏度）。
此处只比较同一换算的两列记录，不使用施加温度。三种候选依次为参考
曲线数值反演、上链表 A9.1 近似逆多项式、整数温度参考电势舍入到
整微伏后线性插值。逆多项式两段导数的 Bernstein 系数全为正，
测试逐项核验。限制在三者共同电压范围内，用单调性逐行求允许的
加性温度偏置区间。下界最大值大于上界最小值时共同偏置也无解，
二者中点使最大间隙最小。未计浮点及标定不确定度。

合成例只有舍入表格法允许 10 毫开尔文偏置。上述 15 对独立记录中，
零偏置相交数依次为 1、0、3。允许跨三段同一偏置后仍各需额外
约 1.330、8.571、6.674 毫开尔文半径。这些事后比较不能识别实际
换算方法或验证物理温度准确性。

### A single pending read flag / 只保留一个待读标志

[ATMC threephaseTC timer](https://github.com/lbtcn6/ATMC/blob/66e47f6c8956b9c40379f2b026a0403a9cb73a92/threephaseTC/threephaseTC.ino#L372-L379)
sets a Boolean flag. The [read loop](https://github.com/lbtcn6/ATMC/blob/66e47f6c8956b9c40379f2b026a0403a9cb73a92/threephaseTC/threephaseTC.ino#L1534-L1594)
reads six channels sequentially, clears the flag and increments the
time label once per pass. Multiple timer events while set can collapse
into one row. This is a separate candidate mechanism. Its
[settings](https://github.com/lbtcn6/ATMC/blob/66e47f6c8956b9c40379f2b026a0403a9cb73a92/threephaseTC/threephaseTC.ino#L164-L167)
start with 0x90 rather than the dissertation's 0x98. Its serial path
prints three duty cycles and its [SD path](https://github.com/lbtcn6/ATMC/blob/66e47f6c8956b9c40379f2b026a0403a9cb73a92/threephaseTC/threephaseTC.ino#L669-L677)
prints none. The scored files have a PWM column. Neither this source
nor the label sequence establishes the firmware or actual timing.

上述固定版本的定时器置位单个待读标志，循环依次读六路再清除，
每次只递增一次时间字段。多次触发可能合并为一行。寄存器首字节
0x90 与论文附录的 0x98 不同，串口附三项占空比、SD 无占空比，
已评分文件有 PWM 列。这只能给出另一种待检验机制，不能确认
实测固件或时序。

```sh
os-physics examples/fin_flag.json
```

Assume a periodic timer of period P, tick zero triggering the first
record. Supply closed integer microsecond intervals from trigger to a
chosen channel read (`latency_us`), from that read to flag clear
(`clear_us`, omit the last), and optional independent timestamps
(`readings_us`, null if missing). A tick at clear is lost. Only
timer events can trigger rows. Exclude manual starts after tick zero,
queued interrupts, converter timing and any censoring of output rows.

Next triggers in [l,h] require a clear in [P(l−1),Ph−1]. Subtract
the delay interval, intersect a timestamp check, subtract the latency
and restrict to multiples of P. This single integer interval recursion
backwards finds every trigger with a feasible suffix. In the forward
pass choose the earliest or latest allowed endpoint at every step.
Each choice is nondecreasing in the previous time, hence the two
histories attain all coordinate extrema simultaneously. Intermediate
times can have gaps. In the example, an independent final check forces
one missed trigger but allows either [0,1,3,4] or [0,2,3,4].

固定周期 P，首行由第零次定时触发。输入触发到指定通道读取、读取到
清标志（末行省略）及可选外部读时检查，各用整数微秒闭区间。清除同刻
触发也丢弃。此后只由定时器触发，未计手动启动、中断排队、转换时序或
输出删行。按上式逆推可接续的清标志区间，减去延时、叠加校时、减去
读取延迟并取定时整数格点。前向选最早或最晚可行端点，由单调性可同时
达到逐行极值，中间可能有空隙。合成例独立末时刻迫使丢一次触发，但
两种序列仍可行。

### Hold out an entire run / 按整次试验留出

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.fin_trials` from checkout.
[Lauren Tomanek and Daniel Stutts, Mendeley Data v1](https://doi.org/10.17632/sbcf36976g.1),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). fin_trials.json
retains time and six measured excess temperatures from 50ss1–3.csv,
zero-based rows 0:4001:100, converted to JSON. Each SHA-256 covers the
original CSV. Use the same rod model and starting guesses above. Fit
TC1–3 from two runs and predict all six on the third. Only timestamps
enter the held-out calculation. This is retrospective within one dataset.
The original registered comparison remains separate.

`os_physics.holdout.by_source(records, predict, initial, unit="K")`
accepts a mapping from trial names to inputs and observed arrays. Supply
a forward function of inputs and positive parameters. Each training source
gets equal total weight, with equal weights within a source. Inspect the
log-parameter singular values. Local fit success does not ensure uniqueness.
Signed errors use prediction minus observation, reduced over the first axis.

取上述公开三份实测文件各 41 行，每百行保留一行至索引 4000，去掉
PWM 列并转 JSON。每次取两组前三路拟合功率、对流系数及热导率，第三组
全部留出。各组等权，组内等权。独立网络与模态计算差小于 6e−14 K。
同一数据集的回顾性比较，不能推断跨实验室误差。下表为留出均方根误差。

<a id="reuse-history"></a>

| Run | TC1 K | TC2 K | TC3 K | TC4 K | TC5 K | TC6 K |
|---|---|---|---|---|---|---|
| 50ss1 | .671 | .576 | .669 | .365 | .328 | .342 |
| 50ss2 | .553 | .717 | .752 | .454 | .386 | .357 |
| 50ss3 | .687 | .619 | .759 | .470 | .393 | .376 |

### Independent meter clocks / 各表独立时钟

`holdout.asynchronous(predictions, meters)` accepts named predictions with
times_s, values and unit. Give each meter its channel, matching unit,
optional offset_s (model minus meter clock) and readings as triples of
start seconds, end seconds and observed value or null. Equal times sample
a point. Otherwise average the piecewise linear prediction over that window.
Outside and missing readings stay visible. Errors are predicted minus observed,
weighted equally within each meter. No clock fitting or extrapolation.

各表给出预测通道、相同单位、模型时钟减表时钟的秒差和起止秒数与读数三元组。
同刻取点，其余按折线积分求窗均值。缺测和越界单列，各表分别统计预测减观测，
不拟合时差或外推。另见[独立公开室温来源与人为错开抽样](../benchmarks/data/rooms/README.md)。
See the [measured room series with synthetic staggering](../benchmarks/data/rooms/README.md).
