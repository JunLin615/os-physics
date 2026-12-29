# Shared offset and holdout coverage / 共偏与留出覆盖

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.probe_coverage` after
installation from the checkout. This extends the [twin fit](identify.md#second-thermometer--第二只温度计).
The two primary branches have (capacity J/K, conductance W/K) of
(0.4, 0.2) and (0.1, 0.05). A 2 J/K coupon receives 2.6 W for 10 s.
Use a fixed library of 42 auxiliary capacity/contact pairs on each
branch, or nine per branch with a hypothetical independent calibration
(2.9, 3, 3.1 J/K crossed with 0.116, 0.120, 0.124 W/K). DOP853 generates
the first branch independently of the thermal network exponential solver.
At 10 and 14 s add 0.25 and −0.10 K respectively to both thermometers.
The optional simultaneous reference reads that offset with its own noise.
Hold out the difference (auxiliary minus primary) measured at 20 s.
Use independent Gaussian errors, 20 mK per thermometer per sample.

For `os_physics.probe_coverage.predict`, supply pairs ordered primary,
auxiliary. Each time contributes the squared residual contrast divided by
2σ². With reference noise τ, also add the squared difference of the mean
residual and reference divided by σ²/2 + τ². These independent contrasts
eliminate arbitrary time-specific offsets. Add one more squared standardized
contrast for the future difference. Under the true candidate, their sum
has a chi-square distribution with one degree per contrast (3 or 5 total).
Invert its 95th percentile for the future difference. Only use intervals
where `retained` is true. `evaluate` takes their union, preserving gaps
and counting empty predictions as misses. Coverage is at least nominal
**marginally** if the true candidate is included with correct noise, since
its own interval alone achieves nominal coverage. No conditional guarantee
after selection, extrapolation between grid points or model error.

Counts for 4096 paired simulations (seed 1578), generating capacity 3 J/K.
The last row violates the assumed loading range.

| Library / 候选 | True W/K | τ K | Both / 双支 | Empty / 空集 | Covered / 覆盖 |
|---|---:|---:|---:|---:|---:|
| 42 | .120 | absent | 4071 | 14 | 4007 |
| 42 | .120 | .02 | 3068 | 27 | 3962 |
| 9 | .120 | .02 | 0 | 37 | 3960 |
| 9 | .118 | .02 | 0 | 54 | 3932 |
| 9 | .114 | .02 | 0 | 549 | 3110 |

安装后在源码目录运行上方命令。独立 DOP853 积分生成第一支，热网络指数
传播计算两支预测。试块 2 J/K 加热 2.6 W 共 10 秒。第 10、14 秒主辅探头
共偏分别为 0.25、−0.10 K，每次每支另加独立高斯误差，标准差 20 mK。
参考通道直接测共偏，标准差 τ。逐时取两支残差差值，有参考时再取残差
均值减参考，方差分别为 2σ² 和 σ²/2 + τ²。留出第 20 秒辅助减主探头
示值差，与训练对比量合用 3 或 5 自由度卡方 95% 分位，反解各候选预测
区间并取并集。保留不连通区间，空集计漏报。仅当真值在预定库内且噪声
假设成立时有至少 95% 的边际覆盖，不保证选支后的条件覆盖。

每支 42 组候选时，即便加参考，另一支仍保留 3078 次，却仅覆盖 3 次。
假设另有独立标定，将每支限定为热容 2.9、3、3.1 J/K 与热导 0.116、
0.120、0.124 W/K 的九种组合，真值为 3 J/K、0.120 W/K 时另一支
保留零次。若实际为 0.114 W/K，覆盖降至 3110/4096。以上为合成抽样，
有限库不能排除连续参数中的其他解，标定范围需另有依据。

## Continuous loading / 连续加载范围

Run `python -m benchmarks.probe_boxes`. Subdivide [2.9, 3.1] J/K by
[0.116, 0.124] W/K into n × n cells. Compute center histories with a
symmetric thermal eigensolve. The temperature-rise generator has nonnegative
off-diagonals and nonpositive row sums. Its exponential is positive and
contracts the maximum norm. Thus all center rises are between zero and
1.3 min(t,10) K (2.6 W into 2 J/K). For capacity a and conductance k,
the generator difference acting on center temperatures is their coupon
minus auxiliary difference times rates bounded by

    d = max(0.004/2, 0.004/2.9 + 0.124 × 0.1/2.9²) / n.

The two rates are changes in k/2 and k/a. Integrate the forcing bound
through the perturbed contracting propagator. At t ≥ 10 s this gives
per-channel error ε = 1.3 d [t² − (t − 10)²]/2 K. Pass ε at 10, 14 s
to `training_error_K` and 2ε at 20 s to `future_error_K`. Shrinking
absolute contrasts by up to 2ε and mean residuals by ε gives a score
lower bound. Expand the future interval by the difference error.
A retained cell may be infeasible. Rejection excludes the cell under the
joint test in exact arithmetic. No floating-point enclosure is included.

With independent DOP853 truth at 2.95 J/K, 0.118 W/K and the same offset
and channel assumptions without reference, n = 1, 2, 4 leaves the second
branch possible for 256, 26, 0 of 256 draws. At n = 64 the 20 s channel
bound is 8.70 mK, and 255 future readings are covered. Only the auxiliary
parameters vary continuously, with constant properties throughout the run.

连续覆盖上述标定矩形，分为 n × n 小格，用对称热模态求格心温升。热网络
传播保持非负且最大范数不增，格心温升介于零与 1.3 min(t,10) K 之间。
用上式 d 限制 k/2 与 k/a 的变化，积分格心试块与辅助探头温差造成的
扰动得逐通道误差界 ε。训练差值与均值残差绝对值分别最多减去 2ε、ε，
下限为零，留出差区间两端各放宽 2ε。保留格可能无解，排除仅针对该联合
检验，未包围浮点误差。独立生成参数 2.95 J/K、0.118 W/K，无同期参考。
n 从 1、2 到 4，256 次中另一支未能排除的次数为 256、26、0。n 为 64 时
20 秒通道界 8.70 mK，覆盖 255 次。仅辅助参数连续变化，每次计算中恒定。

### Replay a prediction set / 回放预测集合

```sh
python -m benchmarks.probe_intervals | os-physics --analysis probe_intervals -
python -m benchmarks.tank_scale --anchors | os-physics --analysis tank_scale - --fields anchors/mean
```

Both accept the same JSON as their Python counterparts and work with project
records. For probes use the inputs of `predict` plus optional
`measured_difference_K` per run. Each component contains overlapping or
touching closed intervals. Candidate numbers index the original library
from zero. `length_K` excludes gaps. `hits` lists only candidates whose
own intervals include the measured difference, even after merging.
For tank inputs see [weighing and heating](calorimetry.md#weighing-and-known-heat--称重与已知热输入).

两项均可保存为复算项目。探头输入同 predict，可另传每次留出差值。
只合并相交或相接的闭区间，编号从零开始，集合长度不计空隙。hits 只列自身
区间覆盖留出差值的候选。量热输入见[称重与加热](calorimetry.md#weighing-and-known-heat--称重与已知热输入)。

### Variable contact and lead / 时变接触与引线

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.probe_drift`. The callable
`os_physics.probe_bounds.probe_bounds` accepts capacity bounds [low, high]
in J/K for primary and auxiliary followed by stages (see `stages` in the
benchmark). It returns endpoint K with axes stage, lower/upper, coupon/
primary/auxiliary. Start at the 300 K bath. For rises x, primary and
auxiliary fluxes are g(x₀−x₁) and k(x₀−x₂). Subtract both from heating
power, and subtract h x₁ from the primary influx for lead loss. Divide
each balance by its capacity. The coupon is 2 J/K. Split stages with
maximum outgoing rate times duration above 500.

For x′ = A(t)x + b choose λ bounding every outgoing rate. At Poisson
events of rate λ apply x ← (I+A(t)/λ)x + b/λ. The mean satisfies the
original ODE by conditioning over an infinitesimal time step. Each update
is monotone in x with substochastic linear part. For every event count,
bound all event times by taking row extrema at parameter endpoints on
the preceding lower and upper states. Mix with Poisson probabilities.
Beyond count N the lower contribution is zero as a bound. The upper is
the initial maximum times Pr(J>N) plus b₀ Δt Pr(J≥N), since J jumps
add at most J b₀/λ. These exact-arithmetic bounds allow arbitrary
prescribed conductance variation within stages. They discard correlations
between rows and events, including the constancy of unknown capacities.
A retained box need not contain a feasible trajectory.

Both nominal branches now allow ±1% primary capacity. During heating
allow ±1% primary contact and ±2% lead around 0.01 W/K. During coasting
allow ±d and ±2d respectively around nominal. Subdivide the previous
auxiliary rectangle into n² cells. Use the same cell throughout a run.
Subtract opposite temperature bounds to enclose the difference. Pass
its midpoint to the no-reference test, with half its radius per training
channel and the entire radius for prediction. Independent DOP853 truth
uses 0.398 and 2.95 J/K, k=0.118 W/K and first-branch g,h multiplied
by 1−d sin(πu), 1+2du at local stage fraction u (d=0.01,0.30,0.30).
At n=8 the second branch survives 1135/4096 draws allowing d=0.30,
versus 7 with a misspecified fixed coast. First-branch holdout counts
are 4096 and 4093. Wide outer bounds do not demonstrate calibration.

运行上述命令。两支主热容各允许 ±1%，加热时主接触和引线热导分别允许
±1%、±2%，停热后分别允许 ±d、±2d。辅助参数矩形等分 n² 格，每次沿用
同一格。试块 2 J/K，初温和浴温均为 300 K。输入两支热容上下限和阶段列表，
输出按阶段末、上下限、试块及主辅探头排列，单位 K。最大流出率乘时长超过
500 时需分段。按上述泊松事件更新，条件均值满足原热平衡。逐行取参数端点
极值，用非负且行和不超过一的更新矩阵传播，再按事件次数加权并补尾界。
允许阶段内热导任意给定时变，忽略行间和事件间相关性，未包围浮点误差。
上下界交叉相减后，以差值中点预测，训练每通道放宽差值半径的一半，留出
放宽整个半径。独立 DOP853 按上述正弦接触和线性引线生成合成数据。n=8
允许停热后 d=0.30 时第二支保留 1135/4096，误设停热后不变仅保留 7 次，
第一支留出覆盖分别为 4096、4093。保留仅表示尚不能排除，宽界不能证明标定有效。

### One relative zero across stages / 跨时段通道零点差

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.probe_shared`.
Call `os_physics.probe_coverage.shared_bias` with readings (runs, times,
primary/auxiliary), one cell's difference bounds (times, lower/upper) and
independent channel noise σ, all in K. This is a joint consistency check
using all samples, including time zero. For each auxiliary minus primary
reading D and physical interval [L,U], the allowed relative zero without
noise is [D−U,D−L]. Minimize the sum of squared distances to these intervals
over one common zero, dividing by 2σ². The derivative is piecewise linear
with knots at the endpoints. The returned zero can be nonunique. Pairwise
common offsets cancel. At the true trajectory, fitting one constant to
independent Gaussian differences leaves T−1 chi-square degrees of freedom.
Optimizing over intervals only lowers this statistic. Taking the union of
retained cells therefore controls false rejection at 5% by default if
the assumptions hold and a cell contains the truth. Retention cannot
establish feasibility or identify the cause of a discrepancy.

Keep the preceding DOP853 truth, fixing auxiliary values at truth. Divide
primary capacity ±1% and a single coast amplitude d in [0,0.6] into n²
cells. Apply the preceding sine and ramp law with d=0.01 during heating
and the same coast cell for both later stages. Bound the coefficients on
eight equal slices per stage. At 0, 10, 14, 20 s add common offsets
(0.08, 0.25, −0.10, 0.12) K, a constant +0.14 K auxiliary bias and
independent 20 mK Gaussian noise. The second entry in each output pair
adds −0.19 and +0.19 K to the final two auxiliary readings, violating
the constant bias assumption. At n=4 the first branch retains [4095,4093]
of 4096 with per-time envelopes across cells, [4095,575] requiring one
cell throughout. The second branch retains zero. Within-cell variation
is still relaxed. The result depends on the prescribed drift shape.

运行上述命令。输入各次各时刻主辅示值、单格逐时辅助减主探头物理差值上下限和
通道独立噪声标准差，单位 K。使用全部观测联合检验。逐时共偏相消后，一项
通道零点差贯穿全程。最小化该常数到各区间 [D−U,D−L] 的距离平方和，除以
2σ²。导数分段线性，最优零点可能不唯一。真轨迹下拟合一个常数后卡方自由度
为时刻数减一。区间放宽只会降低分数，满足假设且格中含真值时默认误拒率
至多 5%。保留不保证可行，拒绝也不能单独归因。

沿用上节独立 DOP853 真值，固定辅助参数。主热容 ±1% 与两段冷却共用的
幅度 [0,0.6] 分成 n² 格，加热幅度 0.01。按正弦和斜坡规律每段八等分取界。
0、10、14、20 秒共偏依次为 0.08、0.25、−0.10、0.12 K，辅助另加
0.14 K，每通道独立高斯噪声标准差 20 mK。每对计数第二项在后两次辅助
读数再加 −0.19 和 +0.19 K。n=4 时第一支逐时跨格包络保留 [4095,4093]
次，全程同格保留 [4095,575] 次，第二支均为零。结果依赖假设的漂移形状，
格内仍忽略部分相关性。

### Predict with a relative zero / 含相对零点的留出预测

`os_physics.probe_coverage.bias_prediction` takes training pairs
(runs × times × 2), physical auxiliary-minus-primary bounds
(times × 2), one future physical difference interval and the common
independent channel noise standard deviation in K. The auxiliary
channel has one unknown additive zero throughout. The result predicts
a new measured difference. Use endpoints only where retained is true.
Union intervals across shared parameter cells without filling holes.

For n training pairs use a joint chi-square cutoff with n degrees of
freedom (n+1 differences less one zero). At a proposed zero b let
r be the distances, with signs, from b to each training difference
minus its physical interval. At a projected endpoint the last residual
balances the sum of r. Bisect outwards from a fitted zero until
`sum(r²)+sum(r)² = 2 σ² cutoff`. Add b and sum(r) to the corresponding
future physical endpoint. The nominal coverage is unconditional for
a fixed trajectory contained in a cell under the noise assumptions.
Relaxing to intervals can be very conservative.

Run `python -m benchmarks.probe_future`. The last pair at 20 s stays
out of training. Of 1024 synthetic runs the main cell union covers
1024, including 846 even after a 0.38 K future zero jump (946 for
the pooled envelope). The alternative branch yields 1024 empty sets.
The synthetic temperatures use an independent DOP853 integration.

训练输入为每次试验的多时刻双通道读数、各时刻物理温差界、下一次温差界和
独立同标准差噪声。辅助通道零点差跨期恒定。仅取 retained 为真的区间，跨参数格
求并集。n 个训练时刻加一个未来温差，扣除一个相对零点后用 n 自由度联合检验。
在最优零点两侧二分，未来残差抵消训练残差之和。覆盖针对假设内的整体试验，
格内放宽可使预测过宽。独立积分合成温度，留出 20 秒末对读数，主支 1024 次
均覆盖，未来零点突变 0.38 K 后仍覆盖 846 次，合并包络为 946 次，另支全部为空。

### Several calibration epochs / 多期校零与联合留出

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.probe_epochs`.
For one shared parameter cell, call `os_physics.probe_coverage.epoch_prediction`
with training pairs (runs × times × primary/auxiliary), physical difference
bounds (times × lower/upper), integer epoch labels by time, future bounds
and labels in holdout order, and channel noise σ. All temperatures are in K.
Each requested epoch needs at least one training pair to constrain its
relative zero. The fitted training zeros follow the sorted `epochs` labels.

With N training pairs, H held-out differences and E prespecified epochs,
use N+H−E chi-square degrees of freedom. Sum the preceding minimum scores
over epochs with independent channel errors. To project onto one future
reading, subtract the other epochs' training scores from the cutoff.
Unspecified future readings can match their fitted means. Read projected
bounds only for `retained` runs. For a simultaneous check, supply
`measured_difference_K` (runs × H). The function refits each zero using
training and holdouts together. Union `covered` over cells for whole vectors.
Coordinate projections can include combinations that exceed the joint budget.
As above, the nominal coverage assumes one cell contains the truth and
does not account for choosing reset times from the observations.

Repeat the preceding synthetic DOP853 cycle twice with independent channel
noise and relative zeros +0.14 and −0.09 K. Hold out both 20 s differences.
Forcing a constant zero leaves all 1024 predictions empty. Allowing a reset
covers all 1024 on the first branch. After adding +0.16 and −0.16 K
to the two holdouts, 990 pass both projected intervals in a single cell,
but only 947 pass jointly. The second branch remains empty throughout.

按上方命令复算。每格传入多次试验的双通道训练示值、物理温差上下界、逐时
整数期号、按留出顺序给出的温差界与期号，以及独立通道噪声标准差，单位 K。
每个待预测期至少有一对训练读数。训练零点按期号升序返回。N 对训练、H 个
留出温差和 E 个预定校零期，用 N+H−E 自由度联合检验。逐项投影时扣除
其他期训练得分，只取 retained 为真的区间。传入逐次留出温差向量后，各期
合并训练和留出数据重拟合零点，逐格对整组 covered 取并集。事后选分期或
真值不在格内时无上述覆盖保证。

沿用上节合成积分，重复两轮，零点差为 +0.14 和 −0.09 K，各留出第 20 秒。
强制单零点时 1024 次均空集，允许重置后主支全部覆盖。两次留出再分别加
+0.16 与 −0.16 K，990 次落在同一格的两个投影区间内，联合仅通过 947 次。
另一支始终为空。

### Unknown reset and correlated noise / 未知校零时刻与跨期相关噪声

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.probe_resets`.
For one fixed trajectory, call `os_physics.probe_resets.reset_prediction`
with paired training readings (runs × training times × primary/auxiliary in K),
physical auxiliary-minus-primary differences (K), their known positive
definite Gaussian noise covariance (K²), a boolean holdout mask and possible
reset indices. All arrays follow acquisition order, including optional
`measured_difference_K` (runs × holdouts). Index k starts the second relative
zero at sample k, counting from zero. Use k=0 for no reset. A reset between
two samples cannot be localized further.

For each branch, subtract one reference difference per epoch, preferring
training. With D the resulting contrast matrix, whiten in training-first
order using the Cholesky factor of D C Dᵀ. The leading squared norm is
the training cost. The remaining squared radius is the chi-square cutoff
(N samples minus one or two epochs) less that cost. Project by adding the
conditional shift from the training block and multiplying the radius by
each remaining row norm of the trailing block. Read endpoints only for
`retained` runs and the true positions of `anchored` in holdout order.
A held-only epoch has no finite absolute bounds, but two held differences
there still constrain each other. Union the joint `covered` masks over
whole branches and trajectories. Nominal unconditional coverage requires
a prespecified family containing the true trajectory and reset and a
correct covariance. No fitting of the covariance or physical interval
relaxation is included.

Repeat the preceding synthetic DOP853 trajectory twice with relative
zeros +40 and −20 mK. Each independent channel has 20 mK standard
deviation and correlation 0.8 per acquisition lag, continuing through
the reset. Hold out samples 3 and 7. Of 4096 trials at 95%, reset indices
[0,3,4,5] cover [1166,1091,3893,1097] vectors. Their union covers 3901,
including 1314 with multiple explanations. Adding [+80,−80] mK to
the holdouts leaves 6 covered. Ignoring correlation covers 4096 before
and 1807 after the change. This compares statistical assumptions with
fixed synthetic temperatures, without validating the thermal model.

按上方命令复算。输入逐次双通道训练读数、固定轨迹的辅助减主探头温差（K）、
温差噪声已知正定协方差（K²）、布尔留出掩码和备选校零序号，均按采集顺序。
可选逐次留出温差。序号 k 从零起算，表示第 k 项起用新零点，0 表示不重置。
无法分辨同一采样间隔内的具体时刻。

每期优先选训练读数作差，所得对比矩阵 D 按训练在前排列。用 D C Dᵀ 的
Cholesky 因子白化。总样本数减期数给出卡方自由度。扣除训练白化平方和后，
剩余半径乘右下块各行范数，中心含训练相关修正。仅对 retained 为真的试验，
按留出顺序读取 anchored 为真各项的区间。整期无训练时绝对区间无界，
期内留出读数之差仍参与联合检验。对整组 covered 按分支、轨迹取并集。
无条件覆盖要求预先给出的候选含真轨迹、真分期且协方差正确，未估计协方差或
放宽物理温差区间。

合成轨迹重复两轮，零点差 +40、−20 mK，独立通道各 20 mK 标准差，
每隔一个采样相关系数乘 0.8，跨期延续。留出序号 3、7。4096 次按 95%
检验，候选 [0,3,4,5] 联合通过次数分别为 [1166,1091,3893,1097]，并集
3901 次，其中多解 1314 次。留出另加 [+80,−80] mK 后仅 6 次通过。
忽略相关性时改动前后分别为 4096 和 1807 次。固定合成温度仅检验统计假设。

### Can a reset hide a wrong thermal model? / 校零能否掩盖热模型失配？

`os_physics.probe_resets.trajectory_prediction` takes the preceding inputs
with a finite library of auxiliary-minus-primary differences in K (one row
per trajectory) replacing the single trajectory. Branch scores, masks and
endpoints now start with runs × candidates. `covered_by_candidate` and
`retained_by_candidate` union over resets. The top-level masks also union
over candidates. Each joint test must explain every sample with the same
trajectory and reset. The noise covariance is common to all candidates.

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.probe_trajectories`.
Two exponential network models use primary capacity and conductance
(0.4 J/K, 0.2 W/K) or (0.1 J/K, 0.05 W/K), a 3 J/K auxiliary and a 2 J/K
coupon. Synthetic truth uses a separate DOP853 integration of the first
network. Sample 3 follows 10 s at 2.6 W. Samples 0–2 and 4–6 are cold
references at 300 K. At sample 4 deliberately change the auxiliary zero
by the true heated difference minus the second model's heated difference
(−0.279627 K). Under the second model the heated residual now matches the
later cold residuals exactly. Moving the proposed reset to sample 3 makes
that model indistinguishable in noiseless differences. Hold out 1, 3 and 5.

With 20 mK noise per independent channel and correlation 0.5 per sample lag,
both explanations pass the 95% test in 3819 of 4096 trials, neither in 135.
Add held sample 7 from a separate heating run followed by 4 s cooling,
with independent noise but the same post-reset zero. The physical differences
now disagree by 0.501371 K. Only the first model passes in 3888 trials and
neither passes in 208. Adding a sample also changes the joint cutoff.
This constructed ambiguity concerns this finite family and sampling plan.

按上方命令复算。把单轨迹换成逐行候选温差（K），各分支得分、掩码和区间前
两维为试验、候选。带 _by_candidate 的掩码只对校零时刻取并，顶层掩码再对
候选取并。整组读数共用同一轨迹、同一校零位置，各候选共用噪声协方差。

主探头热容与热导分别取 (0.4 J/K, 0.2 W/K) 和 (0.1 J/K, 0.05 W/K)，
辅助探头与试样热容 3 和 2 J/K。用指数积分生成候选，另用 DOP853 积分
第一模型作合成真值。序号 3 为 2.6 W 加热 10 秒后的读数，0–2 和 4–6
为 300 K 冷浴基准。故意在序号 4 把辅助零点改变 −0.279627 K，即加热时
真温差减第二模型温差。第二模型的加热残差恰等于随后冷浴残差，把校零
提前到序号 3 即可完全解释无噪温差。留出 1、3、5。

两通道独立，各 20 mK 标准差，每隔一个采样相关系数乘 0.5。按 95% 检验，
4096 次中两解并存 3819 次，无解 135 次。另一次加热后冷却 4 秒，增加
留出读数 7，噪声独立、沿用校零后零点。此时两模型温差相差 0.501371 K。
仅第一模型通过 3888 次，均未通过 208 次。增加留出也改变联合门槛。
此反例仅针对给定候选和采样方案。

### Replay a reset study / 校零分支复算

```sh
os-physics --analysis probe_resets studies/probe_resets.json --fields retained_pairs,covered_pairs,covered_by_candidate
```

This synthetic example supplies three training pairs in primary,
auxiliary order (K), two candidate auxiliary-minus-primary histories
(K), and the covariance of differences (K²) over five samples. Training
pairs and optional measured differences are batched by run and ordered
by false and true entries of the holdout mask respectively. Reset indices
are zero-based first samples with a new offset (0 means no change).
Four candidate/reset pairs survive training. Only the first history
with a reset at index 3 covers the two held differences jointly.
Counts are per run. Omit measured differences to make predictions alone.
Read lower and upper projections only for retained pairs, in original
sample order given by each branch's bounded_indices. An epoch without
a training reading has unbounded absolute offset. No posterior weights
are assigned. The command replays a statistical calculation.

合成示例给三组主、辅探头训练温度对（K），两条辅减主候选温差（K）和
全部五个时刻的差值协方差（K²）。训练对和可选留出差值按试验分组，
组内依次对应留出掩码的假、真位置。校零编号从零起算，指新零位首样本，
0 表示不变。每次试验分别计数，训练保留四种候选与校零组合，仅首条轨迹
在编号 3 校零时同时覆盖两项留出读数。可省去留出值仅做预测。只对保留
组合读取上下端点，顺序见分支的 bounded_indices 原样本编号。没有训练
读数的时期绝对偏移无界。未分配后验权重。该命令用于统计计算回放。

## Repeated zero changes / 多次校零

For more than one reset, replace `reset_indices` in studies/probe_resets.json
with `"reset_schedules": [[], [3], [2, 4]]` and run the same probe_resets
analysis. Each list gives strictly increasing zero-based starts of new
epochs, excluding sample 0. The empty schedule has one common zero.
Each trajectory and whole schedule is tested together using the shared
difference covariance. Every epoch removes one degree of freedom.
With a reset at every sample there are no contrasts, the cutoff is zero,
all trajectories are compatible and no held level has finite bounds.
This carries no evidence for a particular trajectory. Prespecify the
library and schedules before examining held data.

将 studies/probe_resets.json 中 reset_indices 一项改为
`"reset_schedules": [[], [3], [2, 4]]` 后仍用 probe_resets 分析。
每组按严格递增的零基下标指定新零位开始处，不含首样本，空组表示全程共用零位。
候选轨迹和整套校零时序须预先给定，差值协方差跨期保留。每期扣除一个自由度。
逐点重置使检验自由度与门槛均为零，所有轨迹兼容，留出绝对值无界，不能据此支持某条轨迹。

## Event timing across epochs / 跨期事件错位

Run `os-physics --analysis probe_events studies/probe_events.json --fields scenarios`.
Prespecify paired delays and reset logs. Evaluate each model trajectory
by linear interpolation at acquisition time minus delay (seconds).
A reset takes effect at the first acquisition at or after its timestamp.
Empty epochs add no parameters. The original log remains available.
An out-of-range scenario has no prediction. Each supported scenario uses
the same acquisition covariance, including correlations across resets.
No unknown lag search or scenario probabilities are implied.

合成示例中按采集时刻减去物理延迟，在模型时间轴作线性插值，超界保留未解。
校零从时标当下或之后首个样本生效，空时期不引入参数。每个预设方案
整组配对延迟和校零日志，协方差按采集顺序保留。第 3 秒校零且无延迟时
联合分数近零，提前至第 2 秒或物理延迟半秒时分别为 77.42、217.20，
三者训练分数均为零。第 2 和 3 秒各校零一次也通过，但样本 2 所在时期
没有训练读数，只有样本 4 的留出绝对值有界。没有推断连续延迟或概率。

## Wrong noise scale after reset / 校零后噪声失配

```python
import numpy as np
from os_physics.probe_resets import noise_coverage
print(noise_coverage(np.eye(4)*1e-4, np.diag([1,1,4,4])*1e-4, [2]))
```

For one correct, fixed trajectory and schedule, compare the assumed and
actual Gaussian difference covariance (K²). Adjacent within-epoch
contrasts remove arbitrary epoch offsets. The generalized eigenvalues
weight independent squared standard normals in the full joint score.
Here the second epoch's standard deviation doubles. Weights 1 and 4
give 0.72024342 unconditional joint acceptance at nominal 0.95.
This is neither conditional on passing training nor a union over models.
The positive chi-square series brackets missing mass until tolerance or
max_terms. Bounds cover truncation only. Check status for unresolved
tails and schedules without contrasts.

给定正确轨迹和整套校零时序，前两项输入分别是设定和实际的高斯温差协方差
（K²）。期内相邻差分消去零位，广义特征值给出联合分数中各独立标准正态
平方项的权重。第二期标准差加倍，权重为 1 和 4，标称 95% 的整组无条件
通过率降至 72.024342%。不以训练通过为条件，也不合并候选。正项级数用
剩余质量包围截断误差，未计浮点误差。达到项数上限可能未解，逐点校零无检验信息。

## Joint coverage with delayed candidates / 错位候选整组覆盖

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.probe_union`.
Supply `event_coverage` the expected difference including actual zero shifts
in K on the acquisition clock and the correct Gaussian covariance in K².
The noiseless joint score gives each noncentral chi-square parameter.
Use the same noise draws across all candidates to estimate their union.
The exact binomial interval covers simulation uncertainty only.
Multiple hits count candidate entries, including any duplicates.
Unsupported timings are excluded and an empty supported set returns null.
The calculation stores all simulated runs and predictions in memory.

固定合成真值和正确高斯协方差，无噪声联合分数给出非中心卡方参数。
60 ms 延迟方案通过概率 71.46%。种子 22 的两万次共用记录中，
19500 次至少一个整组候选通过，18863 次通过多项（含重复项）。
区间只表征模拟误差。超界不参加并集，全部超界返回空值。
这里不以训练通过为条件，逐点校零即使全部通过也没有辨识力。

### Timing and noise together / 同时时序与噪声失配

```python
import numpy as np
from benchmarks.probe_union import case, event_coverage
d = case()
r = event_coverage(**d, actual_K2=4*np.array(d["covariance_K2"]))
print(r["scenarios"][1]["marginals"], r["supported_union"])
```

With actual standard deviations doubled, joint acceptance for the 60 ms
candidate falls to 0.32289327. The simulated union accepts 12073 of 20000.
For arbitrary positive definite actual covariance, the joint score per
candidate is a sum of independent weighted noncentral chi squares.
`noise_coverage` takes `bias_K` equal to expected minus candidate on the
acquisition grid. Project this difference into generalized eigenvectors
normalized in the assumed contrast covariance. Squared projections divided
by the corresponding eigenvalues give the noncentralities. Large shifts
can exhaust series precision. Check each marginal's status and truncation
bounds separately from the simulated union.

实际标准差加倍后，60 ms 候选通过率降至 32.289327%，并集模拟
20000 次通过 12073 次。按采集顺序给定期望减候选的偏差，按设定
对比协方差归一的广义特征向量投影，投影平方除以特征值得非中心参数。
各项分布单独报告截断范围，偏差大时可能未解。并集仍以共用记录模拟。

### Drift between clock checks / 对时之间的漂移

```sh
python -m benchmarks.probe_clock | os-physics --analysis probe_events - --fields scenarios
```

A scenario's delay_s may be a scalar or one signed offset per acquisition.
Sample the physical difference at acquisition time minus offset. These
model times must increase strictly. Outside the library the entire
scenario is unsupported. Zero resets stay on the acquisition clock.
Offsets are prescribed, with the same covariance in acquisition order.

In the synthetic example the clocks agree at both ends. Offsets of
[0, 40, 200, −100, 0] ms change the joint score to 13.0753 for a
reset at 3 s, outside the 95% region. Adding a reset at 2 s leaves
that held reading alone in its epoch. Its absolute value becomes
unconstrained and the score drops to 0.1667. Both zero-delay cases
pass. Acceptance with extra resets does not identify the clock.

每个方案的 delay_s 可取标量或逐次有符号偏移。按采集时间减偏移查询
物理温差，查询时间须严格递增，超界时整组不支持。校零仍按采集时钟，
协方差按采集顺序，偏移为给定量。合成例两端对时无误，中间偏移为
40、200、−100 毫秒。仅在第 3 秒校零，联合分数 13.0753 超出 95% 区域。
第 2 秒也校零后，该留出点单独成期，绝对值不受约束，分数降至 0.1667。
零延时两组均通过，增加校零后通过不能确定时钟。
