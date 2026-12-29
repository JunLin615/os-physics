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
