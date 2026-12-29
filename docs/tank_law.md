# A missed change between baths / 浴温之间遗漏的变化

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.tank_law
python -m benchmarks.tank_law --emit | python -m os_physics.tank_checks
PYTHONPATH=.:tests python -m unittest test_tank_law
```

Use `os_physics.tank_law.bath_weights(times_s, training_K, holdout_K)` for
`weights` or `wall_weights` in [tank_scale](calorimetry.md). For normalized
interval midpoint u on the full clock span, each extreme bath gets three
coefficients weighted by (1−u)², 2u(1−u), u². Supply bounds on six
coefficients per fitted fraction, cold first then hot. The middle coefficient
controls curvature. Interpolate linearly in bath K, with the held run last.
This uses piecewise constant interval powers. It rejects extrapolation and
does not infer whether the data constrain all coefficients.

The synthetic study trains at 300 and 320 K, holding out **all** 310 K
temperatures and indications. It uses independent temperature ODE integration
from `benchmarks.tank_scale.observations`, direct polynomial inputs, two
linear meter baselines and external standards. Power errors have assumed
pairwise correlation 0.3. No random draws are added. The emitted request
replays the third row through the same solver.

| Case / 算例 | Held power score / 留出功率分数 | Export error J / 净输运偏差 J | Probe RMSE K / 探头均方根误差 K |
|---|---:|---:|---:|
| Polynomial / 多项式 | <1e−12 | <1e−8 absolute | <1e−8 |
| Hidden / 隐含变化 | <1e−12 | +1.48713 | 0.02662 |
| Hidden with extra checks / 加测 | 2094.99 | +1.48713 | 0.02662 |

With b=(bath_K−310)/10 the hidden case adds (1−b²) times −0.10 to efficiency
and +0.05 to wall fraction on odd zero-based intervals. Training data stay
identical. Checks at 0, 6, 12 and 15 miss every change because the heater
is off at 15. Adding interval 5 exposes +0.832 W total and −0.19467 W wall
prediction errors without refitting on checks. Rank 21/21 and the local
export standard deviation 0.133 J describe the assumed law only.

将上述函数的返回值作为效率或壁面分配权重，按最低、最高浴温各设三个
有界系数。在全程归一化区间中点 u 取二次 Bernstein 权重，中间系数控制
曲率。按浴温线性插值，末行为留出浴，拒绝外推。区间功率分段恒定，秩需另查。

训练浴为 300 和 320 K，310 K 的温度和双表示值全部留出。由直接多项式和独立
温度常微分方程生成合成记录，双表含线性零漂和外部基准，功率误差假定两两
相关 0.3，未加随机扰动。第二条命令以同一求解器回放第三行。

令 b=(浴温 K−310)/10，奇数段效率和壁面比例各增加 −0.10 和 +0.05 乘以
(1−b²)。训练记录不变。从零编号，0、6、12、15 段均漏检，末段停热。
加测第 5 段时总表和壁面表预测偏差为 +0.832 和 −0.19467 W，留出值始终
不参训。秩 21/21 和净输运局部标准差 0.133 J 仅适用于假定规律。
