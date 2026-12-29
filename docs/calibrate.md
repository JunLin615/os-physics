# Thermal conductance fitting · 热导标定

```sh
python -m os_physics.calibrate studies/calibration.json
```

Python callers can pass the parsed case to `os_physics.calibrate.solve(**case)`.
Use one [thermal](thermal.md) model and select link_indices within its explicit
links list. Only three-entry [i, j, G] rows are fitted. Their positive G values
are starting estimates in W/K. Keep the model and source together with results.
Identify data origin, synthetic or measured status and uncertainty basis in source.

Each observation needs a zero-based node, temperature_K and independent known
standard deviation sigma_K. Transient readings must have time_s exactly on
the model time grid. Omit time_s for steady readings. Set holdout to true
to exclude a reading from fitting and uncertainty calculations. Predictions,
signed errors (prediction minus observation), normalized errors and holdout
RMSE in kelvin are returned. If there is no holdout, its RMSE is null.

The objective is the sum of squared errors divided individually by variance,
reported as chi_square. Optimization uses log conductance ratios for positivity.
The Jacobian contains central differences of normalized residuals in log
parameters. Singular values exceeding rank_rtol times the largest count
towards rank. Degrees of freedom are training count minus rank. When rank
is deficient, fitted values represent one possible combination. The condition
number, covariance and standard deviations are null. Consider moving a sensor
or changing excitation so the paths are independently observable. Full rank
only supports **local** identification. Inspect singular values, vary starting
values and test on held-out conditions. Weak sensitivity can still give very
large uncertainties. With full rank the reported covariance in (W/K)² is the
inverse linearized information mapped back to G using the fitted conductances.
It assumes independent Gaussian noise with supplied absolute scales. It omits
model mismatch, discretization error and systematic sensor bias.

The synthetic example uses a 2 J/K node and 8 W source linked to a 300 K
bath by 2 W/K. Backward Euler at one-second spacing gives successive rises
of 2, 3, 3.5 K by the recurrence x_new = (x_old + 4)/2. Fitting the first
two recovers 2 W/K and predicts the third. The assigned 0.05 K standard
deviations imply a local standard deviation of 0.04472 W/K. This checks the
discrete model only. Check time refinement before using laboratory readings.

以一个热模型为输入，link_indices 指向显式 links 中的三项常热导连接，初值
单位 W/K。source 应注明数据来源、合成或实测性质与不确定度依据。观测给出
节点编号 node、温度 temperature_K、独立标准差 sigma_K。瞬态还须给出与时间网格
一致的 time_s。holdout 为 true 的观测只参与预测检验。输出误差为预测减观测，
留出数据均方根误差单位 K。

按方差倒数加权，对热导比值取对数拟合。标准化残差雅可比矩阵按最大奇异值
乘 rank_rtol 截断。秩不足时仅返回一种可能的拟合组合，条件数、协方差和标准差
为空。可以调整测点或激励来区分热路。满秩只支持局部可辨识性，应检查奇异值、
更换初值并用留出数据验证。协方差由局部线性化得到，假定独立高斯观测误差，
不含模型偏差、离散误差或传感器系统偏差。

合成例按后向欧拉递推得到 2、3、3.5 K 温升。前两点恢复 2 W/K，第三点用于
独立检验。假设观测标准差为 0.05 K，局部热导标准差约 0.04472 W/K。使用
实验数据前需检查时间步加密误差。
