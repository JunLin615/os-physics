# Surface comparison / 面形对比

Run from an installed checkout.

```sh
python -m os_physics.quality studies/quality.json
python -m unittest discover -s tests -p test_quality.py
```

```python
import json
from pathlib import Path
from os_physics.quality import compare

case = json.loads(Path("studies/quality.json").read_text())
result = compare(**case)
print(result["pose_delta"], result["sag_rms_m"], result["sag_pv_m"])
```

The [synthetic study](../studies/quality.json) compares a predicted ±1 µm
saddle with a ±1.2 µm saddle lifted by 3 µm. Reversing the observation rows
and labels checks correspondence. Raw displacement error is 3.00666 µm RMS.
The fitted pose difference recovers the lift. The remaining normal difference
has 0.2 µm RMS and 0.4 µm peak to valley. Each point has 0.05 µm propagated
standard uncertainty. All values are synthetic.

## Inputs and conventions

Use identical physical points and a common stress-free or surveyed reference.
Supply a named right-handed Cartesian frame, xyz points_m, reference unit
normals and unique string point_ids. Provide at least three noncollinear points.
For prediction and observation, supply the same frame and full set of IDs,
true xyz displacement_m in metres, data source, sigma_m and uncertainty_source.
Observation kind must be synthetic or measured. A measured record should
identify the acquisition and calibration, units, reference state and applicable
conditions. The software cannot authenticate a source. Keep restricted data
local. Use [coordinate conversion](transfer.md) before comparison if needed.
When sampling solved fields, check complete coverage and match projected
positions to the reference within study tolerances. Pass physical displacement
before any motion subtraction or display amplification.

For each field an unweighted proper rigid fit maps reference points into the
deformed frame. Each residual is returned to reference axes once. pose_delta
maps predicted rigid placement to observed placement. Translation is at the
frame origin. residual_difference_m and sag_difference_m are observation
minus prediction in reference axes, the latter projected on the reference
normals. Outputs use the reference ID order. RMS uses equal weights, PV is
maximum minus minimum. Irregular sampling changes these summaries.
Do not add pose_delta into the residual. Use raw_rms_m for absolute mismatch.

## Uncertainty model

sigma_m is one standard deviation per Cartesian component, scalar or one
value per point in each field's own ID order. Errors are isotropic and
independent across points and datasets. Treat points and normals as exact.
Each fit is linearized at its own solution. With centered reference positions
x and centered fitted-back positions y, differentiate the stationary condition
Σ x × y = 0. For displacement perturbations dq in fitted axes, solve

```text
H = Σ [(x·y) I − y xᵀ]
H dθ = Σ x × dq
dr = dq − mean(dq) + y × dθ
```

Normal projection of dr gives the sensitivity of signed sag. The variance
includes covariance with the fitted rotation and translation. Add prediction
and observation variances to obtain sag_difference_sigma_m. standardized_sag
is signed difference divided by this uncertainty, null for zero uncertainty.
Fitted errors are correlated. These ratios are point diagnostics, without
a global significance or acceptance threshold. The model excludes systematic
drift, common calibration errors, uncertainty of RMS/PV and large-noise
nonlinearity. Check these separately against the intended decision.

## 中文

运行上方命令。合成样例把 ±1 µm 的预测鞍形与整体抬升 3 µm 的 ±1.2 µm
鞍形对比。输入观测按相反顺序给出，程序依标识对应。原始位移差均方根为
3.00666 µm，位姿差恢复整体抬升，法向残差差值的均方根为 0.2 µm，峰谷值
0.4 µm，逐点传播标准不确定度为 0.05 µm。未使用实测资料。

在同一右手坐标系提供参考点、单位法向和唯一字符串编号。至少三个非共线点。
预测与观测均须给出坐标系、完整编号、实际位移（米）、数据来源、sigma_m
及其依据 uncertainty_source。观测类型明确为 synthetic 或 measured。
实测资料应记录采集、标定、基准和适用条件，程序无法鉴别真伪。受限数据留在本地。
先核实相同物理位置、投影覆盖及定位误差。不得输入已经扣除刚体运动的残差或显示放大位移。

两组数据各自等权拟合一次刚体运动，残差回到参考系。pose_delta 将预测刚体位姿
映射至观测位姿，平移取坐标原点处的值。按参考编号顺序输出观测减预测的残差及
沿参考法向的有符号差值。不要再向面形残差叠加位姿差。绝对偏差见 raw_rms_m。
采样分布影响等权统计量。

sigma_m 为各坐标分量的标准差，输入标量或按各自编号排列的逐点值。假设各向同性、
各点和两组数据独立，参考坐标及法向精确。上式对位姿拟合做一阶扰动，保留原始点
与拟合参数之间的协方差，再合并两组法向残差的不确定度。标准化差值在分母为零时
返回 null。拟合后各点相关，不得将其视为独立验收依据。系统漂移、共同标定误差、
均方根及峰谷值的不确定度和大噪声非线性需另行评估。
