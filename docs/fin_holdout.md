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
