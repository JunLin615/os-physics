# Copper expansion / 铜热膨胀

Data credit to Thomas Hahn, National Institute of Standards and Technology
(NIST), Copper Thermal Expansion Study, [NIST/SEMATECH e-Handbook,
4.6.4.1](https://www.itl.nist.gov/div898/handbook/pmd/section6/pmd641.htm).
The [NIST data terms](https://www.nist.gov/open/copyright-fair-use-and-licensing-statements-srd-data-software-and-technical-series-publications)
under Fair Use of Other NIST Data/Works apply to these NIST employee
observations. [NIST redistribution notice](https://www.nist.gov/copyrights-disclaimers).
NIST provides these data as is without warranty or endorsement. Credit
NIST and document changes when redistributing.

2026-12-31 change by OS Physics. From the handbook
[HAHN1.DAT](https://www.itl.nist.gov/div898/handbook/datasets/HAHN1.DAT),
SHA256 8be597779666a8f2601dbf28086990c7f42ff7e97c69177a8affa3c57d5afc60,
omit 25 header lines, join each pair with a comma and add a CSV header.
Keep all 236 rows in original order. The file header reverses the actual
columns. The handbook web table identifies 24.41 K with coefficient 0.591.
All pairs agree numerically with columns reversed from the
[StRD copy](https://www.itl.nist.gov/div898/strd/nls/data/LINKS/DATA/Hahn1.dat),
lines 61–296. These copies share a source.

From the checkout run `python -m benchmarks.copper`. Each row below
withholds a separate temperature interval, left endpoint included and
right excluded. Average exact duplicates in training for interpolation.
Score individual held-out observations equally. The constant uses the
training observation mean. Bias is prediction minus observation.
The published coefficient multiplier is unspecified in the files.
Keep errors in original table units. Do not infer SI strain or motion.
This is a retrospective material benchmark on one study. It provides
neither independent specimen IDs nor measured instrument displacement.

| K | Count / 点数 | Linear RMSE | PCHIP RMSE | Constant RMSE |
|---|---:|---:|---:|---:|
| 60–100 | 23 | 0.412 | 0.904 | 6.735 |
| 200–300 | 34 | 0.185 | 0.149 | 2.071 |
| 600–700 | 16 | 0.078 | 0.254 | 5.365 |

归属美国国家标准与技术研究院 NIST 的 Thomas Hahn。再分发须遵守上列
数据条款，注明来源和修改。2026-12-31 将手册文件前 25 行换成 CSV
列名，保留 236 对原数值与行序。文件头列序有误，已核对手册网页，
并与同源 StRD 反列逐项核对。第一列为温度 K，第二列为热膨胀系数，
未明确倍率，不换算应变或位移。

在源码目录运行上述命令。每次留出一个左闭右开温区，训练集同温重复点
平均后做线性或保形三次插值，常数基线取训练观测均值。留出点逐条等权，
偏差为预测减观测。原表尺度下，保形三次在低温与高温两段误差更大。
这是同一研究的材料观测回顾，缺独立试件编号和整机位移观测。
