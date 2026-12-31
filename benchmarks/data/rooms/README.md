# Room temperature excerpt / 室温摘录

Luis Candanedo (2017), [Appliances Energy Prediction](https://doi.org/10.24432/C5VC8G),
UCI Machine Learning Repository, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
[Source and sensor descriptions](https://archive.ics.uci.edu/dataset/374/appliances+energy+prediction).
From [the ZIP](https://archive.ics.uci.edu/static/public/374/appliances+energy+prediction.zip)
(SHA256 2fccf354445d886e7917620b0195db1f3e3e34d5a067a93b844694a4c561255a),
read energydata_complete.csv with csv.DictReader. Keep the first 289 rows
in order and only date, T1, T2, T6 (kitchen, living room and outside north
wall, °C). CSV quoting and line endings changed. No airport data included.

Run `python -m benchmarks.rooms`. Treat ten-minute averages as samples
at the reported labels. Fit two independent passive nodes on the first
144 transitions with nonnegative least squares. For each node the rate
is g (outside − inside) + q, evaluated at the end of each 600 s interval.
Restart at hour 24 and supply measured outdoor temperature throughout.
Hold out all later indoor readings. Over the next 144 samples, the model
has 1.009 and 0.642 K RMSE. Holding the last training readings constant
does better at 0.843 and 0.524 K. Unmodeled heating, solar input and air
exchange can vary. No causal attribution or independent instrument validation.

公开数据许可与作者见上。按原序保留前 289 行日期、厨房、客厅及北墙室外
摄氏温度，重排 CSV 引号和行尾。十分钟平均值按标注时刻处理。首日拟合
各室温变化率为室外减室内温差乘非负系数加恒定非负热源项，后向欧拉，
次日仅提供实测室外温度和首日终态。两路留出误差均大于恒温延续基线，
未解析采暖、日照或换气变化。此数据来源独立于杆温实验，不能验证杆或整机。
staggered 每路隔点抽取 72 次，两路错开十分钟，仅为人为采样试验。
