# Hydraulic rig thermometers / 液压台架温度计

Nikolai Helwig, Eliseo Pignanelli and Andreas Schütze,
[Condition monitoring of hydraulic systems](https://doi.org/10.24432/C5CW21)
(2015), UCI Machine Learning Repository, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
[Sensor units and rates](https://archive.ics.uci.edu/dataset/447/condition+monitoring+of+hydraulic+systems).
From the [ZIP](https://archive.ics.uci.edu/static/public/447/condition+monitoring+of+hydraulic+systems.zip),
SHA256 24128aad2ee45eea7e6b63ebbd9992cdf25d0483a2cebefbfc13bc69079af1f2,
retain lines 1–200 of TS1 through TS4, in order, LF line endings.
Unchanged °C readings at 1 Hz, one 60 s cycle per row. Our calculations
and conclusions are separate from the source.

Run `python -m benchmarks.rig` offline or append the original ZIP path.
[Protocol](https://github.com/JunLin615/os-physics/issues/2#issuecomment-8245905441)
and [code](https://github.com/JunLin615/os-physics/blob/9b4638ba24a4eff2c1b599525f3518e1f099c311/benchmarks/rig.py)
were fixed before this team read the matrices. On cycles 1–100 fit the TS2
one-second increment by nonnegative least squares on TS1, TS3 and TS4
minus TS2 at the interval end. No free heat input. On cycles 101–200
start at each measured TS2 initial temperature, supply the other three
measured channels and step backward Euler 59 times. Compare to holding
each initial value. All exchange rates land at zero. The gradient of half
the residual sum of squares at zero has positive components 65.748,
50.239 and 122.063. Both methods give RMSE 0.167944 K, prediction bias
+0.088315 K and maximum absolute error 0.441 K across 5900 samples.

独立于杆温、室温和铜表的公开实测来源，许可与作者见上。每路保留原序前
200 轮，行尾改为 LF，每轮 60 秒，摄氏温度每秒一值。读取矩阵前已登记方案。
前百轮按步末温差拟合 TS2 与另外三路之间的非负交换率，不设自由热源。
后百轮各取 TS2 首值，使用其余三路观测逐秒后退欧拉预测。三系数均为零，
5900 点与恒温延续持平，均方根误差 0.167944 K，预测减实测平均偏差
+0.088315 K，最大绝对误差 0.441 K。限同台架条件预测，不推断传感器位置、
实际热阻或跨设备泛化，不能据此验证水力模型或热位移。

This conditional comparison uses one rig. It cannot establish sensor
locations, physical resistances, hydraulic or displacement accuracy, or
transfer to another device.
