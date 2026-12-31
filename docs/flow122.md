# Pressure-driven circulation / 压差驱动循环

Install noneditably and set PYTHONPATH to the absolute tests directory.
Run outside the checkout. 非编辑安装后在仓外运行，PYTHONPATH 设为 tests 绝对路径。

~~~sh
python -c 'from test_coolant_mean import loop; import json; print(json.dumps(loop()))' > pump.json
python -m os_physics.coolant_waves pump.json > pump.jsonl
tail -1 pump.jsonl | jq .jacket.tanks
python -m unittest test_coolant_mean test_coolant_tanks test_coolant_transport test_coolant_jacket test_coolant_bubbles test_coolant_waves
~~~

In a [tank case](flow121.md) add initial_mean_m3_s in pipe order.
For each command replace every prescribed stream by an object with optional
mean_drag_Pa_s_m3 (R), quadratic_Pa_s2_m6 (K) and pump_curve. Defaults
are zero resistance and no pump. Each curve row gives signed flow in m³/s
in increasing order, signed pressure rise in Pa along ends and nonnegative
loss in W. Interpolate linearly at midpoint flow, rejecting extrapolation.
Keep acoustic initial_m3_s, injection and resistance separate.

在[罐网输入](flow121.md)顶层给各管初始平均流量，每条指令的每条流路改给
线性阻力 R、二次阻力 K 和泵表，均可省略，默认无阻无泵。泵表各行按有符号
流量递增，另两列为沿管正向的有符号升压和非负泵损。按步中流量线性内插，
拒绝外推。声学初始扰动、注入及阻力独立给定。

At each jacket step h solve all mean flows together. With I = ρL/A,
midpoint q and increment Δq = q_final − q_initial,

    I Δq/h = p_up − p_down + H(q) − Rq − K|q|q.

Use cushion work divided by net volume change for each step-average
pressure (initial pressure at zero change). Each pump slope must be
below 2I/h + R for a strictly monotone step. Reduce h if needed.
Read jacket.tanks.mean for per-pipe impulses, kinetic changes, net
transfer rates, pump work and drag heat. shaft_J sums signed pump work
and pump losses. hydraulic_J still measures compression transfers.
mean_error_J subtracts compression, kinetic gain and drag heat from
pump work. Jacket external_J already includes drag distributed equally
among reaches and pump losses at the inlet. Subtract both when combining
with the mechanical account. Transport uses the signed net volume hq.
Refine h near reversal flags to resolve counterflow. This slow carrier model
neglects gas inertia, heat capacity and slip in the momentum equation.
It retains equilibrium pipe gas temperature and lagged tank mixing.

每个夹套时间步联立求解全网平均流量。压强按气垫功除以净体积变化取步均值，
无净变化时取初压。为保持严格单调，泵曲线斜率须小于 2I/h + R，必要时缩步。
逐管记录冲量、动能变化、输运流量、泵功和阻力热。轴功含泵损，液压功项
仍表示压缩功。平均机械残差为泵功扣除气垫功、动能增量和阻力热。夹套外功
已含均摊至管格的阻力热及入口泵损，合账须扣除两者。按净体积输运，出现
反向标志需缩步分辨往返。平均动量忽略气泡惯性和滑移，气泡热容忽略，沿用
管内瞬时热平衡和滞后混合。

Synthetic three-tank network with 4 ms pumping then 4 ms coast.
Independent continuous DOP853 predicts 473.397 µJ hydraulic pump work.
At 1, 0.5 and 0.25 ms the maximum final flow errors are 0.05227,
0.01313 and 0.00329 mL/s. The middle grid gives 472.764 µJ and
5.06183 mJ shaft work. Tests also check combined first law, rest and
reversal. No measurements. Retain [the mixing miss](https://github.com/JunLin615/os-physics/issues/2861).

合成三罐泵送和停泵惯行各 4 毫秒。上列独立连续积分泵功、三个步长的终流量
最大误差和中格泵功、轴功均为数值结果。另核整体能量、静止与反向，保留
原混合误差，无实测。
