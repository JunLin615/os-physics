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

## Unequal bubble and liquid temperatures / 气液异温

~~~sh
python -c 'from test_coolant_exchange import hot; import json; print(json.dumps(hot()))' > hot.json
python -m os_physics.coolant_bubbles hot.json > hot.jsonl
python -m unittest test_coolant_exchange test_coolant_bubbles test_coolant_transport test_coolant_mean
~~~

For an independent isobaric coolant_bubbles run, add exchange with liquid_K
per cell, scalar liquid_cp_J_kgK and relaxation_s_inv for fine and coarse
gas. Optional class_K pairs per cell override initial gas_K. Every stroke
requires inlet_K and accepts inlet_class_K (pair defaulting to inlet_K).
Restart with cell_kg as initial_kg and both returned exchange temperature
arrays. Empty classes show the local carrier temperature.

独立定压管段给 exchange，填各格液温、统一载液比热和细粗两类气泡的
弛豫率。可按格给两类气温覆盖初始气温。各段给入口液温，可另给两类
入口气温，默认同液温。续算需上段各格气体质量、液温与两类气温。
空类显示当地液温。

Each class relaxes toward the shared carrier with equal and opposite
heat returned to it. Solve both temperature differences by matrix
exponential at fixed mass on either side of each transport step. Use
ideal gas cp = γR/(γ−1) and full-cell carrier capacity in the dilute
limit. Coalescence transfers fine enthalpy to coarse. Read exchange
change_J, inlet_J and outlet_J in fine, coarse, liquid order. separated_J
is exported and heat_to_gas_J is internal. mixture.gas_K is mass-weighted
per cell for frozen acoustic use. This mode excludes pressure work,
tank coupling, walls and phase change. Refine max_step_s for splitting.

固定质量下用矩阵指数同时解两类温差，每步输运前后各换热半步，气液
换热相反。采用理想气体定压比热与稀相极限整格载液热容。并泡将细类焓
转入粗类。储焓变化和进出口按细、粗、液排列，分离焓流出，气液换热
内转。各格质量加权气温供冻结声学读回。不含变压功、罐网联算、壁面和
相变，需缩步检查分裂误差。

Synthetic forward and reverse strokes give first-cell final gas and liquid
309.62905 and 304.12765 K. Both enthalpy residuals are below 1 nJ on this
run. An independent closed-cell exponential checks thermal decay.
合成正反流终态首格气液温度见上，两段焓残差均低于 1 纳焦，另核封闭格
解析温降，无实测。
