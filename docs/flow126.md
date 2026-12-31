# Bubble displacement in tanks / 罐内气泡排量

Set phases.tank_displacement to true in [the vessel case](flow125.md).
The default retains passive displacement. Use a fresh directory after
installation with root pointing at the checkout. 仓外安装后，在新目录运行，
root 指向源仓。沿用原输入时气泡仍按示踪物处理。

~~~sh
export PYTHONPATH="$root/tests" OPENBLAS_NUM_THREADS=1
python -c 'from test_coolant_displacement import feedback; import json; print(json.dumps(feedback()))' > flowcase.json
os-physics --analysis coolant_waves flowcase.json > flowresult.json
python -m unittest test_coolant_displacement test_coolant_vessel test_coolant_phases test_coolant_spool test_coolant_mean test_coolant_waves test_coolant_tanks test_coolant_transport test_coolant_jacket test_coolant_exchange test_coolant_bubbles
~~~

For each tank let V be capacity minus liquid volume. Sealed cushion and
suspension share V at a common pressure p and heat capacity ratio γ.
Subtract ΣmRT/p from V before fixing wall gas heat capacity. Compress all
gas adiabatically during the liquid stroke. At the resulting adiabatic_Pa
mix transferred gas and relax at constant pressure. Apply vessel heat to
the compressed cushion at fixed volume before pressure rebalancing.
Increase p by (γ−1)(ΔH + Q)/V where ΔH is net suspended enthalpy change
after compression and Q is wall heat to cushion. Adjust suspended
temperatures isentropically to this pressure and assign the remaining
volume and internal energy to the cushion. This split approximates
cushion entropy. Read jacket.tanks.suspended_m3 and cushion_m3.
Restart mean motion and update wave coefficients at each jacket step,
detected reversal or spool event. Refine jacket.max_step_s.

气垫和气泡共用扣除液体后的体积，初始气垫热容按实际气垫体积确定。
液体冲程使全部气体绝热变压，随后按冲程末压计算进出气焓、气液换热，
按压缩后的气垫体积算罐壁换热。由总内能更新压力，气泡等熵调温，
余下空间和内能归气垫。每次换向、阀芯事件或夹套步末更新平均流及
声学系数。气垫熵近似，需细化夹套时间步。

Count pV/(γ−1) **once** for tank gas. compression_J covers the stroke,
gas_change_J adds tank gas energy beyond stroke and wall heat plus pipe
gas enthalpy change. External pressure_work_J covers pressure conversions
at ports and in pipes. Pipes retain full liquid capacity and inertia for
mean flow. No pipe displacement feedback, phase change or slip.

罐气总内能按上式只计一次。冲程功、壁热与 gas_change_J 分列，后者含
管气焓变。气口与管内变压仍外供。管内平均流沿用满液热容与惯量，
无管内排量、相变或滑移。合成 8 ms 算例末罐一压力约 104847 Pa。
另用单格单类气泡、独立环境壁与恒压泵，从状态和平均流量重算排气焓、
变压功、环境热和泵功，无需读取功热记录。无实测。

The independent check uses a single stirred cell per line, one class,
an isolated ambient wall and constant head. It rebuilds vent enthalpy,
pressure work, ambient heat and pump supply from physical states and mean
flows. Synthetic only. Retain #2861 and #2889.
