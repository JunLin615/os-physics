# Through-flow during a pressure pulse / 压力脉冲期间的平均流输运

After noneditable installation set PYTHONPATH to the absolute tests directory.
Run outside the checkout. 非编辑安装后在仓外运行，PYTHONPATH 指向 tests 绝对路径。

~~~sh
python -c 'from test_coolant_transport import line; import json; print(json.dumps(line()))' > mean.json
python -m os_physics.coolant_waves mean.json > mean.jsonl
python -m unittest test_coolant_transport test_coolant_waves test_coolant_jacket test_coolant_bubbles
~~~

Extend the [jacket case](flow119.md) in coolant_waves.history. Supply transport
per pipe and streams per command in pipe order. Use null in both lists for
an unchanged medium. A moving line needs the initial mixture, distinct jacket
nodes along that line, carrier cp_J_kgK, source, and bubble collision_m3_kg_s,
separation_s_inv and max_step_s. Include liquid heat capacity in the jacket.
For each stroke give signed mean flow_m3_s, upstream inlet_K and total inlet_kg
[fine, coarse]. Negative flow reverses both paths. These are independent open
feeds even where acoustic junctions are shared. Acoustic initial_m3_s and
injection_m3_s specify perturbations only.

在带热网的声学算例中按管给 transport，各指令按管给 streams，静止介质两表
对应项均填 null。流动管给初始混合物、载液比热和来源、聚并系数、分离速率及
气泡步长上限。每格对应本管不同热节点，热容计入液体。每段给平均体积流率、
上游温度与两类气泡总进量，负流时两者一起反向。共享声压节点处各管仍独立
进出，声学初流与注入仅指扰动。

The thermal exponential includes mean heat capacity rate ρ|Q|cp and drag
heat. thermal.coolant_J lists downstream enthalpy gain per cell in flow
order, already in environment_J. At each jacket boundary, transport.lines
records gas inventories and new properties. Remap shared nodal pressure
and reach flow at fixed excess volume Cp and momentum AMq. The external
parameter work is ½Σ Cp Δp + ½Σ Mq Δq. Add it once to port work and once
to wave_change_J to get the respective total input and total_wave_change_J.
It cancels in system_error_J. Step ledgers end before the remap, sampled
pressures and flows include it. Compare before_pressure_Pa and before_flow_m3_s.

热指数解含平均流热容率和扰动阻力热，逐格净焓增按流向列出，已计入环境项。
每热窗末推进夹气，重组共享节点顺应性，在超额体积和各格动量不变下修正压流。
上式参数功同时进入外功与波场总储能变化，系统余差中抵消。快步账截至修正前，
采样压流含修正，可查修正前值。

Synthetic 2 ms test with adiabatic tank compliance and a 2 µs fast limit.
Independent continuous DOP853 integrates volume, momentum, parameter work
and temperature. 合成绝热罐顺应性试验，快步上限 2 微秒。连续参照独立积分
超额体积、动量、参数功及温度。

| Slow limit 慢步 µs | Tank perturbation 罐扰动 Pa | Parameter work 参数功 nJ |
|---|---:|---:|
|200|182.715|−120.746|
|50|193.912|−120.206|
|10|196.885|−120.051|
|DOP853|197.626|−120.012|

First-order lag. Dilute gas at fixed reference pressure and temperature.
Neglect mean pumping losses, wave convection and bubble heat. No slow
tank inventory feedback or measurements. Retain #2844, #2839 and #2829.
一阶滞后，气泡稀疏且参考压温固定。不计平均泵损、声波随流平移和气泡热，
无慢速罐库存反馈或实测。保留上述原判据。

## Abrupt closure and capture / 急闭和端柱捕获

~~~sh
python -c 'from test_manifold_capture import switch; import json; print(json.dumps(switch()))' > switch.json
python -m os_physics.parallel_cycle switch.json > switch.out
python -m unittest test_manifold_capture test_manifold_columns
~~~

In parallel_cycle gas_network, column_initial_kg and column_final_kg include
flooded stubs in column_indices order, before grouping. For attached captures
read capture_groups if present. Within each branch, first is the zero-based
index in left end, interior plugs, right end order. Speeds point from left
to right. Each colliding group gives incoming masses and velocities, merged
mass and velocity, and dissipated heat. Branch capture_J includes valve stops
as well. Never add group heat again.

列初末质量含入口短管，按 column_indices 排序，终值在合并前。发生端柱系统
捕获时查 capture_groups，first 按左端、内部各塞、右端从零编号，速度向右为正。
组内列来流质量与速度、合并质量与速度及耗散热。支路捕获热还包括关阀制动，
勿再叠加组内热。

Synthetic 5 g column, 2 kPa drive for 40 ms followed by a stop. Compare
both pump signs with DOP853 using displacement and velocity, adiabatic tanks,
gravity, pipe and header drag, and inlet and outlet kinetic losses.
Forward transfer 21.86034 µL, support impulse 0.4475574 mN s and stop heat
20.03076 µJ. Separate simultaneous collisions check heat as the sum of
pairwise squared speed differences weighted by mass products divided by
twice total group mass. No elastic rebound or valve travel model.

合成 5 克满管在 2 千帕压差下驱动 40 毫秒后急停。两向均用独立位移速度方程
复核，含绝热罐、重力、管路和集管阻力及进出动能损失。正向输液量、支承冲量
和制动热见上。另以组内两两相对速度平方乘质量积再除二倍总质量核对同步捕获热。
未解弹性反弹与阀门行程。
