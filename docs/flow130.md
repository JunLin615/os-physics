# Moving gas in a jacketed line / 夹套管内的移动气泡

Use the [tank and cell inputs](flow129.md) in coolant_waves. Wrap
the old cell_carrier list in an object under the key mobile. Here
face_m3_s is **mixture volume flow**, positive along pipe order.
Suspended masses start at zero in tanks. Incoming gas joins the sealed
cushion immediately, tank outlets withdraw pure liquid. The cumulative
captured_kg in each tank counts only arrivals, by class. Two gas
classes move together with the liquid at one gas temperature per cell.
Use distinct full-capacity jacket nodes, zero collision and separation
and a jacket step at most the smallest transport max_step_s.

沿用[罐和格输入](flow129.md)，把原 cell_carrier 列表放入对象的 mobile
字段。此模式下 face_m3_s 为沿管序的**混合物体积流量**。气泡分两类，
同速同气温，无滑移、碰并和分离。罐初始悬浮质量为零，流入气泡立即并入
密闭气垫，只出纯液。各罐 captured_kg 按类累计流入质量。各格独占
满液额定热容的夹套节点，夹套步长不超过各管 transport 的最小 max_step_s。

Optional cell_carrier.valves gives one null or free piston per pipe,
acting on its first face. Put actuator_N in that command stream.
Positive force opens the valve. With the following example the
opening area is 1 mm² plus 10 mm² times position divided by travel.
The valve pressure drop is ρ times relative jet speed times its
magnitude divided by two. Liquid density sets this loss coefficient.
Relative flow subtracts piston area times midpoint speed from mixture
flow. Pressure force acts on the piston, and only relative flow times
drop heats downstream liquid. Commands that exceed travel at a window
endpoint fail. No stop events or rebound model in this path.

可选 cell_carrier.valves 按管给 null 或自由活塞，作用于管首面，
命令流中填 actuator_N，正向开阀。下例开口为 1 mm² 加 10 mm²
乘行程比例。混合流量扣活塞排量率，再除以开口得到相对射流速度。
用液体密度算有向动压降，由压降驱动活塞，相对流量乘压降转下游热。
窗末越程报错，本路径不解碰停和反弹。

~~~json
{"position_m":0.0005,"speed_m_s":0.01,"piston_m2":0.00001,
 "port_m2":0.00001,"travel_m":0.001,"leak_m2":0.000001,"mass_kg":0.001}
~~~

## Accounting / 收支

After fixed-volume heat exchange, freeze donor concentrations for
one window. Solve final pressures, staggered velocities and piston
motion together. For signed transferred volume V, upstream void
fraction α and donor pressure p, gas_enthalpy_J is γpαV/(γ−1).
Subtract gas_flow_work_J = pαV to transport internal energy.
Add final local pressure times net incoming mixture volume for
compression. Gas-free cells enforce equal volume flows. Read solver
evaluations and maximum absolute volume-equation residual divided by
cell or tank capacity in jacket.cell_carrier. Acoustic coefficient
work in jacket.transport remains separate.

定容换热后冻结供侧浓度一个热窗，末压、交错面速和阀运动联解。
按有向体积 V、供侧空隙率 α 和压力 p 算气焓 γpαV/(γ−1)，
扣除流动功 pαV 得输运内能，另加本地末压乘混合物净入体积的压缩功。
纯液格约束两面等流。jacket.cell_carrier 报残差求值次数及按格或罐
容积归一的最大绝对体积方程残差。声学系数功另见 jacket.transport。

Each face mass includes half of each neighboring pipe cell. Transfer
the mean of the two bounding mass fluxes across the cell center at the
upwind velocity. With endpoint masses m and speeds u, midpoint_m3_s
divided by pipe area gives w, the mean of u weighted by √m. Check
ΔK = w Δ(mu) − w² Δm/2 and Δ(mu) = impulse_N_s + advected_N_s.
Cell mixing_J is half the absolute transferred mass times the squared
velocity jump. Add mixing_J to loss_J once. The latter already
includes valve heat, fitting loss and tank_jet_J for stationary
supply and fully mixed discharge at pipe speed. Only fitting K uses
the specified port area. The port model's separate outlet jet term
is disabled to avoid counting discharge twice.

面质量为相邻管格各取一半。通过格中心的质量取两面有向输运均值，
按上游速度传动量。面速 w 为首末速度按质量平方根加权均值。
动量增量等于机械冲量加对流冲量，动能增量须扣 w² Δm/2 交叉项。
格内 mixing_J 为半倍穿越质量绝对值乘速度跳跃平方，另加至 loss_J。
后者已含阀热、接头和罐口动能损失。罐静止供液、排入罐以管速完全混合。
仅接头 K 用指定口面积，原端口射流项停用，避免重复。

## Reproduce / 仓外复算

After non-editable installation run outside the checkout named by root.
非编辑安装后在仓外执行，root 指向仓库。

~~~sh
export PYTHONPATH="$root/tests" OPENBLAS_NUM_THREADS=1
python -c 'from test_coolant_mobile import *; print(json.dumps(mobile()))' > mobile.json
os-physics --analysis coolant_waves mobile.json --fields history/19/jacket/cell_carrier,history/19/jacket/transport/lines/0/final_m_s,history/19/jacket/transport/lines/0/valve
python -m unittest test_coolant_mobile test_coolant_cells test_coolant_ports test_coolant_inventory test_coolant_tanks test_coolant_waves
~~~

Synthetic reverse supply at 1 ms yields −0.28486, −0.29957 and
−0.09048 m/s with 0.55948 mm valve position. Refine the thermal step
for pressure damping, exchange splitting and donor changes. In the
reversal test at 3 ms, 50 and 6.25 µs steps give 0.17193 and
0.15285 m/s at entry despite small budget errors (issue #2928).
No measurements, phase changes or independent gas velocities.

合成反供液 1 ms 结果见上。细化热步检查末压阻尼、换热分步和换向。
换向例 3 ms 时，50 和 6.25 µs 步长首面速度仍差约 0.019 m/s
（#2928），即便能量差很小。未做实测，不含相变和气液滑移。
