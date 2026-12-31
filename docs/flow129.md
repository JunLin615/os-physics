# Liquid columns with trapped gas / 液柱与滞留气囊

Use `coolant_waves` with `tanks`, `transport` and `jacket` as in
[the tank network](flow121.md). Add a top-level `cell_carrier` list
in pipe order. Each item for N cells has N absolute pressures (Pa),
N common gas temperatures (K), N gas-to-liquid conductances (W/K) and
N+1 signed liquid flows (m³/s) along `ends`. The two outer faces
connect to the tanks. For example, this is one two-cell line.

在含罐、输运和夹套的 coolant_waves 中按管序增设顶层 cell_carrier 数组。
每管 N 格按顺序给出绝对压力、气体温度、气液热导，另给 N+1 个面沿
ends 的有向液流量，首末面接两端罐。以下为一个双格管条目。

~~~json
{"pressure_Pa":[100000,100000],"gas_K":[310,280],
 "exchange_W_K":[0.1,0.1],"face_m3_s":[-0.000002,-0.000002,-0.000002]}
~~~

Keep the nominal full-liquid jacket capacities and assign distinct nodes.
Both entries in each `mixture.cell_kg` share a temperature and stay
in place. Set collision and separation rates and tank suspended masses
to zero. In a pure liquid cell set conductance to zero and give equal
initial face flows. Its pressure is the midpoint constraint multiplier.
Omit tank walls, phases, initial_mean_m3_s and continuous_mean.
Per stream optionally specify a constant `pump_rise_Pa` acting on the
first face, `mean_drag_Pa_s_m3` and `quadratic_Pa_s2_m6` for the
entire pipe and [ports](flow128.md) for direction-dependent losses.
Each end uses its own signed flow including the displacement stroke.

各液格独占夹套节点，填满液名义热容。每格两类气体同温、质量固定。
碰并和分离率、罐内悬浮质量均设零。纯液格热导设零，两侧初流相等，
压力为中点不可压约束乘子。省略罐壁、phases 和两种均流驱动配置。
各管 streams 可选首面常泵压升、整管一次及二次阻力和双向罐口。
两端各用含补排量的有向流量算压损。

## Window balance / 热窗收支

At each jacket boundary solve gas heat exchange at fixed volume,
then integrate the adiabatic pressure over the volume change in every
tank and gas cell. Simultaneously enforce liquid continuity and midpoint
momentum with inertance ρ Δx/A for each interior face and half this
value at each end. This dilute approximation freezes inertia at full
liquid density. Volume, sensible heat capacity and acoustic properties
use actual inventories. Transfer donor enthalpy once per face and
deposit all losses in the downstream liquid. Refine the jacket step
to resolve reversals, splitting error and donor turnover.

热窗先定容换热，再按体积变化积分各罐及气格绝热压力，与连续方程、
中点动量联解。内面惯量 ρ Δx/A，端面减半，稀相近似用满液惯量。
体积、热容和声学系数依实际存量。按供液侧传焓，各面耗散进下游液体。
细化热步以分辨换向、分步误差和单格换液比例。

Read `jacket.before_carrier_K` at the jacket solver exit. The following
`jacket.cell_carrier` balance compares shaft work against kinetic,
gas internal and liquid sensible energy changes. Compression is ordered
by tank then by pipe cell. Use `jacket.temperature_K`, `jacket.tanks`
and `jacket.transport.lines` for final states. Each line reports signed
face enthalpy (J), momentum and impulse (N s), pump work, total loss
including port_loss_J and local pressure in mixture. Acoustic pressure
perturbations and coefficient work remain separate. This lumped model
omits convective momentum, mobile gas, cavitation and phase change.
Use [the mobile gas path](flow127.md) for advected bubbles with one
mean flow per pipe.

夹套解止于 before_carrier_K。随后 cell_carrier 按轴功、动能、气体内能
与液体显热变化核账，压缩功先列各罐再列各管格。最终状态读夹套温度、
罐及各管记录。逐面有向焓、动量变化、冲量、泵功及总损耗中，端口损耗
已含在总损耗里。局部绝压见 mixture。声压扰动及系数功另计。
集总模型忽略对流动量、气体迁移、空化和相变。移动气泡仍走整管均流路径。

## Reproduce / 仓外复算

After a non-editable install, set root to the checkout and run outside it.
非编辑安装后在仓外运行，root 指向仓库。

~~~sh
export PYTHONPATH="$root/tests" OPENBLAS_NUM_THREADS=1
python -c 'from test_coolant_cells import *; print(json.dumps(trapped()))' > cells.json
os-physics --analysis coolant_waves cells.json --fields history/19/jacket/cell_carrier,history/19/jacket/transport/lines/0/final_m_s
python -m unittest test_coolant_cells test_coolant_ports test_coolant_inventory
~~~

At 1 ms the synthetic reverse supply gives −0.28434, −0.30332 and
−0.08301 m/s. Tests independently reconstruct stored energy and compare
against an adiabatic ODE under time refinement and a pure liquid loop.
合成反供液 1 ms 末三面速度如上。独立重算储能，另作绝热常微分方程
时间步加密与纯液环流对照。未做实测。
