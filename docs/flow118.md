# Screened cooling returns / 冷却液滤网回流

For an installed package, set PYTHONPATH to the absolute tests directory and run outside the tree.
非编辑安装后，将 PYTHONPATH 指向 tests 绝对目录，在仓外运行。

~~~sh
python -c 'from test_manifold_bubbles import bubbles; import json; print(json.dumps(bubbles()))' > case.json
python -m os_physics.parallel_cycle case.json > result.json
python -m unittest test_manifold_bubbles
~~~

Extend either partitioned manifold.slugs.same_port entry with
`"bubbles":{"rise_m_s":0.02,"initial_kg":[0,0]}` and use a tank with
overturn_m3_s. Initial masses (lower then upper) are drawn from total
tank gas at gas_Pa and gas_K. Omit bubbles for immediate separation.
Use parallel_cycle.stream to checkpoint slugs.bubbles with the hydraulic state.

向有分道的 manifold.slugs.same_port 口添加上述 bubbles 参数，罐体需配置
overturn_m3_s。初始质量顺序为下层、上层，计入原罐内气体总质量。省略
时仍立即分离。parallel_cycle.stream 随水力状态保存 slugs.bubbles。

Gas captured by plunging lanes enters the top layer. With concentrations
L,H in kg/m³ of liquid, gross withdrawal Q, plume plus overturn exchange E
and slip S = tank area × rise_m_s, the downward mass rate is E(H−L)+QH.
SL rises from the bottom. The screen strips QL and the surface releases SH
to the headspace. mix_W_K is thermal only. These rates advance in the gas
integrator, using instantaneous flows and levels with frozen overturn status.
gas_network.bubbles reports each integral and mass_error_kg against separate
quadrature of gross air_recirculated_kg. The jet impulse splits into gas
and liquid after mixing. Mixing loss and subsequent stopping heat, including
plume_gas_kinetic_J, are already in jet_heat_J.

落水夹气进入上层。下、上层单位液体积含气质量 L、H，抽吸量 Q，射流和
翻混交换量 E，滑移量 S 为罐截面积乘上浮速度。下输 E(H−L)+QH，上浮
SL，滤网与表面分别向顶空释放 QL 和 SH。mix_W_K 仅导热。翻混状态按步
冻结，气路同步积分瞬时流量和液位下的输运。gas_network.bubbles 列积分
和独立求积总夹气量的质量差。射流分列气液冲量，混合损耗和后续制动
热（含夹气动能）已计入 jet_heat_J。

Use only for dilute suspension with common uniform gas p,T. Bubble volume
displaces equal headspace volume. Bubble energy change equals compression
work −∫p dV plus net enthalpy ∫cp T dm and equilibration heat ∫m(cp dT−RT dp/p).
These are internal partitions of tank gas. Screened branches stay free of
dispersed gas. No feedback on liquid level sensors, buoyant head, wave
speed or liquid heat, no diffusion or bubble size evolution. Check dilution
and time refinement. The headspace guard samples accepted nodes and stroke
ends. Synthetic example at 0.6 s retains about 9.30 ng. The still-pool
reference uses two successive exponential residence times. No measurements.

限稀疏气泡，气泡与顶空共压共温，等体积挤占顶空。上述压缩功、净焓流
与均温热仅分列罐气内能。滤网阻断气泡进入管路。未反馈至液位计、浮力
压头、波速及液体热量，忽略扩散和粒径演化。需核稀疏度并细化时间步，
顶空余量检查限接受节点和步末。合成例 0.6 秒余约 9.30 ng。静液以两级
指数停留时间解析对照，无实测。

# Water hammer and gas inertia / 水锤和气路惯性

~~~sh
python -c 'from test_coolant_waves import arrest; import json; print(json.dumps(arrest()))' > water.json
python -m os_physics.coolant_waves water.json > steps.jsonl
python -m unittest test_coolant_waves
~~~

Use os_physics.coolant_waves.history(**case) for one row per step.
Define junction_m3_Pa (extra storage at each junction, possibly zero),
optional initial_Pa perturbations and commands with duration_s and
injection_m3_s (positive inward at each junction). Each pipe connects two
zero-based ends, directed start to finish, with cells equal reaches,
length_m, area_m2, density_kg_m3 and effective acoustic speed_m_s. Optional
initial_m3_s sets uniform initial flow and resistance_Pa_s_m3 is the total
linear loss coefficient. Interior pressure starts linearly interpolated.
Compartments of different media may meet across a massless equal-area
piston sharing pressure perturbation and volume flux. There is no mass
exchange across this separator. Use tank_compliance(reservoir,gamma) on
a parallel_cycle output reservoir for lumped adiabatic storage at a
frozen state. Count that gas volume once, separately from the ducts.

每步一行。junction_m3_Pa 是各节点额外容积顺应性，可为零。initial_Pa 为
初始扰动压，默认零。commands 按 duration_s 指定各节点 injection_m3_s，
流入为正。管段 ends 是从零起算的始末节点，cells 等分，长度、截面、
密度及有效声速采用 SI。可设均匀初流 initial_m3_s 和全管线性阻力
resistance_Pa_s_m3，内点压力初值线性插值。异质流体通过等面积无质量
活塞同扰动压、传递体积流、不混质。可从 parallel_cycle 罐体快照调用
tank_compliance 求绝热顺应性，独立于气管体积，不重复计气泡。

Each reach stores inertance ρΔx/A and splits AΔx/(ρc²) equally between
its ends. Sparse implicit midpoint balances port work with pressure and
kinetic storage plus exported drag heat. Each pipe reports impulse in its
own direction. Compare max_courant, mesh and max_step_s. At 0.4 ms the
analytic synthetic arrest plateau is 10 kPa. Last 15 nodes of 100 reaches
average 9.991 kPa. Endpoint oscillations persist with refinement. A second
test checks the damped liquid–piston–gas solution by matrix exponential.
Only small perturbations about balanced conditions. No cavitation, shock
limiting, valve mechanics, dispersed-gas transport in pipes or feedback
to the slower thermal solve.

每格惯性 ρΔx/A，顺应性 AΔx/(ρc²) 平分给两端。稀疏隐式中点法逐步核
外功、动能、压缩储能和外排阻力热，冲量沿各管轴。核对 max_courant、
网格与 max_step_s。合成急停 0.4 ms 解析平台 10 kPa，百格末 15 节点均值
9.991 kPa，端点加密仍振荡。液管、活塞与阻尼气管另用矩阵指数对照。
限平衡态小扰动，未解空化、激波限幅、阀体动力、管内分散气输运和慢热反馈。
