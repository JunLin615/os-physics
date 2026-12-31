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
