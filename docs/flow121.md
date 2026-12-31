# Mix coolant across pipes / 跨管混合

Install noneditably and set PYTHONPATH to the absolute tests directory.
Run outside the checkout. 非编辑安装，PYTHONPATH 设为 tests 绝对路径，在仓外运行。

~~~sh
python -c 'from test_coolant_tanks import circuit; import json; print(json.dumps(circuit()))' > tanks.json
python -m os_physics.coolant_waves tanks.json > tanks.jsonl
tail -1 tanks.jsonl | jq .jacket.tanks
python -m unittest test_coolant_tanks test_coolant_transport test_coolant_jacket test_coolant_bubbles test_coolant_waves
~~~

Extend [the acoustic transport case](flow120.md) with tanks in junction
order. Give zero junction_m3_Pa placeholders. Each tank requires capacity_m3,
liquid_m3, liquid_K, absolute gas_Pa and suspended_kg [fine, coarse].
Use a common carrier density and heat capacity, gas constant and gamma.
All pipes need transport. In each stream give signed flow_m3_s and optionally
pump_loss_W deposited at the upstream jacket node. Include carrier thermal
capacity in jacket nodes. Supply initial cell_kg, gas_R_J_kgK and gamma
in mixture. Tank mode overrides mixture pressure_Pa and gas_K with mean
endpoint pressure and mean pipe node temperature, including at initialization.
The adiabatic cushion supplies V/(γp) compliance. Pressure perturbations
junction_Pa remain separate from absolute pressures.

在声学输运输入按节点给 tanks，节点顺应性填零。各罐给总容积、液量、
液温、气垫绝压、悬浮细粗气泡质量。载液密度与比热、气体常数和比热比
全网统一，各管均给输运参数。每段按管给有符号流量，可选泵损功率进入
当前上游首格。热容计入载液。管内混合物给初始两类气泡质量、气体常数和
比热比。参考压温从初态起取两端平均压和管段热节点平均温度。绝热气垫
供给声学顺应性，声压输出仍为扰动。

At each slow step withdraw from the old mixed inventories, then combine all
outlet masses and integrated enthalpies. Reduce the step if withdrawal
exhausts a tank. Separated gas leaves the system. Read jacket.tanks for
new inventories, pressure and per-step balances. junction_gas_error_kg
covers tank transfers only. Add pipe mass_error_kg for the network.
heat_error_J compares tank storage change with summed coolant_J, already
in the jacket environment ledger. hydraulic_J integrates the downstream
minus upstream cushion pressure against transferred volume. shaft_J adds
pump losses, already in external_J. The cushion follows pV^γ constant.
The acoustic coefficient work remains separate.

各慢步按原混合库存同时抽出，汇入各管流出气量和积分焓，抽空则缩步。
分离气体排出。罐气量残差加各管残差得到全网残差。罐储热变化对照已列入
环境项的管内净焓增。液压功按下游减上游气垫压差对输液体积积分，气垫
绝热，轴功另含已列入外功的泵损，勿重复计入。声学参数功单列。

Synthetic 20 ms, two feeds and a return. At 1 ms slow steps, final absolute
pressures 105881.55, 87508.50 and 109048.83 Pa. Independent DOP853 solves
temperature and gas concentration continuously. Tank 0 errors at 250 and
125 µs are 2.293 and 1.146 mK. Retain the 2 mK miss at 250 µs
[#2861](https://github.com/JunLin615/os-physics/issues/2861).
Analytic cushion work and total heat including 40 mJ pump loss are checked
separately. Prescribed mean flow, dilute gas with negligible displaced volume
and heat capacity, instantaneous thermal equilibrium per pipe. No mean
inertia, pressure-driven flow solution, valve travel, rebound or measurements.

合成双进一回流 20 毫秒，1 毫秒慢步终压见上。独立连续积分温度和气体
浓度，保留 250 微秒超过 2 毫开判据的失败。另核解析压缩功和含 40 毫焦
泵损的总热。平均流给定，忽略稀疏气泡排液和热容，管内气温瞬时平衡。
未解平均惯性、压力驱动流量、阀行程和反弹，无实测。

## Sliding valves and rebound / 滑阀行程与反弹

~~~sh
python -c 'from test_coolant_valves import job; import json; print(json.dumps(job()))' > travel.json
python -m os_physics.coolant_valves travel.json > travel.out
python -m unittest test_coolant_valves test_manifold_capture test_manifold_columns
~~~

Wrap a parallel_cycle manifold job as case. Omit conductance_fraction and
optionally give delta_m_s per spool at the start of each command. Supply
valves in line order with position_m from the closed stop, signed speed_m_s,
mass_kg, travel_m, positive overlap_m below travel and restitution from zero
to one. A free spool coasts after each kick. Conductance is zero through
overlap and increases linearly to full opening. A stop reverses velocity
with the specified restitution. An impact within eight floating point
spacings of the command end counts before the next kick.

将 parallel_cycle 集管输入放入 case，删去给定开度，允许每段开始给
各阀芯速度增量。valves 按管给距关闭端的位置、有符号初速、质量、
总行程、正遮蔽行程及零到一的恢复系数。阀芯受冲量后自由滑行，两端反弹，
遮蔽段全闭，其后导通率线性增至一。距指令末八个浮点间距以内的碰撞
在下一冲量之前处理。

compile_case returns a reusable parallel_cycle case and full prescribed
valve_schedule, even if the hydraulic run ends early. Split at impacts and
port edges, then average conductance over subintervals up to max_step_s.
Refine independently of the hydraulic time step. Keep the spool support
impulse and heat separate from liquid column stopping impulse and heat.
No fluid force feedback on spools or housing heat transfer. The synthetic
4 mm stroke closes the port at 30 ms and reopens it at 60 ms. A separate
free-flight check gives hits at 40, 120, 280 and 600 ms. DOP853 checks
flooded-column displacement and stopping impulse for the discretized
aperture. This does not verify convergence to continuous throttling.

可用 compile_case 导出集管输入和完整阀程，即使水力提前停止也列全日程。
按碰撞和遮蔽边界分段，再按外层步长上限取时均导通率，须与水力步长分别
加密。阀芯冲量与碰撞热和液柱制动分账，无液动力回馈阀芯或外壳传热。
合成 4 毫米行程在 30 毫秒关闭、60 毫秒重开。另核四次自由反弹，
用独立连续方程核分段开度下的液柱位移和制动冲量，未证连续节流收敛。
