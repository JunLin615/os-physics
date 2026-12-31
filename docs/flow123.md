# Sliding restrictions in a tank network / 罐网滑阀

Use [the pressure-driven tank and jacket inputs](flow122.md). Install
noneditably, use absolute paths and run outside the checkout.
使用[压驱罐网与夹套输入](flow122.md)，非编辑安装，在仓外按绝对路径运行。

~~~sh
export PYTHONPATH="$root/tests"
python -m os_physics.coolant_waves "$root/studies/coolant_waves.json" > spool.jsonl
python -m unittest test_coolant_spool test_coolant_mean test_coolant_waves test_coolant_tanks test_coolant_transport test_coolant_jacket test_coolant_exchange test_coolant_bubbles
~~~

Python callers can stream coolant_waves.history(**case) or collect
coolant_waves.solve(**case)["history"]. Add continuous_mean with a positive
max_step_s for the mean ODE and valves in pipe order. A null entry keeps a
plain pipe. All nulls still enable reversal splitting. Each moving valve
takes position_m, speed_m_s, mass_kg, travel_m, overlap_m, piston_m2,
leak_m2, port_m2, restitution and capture_m_s. A stream may add signed
actuator_N, constant during that command. Positive travel opens the port
and follows positive pressure drop along the pipe.

可流式调用 history 或用 solve 收集全时程。增加 continuous_mean，给平均流
积分步长上限和按管排列的 valves。空项表示直管，全空仍切换向时刻。
每阀给位置、速度、质量、行程、遮盖长度、活塞面积、常开漏隙面积、
附加开口面积、恢复系数及捕获速度。流路可给指令内恒定的有符号驱动力。
正压降沿管正向推动阀芯开大。

With through-flow q, piston area A and speed u, take bypass b = q − Au.
The effective area S increases linearly from leak_m2 at overlap to
leak_m2 + port_m2 at full travel and stays at leak_m2 below overlap.
The pressure drop d = ρ b |b| / (2 S²) slows the column and gives
force Ad to the spool. Thus qd = Adu + bd. An impact reverses speed
with the given restitution, setting rebounds at or below capture_m_s to
zero. Held spools lift once inward force reaches continuous_mean.release_N
(default 1e−14 N). DOP853 integrates tank compression, column momentum,
spools, work and impulses together. Detected sign changes, lift and impacts
split the downstream thermal, acoustic and suspended gas updates. Each
piece uses its integrated volume divided by duration as average_m3_s.

旁通流量 b 等于总流量 q 扣除阀芯排量率 Au。等效面积 S 在遮盖区恒为漏隙
面积，随后线性增加至全开。压降 d 阻滞液柱并向阀芯施力 Ad，节流热功率
为 bd。撞限按恢复系数反弹，反弹速度不超过捕获阈值即归零。贴壁阀芯
在向内力达到 release_N 时脱离。联立积分罐压、液柱与阀芯动量、功和冲量。
检测到换向、脱离或撞限时分段更新热量、声学及悬浮气体，按段均流量输运。

Read jacket.tanks.mean. All arrays follow pipe order with zero placeholders
for absent spools. Hits give offsets within that jacket subinterval and
signed impulse delivered to the support. Spool drive impulse includes fluid
and actuator. drag_heat_J includes line, throttle and impact losses, deposited
uniformly into the line's jacket nodes. shaft_J includes actuator work, pump
work and pump loss. mean_error_J excludes pump loss from shaft input and
subtracts compression, both kinetic changes and drag heat. Do not count
these internal heat transfers twice in the joint energy budget.

结果按管排列，无阀处阀量填零。撞限偏移相对当前夹套子步起点，支承冲量
为支承收到的有符号冲量，阀芯驱动冲量含液压和作动器。阻力热含管阻、
节流与撞限损失，均摊到管格。轴功含作动器、泵功与泵损，平均机械残差
扣除泵损、压缩功、两种动能变化和阻力热，合账时避免重复计算内转热。

Synthetic 8 ms case. An independent scaled Radau balance predicts the first
impact at 2.006789078 ms, final position 30.55754 µm and throttle heat
109.7606 µJ. Tests compare the trajectory endpoints, impulses, simultaneous
hits, hold and release, two-way gas feed and total energy. Refine the
continuous step for paired roots and the jacket step for mixing. Event
detection can miss multiple crossings within one accepted ODE step.
No sealed closure, cavitation, direct acoustic loading of the valve or
separate gas temperature in this network. Retain [the tank mixing miss](https://github.com/JunLin615/os-physics/issues/2861).

合成 8 毫秒算例的独立变尺度 Radau 首撞时刻、终位置与节流热见上。
另核冲量、同步撞限、贴壁脱离、双向气体输运及总能量。单步多次过零
可能漏检，需细化连续积分步长，混合另细化夹套步长。未含完全关断、
空化、声压直接驱动阀芯和罐网气液异温，保留原混合超差。无实测。

A sustained 1 N actuator_N on the first pipe in both commands gives 16
impacts before capture at the supplied 1e−5 m/s threshold. Restrict the
first outgoing step using one quarter of the initial speed divided by the
opposing acceleration. Zero capture speed can leave an unresolved clock
as dissipative impacts accumulate. No infinite sequence continuation.
两段均施加 1 N 时，默认样例阈值下撞限 16 次后贴壁。离壁首步按初速除以
反向加速度的四分之一限步。捕获速度为零时耗散碰撞可能无限聚集，仍会
报告时钟未解，不延拓无限碰撞。
