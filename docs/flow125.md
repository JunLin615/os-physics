# Cooling vessel heat / 冷却罐换热

Use an installed environment outside the checkout, with root pointing to
the checkout and new paths for the two JSON files. 仓外安装后运行，root
指向源仓，两个 JSON 文件均使用新路径。

~~~sh
export PYTHONPATH="$root/tests"
python -c 'from test_coolant_vessel import vessel; import json; print(json.dumps(vessel()))' > vessel.json
os-physics --analysis coolant_waves vessel.json > result.json
python -m unittest test_coolant_vessel test_coolant_phases test_coolant_spool test_coolant_mean test_coolant_waves test_coolant_tanks test_coolant_transport test_coolant_jacket test_coolant_exchange test_coolant_bubbles
~~~

In coolant_waves.history or solve, add this optional wall to any tank
in [the gas loop](flow124.md) or omit phases to use a single fluid
temperature. Omit wall for the original adiabatic model.
任意罐可加下面的 wall 字段，兼容[分相回路](flow124.md)和单温流体。
省略 wall 仍按绝热气垫计算。

~~~json
{"wall":{"capacity_J_K":0.2,"initial_K":340,"cushion_K":300,"ambient_K":290,
         "liquid_W_K":12,"cushion_W_K":0.3,"ambient_W_K":1}}
~~~

Set initial wall and gas temperatures, wall heat capacity and fixed ambient
temperature. Three conductances link the wall to liquid, cushion and ambient.
Initial absolute pressure and gas volume fix the sealed ideal gas heat
capacity PV/((γ−1)T). First compress adiabatically and mix tank liquid.
Then at fixed volume integrate the three wall heat currents together by
matrix exponential, update pressure in proportion to absolute gas temperature,
and use that pressure for suspended gas transfer, acoustic compliance and
the following mean step. Refine jacket.max_step_s for this splitting error.
A continuous trajectory keeps its adiabatic pressure through reversals
and impacts until the end of the jacket block.

输入初始壁温、气垫温度、壁热容和恒定环境温度，三个热导连接壁与液体、
气垫及环境。初始绝压、体积和气温决定密封理想气垫的总定容热容，公式见上。
绝热压缩和混液后，定容下用矩阵指数同时积分三路热流。按气垫绝对温度
成比例更新压力，传给气泡变压、声学顺应性和下一平均流步。连续轨迹中
换向及碰撞段沿用绝热压力至夹套整步末。细化夹套步评估分裂误差。

Read jacket.tanks.walls in tank order. Null means no wall. Zero duration
marks an intermediate segment. Positive heat leaves the wall. liquid_change_J
already includes wall_to_liquid_J. Compression work plus to_cushion_J gives
gas internal energy change. For the whole first law include vessel wall
stored_J and exported to_ambient_J, separately from pipe jacket storage.
The phase pressure correction remains external. Suspended gas displacement,
phase change and zero-capture rebound accumulation (#2889) remain open.

按罐序读取 jacket.tanks.walls，空值为无壁，零时长表示中间段。热量流出壁
为正。液体变化已含壁传热，压缩功加壁给气垫的热为气垫内能变化。全账另
计罐壁储能、排向环境的热及管夹套储能。悬浮气泡变压焓修正仍外供，气泡
排量、相变、零捕获反弹聚集 #2889 未解决。

Synthetic 8 ms constant-head pump then coast, final vessel wall 327.241535 K,
cushion 327.725818 K, pressure 105189.486 Pa, exported 0.344115 J. Tests
check a static two-body exponential, delayed flow response and a terminal
inventory from PV, speeds, temperatures, gas masses and pumped volume,
using reported vent enthalpy, ambient heat and gas pressure correction.
合成 8 毫秒定压升泵送后滑行，结果如上。核对静止双体解析解、下一步
流量反馈与终态总账，采用记录的分离焓、环境热及气泡变压修正。无实测。
