# Gas transport from a cooling pickup to a pressure pulse / 从冷却抽吸到压力脉冲

After noneditable installation, point PYTHONPATH at the absolute tests directory.
Run outside the checkout. The three files are a reversal study, a tank-fed line
and an acoustic arrest starting from the final tank-fed mixture.
非编辑安装后把 PYTHONPATH 指向 tests 绝对路径。在仓外生成反流、罐抽吸
试管和冻结末态后另施急停的三个合成算例。

~~~sh
python - <<'PY'
from test_manifold_bubbles import bubbles,parallel_cycle
from test_coolant_bubbles import tube,gas,arrest
import json
j=tube()
json.dump(j,open("tube.json","w"))
j["commands"]=list(gas.pickup(parallel_cycle.solve(**bubbles())["steps"],0,1.))
j["pipe"].update(length_m=.1,area_m2=1e-5,initial_m3_s=1e-8)
json.dump(j,open("pickup.json","w"))
k=arrest(4)
k.update(pipes=[dict(j["pipe"],mixture=list(gas.history(**j))[-1]["mixture"])],
         max_step_s=1e-6,commands=[dict(duration_s=4e-5,injection_m3_s=[1e-8,0.])])
json.dump(k,open("wave.json","w"))
PY
for i in tube pickup; do python -m os_physics.coolant_bubbles "$i.json" > "$i.out"; done
python -m os_physics.coolant_waves wave.json > wave.out
python -m unittest test_coolant_bubbles test_coolant_waves
~~~

Use coolant_bubbles.history with a pure [coolant_waves pipe](flow118.md).
Prescribe duration_s, signed flow_m3_s and **total gas mass** inlet_kg
[fine, coarse] at the upstream end of each stroke. Negative flow enters
at the last cell. Restart from mixture.cell_kg as initial_kg in the
same cell order and geometry. Time restarts locally. outlet_kg and each
cell's separated_kg are amounts over one stroke. coalesced_kg is internal
conversion. class_error_kg checks both species including that conversion.

用纯液管参数。各段给秒数、带符号体积流率及入口细、大气泡质量（kg，
该段合计），负流从末格进入。续算用相同网格，按原顺序将 mixture.cell_kg
传给 initial_kg，时间重新起算。出口及各格析出按段统计。聚并量是内转换，
两类质量余差分别核算。

For liquid flow Q and cell volume V, each well-mixed cell transfers both
masses downstream at rate |Q|/V. A sparse exponential integrates this
linear cascade with a uniform feed and an outlet meter. In each cell fine
mass F converts to coarse at collision_m3_kg_s × F²/V. A separator removes
the two classes at independent first-order rates separation_s_inv. Both
local laws integrate exactly in symmetric splitting. Refine max_step_s
for splitting error and cells for spatial mixing. No dissolution, breakup,
gas pockets, axial slip, separator backpressure or latent heat.

每格按 |Q|/V 换液，稀疏指数算子同时推进两类质量、恒定入口及出口累计量。
细泡质量 F 以系数乘 F²/V 聚成大泡，两类分别以给定一阶速率析出至外置
分离器。各自解析推进，对称分裂。加密时间步核分裂误差，增加格数核混合
误差。未解溶解、破裂、大气塞、轴向滑移、分离器背压或相变热。

pickup replays the gross withdrawal and a penetration fraction of screen_kg
as fine bubbles. Gas arriving without liquid waits until the next delivery
(pickup_held_kg, [#2839](https://github.com/JunLin615/os-physics/issues/2839)).
Generate commands before splitting a replay. This is an independent driven line.
The original tank retains screened gas. Do not sum these two inventories.
Pressure, temperature and gas constant are prescribed in Pa absolute, K
and J/(kg K). Void fraction α = mRT/(pV) must stay dilute. With carrier
density ρ and speed c, waves uses (1−α)ρ + αp/(RT) and cell compliance
V[(1−α)/(ρc²) + α/(γp)]. Supply mixture on the same pipe only, with
a separately chosen small initial perturbation. No tank pressure feedback,
bubble resonance, slow thermal feedback or advection during this pulse.

pickup 取总抽液及指定穿透比例的滤网截气作细泡入口。无液时气体留在口部
到下次抽液，先生成完整指令再分批。原罐仍回收截气，独立试管与罐的库存
不可相加。给定绝压、温度和比气体常数。须核空隙率 α 足够小。把 mixture
交给相同管段，用上式逐格改密度和顺应性，另给小扰动初值。未回算罐压、
气泡共振、慢热反馈或声脉冲期间的迁移。

Synthetic results / 合成结果

* Reversal at 1 s leaves 2.7940181e−8 kg at 1.4 s. Cell speeds span
  475.23–865.45 m/s. Stroke gas errors ≤3.40e−23 kg. Analytic cascade
  test uses a Poisson pulse. Independent unsplit DOP853 masses agree
  within 2e−13 kg. Separate single-cell pipes reproduce the wave profile.
* 1 秒反向，1.4 秒余量、声速范围及质量差见上。串级脉冲用解析泊松分布，
  非分裂方程用独立 DOP853，另拆成单格管复核压力。
* Tank replay retains 1.52660e−15 kg at 0.6 s. The 40 µs pulse ends at
  1329.94 Pa downstream, step energy errors ≤7.41e−26 J. No measurements.
  Retain [#2829](https://github.com/JunLin615/os-physics/issues/2829).
* 罐回放 0.6 秒余 1.52660e−15 kg。另施 40 微秒脉冲，末端扰动压
  1329.94 Pa。步能量差见上，端点振荡仍待查。无实测。

## Two-way thermal feedback / 快波与慢热双向耦合

~~~sh
python -c 'from test_coolant_jacket import circuit; import json; print(json.dumps(circuit()))' > jacket.json
python -m os_physics.coolant_waves jacket.json > jacket.out
python -m unittest test_coolant_jacket
~~~

In coolant_waves.history add jacket with a thermal network (initial_K,
capacity_J_K, power_W, optional links and convection in thermal.solve
units, constant inputs), reference_K and log_drag_per_K per node, and
nodes mapping each pipe's reaches in order to zero-based thermal nodes.
One node may collect multiple reaches. For each command split into equal
windows no longer than jacket.max_step_s. At each window start multiply
each reach's nominal resistance by exp(log_drag_per_K × (T−reference_K)).
Within each window take equal midpoint steps no longer than max_step_s.
Deposit all drag losses at the assigned nodes as mean powers over that
window and advance thermal.solve by sparse exponential. The next window
uses the resulting temperatures. Only the last sample per window carries
a non-null jacket with block energy totals. system_error_J compares
port work plus independent heater energy to acoustic and thermal storage
changes plus bath export. Count drag heat only once.

在 coolant_waves.history 加 jacket，按 thermal.solve 的单位给初温、热容、
恒功率、可选导热连接与恒定对流。逐热节点给参考温度和阻力对数温度斜率。
nodes 逐管逐格映到从零起的热节点，允许共用。每条指令按慢热步上限等分，
窗初按上式更新管阻，窗内按原快步上限等分，用中点法算耗散，按该窗平均功率
注入热节点，以稀疏指数法更新温度供下一窗使用。仅窗末输出非空 jacket，
列出该窗能量收支。端口功及外加热等于波场和热场储能变化加对外散热，
阻力热只计一次。

Synthetic fast limit 2 µs, independent continuous DOP853 right pressure
−3617.74 Pa and first node 302.633243 K. With slow limits 500, 100, 20 µs
obtain −3487.05, −3566.20, −3607.34 Pa and 302.665770, 302.635337,
302.633543 K. Block residuals ≤1.17e−19 J. Tiny thermal masses illustrate
feedback. No measurements. First-order lag, fixed acoustic compliance
and inertia, no mean-flow enthalpy transport or feedback to tank levels.
Refine both clocks. With unchanged resistance, a different command split
changed the actual step count from 2002 to 2040 and left pressure by
0.00509 Pa, failing rtol 1e−7, atol 1e−8. Retain
[#2844](https://github.com/JunLin615/os-physics/issues/2844). The mapping
test compares equal clocks with those same tolerances.

合成例用极小热容显示反馈。快步上限 2 微秒，慢步 500、100、20 微秒
下的右端压和首节点温度及独立连续解见上。分窗能差不超过 1.17e−19 J。
一阶滞后，顺应性和惯性固定，无平均流焓输运、罐液位反馈或实测。
需分别加密两钟。等阻力不同指令分段使实际步数由 2002 变为 2040，
左端差 0.00509 Pa，保留原失败，对照另用同一时钟和原判据。
