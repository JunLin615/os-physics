# Bidirectional tank fittings / 双向罐口与射流混合热

In any coolant_waves tank command add `ports` to a pipe's stream in
`ends` order. Use positive port areas in m² and dimensionless,
nonnegative loss coefficients based on the local port velocity.
The fitting coefficients exclude the final jet mixing loss.
For example, one stream under pressure control can be written as follows.

在 coolant_waves 含罐工况的任意命令中，为每根需要端口阻力的管流
按 ends 顺序填写 ports。面积为正值，单位 m²。两个无量纲非负局阻系数
分别对应流向管和流向罐，按当地口速定义，不含射流混合损失。例如压驱流可写成

~~~json
{"ports":[{"area_m2":0.00001,"K_to_pipe":2,"K_to_tank":3},
          {"area_m2":0.000005,"K_to_pipe":0.5,"K_to_tank":1}]}
~~~

For each fitting use Δp = ρK Q|Q|/(2A²) with signed liquid flow Q.
The inlet uses K_to_pipe, the outlet K_to_tank. Add K=1 at the outlet
for complete dissipation of jet kinetic energy in a stationary stirred
tank. Omit ports to leave all three losses off. Avoid duplicating these
terms in quadratic_Pa_s2_m6. Prescribed flow adds the losses to shaft_J.
Midpoint uses the midpoint direction throughout a window. Use
continuous_mean to integrate the instantaneous losses across reversals.

各口压降为 ρK Q|Q|/(2A²)，Q 为有向液流量。出口另加 K=1，
假设静止全混罐内射流动能全部转热。省略 ports 时三项均关闭。
整管二次阻力应去掉这些损失。定流时相应增加所需轴功。中点解整窗按
中点方向分配，反转宜用 continuous_mean 积分瞬时功率。

Read jacket.tanks.ports per pipe. The two fitting_J entries heat
the first and last jacket nodes. The mixing_J entry heats the receiving
tank before wall exchange. tanks.mixing_J groups that same heat by tank.
impulse_N_s lists the two fittings and the jet in that order, each
integrating −Δp times **pipe** area as a generalized force on the mean
flow. These are not nozzle support loads. The mean impulse includes the
ports. drag_heat_J excludes them. mean.ports repeats the same port log.

在 jacket.tanks.ports 逐管读账，两端 fitting_J 加热首末夹套节点，
mixing_J 在壁传热前加热接收罐，tanks.mixing_J 是同一份热量按罐汇总。
impulse_N_s 按两口、射流顺序积分负压降乘**管**面积，表示平均流的
广义冲量，不能用于喷口支座载荷。平均流总冲量已含端口，drag_heat_J
不含。mean.ports 仅重复同一份记录。

## Bubble stroke / 夹气补排液

With [pipe displacement](flow127.md), the enabled pair also shares
the separate corrective stroke. The external drive offsets static
heads. Both paths have equal incremental pressure loss over the thermal
window, so each share scales as A/√K including exit mixing on discharge.
A zero-resistance inlet takes all refill, two ideal inlets share by area.
Unspecified lines retain second-port exchange. Transfer donor enthalpy
and deposit the additional phases.return_fitting_J and return_mixing_J
after redistribution. Include their sum return_loss_work_J once as
external work alongside compression, bubble pressure work and entrainment.
The stroke uses the window duration, with no cross terms with mean flow,
independent cell velocities, slip or acoustic port losses. Refine both
thermal and continuous steps. This closure assumes dilute gas and excludes
cavitation and phase change.

启用管泡排量后，给定的两口还会分摊独立补排液。外供驱动抵消两端
静压差，按同窗内两路增量压降相同分流。份额正比于 A/√K，排液时计入
射流。单个零阻入口承接全部补液，双零阻按面积分。未指定的管仍走第二口。
按供液侧传焓，补排后加上 phases.return_fitting_J 与 return_mixing_J。
两者之和 return_loss_work_J 计一次额外外功，另计压缩、管泡变压和携入
动能。补排历时取热窗，不含与平均流的交叉项、独立格速、滑移、声学端口
损失、空化或相变。适用于稀相，需细化热步和连续步。

## Reproduce / 仓外复算

After non-editable installation set root to the checkout. The synthetic
ring satisfies du/dt = −K u|u|/(2L), L = 0.1 m. From −1 m/s, K=6 gives
−0.892857143 m/s after 4 ms. Tests compare impulse and heat partitions,
reverse supply, a valve-driven circuit with flow reversal and isolated
warming and cooling strokes. No measurements.

非编辑安装后设 root 指向仓库。合成对流环路反向初速 −1 m/s，等效
K=6，4 ms 后为 −0.892857143 m/s。另核冲量和热量分摊、反供液、带阀
回路换向与独立升降温补排液。未做实测。

~~~sh
export PYTHONPATH="$root/tests" OPENBLAS_NUM_THREADS=1
python -c 'from test_coolant_ports import *; print(json.dumps(ring()))' > ring.json
os-physics --analysis coolant_waves ring.json --fields history/3/jacket/tanks/ports,history/3/jacket/tanks/mean/final_m3_s
python -m unittest test_coolant_ports test_coolant_inventory test_coolant_mean test_coolant_spool
~~~
