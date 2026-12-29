# Two passive contact events / 被动双点接触事件

```sh
python benchmarks/passive_events.py
python benchmarks/passive_events.py --emit 8 | os-physics - --fields thermal_feedback/status,thermal_feedback/replay/energy/total
```

Use the same synthetic [passive model](surface_contact.md#passive-normal-expansion--被动法向热膨胀)
as examples/sliding_passive.json, resampled uniformly. The independent
reference uses DOP853 with terminal events and instantaneous loads.
A0 sticks until the trial shear reaches the falling friction cap, slips
until release and then loses heat to the surroundings while still receiving
heater power. A1 engages after passing B1. Its trial 1000 N/s exceeds
the growing cap rate (<0.21 N/s), so it immediately slips. The two
contact periods do not overlap. Indexing starts at zero.

On an active pad i with gain G and normal stiffness k, use
T G² k dT/dt as reversible heating. During slip also use friction
power F(v − μ G dT/dt), since shear and normal stiffness coincide.
Move both rate terms to the left before integrating. Use instantaneous
linear shapes for the 30% track heating and moving thermal links.
Convection and radiation act on the pads, B2 stays at 300 K. The
reference checks total heat by integrating T G dN from active endpoint
temperatures and repeats with maximum steps 0.05 and 0.01 s.

按原合成算例均匀重采样。独立连续解按瞬时功率积分，以事件终止各段。
A0 先黏着后滑移，开离后继续外加热与环境换热。A1 越过 B1 后接触即滑移。
两次接触不重叠。法向和剪切刚度相同，按上式将可逆热及摩擦功率中的温度
导数移到左侧。按瞬时位置分配轨道侧 30% 摩擦热与接触热导，B2 恒温。
另由接触区间端点温度积分可逆热核查总收支。连续参照开离 0.47602327 s，
接触 1.12082801 s，耗散 130.824070 µJ，末态 B1−B0 为 94.33982 mK，
对流辐射合计移热 4.874674 mJ，恒温移热 476.181275 µJ。

Signed error, sampled minus continuous / 采样减连续参照

|Steps/s 每秒步数|Release 开离 ms|Engage 接触 ms|Friction 耗散 µJ|B1−B0 mK|Environment 环境 µJ|Sink 恒温 µJ|
|---:|---:|---:|---:|---:|---:|---:|
|1|113.489|205.480|10.905|−49.891|1512.15|−19.414|
|4|22.190|46.329|1.884|−9.872|422.42|5.746|
|8|11.707|18.396|0.583|−4.442|213.01|3.891|
|32|2.969|3.751|0.081|−1.019|53.67|1.128|

The thermostat error changes sign. Even at 32 steps/s the two event
delays exceed 2 ms. This comparison combines backward Euler and
interval averaging errors. It uses the known single transition per
pad to recover event times from residence. It does not bound errors
for repeated contact. No measurements.
恒温移热偏差变号，32 步/s 的两次事件仍均延迟超过 2 ms。此处包含后向欧拉
与区间平均误差，仅在已知各点单次转换时由接触时长反推事件时刻。不可作为
重复接触误差界，未实测。

## Repeated engagement / 重复接触

```sh
python benchmarks/pad_switching.py
python benchmarks/pad_switching.py --emit 2 | os-physics - --fields thermal_feedback/status,thermal_feedback/replay/contact_events
```

In sliding, network.extra_power_W adds external power per interval
and node (A then B), independent of the friction heat partition.
With closure_m, contact_events lists transitions in mechanical time
order. The A point and interval are zero based. Compression must be
strictly positive. A touch at zero between two positive samples gives
release and engagement at the same time. Within each interval a point
can change state at most once under linear interpolation. For coupled
runs read the replay after checking convergence.

In this second synthetic experiment, drive forward for two seconds with
both heaters on, return for two seconds with heaters off, then repeat.
Convection conductances are 10 and 7 mW/K, and the external heaters
supply 64 mJ in total. At one step/s only six transitions appear.
At 2–16 steps/s there are eight. The first A1 contact spans
1.8701–2.0730 s at 2 steps/s and 1.6067–2.0563 s at 16 steps/s.
Dissipation increases from 0.78590 to 0.86417 mJ at 1 and 16 steps/s.
A converged thermal iteration can miss an entire contact period.
The 4 steps/s case exceeded the original 30 iterations, so this
experiment permits 80. No continuous reference for this repeated cycle.

network.extra_power_W 按区间逐节点输入额外外热功率（先 A 后 B），不受摩擦热
分配影响。压入量模式的 contact_events 按机械时钟排序，A 点与区间均从零计。
仅正压入为接触，两个正样点之间恰到零时会同时报告开离与再接触。线性插值
每点每区间最多一次切换。反馈工况先查收敛状态，再读 replay。
本合成例前进加热两秒，返回断电两秒，重复一轮。对流热导 10 和 7 mW/K，
外热合计 64 mJ。每秒一步虽收敛却漏掉 A1 首段接触，仅见六次切换。每秒
2 至 16 步均见八次，时刻与耗散仍变化。每秒四步时原先 30 次迭代不足，
本例上限增至 80 次。此循环无连续解或实测对照。

### Compare sampling grids / 比较时间网格

```sh
python benchmarks/pad_switching.py --emit 1 --study | os-physics --analysis sliding_refinement - --fields changes,delta_dissipation_J,peak_abs_delta_K
```

In Python call `os_physics.sliding_study.compare(case, subdivisions=2)`.
CLI input wraps the sliding model in a `case` field with optional
`subdivisions` (integer ≥2). Supply closure_m. Each original interval
is divided equally, preserving linear mechanical inputs and piecewise
constant scheduled powers. Both solves start from the original state.
Thermal feedback requires a converged replay on both grids.

Deltas are fine minus coarse. Compare transition labels separately per
point, returning null event shifts for different sequences. Even equal
sequences can miss short excursions on both grids. Compare durations,
dissipation and temperatures at common samples independently. On the
repeated heating example, doubling from one step/s changes A1 contact
duration by +0.382688 s, dissipation by +20.5553 µJ and the largest
absolute temperature difference is 57.168 mK.

输入 case 为压入量模式的滑移模型，subdivisions 为各区间等分数，默认 2。
机械量线性插值，区间外热功率保持不变。两档均独立从初态计算，使用反馈
时须两次都收敛。差值为细减粗，按各点事件类型序列逐个配对，序列不一致
时不返回时差。序列相同仍可能共同漏采。请另查接触时长、耗散和原采样点
温差。上例 A1 接触时长增加 0.382688 s，不能从两档差异推断误差上界。

## Load-dependent heat transfer / 法向力相关的移动热导

```sh
python -c 'import json; c=json.load(open("examples/sliding_coupled.json")); c.update(contact_W_K=[0], contact_W_KN=[.01]); print(json.dumps(c))' | os-physics - --fields history/1/contact_links,thermal/temperature_K
```

Use optional nonnegative contact_W_KN per pad, in W/(K N).
For positive contact force N the path conductance in W/K equals
contact_W_K + N × contact_W_KN. Keep the intercept even when zero.
Opening interrupts both terms. For each interval integrate the product
of conductance and the moving shape on each B node. This retains
the correlation between load and position. Use the actual normal force
including shear coupling on inclined pads, recomputing links on each
thermal replay. Temperature differences are still resolved by the
interval thermal model. Refine the time grid for heat fluxes.

For the synthetic inclined pad during the middle stroke, N drops from
2 to 2/3 N in 4/9 s then stays constant for 5/9 s. Mean conductance
is 9.629630 mW/K, shared as 3.017833, 6.241427 and 0.370370 mW/K.
In a separate frictionless control with N=max(2t−1,0) N and x=t m
over one second, B nodes at 0, 0.75 and 1 m and unit slope with no
intercept, the mean links are 1/144, 5/36 and 5/48 W/K.
Calibrate the force law separately. No real joint data assumed.

每个 A 点可给非负斜率 contact_W_KN，单位 W/(K N)，另给接触热导截距
contact_W_K（可为零）。闭合时热导等于截距加斜率乘法向力，开离时归零。
按轨道节点形函数与瞬时热导乘积积分，保留载荷与位置的相关性。斜垫采用
含剪切耦合的法向力，温度反馈每次重算连接。温差仍按区间热模型求解，
热流须另查时间加密。上例中段平均热导 9.629630 mW/K。斜率为合成假设，
实际接头须独立标定。

## Energy by side / 两侧热量收支

```sh
python -c 'import json; c=json.load(open("examples/sliding_passive.json")); c["network"]["path_energy"]=True; print(json.dumps(c))' | os-physics - --fields thermal_feedback/replay/history/2/contact_J,thermal_feedback/replay/history/2/side_energy
```

With [path energies](thermal.md#path-energies--逐路径热量) and contact_W_K,
contact_J follows each step's contact_links in order, positive A to B.
The side_energy sums are thermal only. Input includes reversible heat
and friction. Net exported energy includes any parallel path between
sides. In the last step A transfers 0.866051 and 0.475443 mJ through
the two moving links and loses another 4.192302 mJ to the environment.
The links still use interval mean conductances.

同时启用路径能量和移动热导时，contact_J 按当步 contact_links 排列，正值
从 A 到 B。side_energy 只计热收支，输入含可逆热及摩擦热，净输出包含两侧间
其他并联路径。末步两条移动路径分别传递 0.866051、0.475443 mJ，A 另向
环境散热 4.192302 mJ。仍使用区间平均热导，合成例无实测。

## Independent coolant volumes / 独立冷却容腔

```sh
python benchmarks/cooled_pads.py
python benchmarks/cooled_pads.py --emit reverse | os-physics - --fields thermal_feedback/status,thermal_feedback/replay/history/0/side_energy/auxiliary
```

Append auxiliary nodes after A and B in the sliding network, including
all capacities, powers and temperatures. Extend each closure gain row
with one column per extra node, zero if mechanically inactive. Auxiliary
nodes receive no direct friction deposition. Connect them through
explicit links or [coolant streams](thermal.md#series-coolant-streams--串联冷却流道).
With moving links and path energy enabled, side_energy.auxiliary
separates their thermal balance from the track.

The synthetic comparison holds pad conductances at 6 mW/K to their
respective 2 mJ/K mixed volumes and reverses the 5 mW/K coolant route.
At 16 steps/s, reversing delays A1 engagement by 153.33 ms, increases
net coolant extraction by 1.13532 mJ and reduces friction by 16.09 µJ.
The A0 release shift (−4.90 ms) is smaller than either route's change
under refinement from 8 to 16 steps/s. Keep its sign unresolved.

|Steps/s 每秒步数|Route 流向|A0 release 开离 s|A1 engagement 接触 s|Coolant 流体移热 mJ|Friction 耗散 µJ|
|---:|---|---:|---:|---:|---:|
|8|A0→A1|0.56730|1.24961|3.3150|130.39|
|8|A1→A0|0.56100|1.42097|4.4623|114.37|
|16|A0→A1|0.55577|1.24329|3.2360|128.74|
|16|A1→A0|0.55087|1.39663|4.3713|112.65|

在滑移热网的 A、B 节点后追加辅助节点，补齐热容、功率、初温和各行热膨胀
增益。辅助节点不直接接收摩擦热，需明确连接。移动热导开启路径能量时，
辅助节点热账单列。合成例每个垫通过 6 mW/K 热导连接独立的 2 mJ/K 混合腔，
改变流体热容流率 5 mW/K 的流向。每秒 16 步时反向使 A1 接触延迟 153.33 ms，
流体净移热增加 1.13532 mJ，耗散减少 16.09 µJ。A0 开离变化小于各自加密差，
方向仍待确认。无实测，未计泵功。

### Continuous routing comparison / 连续流向对照

```sh
python benchmarks/coolant_reference.py
```

Extend the independent contact ODE by two mixed chamber temperatures
and an integrated outlet enthalpy flow. For each fluid rise y in K
use 0.002 dy/dt = 0.006 (pad rise − y) + 0.005 (upstream rise − y).
The first chamber has zero upstream rise. Integrate 0.005 times the
last chamber rise to obtain net coolant energy. Include both chambers
in the total heat check. Explicit DOP853 and implicit Radau use the
same physical equations, independent of the sliding solver. They agree
within 2e−12 absolute plus 1e−10 relative for these SI outputs.

Forward and reverse A0 release at 0.54451527 and 0.54086782 s.
For this continuous model the sign is now resolved. Reverse minus
forward gives −3.64745 ms on A0 release, +139.26398 ms on A1 engagement,
−16.07708 µJ friction and +1.123044 mJ coolant extraction.

|Steps/s 每秒步数|A0 error µs|A1 error µs|Friction error µJ|Coolant error µJ|
|---:|---:|---:|---:|---:|
|2|−11874|42633|−1.543|82.27|
|4|−5582|45754|−0.151|45.40|
|8|−2648|32090|0.058|24.30|
|16|−1256|14070|−0.013|12.28|
|32|−638|5557|−0.041|6.03|

在独立连续接触方程中加入两腔温升和出口净焓流积分，储热含两流体容腔。
显式与隐式积分器求同一物理方程，均独立于滑移求解器。仅就此连续模型，
A0 反向比正向提前开离 3.64745 ms，A1 延迟接触 139.26398 ms。表中为
流向差值（反减正）的采样结果减去连续参照。每秒 32 步时 A0 的偏差仍约占
流向差的 17%，耗散误差非单调。未计材料与流量不确定性，不能直接判断
实物排序。

### Conditional transition times / 转换时刻的条件统计

```sh
python benchmarks/contact_ensemble.py
python benchmarks/contact_ensemble.py --emit forward | os-physics --analysis ensemble - --fields contact_events/1,mean/2
```

For sliding with closure_m, add contact_events to a discrete ensemble
study. Each query specifies a zero-based point, transition (engage or
release) and one-based occurrence. Keep a common time grid. A missing
transition in the observation window gives a null sample time. Probability
sums only draws with the transition. Its mean and population standard
deviation in seconds are conditional on observation, both null if never
seen. Ordinary reading moments still use every draw. Thermal feedback
must converge on every draw. For feedback-dependent scalar readings
use thermal_feedback/replay paths explicitly.

The synthetic two-second study assigns joint weights 0.25, 0.50, 0.25
to (coolant rate mW/K, A1 heater mW) = (8,3), (5,6), (3,8).
At four steps/s A1 engagement is absent in the first draw for both
routes. Forward and reverse conditional means are 1.16106 and 1.29865 s.
This is an assumed distribution on a coarse grid. Absence can also
reflect under-sampling or a transition beyond the window.

滑移压入量模型的 ensemble 可加 contact_events，按零基点号、接触或开离、
第几次（从 1 开始）查询，保持统一时间网格。未观察到时该样本时刻为空。
统计出现概率，并仅在观察到的样本内求条件均值和总体标准差。全部缺失则
两者为空。普通标量读数仍用全部样本。任何反馈未收敛均报告失败。
本合成例三组联合权重中，两种流向首组均未出现 A1 接触，出现概率均为
0.75，条件均值分别 1.16106、1.29865 s。仅两秒观察窗，每秒四步，
可能漏采或窗外接触，权重未经标定。
