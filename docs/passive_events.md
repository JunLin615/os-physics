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
