# Fixed beam along +x / 固定光束沿 +x

The example models a vertical support and a horizontal sensor rail in one
right-handed bench frame. Each frame member gets [low node, high node, depth m]
from sections. Order follows local +y, so the left side of an upward member
is high. Mean temperature relative to reference_K drives extension and the
difference divided by depth drives bending. Section temperatures are uniform
along each member. The rail is held at reference temperature in both studies.
The lumped side capacities scale with height and conductances to the bench
scale inversely. These are assumed effective parameters, independent of the
elastic material. No contact calibration, optical propagation or inertia.

The first-order indicated angle is minus the difference in detector y motion
divided by nominal spacing. Internal relative y removes the datum rotation.
Do not add that rotation to the total indication again. Coordinates in metres
must uniquely locate each detector and datum within tolerance_m. Reapply
`os_physics.monitor.locate(nodes_m, point_m, tolerance_m)` before assigning
indexed loads and supports on rebuilt geometry. Check member orientations too.

Use the README command. For the synthetic 1 W asymmetric input, the 20 mm
and 100 mm mounts give steady 167 and 2500 µrad. The first samples remaining
within 10 µrad of independent steady solutions through 20 s are 1 and 14.5 s
at 0.25 s steps. Null means unresolved. Refine the time grid before decisions.
The differential temperature follows C dD/dt + (G_bench + 2 G_cross) D = 1 W.
Use opposing temperature probes, an independent tilt reference and differential
detector motion to check this hypothesis.

竖直支承和水平感光面导轨共用右手实验台坐标。每根杆按局部 +y 排列
[低侧热节点, 高侧热节点, 间距 m]，平均温升决定伸长，温差除以间距决定弯曲。
导轨保持参考温度。有效热容与高度成正比，向实验台导热的热导与高度成反比。
小角度读数为两感光面 y 位移差的负值除以标称间距，已含基准转动。
几何更新后用 locate 重新定位支承和载荷，检查杆方向。合成算例在 0.25 s
步长下，直装和接杆分别从 1 s 和 14.5 s 起到记录结束均距稳态不超过 10 µrad。
请细化步长并核对两侧温度、基准倾角和感光面相对位移。未标定接触条件，
未模拟光传播或惯性，不能据此推断实际产品优劣。

## Sensitivity / 参数敏感性

```sh
python -m os_physics.study examples/monitor_post.json studies/mount.json
```

For any case, `os_physics.study.compare(base, variants, metrics)` copies the
base for each named variant. Replace existing fields via slash-separated keys
and zero-based list indices. Select scalar outputs by the same syntax. Retain
both inputs with the result. Each delta subtracts the reference. Null denotes
an unresolved reading. At 0.1 and 0.4 W/K per bench link the steady readings
are 3.33 and 1.67 mrad. The weak interface fails to reach the 10 µrad band
within the 20 s window. Symmetric heating cancels differential motion here.
For pulses omit settling_limit_rad since the driver needs a constant target.

每个命名工况从基准独立复制，路径用斜线分隔键和从零开始的索引，仅替换
已有字段。输出标量的差值以基准为零，未确定读数保留 null。实验台两侧热导
各改为 0.1 或 0.4 W/K 时，稳态分别为 3.33 或 1.67 mrad。弱导热工况在
20 s 内尚未进入容差范围。脉冲加热请省略稳态判据。保留两个输入文件以复算。

## Continuous reference / 连续时间对照

After installation run `python benchmarks/settling.py`. For these symmetric
networks the indication approaches its final value with time constant
τ = C/(G_bench + 2 G_cross). The 10 µrad crossing is
τ log(|steady_rad|/1e-5). Compare the first sampled time inside the band.

| Mount | Continuous s | Backward Euler 0.25 s | Backward Euler 0.015625 s | Exponential 0.25 s |
| --- | ---: | ---: | ---: | ---: |
| Direct | 0.46890 | 1.0 | 0.50 | 0.50 |
| Post | 13.80365 | 14.5 | 13.859375 | 14.0 |

The default coarse step overestimates direct settling by more than a factor
of two. Set network.integrator to exponential for small linear models.
The exponential method removes time integration bias here, while finite
sampling still delays detection. The synthetic ranking survives refinement.

连续解的时间常数等于单侧热容除以单侧对实验台热导与两倍横向热导之和。
默认粗步长对直装的稳定时间高估一倍以上。小型线性模型可选 exponential，
在采样时刻恢复解析读数。采样间隔仍影响首次达标时间。本例排序未随加密改变。
