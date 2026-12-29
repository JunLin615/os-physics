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
