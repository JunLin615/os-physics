# Closed pipe inventory / 夹气管路液量

Enable both phases.pipe_displacement and phases.tank_displacement
in [a stirred tank network](flow126.md). Supply full-liquid jacket
capacities as before. In a clean directory outside the installed source,
with root pointing to the checkout, run the synthetic two-cell case.
沿用满液名义热容，两个排量开关同时开启。在仓外新目录中运行合成双格例。

~~~sh
export PYTHONPATH="$root/tests" OPENBLAS_NUM_THREADS=1
python -c 'from test_coolant_inventory import *; print(json.dumps(filled()))' > filled.json
os-physics --analysis coolant_waves filled.json > solved.json
python -m unittest test_coolant_inventory test_coolant_displacement test_coolant_waves
~~~

Subtract ΣmRT/p from each cell volume at the mean of its two tank
pressures. Freeze that liquid volume for the carrier heat capacity,
the stirred transport rates |Q|/Vliquid and the jacket step. Q is the
liquid flow. Midpoint and continuous drives use the total pipe mass
divided by area squared as inertance. At each thermal boundary solve
for an extra adiabatic stroke of the tank gas and pipe bubbles. Each
line exchanges displaced liquid through ends[1], even in reverse.
The signed displacement_faces_m3 from cumulative volume changes
carry donor temperatures. Reduce the jacket step if a donor runs dry.

每格按两端罐压均值扣除气泡体积。步内按实际液量算热容、换液率，
平均流惯量由整管两相总质量除以截面积平方得到。热步末联立求解
管泡及罐气绝热变压。通过固定第二口补排液，逐面按供液侧温度传热。
供液不足需减小夹套步。该口选择属于模型假定，反向流时仍不变。

Use the final jacket.temperature_K, tanks and transport.lines for
inventories. Existing mean and thermal budgets end before redistribution
(before_displacement_K). Add phases.return_compression_J and
return_pipe_work_J to pressure_work_J as external work, and entrainment_J
for the kinetic energy carried in minus out. The line's face_mass_kg and
face_momentum_N_s are time-integrated and oriented along pipe order.
At uniform end speed Q/A use the upstream gas meter, carrier flow and
local mass changes including venting to reconstruct the face transfers.
Subtract vent_momentum_N_s from the incoming minus outgoing momentum.
The difference gives advected_momentum_N_s in addition to the frozen
mass mechanical impulse. Momentum outputs require a solved mean flow.

功热分项止于补排液前，末态已更新。另计罐气补排压缩功、管泡补排变压功和
净携入动能。求解平均流时按末速 Q/A 重建各面累计输运动量，按管序定向，
流入减流出再扣排气动量，余量加原机械冲量。稀相表观速度近似，无独立
格间速度、滑移、相变、补排液阻力或入口混合耗散。需细化夹套步。

This dilute superficial-speed closure omits independent cell velocities,
slip, phase change, return resistance and entrance mixing losses.
Refine the jacket step. The 8 ms synthetic case reaches 105074.369 Pa
in tank zero. The test independently integrates two stirred gas cells,
rebuilds vent enthalpy, pump, pressure and entrainment work and compares
initial and final stores within 1e−9 J. No measurements. 合成末压约
105074 Pa，另积分两格气焓，独立复核首末储能和外功，未做实测。
