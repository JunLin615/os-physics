# Steady force and heat feedback / 接触力与传热反馈

Run `os-physics examples/joint.json --fields thermal,mismatch_K`.
Combine one steady nodal [network](thermal.md), one [contact](contact.md)
load step and [section pairs](monitor.md). Each interfaces row gives
[contact index, thermal node i, thermal node j, background W/K, slope W/(K N)].
Conductance in parallel with existing links equals background plus slope
times compressive force. The source must identify the assumed law. Use
independent calibration within its applicable range for real designs.

Starting at reference_K, solve contact, update conductance and solve thermal
balance. Relax temperature towards the new equilibrium. trace records each
unrelaxed mismatch. The mechanical and thermal temperatures agree within
tolerance_K when returned. This procedure needs an anchored thermal network
even for the first contact state. Check convergence against relaxation and
tolerance. It does not trace changes in friction history, heating by slip,
or multiple solution branches. An unresolved iteration raises an error.

In the synthetic example the axial stiffness and stop are both 1 MN/m.
A 2 µm/K free extension gives 1 N/K compression in series. For rise d in K
the watt balance is d (1 + d) = 6, so d = 2 and the stop carries 2 N.
A 20 µm gap leaves only background cooling and d = 6.

每行接口依次为接触编号、两热节点、基础热导 W/K、热导斜率 W/(K N)。
热导等于基础值加斜率乘压紧力，与其他热连接并联。自参考温度起，依次计算
接触和热平衡，松弛更新温度直至未松弛的最大温差满足容差。初始状态也需
有效散热路径。仅限单步稳态，未追踪摩擦历史、滑动生热或多解。合成算例
串联等效压紧力为每升温 1 K 增加 1 N，6 W 对应温升 2 K。间隙增至
20 µm 后无接触，温升 6 K。工程应用需另行标定热导与压紧力关系。
