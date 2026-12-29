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

## Steady solid stop and bath / 稳态实体限位与热浴

```sh
python benchmarks/stop_bath.py | os-physics --analysis stop_bath - --fields compression_N,heat_W,mismatch_N
python benchmarks/stop_bath.py --hot 1 100 | os-physics --analysis stop_bath - --fields compression_N,trace
```

Provide a steady thermal parts model, an exterior unilateral stop
anchor, law source, bath_K, background_W_m2K, slope_W_m2K_N and a
nonnegative force interval bracket_N. The trial bath coefficient
is uniform across that entire patch, background plus slope times total
compression. A zero coefficient omits this bath. Other cooling paths
must then keep the steady model well posed. The solver uses a bracketed
scalar root and verifies the final force mismatch against tolerance_N
(default 1e−7 N). The result includes the converged parts calculation,
the applied coefficient and trial history. Heat leaving is positive.
This is a hypothesized lumped law without local pressure mapping.

With one end at 310 K and a 300 K bath the synthetic bar settles at
81.692 N, 305.395 K at the stop and 0.23025 W removed. With the hot
330 K bath example, set the bracket to 0 1, 1 100 or 100 1000 N.
The three equilibria give 0, 4.9172 and 671.498 N respectively.
For compression F the end rise is (5000+300F)/(500+10F) K.
Apply the series compliance to 0.12 µm/K times the sum of end rises
minus the 2.6 µm gap. The quadratic displacement basis represents
the exact axial solution. A single axial P1 cell predicts partial
contact at 4.8052 N on the middle branch. Opposite endpoint signs
can isolate one solution, same signs cannot exclude a pair. No
uniqueness or dynamic stability is inferred.

输入稳态热装配、单边限位锚点、热浴温度、系数来源及压力合力区间。整片
换热系数取背景加斜率乘总压力，系数为零时移除此热浴，仍需其他散热路径。
按括区间求根并复核力残差，输出完整装配与试算记录，热流向外为正。假设
整片均匀换热，未逐点联立压力场。冷浴例得 81.692 N、305.395 K、散热
0.23025 W。热浴例分别用上述三个区间得 0、4.9172、671.498 N。二阶可
表示解析轴向位移，单格一阶却在中间解给出部分接触与 4.8052 N。端点
同号不能排除其间有两解，未判定唯一性或动态稳定性。
