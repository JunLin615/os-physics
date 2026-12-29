# Absorbed power to surface motion / 从吸收功率到表面运动

```sh
os-physics --fields temperature_K,balance_W,projection examples/assembly.json
```

Use a [solid](solid.md) structure without delta_K. Provide exterior triangles
and [integrated point power](transfer.md) in the same bench frame. The example
uses the [shared synthetic coordinates](https://github.com/JunLin615/os-photonics/issues/7).
A miss aborts the solve. Inspect coverage separately with transfer.
Each material has one positive constant conductivity_W_mK. fixed_K imposes
nodal temperatures. The rest of the boundary is insulated except for applied
power. The linear tetrahedron conduction matrix integrates conductivity times
shape-gradient dot products over volume. flux_W_m2 is the cell heat flux vector.
Positive sink_W means heat removed. balance_W is extraction minus declared input.
Temperature minus reference_K drives the static solve. observe selects node
indices for an equal-weight [pose fit](transfer.md).

One right tetrahedron with 1 mm legs reduces to three branches of 1/60 W/K.
One watt exits at node 3. Node 0 rises 60 K and node 1 another 45 K. The
1.125 µm x growth follows from mean rise of 56.25 K. This tests bookkeeping
and interpolation. Point loads and point sinks in a continuum give singular
fields. Use distributed patches and mesh refinement for physical predictions.
Depth-dependent absorption is lost on projection. No feedback or time dynamics.

算例与 Photonics 约定同一右手 bench 坐标、米制点位置及积分瓦数。投影漏点时
终止。四面体按材料索引指定恒定导热率，给定节点恒温，未加载边界绝热。
热流向量单位 W/m²，散热为正，平衡差为散热减声明的总功率。节点温度减参考
温度后单向传入静力学，观察节点等权拟合位姿。直角四面体三支热导均为
1/60 W/K，1 W 经节点 3 散出。仅用于合成接口校验，点热源和点散热存在奇异性，
请用分布面载并检查网格收敛。表面投影丢失深度信息，未考虑反馈与瞬态。
