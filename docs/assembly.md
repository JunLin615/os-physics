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
Depth-dependent absorption is lost on projection. The mechanical response is quasi-static without feedback.

算例与 Photonics 约定同一右手 bench 坐标、米制点位置及积分瓦数。投影漏点时
终止。四面体按材料索引指定恒定导热率，给定节点恒温，未加载边界绝热。
热流向量单位 W/m²，散热为正，平衡差为散热减声明的总功率。节点温度减参考
温度后单向传入静力学，观察节点等权拟合位姿。直角四面体三支热导均为
1/60 W/K，1 W 经节点 3 散出。仅用于合成接口校验，点热源和点散热存在奇异性，
请用分布面载并检查网格收敛。表面投影丢失深度信息，机械响应按准静态处理，未考虑反馈。

## Heater pulse · 脉冲加热

```sh
os-physics examples/assembly-pulse.json --fields history_K,intervals,pose_history
```

For transient conduction supply strictly increasing times_s starting at 0,
positive initial_K per node matching fixed_K, and volumetric capacity_J_m3K
per material. Each linear tetrahedron contributes one quarter of its total
heat capacity to each vertex. An insulated body can use an empty fixed_K.
Optional power_scale multiplies the same projected spatial pattern by a
nonnegative factor per interval, default 1. Include all switching times.
projection remains the unscaled reference. Implicit Euler takes one step per
interval. history_K includes time zero. Top-level fields describe the final
state and balance_W is extraction plus storage rate minus declared scaled
power. Each intervals row records input_J minus sink_J and stored_J as
imbalance_J, with endpoint extraction and the maximum free-node residual_W.
For selected time indices in pose_indices, pose_history reports quasi-static
fits relative to the same original geometry. Inertia and thermal feedback
are omitted. The mechanical time scale should be short compared with heating.

The synthetic example fixes node 0 at 300 K. Its three branches each have
a time constant of 10 ms. For a 1 W pulse of that duration, node 1 receives
0.75 W and the thermostat directly absorbs 0.25 W. One implicit step predicts
a 22.5 K rise, versus the continuous 45(1−exp(−1)) ≈ 28.45 K. The coarse
example deliberately exposes time error despite near-zero energy imbalance.
At 80 equal steps the discrepancy is below 0.11 K. Refine the mesh separately.

瞬态四节点单元将体积热容 capacity_J_m3K 乘单元体积后均分到各顶点。times_s
从零递增，逐节点初温 initial_K 须与恒温约束一致，绝热体可用空 fixed_K。
power_scale 逐时段缩放同一空间功率分布，默认 1。请显式加入开关时刻。每段
后向欧拉一步，history_K 含初值。projection 保留未缩放分布，末态 balance_W
为散热加储热率减输入功率。intervals 中 imbalance_J 为输入减散热与储能变化。
pose_indices 选择时刻编号，pose_history 相对初始几何进行准静态拟合，忽略惯性
与热反馈，适用于机械响应明显快于温变的场景。

合成例节点 0 恒温，节点 1 的时间常数为 10 ms。加热一个时间常数时，单步温升
22.5 K，连续解约 28.45 K。即使能量守恒，时间误差仍明显。改为 80 步后误差小于
0.11 K，还应单独检查网格加密误差。

## Nonmatching thermal interfaces · 非匹配网格热界面

```sh
python benchmarks/interface.py | os-physics - --fields thermal_interfaces,balance_W,temperature_K/0
python -m unittest discover -s tests -p test_interface.py
```

Place all bodies in one structure with independent node numbers. For
each thermal_interfaces entry give a and b (lists of exterior triangles
in global node numbers, both wound outward) and positive h_W_m2K.
Patches must coincide, be planar and have complete [overlap](overlap.md).
The optional per-interface tolerance_m bounds distance to the reference
plane, default 1e−10 m. An exterior face may belong to only one interface.
Mechanics still needs independent constraints on every body. This interface
models a constant thermal path with no mechanical tie or pressure feedback.

Each overlap quadrature sample gives a row B of side A shape functions
and negative side B functions. Add Bᵀ h w B to conduction for area weight
w. A common temperature gives zero exchange. At the final state heat_W
is positive A to B and max_jump_K is the largest absolute difference
at quadrature samples. intervals.interface_J records internal transfers
in input order using the backward Euler endpoint. These cancel from the
external energy ledger. Inspect plane and coverage errors separately.

The synthetic example joins a 2 × 2 grid to a 3 × 3 grid. Each slab
has thickness 0.01 m, area 0.0001 m² and conductivity 10 W/(m K).
With h = 1000 W/(m² K), all three resistances are 10 K/W. From a
1 W source to the 300 K sink, expect 330, 320, 310 and 300 K in order.
The transient test separately balances input, source-body storage and
interface exchange. No interface heat capacity or measured properties.

在一个结构中为不同实体独立编号。thermal_interfaces 逐项给两侧外向三角形
列表 a、b 和单位面积热导 h_W_m2K。要求共面、完全覆盖，面不可重复。用
重叠区积分组装两侧温差的热导矩阵。热流由 a 到 b 为正，max_jump_K 为积分点
最大绝对温差。瞬态每步 interface_J 按输入次序列内部交换能量，不能重复
计作外部散热。机械约束仍须各自给定，无机械绑定、压强反馈或界面储热。
算例两侧采用 2×2 和 3×3 网格，三段热阻各为 10 K/W，1 W 时依次为
330、320、310、300 K。数据为合成，另核对瞬态热源侧储能和界面传热。
