# Distributed contact and heat flow / 三维面接触和传热

```sh
os-physics examples/surface_contact.json --fields normal,history/1/pressure_Pa,history/1/heat_out_W
python -m unittest discover -s tests -p test_surface_contact.py
OPENBLAS_NUM_THREADS=1 python benchmarks/surface_contact.py
```

Pass the [case](../examples/surface_contact.json) to `os_physics.solve`.
Use one first-order [solid](solid.md) in a named xyz frame (SI), with each
body restrained even when separated. Each patch lists exterior triangles
`faces`. Inward normals come from the opposite tetrahedral vertex. A triangle
can appear only once. For two deformable bodies in the same mesh give
`other`, triangles in corresponding vertex order with separate node indices,
identical coordinates and opposite inward normals. Otherwise the support
is rigid. Use `gap_m` to represent a small initial clearance.

Each step adds absolute nodal xyz `loads_N` to persistent structure loads
and sets absolute xyz `support_m` translations per patch (zero for paired
faces). Omitted arrays mean zero. All results follow patch, face and vertex
order, three samples per triangle, each with `weight_m2` equal to area/3.
A shared vertex contributes separately to each incident face, including
different normals. Sum `force_N` to obtain force on the first surface.
The opposite face receives the negative. Free entries of structure reactions
are equilibrium residuals after subtracting contact forces.

For relative translation u of first minus second, inward unit n, tangent
d = u − (u·n)n, stiffnesses kn_Pa_m and kt_Pa_m, compute

- p = max(0, preload_Pa − kn (gap_m + u·n)), with zero default preload and gap.
- Project kt (anchor − d) onto the tangent disk of radius mu p to give shear s.
- Force = weight (p n + s). On slip commit anchor = d + s/kt, on opening
  anchor = d, otherwise retain it. Initial anchors are zero.

Sparse Newton with backtracking uses the sliding tangent including variations
in pressure and direction. Each step reports Newton counts per coupling pass
in `iterations`. Only a converged step commits friction. The optional
`thermal` replaces prescribed delta_K. Supply positive per-material
conductivity_W_mK, reference_K, fixed_K (node to kelvin), and signed
nodal_power_W on every node. Patch conductance equals area weight times
(background_W_m2K + slope_W_KN × p), both coefficients defaulting to zero.
Background persists across a gap. Positive heat_out_W leaves the first side
for the paired vertex or rigid bath_K. Internal exchanges cancel in balance_W,
which sums fixed-node extraction and bath flow minus supplied power.
Every thermal component needs a heat path on each pass. Starting at reference_K
and continuing from the prior step, relax towards steady conduction until
the last unrelaxed maximum temperature difference in mismatch_K is within
tolerance_K. Mechanical temperatures differ from reported thermal temperatures
by at most this tolerance.

Small displacements, constant reference normals, matching meshes and
quasi-static steps only. No finite sliding, impact, frictional heat or
transient heat storage. Refine near transitions and test interface laws,
relaxation and tolerances. Unresolved iterations raise errors. Stiff penalties
can ill-condition the solve. All values below are synthetic.

## Checks / 对照

A 10 mm cube (E = 1 GPa, ν = 0) and the platen each have normal stiffness
10⁷ N/m. A 2 µm closure gives 10 N in series and 100 kPa. The cube and
contact each contribute 10 K/W so a 20 K difference gives 1 W and a
310 K interface. Sliding 6 µm in y and 8 µm in z redistributes pressure.
Opening eliminates the contact heat path. Separate tests cover two cubes
in series, orthogonal supports and a uniform expansion case where the
temperature rise d satisfies d(d+1) = 6.

| bricks per axis / 每轴划分 | slide increments / 滑移步 | heat / W | peak / kPa |
|---:|---:|---:|---:|
| 1 | 8 | 0.998133 | 111.58 |
| 2 | 8 | 0.996094 | 129.40 |
| 4 | 8 | 0.993889 | 153.95 |
| 6 | 8 | 0.993021 | 165.76 |
| 4 | 1 | 0.993889 | 153.95 |
| 4 | 16 | 0.993889 | 153.95 |

The 4→6 heat change is below 0.1%, while peak pressure changes by about
7.7%. With 4 bricks per axis, 1→16 slide increments change y force from
1.80262 to 1.80188 N. Peak pressure remains mesh sensitive. Neither energy
balance nor load refinement establishes local pressure accuracy.

## 中文

使用一阶四面体实体，各体在分离时也须独立约束。每个接触区的 faces 为外表面
三角形，内法向由对顶点确定，不依赖绕序。一个面只能用一次。默认对侧为刚性
支承。双变形体应放在同一网格，other 按面和顶点顺序列出对侧三角形，两侧
节点编号不同、坐标完全一致、内法向相反。初始间隙 gap_m 单列。

每步 loads_N 为叠加在实体常驻载荷上的绝对节点力，support_m 为各支承的
绝对平移，双体配对处须填零。两者按统一坐标系 xyz 给出，省略为零。
按接触区、面、顶点顺序输出，每点面积权重为面面积的三分之一。相邻面的
公共顶点分别积分，可处理不同法向。force_N 是第一侧受力，对侧反向。
法向压强 p 按上式计算，预紧压强和间隙默认零，刚度单位 Pa/m。切向试应力
投影到半径 μp 的圆盘。滑移后更新锚点，分离时重置为当前相对切向位移，
粘着时保留。锚点从零起，整步收敛后才提交。iterations 按耦合轮次列出
带回溯的牛顿迭代次数。自由分量反力为计入接触后的力平衡残差。

可选 thermal 取代 delta_K，给出各材料导热率、参考温度、恒温节点和各节点
净输入瓦数。热导等于面积权重乘以基础系数加压强斜率项的和，基础项在分离时
仍保留。heat_out_W 正值表示由第一侧流向配对节点或刚性恒温支承 bath_K。
balance_W 为恒温节点及支承散热减输入，内部交换抵消。每轮都须有有效散热路径。
由参考温度起，后续步沿用上步温度，松弛迭代至未松弛的最大温差满足 tolerance_K，
力学所用温度与输出温度之差在该容差内。迭代不收敛时报错。

合成例中实体与界面等刚度串联，压入 2 µm 后为 10 N、100 kPa，热阻各为
10 K/W，温差 20 K 对应 1 W 和界面 310 K。滑移后上表显示每轴划分 4→6 时
总热流变化低于 0.1%，峰值压强仍变化约 7.7%。网格为 4 时滑移步数 1→16，
y 向力由 1.80262 变为 1.80188 N。峰值尚未证实收敛。仅限匹配网格、固定法向、
小位移准静态过程，未含大滑移、冲击、摩擦生热及瞬态储热。开闭附近需加密载荷步，
检查刚度、热导、松弛及容差敏感性，过高罚刚度可能造成病态。无实测标定。

### Heat sequences · 逐步热载荷

When thermal is present each step may include extra_power_W, one signed
wattage per node added to the thermal baseline for that step alone. input_W
reports their combined sum. The contact anchors persist through a sequence
such as cold preload, steady illumination and cooling. Each step reaches
steady thermal balance. No elapsed time or heat capacity is implied.
In the example, repeating the compression three times and adding [0,0.25]
repeated four times on step two gives 1, 1.5 and 1 W of bath heat flow.
See test_heat_sequence in tests/test_surface_contact.py.

给定 thermal 时，各步可用 extra_power_W 在基础热源上叠加逐节点瓦数，省略为零，
仅当步生效。input_W 记录当步合计输入。可连续模拟预紧、受热、冷却，保留摩擦
历史。各步均为稳态，无时间或热容含义。算例重复压紧三次，中间一步在右侧四个
节点各加 0.25 W，支承散热依次为 1、1.5、1 W。
