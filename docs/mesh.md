# Cuboid tetrahedra · 长方体四面体网格

Run `os-physics examples/mesh.json --fields frame,node_sets,faces`.
For a synthetic uniform expansion, constrain the normal motion of each
minimum face. This permits strain while removing rigid modes.

```python
from os_physics import solve
m = solve(dict(kind="mesh", shape=[2, 1, 1], size_m=[.04, .02, .01], frame="bench"))
solid = {k: m[k] for k in ("frame", "nodes_m", "tetrahedra")}
fixed = [3*i+j for j, axis in enumerate("xyz") for i in m["node_sets"][axis+"-"]]
r = solve(dict(kind="solid", **solid, fixed=fixed,
               materials=[dict(E_Pa=7e10, nu=.25, alpha_per_K=2e-5)],
               material_ids=[0]*len(m["tetrahedra"]), delta_K=[10]*len(m["nodes_m"])))
print(r["displacement_m"][-1])  # [8e-6, 4e-6, 2e-6] m, within roundoff
```

shape counts bricks per axis. size_m gives total side lengths in metres.
origin_m defaults to the zero vector at the minimum corner of a named
right-handed Cartesian frame. Node IDs and brick IDs start at zero,
x fastest and z slowest. By default each brick contributes six consecutive positive
tetrahedra around its minimum-to-maximum diagonal. Adjacent bricks share
consistent triangulations. faces holds outward triangles using the right-hand
rule and node_sets holds sorted node IDs. Labels x-, x+, y-, y+, z-, z+
identify the six sides. For assembly use a faces entry as triangles and
a node_sets entry for observe. Recompute nodal conditions by label after
refinement. Check that the selected side still represents the intended fixture.
Choose similar brick lengths where possible and check refinement sensitivity.
Static solids use sparse factorization. Check fill and memory as grids grow.

shape 表示三向分块数，size_m 为三向总长度（米），origin_m 为具名右手系下的
最小角点，默认零向量。节点和块均从 0 编号，x 最快、z 最慢。默认每块沿最小角点至
最大角点的对角线剖分为 6 个正向四面体。faces 保存朝外的三角面，node_sets
保存排序后的边界节点。x- 表示最小 x 面，其余类推。上例对三个最小坐标面分别
约束法向位移，允许均匀自由热膨胀。网格加密后按标签重新选点，复核安装位置。
尽量采用近等边长的块并检查加密误差。实体静力求解采用稀疏分解，加密时需检查填充和内存用量。

## Symmetry planes · 镜面对称剖分

Optional mirror_axes is a string of distinct axis letters, for example
"z" or "xy". Use even brick counts on those axes. Bricks in each upper
half reverse the corresponding local diagonal component. Triangle
connectivity changes on affected exterior faces too. Regenerate the face
lists for applied loads and contact. Node coordinates and numbering stay
fixed. Neighboring bricks agree on tangential flips, preserving conformity.
Use this option to match reflection planes of a geometry or diagnose
orientation bias. It applies no kinematic constraints. Empty string
preserves the original diagonal. Check [plate study](spatial_budget.md)
for residual sensitivity to the displacement basis.

可选 mirror_axes 如 "z" 或 "xy"，指定轴的砖格数须为偶数。各轴上半区
反转相应局部对角线分量，相邻格在共面切向保持一致。节点位置与编号不变，
外表面三角形可能改变，载荷和接触需使用新面表。此选项仅改变剖分，不施加
位移约束。空字符串保留原剖分。宜用独立对称工况检查，仍需核对单元阶次。

## Annular spacers · 环形隔圈

```sh
os-physics examples/annulus.json --fields node_sets,volume_m3,circular_volume_m3
python benchmarks/spacer.py
python benchmarks/spacer.py --emit 2 12 | os-physics - --fields metadata/volume_ratio,balance_W
```

Use kind annulus for a full hollow cylinder about +z. origin_m is the
bottom center. shape counts radial, angular (at least three), then axial
intervals, with radius the fastest node index. start_rad locates the first
ray from +x toward +y. The final sector connects to the initial nodes.
Use inner, outer, z- and z+ in faces and node_sets. Radii describe vertices.
Straight facets approximate both walls. volume_m3 uses actual tetrahedra,
circular_volume_m3 the ideal dimensions. Check angular and radial resolution
separately. No curved elements or automatic adaptation.

For the synthetic 10 to 20 mm spacer, height 5 mm, k = 10 W/(m K), insulated
ends and 310/300 K walls, the cylindrical reference 2πkhΔT/log(ro/ri)
gives 4.532360 W. Cold-end power at (radial, angular) counts (2,12),
(8,12), (2,48), (8,48) is 4.688966, 4.642070, 4.587907, 4.542016 W.
Energy balance alone cannot assess geometry or temperature error.

annulus 绕 +z 生成整周空心圆柱，origin_m 是底面中心。shape 依次为径向、
周向（至少三段）、轴向分段，径向编号最快。start_rad 从 +x 朝 +y 计弧度，
末段连接首段节点。faces 和 node_sets 用 inner、outer、z-、z+。半径指顶点，
内外壁均为平面片。volume_m3 是实体离散体积，circular_volume_m3 是理想体积。
上例内外径向坐标 10、20 mm，厚 5 mm，端面绝热，壁温 310、300 K，导热率
10 W/(m K)，圆柱解析热流 4.532360 W。上列四组冷端热流分别检查径向和周向
误差。热平衡不能代替几何与温度误差检验。
