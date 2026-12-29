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
x fastest and z slowest. Each brick contributes six consecutive positive
tetrahedra around its minimum-to-maximum diagonal. Adjacent bricks share
consistent triangulations. faces holds outward triangles using the right-hand
rule and node_sets holds sorted node IDs. Labels x-, x+, y-, y+, z-, z+
identify the six sides. For assembly use a faces entry as triangles and
a node_sets entry for observe. Recompute nodal conditions by label after
refinement. Check that the selected side still represents the intended fixture.
Choose similar brick lengths where possible and check refinement sensitivity.
The current solid solver uses dense matrices. Keep studies small.

shape 表示三向分块数，size_m 为三向总长度（米），origin_m 为具名右手系下的
最小角点，默认零向量。节点和块均从 0 编号，x 最快、z 最慢。每块沿最小角点至
最大角点的对角线剖分为 6 个正向四面体。faces 保存朝外的三角面，node_sets
保存排序后的边界节点。x- 表示最小 x 面，其余类推。上例对三个最小坐标面分别
约束法向位移，允许均匀自由热膨胀。网格加密后按标签重新选点，复核安装位置。
尽量采用近等边长的块并检查加密误差。当前实体求解使用稠密矩阵，适合小规模验证。
