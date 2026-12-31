# Replace a P1 solid / 替换一次四面体实体

From the checkout after installation, run this synthetic two-material example.
安装后在检出目录运行合成双材料板。

```python
import json
from os_physics import rebuild_p1
with open("studies/rebuild_p1.json") as f:
    r = rebuild_p1.solve(**json.load(f))
print(r["before_J"], r["after_J"], r["patches"])
```

Give each mesh in the common frame with nodes_m, zero-based tetrahedra,
one cell_regions material label per element and faces mapping names to
local triangles. Use conforming, non-overlapping partitions. The checks
cover incidence and per-element intersection volumes in both directions
within each material, plus two-way area on each labelled exterior trace.
Only supplied patches are checked. Facets are treated as coplanar within
1e−10 of the old triangle's coordinate span. Inspect scaled geometry
before interpreting tiny cuts (#2576). This is a registration check for
unchanged domains. A different material assignment needs a new model.

Use a constant volumetric heat capacity per material. Temperatures
are transferred with the cell-mean correction and vertex assembly of
_remap.project. Compare intersection_J with assembled_J by target cell.
The heat balance applies to the total, before prescribed temperatures
are restored. Nodal displacements interpolate the original continuous P1
solution and need re-equilibration. On this plate with two 1 cm³ halves,
a 0–10 K linear rise along y gives (1+2) × 5 = 15 J, and the imposed
linear z displacement reaches 1 µm. The y grids have two and three cells.

两网格在同一坐标系，节点坐标用米，单元和面均按局部节点从零编号。
每个四面体用 cell_regions 指材料，各材料给常体积热容。调用者保证
剖分相容、不重叠。程序核对邻接、按材料逐单元双向交体积和所给外面
标签的双向面积。共面容差为旧三角坐标跨度的 1e−10，极小切片仍有
求交误差。只允许同域换网。按单元均值修正并在节点组装，逐新单元
比较 intersection_J 和 assembled_J。总热量按恢复恒温前计算。
位移按旧一次场插值，仍须重求平衡。双材料板各半体积 1 cm³，
沿 y 从 0 到 10 K 线性温升，二格换三格，储热 15 J，z 位移最大 1 µm。

## Replace one or more moving bodies / 替换一个或多个移动体

```python
from os_physics import examples, layer_contact, mesh
seed = examples.load("analysis/wear_study")["seed"]
seed.update(wear_m3_J=dict(upper=0., lower=0.))
cap = mesh.solve([3,1,1], [.04,.04,.002], seed["frame"], [0.,0.,.004+.0005])
cap["cell_regions"] = ["ceramic"] * len(cap["tetrahedra"])
continuation = dict(times_s=[0,1], stages=seed["stages"], meshes={"cap":cap})
s = layer_contact.wear_study(seed=seed, continuation=continuation)["stages"][0]
print(s["case"]["metadata"]["rebuild"]["cap"]["difference_J"])
print(s["summary"][0]["seats"][1]["force_N"])
```

Give meshes to worn_path in the saved placement after recession and
before further travel. Keep every face label (hole faces use 0/x+, 0/all,
etc.). Other bodies retain their meshes. Each stack layer still has one
material. Use named heaters instead of persistent nodal power. Use the
new triangle order for any face weights. Fixed axes, thermal fixtures,
foundations, moves, loads and contact traces rebuild on the new numbering.
Check restart_adjustment_J for the net thermal change after restoring
fixed temperatures. See [wear](wear.md) for shear projection, optional
off-seat memory and limits. This single restart freezes wear. The example
isolates remeshing with zero wear, retaining −32 N shear.

worn_path 的 meshes 在退移后、追加行程前的保存位置给出，沿用全部面标签
（孔面如 0/x+ 和 0/all），未指定的体保留原网格。每层仍限单材料。
用具名分步加热代替常驻节点功率，权重须按新三角次序。按新编号重建
固定自由度、恒温、弹簧、平移、力与接触面。恢复恒温后的总储热变化见
restart_adjustment_J。剪力投影、可选离场记忆及限制见[磨损](wear.md)。
限一次续算、冻结磨损。例中磨损系数置零单独核对换网，保留 −32 N 剪力。
