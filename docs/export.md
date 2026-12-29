# Export tetrahedral fields / 导出四面体场

From an installed checkout, use fresh destination paths. Existing files are
protected from replacement.

```sh
python -m os_physics.export examples/solid.json solid.vtk
python -m os_physics.export examples/assembly.json display.vtk --display-scale 100
python -m unittest discover -s tests -p test_export.py
```

```python
import json
from pathlib import Path
from os_physics import solve
from os_physics.export import write_vtk

case = json.loads(Path("examples/assembly.json").read_text())
result = solve(case)
write_vtk("physical.vtk", case, result, display_scale=1)
```

Omit the result argument to compute it. When supplying a result, preserve
its original case, node and cell ordering. The exporter checks frame and
geometry consistency. It cannot detect every mismatched load or material.

The file is an ASCII legacy VTK unstructured grid with type 10 tetrahedra.
Coordinates in POINTS equal reference plus display_scale times displacement.
Zero (default) shows the input mesh and one shows physical deformation.
Other scales are for inspection only. Excessive scaling can invert cells.
Avoid applying a second warp to displaced geometry. All point and cell
fields keep physical values at every scale.

- Point vectors reference_m, displacement_m and deformed_m give reference
  coordinates, physical displacement and physical coordinates in metres.
- A solid with prescribed temperature changes exports delta_K. An assembly
  includes absolute temperature_K and nodal_power_W.
- Cells contain material_id (zero based) and the symmetric stress_Pa tensor
  in global axes, tension positive. Assembly cells also have flux_W_m2.
- Global FIELD metadata_utf8 contains decimal byte values of UTF-8 JSON
  recording frame, scale, kind and case metadata. Assembly includes absorption
  source and reference_K. Keep the original case with the VTK file. Some
  readers drop global fields, including meshio 5.3.5 in our readback check.

The exporter uses NumPy and buffers a full file in memory. The tests run a
further independent readback when meshio is installed in the test environment.

## 中文

运行上方命令或调用 Python 接口，目标文件必须为新路径。省略求解结果时自动计算。
自行提供结果须保留对应工况和节点、单元顺序，导出器只核对坐标系和几何一致性，
不能识别所有载荷或材料错配。

输出 ASCII 传统 VTK 非结构四面体网格。显示坐标为参考坐标加显示倍率乘真实位移。
默认零显示原网格，倍率一为真实变形，其他倍率仅用于观察。过度放大会使单元翻转，
请勿在已变形几何上再次叠加位移。节点向量 reference_m、displacement_m、
deformed_m 分别记录原坐标、真实位移和真实变形坐标，均以米计，不随显示倍率变化。
实体按输入记录温升 delta_K。装配体记录绝对温度 temperature_K 和节点功率
nodal_power_W。单元记录从零开始的材料编号和全局对称应力张量（Pa，拉为正），
装配体另含热流密度（W/m²）。

全局 metadata_utf8 存放 UTF-8 JSON 字节，包含坐标系、倍率、模型类型和工况元数据。
装配体还保留吸收来源和参考温度。请保留工况原件，部分读取器会丢弃全局字段，
本次 meshio 5.3.5 复读观察到该限制。导出过程在内存中缓存整个文件。
