# Reuse a physical selection across meshes / 跨网格复用物理选择

```sh
os-physics --example mesh_project > bar.json
os-physics bar.json --fields layers/fine/audit,layers/fine/fields/temperature_K
```

Use a fresh file. The synthetic insulated bar has area 0.0001 m², length
0.02 m and conductivity 10 W/(m K). A 1 W surface input gives a 20 K
rise from the 300 K clamp. Delete thermal and set pressure_Pa to
{"heater":100000} for axial compression only. With order 2 and zero
Poisson ratio the end moves −2 µm. Use the returned layers/fine/case as
a standalone model or a workflow case path, with all resolved indices.

Each layer accepts either a [Gmsh](mesh.md) read input with explicit
length_m and frame, or frame, nodes_m, tetrahedra, cell_regions and faces
in SI. Native indices start at zero. Use positively oriented tetrahedra
and unique exterior triangles. Orientations of surface triangles are
resolved from adjacent cells. Optional expected uses Gmsh patch checks.
Map all local volume and surface names one to one to physical IDs through
regions and selections respectively. Assign a material to each region.
All layers use the same materials and [named thermal inputs](parts.md),
fixed_axes, gravity_m_s2, traction_Pa and pressure_Pa. Both mechanical
surface loads add if given together. Keep thermal data in SI.

The first layer is the reference. For multiple layers, each named patch
must be planar and keep its outward orientation, footprint and single
adjacent region. Inspect audit for uncovered area in both directions.
Choose tolerance_m and fractional coverage_tolerance for the geometry.
These checks cannot authenticate labels, detect all internal material
changes or verify a shared scale error. Supply independent expected areas
and coordinates. The model keeps full inputs and fields in memory.

用新文件导出合成绝热杆。截面 0.0001 平方米，长 0.02 米，导热率
10 W/(m K)，输入 1 W，从固定端 300 K 升高 20 K。去掉 thermal 并给
pressure_Pa 为 {"heater":100000}，二次元、零泊松比时端部压缩 2 微米。
每层的 case 可直接复算或作为工作流下一步输入。

各层 mesh 可用带 length_m 和 frame 的 Gmsh 输入，或给 frame、米制
nodes_m、正向 tetrahedra、逐单元 cell_regions 和外表面三角形组 faces，
下标从零起。regions 和 selections 把全部局部名分别一一映射为统一的
区域和面组身份。assignments 把区域绑定至共享材料。各层共用 SI 制
热输入、约束、重力和表面载荷，压力与牵引同时给出时相加。

多层以首层为准，逐面组检查共面、同向、双向覆盖和单一相邻区域。
按工程尺度设置长度及覆盖比例容差。请用独立 expected 校验尺寸和位置。
标签真实性、内部材料分布及所有层共用的尺度错误仍需外核，全场驻内存。

### Interior checks and split tags / 内部核查及拆分标签

Set merge_faces to true **inside a layer** to map several local face
tags to one selection. The union receives a total power once. All
triangles still have to be unique. For the bar, set these project keys

```json
{"expected_regions":{"body":{"centroid_m":[0.01,0.005,0.005],"volume_m3":0.000002}},
 "check_volume":true}
```

The optional independent values check every region in every layer
against tolerance_m and fractional coverage_tolerance. Separately,
check_volume intersects tetrahedra of each physical ID against the first
layer. region_audit reports common volume and maximum absolute fractional
coverage errors per cell in both directions. Assumes disjoint interiors,
can be expensive, and rejects intentional changes beyond tolerance.
A matching volume and centroid alone do not prove matching geometry.

在单层内设 merge_faces 为 true 可把多个局部标签合成同一物理面组，
总功率仅施加一次，三角形不得重复。上例项目级 expected_regions
独立核对各层各区质心和体积，分别用长度和覆盖比例容差。另可开
check_volume 按物理身份逐区与首层求四面体交，region_audit 给交叠
体积、双向逐单元最大覆盖比例误差。假定各层内部无重叠，计算量可大，
会拒绝超差的有意改形。单查体积和质心不足以证明形状相同。
