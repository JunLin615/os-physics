# Named assembly / 命名装配

Run `os-physics examples/parts.json --fields anchors,max_snap_m`. Named
axis-aligned [cuboids](mesh.md) share one right-handed frame. Each bond
joins two opposing whole faces. Only explicitly bonded nodes merge, and
they must match one to one within tolerance_m. Keep tolerance far below
the smallest spacing and physical clearance. max_snap_m reports the largest
node correction. Confirm the faces and inspect the resolved coordinates.
No sliding, offsets, partial bonds or automatic contact. Check free surfaces
when more than two parts meet, as shared nodes also tie common edges.

An anchor selects a named part plus an exterior face or a unique global
point_m. Rebuilding resolves anchors from geometry. Use fixed_axes for zero
displacements, face traction_Pa or point load_N for global xyz loads. Anchor
means weight vertices equally and omit edge midpoints. The output case is
an independent [solid](solid.md) input usable for VTK export. cell_parts
links each cell to its owner. Save the original case for remeshing.

Synthetic check: two 10 mm segments with zero Poisson ratios under 100 kPa
extend by 1 and 0.5 µm respectively. Refinement preserves the 1.5 µm end
reading. An observation bound to the wrong part fails even if its target
exists on another part.

所有轴对齐长方体共用右手坐标系。仅显式绑定的相对整面合并，节点需在容差内
一一匹配。容差应远小于最小网格间距及实体间隙。重建后检查最大吸附距离、
命名零件和解析出的坐标。约束与受力按全局轴设置，面上给牵引 Pa，点上给力 N。
观察值为顶点等权平均，忽略边中点。输出 case 可独立求解或导出。仅适用于
完美结合，不处理滑移与局部结合。两段合成试件的总伸长应为 1.5 µm。

## Thermal anchors · 命名热边界

```sh
os-physics examples/thermal_parts.json --fields anchors/junction,anchors/heater/mean_temperature_K,fields/balance_W
```

Any anchor can require expected_bounds_m, the two bench xyz corners
(minimum, maximum) of its axis-aligned bounding box. Rebuilding rejects
a coordinate change beyond tolerance_m even if the face name still matches.
Without that guard a face follows its named part. Point anchors remain
fixed in the shared frame. Inspect triangles and area_m2 on thermal faces.

Adding thermal selects steady [assembly](assembly.md) with perfect thermal
and mechanical bonds. Map conductivity_W_mK by material name and fixed_K
by anchor name. Conflicting temperatures on a shared node fail. Supply
reference_K, an observe face name, and absorption in assembly conventions.
Name one illuminated receiving face for point or footprint sources. Omit
illuminated for a voxel calculation, which uses the entire volume. Source
coordinates stay in the original frame across remeshing. Optional
thermal_baths and radiation map face names to assembly settings without
face indices. The returned case can be rerun independently, and fields
contains the assembly results. Face temperatures use integrated P1 area
means. Displacements still use equal vertex weights.

The synthetic 1 W example puts 10 and 20 K/W in series, giving 310 K
at the junction and 330 K on the heater. Try changing both shape arrays
to [3,3,3]. This check covers matching grids and whole faces only.

任意锚点均可用 expected_bounds_m 限定包围盒的最小和最大 xyz 坐标，
超出 tolerance_m 时即使面名未变也拒算。省略时面跟随零件，点仍按公共
坐标定位。添加 thermal 后按材料名给导热率，按锚点名给恒温，按面名给
观测、热浴和辐射条件。共享节点恒温冲突时报错。点热源或面元需指定
illuminated 接收面，体源省略该项。重建不会移动热源。返回独立可复算的
稳态装配 case，fields 含热弹结果。面温按面积积分，位移仍按顶点等权。
合成例 1 W 依次通过热阻 20 和 10 K/W，热端 330 K、结合面 310 K。
仅限匹配网格、整面完美结合。
