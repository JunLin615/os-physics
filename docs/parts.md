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
