# Tetrahedral solids / 四面体实体

Run `os-physics examples/solid.json`. Use a conforming non-overlapping mesh
in a named right-handed Cartesian frame. Each four-node cell uses a zero-based
material index. The linear isotropic law takes Young's modulus E_Pa, Poisson
ratio nu and optional alpha_per_K and rho_kg_m3. delta_K is nodal change
from stress-free temperature, integrated by cell mean. fixed holds xyz scalar
degrees of freedom 3i, 3i+1, 3i+2 at zero. loads_N gives nodal xyz vectors,
gravity_m_s2 requires density, and tractions takes pairs of exterior triangles
and constant global traction vectors in Pa. Output stresses are centroid
xx, yy, zz, xy, yz, zx in Pa, tension positive. deformed_m uses physical scale.
Check reaction_N and the maximum free-component imbalance residual_N.

The example expands by 2 µm along each 10 mm axis. Fixing all components
gives −28 MPa normal stress. Tests also prescribe tractions on four oblique
cells to recover shear. These are analytical checks. Dense linear elements
are for small problems, small strains and small rotations. They can be too
stiff in bending or near incompressibility. Refine the mesh and compare.
No automatic detection of mesh intersections.

示例采用右手坐标，节点单位 m，四面体及材料索引从零开始。各节点温升
相对无应力状态，单元内取平均。固定自由度按每节点 xyz 连续编号。
外表面载荷为三角形节点与全局牵引向量 Pa 的配对。输出形变为真实尺度，
单元中心应力按 xx、yy、zz、xy、yz、zx 排列，受拉为正。合成例自由伸长
2 µm，全固定时正应力为 −28 MPa。限小规模、小应变、小转动，弯曲与近不可
压缩问题需警惕过硬。请检查网格相交、加密误差及支反力。
