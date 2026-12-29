# Planar frames

[Example](../examples/frame.json) uses synthetic properties for a 1 m cantilever
with a 10 mm square section. Pass its fields except `kind` to
`os_physics.frame.solve(**case)`. A 1 N downward tip load gives −2 mm vertical
displacement and −3 mrad rotation. With two members the first frequency is
8.184 Hz. Check mesh convergence for each mode of interest.

* `nodes_m` lists global (x,y) coordinates. Each node has three DOFs
  (x, y, counterclockwise rotation about z). `fixed` lists **zero-based scalar
  DOF numbers** constrained to zero, e.g. [3,4,5] clamps node 1.
* `elements` lists straight members between two node indices. Provide Young's
  modulus (Pa), area (m²), centroidal second moment about z (m⁴) and density
  (kg/m³) as in the example. Optional `alpha_per_K`, `delta_K` and
  `gradient_K_m` default to zero. These prescribe expansion coefficient,
  centroid temperature rise from stress-free state and transverse temperature
  gradient along local y (local x from first to second node rotated +90°).
  Split members to approximate longitudinal variation.
* Optional `loads` gives one global [N,N,N·m] row per node. Optional
  `gravity_m_s2` is a uniform global acceleration pair. Both default to zero.
* Results give global [m,m,rad] displacement and [N,N,N·m] support reaction
  per node (free entries show equilibrium residual), mean tensile-positive
  axial stress per member excluding bending, and local end actions on each
  member in [N,N,N·m] order repeated for both ends.
* Optional `modes` requests the lowest undamped frequencies in Hz and
  mass-normalized shapes (mode, node, DOF), with arbitrary sign. The
  generalized eigenproblem uses consistent mass and unloaded stiffness.

Dense, linear Euler–Bernoulli finite elements with rigid joints suit small
models of slender members under small rotations. No shear distortion, rotary
inertia, geometric stiffening, buckling, joint slip or 3D effects. The example
and analytical checks are computational, without experimental calibration.
Run `python -m unittest discover -s tests -p test_frame.py` from the checkout.

## Anchors and preload / 锚点与预紧

```sh
os-physics examples/frame_anchors.json
python -m unittest discover -s tests -p 'test_frame*.py'
```

Each named `anchors` entry must match exactly one node within Euclidean
`tolerance_m` of `point_m` in the same global frame. Results give the new
node index, actual coordinates and offset distance. A missing or ambiguous
match fails. Coordinates alone cannot distinguish coincident parts or detect
a different part moving into the search radius. Rebuild connectivity after
remeshing. Existing numeric `fixed` and `loads` still depend on node order.

每个命名锚点在全局坐标系中按 `point_m` 和欧氏距离容差 `tolerance_m` 查找唯一
节点。结果报告节点编号、实际坐标与偏差距离，零个或多个匹配均报错。仅靠坐标无法
区分重合零件，也无法识别另一零件移入搜索范围。重划网格后应更新单元连接关系。
旧式 `fixed` 和 `loads` 仍依赖节点顺序。

* `fixed_axes` adds zero constraints by axis (0=x, 1=y, 2=rotation).
  `load_N_Nm` adds a nodal force and moment triple. `spring` adds diagonal
  ground stiffness [N/m, N/m, N·m/rad]. Contributions at the same node add.
  `spring_N_Nm` reports ground action −ku separately from the fixed reactions.
  `fixed_axes` 按轴添加零约束（0、1、2 分别为 x、y 和逆时针转角）。
  `load_N_Nm` 叠加节点力和力矩，`spring` 叠加各方向独立的接地刚度，单位如上。
  弹簧对结构的作用力 −ku 单列于 `spring_N_Nm`，与固定支承反力分开报告。
* Element `pretension_N` is the initial axial force at zero strain and zero
  temperature rise, positive in tension. This corresponds to free strain
  −P/(EA). The final force changes with relaxation. Modal stiffness includes
  springs and omits stress stiffening. In the synthetic example the tip moves
  −2 µm, the spring contributes +40 N, and the clamp −60 N balances that and
  the external +20 N.
  单元 `pretension_N` 表示零应变、零温升时的轴力，拉为正，对应自由应变 −P/(EA)。
  松弛后实际轴力会改变。模态刚度包括弹簧，忽略应力刚化。合成示例中端点移动
  −2 µm，弹簧作用力 +40 N 与外载 +20 N 由夹具反力 −60 N 平衡。
