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

## Static fibre stresses / 静力截面边缘应力

Run `os-physics examples/frame_fibres.json --fields sections`. For each
member of interest give `fibre_y_m` as [negative, positive] signed distances
in metres from the centroid along local y. Supply the true extreme fibres
from the same section as A and I. Optional `stations` are fractions from
the first node (0) to the second (1). The static frame and [point contact](contact.md) solvers accept
these output requests. Each member has one `sections` entry, null if omitted.
Output `x_m` includes both ends and interior stationary points of either
fibre stress under uniform gravity. `normal_Pa` has one row per cut with
columns in input fibre order. The reported minimum and maximum cover both
fibres over the member length.

For a cut at x, the first end applies (Fx, Fy, Mz) and gravity gives
uniform local line loads (qx, qy). Axial force N = −Fx − qx x and bending
moment M = −Mz + Fy x + qy x²/2 give tensile-positive stress N/A − M y/I.
Member actions already include restrained thermal strain and pretension.
A synthetic 1 m simply supported beam under 7.8 N/m has peak moment
wL²/8 = 0.975 N·m and midspan stresses +5.85 and −5.85 MPa. These are
nominal longitudinal stresses. Local stress concentrations and shear
stresses require additional modelling.

运行上方命令。在需要恢复应力的单元中指定 `fibre_y_m`，按负、正顺序填写
相对形心沿局部 y 的有符号边缘距离（米），须与截面面积和惯性矩一致。
可选 `stations` 是从首节点到末节点的长度比例，框架静力和[点接触](contact.md)入口均支持。
`sections` 按单元顺序输出，未指定者为空。截面位置 `x_m` 自动包含两端及
自重作用下两条边缘应力的内部驻点。`normal_Pa` 按截面逐行输出，两列对应输入
边缘顺序，最小值与最大值覆盖两条边缘全长。正应力按 N/A − M y/I 计算，
受拉为正，已计入热约束和预紧作用。合成简支梁跨中弯矩 0.975 N·m，
两侧应力分别为 +5.85 和 −5.85 MPa。局部应力集中及剪应力需要另行建模。
