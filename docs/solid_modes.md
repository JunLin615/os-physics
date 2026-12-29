# Solid vibration / 实体振动

```sh
os-physics examples/solid_modes.json --fields mass_kg,frequency_Hz,relative_residual
python -m unittest discover -s tests -p test_solid_modes.py
```

Use the [solid](solid.md) frame, xyz nodes, four-node tetrahedra, materials
and fixed DOFs. Give positive density in kg/m³ for each member material.
Request the lowest `modes` (default one). Each mass-normalized `mode_shapes`
entry is a node-by-xyz array in kg⁻¹ᐟ². Signs and bases within repeated
eigenspaces are arbitrary. The consistent element mass has blocks
ρV(1+δij)I/20. `relative_residual` is the norm of Kφ−ω²Mφ divided by
the sum of term norms on free DOFs. It measures algebraic accuracy.
Refine the mesh to assess physical discretization error.

沿用[实体](solid.md)坐标系、节点、四节点四面体、材料与固定自由度，各材料密度须为正。
`modes` 指定最低阶模态数，默认一阶。振型按节点 xyz 输出，采用一致质量矩阵归一化，
单位 kg⁻¹ᐟ²，符号和重根空间内的基底可变。`relative_residual` 为自由分量特征方程
残差范数除以两项范数之和。另需加密网格检查离散误差。

For a common translating base the participation matrix is ΦᵀMR, with R
translating **all** nodes along x, y or z. `effective_mass_kg` gives its
entrywise square by mode and direction. Constraints and omitted modes can
reduce the directional sum below total mass. Supply `drive_Hz` and a single
global xyz peak acceleration `base_m_s2` for a harmonic sweep. Use exp(+iωt)
phasors with the same dimensionless `damping_ratio` for each retained mode
(default zero). Output relative displacement (m) and absolute acceleration
(m/s²) by frequency, node and axis. Increase mode count until responses
stabilize, including all repeated modes. Omitted modes contribute nothing
to relative response, even near their resonances.

共同平动基座的参与系数为 ΦᵀMR，R 沿 xyz 平移所有节点，含约束节点。各模态、各方向
的有效质量为参与系数的平方。约束与截断会使方向质量和低于总质量。扫频需提供
`drive_Hz` 与全局 xyz 峰值加速度 `base_m_s2`，采用 exp(+iωt) 相量。各保留模态
使用相同阻尼比，默认零。相对位移和绝对加速度按频率、节点、方向输出。
请完整保留重根模态，增加阶数检查响应收敛。截断模态的共振不会出现在计算中。

Synthetic checks include a unit tetrahedron (200 kg, fixed base, shear
pair at 10.066 Hz and axial mode at 17.435 Hz) and a 1 m fixed-free rod
with transverse motion blocked and ν=0. Refining from 2 to 16 axial segments
reduces first-frequency error against √(E/ρ)/(4L) from 2.51% to 0.037%.
Dense linear small-vibration model without prestress or contact.

合成算例包括底面固定的 200 kg 单位四面体和横向约束、泊松比为零的 1 m 固支自由杆。
杆沿长度由 2 段细化到 16 段时，一阶频率相对解析解的误差由 2.51% 降至 0.037%。
仅限小型线性微振动模型，不计预应力与接触。未经实测。
