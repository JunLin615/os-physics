# Optical sampling × physical mesh · 光学采样与物理网格交叉复算

With Physics installed, run from this checkout. Supply a read-only
[Photonics checkout](https://github.com/JunLin615/os-photonics/tree/927c434ccde92c9e6d19a51ff88529258ddf7140)
and Node. The study embeds the synthetic request from
[Photonics #49](https://github.com/JunLin615/os-photonics/pull/49).

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics
python benchmarks/spatial_budget.py
python benchmarks/spatial_budget.py --emit 8 2 | os-physics - --fields projection/mapped_W,balance_W,pose/rotation
```

The 500 nm pupil has four input cells. Changing subdivisions s from 1 to
8 changes heat quadrature from 4 to 256 points without changing the
incident spectrum. Integrate over one period. Collapse absorption to
z=0 in right-handed bench metres with illumination along +z. The plate
extends from the origin to (1.6, 0.4, 0.2) µm. Fix x=0 at 300 K and zero
motion. Other boundaries are insulated apart from the source and free
of traction. Assume k=150 W/(m K), E=130 GPa, ν=0.27 and α=2.6 ppm/K,
stress-free at 300 K. Use 4n × 2n × n bricks split into linear tetrahedra.
At the same 5 × 3 entrance locations fit a rigid pose with equal weights.
Signed tilt is atan2(Rxz,Rzz) of the rotated +z axis, positive toward +x.
Peak is the nodal maximum over each mesh.

| s | n | Tetrahedra | Peak K | Tilt µrad | Largest nodal load µW |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 48 | 369.2422 | 28.4966 | 542.196 |
| 8 | 1 | 48 | 368.9965 | 28.2763 | 303.955 |
| 1 | 2 | 384 | 370.5529 | 21.5379 | 576.132 |
| 8 | 2 | 384 | 369.0389 | 22.0906 | 82.972 |

All four map 1.402383858 mW with full coverage and zero missed watts.
Centroid (0.5851464744, 0.2, 0) µm. Maximum projection distance below
2.2e−22 m, covered centroid shift below 1.1e−21 m, absolute mapping error
below 2.2e−19 W, absolute thermal imbalance below 1.1e−16 W. Independent
zero absorption controls give 300 K within 2e−12 K and tilt below 3e−18 rad.

| Fine minus coarse | Peak K | Tilt µrad |
|---|---:|---:|
| Optical at n=1 | −0.2457 | −0.2204 |
| Optical at n=2 | −1.5140 | +0.5527 |
| Physical at s=1 | +1.3107 | −6.9587 |
| Physical at s=8 | +0.0424 | −6.1857 |
| Interaction (second row minus first) | −1.2683 | +0.7730 |
| Both together | −0.2033 | −6.4060 |

Optical refinement reverses its effect on tilt across meshes. The tilt
itself stays positive. The small diagonal peak change hides cancellation.
Two levels measure sensitivity only. Neither a convergence bound nor
independent uncertainty components follow from this table. Nodal peaks
can depend on point loading and proximity to the clamp. Check footprint
integration and further mesh levels before design use. The synthetic plate
omits film stiffness, thickness-resolved heating, thermal optical feedback
and size-dependent material behavior. No experimental calibration.

光学细分仅改变热源积分点，入射频谱不变。板从原点沿正方向延伸，尺寸
1.6 × 0.4 × 0.2 µm，光束沿 +z，吸收压到 z=0。x=0 面固定且恒温 300 K。
两网格在同一组 15 个入口面位置等权拟合刚体，转动后 +z 朝 +x 为正。
四组均完全覆盖，映射 1.402383858 mW。零吸收控制返回 300 K 和近零倾角。
物理网格加密后，光学细分对倾角的影响由 −0.2204 变为 +0.5527 µrad，
倾角本身仍为正。两因素同时加密只改变峰温 −0.2033 K，单因素变化却可达
1.5140 K。两档只反映敏感性，尚无收敛上界。应继续核对有限光斑积分、夹持
边界和加密序列。材料及几何为合成设定，未含膜刚度、深度分布、光热反馈
或尺寸效应，无实测。
