# Elastic counterface · 弹性对侧平板

Use the [two-step rocking problem](shoe_strip_path.md) with four mechanical
contact nodes and a platen initially 10 K warmer. Apply the prescribed
motion at the platen rear. Solve a second 1 × 10 × 10 mm linear tetrahedral
body in that moving frame. The rear at local x=1 mm has zero incremental
displacement. The front at local x=0 receives the opposite nodal forces
on matching triangles. Subtract front displacement from the relative
motion before evaluating gap, shear and the thermal slip path. Each free
component on both bodies must balance within 1e−10 N.

沿用[两步摇摆问题](shoe_strip_path.md)，四个力学接触节点，平板初温高 10 K。
将指定位移施加到板背，在随动坐标中求解另一块 1 × 10 × 10 mm 线性四面体
实体。局部 x=1 mm 背面增量位移为零，x=0 前面的匹配三角形承受反向节点力。
先从相对运动减去板面位移，再计算间隙、剪切和传热滑移轨迹。两体自由分量
分别要求在 1e−10 N 内平衡。

Use Poisson ratio 0.25, exact normal clipping, fixed level-zero shear
and thermal quadrature, and the same two thermal bins. The platen
temperature still uses a thin sheet with four divisions per side. Its
thermal expansion is zero. The shoe retains thermal expansion. Inspect
live for front node displacement, unweighted least-squares translation
and rotation at the front centre, elastic energy and rear reaction balance.
Elastic energy stays separate from friction heat.

泊松比 0.25，法向精确裁切，切向和热积分均固定零级，沿用两个热格。
平板温度仍用每边四格的薄板，设平板热膨胀为零，保留垫块热膨胀。live 中
给出前面节点位移、前面中心等权最小二乘平移与转动、弹性储能及背面反力平衡。
弹性储能与摩擦热分开记录。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_shoe_strip_compliance
python -Werror -m benchmarks.shoe_strip_compliance
python -Werror - <<'PY'
from benchmarks.shoe_strip_compliance import compare
for a, n in ((.5, 80), (.2, 200)):
    try:
        print(compare(1e8, relaxation=a, mechanical_iterations=n))
    except RuntimeError as exc:
        print(a, n, exc)
PY
```

| E (GPa) | Layers 层 | Compression 压紧 (N) | Face mean chord 面均弦长 (nm) | Work 摩擦功 (nJ) | Shoe out 垫块流出 (µJ) |
| --- | --- | --- | --- | --- | --- |
| Rigid 刚性 | — | 2.83836 | 5.6171 | 14.3799 | −234.052 |
| 70 | 1 | 2.80072 | 5.5902 | 14.2338 | −231.593 |
| 7 | 1 | 2.50665 | 5.3747 | 13.0475 | −211.915 |
| 7 | 2 | 2.50460 | 5.3672 | 13.0144 | −211.826 |
| 0.1 retry 重试 | 1 | 0.33561 | 1.6416 | 2.1858 | −36.392 |

For 0.1 GPa the first attempt leaves 0.2593 N residual after 80 updates.
Restarting at relaxation 0.2 with a budget of 200 resolves this sampled
case. An independent uniform compression test with zero Poisson ratio
compares pressure to approach/(1/k + thickness/E) for spring stiffness
per area k. The stiff limit also matches the rigid solution. These synthetic
checks leave pairing violations, lateral refinement and temperature-dependent
platen motion unresolved. The matching small-displacement assumption does
not transfer history to a new mechanical partner.

0.1 GPa 首次 80 次更新后残差仍达 0.2593 N，改用松弛系数 0.2、预算 200
从头计算后该例收敛。零泊松比均压解析对照用压入量除以
(1/k + 厚度/E)，k 为单位面积弹簧刚度。高刚度极限也与刚性解吻合。
合成对照仍有配对超限，横向加密与平板温致运动待查。匹配小位移假设下，
未向新的力学配对传递历史。
