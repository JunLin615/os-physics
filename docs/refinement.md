# A stress-free thermal gradient / 无应力温度梯度

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/gradient.py` after installation.
A 10 mm synthetic cube receives 1 W uniformly on +z, integrated by triangle
centroids. The opposite face is held at 300 K. For k = 10 W/(m K), the rise
is g z with g = 1000 K/m. The exact displacement is

    u = α g [xz, yz, (z² − x² − y²)/2]

Its symmetric gradient equals α g z times the identity. Thus every stress
component vanishes. Normal symmetry at x = 0 and y = 0 plus one z constraint
at the origin remove rigid modes without obstructing this solution.

| Tetrahedra | Max temperature error K | Nodal vector RMS error µm | RMS stress tensor norm MPa |
| ---: | ---: | ---: | ---: |
| 6 | 5.7e-14 | 1.22 | 4.37 |
| 48 | 1.2e-13 | 0.408 | 3.47 |
| 384 | 1.2e-12 | 0.114 | 1.99 |

Values from linear elements on a15dbe7. RMS stress uses the Frobenius norm
of each cell centroid tensor. Equal cell volumes here. Temperature accuracy
alone cannot validate stress. At 384 cells the residual numerical stress
still approaches 2 MPa. Check refinement against the specific load and target.

合成的 10 mm 立方体顶面均匀吸收 1 W，底面恒温，侧面绝热。解析位移的
对称梯度等于各向同性自由热应变，真实应力为零。两对称面限制法向位移，
原点限制 z 向。线性单元能精确表示线性温度，不能精确表示二次位移。
384 个单元时单元中心应力张量范数的均方根仍接近 2 MPa。应按工程目标
单独核查应力收敛。上表为数值对照，未使用实测数据。

## Quadratic mechanics / 二次位移

Set order to 2 inside structure, or run `os-physics examples/solid_gradient.json`
for a single tetrahedron. The last benchmark row uses 48 cells and shared
mid-edge degrees of freedom. With the same linear temperature field the
quadratic solution reduces nodal RMS error to 1.3e-20 m and centroid stress
RMS to 4.6e-8 Pa in this polynomial test. This exactness does not generalize
to arbitrary heating. See [constraints](solid.md).

同一线性温度场下，48 个二次单元将节点位移均方根误差降至约 1.3e-20 m，
中心应力均方根降至约 4.6e-8 Pa。该多项式解恰好能被表示，任意载荷仍需加密复核。

For a separately resolved spatial and temporal error budget see the
[nonuniform heater / 非均匀热源的空间与时间误差](nonuniform.md).
