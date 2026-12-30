# Finite beam on a prism / 棱柱边缘的有限光斑

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid --n 2 4 --depth 1 2 --incident .2
```

The synthetic prism occupies x,y ≥ 0, x+y ≤ 1 mm, z from 0 to 1 mm.
Use `prism(n, depth)` for the bench-frame assembly, node order and
triangles. P1 tetrahedra resolve n intervals on each front leg and depth
intervals along z. Clamp the back and hold it at 300 K. Other faces are
insulated apart from absorbed power. Conductivity is 100 W/(m K),
Young's modulus 70 GPa, Poisson ratio 0.25, expansion 20 ppm/K.

Send a uniform 160 µm square along +z, fixed at (0.5,0.5) mm in lab xy.
Only the front is coated. Missed power stays outside the heat load. Assume
local s incidence on each facet, wavelength 532 nm, substrate index 1.5
and one 5 µm film with index 3.5 + 0.005 (T−300 K)/K + 0.002i from
300 to 360 K. No film stress, thickness change, side illumination or
spatial coherence. Clip the projected triangles and map three points per
clipped subtriangle back to material coordinates. Use the interpolated
temperature for Fresnel absorption, then solve conduction and small-strain
elasticity on the reference mesh. In moving runs reproject displaced P1
facets and update incidence. A projected displacement gradient norm below
one on the convex front is required. Retain missed watts, failed iterations
and unresolved coverage. The final matrix_error_W sums absolute differences
from a separate characteristic matrix evaluation at the same rays.

At n=4 and depth=2 (96 tetrahedra) the intercepted power changes from
100 to 100.00298 mW and peak nodal temperature from 300.668370 to
300.668392 K. The minimum z displacement is −4.811 nm. At depth=1
the moving peak is 300.535074 K. Mesh sensitivity exceeds the geometry
effect. This cold-start fixed point establishes neither branch completeness
nor stability. Optical quadrature accuracy and physical validation remain open.

合成棱柱取 x、y 非负，x+y ≤ 1 mm，z 为 0 至 1 mm。可用
prism(n, depth) 取得台架坐标系装配、节点顺序和面片。一阶四面体
沿正面两直角边各分 n 段，深度分 depth 段。背面夹紧且恒温 300 K，
其余面除吸热外绝热。导热率 100 W/(m K)，杨氏模量 70 GPa，泊松比
0.25，热膨胀系数 20 ppm/K。

均匀方斑边长 160 µm，沿 +z，实验室中心固定于 (0.5,0.5) mm。
只计正面涂层，未截获功率不返热。各面局部 s 偏振，波长 532 nm，
基底折射率 1.5，单层膜厚 5 µm，300 至 360 K 内折射率为
3.5 + 0.005 (T−300 K)/K + 0.002i。不计膜应力、膜厚变化、侧照
和空间相干。裁切投影三角形，每个交片三角形取三点映回材料坐标，
按插值温度算菲涅耳吸收，再在参考网格上求导热和小应变弹性。随动组
重投影变形面片并更新入射角，凸正面要求投影位移梯度范数小于一。
保留漏光、迭代失败与覆盖未决。matrix_error_W 是同一组射线与独立
特征矩阵吸收结果之差的绝对值和。

n=4、depth=2 共 96 个四面体，截获从 100 变为 100.00298 mW，
节点峰温从 300.668370 变为 300.668392 K，最低 z 位移 −4.811 nm。
深度仅分一层时随动峰温 300.535074 K。网格敏感性大于几何反馈差异。
冷启动固定点未证明分支完整性或稳定性。光学求积精度与实测均未决。

## Optical integration / 光学求积

```sh
export OPENBLAS_NUM_THREADS=1
for k in 2 3 4; do
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics python -m benchmarks.feedback_solid --n 4 --depth 2 --order "$k" --live
done
```

Omit --live and PYTHONPATH for standalone use. The optional order selects
Gauss points per axis on a Duffy square for every clipped triangle.
Interpolate temperature rise to preserve the 300 K endpoint exactly.
The live check performs one OS Photonics evaluation at each final optical
input, then solves the assembly again. It reports the sum of absolute
absorption differences and maximum nodal temperature and component motion
differences. Live failures remain separate from the local fixed point.
At 2/3/4 the moving peak is 300.668391977 / 300.668392070 / 300.668392070 K.
All six checks against OS Photonics d9a8391c39a35a7dc08346f7657b125a5c1daef4
give maximum temperature differences below 6e−14 K. This checks the same
discrete rays and does not independently validate their placement.

单独使用时去掉 --live 与 PYTHONPATH。可选 order 指每个交片三角形经
Duffy 变换后单位方形每轴高斯点数。插值温升以精确保留 300 K 端点。
联算按末次各光学输入调用 OS Photonics 并重求一次实体，报告吸收差
绝对值之和及温度、位移分量最大绝对差，联算失败与本地固定点分开保留。
每轴 2、3、4 点时随动峰温分别为 300.668391977、300.668392070、
300.668392070 K。上述版本六组节点温差均小于 6e−14 K，仅核对相同
离散光线，不独立验证光线位置。
