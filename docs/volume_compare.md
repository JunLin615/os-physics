# Two heat receivers / 两种体热源接收路径

[Photonics a394e97](https://github.com/JunLin615/os-photonics/tree/a394e97acf22dfeeba2ad99f03f19027f211c042)
and [Physics solver 7cb750a](https://github.com/JunLin615/os-physics/tree/7cb750a386c1fb2f2cf0ebe138829f61b5db1885).
Run from this Physics checkout after installation. The saved JSON lines
contain synthetic voxelheat and volumegrid results. Only regeneration needs
Node (tested 24.22.3) and the clean read-only Photonics revision linked above.

~~~sh
python benchmarks/volume_compare.py
python -m unittest discover -s tests -p test_volume_compare.py
python benchmarks/volume_compare.py --photonics ../os-photonics
python benchmarks/volume_compare.py --photonics ../os-photonics --packets > /tmp/volume.jsonl
cmp benchmarks/volume_compare.jsonl /tmp/volume.jsonl
~~~

Use the sender's volumegrid example at 10¹⁰ W/m². Cartesian volumegrid
internally runs voxelheat again. Require matching optical inputs, individual
cell powers, centroid, complete coverage and transfer weights reproducing
the grid powers. Send the corresponding full voxelheat calculation directly
to the [tetrahedral receiver](photonics.md#volume-absorption--体吸收).
Both solves use the right-handed bench box from (−10,−10,−10) to
(10,10,30) nm, one lateral cell in each direction, n depth layers, 300 K
bottom, other faces insulated, k=1 W/(m K). No temperature feedback.

Testing the steady heat equation with z−z₀ gives the top area mean rise
M/(kA), with M=ΣPᵢ(zᵢ−z₀) measured from the bottom and A=4×10⁻¹⁶ m².
The linear tetrahedral basis reproduces this test function. Use nodal W
for its moment and triangle areas for the surface mean. For the Cartesian
stencil, summing the half-bottom and interior thermal resistances gives
the same identity using receiver cell centers. With zero top flux the last
cell temperature extends to the top. This reconstruction need not give the
exact physical temperature at that cell center.

Both paths receive 3.8772156343×10⁻⁸ W throughout. Source and tetrahedral
moments are 6.542315450×10⁻¹⁶ W·m. Each tetrahedral top mean agrees with
301.635578862 K within 10⁻⁹ K. Differences are Cartesian minus tetrahedral.

| n | Cartesian M (10⁻¹⁶ W·m) | Cartesian top K | difference mK | max tetrahedral top node error mK |
|---|---:|---:|---:|---:|
| 1 | 7.754431269 | 301.938608 | +303.029 | 164.157 |
| 2 | 6.542315450 | 301.635579 | ≈0 | 99.507 |
| 3 | 6.676994985 | 301.669249 | +33.670 | 73.940 |
| 4 | 6.542315450 | 301.635579 | ≈0 | 56.115 |

Even grids align with the layer boundary. Odd grids mix different absorption
densities into one bin. Agreement on even grids does not establish general
convergence. An exact mean cannot validate local thermometry. These are
synthetic numerical controls without experimental or nanoscale validation.

在本仓安装后执行上例。离线 JSON 行保存实际程序生成的合成结果，重新生成
才需要指定版本的干净 Photonics 只读副本和 Node。采用 volumegrid 示例，入射
10¹⁰ W/m²。Cartesian 路径内部重算 voxelheat，核对光学输入、逐格功率、重心、
完整覆盖和传递权重，四面体路径直接使用对应完整体源。统一右手 bench 域从
(−10,−10,−10) 到 (10,10,30) nm，横向各一格、深度 n 层，底面 300 K，其他面
绝热，导热率 1 W/(m K)，关闭温度反馈。

以到底面的距离为检验函数，顶面面积平均温升等于深度功率矩除以导热率和面积。
四面体用节点功率求矩，按面片面积平均。Cartesian 用格心功率求矩，顶面零热流
使末格温度延拓至边界。两者总功率均为 38.772156343 nW。四面体矩与源矩一致，
顶面均温均为 301.635578862 K。表列 Cartesian 矩、顶面均温、相对四面体均温差
及四面体顶面最大节点误差。偶数层仅在此例对齐，奇数层混合两种吸收密度。
不能据对齐结果断言一般收敛，也不能据均温推断局部温度。未验证纳米尺度材料或实物。

[Local thermometer holdout · 局部测温留出](assembly.md#finite-thermometers--有限面积测温)
