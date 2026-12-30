# Exchange fixture loads / 夹具热流互换

From the checkout with dependencies installed / 安装依赖后在仓库运行

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_transfer --plane 1 --layers 1 --depth 2
PYTHONPATH=.:tests python -m unittest test_fixture_transfer
```

Use the [synthetic fixture](fixture_choice.md) at 17.21 nm gap, 299.02 K
bath and 300.1 K top. The relative modulus slope is −0.002/K at 300 K.
Q2 uses bricks throughout. P1 denotes linear tetrahedral temperature with
P2 mechanics. Both use the original bench frame. Tilt is left minus right
vertical displacement divided by 8 mm. The two frozen experiments keep
mechanical contact active without updating the thermal boundary.

* **temperature_nrad** samples the coupled temperature at target nodes.
  P1 values at Q2 nodes follow the tetrahedral body diagonal partition.
  The target interpolant can differ between nodes.
* **flux_nrad** replaces all bottom cooling by specified outward watts
  from the source solution. Integrate the 2500 W/(m² K) background on
  the source face and add 0.4 times pressure in Pa times local temperature
  excess in K times active area in m² at contact samples. Each sample
  contributes its watts times target basis values to the load. Unit sum
  and linear reproduction conserve power and both first moments, even
  though some Q2 weights can be negative. Solve conduction again, then
  freeze that field. The P1 source uses final pressure, which differs
  slightly from the last thermal iterate. Compare power_W with coupled_W
  and shoe_W with coupled_shoe_W separately.

| Source → target / 来源 → 接收 | Temperature / 冻结温场 (nrad) | Flux / 冻结热流 (nrad) |
|---|---:|---:|
| Q2 → Q2 | 18.5511 | 18.5511 |
| Q2 → P1 | 19.8217 | 12.8048 |
| P1 → P1 | 13.0516 | 13.0516 |
| P1 → Q2 | 12.1889 | 18.8584 |

Same-grid rows check replay. Coordinate reproduction checks the transfer
independently. This coarse study conserves discrete loads only. Source
quadrature need not resolve target element cuts. Increase plane, layers
and P2 stop subdivision depth separately before interpreting a tilt limit.

使用[合成夹具](fixture_choice.md)，间隙 17.21 nm，浴温 299.02 K，
顶面 300.1 K，300 K 处模量相对斜率 −0.002/K。Q2 为二次砖元，
P1 表示线性四面体温场配二次结构。沿原实验台坐标取左减右竖向位移除以
8 mm。两种冻结都保留力学接触，关闭热反馈。

冻结温场时在接收节点采样，P1 按体对角线剖分插值，节点之间仍有差异。
冻结热流时按源网格积分底面背景散热，再累加接触点的 0.4 倍压强乘温差和
面积所得瓦数。各点按接收形函数分配，重新求温度再解结构。形函数和为一且
能重现线性坐标，故总功率与两个一阶矩守恒，Q2 局部权重可负。P1 末次压力
与热求解使用的压力略有偏差，分别核对全底面和接触区功率。

同网格为回放，坐标重建可独立核对传递。此粗网格仅保证离散守恒，源积分点
未必分辨接收单元切线。仍需分别加密面内、厚度和 P2 接触细分，不能据此
判定倾角门槛或推断实测精度。

## Cut at receiving faces / 按接收面切分

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_cuts
for option in plane layers target-plane target-layers; do
  python -m benchmarks.fixture_cuts --"$option" 2
done
python -m benchmarks.fixture_cuts --order 20
PYTHONPATH=.:tests python -m unittest test_fixture_cuts test_fixture_curves test_fixture_hex test_fixture_transfer
```

Compare **sample_nrad** (transfer the original discrete watts), **cut_nrad**
(reintegrate the source flux law) and **temperature_nrad** (interpolate
temperatures) with mechanical contact on the receiver. Vary one count at
a time, starting with all counts at one. A plane count p means 10p × 2p
cells. The layer count is through thickness. Both directions use the same
source and receiving counts in each row.

| Count doubled / 单独加倍 | Q2 → P1 sample / cut (nrad) | P1 → Q2 sample / cut (nrad) |
|---|---:|---:|
| None / 原网格 | 12.8048 / 12.9963 | 18.8584 / 18.8601 |
| Source plane / 源面内 | 12.9530 / 13.0009 | 18.8244 / 18.8246 |
| Source layers / 源厚度 | 12.8251 / 13.0167 | 18.7012 / 18.7029 |
| Target plane / 接收面内 | 13.7301 / 13.4739 | 19.0740 / 19.1485 |
| Target layers / 接收厚度 | 17.2506 / 17.4250 | 20.4750 / 20.4767 |

The least common multiple of both plane counts aligns all cell edges.
Each ascending diagonal follows edges of that finer triangulation. Split
the background at those diagonals. Reconstruct signed penetration from
Q2 nodes or P2 vertices and edge midpoints, extend each polynomial on its
own triangle, then integrate positive penetration times stiffness and
temperature excess with the same 0.4 coefficient. Split slices at the
diagonal, contact roots and changes in their ordering. The outer slice
order defaults to 12. Raising it to 20 changes each baseline cut tilt by
less than 0.000001 nrad. This only checks transfer integration, keeping
source solves and receiving mechanics fixed (P2 depth 2, Q2 order 12).

**reintegration_W** is cut minus original sampled power. The coarse P1
source loses 5.026 µW on reintegration. **power_error_W** and
**moment_error_Wm** instead check conservation of the newly integrated
loads. The coarse Q2 source changes total power by only 0.252 nW yet
changes the P1 nodal loads by 0.888 mW in summed absolute terms
(**load_change_L1_W**). Doubling receiving layers moves P1 → Q2 past
20 nrad. The decision remains unresolved. These synthetic comparisons
provide no error bound and assume aligned uniform fixture grids. Work
grows quadratically with the least common multiple.

比较原离散瓦数传递、重积分和节点温度插值，接收端均重新计算力学接触。
面内参数 p 表示 10p × 2p，厚度参数为层数。两侧面内参数的最小公倍数
确定公共细网格，原网格对角线也沿细三角形边。背景按三角形积分。
由 Q2 节点或 P2 顶点和边中点重建带符号压入量，各三角形分别延拓，
按对角线、接触根及其顺序变化切分，在正压入区积分附加热流。
基准外积分阶数从 12 改为 20 时两方向变化均小于 0.000001 nrad，
源求解和接收端力学积分仍为 P2 深度 2、Q2 阶数 12。

重积分相对原离散功率的差值与重积分后分配的守恒误差分别报告。
粗网格 P1 源重积分减少 5.026 µW。Q2 源仅增加 0.252 nW，
但接收节点载荷变化绝对值之和达 0.888 mW。仅接收端厚度加密就使
P1 → Q2 跨过 20 nrad，仍不能判定。仅限本合成夹具对齐均匀网格，
计算量随最小公倍数平方增长，以上差值不构成误差上界。

### Split the receiving thickness / 分开接收端热学与力学厚度

```sh
export OPENBLAS_NUM_THREADS=1
for heat in 1 2 4; do
  for mech in 1 2 4; do
    python -m benchmarks.fixture_cuts --target-layers "$heat" --mechanical-layers "$mech"
  done
done
```

Keep the source and both in-plane counts at one. Each entry is the
reintegrated tilt in nrad for **Q2 → P1 / P1 → Q2**. Columns vary the
receiving mechanical mesh. Rows vary its conduction mesh.

| Heat layers / 热层 | 1 | 2 | 4 |
|---|---:|---:|---:|
| 1 | 12.9963 / 18.8601 | 14.8246 / 21.1891 | 15.0777 / 21.3433 |
| 2 | 16.1796 / 19.4041 | 17.4250 / 20.4767 | 17.8048 / 20.6123 |
| 4 | 17.5658 / 19.4426 | 18.7678 / 20.5749 | 18.3504 / 20.5527 |

Omitting `--mechanical-layers` keeps the two counts equal. Otherwise
interpolate each receiving temperature field onto its mechanics grid
before solving. This includes the field already interpolated from source
temperatures. `cut_roundtrip_K` checks the maximum change at thermal
nodes after transferring the reintegrated solution there and back.
Even exact nodal recovery does not guarantee the same field between
nodes. The power ledger applies before interpolation. Refining mechanics
alone already moves the Q2 receiver across 20 nrad. The P1 receiver stays
below it and is nonmonotonic along the last row. These synthetic meshes
leave the decision open.

源网格和面内参数固定为一。每格为 Q2 → P1 / P1 → Q2 重积分倾角，
单位纳弧度。行是接收端热层数，列是力学层数，省略力学参数则二者相等。
不同层数时，把接收温场再插值至力学网格，含已由源温度插值得到的场。
cut_roundtrip_K 为重积分温场往返映射后在热节点上的最大偏差，节点恢复
不保证单元内部一致。功率账在这一步插值前计算。仅加密力学层就能使
Q2 接收端跨过 20 nrad。P1 接收端仍低于门槛，末行还出现非单调变化。
合成算例仍不能据此选型。

### A hidden interpolation change / 节点之间的插值变化

```sh
export OPENBLAS_NUM_THREADS=1
for heat in 1 2; do
  for mech in 1 2; do
    python -m benchmarks.fixture_cuts --target-plane "$heat" --mechanical-plane "$mech"
  done
done
for depth in 1 2 3; do python -m benchmarks.fixture_cuts --depth "$depth"; done
```

With one layer throughout, double the receiver's **mechanical** in-plane
counts alone. The P1 temperature returns to its original nodes within
3e−17 K, yet differs by 0.738 mK inside. `cut_interior_K` samples both
reconstructions at the six tetrahedral centroids per box of each grid.
This is a sampled maximum. For P1, changing aspect ratio moves the
tetrahedral interfaces. Even min(x/L,z/D), exactly linear on each
tetrahedron of a single box, can change after this interpolation.
The nested Q2 temperature field agrees within 1e−15 K at those sites.

| Thermal / mechanical plane counts · 热学 / 力学面内倍率 | Q2 → P1 (nrad) | P1 → Q2 (nrad) |
|---|---:|---:|
| 1 / 1 | 12.9963 | 18.8601 |
| 1 / 2 | 12.8518 | 18.9222 |
| 2 / 1 | 13.2982 | 18.7104 |
| 2 / 2 | 13.4739 | 19.1485 |

On the original grids, raising P2 contact subdivision depth from 1 to
3 changes Q2 → P1 tilt from 12.7236 to 13.0522 nrad (receiving mechanics).
In reverse the source reintegration difference falls in magnitude from
26.672 to 0.519 µW while the tilt shifts by less than 0.001 nrad.
These changes do not settle the thickness uncertainty.

全程一层，仅加倍接收端力学面内网格，P1 温场往返到原节点偏差
不到 3e−17 K，内部采样却差 0.738 毫开尔文。两套网格各盒取六个
四面体中心比对，采样最大值不能约束全域。改变长宽比会移动四面体
分界，单盒上逐四面体线性的 min(x/L,z/D) 也会改变。嵌套 Q2 温场
在这些点差异小于 1e−15 K。原网格 P2 接触细分深度 1 增至 3，
Q2 → P1 接收端力学倾角从 12.7236 变为 13.0522 纳弧度；反方向源端
重积分功率差绝对值从 26.672 降至 0.519 微瓦，倾角变化不到 0.001
纳弧度。厚度不确定性仍未解决。

### Interior gradients and stress / 内部温度梯度与应力

```sh
export OPENBLAS_NUM_THREADS=1
for p in 1 2; do
  python -m benchmarks.fixture_cuts --mechanical-plane "$p" \
    --point-m .01923 .00271 .00041 --point-m .01273 .00271 .00041
done
```

Repeat `--point-m` for undeformed bench xyz in metres. For the reintegrated
flux solve, `cut_local` reports temperature relative to 300 K and its xyz
gradient in K/m on both receiver grids. On the mechanical grid it also
reports the signed xyz stress matrix in Pa, tension positive. Differentiate
P1 temperature and P2 displacement in each tetrahedron or both Q2 fields
in each brick. Subtract isotropic free strain 20 µstrain/K times ΔT before
applying the local modulus. Cell boundaries (including tetrahedral faces
within 1e−10 in reference coordinates) and exterior points are unresolved
on the affected grid. No smoothing across derivative jumps is applied.

| Receiver · 接收端 | Plane · 力学面内倍率 | First point σzz · 第一点 (Pa) | Second point ∂T/∂z after transfer · 第二点传递后 (K/m) | Second point σzz · 第二点 (Pa) |
|---|---:|---:|---:|---:|
| P1/P2 | 1 | −984 | 24.911 | 2631 |
| P1/P2 | 2 | −1329 | 24.821 | 3993 |
| Q2 | 1 | −765 | 24.580 | 3909 |
| Q2 | 2 | −394 | 24.580 | 4729 |

At the first point each receiver preserves the local gradient under
refinement, yet both stresses change. The two receivers use different
source traces. Neither the point values nor the 20 nrad criterion are
settled. Tests use compatible affine heating with added shear, fully
restrained expansion and a solved uniform free expansion as controls.

可重复输入未变形 bench 坐标（米）。重积分热流的 cut_local 分别给出热网格
与力学网格的相对 300 K 温升及三向梯度。力学网格还给出拉正压负的 xyz
应力矩阵。四面体内分别对 P1 温度和 P2 位移求导，砖内均用 Q2。扣除每开
20 微应变的各向同性自由膨胀后代入局部模量。域外和单元分界（含参考坐标
容差 1e−10 内的四面体面）在相应网格标为未解，不跨面平均。第一点两种
网格各自加密前后局部梯度不变，应力仍变化。两方向的源端热流不同，局部
读数与 20 纳弧度判断仍未收敛。解析对照含线性温场自由膨胀叠加剪切、
全约束膨胀，另求解均温自由膨胀。均为合成数值。

### Give both meshes the same heat flux / 两套网格施加同一热流

```sh
python -m benchmarks.fixture_common --source Q2 --layers 1
python -m benchmarks.fixture_common --source Q2 --layers 2
```

Hold the coupled 10×2×1 source fixed. Reintegrate its face flux once
and give both receivers the same quadrature locations and powers.
Only the receiver heat and mechanical meshes change together. Compare
the default point (19.23, 2.71, 0.41) mm in the undeformed frame.

固定 10×2×1 耦合源，对源面热流重新积分一次，两组接收网格使用同一批
位置和功率。接收端热学和力学网格同步改变。默认点位于未变形坐标系
(19.23, 2.71, 0.41) 毫米处。

| Layers / 层数 | Receiver / 接收端 | ∂zT (K/m) | σzz (Pa) | Tilt / 倾角 (nrad) |
|---|---|---:|---:|---:|
| 1 | P1/P2 | 26.983 | −984 | 12.996 |
| 1 | Q2 | 28.627 | −806 | 18.551 |
| 2 | P1/P2 | 28.033 | −1258 | 17.425 |
| 2 | Q2 | 28.475 | −1192 | 20.167 |

Both receivers conserve 0.399951 W and its first moments. Switching
to `--source P1` gives 0.400123 W and two-layer tilts of 17.622 and
20.477 nrad. Both sources leave the 20 nrad decision unresolved.
This freezes heat input and excludes changes in thermal feedback.
Repeat `--point-m X Y Z` in metres to inspect additional locations.
Interface points remain unresolved.

两端均保持 0.399951 W 及一阶矩。改用 P1 源后为 0.400123 W，两层倾角
分别为 17.622 和 20.477 nrad。两种源下均无法判定 20 nrad 门槛。
此处冻结热输入，未更新热反馈。可重复指定以米计的测点，界面点保留未解。

### Independent thickness counts / 独立改变厚度层数

```sh
python -m benchmarks.fixture_common --layers 1 --mechanical-layers 2
python -m benchmarks.fixture_common --layers 2 --mechanical-layers 1
```

With the Q2 source above, hold the Q2 receiver temperature at one layer
and use 1, 2, 3, 4 mechanical layers. The original polynomial is exactly
representable on the subdivided bricks. The sampled interior difference
stays below 1e−15 K. The tilt moves from 18.551 to 20.854, 20.984 and
21.006 nrad. Mechanical refinement alone can therefore cross 20 nrad.
The local σzz is −806, −1052, −1008 and −970 Pa, still changing.

Transferring two thermal layers back to one mechanical layer loses
1.407 mK at the worst sampled interior point and yields 19.079 nrad.
The P1 mesh can also lose information on subdivision because the new
tetrahedra can straddle the old diagonal. The reported interior_error_K
is a maximum over centroids on both grids, not a global error bound.
This study keeps the in-plane mesh and source fixed.

上述 Q2 源下，Q2 接收温场固定一层，厚度方向力学网格依次取 1、2、3、4 层。
原多项式在细分砖单元上仍可精确表示，内部采样温差小于 1e−15 K。
倾角依次为 18.551、20.854、20.984、21.006 nrad，单独加密力学网格
即可跨过 20 nrad。局部 σzz 仍从 −806 变到 −1052、−1008、−970 Pa。
反向把两层热网格传至一层力学网格，内部最大采样温差 1.407 mK，
倾角 19.079 nrad。P1 新四面体可能跨过旧对角面，加密也可能丢失信息。
interior_error_K 仅取两套网格的形心样本最大差，未包围全域误差。
此处面内网格和源均固定。

### Stress along an interior line / 内部路径应力

```sh
export OPENBLAS_NUM_THREADS=1
for heat in 1 2; do
  for mech in 1 2; do
    python -m benchmarks.fixture_common --plane "$heat" --mechanical-plane "$mech" \
      --path-m .018 .00271 .00041 .020 .00271 .00041
  done
done
PYTHONPATH=.:tests python -m unittest test_fixture_path test_fixture_cross test_fixture_local test_fixture_common
```

Keep one layer and the frozen Q2 source above. The thermal and mechanical
plane multipliers independently set 10p × 2p cells. If omitted, the
mechanical multiplier follows the thermal one. The line runs parallel
to x from 18 to 20 mm through the default probe. Compare the same
undeformed segment for each mesh.

固定一层及上文冻结的 Q2 源。热学、力学面内倍率分别控制 10p × 2p 个网格，
省略力学倍率时跟随热倍率。路径沿 x 从 18 到 20 mm，经过默认测点。
各网格均在同一未变形线段上比较。

| Heat / mech · 热 / 力 | Receiver · 接收 | Tilt · 倾角 (nrad) | Point σzz · 点 (Pa) | Mean σzz · 线均值 (Pa) |
|---|---|---:|---:|---:|
| 1 / 1 | P1/P2 | 12.996 | −984 | −1010 |
| 1 / 1 | Q2 | 18.551 | −806 | −707 |
| 1 / 2 | P1/P2 | 12.852 | −1329 | −550 |
| 1 / 2 | Q2 | 18.614 | −449 | −195 |
| 2 / 1 | P1/P2 | 13.298 | −1146 | −1042 |
| 2 / 1 | Q2 | 18.405 | −1091 | −851 |
| 2 / 2 | P1/P2 | 13.474 | −926 | −425 |
| 2 / 2 | Q2 | 18.833 | −522 | −495 |

Split at mechanical cell boundaries and, for P2 displacement, tetrahedral
faces. On each open interval the Q2 temperature restricted to a straight
line has degree at most six. Stress with the affine modulus has degree
at most twelve. Thirteen Gauss points integrate its square through degree
24. P1 temperature with P2 motion needs three points for degree four.
The output gives the
signed tensor mean on each interval and the length-weighted mean over
the path. Componentwise spatial standard deviations include both within-cell
variation and jumps of cell means. The path RMS is also componentwise.
An interval along a face leaves all whole-path statistics unresolved.
Tests integrate fully constrained heating analytically on a diagonal
and across a tetrahedral interface. With the original Q2 temperature,
doubling mechanical plane resolution changes the tilt by only 0.063 nrad
yet shifts mean σzz by 512 Pa. For P1/P2 the point and mean even change
in opposite directions. Neither local stress nor tilt is certified.

按力学网格单元面切分，P2 位移还需沿四面体分界切分。每段内 Q2 温场
沿直线最高六次，代入线性模量后应力最高十二次，平方最高二十四次，
采用十三点高斯积分。P1 温场配 P2 位移的应力平方最高四次，用三点。
沿线各应力分量的空间标准差包括段内变化及段间均值差，均方根也逐分量计算。
分别输出各段有符号应力张量均值与按长度加权的全线均值。一段沿界面
延伸则全线统计量未解。测试以全约束热胀的对角路径及跨四面体路径解析
积分为对照。保持原 Q2 温场，力学面内倍率翻倍时倾角仅变化 0.063 nrad，
平均 σzz 却变化 512 Pa。P1/P2 的点值与均值甚至反向变化。局部应力和
倾角都尚未获得误差保证。

### Restore pressure-dependent cooling / 恢复压力相关的散热

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_feedback
python -m benchmarks.fixture_feedback --mechanical-plane 2
python -m benchmarks.fixture_feedback --mechanical-layers 2
python -m benchmarks.fixture_feedback --plane 2
python -m benchmarks.fixture_feedback --method P1
PYTHONPATH=.:tests python -m unittest test_fixture_feedback test_fixture_transfer test_fixture_cuts
```

Start with the exact linear temperature under background cooling alone.
At each step, transfer the thermal field to the mechanical nodes, recompute
expansion, stiffness and contact, then cut the new pressure trace at both
meshes. Solve the Robin condition on the thermal grid using the local
temperature on that grid. The coefficient on the shoe is 2500 + 0.4 p
in W/(m² K), with p in Pa. The strip force still uses P2 subdivision depth
two or Q2 order twelve. The thermal integration uses order twelve on
the cut slices for both, so P1 can differ from the original coupled run.

Each entry reports the **current** tilt, outward power, pressure-induced
part and top inflow minus outflow, plus the largest nodal change to the
next thermal field. The default stop is 1e−9 K. On exhaustion the last
iterate remains in history with the overall result unresolved. The stress
line is the same one as above. All counts default independently to one.

| Method · 方法 | Doubled count · 加倍项 | Tilt · 倾角 (nrad) | Extra · 附加散热 (mW) | Mean σzz · 路径均值 (Pa) |
|---|---|---:|---:|---:|
| Q2 | None · 无 | 18.551 | 7.946 | −707 |
| Q2 | Mechanical plane · 力学面内 | 18.611 | 7.939 | −196 |
| Q2 | Mechanical layers · 力学厚度 | 20.838 | 7.896 | −1034 |
| Q2 | Thermal plane · 热学面内 | 18.402 | 7.946 | −847 |
| P1/P2 | None · 无 | 13.056 | 8.135 | −1005 |

The Q2 baseline agrees with the earlier condensed solve within 1e−6 nrad.
That comparison shares mechanical kernels. A separate uniform film
test uses the exact series resistance D/k + 1/h on both thermal meshes.
Restoring feedback still leaves the 20 nrad decision sensitive to
mechanical thickness. This single initial state does not test uniqueness.

从仅背景散热的解析线性温场出发，每步将温度传至力学节点，重算热胀、
刚度与接触，再按两套网格切分新压力分布。用热网格自身的局部温度求解
第三类边界，接触带换热系数为 2500 + 0.4 p，单位 W/(m² K)，压强 p
用 Pa。力学接触仍用 P2 细分深度二或 Q2 十二阶积分，热边界切片
统一用十二阶，故 P1 可能与原耦合算例有差异。

每步报告当前倾角、总散热、压力附加散热、顶面供热减散热，以及下一步
最大节点温度变化。默认按 1e−9 K 停止，耗尽步数保留历程并标为未解。
路径同上，四个网格参数各自默认一。基准 Q2 与原凝聚求解相差不到
1e−6 nrad，两者共用力学内核。另以均匀换热的串联热阻 D/k + 1/h
独立核对两种热网格。恢复反馈后，20 nrad 判定仍受力学厚度分层影响。
单一初值不能验证解的唯一性。

## Coupled refinement / 反馈下联合加密

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_coupled` runs
coarse, in-plane, thickness and joint refinement in that order. Both
fields use the same counts within each run. Use `--method P1` for linear
tetrahedral temperature with quadratic displacement. Set
`--plane 1 2 --layers 1 2 --path-m .018 .00271 .00041 .020 .00271 .00041`
to reproduce the default undeformed segment (m). The interaction equals
the joint change minus both individual changes. An unresolved path
suppresses stress differences while preserving available tilt results.

Q2 tilt in nrad is 18.551, 18.822, 20.146 and 20.338. The corresponding
line means of σzz in Pa are −707, −481, −1092 and −1007. The 20 nrad
decision remains open. These synthetic single-start differences give
neither a continuum bound nor evidence of uniqueness.

上方命令依次计算粗网格、仅面内、仅厚向和联合加密。每次热与力学使用相同
网格数，P1 指线性四面体温度配二次位移。路径端点用未变形坐标，单位米。
交互项为联合变化扣除两项单独变化。路径未解时仍保留倾角。Q2 合成倾角
依次为 18.551、18.822、20.146、20.338 nrad，路径平均 σzz 为
−707、−481、−1092、−1007 Pa。单初值、两档离散未给出连续体误差界
或唯一性证明，20 nrad 仍未决。

### More layers with the same footprint / 保持面内网格继续分层

```sh
export OPENBLAS_NUM_THREADS=1
for method in Q2 P1; do
    for n in 2 3 4; do
        python -m benchmarks.fixture_feedback --method "$method" --plane 2 --mechanical-plane 2 --layers "$n" --mechanical-layers "$n"
    done
done
```

Both solvers use 20 by 4 in-plane cells before tetrahedral subdivision.
The path runs from x = 18 to 20 mm at y = 2.71 and z = 0.41 mm.
Both endpoint locations stay fixed. Mean stresses are signed.

两种方法均固定面内 20 × 4 格，四面体另外细分。路径固定在 y = 2.71、
z = 0.41 mm，沿 x 从 18 到 20 mm。应力取有符号路径均值。

| Layers 层数 | Q2 tilt (nrad) | P1/P2 tilt (nrad) | Q2 σzz (Pa) | P1/P2 σzz (Pa) |
|---|---:|---:|---:|---:|
| 2 | 20.338 | 18.443 | −1007 | −645 |
| 3 | 20.411 | 19.109 | −1065 | −675 |
| 4 | 20.418 | 19.336 | −1063 | −666 |

From three to four layers Q2 changes by 0.0071 nrad, yet the two methods
still differ by 1.082 nrad at four layers. The 20 nrad decision and
local stress remain mesh sensitive. In-plane resolution and mechanical
contact integration have not been refined in this comparison.

从三层到四层，Q2 仅变动 0.0071 nrad，但四层时两种方法仍差 1.082 nrad。
20 nrad 判定及局部应力仍受网格影响。本组固定面内分辨率和力学接触积分。

### Reverse only the mechanical diagonal / 仅反向力学剖分

```sh
export OPENBLAS_NUM_THREADS=1
for depth in 2 3; do
    for layers in 3 4; do
        python -m benchmarks.fixture_feedback --method P1 --plane 2 --layers 4 --mechanical-plane 2 --mechanical-layers "$layers" --depth "$depth"
    done
    python -m benchmarks.fixture_feedback --method P1 --plane 2 --layers 4 --mechanical-plane 2 --mechanical-layers 4 --depth "$depth" --reverse-z
done
```

Keep the P1 heat grid at 20 × 4 × 4 and recompute cooling in each run.
Depth 0–5 subdivides each unilateral mechanical triangle into 4^depth
triangles. Heat integration keeps the same curved-cut rule. Reversing
the through-thickness tetrahedral diagonal leaves the mechanical face
triangles, pad windows, probes and heat grid unchanged. Within each
mechanical tetrahedron the nodal temperature is interpolated on its own
diagonal, so this changes both strain and local temperature approximation.
Path endpoints, shear signs and reported components remain in bench axes.
The default direction, depth two and four layers reproduce the previous
case. A single initial field does not establish uniqueness.

热网格固定为 20 × 4 × 4，每次重新计算散热反馈。深度取 0 至 5，
每个单侧接触三角形分成 4 的深度次方个子三角形，热积分保持曲线切分规则。
反转厚向四面体对角线时，接触面三角形、支承窗、测点和热网格保持不变。
力学单元内部按各自剖分插值节点温度，应变和局部温度近似都会变化。
路径端点、剪应力符号及各分量均回到台架系。默认方向四层深度二即上节
原工况。单初态不能证明唯一性。

### Where path variance comes from / 路径方差分解

For each component the complete path reports within_variance_Pa2,
the length-weighted mean of segment variances, and between_variance_Pa2,
the length-weighted variance of segment means. Their sum equals the
square of std_stress_Pa. A smooth linear stress across n equal segments
already gives a between fraction 1−1/n². A large fraction alone does
not identify a discontinuity. Missing segments suppress both totals.

完整路径按分量报告段内方差的长度加权平均与段均值的长度加权方差，单位
Pa²。两者之和为路径标准差的平方。即使应力连续且线性，等分 n 段时
段间占比也有 1−1/n²，不能据此认定应力跳变。有未解段时两项均不汇总。

### Comparison at fixed thermal resolution / 固定热网格对照

Use the six runs above. The last four columns concern σzz on the same
physical line. Variance contributions are rounded separately.

复算采用上方六组命令。末四列均为同一物理路径上的 σzz，方差两项分别取整。

| Mechanical layers 力学层数 | Reverse 反向 | Depth 深度 | Tilt nrad | Mean Pa | Std Pa | Within Pa² | Between Pa² |
|---:|---|---:|---:|---:|---:|---:|---:|
| 3 | No | 2 | 19.681889 | −676.66 | 1061.69 | 94427 | 1032768 |
| 3 | No | 3 | 19.692069 | −676.87 | 1061.71 | 94425 | 1032806 |
| 4 | No | 2 | 19.335987 | −666.26 | 1085.89 | 75122 | 1104038 |
| 4 | No | 3 | 19.346541 | −666.32 | 1085.97 | 75123 | 1104211 |
| 4 | Yes | 2 | 19.868718 | −1156.58 | 1274.41 | 101904 | 1522206 |
| 4 | Yes | 3 | 19.879376 | −1156.71 | 1274.49 | 101916 | 1522415 |

At four layers the depth change moves tilt by about 0.011 nrad in
either direction. Reversing the diagonal moves it by about 0.533 nrad
at either depth. All six heat balance discrepancies are below 4e−12 W.
The earlier four-layer Q2 value of 20.418 nrad is still on the other
side of 20 nrad. The threshold remains unresolved.

四层时，两种方向从深度二到三的倾角变化都约为 0.011 nrad。
两种深度下反转方向都改变约 0.533 nrad。六次热账差均小于 4e−12 W，
此前四层 Q2 的 20.418 nrad 仍在 20 nrad 的另一侧，不能据此判定。

### Hold the temperature interpolation fixed / 固定单元内温度插值

```sh
export OPENBLAS_NUM_THREADS=1
for p in 2 3; do
    for direction in '' '--reverse-z'; do
        python -m benchmarks.fixture_feedback --method P1 --trilinear --plane 2 --layers 4 --mechanical-plane "$p" --mechanical-layers 2 $direction
    done
done
PYTHONPATH=.:tests python -m unittest test_fixture_trilinear
```

The synthetic fixture still solves heat on P1 tetrahedra and samples
their temperatures at mechanical vertices. With `--trilinear`, each
mechanical brick uses its eight corner temperatures for a single Q1
field across all six P2 displacement tetrahedra. Reversing the diagonal
preserves that field for identical vertex data. The coupled runs above
recompute cooling, so the vertex data can still change. Increasing p
from 2 to 3 changes both the displacement space and the sampling of the
fixed 20 × 4 × 4 heat grid. Neither change bounds the continuum error.

A six-point Jacobi rule per collapsed coordinate integrates the volume
polynomials through degree ten, including the temperature-dependent
modulus and expansion law. Seven Gauss points per path segment cover
the squared stress through degree twelve using the nominal local
material constants. The tests use independent simplex moments for
thermal virtual work and polynomial moments on a skew line for σzz.
The affine-temperature comparison shares the contact solver.

热场仍采用 P1 四面体，在力学顶点采样。启用 `--trilinear` 后，每个
力学砖块的六个 P2 位移单元共享八角点定义的三线性 Q1 温场。节点温度
相同时反转对角线不改变温场。上述耦合复算仍会更新散热，节点温度可能
随之改变。面内 p 从 2 增至 3 同时改变位移空间和对固定 20 × 4 × 4
热网格的采样，不能据此推断连续体误差界。

体积分在每个塌缩坐标用六点 Jacobi 公式，覆盖含变模量和热膨胀律的
十次多项式。路径采用标称局部材料常数，每段七点高斯积分覆盖十二次
应力平方。独立对照包括单纯形矩核验热虚功与斜线多项式矩核验 σzz。
线性温场的新旧装配对照共用接触求解器。

For path cut enumeration only, a scaled endpoint within eight machine
epsilons of an integer plane (relative to the sum of absolute coordinate
terms, with unit floor) is treated as on the plane. For example, 18 mm
over 20 mm times 30 can land one float below 27. This used to produce
a spurious unresolved first segment at p=3. Probe positions and the
strict interior test are unchanged. Paths lying on a face remain unresolved.

仅在枚举路径切点时，把与整数面相差不超过八倍机器精度的端点按在面上处理，
尺度取各坐标项绝对值之和与 1 的较大值。18 mm 除以 20 mm 再乘 30
可能落在 27 的前一个浮点数，曾导致 p=3 首段虚假未解。采样点和严格
内部判据不变，沿界面的路径仍未解。

### A prescribed trilinear field / 指定三线性温场

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_diagonals
```

Prescribe ΔT = 0.1z − 0.05xy(1−z) K in unit-box coordinates. All four
runs use the same vertices, stops, gap and path without a heat solve.
Q1 reproduces the polynomial exactly, with volume mean 0.04375 K.
For P1 let a, b, c be the reciprocal cell counts along x, y, z.
The volume mean of interpolated xy(1−z) equals
1/8 + [ab ± (ac + bc)]/24, using minus for the original and plus for
the reversed diagonal. To derive it, round each fractional coordinate up
when greater than one shared uniform threshold U. The probabilities
of the four rounded corners are the P1 barycentric weights. Averaged
over a uniform location at fixed U, x and y have means 1/2 + a(1/2−U)
and 1/2 + b(1/2−U). The mean of 1−z is 1/2 ± c(1/2−U).
Multiply these conditional means and integrate over U. Compare with
mean_delta_K from direct element averages. This verifies the temperature
moment only. The mechanics share the same contact solver.

取单位盒坐标，指定 ΔT = 0.1z − 0.05xy(1−z) K。四次计算共用顶点、
支承、间隙和路径，不求解热反馈。Q1 精确再现该多项式，体均值
0.04375 K。设三方向网格数的倒数依次为 a、b、c。P1 对 xy(1−z)
插值后的体均值为 1/8 + [ab ± (ac + bc)]/24，原向取负，反向取正。
令三个小数坐标共用均匀随机阈值 U，超过即向上取整，选到四个顶点的
概率就是 P1 重心权重。固定 U 时均匀位置对应的 x、y、1−z 条件均值
分别为 1/2 + a(1/2−U)、1/2 + b(1/2−U)、1/2 ± c(1/2−U)。
三者相乘再对 U 积分即得。用逐单元均值 mean_delta_K 对照，
仅验证温度矩，力学仍共用接触求解器。

### Comparing the two controls / 对比两种控制条件

For the prescribed field above with a 20 × 4 × 2 mechanical grid,
reversing the diagonal shifts tilt from −107.293253 to −103.231564 nrad
with P1 temperature, and from −104.945372 to −105.002202 nrad with Q1.
For coupled cooling, use the preceding trilinear feedback loop instead.
The default path runs along x from 18 to 20 mm at y = 2.71 mm and
z = 0.41 mm. The following values use two mechanical layers.

指定温场下，20 × 4 × 2 力学网格反向前后的倾角差绝对值从 P1 温场的
4.062 nrad 降到 Q1 的 0.057 nrad。下表改用前述三线性反馈命令与两层
力学网格，沿默认路径对 σzz 取长度加权均值与标准差。

| Plane p / 面内倍率 | Reverse z / 反向 | Tilt / 倾角 (nrad) | Mean / 均值 (Pa) | Std / 标准差 (Pa) |
|---|---|---:|---:|---:|
| 2 | no / 否 | 20.270456 | −776.26 | 886.22 |
| 2 | yes / 是 | 20.278029 | −896.28 | 923.89 |
| 3 | no / 否 | 20.274925 | −1060.22 | 779.45 |
| 3 | yes / 是 | 20.266237 | −895.00 | 763.92 |

At p = 3 the tilt difference stays below 0.009 nrad while mean stress
differs by about 165 Pa. The spread across these four tilts does not
cover thickness, heat grid or element family error. The 20 nrad
decision remains open. These are synthetic numerical comparisons.

面内倍率 3 时倾角差小于 0.009 nrad，平均应力却仍差约 165 Pa。
四个倾角的离散范围未包括厚度、热网格与单元类型误差。20 nrad 判断
仍未决。仅为合成数值对照。

### Traction along an oblique cut / 斜路径截面应力

```sh
python -m benchmarks.fixture_feedback --method P1 --trilinear --reverse-z --path-m .018 .00271 .00041 .020 .00295 .00059
```

At each integration point take the unit path tangent n as the normal of
a local section. Project σn onto n before computing the signed mean and
standard deviation of normal stress. The shear output is the RMS length
of the remaining traction vector. These three scalars are unchanged by
reversing the path or reflecting both the field and path together.
An incomplete path has no aggregate estimate. This is line sampling,
without integration over the section area.

取单位路径切向为局部截面法向，积分点先将应力张量乘以法向，再投影。
mean_normal_Pa 和 std_normal_Pa 是有符号正应力的均值与标准差，
rms_shear_Pa 是剩余切应力矢量模的均方根。逐点投影保留分量相关性，
路径反向不改变这些量。缺段不报总体数值。沿线取样，未做截面积分。

### Crossing the example threshold / 加厚向网格后跨越示例门槛

```sh
export OPENBLAS_NUM_THREADS=1
for direction in '' '--reverse-z'; do
    python -m benchmarks.fixture_feedback --method P1 --trilinear --plane 2 --layers 4 --mechanical-plane 2 --mechanical-layers 3 $direction
done
```

At 4f09375, holding plane multiplier 2 and changing the mechanical
thickness from two to three layers takes the original and reversed tilts
to 19.866014 and 19.900989 nrad. On the default path the corresponding
σzz means are −938.17 and −1013.76 Pa, with standard deviations 1345.83
and 1171.83 Pa. Both heat balance errors are below 4e−12 W. The
mechanical interpolation points and coupled temperatures can change
with thickness refinement. This is a sensitivity check.

固定面内倍率 2，力学厚向从两层改为三层时，原向和反向的倾角都从
20 nrad 以上降到以下。热账误差均小于 4e−12 W。默认路径 σzz 的
均值分别为 −938.17 和 −1013.76 Pa，标准差为 1345.83 和 1171.83 Pa。
厚向加密也改变温场取样位置，反馈会改变温度，尚不能据此判定收敛。

### Frozen cooling and nested grids / 冻结散热与嵌套网格

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_sampling
python -m benchmarks.fixture_sampling --reverse-z
python -m benchmarks.fixture_sampling --plane 1 --plane-factor 2 --layer-factor 1
```

The first two synthetic runs share the same original-diagonal feedback
problem with a 20 × 4 × 4 P1 heat grid and 20 × 4 × 2 P2 mechanical grid.
Freeze the converged thermal iterate. The three rows use the requested
mechanical diagonal throughout, including the coarse row.

1. **coarse** samples the frozen P1 field at coarse mechanical vertices
   and interpolates Q1 inside each brick.
2. **held** evaluates that Q1 field on a nested mechanical grid. Each fine
   brick lies inside one coarse brick, so Q1 interpolation reproduces the
   field everywhere. This change includes mechanical contact discretization.
3. **resampled** samples the original P1 field at the fine vertices and
   uses Q1 again. Only the temperature representation changes from held.
   The maximum absolute difference occurs at a fine vertex because the
   difference is trilinear on each fine brick.

The last command isolates in-plane refinement on a separate, smaller
source. Use positive integer refinement factors. None of the fine runs
updates the cooling law. Compare the oblique cut from (18, 2.71, 0.41)
to (20, 2.95, 0.59) mm along the same line in the undeformed fixture.
An unresolved source leaves the row list empty. Inspect each path for
incomplete coverage before comparing traction. These comparisons share
the mechanical solver and provide no continuum error bound.

前两条命令共用原方向的反馈问题，热网格为 20 × 4 × 4，力学网格
为 20 × 4 × 2。冻结收敛时的 P1 温场。三行均采用命令指定的力学
剖分方向。coarse 在粗力学顶点采样并用 Q1 插值。held 将此 Q1 场
延拓到嵌套细网格。每个细砖块都在一个粗砖块内，故温场处处保持，
力学变化包含接触离散。resampled 在细顶点重新取 P1 温度后用 Q1
插值，与 held 仅差热采样。二者在每个细砖内的差仍是三线性函数，
绝对值最大值可在顶点取得。

末条命令使用另一套较小的源问题单独改变面内分辨率。加密倍数须为
正整数。细网格不更新散热。比较未变形夹具中从 (18, 2.71, 0.41)
到 (20, 2.95, 0.59) mm 的同一条斜线。源迭代耗尽时结果行为空，
比较前还需检查各路径是否完整。各行共用力学求解器，仅作合成数值
对照，不能据此给出连续体误差界。

### Restart pressure cooling / 恢复压力散热

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_sampling --plane 1 --layers 1 --thermal-layers 2 --recouple
```

The optional fourth row starts the fine mechanical feedback loop from
the same frozen P1 temperatures as the resampled row. The first restarted
tilt should reproduce that row. Inspect `restart.history` for the thermal
mismatch and heat balance. Each entry of `changes_from_previous` subtracts
the preceding row, in order. With a 10 × 2 × 2 thermal grid, the synthetic
tilt goes from 16.412260 to 18.325090, 17.656601 and 17.660263 nrad.
The corresponding changes of oblique mean normal stress are +34.61,
+27.19 and −0.41 Pa. With reverse_z the original temperature source
remains the default orientation, and the restarted solve uses reversed
mechanics. The comparison follows one iteration path. It cannot rule out
other fixed points or estimate continuum error. Missing final convergence
leaves earlier results intact.

可选第四行以重采样行使用的同一冻结 P1 温场启动细力学网格反馈。
重启首步倾角应重现重采样行，逐步温差与热账见 restart.history。
changes_from_previous 按顺序减前一行。热网格 10 × 2 × 2 时，
合成倾角从 16.412260 依次变为 18.325090、17.656601 和 17.660263 nrad。
斜向正应力均值依次变化 +34.61、+27.19、−0.41 Pa。反向选项仍使用原向
温场源，重启时取反向力学。仅跟随一条迭代路径，不能排除其他不动点或
估计连续体误差。末步未收敛时保留此前各行。

### Four layers with live cooling / 四层反馈复算

```sh
export OPENBLAS_NUM_THREADS=1
for flag in '' --reverse-z; do
  python -m benchmarks.fixture_feedback --method P1 --trilinear --plane 2 --layers 4 --mechanical-plane 2 --mechanical-layers 4 --path-m .018 .00271 .00041 .020 .00295 .00059 $flag
done
python -m benchmarks.fixture_sampling --plane 1 --plane-factor 3 --layer-factor 1
```

At a83e690, both meshes have 20 × 4 × 4 cells before tetrahedralization.
Use the default initial field in each orientation. The oblique path is
fixed in bench coordinates. Both balances close within 2.8e−12 W.

在 a83e690 上，热与力学均取 20 × 4 × 4 格再剖分，两种方向均从默认初场
开始，斜线固定在台架坐标系。热账差均小于 2.8e−12 W。

| Mechanical diagonal / 力学方向 | Tilt / 倾角 (nrad) | Mean normal / 平均正应力 (Pa) | Normal SD / 正应力标准差 (Pa) | Shear RMS / 切应力均方根 (Pa) |
|---|---:|---:|---:|---:|
| Default / 原向 | 19.461875 | 463.16 | 733.44 | 448.39 |
| Reversed / 反向 | 19.497380 | 751.99 | 339.53 | 587.85 |

In a separate frozen case at d1cd532 with a 10 × 2 × 4 thermal mesh,
changing the mechanical grid from 10 × 2 × 2 to 30 × 6 × 2 changes
tilt from 19.051076 to 18.789181 nrad. Resampling the source gives
19.022374 nrad. Opposing changes make the net tilt look stable.
The corresponding normal means are 832.43, 784.29 and 623.26 Pa.
The 20 nrad decision remains unresolved across thermal sampling choices.

另在 d1cd532 冻结 10 × 2 × 4 热网格，力学从 10 × 2 × 2 加密到
30 × 6 × 2，倾角从 19.051076 变为 18.789181 nrad，重采样后为
19.022374 nrad。两步变化部分抵消，斜向正应力均值依次为 832.43、
784.29、623.26 Pa。改变温场采样仍会影响 20 nrad 判断，继续保留未决。

## Crossed spatial fields / 交叉细分下的空间场

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_cross
python -m benchmarks.fixture_cross --held
```

Freeze one synthetic 20×4×4 P1 thermal solution after pressure feedback
(300.1 K top, 299.02 K bath, 17.21 nm gap). Sample it at each mechanical
grid's vertices and use Q1 within bricks. With `--held`, prolong only the
coarse Q1 field. The four P2 solves use the same gap and stop depth 2.
Cooling stays frozen. Along the bench line from (18, 2.71, 0.41) to
(20, 2.95, 0.59) mm, compare temperature rise relative to 300 K,
displacement and unsmoothed stress at the same 56 points. Inspect
`points_m`, `source_delta_K`, `normalized_weights` and each row's `samples`.

| Mechanical grid / 力学网格 | Resampled tilt / 重采样 nrad | Held tilt / 保持 nrad |
|---|---:|---:|
| 10×2×2 | 20.050250 | 20.050250 |
| 20×4×2 | 20.272067 | 19.815278 |
| 10×2×4 | 19.111957 | 20.262806 |
| 20×4×4 | 19.461875 | 20.014610 |

Subtract fields before taking the length-normalized RMS, using Euclidean
and Frobenius norms. Split at all four sets of tetrahedral cuts. Seven
Gauss points per piece integrate squared differences through degree 12
for this material law, up to floating point error. Interaction means both
minus plane minus thickness plus base. Resampling gives +0.128101 nrad
interaction and RMS changes of 0.15224 mK, 11.3005 pm and 1276.93 Pa.
Holding gives −0.013224 nrad and still 1210.44 Pa. The two fine-grid
readings straddle 20 nrad. This leaves the decision unresolved. One line
and two levels cannot establish whole-body convergence or error bounds.

合成夹具顶面 300.1 K，浴温 299.02 K，间隙 17.21 nm。冻结压力反馈后的
20×4×4 P1 热解。默认向每个力学网格顶点重采样并在砖内作 Q1 插值，
`--held` 只延拓粗网格 Q1 温场。四次 P2 求解保持止挡积分深度 2，
不再更新散热。实验台坐标从 (18, 2.71, 0.41) 到 (20, 2.95, 0.59) mm，
在相同的 56 点输出相对 300 K 温升、位移及未平滑应力。按四组四面体
切点分段，先求场差再沿线取均方根，向量用欧氏范数，张量用 Frobenius
范数。此材料律下平方差至多十二次，每段七点高斯积分仍有浮点误差。
双细减去两项单细再加粗解，重采样给出交互倾角 +0.128101 nrad，
场差均方根 0.15224 mK、11.3005 pm 和 1276.93 Pa。保持温场时交互倾角
−0.013224 nrad，应力交互项仍为 1210.44 Pa。两种双细读数分居 20 nrad
两侧，判定未决。单线两档不能证明全域收敛或给出误差界。

## Start with and without contact / 接触与脱开初值

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_seeds
python -m benchmarks.fixture_seeds --reverse-z
```

Repeat the four mechanical grids above with live pressure feedback on the
same 20×4×4 thermal mesh. Reflect only mechanical tetrahedra in the second
command. Each JSON line keeps both iterations, final nodal temperatures
relative to 300 K, and the oblique stress path when available. The uniform
300.1 K start gives free expansion and zero extra cooling at the shoe.
The linear start from 299.9 K below to 300.1 K above initially adds about
26 mW. These are initial guesses for a steady solve, not time histories.

For 10×2×2 mechanics the two starts finish within 8.1e−10 K at all
thermal nodes in each orientation. The standard and reversed solutions
give 20.055998 and 19.946877 nrad, with mean normal stresses 820.24 and
970.63 Pa. At 20×4×2 the tilts are 20.270456 and 20.278029 nrad.
At 10×2×4 they fall to 19.113699 and 19.081858 nrad.
Reversing the diagonal can move the coarse result across 20 nrad.
Inspect `gradient_minus_uniform` before attributing discrepancies to a
different solution branch. Two starts and the default 1e−9 K iteration
criterion cannot establish uniqueness, stability or spatial convergence.
Use `--max-steps 1` to inspect exhausted iterations without a final contrast.

沿用上面的四种力学网格和同一 20×4×4 热网格，每次恢复压力散热反馈。
第二条命令只反向力学四面体。逐行输出两组迭代、相对 300 K 的节点终温及
可用的斜线路径应力。均温 300.1 K 初值自由膨胀，止挡无额外散热。
从底面 299.9 K 线性升至顶面 300.1 K 的初值使止挡起初多散热约 26 mW。
这些是稳态求解的初值，没有模拟瞬态。

力学网格 10×2×2 时，两种剖分方向各自从两初值所得终温之差均小于
8.1e−10 K。正反向倾角分别为 20.055998、19.946877 nrad，斜线平均正应力
820.24、970.63 Pa。20×4×2 时倾角为 20.270456、20.278029 nrad。
10×2×4 时降至 19.113699、19.081858 nrad。仅剖分方向就能改变粗网格
在 20 nrad 处的判断。可查
`gradient_minus_uniform` 复核初值影响。两种初值及默认 1e−9 K 迭代判据
不能证明唯一性、稳定性或空间收敛。`--max-steps 1` 可查看未收敛记录，
此时保留历程而不比较终值。

## Refine the thermal grid at fixed heater power / 固定热源细化热网格

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_source --heater-W 1e-5
```

On z=0 add the synthetic inward flux 2Px/(L²W) W/m² over the entire
rectangle, with P=10 µW. Its integral and first moments are P and
P(2L/3,W/2,0). Each mesh integrates this load against its own thermal
basis. The top stays at 300.1 K. The bath and pressure law are unchanged.
`total_W` measures outward cooling. The balance adds the heater and the
top reaction before subtracting cooling. Set P to zero for the previous
case. Hold mechanics at 10×2×2, reflect only its tetrahedra, and restart
each orientation from both temperatures above.

在 z=0 的整个矩形叠加合成向内热流 2Px/(L²W) W/m²，功率 P=10 µW，
一阶矩 P(2L/3,W/2,0)。每种热网格用自身基函数积分该载荷。顶面保持
300.1 K，热浴和压力律不变。`total_W` 为向外散热，热账先加热源和
顶面反力热流再扣除散热。P 取零可复算前例。固定力学网格 10×2×2，
仅反向力学四面体，各用上面两种初温重启。

| Thermal grid / 热网格 | Tilt / 倾角 (nrad) | Reflected / 反向 (nrad) |
|---|---:|---:|
| 20×4×4 | 20.075158 | 19.966050 |
| 40×8×4 | 20.477836 | 20.369514 |
| 20×4×8 | 20.747425 | 20.641810 |
| 40×8×8 | 21.279122 | 21.171702 |

Uniform starts are tabulated. Final nodal temperatures from the two
starts differ by less than 8.1e−10 K within each pair. On 40×8×8
the oblique mean normal stresses are 852.65 and 969.13 Pa.
Compare `source_delta_K` with `path.samples` at the original 56 points.
The largest P1 to mechanical Q1 temperature discrepancy there reaches
2.522 mK. Samples include bench displacement and stress. The original
weights need not resolve reflected stress jumps. Use the separately
split path for integrated stress. The coarse reversal crosses 20 nrad.
These runs establish neither uniqueness nor a mesh error bound.

表中采用均温初值，每对初值的终温节点差均小于 8.1e−10 K。40×8×8
时斜线平均正应力为 852.65 和 969.13 Pa。用原 56 点比较
`source_delta_K` 和 `path.samples`，P1 与力学 Q1 温场最大点差达
2.522 mK。逐点保留实验台系位移和应力。反向后原权重未必能分辨
应力跳变，积分应力按各自路径切分。粗网格反向跨越 20 nrad，
判定未决，未证明唯一性或网格误差界。

## Cross thermal and mechanical grids / 热网格与力学网格交叉

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_paired
python -m benchmarks.fixture_paired --reverse-z
```

Keep the 10 µW heater and both starts. Cross 20×4×4 → 40×8×8 thermal
refinement with 10×2×2 → 10×2×4 mechanics. To study in-plane mechanical
refinement at fixed thickness, add `--refine-plane`. Each solve restores
pressure feedback. Inspect `rows` for individual histories and both
`uniform.interaction` and `gradient.interaction` for the mixed difference
(both − thermal − mechanical + base). The following uses uniform starts.

固定 10 µW 热源，各用两种初值重启。热网格 20×4×4 → 40×8×8
与力学网格 10×2×2 → 10×2×4 交叉。也可加 `--refine-plane`
固定厚度改为面内力学加密。每次重算压力反馈。查看 `rows` 历程及
`uniform.interaction` 和 `gradient.interaction` 的混合差分
（双细减去两项单细再加粗解）。下表为均温初值结果。

| Tilt / 倾角 (nrad) | Base / 粗 | Thermal / 热细 | Mechanical / 力细 | Both / 双细 | Interaction / 交互 |
|---|---:|---:|---:|---:|---:|
| Standard / 正向 | 20.075158 | 21.279122 | 19.132941 | 20.004954 | −0.331951 |
| Reflected / 反向 | 19.966050 | 21.171702 | 19.101106 | 19.970597 | −0.336162 |

In the reflected case adding the two separate changes predicts 20.306759
nrad, over the threshold. The actual joint refinement is below it. The
two orientations still disagree at 20 nrad. The discrete RMS interaction
over the same 56 stations is 5.135 / 6.920 µK in P1 temperature,
169.201 / 168.044 µK in Q1 temperature, 4.907 / 4.235 pm in displacement
and 406.24 / 391.07 Pa in stress. Form differences before taking norms.
Only mean normal stress uses orientation-specific path integration.
An incomplete run invalidates just the contrasts that depend on it.

反向时将两项独立变化相加预测 20.306759 nrad，双细实算却低于
20 nrad。两方向仍跨门槛，未决。在同一 56 点先作差再取范数，
正反向离散均方根交互项分别为 P1 温度 5.135 / 6.920 µK，Q1 温度
169.201 / 168.044 µK，位移 4.907 / 4.235 pm，应力 406.24 / 391.07 Pa。
仅平均正应力使用各方向独立路径积分。某次未完成只影响依赖它的比较。

## Change only the temperature driving extra cooling / 只改额外散热温度

```sh
export OPENBLAS_NUM_THREADS=1
for side in '' --reverse-z; do
    python -m benchmarks.fixture_cooling $side
    python -m benchmarks.fixture_cooling $side --mechanical-cooling
done
```

Use the 10 µW heater above with 40×8×8 thermal and 20×4×4 mechanical
grids. By default the pressure-dependent cooling samples P1 thermal
temperatures. The switch samples the mechanical Q1 field at the same
quadrature points on z=0 at every iteration. The background film still
uses P1. Both cases apply the heat load through the original thermal
basis H. With Q1 readout G (including transfer to mechanical nodes) and
integrated pressure conductances C, the extra matrix is Hᵀ diag(C) G.
It can be nonsymmetric. This synthetic comparison probes sensitivity to
interpolation. It gives no stability or physical accuracy guarantee.

For each Q1 iteration, `fixed_pressure_change_W` is Q1 minus P1 extra
power evaluated on the same current temperature vector and pressure.
To compare coupled solutions subtract the final `extra_W` of the control
from that of the variant for the same start and orientation. Both rows
retain nodal temperatures, 56 stations and path stresses on convergence.

沿用 10 µW 热源，热网格 40×8×8，力学网格 20×4×4。默认按 P1 热场计算
压力相关散热。加开关后每轮在 z=0 的相同积分点读取力学 Q1 温度。背景
散热仍用 P1，热流仍按热基函数 H 分配。G 包含传到力学节点再作 Q1
插值，C 为积分后的压力相关热导，额外矩阵 Hᵀ diag(C) G 可不对称。
此合成试验用于检查插值敏感性，不保证稳定性或物理准确性。

每轮 `fixed_pressure_change_W` 为用当前温度向量和压力计算的 Q1 减 P1
额外功率。全反馈差值应比较相同初态和剖分方向各自收敛后的 `extra_W`。
收敛后保留节点温度、56 个测点及路径应力。

| Mechanical / 力学 | Direction / 方向 | P1 tilt / 倾角 (nrad) | Q1 tilt / 倾角 (nrad) | Fixed at Q1 / 固定终压 (µW) | Coupled / 全反馈 (µW) |
|---|---|---:|---:|---:|---:|
| 20×4×4 | Standard / 正 | 20.187788 | 20.188565 | +4.704 | +4.545 |
| 20×4×4 | Reflected / 反 | 20.224566 | 20.225358 | +4.691 | +4.532 |
| 10×2×4 | Standard / 正 | 20.004954 | 20.005330 | −0.459 | −0.590 |
| 10×2×4 | Reflected / 反 | 19.970597 | 19.971033 | −0.488 | −0.617 |

Uniform starts. Add `--mechanical-plane 1` for the last two rows.
The power change reverses sign with mechanical refinement. The two
directions still straddle 20 nrad on the coarser grid. This remains
unresolved despite the small change in tilt with the cooling model.

表用均温初值。末两行加 `--mechanical-plane 1`。力学加密使额外功率
差反号。虽散热取温改变引起的倾角变化很小，较粗网格两方向仍分居
20 nrad 两侧，判定未决。

## Is conservative heat return dissipative? / 守恒回传是否耗散？

```sh
export OPENBLAS_NUM_THREADS=1
for side in '' --reverse-z; do
    python -m benchmarks.fixture_cooling --mechanical-plane 1 --mechanical-cooling --adjoint $side
done
```

At each pressure update the new switch sends shoe heat back with Gᵀ.
This preserves total heat and first moments since G reproduces constants
and linear coordinates. For thermal perturbations v the extra quadratic
form is now Σ Cᵢ (Gv)ᵢ² ≥ 0. Background cooling and the heater still use H.
At the final iterate, `frozen` compares both return rules at the **same**
pressure and Q1 flux. Inspect minimum eigenvalues of the symmetric parts
on the combined shoe support (extra terms) and all unconstrained nodes
(total including conduction and background). Units are W/K in Euclidean
nodal coordinates. The residual is for the total eigenpair. These tests
exclude pressure derivatives and do not establish nonlinear stability.

新增开关在每轮按 Gᵀ 回传鞋面散热。G 再现常数和线性坐标，因此保持
总功率及一阶矩。扰动 v 的额外二次型为 Σ Cᵢ (Gv)ᵢ² ≥ 0。背景散热和
加热仍用 H。末次迭代的 `frozen` 在相同压力和 Q1 热流下对比两种
回传。分别取两法鞋面节点并集上的额外项、以及全部自由节点上含导热
和背景散热的总算子，计算对称部分的最小特征值（节点欧氏坐标，
W/K）。残差针对总算子特征对。未含压力导数，不能据此证明非线性稳定。

In this synthetic case, standard / reflected, the mixed extra minima
are −0.406822 / −0.406214 mW/K. Both total minima exceed 3.15 mW/K
for either return. Adjoint feedback gives 26.643922 / 26.581602 nrad
from both starts (maximum terminal difference <1.14 nK). The transfer
samples just six mechanical corners on the shoe, so the transpose
concentrates heat there on this nested grid. Conservation and dissipation
alone cannot settle the 20 nrad decision.

合成正反向混合额外项最小值 −0.406822 / −0.406214 mW/K，两种回传下
总算子最小值均超过 3.15 mW/K。伴随回传双初态均得 26.643922 /
26.581602 nrad，终温差小于 1.14 nK。该嵌套网格只在鞋面六个力学角点
取温，转置使散热集中到这些点。守恒与耗散仍不足以判定 20 nrad。

## Project the full shoe trace / 投影整个鞋面温场

```sh
export OPENBLAS_NUM_THREADS=1
for side in '' --reverse-z; do
    python -m benchmarks.fixture_cooling --mechanical-plane 1 --mechanical-cooling --adjoint --project-shoe $side
done
```

Change only the Q1 trace used by extra cooling and its transpose.
The mechanical volume still takes corner temperatures. On the entire
nominal shoe, including detached parts, project the P1 trace H onto
bilinear functions Q using P = (Qᵀ W Q)⁻¹ Qᵀ W H, where W holds common
triangle area weights. At pressure points G = Qₚ P. The adjoint Gᵀ
retains power and first moments but its weights can be negative.
`frozen.adjoint.negative_W` sums negative nodal contributions to outward
shoe power. This is a diagnostic of the discretization, not evidence for
a physical reversal. `loaded_nodes` counts exactly nonzero contributions.

只改额外散热的 Q1 温度迹和转置回传。力学体温度仍取角点。用共同
三角积分面积权重 W，在包含脱开区的整个标称鞋面将 P1 温度迹 H
投影到双线性 Q 空间。P = (Qᵀ W Q)⁻¹ Qᵀ W H，压力点取 G = Qₚ P。
伴随 Gᵀ 仍保总功率及一阶矩，但权重可负。`frozen.adjoint.negative_W`
合计鞋面向外功率的负节点贡献。这是离散诊断，不能据此推断物理热流
反向。`loaded_nodes` 计数严格非零项。

In the same synthetic case, 45 nodes receive heat loads. Negative
contributions total −0.67081 / −0.67040 mW, with net outward shoe power
7.92333 / 7.92175 mW. Both starts give 19.859012 / 19.824899 nrad,
below 20 nrad despite both point-sampled adjoint results exceeding it.
The limit is unresolved.

同一合成算例正反向各有 45 个受载节点，负项合计 −0.67081 / −0.67040 mW，
鞋面净散热 7.92333 / 7.92175 mW。双初态均得 19.859012 / 19.824899 nrad，
低于 20 nrad，与角点取温伴随回传的两项判断相反，仍未决。

## Refine just the boundary readout / 单独细化边界取温

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2 4; do
    for side in '' --reverse-z; do
        python -m benchmarks.fixture_cooling --mechanical-plane 1 --mechanical-cooling --adjoint --trace-plane "$n" $side
    done
done
```

Keep the 40×8×8 thermal mesh, 10×2×4 mechanics and 10 µW heater.
Read P1 temperatures at corners of a separate 10n×2n boundary
grid. Interpolate bilinearly at the shoe quadrature points and apply
the transpose to the resulting watts. Both maps use nonnegative
weights and reproduce affine data. Thus nonnegative cooling at the
quadrature points cannot create negative nodal loads. The fixed
pressure form remains positive semidefinite. Nested grids use exact
node indices to avoid counting roundoff loads. The common subdivision
uses the least common multiple of all three planar factors. It stays
fixed here but can grow rapidly for coprime counts.

热网 40×8×8、力学网格 10×2×4、热源 10 µW 不变。另设 10n×2n
边界网，在角点取 P1 温度，再双线性插值到鞋面积分点，以转置回传
各点瓦数。两步均用非负权重并再现仿射场，积分点散热均非负时不会
产生负节点载荷，固定压力二次型仍半正定。嵌套网用精确节点编号，
避免将舍入微量计入受载点数。公共积分剖分取三种面内因子的最小
公倍数，本例保持不变，互质时可能迅速增大。

With n=2 the two starts give 22.092660 / 22.047631 nrad, standard /
reflected. For n=4 they give 20.031305 / 20.000645 nrad. Neither
case has negative nodal returns. Even when the readout grid shares
thermal nodes, Q1 and P1 differ within a cell. The reflected P1
control above is below 20 nrad. This synthetic threshold remains
unresolved.

n=2 时双初态正反向均为 22.092660 / 22.047631 nrad。n=4 得
20.031305 / 20.000645 nrad。两档均无负节点回传。即便取温网与
热网节点重合，单元内部 Q1、P1 仍有差异。上文反向 P1 对照低于
20 nrad，此合成门槛仍未决。

## Hold integration cuts fixed / 固定积分分区

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_trace_holdout --trace-planes 8 4 0
python -m benchmarks.fixture_trace_holdout --trace-planes 8 4 0 --gradient
```

Use the reflected mesh above and the same 80×16 integration partition
for every readout. Trace 0 uses direct P1 temperatures and P1 return.
Positive counts use the independent Q1 grid and its transpose. Each
line retains the run or an unresolved result. The cuts must partition
all three grids. Add `--no-reverse-z` to inspect the standard direction.

On the uniform start, Q1 with 40×8 cells gives 20.000645213 nrad,
changing by less than 1e−8 nrad when only the integration partition is
doubled from 40×8. Doubling the readout grid as well gives 19.978065336
nrad, across the limit. P1 gives 19.970596593 nrad. This isolates a
readout sensitivity at fixed volume resolution. The remaining gap to
P1 does not bound continuum error.

沿用上节反向网格，所有取温规则共用 80×16 积分分区。0 表示直接
P1 取温和回传，正整数表示独立 Q1 网格及转置回传。逐行保留
计算或未决。分区须兼容三种网格。加 `--no-reverse-z` 复算正向。

均温初值下只把积分分区从 40×8 加倍，40×8 Q1 得 20.000645213 nrad，
变化小于 1e−8 nrad。取温网也加倍后降至 19.978065336 nrad，跨过
门槛。P1 为 19.970596593 nrad。这里只分离了固定体网格下的取温
敏感性，剩余 P1 差异无法约束连续体误差。

## Does refinement act the same on both diagonals? / 两个方向的加密效果相同吗？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_trace_holdout --no-reverse-z --trace-planes 8 4 0
python -m benchmarks.fixture_orientation
```

On the standard mesh the P1 control gives 20.004954 nrad. The second
command compares the 40×8 and 80×16 Q1 traces on both diagonals.
The partition is their common refinement with both volume grids.
Use `--gradient` for the second start, `--mechanical-plane` to change
in-plane resolution and `--mechanical-layers` for thickness. Coprime
factors can make the common partition expensive. Samples remain at
the 56 bench stations above, even if the new elements cut the path
differently. An unresolved station or solve marks dependent results.

正向 P1 为 20.004954 nrad。第二条命令交叉比较 40×8 及 80×16 Q1
取温网和两个力学剖分方向，积分分区同时细分两体网及两取温网。
`--gradient` 切换梯度初值，`--mechanical-plane` 和
`--mechanical-layers` 分别改变力学面内及厚度分辨率。互质因子会使
公共分区开销增大。即便新单元与路径交点变化，仍取前述 56 个基准点。
未决测点或求解会标记相应的未决结果。

| Uniform start / 均温初值 | Tilt / 倾角 (nrad) | Path mean normal stress / 路径平均正应力 (Pa) |
|---|---:|---:|
| 40×8 standard / 正 | 20.031305 | 605.19 |
| 80×16 standard / 正 | 20.011502 | 613.01 |
| 40×8 reflected / 反 | 20.000645 | 737.46 |
| 80×16 reflected / 反 | 19.978065 | 692.31 |

The reflected refinement change minus the standard change is
−0.002777 nrad and −52.96 Pa. Its stress tensor RMS at fixed stations
is 214.51 Pa, using discrete weights after differencing. The fine
readouts straddle 20 nrad. This synthetic comparison remains unresolved.

反向加密变化减去正向加密变化得 −0.002777 nrad、−52.96 Pa。
应力张量在固定测点先作差再按离散权重取均方根，得 214.51 Pa。
细取温网两方向分处 20 nrad 两侧，此合成判断仍未决。

## Exact boundary error at fixed nodal temperatures / 固定节点温度的解析边界误差

```sh
export OPENBLAS_NUM_THREADS=1
for side in '' --reverse-z; do python -m benchmarks.fixture_trace_exact $side; done
```

Freeze the preceding 40×8×8 P1 field and recompute the 10×2×4
mechanical pressure once. For a rectangular bottom cell let
d = T₁₁ − T₁₀ − T₀₁ + T₀₀. Divide each side into m equal parts.
Only the m subcells on the rising P1 diagonal have interpolation
error. In local unit coordinates u,v on each of these, Q1 minus
P1 is d (uv − min(u,v)) / m. Integration gives the whole shoe
mean −mean(d)/(12m²), mean square mean(d²)/(90m³), and peak
max(|d|)/(4m), with equal weights over parent rectangles.

固定上述 40×8×8 P1 温场，回代一次 10×2×4 力学压力。底面矩形取
d = T₁₁ − T₁₀ − T₀₁ + T₀₀，两边各等分 m 份。仅上升对角线上的 m
个子格产生插值误差，局部单位坐标 u,v 下 Q1 减 P1 为
d (uv − min(u,v)) / m。积分得鞋面均值 −mean(d)/(12m²)、均方
mean(d²)/(90m³)、绝对峰值 max(|d|)/(4m)，母矩形等权。

With m=1,2,4 the standard RMS is 85.898, 30.370, 10.737 µK.
The pressure-weighted change is +119.56, +31.25, +7.89 nW despite
negative area means. The reflected changes are +120.88, +31.59,
+7.97 nW. Each `bound_W` uses the exact peak times the summed
nonnegative quadrature conductances for that ratio. It excludes
pressure integration error, roundoff and recoupling.

m=1、2、4 时正向均方根 85.898、30.370、10.737 µK。面均偏差均负，
但压力加权功率变化为 +119.56、+31.25、+7.89 nW，反向 +120.88、
+31.59、+7.97 nW。`bound_W` 为解析峰值乘以本档非负求积热导之和，
不含压力积分误差、舍入和恢复耦合后的变化。

## Rebalance at the same pressure / 同压重新求解

```sh
export OPENBLAS_NUM_THREADS=1
for side in '' --reverse-z; do python -m benchmarks.fixture_trace_exact --resolve $side; done
```

For each quadrature rule, solve again with the original P1 return Hᵀ
and with the Q1 adjoint Gᵀ. Hold pressure fixed. Let T be the first
temperature relative to the bath, C the diagonal shoe conductance and
B the free conduction and background matrix. Change the readout first,
r₁ = Hᵀ C (G−H) T, then redistribute those watts, r₂ = (G−H)ᵀ C G T.
The change δ solves Aδ = −r with A = B + Gᵀ C G and r = r₁+r₂.
Both terms use the **same** inverse A⁻¹. Their nodal sum is checked
against the two direct solves before taking maxima. Since A ≥ B > 0,
δᵀ A δ ≤ rᵀ B⁻¹ r in W K. This exact-arithmetic comparison concerns
a discrete quadratic form, excluding feedback and continuum error.

每个求积规则下固定压力，分别用 P1 回传 Hᵀ、Q1 伴随 Gᵀ 重求温度。
设 T 为第一解相对浴温的温差，C 为鞋面热导对角阵，B 为自由节点
导热与背景散热矩阵。先改取温 r₁ = Hᵀ C (G−H) T，再重分配这批
瓦数 r₂ = (G−H)ᵀ C G T。温差 δ 满足 Aδ = −r，A = B + Gᵀ C G，
r = r₁+r₂。分项共用 A⁻¹，在节点相加后对比两次直接求解。
A ≥ B > 0 故 δᵀ A δ ≤ rᵀ B⁻¹ r（W K）。该精确算术比较仅适用
离散二次型，不含反馈及连续体误差。

For m=1, standard, redistribution sums to less than 1e−18 W in
magnitude but its absolute nodal contributions sum to 548.61 µW.
It contributes up to 2.215 mK versus 1.830 µK for readout. The
quadratic form is 3.8874e−7 W K versus an upper estimate 3.8987e−7 W K.
For m=2 and 4 the maximum combined changes are 555.33 and 138.90 µK.
These synthetic results depend on the stated order of decomposition.

正向 m=1 时重新分配的净值绝对值小于 1e−18 W，节点绝对值之和
却为 548.61 µW，对温差贡献最大 2.215 mK，取温项最大 1.830 µK。
二次型 3.8874e−7 W K，上估 3.8987e−7 W K。m=2、4 合计温差最大
555.33、138.90 µK。此合成分项结果依赖上述拆分顺序。

## Force-weighted averaging / 接触力加权平均

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_trace_holdout --weighted --trace-planes 0 1 4 8
```

Use the common partition above. Zero selects direct P1. For trace factor
n > 0 let Q be the Q1 shape matrix at the loaded points, f their nonnegative
forces in N and H the direct P1 readout. The lumped pressure is d = Qᵀ f
divided by the integrated shape areas on the shoe. At loaded nodes use
B = diag(d)⁻¹ Qᵀ diag(f) H. Zero-force nodes have no estimate and contribute
nothing. B averages without negative weights. Return through Bᵀ so the
extra Robin matrix is 0.4 Bᵀ diag(d) B. Its quadratic form is nonnegative.
Pressure is recomputed at every iteration. The mechanical solve still
uses its original stops.

沿用上述公共分区。零档直接取 P1。独立面网格因子 n > 0 时，Q 为
受力点的 Q1 形函数矩阵，f 是各点非负力（N），H 直接读取 P1。
集中压力为 d = Qᵀ f 除以鞋面各形函数面积。受力节点用
B = diag(d)⁻¹ Qᵀ diag(f) H，零力节点无估值、无贡献。B 权重非负。
通过 Bᵀ 回传，附加散热矩阵 0.4 Bᵀ diag(d) B 半正定。每步重算压力，
力学限位不变。

For a given temperature excess T over the bath and the same pressure,
compare 0.4 f (Q B T) with 0.4 f (H T), pointwise in W. Their sums agree
and unloaded points receive no extra flux. The decrease in the quadratic
form is 0.4 Σᵢⱼ fᵢ Qᵢⱼ ((H T)ᵢ − (B T)ⱼ)² in W K. This smoothing changes
moments and can even reverse local flow when the excess changes sign.
The two-point test at ¼ and ¾ across one cell with 1 N each and excesses
+2 and −1 K gives +0.05 W at the second point instead of −0.4 W.

对同一压力和相对浴温 T，逐点比较 0.4 f (Q B T) 和 0.4 f (H T)
（W）。总和相同，未受力处无额外热流。二次型减少
0.4 Σᵢⱼ fᵢ Qᵢⱼ ((H T)ᵢ − (B T)ⱼ)²（W K）。平滑会改变热流
一阶矩，温差变号时局部热流甚至可反向。单元 ¼ 和 ¾ 处各施 1 N，
温差 +2 与 −1 K 时，后点由 −0.4 W 变为 +0.05 W。

For uniform pressure (1 N total) and excess x − ½ K in normalized
shoe coordinates, the endpoint averages shift inward by h/3, h=1/n.
Interior nodes are exact. For n ≥ 2, integrating both end ramps gives
absolute redistribution 0.4 h²/3 W and lost form 0.4 h²(1/6 − h/9) W K.
The synthetic reflected fixture above gives 19.970597 nrad direct,
19.976320 / 19.972866 / 19.971338 nrad for n=1/4/8. At each final
iterate the local redistribution is 23.066 / 5.851 / 2.036 µW although
the net difference at fixed pressure and temperature is below 1e−16 W.
Neither result bounds the coupled continuum error. The 20 nrad decision
remains unresolved.

均压（总力 1 N）、鞋面归一化温差 x − ½ K 时，端点平均向内移动
h/3，h=1/n，内点精确。n ≥ 2 时积分两端线性差，绝对重分配量为
0.4 h²/3 W，二次型减少 0.4 h²(1/6 − h/9) W K。上述合成反向算例
直接取温为 19.970597 nrad，n=1/4/8 为 19.976320 / 19.972866 /
19.971338 nrad。各自末步固定压力与温度，净差不足 1e−16 W，
局部重分配绝对值之和却达 23.066 / 5.851 / 2.036 µW。未约束连续体
耦合误差，20 nrad 判断仍未决。

## Thermal error at fixed pressure / 固定压力下的温度误差

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_trace_holdout --weighted --trace-planes 0 1 4 8 --no-reverse-z
python -m benchmarks.fixture_variance --ratios 1 2 4
```

The standard orientation gives 20.004954 nrad direct and 20.010621 /
20.007219 / 20.005694 nrad with loaded averages. To isolate one error,
freeze the pressure from a direct run, then solve the thermal problem
twice on each common partition. Let A be the smoothed free matrix,
A+L the direct one, T the direct temperature relative to 300 K and δ
the smoothed minus direct temperature. L annihilates constants and acts
only at the free shoe, so Aδ = L T. With E selecting contact rows and
R Rᵀ = E A⁻¹ Eᵀ, let ρ be the largest eigenvalue of Rᵀ E L Eᵀ R.
Since L is a variance form, δᵀ A δ ≤ ρ Tᵀ L T. This follows by bounding
the squared norm of Rᵀ E L T using the operator Rᵀ E L¹ᐟ². The two-bar
difference mode in the test attains equality.

正向直接取温为 20.004954 nrad，按受力平均为 20.010621 / 20.007219 /
20.005694 nrad。为单独考察一项误差，冻结直接解所得压力，在每档公共
分区重求两次温度。自由节点平滑矩阵为 A，直接矩阵为 A+L。T 为直接解
相对 300 K 的温差，δ 为平滑解减直接解。L 消去常数且仅作用于自由鞋面，
故 Aδ = L T。E 选取接触节点，R Rᵀ = E A⁻¹ Eᵀ，ρ 是 Rᵀ E L Eᵀ R
最大特征值。L 是方差型，由 Rᵀ E L¹ᐟ² 算子范数限制 Rᵀ E L T 的平方范数，
得 δᵀ A δ ≤ ρ Tᵀ L T。测试中双杆差分模态取等。

For n=4/8/16 (ratios 1/2/4) the maximum nodal differences are
19.528 / 5.883 / 1.615 µK. At n=4 the quadratic form is 3.206e−11
W K versus an estimate of 6.545e−11 W K. Use the `weighted` object
for each ratio. Adjacent fields describe the separate point-sampled
control. Floating-point estimates exclude pressure feedback, mechanical
error and continuum uncertainty.

n=4/8/16（倍率 1/2/4）最大节点温差 19.528 / 5.883 / 1.615 µK。
n=4 时二次型为 3.206e−11 W K，估计上限 6.545e−11 W K。每档读取
`weighted`，相邻字段为独立点采样对照。浮点估算不含压力反馈、力学
误差和连续体不确定性。

## Crossing the bath temperature / 跨浴温局部热流

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_reversal --planes 8 --orders 4 16
```

On the same synthetic 1 N uniform shoe, impose x−0.12 K in normalized
coordinates. With h=1/8, ordinary averaging gives (2x+h)/3−0.12 K on
the first cell. Integrating the resulting wrong-way flux from 0.1175
to 0.12 gives 0.833333 µW. Even splitting at 0.12, Gauss orders 4 and
16 report zero and 0.809819 µW. The crossing of the averaged field is
different from the input crossing.

同一合成均压鞋面总力 1 N，归一化坐标下给定温差 x−0.12 K。h=1/8
时首格普通平均给 (2x+h)/3−0.12 K。积分 0.1175 至 0.12 的反向热流
得 0.833333 µW。即使从 0.12 切分，四阶和十六阶高斯规则也只报零
和 0.809819 µW。平均后的零点不同于输入零点。

For each Q1 node j blend direct excess tᵢ with average uⱼ using fraction
θⱼ of the average. Limit θⱼ to the minimum |tᵢ|/(|tᵢ|+|uⱼ|) over its
loaded samples where uⱼ is nonzero and the signs differ, including zero
tᵢ. One fraction per node conserves watts and gives a sum of positive
semidefinite forms at frozen fractions. The limited samples show no
reversal but the order-16 interpolation at 0.12 still gives 216.22 µW/N
in magnitude. Thus a wrong-way interval remains. The support control
turns averaging off for every basis touching the known crossing. All
remaining supports have a single sign throughout this affine example.
General zero sets and feedback with changing θ are untested.

每个 Q1 节点 j 用比例 θⱼ 将均值 uⱼ 掺入原温差 tᵢ。当 uⱼ 非零且
两者符号不同（含 tᵢ 为零），在支撑内受力点取 |tᵢ|/(|tᵢ|+|uⱼ|) 最小值
限制 θⱼ。节点共享比例使瓦数守恒，冻结比例后的矩阵为半正定型之和。
限制后采样点均无逆流，但十六阶在 0.12 处的插值绝对值仍为 216.22 µW/N，
说明仍有逆流区间。支撑域对照关闭所有触及已知零点的基函数平均，其余
支撑内此仿射场均同号。未检验一般零点集合或比例变化的反馈。

## P1 zero lines / P1 温差零线

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_support --bath-K 299.98 --ratios 1 2 4
```

Freeze the standard P1 fixture temperature and pressure from the 299.02 K
bath. Change only the extra-flux evaluation to 299.98 K. This is an
instantaneous diagnostic before the temperature responds. To locate
every Q1 support touching the P1 zero set, divide both rectangular grids
at their least common multiple and use rising diagonals. Each shared
triangle lies in one P1 triangle. Extremes on each closed support are
attained at shared vertices. The grid cost grows quadratically with
that common multiple. Disable averaging on supports with minimum ≤ 0 ≤
maximum. The others have a single sign even outside the loaded subset.

冻结 299.02 K 热浴下正向 P1 夹具温度和压力，仅将附加热流的浴温切换至
299.98 K，考察温场响应前的瞬间。为找出所有触碰 P1 零线的 Q1 支撑域，
两矩形网按最小公倍数细分并采用上升对角线。公共三角形各自包含于单个
P1 三角形，故闭支撑域极值可在公共顶点取得。网格开销随公倍数平方增长。
最小值 ≤ 0 ≤ 最大值时停用该支撑域的平均，其余即使在未受力区域也同号。

For n=4/8/16, 8/16/32 of 35/99/318 loaded nodes require direct readout.
Sampled reversed power before protection is 10.206 / 3.161 / 1.297 nW
and zero afterwards. At n=16 local absolute differences **increase**
from 0.651 to 0.778 µW. These are quadrature sums on the discrete P1
field. Neither reversal magnitude nor the new equilibrium is certified.

n=4/8/16 时 35/99/318 个受力节点中 8/16/32 个需直接取温。
保护前采样逆流为 10.206 / 3.161 / 1.297 nW，保护后为零。但 n=16
时局部绝对差之和从 0.651 增至 0.778 µW。上述为离散 P1 温场的求积和，
未认证逆流量值或新热平衡。

## Moving zero lines after a bath step / 浴温阶跃后的移动零线

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_bathstep
python -m benchmarks.fixture_bathstep --steps 16 --duration-s .002
```

Keep pressure fixed and start from the same standard P1 temperature.
Only the extra shoe sink changes bath, from 299.02 to 299.98 K. Keep
the 10 µW heater, 300.1 K top and 299.02 K background. Use 2.4 MJ/(m³ K)
lumped by equal shares of each tetrahedron. At each backward Euler step
solve again until the new temperature selects the same direct supports
as the solve. Report cycles or iteration exhaustion as unresolved.
Agreement of one set does not imply uniqueness. Recompute direct P1
at the same time steps and independently evolve its deviation from
steady state by a matrix exponential on the free nodes.

冻结压力，从同一正向 P1 温场起步。仅将鞋面附加热沉的浴温从 299.02
变至 299.98 K，保持 10 µW 热源、300.1 K 顶面和 299.02 K 背景。
体热容 2.4 MJ/(m³ K)，四面体各节点均分。每个后向欧拉步重复求解至
新温场选出的直接取温支撑与求解时一致，循环或次数耗尽记未决。
单一自洽集合不能证明唯一性。同时间步复算直接 P1，并用自由节点矩阵
指数独立推进其相对稳态的偏差。

With n=4, a 5 ms step finds no loaded supports touching zero after the
first step. With 125 µs steps the set changes at step 5 without changing
its count (8), then shrinks to 6 at step 10. Counts alone miss the
earlier change. These are sampled updates, with no event-time guarantee.

n=4、步长 5 ms 时，第一步结束后已无受力支撑触零。步长 125 µs
时，第 5 步集合变化但数量仍为 8，第 10 步才减为 6，仅看数量会漏掉
较早的变化。上述为离散采样，未保证事件时刻。

At 20 ms, direct exponential evolution gives 112.882 µW extra cooling.
With 2/4/8 steps the direct maximum nodal time error is 1512 / 757 /
376 µK, much larger than the same-step change to protected averaging
(4.93 / 4.73 / 4.35 µK). The comparison excludes pressure changes,
spatial error and measurements.

20 ms 时直接矩阵指数给 112.882 µW 附加散热。2/4/8 步时直接解的
最大节点时间误差为 1512 / 757 / 376 µK，显著大于同步长改用保护平均
的变化（4.93 / 4.73 / 4.35 µK）。本对照不含压力变化、空间误差和实测。

## Direct crossing brackets / 直接解过零区间

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_bathstep --intervals 400 --duration-s .004 --steps 4
```

For the direct fixed-pressure system, inspect all P1 shoe vertices.
Subtract equilibrium. Temperature acceleration follows the same linear
homogeneous equation as the deviation, so its capacity norm cannot grow.
With diagonal capacity C, divide that norm at the left endpoint by √Cᵢ
to bound |Tᵢ″| by M. Over width h the secant temperature and slope errors
are at most Mh²/8 and Mh/2 respectively. Isolate strict sign changes
only with strict monotonicity. Keep possible tangencies, zeros at sample
times and ambiguous windows unresolved. The two-mode test hides two
crossings between same-sign endpoints.

固定压力直接解检查全部 P1 鞋面顶点。扣除稳态后，温度二阶导数与偏差
满足同一齐次线性方程，故其热容范数不增。对角热容 C 下用左端该范数
除以 √Cᵢ 得 |Tᵢ″| 上界 M。宽 h 内割线温度和斜率偏差分别至多为
Mh²/8 和 Mh/2。仅在严格单调且严格变号时隔离单根。可能相切、采样
时刻零值及其他不确定窗口均记未决。双模态测试在同号端点间隐藏两次过零。

The 45 vertices give four isolated upward crossings in the first 4 ms,
nodes 80, 81, 39, 40 at 540–550, 1110–1120, 2120–2130, 2420–2430 µs
respectively, with no unresolved intervals. These are floating-point
matrix exponential estimates on the direct discrete model. They exclude
roundoff bounds, smoothed feedback and continuum errors.

前 4 ms 的 45 个顶点共检出四次向上过零。节点 80、81、39、40 分别在
540–550、1110–1120、2120–2130、2420–2430 µs，无未决区间。
这是直接离散模型的浮点矩阵指数估计，不含舍入界、平滑反馈和连续体误差。

## Consistent capacity and event times / 一致热容与事件时刻

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_bathstep --intervals 400 --duration-s .004 --steps 4 --compare-mass
```

Only the additional `consistent_events` uses the P1 consistent capacity.
For equal tetrahedral capacities Cₑ use local diagonal Cₑ/10 and
off-diagonal Cₑ/20. Check row sums before eliminating the fixed top.
Apply the free capacity inverse by sparse solve in the exponential.
Multiply the acceleration norm by √(C⁻¹)ᵢᵢ for the curvature estimate.
The two-free-node difference mode of a single tetrahedron decays five
times faster than with lumped storage.

仅新增的 `consistent_events` 采用 P1 一致热容。等热容四面体各为 Cₑ，
局部对角元 Cₑ/10，非对角元 Cₑ/20，消去固定顶面前核对行和。矩阵指数
中由稀疏求解施加自由节点热容逆矩阵。用加速度范数乘以逆热容矩阵的
第 i 个对角元的平方根估算曲率。单四面体的两个自由节点差分模态衰减
速率为集中热容的五倍。

With consistent storage the same nodes cross at 320–330, 770–780,
1400–1410, 1740–1750 µs. Neither discretization establishes the true
time. Both use the same frozen pressure, heater and initial P1 field.

一致热容下相同节点分别在 320–330、770–780、1400–1410、1740–1750 µs
过零。两种离散均不能确定真实时刻，均使用相同冻结压力、热源和初始 P1 场。

## Pressure during a bath switch / 换浴中重求压力

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_live --steps 4 --compare-frozen
python -m benchmarks.fixture_live --steps 4 --compare-frozen --reverse-z
```

Start from the uniform-seeded 10 µW gradient heater solution above. Only
the **additional** bath jumps from 299.02 to 299.98 K. Keep 2500 W/(m² K)
background cooling at 299.02 K and the top at 300.1 K. At each backward
Euler step solve the quasi-static P2 problem with Q1 temperature, rebuild
pressure quadrature and iterate the P1 heat equation to a maximum update
of 1 nK. Report the final free-node residual with the refreshed pressure.
Frozen controls update displacement but use initial pressure for cooling.
At quadrature point i the added outward power is
0.4 Fᵢ (Tᵢ − T_b) for normal force Fᵢ in N. Incoming and outgoing
magnitudes are summed separately. Their coexistence is physical when
different regions straddle the bath. The sum of power times excess
temperature in W K is a nonnegative quadratic form, not entropy production.

热网格 40×8×8，力学网格 10×2×4，仅反转力学厚度方向剖分。按上文
10 µW 梯度加热、均温初值的稳态解起步，仅附加浴升至 299.98 K。
背景仍为 299.02 K、2500 W/(m² K)，顶面维持 300.1 K。体热容
2.4 MJ/(m³ K)。后向欧拉每步重求准静态 P2 位移及接触积分，P1 热场
最大更新不超过 1 nK 时记录刷新压力后的自由节点热残差。冻结对照仍
重求位移，仅固定散热用压力。附加换热分别累加入热和出热，局部温差
异号时可同时存在。功率乘温差之和是非负二次型，单位 W K。

The following synthetic 4 ms trapezoidal means use four 1 ms steps.
Values in nrad. / 以下为合成 4 ms 曝光的梯形均值，四步，每步 1 ms，单位 nrad。

| P2 | Capacity / 热容 | Initial / 初值 | Live / 反馈 | Frozen / 冻压 |
|---|---|---:|---:|---:|
| +z | lumped / 集中 | 20.004954 | 19.037297 | 19.037290 |
| +z | consistent / 一致 | 20.004954 | 18.944791 | 18.944787 |
| −z | lumped / 集中 | 19.970597 | 19.012589 | 19.012584 |
| −z | consistent / 一致 | 19.970597 | 18.921683 | 18.921683 |

At 1 ms the +z live incoming power is 2.734 / 1.466 µW for lumped /
consistent capacity. Inspect `excess_K` at the same 45 bench locations
`stations_m`, indexed from zero with x fastest. Station 9 at (20,1,0) mm
changes sign between 1 and 2 ms in **both** live histories. The earlier
fixed-pressure consistent exponential crossed before 1 ms. Sampled sign
changes cannot isolate roots or exclude missed events. Refine time,
thermal plane and depth separately with `--steps`, `--plane` and
`--layers`. These controls do not resolve the initial 20 nrad decision.

正向且有反馈时 1 ms 附加入热为 2.734 / 1.466 µW（集中 / 一致）。
45 点固定台架坐标按 x 最快排列，从零编号。9 号点 (20,1,0) mm
两种热容均在 1–2 ms 采样变号；上文冻压一致热容矩阵指数在 1 ms 前
已过零。采样不能隔离根或排除漏检。分别用 `--steps`、`--plane`、
`--layers` 加密时间、热面内和热厚度。20 nrad 初值判定仍未决。

### Exposure integration / 曝光积分

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_live --exponential --steps 8
python -m benchmarks.fixture_live --exponential --steps 8 --reverse-z
```

Hold the cooling pressure fixed. Advance the thermal deviations from
steady state by matrix exponential and solve for displacement at each
sample. For even step counts compare trapezoids on every other sample
(`coarse_mean_nrad`) and on all samples (`mean_nrad`) with composite
Simpson integration (`simpson_nrad`). Subsampling keeps the same thermal
solution. In an Euler run it does not double the thermal time step.

固定散热用压力，用矩阵指数推进相对新稳态的热偏差，每次采样重求位移。
偶数步可用隔点梯形、全点梯形及复合辛普森求积。隔点仅改变曝光积分，
在欧拉计算中也不改变热时间步。以下仍为合成 4 ms 均值，单位 nrad。

| P2 | Capacity / 热容 | 4 trapezoids / 梯形 | 8 trapezoids / 梯形 | Simpson / 辛普森 |
|---|---|---:|---:|---:|
| +z | lumped / 集中 | 18.955823 | 18.943137 | 18.938908 |
| +z | consistent / 一致 | 18.872836 | 18.846620 | 18.837881 |
| −z | lumped / 集中 | 18.932591 | 18.920126 | 18.915971 |
| −z | consistent / 一致 | 18.851329 | 18.825484 | 18.816869 |

At 1 ms, +z consistent station 9 changes from +679.54 µK above the new
bath with exponential propagation to −212.10 µK with one implicit Euler
step at the same frozen pressure. Restoring pressure feedback in Euler
changes it by only −0.0052 µK. Time stepping alone can reverse this
reading. Neither the sampled means nor the pressure comparison bounds
continuum error.

正向一致热容 9 号点 1 ms 时，冻压矩阵指数相对新浴 +679.54 µK，
同样冻压后向欧拉一步 −212.10 µK，恢复压力仅再改变 −0.0052 µK。
单是时间推进就能改变温差符号，均值和反馈对照均不能限定连续体误差。

### Short shutters / 短曝光

```sh
export OPENBLAS_NUM_THREADS=1
for shape in '4 8' '4 12' '6 8'; do
    set -- $shape
    for side in '' '--reverse-z'; do
        python -m benchmarks.fixture_live --plane "$1" --layers "$2" --steps 4 \
            --duration-s .000006 --exponential $side | python -m benchmarks.fixture_short
    done
done
python -m benchmarks.fixture_live --steps 4 --duration-s .000006 --compare-frozen |
    python -m benchmarks.fixture_short --limit-nrad 20
```

Open at the bath switch. For every positive closing time through 6 µs
compare the signed mean of the linear tilt interpolant against the
requested limit. The integral of excess over the limit is quadratic on
each segment. Split at zero instantaneous excess, test endpoints exactly
as binary64 rationals and bisect strict sign changes 64 times. Output
brackets round outwards. Flat equality intervals exclude time zero.
A tangency counts once. The alternate sample calculation drops odd
indices without repeating the heat solve. A failed run gives no decision.

换浴时开窗，对截至 6 µs 的每个正关窗时刻，核对线性插值倾角的
有符号均值。逐段积分超出门槛的差值，在瞬时差值为零处划分二次式
的单调区间。将双精度样本当作精确有理数，核对端点，异号时二分
64 次并向外舍入，保留相切与整段相等的情形。零时长不在定义域。
隔点仅去掉奇数号样本。求解失败则保留未决。

Synthetic 6 µs trapezoidal means in nrad, four intervals with exponential
heat propagation and initial cooling pressure. Each mesh starts from
its own steady state. Keep the 45 physical stations and 10×2×4 mechanical
grid fixed. The in-plane change also refines the heat return quadrature.
Only the mechanical diagonals reverse.

以下为合成 6 µs 四段梯形均值，单位 nrad，各网格从各自稳态起步，
散热压力冻结在初值，热场按矩阵指数推进。固定 45 个物理坐标和
10×2×4 力学网格，仅反转力学剖分。面内加密也改变换热积分分区。

| Thermal / 热网格 | +z lumped / 集中 | +z consistent / 一致 | −z lumped / 集中 | −z consistent / 一致 |
|---|---:|---:|---:|---:|
| 40×8×8 | 20.001821 | 19.998260 | 19.967507 | 19.963985 |
| 40×8×12 | 20.145032 | 20.140462 | 20.110685 | 20.106187 |
| 60×12×8 | 20.074327 | 20.070646 | 20.040063 | 20.036415 |

Only +z consistent on 40×8×8 hits 20 nrad during this window.
The interpolated closing time is 4.43425 µs, or 4.43740 µs with
alternate samples. With the same four intervals, backward Euler gives
4.44366 µs at frozen and live pressure to the digits shown. Refinement
changes the decision. These are interpolant brackets only, with
quasi-static mechanics and no bounds on spatial or temporal errors.

只有 40×8×8 正向一致热容在窗内达到 20 nrad，关窗时刻为
4.43425 µs，隔点为 4.43740 µs。相同四段后向欧拉，冻结与恢复
压力在所示精度下均为 4.44366 µs。加密改变判定，20 nrad 仍未决。
区间只约束插值历程，采用准静态力学，未限定时空离散误差。

### Is a 6 µs exposure quasistatic? / 6 µs 曝光可视为准静态吗？

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_inertia
```

A synthetic sensitivity check starts at equilibrium and at rest. Keep
the initial cooling pressure and mechanical tangent, with undamped P2
consistent mechanical mass at an assumed 2700 kg/m³. At four equal
intervals use the thermal matrix exponential and recompute static
equilibrium. Interpolate these static displacement increments d(t).
Integrate M u″ + K u = K d(t) by average acceleration, then add the
initial displacement once. Compare sampled contact activity with the
initial set. Any difference flags the linearization as unresolved.
A scalar forced ramp checks the time solver.

With 16 mechanical steps per thermal interval, forward lumped/consistent
thermal capacities give means 20.004978/20.005004 nrad and reversed
19.970614/19.970632. Forward consistent was 19.998260 quasistatically.
No sampled contact switches here. The 20 nrad decision remains open.
This omits evolving stiffness, pressure feedback into cooling, damping
and two-way thermoelastic coupling. Steps and meshes are finite.

合成算例从静平衡、零初速度开始。冻结散热压力和初始力学切线，假设
密度 2700 kg/m³，二次位移一致质量，无阻尼。热场矩阵指数分四段，
逐端点求静位移增量，线性插值后作为等效弹性载荷，用平均加速度法
求动态增量，初始位移只加一次。采样接触集合改变即标未决。
每段 16 个力学步时，正向集中和一致热容均值为 20.004978、20.005004 nrad，
反向为 19.970614、19.970632。正向一致热容准静态为 19.998260 nrad。
本例采样未发现切换，未控制步间接触、时变刚度、散热反馈、双向热弹耦合
及离散误差，20 nrad 未决。

### Endpoint contact forces / 端点动态接触力

`python -m benchmarks.fixture_inertia --direct --substeps 2 4` also
interpolates bulk stiffness and thermal force between each pair of
thermal samples. Integrate absolute displacements with the same
consistent mass. Solve the unilateral stop set at each dynamic endpoint,
recording total shoe force, active changes and free force residual.
Preserve the completed prefix on active-set failure. On the same 6 µs
example, neither step count found an endpoint change. The direct and
frozen-tangent means differed by under 4e−11 nrad on all four histories.
This compares two calculations on shared inputs. It excludes the effect
of feeding pressures back into cooling and does not cover events inside
a substep. A separate unit oscillator closes and opens its stop.

加 --direct 后分别插值实体刚度和热载荷，用绝对位移和一致质量逐端点
重算法向接触，保留鞋面合力、状态变化数及自由行力残差。若迭代失败
保留已完成记录。同一 6 µs 算例每热段分 2、4 步，均未发现端点切换，
四组与冻结切线均值之差均小于 4e−11 nrad。另有单自由度闭合及开离
对照。两算法共享热输入，未向散热回传动态压力，不能排除步内事件。

### Dynamic trials and damping / 动力试算与阻尼

In `benchmarks.fixture_dynamic`, `advance(state, previous, frame, density, dt,
alpha_per_s=0., beta_s=0.)` returns a candidate state, full displacement
and diagnostics without committing a step. Start with `rest(state)`.
Apply Rayleigh damping αM + βK to endpoint velocity with current bulk
stiffness only. Report instantaneous loss in W without heating the body.
`switched` compares consecutive endpoints. `interior_excursions` counts
unilateral samples with matching endpoint status and opposite status at
the interior extremum of the quadratic penetration obtained by integrating
linearly interpolated velocity. Zero counts as open. Refine flagged steps.
This diagnostic cannot exclude additional crossings of the actual solution.

用 `rest(state)` 从静平衡起步，`advance` 返回候选状态、完整位移及诊断，
可从原状态重复试算。瑞利阻尼采用端点速度和当前实体刚度，不含接触弹簧。
α 单位为每秒，β 单位为秒，均默认零。报告瞬时耗散功率，不返热。
`switched` 比较相邻端点。线性插值速度并积分得到二次压入量，
两端状态一致但内部极值处状态改变的单向接触点记入
`interior_excursions`，零压入算开离。此时宜细分时间步。
零计数也无法排除真实解在步内开闭。

### Dynamic pressure in cooling / 动态压力回传散热

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.fixture_live --density 2700 --duration-s 6e-6 --steps 2 4 --compare-frozen
python -m benchmarks.fixture_live --density 2700 --plane 1 --layers 1 --mechanical-layers 1 --reverse-z --steps 2 --compare-frozen
```

Supplying density (kg/m³) starts at rest in static equilibrium. Each
backward Euler trial reconstructs bulk stiffness and thermal load at
its trial temperature. Repeat the mechanical step from the same accepted
state and feed its dynamic shoe penetration back to the P1 thermal
system. Use the existing temperature update tolerance, inspect both
thermal and mechanical residuals and retain the prefix on iteration
failure. `dynamic.stop_N` uses discrete mechanical springs.
`reaction_N` integrates the positive part of the reconstructed penetration
with the cut rule. Only the latter drives cooling, held at its initial
value in the frozen control. The two quadratures can disagree.
`--alpha-per-s` and `--beta-s` set the optional damping above.
Omitting density retains quasi-static mechanics.

In the second synthetic run (4 ms, consistent thermal capacity), live
and frozen trapezoidal means are 12.22360049 and 12.22359000 nrad.
This coarse case distinguishes the paths without establishing accuracy.
Damping loss and thermoelastic work do not heat the model. Pressure
changes within each step remain unresolved.

指定密度（kg/m³）后从静平衡、零速度起步。每次后向欧拉试算按当前
温度重建实体刚度和热载荷，从同一已接受状态重求动力步，将动态压入量
回传 P1 热场。按原温度更新量判停，需同时检查热、力残差，迭代失败
保留已完成前缀。`dynamic.stop_N` 来自力学离散弹簧，`reaction_N`
对重建压入量正部切分求积，仅后者驱动散热，冻结组取其初值。
两个求积可能有差别。阻尼参数见上，省略密度则维持准静态。

第二个合成命令（4 ms，一致热容）更新与冻结压力的梯形均值分别为
12.22360049、12.22359000 nrad。粗网格仅用于区分路径。未计阻尼和
热弹功返热，步内压力演化未决。

### Integrating the dynamic trace / 动态轨迹曝光积分

With density supplied, `fixture_live` now reports endpoint
`tilt_rate_nrad_s` and a separate `dynamic_exposure`. For a shorter
window use `benchmarks.fixture_dynamic.exposure(run["history"], start_s,
end_s)`. The window must lie within the recorded samples. In each
step start at its recorded angle and integrate the linear interpolant
of probe velocity. Integrate the resulting quadratic angle exactly
up to floating point error over the window intersection and include
interior stationary points when reporting extrema. Check the maximum
right-end mismatch against the recorded angles. The existing top-level
`mean_nrad` still uses trapezoids. Their difference describes interpolation
sensitivity for this discrete solution only. It excludes time stepping
and spatial error.

指定密度后，端点增加角速度，并另报 `dynamic_exposure`。窗口必须在已
记录的时段内。由每步初始角度和线性插值的角速度重建二次轨迹，按与曝光
窗的交集直接积分，极值包含内部驻点，另报重建右端与记录值的最大差。
顶层 `mean_nrad` 仍用梯形公式。两者差异仅反映当前离散解的插值敏感性，
不包含推进和空间误差。

### Space and time together / 时间与空间交叉

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.fixture_dynamic_cross thermal_layers
python -m benchmarks.fixture_dynamic_cross mechanical_layers
```

Choose one axis from `thermal_plane thermal_layers mechanical_plane
mechanical_layers`. Supply four `--counts` in that order (plane p means
10p × 2p cells). Double the chosen count independently of doubling
`--steps`. Recompute the initial equilibrium at both resolutions with
the same 10 µW heater. Compare signed fine-minus-coarse differences in
the initial tilt, velocity-integrated exposure, drift from the initial
tilt and quadrature sensitivity. The interaction is the change of the
time difference under spatial refinement. Retain failed histories and
suppress incomplete differences. These are finite changes on the
specified family of coupled models, without extrapolation.

按上述四个参数的顺序传入 `--counts`，面内参数 p 对应 10p × 2p 个单元。
任选一项独立加倍，同时交叉比较 `--steps` 加倍的影响。两种空间分辨率
分别按相同 10 µW 热源重求初始平衡。报告细减粗的初始角、速度积分曝光、
相对初值的漂移及求积变化。交互项为空间加密前后时间差分的变化。
失败时保留历程并停报不完整差分。仅比较指定耦合模型的有限变化。

At two steps, doubling the thermal layers from one to two increases
the initial tilt by 3.26116445 nrad, yet changes the mean drift by
only +0.00000213 nrad. The mixed difference from one to two time steps
is +0.00005700 nrad. A small drift difference on one time grid therefore
does not establish spatial convergence.

两步时热网格由一层增至两层，初始倾角增加 3.26116445 nrad，平均漂移
只改变 +0.00000213 nrad。但一步与两步的交互差达 +0.00005700 nrad，
不能凭单一时间网格上的微小漂移差判定空间收敛。

### Which pressure integral? / 法压求积如何核查？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in 2 3; do
  python -m benchmarks.fixture_live --density 2700 --steps 2 --plane 1 --layers 1 \
    --mechanical-layers 1 --duration-s 6e-6 --pressure-depth 10 --stop-depth "$d"
done
```

`--stop-depth` changes mechanical quadrature throughout, including
initial equilibrium. Independently, `--pressure-depth` subdivides mixed
triangles of each recorded P2 penetration field. Its six Bernstein basis
functions are nonnegative, sum to one and each average to 1/6. By
convexity the mean positive penetration lies between the positive part
of the mean coefficient and the mean of their positive parts. Multiply
by area and 10¹² N/m³ for normal force. A disk with all nodal values
negative checks hidden compression. The interval applies to this fixed
discrete field only and assumes exact arithmetic. The implementation
uses floating point without outward rounding.

`--stop-depth` 改变包括初始平衡的力学求积。`--pressure-depth`
独立控制对已记录二次压入场的混合三角形细分。六个 Bernstein 基函数
非负、和为一，均值各为 1/6。由凸性，压入量正部的均值介于系数均值
的正部和系数正部的均值之间。乘面积及 10¹² N/m³ 得法向合力。
用节点全为负但内部受压的圆盘检验。区间只针对已固定离散场，推导
假设精确算术，浮点实现未做外向舍入。

At the final consistent-capacity sample, the cut integral lies inside
both corresponding intervals. The mechanical spring sum exceeds their
upper endpoints by 13.20 and 1.34 µN respectively. The exposure means
move from 13.170250 to 13.227066 nrad. Changing the quadrature changes
the solution too.

一致热容末端样本的切分求积各自在相应区间内。离散弹簧合力分别超过
上端约 13.20、1.34 µN，曝光均值从 13.170250 移至 13.227066 nrad。
改变求积也会改变解本身。

### Integrating cut forces in mechanics / 在力学中切分受压区

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.fixture_live --density 2700 --steps 2 --plane 1 --layers 1 \
  --mechanical-layers 1 --duration-s 6e-6 --pressure-depth 10 --stop-depth 2 --cut-order 12
python -m benchmarks.fixture_live --density 2700 --steps 2 --plane 1 --layers 1 \
  --mechanical-layers 1 --duration-s 6e-6 --pressure-depth 10 --stop-depth 0 --cut-order 24
```

Use `--cut-order` for the synthetic P2 shoe to integrate the nodal
forces and active tangent over the compressed part of each triangle.
The moving boundary term in the force derivative vanishes at zero
pressure, assuming the zero set has zero area. At zero penetration
everywhere use the open tangent. The Newton correction uses displacement
in the initial static solve and acceleration in the dynamic solve.
`--tolerance-N` sets the maximum absolute free-row force residual.
In this mode `--stop-depth` supplies the static starting guess and
sample sites for switch diagnostics. These sites no longer define
the integrated shoe force. Thermal feedback still uses order 12 on
its common grid. Shared cut geometry means agreement on identical
meshes and orders is a consistency check only. Inspect independent
pressure brackets and retain unresolved iterations.

对合成 P2 鞋面指定 `--cut-order`，在每个三角形受压部分求积节点力
与活动切线。零压集合面积为零时，移动边界的力导数项因边界压力
为零而消失。整片零压入时采用开离切线。静力初值按位移、动力步按
加速度做牛顿修正，`--tolerance-N` 控制自由行最大绝对力残差。
此时 `--stop-depth` 提供静力起猜和开闭诊断采样点，不再定义鞋面合力。
散热仍按共用网格 12 阶切分。相同网格与阶次共享切分算法，吻合仅
检验一致性。仍需独立检查法压区间并保留迭代未决。

The two commands give consistent-capacity exposure means 13.233025455
and 13.233025450 nrad. Both final forces fall in the independent
depth-10 intervals. This combines order and starting-guess changes,
without bounding the remaining spatial or time errors.

两条命令的一致热容曝光均值分别为 13.233025455 与 13.233025450 nrad，
末端合力均落在独立十层区间内。该对照同时改变阶次与初值，尚未限定
时空离散误差。

### Contact inside a step / 步内接触

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_live --density 2700 --steps 2 \
  --plane 1 --layers 1 --mechanical-layers 1 --duration-s 6e-6 --impulse-depth 8 --cut-order 12
```

With `--impulse-depth`, reconstruct P2 penetration throughout each
accepted step from the initial value, initial rate and end value. This
is quadratic in time under linear velocity. Apply the spatial convexity
bounds at each instant, splitting the mean polynomial and each Bernstein
coefficient at its own real zeros before integrating the positive parts.
Return lower and upper normal impulse in N·s per step and over the complete
run. A step can have zero pressure at both ends and nonzero impulse.
A sweeping front can require work proportional to four to the power of
the subdivision depth. This diagnostic neither corrects the endpoint
time step nor certifies the continuous solution. Floating-point roots
and summation have no outward rounding.

指定 `--impulse-depth` 后，用步初压入量、初速和步末压入量重建
线性速度对应的时间二次、空间 P2 轨迹。每一时刻应用空间凸性界，
对平均多项式和每个 Bernstein 系数分别在实根处分段，积分正部，
报告每步及完整时段法向冲量上下限（N·s）。两端零压仍可有非零冲量。
扫过全域的前沿可能需要与 4 的细分深度次方成正比的工作量。
该诊断不修正端点积分器，也不认证连续解。浮点求根与求和未外向舍入。

### Vertical momentum / 竖向动量

`--impulse-depth` also compares two vertical balances per accepted
step. This fixture has no z restraints other than springs. Internal
stress, thermal strain and bulk stiffness damping have zero resultant
in exact arithmetic. Positive z is up. First subtract the trapezoidal
spring impulse from ΔP + α Δt (P₀+P₁)/2. This checks the Newmark
endpoint equations. Next integrate each linear support's quadratic
force using its initial derivative, and subtract the bracketed shoe
impulse. Both use the same momentum change and mass damping because
velocity is interpolated linearly. A nonzero second residual measures
imbalance of this interpolant even if the endpoint equations close.
It does not bound the physical trajectory error.

`--impulse-depth` 同时比较每个已接受步的两种竖向动量平衡。此算例
除弹簧外没有竖向约束，内应力、热应变及实体刚度阻尼的合力在精确
算术下为零。取向上为正，从 ΔP + α Δt (P₀+P₁)/2 减去梯形端点
弹簧冲量，先核对 Newmark 端点方程。再用步初导数积分各线性支承的
二次力轨迹并扣除鞋面冲量区间。两者使用相同的动量变化和线性速度
插值下的质量阻尼冲量。即使端点方程平衡，插值轨迹仍可有非零的不平衡量。
这不是物理轨迹误差界。

### Avoiding cancellation / 防止步间抵消

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_live --density 2700 --steps 1 2 4 \
  --plane 1 --layers 1 --mechanical-layers 1 --duration-s 6e-6 --impulse-depth 10 \
  --cut-order 12 --defect-tolerance-N 4e-8
```

For completed histories compare the signed sum, sum of absolute step
impulse residuals and maximum absolute step-average force residual.
The last quantity uses each step's duration. Its lower and upper witnesses
are 1-based and may differ. For the illustrative 40 nN tolerance the
consistent-capacity peak intervals are 50.73–62.57, 36.99–48.83 and
12.77–24.60 nN at one, two and four steps. They fall outside, straddle
and lie within that tolerance. At two steps the net interval already
contains zero. This assesses the specified discrete reconstruction,
without bounding tilt error or establishing convergence.

对完整历程比较有符号冲量残差之和、逐步绝对残差之和与最大步平均力
残差绝对值。最后一项按各自步长折算，上下端见证步从 1 编号，可不同。
示例容差 40 nN，一致热容一、二、四步的峰值区间分别为 50.73–62.57、
36.99–48.83、12.77–24.60 nN，对应超出、未决、范围内。两步时净冲量
残差区间已包含零。此检查仅针对指定离散重建，无法限定倾角误差或
证明收敛。

### Revisit the 20 nrad comparison / 回查 20 nrad 对照

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_dynamic_cross orientation \
  --counts 4 8 1 4 --steps 2 --cut-order 12 --impulse-depth 10 \
  --defect-tolerance-N 4e-8 --limit-nrad 20
```

For `orientation` keep the mesh counts and reverse the mechanical
tetrahedra along z for the `space` and `both` rows. Double the number
of steps for `time` and `both`. Equilibrate each orientation from the
same thermal seed, with the chosen force integration. A failed initial
solve retains its history. Compare signed exposure margins across all
four completed rows, reporting equality or disagreement as unresolved.
`sample_comparison` concerns only the computed values. Inspect the
separate `defect` intervals before interpreting them.

选择 `orientation` 时网格数不变，`space` 和 `both` 把力学四面体
沿 z 反向，`time` 和 `both` 则将步数加倍。各方向从相同温度起猜
按指定力学求积重求平衡。初始失败保留历程。仅当四组完成时比较
有符号曝光余量，等于阈值或不同侧报未决。`sample_comparison`
仅对计算值分类，须另查 `defect` 区间。

At two and four steps, consistent capacity gives 20.073088 and
20.073255 nrad forward and 20.038628 and 20.038792 nrad reversed.
All four exceed 20 nrad, including the reversed orientation that was
below 20 with sampled springs. Each also exceeds the illustrative
40 nN step imbalance tolerance. The 20 nrad decision remains open.

一致热容二步与四步，正向 20.073088、20.073255 nrad，反向 20.038628、
20.038792 nrad。原离散弹簧低于 20 nrad 的反向剖分也已超过 20。
四组均超出示例 40 nN 步平均不平衡力容差，20 nrad 判定仍未决。

### Heat exchanged during a moving contact step / 步内移动接触换热

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_live --density 2700 --steps 1 2 \
  --plane 1 --layers 1 --mechanical-layers 1 --duration-s 6e-6 --heat-depth 7 --cut-order 12
```

For live dynamic pressure, `--heat-depth` enables an independent comparison
of signed shoe heat in J, positive outward. Use P2 penetration quadratic
in time, P1 temperature excess linear in time, and 0.4 W/(N K) times
normal force. Reconstruct both on a common triangular grid. With λₖ a
linear shape and Bᵢⱼ a quadratic Bernstein shape, the triangle average of
λₖBᵢⱼ is (1 + [i=k] + [j=k])/30. Use these weights for the convexity
bounds separately for each temperature node. Split at real roots of
penetration and of nodal temperature excess, integrating cubic products
with reversed bounds for negative temperatures relative to the bath.
`endpoint_J` sums accepted endpoint flux times step length. Inspect the
thermal residual too, as the last pressure iteration has finite accuracy.
This diagnostic excludes background cooling, assumes the recorded time
interpolants and uses floating-point arithmetic without directed rounding.
A moving front can require work proportional to 4 to the specified depth.

动态压力回传时指定 `--heat-depth`，独立对照鞋面有符号换热量（J，
向外为正）。用空间 P2、时间二次压入量，空间 P1、时间线性温差，
法向力每牛顿对应 0.4 W/K。两迹场在共用三角网格重建。每个一次形函数
与二次 Bernstein 基函数的乘积均值按上式给出，以此权重对温度节点
分别建立凸性界。按压入与节点温差各自的实根分段，温差负时交换
上下界，积分三次乘积。`endpoint_J` 累加已接受端点的功率乘步长。
压力迭代有有限误差，仍须检查热残差。排除背景散热，仅适用于指定
插值轨迹，未外向舍入。移动前沿的计算量可随细分深度按 4 的幂增长。

For two steps and consistent thermal capacity, endpoint heat is
515.12264 pJ against a trajectory interval of 515.07812–515.09886 pJ.
The small difference is specific to this synthetic coarse mesh.

两步一致热容端点总热量 515.12264 pJ，轨迹区间为
515.07812–515.09886 pJ。微小差值仅针对该合成粗网格。

### Integrating moving conductance in the thermal solve / 步内热导回传

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_live --density 2700 --steps 2 \
  --plane 1 --layers 1 --mechanical-layers 1 --duration-s 6e-6 --heat-depth 7 \
  --cut-order 12 --heat-order 2
```

`--heat-order` applies Gauss integration in time to the moving contact
term of the thermal equation. At normalized time s rebuild the cut
pressure matrix on the quadratic penetration trace. Weight this matrix
by 1−s for the previous nodal temperature excess and s for the unknown
endpoint. Reassemble on each coupled trial. Start iteration with the
previous endpoint pressure and require at least one corrected solve.
Bulk conduction and background cooling still use backward Euler.
`moving_heat_J` integrates the recomputed trial flux at the accepted
state. Compare it with the independent `shoe_heat` bounds and inspect
the residual. A finite Gauss rule can miss a short pulse. No claim of
second-order accuracy for the coupled solution.

指定 `--heat-order` 后，热方程的移动接触项在时间上作高斯积分。
在归一化时刻 s，按二次压入轨迹切分重建法压矩阵。步初温差项取
权重 1−s，步末未知温差项取 s。每次耦合试算均重组，先用前一
步末法压起猜，再至少做一次修正求解。实体导热和背景散热仍用
后向欧拉。`moving_heat_J` 对已接受状态重算换热积分，需核查
残差及独立的 `shoe_heat` 区间。有限高斯点仍可漏掉短脉冲，
不能据此宣称耦合解二阶精度。

On this two-step synthetic case with consistent thermal capacity,
two Gauss points give 515.08497 pJ, within 515.07812–515.09886 pJ.
The maximum free-row thermal residual is below 1.14×10⁻¹³ W.

该合成两步一致热容算例，两点高斯求积为 515.08497 pJ，
落在 515.07812–515.09886 pJ 内，最大自由行热残差低于 1.14×10⁻¹³ W。

### A pulse between time samples / 时间采样点之间的接触脉冲

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 4 24; do
  python -m benchmarks.fixture_live --density 2700 --steps 2 --plane 1 --layers 1 \
    --mechanical-layers 1 --duration-s 6e-6 --heat-depth 7 --cut-order 12 --heat-space-order "$n"
done
```

`--heat-space-order` reverses the integration order. Sample both
triangles of every common cell using the given Gauss order on each
collapsed coordinate. Split the quadratic penetration at its time
roots at each site, then integrate the two affine temperature weights
on the positive intervals. For penetration 1−16(s−½)² nm the normalized
integral is 1/3 nm and the two weights each give 1/6 nm. Two time
Gauss points miss this pulse completely. Conversely, full-face spatial
samples can miss a thin active patch. Check the independent `shoe_heat`
bounds on the resulting trajectory before using either rule.

指定 `--heat-space-order` 可交换积分顺序。对每个共用单元的两个
三角形沿两个折叠坐标按给定阶次取高斯点，在每点按时间二次压入
的实根切分，再对受压时段分别积分两个线性温度权重。以
1−16(s−½)² nm 为例，正部归一化积分为 1/3 nm，两项权重各得
1/6 nm，时间两点高斯会完全漏掉该脉冲。反过来，全域空间采样
可能漏掉狭窄受压斑。两种求积均需对所得轨迹核对独立换热区间。

For the consistent two-step example, spatial orders 4 and 24 give
503.32631 and 514.98979 pJ. Both fall below their respective lower
estimates near 515.07813 pJ despite free-row residuals below
1.14×10⁻¹³ W. With both diagnostics enabled, `heat_difference_J`
subtracts the independent interval from the moving heat per step.
`outside_heat_steps` lists 1-based steps with differences excluding
zero. Overlap provides no guarantee of accuracy.

一致热容两步算例中，空间 4、24 阶得 503.32631、514.98979 pJ，
均低于相应下端约 515.07813 pJ，尽管自由行残差均低于 1.14×10⁻¹³ W。
同时启用两项检查时，`heat_difference_J` 为各步移动换热量减去独立
区间。`outside_heat_steps` 列出差值不包含零的步号，从 1 开始。
区间重叠也不能保证精度。

### Refining a narrow pressure front / 细分狭窄受压前沿

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in 0 3 6; do
  python -m benchmarks.fixture_live --density 2700 --steps 2 --plane 1 --layers 1 \
    --mechanical-layers 1 --duration-s 6e-6 --heat-depth 7 --cut-order 12 \
    --heat-space-order 4 --front-depth "$d"
done
```

With `--heat-space-order`, `--front-depth` subdivides triangles
whose space-time Bernstein coefficients include both signs. Retain
the same P2 polynomial and P1 thermal mesh. Skip triangles with no
positive coefficient. Split each mixed triangle into four, transferring
its control values and physical coordinates together. At the selected
depth integrate any remaining mixed triangles using the specified
spatial order. The process can still miss narrow patches and can
cost 4 to the depth for a front sweeping across the shoe. An analytic
compressed disk invisible both at nodes and at the initial quadrature
sites tests the subdivision.

在 `--heat-space-order` 路径中，`--front-depth` 对时空 Bernstein
系数含正负两种符号的三角形细分。保持原 P2 多项式与 P1 热网格。
没有正系数的区域跳过。每个混合三角形分为四片，同步传递控制值和
物理坐标。末层仍为混合时按指定空间阶次求积，仍可能漏掉窄斑。
前沿扫过整个鞋面时计算量可随深度按 4 的幂增长。另以节点和初始
求积点均未命中的受压圆盘作解析对照。

At fixed order 4, consistent heat moves from 503.32631 to
515.03820 to 515.08515 pJ. Both steps lie outside the independent
bounds at depths 0 and 3. At depth 6 both overlap. The two-point
time rule on cut triangles gives 515.08497 pJ.

固定四阶，一致热容的换热量依次为 503.32631、515.03820、
515.08515 pJ。零层与三层时两步均落在独立区间之外，六层时
两步均重叠。按受压区切分后用时间两点高斯得到 515.08497 pJ。

### Where heat leaves the shoe / 鞋面换热的位置

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in 3 5 6; do
  python -m benchmarks.fixture_live --density 2700 --steps 2 --plane 1 --layers 1 \
    --mechanical-layers 1 --duration-s 6e-6 --heat-depth 7 --cut-order 12 \
    --heat-space-order 4 --front-depth "$d" --heat-moments
done
```

For signed heat dQ on the shoe, report integrals of (x−0.018 m) dQ
and y dQ in bench coordinates. The two rows of `shoe_heat.moment_Jm`
contain lower and upper estimates in J·m for x and y respectively.
For each P1 temperature shape multiply the Bernstein weights by
the additional linear coordinate. A third-degree barycentric monomial
with exponent n on vertex l gains a factor (n+1)/6 when averaged
after multiplication by λₗ. Use the resulting positive weights for
the same convexity bounds. Check endpoint and moving moments from
the nodal heat loads. No division by signed heat is needed, even
when the total cancels.

对鞋面有符号热量 dQ，按实验台坐标计算 (x−0.018 m) dQ 与 y dQ
的积分。`shoe_heat.moment_Jm` 两行依次为 x、y 一阶矩的上下端，
单位 J·m。对温度形函数加权时再乘一次坐标，三次重心单项式乘以
第 l 个形函数后，均值多出 (n+1)/6 因子，n 为原单项式在顶点 l
的指数。用所得非负权重求凸性界，另从节点热载荷求端点和移动
一阶矩。即使总换热量抵消也无需除以零。

At depth 6 with consistent thermal capacity, moving moments are
0.831487 and 1.783018 pJ·m, within the corresponding estimates.
The endpoint moments exceed both upper estimates. The sign-changing
control with uniform pressure and excess y/W−½ K has zero total
heat and a nonzero y moment.

六层一致热容的移动换热矩为 0.831487、1.783018 pJ·m，均落在对应区间。
端点换热矩均高于各自上端。均匀压力、温差 (y/W−½) K 的变号对照中，
总热量为零，y 向一阶矩非零。

### Choosing a bulk damping model / 选择实体阻尼参数

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_damping --modes 1 4 --ratios .01 .02 --steps 2 4
```

At the synthetic heated equilibrium, find mass-normalized modes Φ of
the full active tangent. For two one-based mode indices, match prescribed
diagonal loss projections using 2ωᵢζᵢ = α + β(ΦᵀKbulkΦ)ᵢᵢ. Using ωᵢ²
in place of the bulk projection would also damp the stops. Report the
scaled condition, modal residuals, bulk fractions, all projected ratios
and the largest off-diagonal entry of the reduced damping matrix divided
elementwise by 2√(ωᵢωⱼ). A dependent pair or negative fitted parameter
leaves the fit unresolved. Report all poles of the retained damped block
because the damping matrix generally couples modes. The projections
are neither measured damping ratios nor an identification of poles.
Clustered modes can change basis. Check mode shapes before comparing
across different meshes. The dynamic runs reuse the fitted parameters,
recomputing the bulk matrix as temperature changes.

在合成预热平衡点，对含活动接触的完整切线求质量归一化模态 Φ。
按从 1 开始的两个模态号，使用 2ωᵢζᵢ = α + β(ΦᵀKbulkΦ)ᵢᵢ
匹配指定对角损耗投影。若改用 ωᵢ²，将同时计入接触弹簧刚度。
报告缩放条件数、模态残差、实体刚度占比、全部对角投影及阻尼
矩阵逐项除以 2√(ωᵢωⱼ) 后的最大非对角项。两约束相关或系数负值时
保留未决。阻尼通常耦合模态，保留截断系统的全部极点。损耗投影
不是实测阻尼比或极点辨识。密集模态的基可改变，跨网格比较前应
核对振型。动态计算复用拟合参数，并随温度更新实体刚度。

For the default coarse mesh, synthetic targets of 1% and 2% on
modes 1 and 4 give α ≈ 635.18 s⁻¹, β ≈ 1.02558 µs. Their bulk fractions
are 0.1454 and 0.1980. The sixth projection is about 13.0% and maximum
normalized coupling 0.0181. Four-step exposure changes from 13.233049
to 13.233030 nrad. These values depend on the assumed loss model.

默认粗网格第 1、4 模态取 1%、2% 合成目标，得到 α 约 635.18 s⁻¹，
β 约 1.02558 µs。两者实体刚度占比分别为 0.1454、0.1980。
第六模态投影约 13.0%，最大归一化耦合为 0.0181。四步曝光均值
由 13.233049 变为 13.233030 nrad，结果依赖损耗假设。

### Comparing mode shapes / 振型对照

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_mac --modes 1 4 --ratios .01 .02
```

Keep the 20×4×2 thermal grid and compare 10×2×1 and 20×4×2 mechanical
meshes with independent coupled equilibria. Interpolate coarse P2
modes at all fine P2 nodes, using unchanged bench vector components.
Uniform subdivision with the same tetrahedral orientation preserves
each coarse polynomial. Check the resulting Gram matrix with fine
consistent mass. Report the entire modal assurance criterion matrix,
retained squared projection and principal cosines, without assigning
one-to-one matches. Compare the coarse damping parameters projected
on the finer basis against a separate fit by index. Add `--reverse-z`
to repeat with both mechanical grids reversed.

固定 20×4×2 热网格，力学网格 10×2×1 和 20×4×2 分别重求耦合平衡。
同方向等比细分保留粗网格 P2 多项式，在所有细网格节点插值，向量
分量仍在实验台坐标系。用细网格一致质量检查 Gram 矩阵，保留完整
模态置信准则矩阵、保留子空间投影平方和及主角余弦，不强制逐一配对。
对照粗网格参数在细网格的损耗投影与按序号重拟合的结果。
`--reverse-z` 同时反转两种力学网格的剖分。

For six retained modes, forward coarse mode 1 has squared overlaps
0.361 and 0.629 with fine modes 1 and 2. Coarse mode 4 overlaps
fine mode 5 by 0.875. Yet the smallest principal cosine is 0.9918.
Reversed mode 1 overlaps fine mode 2 by 0.9714. Ordinal matching
alone is unreliable in this synthetic calculation.

保留六阶时正向粗网格第一阶与细网格前两阶的平方重叠分别为 0.361、
0.629，粗第四阶与细第五阶为 0.875，而最小主角余弦为 0.9918。
反向粗第一阶与细第二阶为 0.9714。合成算例仅按序号配对不可靠。

### Three local harmonic probes · 三点谐响应

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_sensors --frequencies 5000 10000 20000 --alpha 635.18 --beta 1.02558e-6
```

Hold the bulk damping parameters (s⁻¹ and s) fixed across both meshes above.
Drive the first listed point along +z and read +z at all three bench points.
Each 6/12-mode block retains off-diagonal damping. For exp(+iωt), differentiate
the complex displacement per force by solving Z dq = −dZ q for fractional
changes of α and β. Stack real and imaginary components with equal weights.
The singular values in m/N describe local sensitivity only. No noise model,
absolute parameter identification or finite-amplitude contact changes are implied.

固定前述两网格的实体阻尼参数（s⁻¹ 和 s），首点沿 +z 驱动，三点均测 +z。
保留六阶和十二阶子空间的非对角阻尼，按上式计算复柔度对两参数相对变化
的导数，实虚部等权堆叠。奇异值只描述局部灵敏度，未给噪声模型，不能据此
认定可实测辨识或推断有限振幅开离。可加 `--reverse-z` 反转剖分。

At 20 kHz the synthetic driving-point real compliance changes from 453 to
584 nm/N on refinement from six to twelve fine-grid modes. The third fine
mode is near 20.046 kHz. Large sensitivities coexist with truncation error.
20 kHz 下细网格从六阶增至十二阶，驱动点柔度实部从 453 变为 584 nm/N。
第三阶约 20.046 kHz，高灵敏度并未消除截断误差。

### Signed heat at each P1 node · 逐节点有符号换热

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in 3 5 6; do
  python -m benchmarks.fixture_live --density 2700 --steps 2 --plane 1 --layers 1 --mechanical-layers 1 --duration-s 6e-6 --heat-depth 7 --cut-order 12 --heat-space-order 4 --front-depth "$d" --local-heat
done
python -m unittest discover -s tests -p test_fixture_local_heat.py
```

Carry the three nonnegative parent triangle hats through subdivision.
Apply the same signed heat bounds with each hat as a weight, then
assemble using nonnegative thermal interpolation. Each step's `shoe_heat`
reports zero-based `node_ids`, paired lower and upper `nodal_J` and the
endpoint and moving estimates with all out-of-range indices. These
are loads against basis functions, not point fluxes. Keep raw reversed
limits in `inverted_ids` as unresolved. Floating point is not directed
rounding. Bounds concern the interpolated trajectory only.

细分时传递父三角形三个非负形函数，用其加权计算有符号换热区间，
通过热网格非负插值装配。每步 shoe_heat 按从零开始的节点编号列出
节点载荷上下限、端点及移动积分估计和越界编号，单位 J，并非点热流。
浮点未采用定向舍入，倒置区间保留原值并列入 inverted_ids，视为未决。
仅对插值轨迹作比较。

For a hidden pulse 1−16(s−½)² nm and excess y/W−½ K over 1 s,
two time sites miss all six loads. Both net heats vanish, yet nodal
loads are (−5,−3,2,−2,3,5)/45000 J. In the live synthetic run above
both steps at depth 3 miss nodes 9,10,21,31,32 for both capacity
models. No moving load is outside at depths 5 and 6.
1 s 内上述合成脉冲配以横向反对称温差，两点时间求积与参考总量均为零，
六个节点却全部漏算。上述动态算例两种热容在前沿深度 3 时两步都在
9、10、21、31、32 号节点越界，深度 5、6 时移动积分均未越界。

### Full tangent and fixed areas · 全阶切线与固定面积

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for option in "" "--patches"; do
  python -m benchmarks.fixture_sensors --full $option --frequencies 5000 10000 20000 --alpha 635.18 --beta 1.02558e-6
done
```

`--full` solves the sparse harmonic system and both sensitivity equations
on the same loaded tangent (942 or 5532 free DOFs). Compare absolute
complex differences on each mesh. Point self-compliance is mesh sensitive.
`--patches` changes the observable and loading together. Read top-face
average +z over each (xmin,xmax,ymin,ymax) rectangle in metres and drive
the first with uniform traction of unit resultant. Each P2 triangle gives
one third of its area to each edge midpoint and zero to vertices.

全阶选项在同一受载切线上直接解复频响及两列导数，逐网格比较复差的模。
点力自柔度对网格敏感。面积选项同时改变加载和读数，按米给出顶面矩形
(xmin,xmax,ymin,ymax)，首区均匀施加单位合力，各区测 +z 平均位移。
二次三角形各边中点权重为面积的三分之一，顶点权重为零。

| 20 kHz, first channel / 首通道 (nm/N) | Direct real coarse → fine / 全阶实部粗→细 | Fine absolute error 6 → 12 modes / 细网格绝对误差 |
|---|---:|---:|
| Point / 点 | 487.42 → 713.22 | 260.50 → 129.37 |
| Area / 面 | 327.24 → 441.82 | 99.02 → 12.02 |

The synthetic area response still changes substantially across grids
near the third mode. These solves test modal truncation at fixed contact,
without proving spatial convergence or a measured loss model.
合成面积响应在第三阶附近仍有明显网格差异。这里只检验固定接触切线的
模态截断，空间收敛与阻尼实测辨识仍未决。

### Mesh and loss together / 空间与阻尼交互

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.fixture_loss_grid
```

Hold the three top rectangles and 635.18 s⁻¹ mass coefficient fixed.
Halve the bulk coefficient from 1.02558 µs. For each mesh subtract
the original full complex response from the changed one, then subtract
the coarse increment from the fine increment. All components, magnitudes
and linearization remainders use m/N. At the driven patch at 20 kHz
the imaginary increment changes sign (+47.46 to −637.92 nm/N).
The mixed difference has magnitude 713.08 nm/N, versus 0.173 at 10 kHz.
On the fine mesh, linearizing in loss misses 287.26 nm/N at 20 kHz.
Inspect both direct solves and modal errors. These are synthetic
fixed-tangent samples, with no guarantee between frequencies or meshes.

固定三块顶面测区及 635.18 s⁻¹ 质量系数，把体刚度系数从 1.02558 µs
减半。各格分别用修改后的全阶复响应减去原值，再取细格增量减粗格增量。
分量、模和线性化余项均以 m/N 报告。20 kHz 施力区虚部增量从
+47.46 变到 −637.92 nm/N，交互差模 713.08 nm/N，10 kHz 仅 0.173。
细格 20 kHz 损耗线性化遗漏 287.26 nm/N。可复核两次直接求解和模态误差。
限合成固定切线样点，不外推至频带或连续域。

### Retry a coupled step on a local heat miss / 节点换热越界后重新耦合

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.fixture_live --density 2700 --steps 2 --plane 1 --layers 1 --mechanical-layers 1 --duration-s 6e-6 --heat-depth 7 --cut-order 12 --heat-space-order 4 --front-depth 3 --max-front-depth 6 --local-heat
```

With a maximum front depth, check total and each nodal exchange before
committing a converged trial. On a miss, increase front subdivision by
one, rebuild the moving Robin operator and solve again from the last
accepted state. The trial only supplies a predictor. Each step starts at
the requested initial depth. See front_checks for rejected trials.
Depth exhaustion, inverted bounds or iteration failure leave the step
unresolved. Both capacity models above retry 3 → 4 twice. In the
single-step control in test_fixture_retry the total is inside at depth
2 while node 21 is outside. A pass indicates consistency with the
interpolated path intervals. Loose intervals can miss errors.

设置最大前沿深度后，每次收敛试算提交前核对总量和各节点换热量。越界则
前沿细分加一级，重建移动 Robin 算子，从上次已接受状态重新耦合。试算值
仅供预测。每步从指定初始深度开始，front_checks 保留拒绝记录。深度耗尽、
区间倒置或迭代失败均为未决。上例两种热容各两步均从 3 加到 4。
test_fixture_retry 单步对照在深度 2 总量入界，但 21 号节点越界。
仅核对插值轨迹区间的一致性，区间过宽仍可能漏检。

### From nodal exchange to temperature / 从节点换热到温度

With local moving heat enabled, inspect `shoe_heat.frozen_pressure_error`.
Hold the previous temperature, mechanical path, step size and other
discrete loads fixed. Compare the trial endpoint with the endpoint using
exact exchange along that pressure path and affine temperature history.
For the trial temperature subtract the nodal energy interval from the
energy required by the other discrete equations. Let q bound the component
magnitudes of this residual on free nodes. The endpoint operator dominates
D, the diagonal lumped capacity (one fifth of it for consistent P1), since
conduction, background exchange and the endpoint part of the moving Robin
operator are positive semidefinite. For station row l, the temperature
error is bounded in exact arithmetic by
`norm(q/sqrt(D)) * norm(l/sqrt(D))`. The two-step example above gives
maximum station estimates about 0.46 pK lumped and 2.29 pK consistent.
These are conditional estimates without outward rounding. They omit
previous-step, pressure feedback, spatial and time discretization errors.

开启局部移动换热后，固定上步温度、力学轨迹、步长及其余离散载荷。
用其余方程要求的能量减去试算温度对应的节点能量区间，取自由节点
残差绝对值上限 q。导热、背景换热与仿射温度下移动 Robin 项的末态
导数均半正定，故末态算子下界 D 可取集中热容对角阵，一致 P1 时取其
五分之一。测点行 l 的温差界为上述两个范数之积。前述两步算例测点
最大估计约为 0.46 和 2.29 pK。仅比较固定压力轨迹下换热积分及方程
残差，未作定向舍入，不含前步、压力反馈及空间和时间离散误差。

### Across accepted steps / 已接受时步间传递

The same command reports `frozen_history_error` from identical initial
temperatures. In capacity coordinates the previous state enters through
I − C⁻¹ᐟ² F C⁻¹ᐟ², with C the free capacity and F the positive semidefinite
earlier-temperature exchange block in J/K. A space-time Bernstein maximum
bounds positive penetration by p nm. P1 interpolation rows have norm at
most one. Integrating the weight 1−s gives
ρ = dt × 400 × p × shoe area / (2 min D), bounding the largest eigenvalue
of C⁻¹ᐟ² F C⁻¹ᐟ². Multiply the previous capacity norm bound by max(1,ρ−1)
and add the local dual norm. The example gives final maximum station
estimates of 0.914 and 4.571 pK. The comparison freezes the entire
computed pressure sequence. Mechanical response to a changed temperature
can still move the front.

同一命令从相同初温逐步传播。自由热容 C 下，上步温度通过
I − C⁻¹ᐟ² F C⁻¹ᐟ² 进入方程，F 是上步温度对应的半正定换热块（J/K）。
用时空 Bernstein 系数最大值限制正压入量 p（nm），利用 P1 插值行范数
至多为一及时间权重 1−s 的积分，得上式特征值上限 ρ。上步热容范数界乘
max(1,ρ−1) 再加当步对偶范数。示例末态测点最大估计为 0.914 和
4.571 pK。冻结整段已算压力历程，温度变化引起的力学前沿移动仍未计入。

### A local pulse with mechanical feedback / 局部热扰动与力学反馈

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_perturbation
```

Apply ±100 nJ at free node 21 during the first 3 µs step only, starting
from the same steady solution. Repeat the full two-step pressure iteration.
For each accepted step write the heat equation as
(A+R)T₁ = (C/Δt−L)T₀ + q. Here L and R are the early and late moving
contact matrices. Propagate the pulse on the baseline matrices. Separately
propagate (L−L′)T′₀ + (R−R′)T′₁ through those same matrices, using the
perturbed temperatures and operators denoted by primes. Positive values
add heat to the right hand side. The sum should recover the temperature
change up to residual and rounding errors. Inspect closure_K over all
nodes and the two residual_W values before interpreting the 45 stations.

For +100 nJ at spatial order 4 and front depth 4, the last step's largest
absolute feedback at the stations is 0.443 pK with lumped capacity and
2.697 pK with consistent capacity. The corresponding tilt changes are
+0.0000437 and −0.0001977 nrad. The finite perturbation probes one
direction only. This synthetic calculation gives no enclosure for
quadrature errors, changes of contact state or the continuous solution.

同一稳态起步，仅在首个 3 µs 时间步给自由节点 21 加入 ±100 nJ，重算两步
压力反馈。上式 L、R 是接触换热的前后端矩阵。用基准矩阵分别推进外加
热量和压力变化引起的等效热源 (L−L′)T′₀ + (R−R′)T′₁，撇号表示扰动后的解，
正值增加热输入。两项之和与实际重算温差的偏离由方程残差与舍入造成。
先查全节点 closure_K 和两组 residual_W，再查 45 个测点。

空间阶次 4、前沿深度 4 时，+100 nJ 算例末步集中与一致热容的测点最大
绝对反馈为 0.443、2.697 pK，倾角增量分别为 +0.0000437、−0.0001977 nrad。
仅合成单方向有限扰动，未包围求积误差、接触状态变化或连续体解。

Keep the same 3 µs pulse when refining time. `first_pulse_J` stores the
integrated energy vector, spread evenly over the initial `pulse_steps`
steps. Withdraw the same energy at node 20 (x = 18 mm) as is added at
node 21 (x = 20 mm), both at y = 4 mm and z = 0. This imposed redistribution
has zero net source at every step. It still changes temperature and tilt.

加密时固定 3 µs 脉宽，将 `first_pulse_J` 记录的总能量向量均摊到最初
`pulse_steps` 步。节点 20（x = 18 mm）与 21（x = 20 mm）都在 y = 4 mm、
z = 0。从前者取出后者所加的热量，各步净扰动为零，温度与倾角仍会变化。

```sh
for n in 1 2 4; do
  OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_perturbation --substeps "$n" --return-node 20 --energy 1e-7 --depth 2
done
```

### Patch compliance extrema / 测区柔度极值

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.fixture_band
```

Keep the first driven rectangle and loss settings of fixture_loss_grid.
At each frequency solve Dq = p for unit normal load p with the full
constrained tangent. For D = K−ω²M+iωC, reuse its factorization for
D dq/df = 2π(2ωM−iC)q. With h = pᵀq, bracket sign changes of
2 Re(conj(h) dh/df) between nine samples over 18–22 kHz. Compare the
roots and samples including both boundaries. A failed solve leaves the
scan incomplete. This sampling can miss multiple stationary points in
one interval. The 1 µHz root solver setting gives no physical accuracy
guarantee.

Halving the bulk coefficient moves the largest candidate on the coarse
mesh from 21086.68 to 21123.11 Hz and on the finer mesh from 20040.23 to
20040.10 Hz. The corresponding magnitudes increase from 797.82 to 1322.65
and from 1050.07 to 1743.94 nm/N. The sign of the small frequency shift
is mesh sensitive. This comparison concerns synthetic fixed tangents.

沿用 fixture_loss_grid 首个施力矩形和阻尼设定。在每个频率用完整约束
切线求单位法向载荷响应，并按上式复用分解求频率导数。在 18–22 kHz
九个采样之间搜索柔度模平方导数的变号根，与含边界的样本一起比较。
求解失败保留未决。一个区间内多个驻点仍可能漏检，求根设置 1 µHz
不能作为物理精度依据。

体刚度阻尼系数减半后，粗格最大候选由 21086.68 移到 21123.11 Hz，
较细格由 20040.23 移到 20040.10 Hz。模分别由 797.82 增至 1322.65、
由 1050.07 增至 1743.94 nm/N。小幅频移的符号随网格改变，仅合成
固定切线对照。

### Stationary frequency sensitivity / 驻点频率灵敏度

The same command reports the second frequency derivative and the mixed
derivative of F = |h|² with respect to frequency f and a scale b on the
current bulk damping coefficient. At a simple stationary point, implicit
differentiation gives df/db = −Ffb/Fff. The code differentiates the full
forced system for both derivatives. Small curvature makes this ratio
sensitive. Inspect both terms and the original slope.

At nominal damping df/db is −86.23 Hz on the coarse mesh and +8.84 Hz
on the finer mesh. Linear extrapolation to b = 0.5 gives shifts +43.12
and −4.42 Hz, compared with +36.43 and −0.127 Hz from the separate
solves. At the halved coefficient, rescaling that new coefficient gives
−3.24 Hz on the finer mesh. The local slope changes sign. Peak identity
between these two stationary solutions remains unverified.

同一命令输出模平方 F 对频率 f 的二阶导数及其与当前体刚度阻尼倍数 b
的混合导数。对完整受迫系统求导，简单驻点处由隐式微分得到
df/db = −Ffb/Fff。曲率较小时该比值敏感，需同时核对分子、分母和原斜率。

标称值处粗格、较细格 df/db 分别为 −86.23、+8.84 Hz。线性外推到
b = 0.5 得 +43.12、−4.42 Hz，另行重算仅 +36.43、−0.127 Hz。
在已经减半的系数处，以新系数为基准的较细格灵敏度为 −3.24 Hz。
局部斜率反号，尚未核实两驻点属同一峰支。

### Reversal of peak drift / 峰位漂移转折

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.fixture_band_turn
```

Reuse the previous 21–21.5 and 20–20.5 kHz brackets on the coarse and
finer meshes respectively. At each multiplier s of 1.02558 µs, divide
the local frequency derivative by s before comparing slopes. Search
sign changes only across adjacent successful samples. Require one
detected interior maximum, larger than the bracket endpoints, with
negative curvature. Inspect failed brackets and intermediate evaluations.
A zero of this slope is a candidate turning point. A branch swap or an
undetected extra peak can still invalidate its interpretation.

粗格和较细格分别复用 21–21.5、20–20.5 kHz 区间。以 1.02558 µs 为
基准，阻尼倍数为 s 时先将局部频移导数除以 s。仅在相邻成功样本之间
查找变号，要求仅发现一个内部极大值，强于区间两端且曲率为负。
需检查失败区间及中间试算。斜率零点仅为转折候选，仍可能换支或漏峰。

### Screen for missed compliance peaks / 筛查漏检柔度峰

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in 1 .5; do
  for n in 1 2; do
    python -m benchmarks.fixture_band_envelope --scale "$s" --factor "$n" --tolerance 1e-9 --budget 32
  done
done
```

For the same collocated unit load p, symmetrize the assembled matrices
to remove small antisymmetric roundoff. Assume positive definite mass,
positive mass damping and positive semidefinite bulk stiffness. Then
C is positive definite. On each interval in angular frequency ω > 0,
linearly interpolate the endpoint displacements X. The force residual
r = p−DX gives the identity

    h = pᵀ D⁻¹ p = Xᵀ(p+r) + rᵀ D⁻¹ r,
    |rᵀ D⁻¹ r| ≤ (r* C⁻¹ r)/ω.

The first line uses transpose without conjugation. For the inequality,
scale D on both sides by C⁻¹ᐟ². The result has a real symmetric part
plus iωI, so its inverse norm is at most 1/ω. Use cubic Bernstein
controls for r and quartic controls for Xᵀ(p+r). By convexity the
cubic controls of r individually evaluated in the damping energy,
divided by the left angular frequency, bound the error as a Bernstein
polynomial. Elevate this bound to degree four, add the magnitudes of
the corresponding readout controls and take the largest coefficient.

Bisect the interval with greatest upper estimate. Compare it with the
best sampled lower estimate, retaining every interval that can still
contain a global maximum. Only the amplitude gap drives termination.
The frequency range may remain broad or disconnected. Exceeding the
refinement budget with too large a gap leaves the result unresolved.
This check is conditional on exact arithmetic for the symmetric
discretization. Linear solves and rounding have no verified enclosure.
Neither continuity of the peak branch nor continuum accuracy follows.

在同一施力与观测测区，先对装配矩阵取对称部分以去除微小反对称舍入差。
假设质量正定、质量阻尼系数为正、体刚度半正定，故 C 正定。在正角频率
区间上线性插值两端位移得 X，按上式由力残差 r 修正柔度。等式使用
普通转置。将 D 两侧同乘 C⁻¹ᐟ² 得实对称矩阵加 iωI，逆矩阵范数至多
1/ω。以三次 Bernstein 系数表示 r，以四次系数表示修正值。由凸性，
对各残差系数求阻尼逆矩阵二次型并除以左端角频率得到误差上界多项式。
升至四次，与修正值各系数的模相加，取最大系数。

每轮二分上估计最大的区间，与已采样下估计的最大值比较，保留所有仍
可能含全局峰的区间。仅以幅值缺口判断，频率区间可能较宽或不连通，
耗尽预算仍超限则未决。仅针对精确算术下的对称离散模型，未包围浮点和
求解误差，不能据此认定峰支连续或连续体精度。

### Peak transfer across damping intervals / 跨阻尼区间的主峰转移

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 1 2; do
  python -m benchmarks.fixture_band_envelope --factor "$n" --scale .75 --scale-edges .5 .625 .75 .875 1
done
```

Hold the displacement interpolant from the 0.75 scan fixed throughout.
At every frequency the corrected compliance and residual are affine in
bulk damping β. The energy r* C⁻¹ r is convex in β since it is the
supremum over complex z of 2 Re(z* r)−z* C z. The previous cell upper
estimate is therefore convex. At the best sampled frequency, project
the corrected compliance on the fixed nominal phase and subtract the
energy error. This gives a concave lower estimate. If the upper minus
the lower estimate is strictly negative at both damping endpoints, the
cell cannot contain the global maximum anywhere between them. Repeat
for all cells, including those already excluded at the reference value.
This test retains disconnected bands when distinct peaks can compete.

For the four consecutive scale intervals the total widths retained
on the finer mesh are 375, 250, 375 and 750 Hz. A switch inside these
ranges remains unresolved. The amplitude tolerance applies to the
reference scan only. Python takes physical `beta_edges` in seconds.

固定 0.75 倍时的位移插值。修正柔度和残差对体阻尼系数 β 为仿射，
上式的能量可写为一族仿射函数的上确界，故为凸函数，各频段上估计
也为凸。在标称最佳采样频率，把修正柔度投影至固定标称相位，再减
能量误差，所得下估计为凹。上减下在阻尼区间两端均严格为负，即可
在整个区间排除此频段。重新检查所有频段，保留可能换支的不连通区间。
较细网格四个相邻阻尼区间保留总宽分别为 375、250、375、750 Hz，
其中仍可能换支。幅值容差仅适用于标称扫描。Python 接口的
`beta_edges` 以秒为单位。

### Registered pulse and time interaction / 固定面域脉冲的时空交互

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for axis in thermal_plane thermal_layers; do
  python -m benchmarks.fixture_patch_pulse "$axis"
done
```

Transfer 100 nJ uniformly from x=16–18 to 18–20 mm on the z=0 face,
y=0–4 mm, over the first 3 µs. Cool for another 3 µs. Integrate P1
shape functions on each fitted triangle so the net energy is zero and
the x moment is 2×10⁻¹⁰ J m on every grid. Each mesh has its own
equilibrium and unperturbed trajectory. Compare the changes caused by
the pulse on the same 45 stations and separately track pressure feedback.

At switch-off and final time subtract the spatial change at full dt
from the spatial change at half dt. With consistent heat capacity,
2→4 steps and fixed mechanical mesh the interaction in tilt is
−0.0000385 then +0.0000777 nrad for in-plane thermal refinement.
Doubling the thermal layers instead gives +0.0001350 then −0.0003233
nrad. These are differences of synthetic responses. Neither a small net
energy nor two levels imply convergence. The 20 nrad question stays open.

在 z=0、y=0–4 mm 的面上，前 3 µs 从 x=16–18 mm 向 18–20 mm
均匀转移 100 nJ，随后冷却 3 µs。在贴合边界的三角形上积分 P1 形函数，
各网格净能量为零，x 向一阶矩为 2×10⁻¹⁰ J m。每个网格单独重算平衡
及无扰动轨迹，在同一组 45 个测点比较扰动，并单列压力反馈。

在停热和末时刻，以半时间步时的空间变化减去原时间步时的空间变化。
一致热容、2→4 步且力学网格固定，面内热网格加密时倾角交互量分别为
−0.0000385 和 +0.0000777 nrad，厚度层数加倍时为 +0.0001350 和
−0.0003233 nrad。均为合成响应差，净零能量和两档加密不足以判断收敛，
20 nrad 仍未决。

### Exposure of a signed interaction / 有符号交互项的曝光

```sh
for axis in mechanical_layers thermal_plane; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.fixture_pulse_exposure "$axis"
done
```

Use the same registered pulse. Subtract the baseline angle and velocity
at every time node on each grid. Split the requested exposure at the
union of all time knots. On each common segment combine the four
quadratic Newmark interpolants with signs +both −time −space +base.
Integrate that polynomial and inspect its two limits and any interior
stationary point. Keep each component's endpoint mismatch and compare
against the signed sum of separately integrated means. Repeat
`--window START END` in seconds for other gates.

With in-plane thermal refinement, the 3–6 µs mean interaction is
−0.00000487 nrad despite a positive final value of +0.00007767 nrad.
The minimum −0.00004305 nrad occurs inside the window. For doubled
mechanical layers the same mean is +0.00001375 nrad. These extrema refer
to the interpolated synthetic changes only. The underlying time
integration and spatial errors remain unresolved.

沿用上述固定面域脉冲。各网格按时刻扣除无扰路径的倾角和角速度。
在四组时间节点的并集上分段，按 +双加密 −时间加密 −空间加密 +原网格
组合 Newmark 二次插值，逐段积分，并检查两端极限及内部驻点。
保留各分量端点不连续量，与各自积分再相减的均值核对。可重复指定
`--window START END`，单位秒。

面内热网格加密时，3–6 µs 平均交互量 −0.00000487 nrad，末值却为
+0.00007767 nrad，最小值 −0.00004305 nrad 在窗口内部。力学厚度层数
加倍时同窗平均为 +0.00001375 nrad。极值限于合成变化量的插值路径，
时间推进与空间误差仍未决。

### Common trigger uncertainty / 共同触发时刻的不确定性

```sh
for axis in mechanical_layers thermal_plane; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.fixture_pulse_exposure "$axis" > "../$axis.json"
  python -m benchmarks.fixture_gate "../$axis.json" 0 4e-6 1.5e-6
done
```

Allow the same trigger time in all four histories to vary from 0 to
4 µs with a fixed 1.5 µs exposure. Use the stored angles, rates and
times as exact binary inputs. Split at every knot and every knot minus
the width. On each trigger interval the exposure mean is a cubic since
each endpoint integrates a quadratic. Interpolate its four Bernstein
coefficients in rational arithmetic and bound the signed mean by their
range. Compare with actual endpoint values and bisect the interval with
the larger remaining extreme-value gap until both gaps fit the requested
tolerance. Return outward floating intervals even if the budget runs out.
The sampled triggers witness inner estimates and need not be optimizers.

For thermal in-plane refinement the minimum lies between −0.000038902
and −0.000038901 nrad. The maximum is still negative. For mechanical
layer refinement the minimum is positive. The enclosure applies only to
the supplied interpolants. Errors in the trajectories, their subtraction,
the clock model and the exposure width are outside the calculation.

四条轨迹的共同触发时刻在 0–4 µs 内变化，曝光宽度固定 1.5 µs。
把存储的角度、角速度及时间视为精确二进制输入。在每个节点及节点减
曝光宽度处分段。两个端点分别积分二次多项式，故均值对触发时刻分段
三次。用有理数插值得到四个 Bernstein 系数，用其范围包围有符号均值。
与区间端点值比较，优先二分极值缺口较大的区间，直至两端均满足容差。
耗尽预算也返回向外舍入区间，采样触发时刻只提供内估计。
面内热网格加密时最小值介于 −0.000038902 与 −0.000038901 nrad，
最大值仍为负。力学层数加倍时最小值为正。此包围只适用于给定插值，
未计轨迹计算及相减、时钟模型和曝光宽度误差。

### Trigger and width together / 共同触发与曝光宽度同时变化

```sh
for axis in mechanical_layers thermal_plane; do
  python -m benchmarks.fixture_gate_width "../$axis.json" 0 4e-6 1e-6 1.9e-6
done
```

Use the saved trajectories above. The four arguments are earliest
start, latest start, shortest and longest width in seconds. In start
and end coordinates, cut at every knot of either endpoint, clip each
rectangle to the allowed duration strip and triangulate. The signed
integral on one triangle is cubic. Elevate the strictly positive width
to the same degree. Their quotient is a convex combination of the
ratios of corresponding Bernstein coefficients, with weights
proportional to the basis functions times the width coefficients.
Compare with vertex values and bisect the longest edge of the triangle
responsible for the larger gap. Keep exact rational coefficients.

Allowing 1–1.9 µs instead of 1.5 µs admits both signs for the in-plane
thermal interaction. At a 4 µs trigger and 1.9 µs width the mean reaches
+0.00001002 nrad. The mechanical layer interaction stays positive.
These bounds have the same stored-trajectory limitations as above.

沿用上面的轨迹，四个参数依次为最早触发、最晚触发、最短宽度及最长
宽度（秒）。在起止时刻坐标平面按两端节点分格，用允许宽度区间裁切
矩形后剖分三角形。各三角形上有符号积分为三次，严格为正的宽度升至
同次。两者之商为对应 Bernstein 系数比值的凸组合，权正比于基函数
乘以宽度系数。比较顶点值并沿较大缺口所在三角形的最长边二分，
保持有理数系数。宽度从固定 1.5 µs 改为 1–1.9 µs，面内热网格交互可
正可负。4 µs 触发、1.9 µs 宽度时达到 +0.00001002 nrad。力学层数
交互仍为正，适用范围同上。

### Isolating front and mesh effects / 分离前沿和网格效应

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for axis in thermal_plane front_depth mechanical_layers; do
  python -m benchmarks.fixture_pulse_exposure "$axis" --substeps 4 --depth 2 > "../$axis-41.json"
  for c in interaction space_at_coarse_time space_at_fine_time time_at_coarse_space time_at_fine_space; do
    python -m benchmarks.fixture_gate "../$axis-41.json" 0 4e-6 1.5e-6 --contrast "$c"
    python -m benchmarks.fixture_gate_width "../$axis-41.json" 0 4e-6 1e-6 1.9e-6 --contrast "$c"
  done
done
```

Four then eight steps per phase give eight then sixteen steps in
total. The new front axis takes mixed-sign contact triangles one
subdivision deeper (2 to 3) in the thermal Robin integral with both
meshes fixed. Other axes keep that depth fixed and double the selected
mesh count. Take fine minus coarse on one axis at the stated level of
the other before optimizing over the common exposure. The default
interaction subtracts the coarse-time spatial effect from the fine-time
one at the same gate.

For widths 1–1.9 µs, the thermal in-plane interaction spans both signs
within [−5.292e−5, +3.341e−5] nrad. The mechanical layer change is
negative throughout at eight steps (maximum below −3.60e−7 nrad) but
reaches +7.47e−7 nrad at sixteen. The front interaction stays within
±1.21e−11 nrad, far too small to infer its physical sign without
bounding trajectory and subtraction errors. The 20 nrad question
remains open.

每阶段 4→8 步，全程 8→16 步。前沿轴只把热接触 Robin 积分中正负混合
三角形的细分深度从 2 增至 3，固定两套网格。其他轴固定深度、加倍所选
网格计数。指定另一轴的粗细档，在同一触发和窗宽下先求细减粗再寻极值。
默认交互为细时间档空间变化减去粗时间档空间变化。1–1.9 µs 窗宽内，
面内热交互有正有负，落在 [−5.292e−5,+3.341e−5] nrad。力学层数效应
在 8 步全负，最大值低于 −3.60e−7 nrad，16 步可达 +7.47e−7 nrad。
前沿交互在 ±1.21e−11 nrad 内，轨迹和相减误差未定，不能据此判断物理
符号。20 nrad 仍未决。

### Locating a change of sign / 定位换号时刻

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.fixture_pulse_exposure mechanical_layers --substeps 8 > ../mechanical32.json
for c in space_at_coarse_time space_at_fine_time; do
  for w in 1e-6 1.5e-6 1.9e-6; do
    python -m benchmarks.fixture_gate_zeros ../mechanical32.json 0 4e-6 "$w" --contrast "$c"
  done
done
```

Split the fixed-width cubic exposure contrast at knots as above.
Record exact zeros at knots and subdivision points separately from
identically zero intervals. On open segments ignore zero Bernstein
coefficients. Zero sign variations excludes a root and one proves a
single crossing by Descartes' rule after mapping to the positive
half-line. Keep multiple variations or exhausted budgets unresolved.
Times are seconds. The default 1 ps tolerance applies to the exact
rational bracket, before outward rounding.

对定宽曝光差按前述节点分段。节点和二分点的精确零值与恒零区间分别
记录。开区间上忽略 Bernstein 系数中的零项，映至正半轴后由笛卡尔
符号法则，零次变号可排除零点，一次变号可确定唯一穿越。多次变号
继续二分，仍无法分离或耗尽预算则保留未决。时间单位秒，默认 1 ps
作用于向外舍入前的有理数区间。

At widths 1, 1.5 and 1.9 µs the mechanical layer effect crosses zero
1, 1 and 0 times at sixteen steps, versus 2, 4 and 4 at thirty-two.
For 1.5 µs the finer history has negative signs at both trigger limits
but switches near 0.75810, 0.88943, 3.26250 and 3.47294 µs. This
isolates changes in the stored exposure curve only. Neither the
crossing count nor the physical sign has converged.

在 1、1.5、1.9 µs 三档窗宽下，力学层数效应在 16 步时依次穿零
1、1、0 次，32 步时为 2、4、4 次。1.5 µs 宽时细档在触发范围两端
均为负，却在约 0.75810、0.88943、3.26250 和 3.47294 µs 换号。
只定位已存曲线的变化，穿越次数和物理符号均未收敛。

### Damping and layer refinement / 阻尼和力学层数加密

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.fixture_pulse_exposure mechanical_layers --substeps 8 --alpha-per-s 635.18 --beta-s 1.02558e-6 > ../damped32.json
python -m benchmarks.fixture_gate_loss ../mechanical32.json ../damped32.json 0 4e-6 1.5e-6 1e-6 1.9e-6
python -m benchmarks.fixture_gate_zeros ../damped32.json 0 4e-6 1.5e-6 --contrast space_at_fine_time
python -m benchmarks.fixture_gate_width ../damped32.json 0 4e-6 1e-6 1.9e-6 --contrast space_at_fine_time
```

Reuse the undamped histories above and the synthetic bulk Rayleigh
coefficients of the harmonic probes. Hold α (s⁻¹) and β (s) fixed
on both mechanical grids, for both the control and perturbed pulse.
The stiffness term excludes contact springs. Dissipated mechanical
energy does not heat this model. At each time resolution compute
the layer increment with damping minus that without damping, before
varying the common exposure. The input checks include the registered
nodal energies, duration and step counts of corresponding histories.
An incomplete history prevents the contrast.

复用上节无阻尼轨迹及谐响应算例的合成瑞利系数。两套力学网格、基准
和扰动脉冲均固定 α（每秒）和 β（秒）。刚度项不含接触弹簧，未将
阻尼耗散返热。每个时间档先以有阻尼的层数变化量减去无阻尼的变化量，
再改变共同曝光。核对对应轨迹的节点脉冲能量、持续时间和步数等，
不完整轨迹不作比较。

At 32 steps the damped layer change stays below −3.896e−7 nrad
throughout the width band. Its difference from the undamped layer
change crosses zero six times at 1.5 µs exposure. Suppression of
the earlier sign switches depends on the assumed damping and the
stored trajectories. This does not select a damping model.

32 步时有阻尼的层数变化量在整个窗宽带均低于 −3.896e−7 nrad。
与无阻尼层数变化量之差在 1.5 µs 宽时穿零六次。前述换号消失
依赖所选阻尼参数和已存轨迹，不能据此选定阻尼模型。

### Isolating the two Rayleigh terms / 分离两项瑞利阻尼

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.fixture_pulse_exposure mechanical_layers --substeps 8 --alpha-per-s 635.18 > ../mass32.json
python -m benchmarks.fixture_pulse_exposure mechanical_layers --substeps 8 --beta-s 1.02558e-6 > ../stiff32.json
python -m benchmarks.fixture_gate_loss ../mechanical32.json ../damped32.json 0 4e-6 1.5e-6 1e-6 1.9e-6 --components ../mass32.json ../stiff32.json
for f in ../mass32.json ../stiff32.json; do
  python -m benchmarks.fixture_gate_zeros "$f" 0 4e-6 1.5e-6 --contrast space_at_fine_time
  python -m benchmarks.fixture_gate_width "$f" 0 4e-6 1e-6 1.9e-6 --contrast space_at_fine_time
done
```

Use the undamped and combined trials above. Repeat with mass damping
alone and bulk stiffness damping alone. At fixed time resolution let D
be the mechanical layer increment in the pulsed tilt response. Report
the separate changes from D(0,0) and the interaction
D(α,β)−D(α,0)−D(0,β)+D(0,0). Form each contrast at a common trigger
before optimizing. Subtract stored knot angles and rates as exact
rationals and reject mismatched component settings or paired knots.

沿用上节无阻尼和两项共同施加的结果，分别单独施加质量阻尼及实体
刚度阻尼。固定时间档，令 D 为脉冲倾角响应的力学层数变化量。分别
报告相对 D(0,0) 的单项变化和上述交互项。各项按同一触发时刻作差
后再求极值，按有理数精确扣减所存节点角度和角速度，拒绝参数或
配对轨迹时间节点不一致的输入。

At 32 steps the mass term alone retains four layer-effect crossings at
1.5 µs. With the stiffness term alone D stays below −3.897e−7 nrad
over the entire width band. The maximum interaction exceeds 1.408e−7
nrad, larger than the largest absolute mass-only change (below 9.963e−8
nrad). A small effect in isolation does not justify ignoring coupling.
All bounds apply to the stored interpolants only.

32 步时仅施加质量阻尼，1.5 µs 曝光仍有四次层数效应换号。仅施加刚度
阻尼时 D 在整个窗宽带低于 −3.897e−7 nrad。交互最大值超过 1.408e−7
nrad，大于单独改变质量阻尼的最大绝对影响（小于 9.963e−8 nrad）。
单项影响小仍须检查耦合。以上只包围所存插值。

### Joint time refinement holdout / 跨时间档同窗留出

```sh
python -m benchmarks.fixture_gate_signs ../mechanical_layers-41.json ../mechanical32.json 0 4e-6 1e-6 1.9e-6
```

Use the two undamped files above. Require identical rows and angle
traces at the repeated sixteen-step resolution. For each strict sign
triple, seek one trigger and width shared by eight, sixteen and
thirty-two steps. Multiply each fine-minus-coarse layer change by its
requested sign and take the minimum at that gate. A positive vertex
value witnesses the triple. On each triangle the smallest of the
three upper Bernstein bounds bounds this minimum from above.
Exclude a triple only if all triangles have nonpositive upper bounds.
Subdivide inconclusive triangles within the requested per-pattern
budget. Zeros do not count as either sign.

All four triples starting negative occur. The others are excluded for
the stored histories. Near a 0.5 µs trigger and 1 µs width the layer
changes are about −2.059e−6, +1.418e−7 and −1.579e−6 nrad. At 4 µs
and 1 µs they are −5.398e−5, −4.511e−5 and +4.780e−5 nrad.
The same gate can reverse the initial trend. No physical sign or
20 nrad conclusion follows.

使用上述两份无阻尼记录，要求重复的 16 步档结果行与角度轨迹完全
相同。在 8、16、32 步档上，对每种严格符号组合找同一触发和窗宽。
各档层数效应乘目标符号后取最小值，顶点取值为正即可见证该组合。
每个三角形用三档 Bernstein 上界中的最小值包围该最小值。仅当全部
三角形上界非正时排除，无法判定时按每种组合的预算细分。零值不计
入任一符号。首档为负的四种组合均出现，其余在所存轨迹上被排除。
约 0.5 µs 触发、1 µs 窗宽时分别为 −2.059e−6、+1.418e−7、
−1.579e−6 nrad。同窗可再次换号，物理符号和 20 nrad 仍未决。

### Timing tolerance of the double reversal / 二次反向的时序容差

```sh
python -m benchmarks.fixture_gate_radius ../mechanical_layers-41.json ../mechanical32.json 5e-7 1e-6 5e-9 1e-8
```

Allow the 0.5 µs start to move by ±r and the 1 µs width to increase
by up to r. Enclose the worst signed layer change separately on each
level over the same box. Require all lower bounds positive for
preservation and at least one violating witness for failure. Nested
boxes permit bisection. Retain the bracket on an undecided midpoint.
The strict −,+,− pattern loses uniformity between 8.034286 and
8.034363 ns, through the sixteen-step level. The precision is for
stored interpolants only. This does not certify clock hardware.

触发 0.5 µs 可移动 ±r，1 µs 宽度可增加至多 r。逐档在同一盒内
包围乘目标符号后的层数效应最小值。三个下界全正才判保持，至少
一个违规见证才判失效。利用嵌套性二分，中点未决时保留原括区。
严格负、正、负模式在 8.034286 至 8.034363 ns 之间因 16 步档
失去一致性。精度只对已存插值有效，不能据此认证时钟硬件。

### Joint front and grid changes / 活动前沿与两场联合加密

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for a in coupled_layers thermal_layers mechanical_layers front_depth; do
  python -m benchmarks.fixture_pulse_exposure "$a" --substeps 1 --window 5e-7 1.5e-6 > "../$a.json"
done
python -m benchmarks.fixture_joint_gate 4.9e-7 5.1e-7 1e-6 1.01e-6 ../coupled_layers.json ../thermal_layers.json ../mechanical_layers.json ../front_depth.json
```

`coupled_layers` doubles both thermal and mechanical thickness counts
and adds one active-front bisection, preserving the physical pulse.
Use `coupled_plane` with both plane axes instead, or `coupled_all` with
all four mesh axes. Include `front_depth` in every comparison. To check
damping repeat the entire set with e.g. `--alpha-per-s 635.18 --beta-s 1.02558e-6`.
For each time resolution (`base`, `time`), subtract the sum of the
isolated changes from the joint change at matching knots, then bound
the mean in nrad over one shared trigger and width box. The result
includes every mixed spatial effect, without separating their orders.
It concerns the stored interpolants only. Keep failed solves, unresolved
extrema and the 20 nrad decision open.

`coupled_layers` 同时加倍热场、力学厚度层数，活动前沿增加一级二分，
保持物理脉冲。也可改用 `coupled_plane` 配两项面内方向，或
`coupled_all` 配四项网格方向，均须保留 `front_depth` 单项。整套重跑
时可加上述瑞利阻尼。分别对两档时间步，在相同节点用联合变化减去
单独变化之和，再在同一触发与宽度范围内包围平均倾角差（nrad）。
结果含所有空间混合项，未区分阶次。仅限所存插值。求解失败、未决
极值和 20 nrad 判断继续保留。

### Damped sign patterns / 阻尼与共同符号组合

```sh
python -m benchmarks.fixture_pulse_exposure coupled_layers --substeps 1 --window 5e-7 1.5e-6 --alpha-per-s 635.18 --beta-s 1.02558e-6 > ../damped-layers.json
python -m benchmarks.fixture_gate_loss ../coupled_layers.json ../damped-layers.json 0 4e-6 1.5e-6 1e-6 1.9e-6 --sign-margin-nrad 0
```

The four signs refer to the spatial changes on coarse and fine
time grids without damping, followed by those on coarse and fine
time grids with damping. Each witness must use one shared gate
and exceed the requested magnitude strictly in all four coordinates.
The variable-width search covers only the supplied trajectories and
two damping settings. It does not interpolate in damping. `--budget`
limits subdivisions per sign pattern. Exhaustion without a witness
or exclusion leaves the pattern unresolved.

四个符号按无阻尼粗、细时间档及有阻尼粗、细时间档的空间变化排列。
同一触发和曝光宽度下四个分量均须严格超过指定有向余量。变宽搜索
仅覆盖输入轨迹及两套阻尼参数，未在阻尼方向插值。`--budget` 限定
每种符号组合的细分次数，耗尽后既无见证又无法排除时保留未决。

For 2 and 4 total steps only (−,−,−,−) and (−,+,−,−) occur at
strictly positive margins. At `--sign-margin-nrad 4e-5` the latter
has a witness after nine subdivisions, with minimum signed magnitude
about 4.016e−5 nrad. This remains a coarse time comparison.

总 2、4 步时，严格正余量仅见全负和（负正负负）。指定 4e−5 nrad
时后者经九次细分得到见证，最小有向幅度约 4.016e−5 nrad。仍为粗
时间档对照。

### Trigger and width jitter / 触发与宽度抖动

In the preceding command use `--sign-margin-nrad 2e-5 --jitter-s 1e-7 1e-7`.
Both radii are independent and symmetric. Restrict the nominal gate
so its whole jitter box fits inside the requested domain. Search for
a nominal witness and then bound all four directed means over its
box. The `jitter` output gives the exact center search ranges and
candidate endpoints as rational seconds. Exclusion at the center
search stage also excludes a robust gate. A failed box test at one
candidate leaves other centers unresolved. This is a sufficient
search on stored trajectories.

For (−,+,−,−), 100 ns on both controls gives a witness with worst
margin at least 2.9211e−5 nrad. At 300 ns the selected gate no longer
clears the threshold and robust existence is unresolved.

上条命令改用上述选项。触发与宽度允许独立对称偏差。先缩小中心搜索
区域，保证整个抖动范围都在原域内。再对候选中心的整个范围包围
四项有向均值。`jitter` 以有理秒给出中心搜索区间与候选端点。若连
中心都排除，就不存在稳健窗。若单个候选未通过整盒检验，其他中心
仍未决。仅针对已存轨迹。（负正负负）在两项均为 100 ns 时有见证，
最差余量至少 2.9211e−5 nrad。均为 300 ns 时选中窗未过，仍未决。

### Screening jitter corners / 抖动角点筛查

For the unresolved example set `--jitter-s 3e-7 3e-7 --jitter-corners`,
keeping `--sign-margin-nrad 2e-5`. Include the center and four corners
in a necessary test. A trigger shift x and width shift w translate
the two endpoints by x and x+w. Split the center search at every
translated knot. Each integral uses its own translated duration.
The best minimum over these five samples can only overestimate
the robust optimum. For (−,+,−,−) its upper bound is 1.89651e−5 nrad,
which excludes a robust gate at the requested margin on these
interpolants. A successful screen still requires the full box check.

对前述未决例增加四角筛查，保持原阈值。触发偏移 x、宽度偏移 w
使两个端点分别偏移 x 和 x+w。按所有平移后的节点切分中心搜索区域，
各积分使用各自平移后的时长。中心及四角的最小值再取最优，给出
整盒最优值的上界。（负正负负）上界 1.89651e−5 nrad，按这些插值
可排除达到指定余量的稳健窗。通过筛查时仍须核对整盒。

### Free choice of gate center / 可重新选窗的抖动极限

```sh
python -m benchmarks.fixture_gate_limit ../coupled_layers.json ../damped-layers.json 0 4e-6 1e-6 1.9e-6 1e-7 3e-7 --margin-nrad 2e-5
```

Bracket the largest common radius for two independent symmetric
errors in trigger and width. Choose the center afresh on each trial.
The default pattern is (−,+,−,−) in the order above. Change it with
`--signs`. Every positive trial has a whole-box witness. Every
excluded trial fails a necessary center and corner test over the
entire legal center domain. A witness remains valid at all smaller
radii. An unresolved trial stops bisection without tightening the
last verified bracket. The bracket only concerns stored trajectories.

触发与宽度允许独立对称偏差，求共同半径的上确界区间。每档均可
重新选中心。默认符号按前述顺序为负正负负，可用 `--signs` 改变。
通过档须有整盒见证，排除档须在全部合法中心上排除中心与角点
必要条件。已有见证对更小半径仍成立。未决档停止二分，不收窄
已经核实的区间。仅适用于所存轨迹。

### Joint corner inequalities / 角点不等式联立

The corner search also checks pairs of signed margin inequalities.
On each triangle a required positive cubic is signed integrated
angle minus margin times exposure duration. Multiply the ratio
controls back by their respective degree-elevated durations before
combining inequalities, since the shifted widths can differ.
Intersect the linear constraints on a common blend weight in [0,1].
If every control of some convex combination is nonpositive then
the two strict inequalities cannot hold simultaneously. Failure
to find a blend gives no evidence of feasibility. The screen never
replaces full jitter-box verification.

角点搜索还检查成对的有向余量不等式。各三角形上要求有向倾角积分
减余量乘曝光时长严格为正。平移后的窗宽不同，先用各自升阶后的
时长控制量乘回比值控制量，恢复三次多项式。求共同凸组合权重在
[0,1] 内的线性约束交集。若某一凸组合的全部控制量均非正，则两条
严格不等式不可能同时成立。找不到这种组合不能说明可行，整盒验证
仍须保留。

### Unequal trigger and duration radii / 触发与时长误差不等

Use the free-center command with `--width-scale .5 --iterations 7`
and initial trigger brackets 1e−7 and 4e−7 s. For each trigger radius
r, apply independent width errors of up to 0.5r in either direction.
Choose any finite positive scale leaving a nonempty center search
interior. The reported `radius_s` brackets the trigger tolerance,
`width_radius_s` the corresponding duration tolerance. Only the
requested sign pattern is tested during bisection.

自由选窗命令增加上述选项，初始触发半径区间改为 1e−7 到 4e−7 秒。
触发半径 r 对应独立的时长误差 ±0.5r。比例可指定为有限正数，
须留有中心搜索内域。两个输出区间分别对应触发和时长容差。二分
仅检验指定的符号组合。

### Spatial change errors / 空间增量误差

In the free-center command at equal jitter scales, add
`--errors-nrad 0 5e-6 0 1e-6 --iterations 3`. The four independent
absolute bounds apply to the spatial changes in sign order. If
each underlying trace has its own error bound, add the two bounds
forming each difference. Any mean over a positive width inherits
the same pointwise bound. For a fixed target sign, a constant adverse
shift reaches the worst case everywhere in this uncertainty model.
Shift only the anchor angles, preserving all rates and the original
inputs. `adverse_changes_nrad` gives the shifted changes at the
selected center. The common radius lies between 200 and 225 ns in
this hypothetical example. No trajectory bounds are inferred.

等幅抖动、自由选窗命令增加上述选项。按目标符号顺序给出四个独立的
空间变化绝对误差上限。若只有各轨迹的误差界，先将作差的两项相加。
正宽曝光均值继承逐点界。给定符号时，恒定不利偏差可在此模型下
处处达到最坏情形。仅平移锚点角度，保留速率和原输入。输出所选
中心处施加不利偏差后的变化。本假设例共同半径在 200 至 225 ns
之间，未推断轨迹误差界。

### Adjacent damping studies / 相邻时间档的阻尼比较

Generate two `benchmarks.fixture_pulse_exposure coupled_layers` files
at each of `--substeps 2` and `--substeps 4`. Use default damping
for A, and `--alpha-per-s 635.18 --beta-s 1.02558e-6` for B.
Test a proposed pattern at **one** common timing box, for example

```sh
python -m benchmarks.fixture_gate_limit A2.json B2.json 0 4e-6 1e-6 1.9e-6 1e-7 3e-7 \
    --refined A4.json B4.json --signs -1 1 1 -1 -1 -1 --margin-nrad 2e-5 --iterations 3
```

Signs and optional absolute errors follow increasing total step counts
4, 8, 16 for A, then B. The two 8-step solutions must match their
repeated runs exactly, including the histories. A failed initial
bracket retains both trial statuses. Even a verified reversal on
these stored trajectories does not resolve the continuum sign.

每档生成默认阻尼 A 和上述阻尼 B 的联合加密轨迹。指定符号及可选绝对误差
依次为 A 的总步数 4、8、16，然后是 B 的同三档。八步重叠解及其历史
必须逐项相同。全部符号在同一个触发和曝光宽度误差盒上核验。初始半径
未能夹住边界时保留两端结果。上例仅指定待查符号，即使核实了离散换号，
连续体方向仍未决。

### Damping path / 阻尼路径

Use the two 4/8-step runs A2 and B2 above. Supply intermediate
Rayleigh settings as additional files in physical path order.

```sh
python -m benchmarks.fixture_damping_scan 4.9e-7 5.1e-7 9.9e-7 1.01e-6 A2.json B2.json
```

At 4 steps, the spatial change on the entire timing box goes from
[15.63, 16.59] to [−2.79, −2.62] in units of 10⁻⁶ nrad. At 8 steps
both are positive. Each sign uses an outer bound on the stored
interpolant and must clear the optional `--error-nrad` on the spatial
difference. Missing histories and ambiguous signs break the sequence.
Reversals refer to adjacent sampled settings or adjacent time levels.
Neither continuity in damping nor convergence to a physical branch is
assumed. This synthetic contrast is far below 20 nrad.

用上述 A2 和 B2，按实际路径顺序插入其他阻尼设置。整个时钟盒内，
总步数 4 时空间变化从 [15.63, 16.59] 变为 [−2.79, −2.62]，
单位为 10⁻⁶ nrad。8 步时均为正。使用存档插值的外界，符号须严格
超出可选的空间差误差。缺失历史或未定符号中断相邻比较。仅记录相邻
阻尼采样或相邻时间档间的换号。未假定阻尼响应连续或已收敛到物理
分支。该合成差值远小于 20 nrad。

### Bound omitted harmonic response / 遗漏谐响应界

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 1 2; do python -m benchmarks.fixture_modal_residual --factor "$n"; done
```

Use the loaded three-patch tangent above. Take positive frequency ω
in rad/s and mass loss α, nonnegative bulk loss β, positive definite
tangent K and mass M, and positive semidefinite bulk B. For the
complex symmetric operator A=K−ω²M+iω(αM+βB), choose γ=ω/α.
The Hermitian part of (1−iγ)A is H=K+γωβB. Testing Ax=r with x
therefore gives ‖x‖H ≤ √(1+γ²) ‖r‖H⁻¹ by Cauchy–Schwarz.
Solve real H systems for both parts of each residual rⱼ=fⱼ−Aqⱼ,
where qⱼ approximates A⁻¹fⱼ. The transfer error from load 0 to j
equals qⱼᵀr₀+rⱼᵀA⁻¹r₀ by transpose symmetry. Add the magnitude of
the first term to the product of both dual norms times √(1+γ²).
The full complex solve is a separate check. At 20 kHz with 12 modes
on the finer mesh the driven error is 12.019 nm/N against a loose
141.54 nm/N estimate. This is conditional on the matrix assumptions,
in exact arithmetic, for each sampled frequency and frozen contact.

沿用上文三块面域。角频率 ω、质量阻尼 α 为正，体刚度阻尼 β 非负。
切线 K 和质量 M 正定，体刚度 B 半正定。取 γ=ω/α，复对称算子 A
乘以 1−iγ 后的厄米部分为 H=K+γωβB。用解本身测试方程及柯西不等式
得上式。分别对各载荷残差实虚部解实 H 方程。由转置对称，传递误差
等于 qⱼᵀr₀+rⱼᵀA⁻¹r₀，故第一项取模，另加两个对偶范数乘积乘
√(1+γ²)。另解全阶复方程核对。细网格 20 kHz 十二模态受载区差值
12.019 nm/N，估计界 141.54 nm/N，仍宽。只对满足矩阵假设的固定
接触切线、所取频点和精确算术成立，不含空间或浮点误差。

### Static corrections / 静力修正

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_modal_residual --factor 2 --enrich 2
```

At each frequency solve the real tangent against the real and imaginary
residuals of all three patches. Remove the current span, retain independent
left singular vectors and repeat the Galerkin solve. Each round adds at
most six directions. The factorization is shared within that run for one
frequency and starting count. At 20 kHz starting with six modes the
18-dimensional driven difference falls from 99.025 to 4.18e−6 nm/N
with radius 3.40e−5 nm/N. **Failed comparison** on the same fine mesh
starting with twelve modes at dimension 24, the 10 and 20 kHz driven
differences exceed the exact-arithmetic estimates by factors 7.58 and
2.01. See `direct_outside_radius` for zero-based patch indices. Neither
the direct reference nor the computed estimate includes a roundoff bound.

每个频点将三个面域的复残差实虚部分别作静力求解，扣除已有子空间，
取独立左奇异向量扩充基，再作伽辽金求解。每轮最多增加六维。细网格
20 kHz 从六模态扩充至十八维，受载区差从 99.025 降至 4.18e−6 nm/N，
估计界 3.40e−5 nm/N。保留失败：从十二模态扩至二十四维后，10 和
20 kHz 受载区实算差约为精确算术估计值的 7.58 和 2.01 倍。
direct_outside_radius 给出从零编号的越界测区。全阶参照和估计均未包入舍入误差。

### Separate the direct residual / 分离全阶残差

The same command reports `balance_m_N` for the difference between
stored full solution u and reduced response q₀. Evaluate the stored
mass, bulk and tangent actions separately in complex long double.
For receiver j with approximate dual solution qⱼ the identity is

    fⱼᵀ(u−q₀) = qⱼᵀ(f₀−Aq₀) − qⱼᵀ(f₀−Au) + (fⱼ−Aᵀqⱼ)ᵀ(u−q₀).

The terms are reduced, direct and dual. Add complex values, not
magnitudes. Closure reports the remaining signed difference. At
dimension 24 with 64 significand bits the driven direct term has
magnitude 1.049e−10 and 5.368e−9 nm/N at 10 and 20 kHz, versus total
differences 1.010e−10 and 6.197e−9 nm/N. Closure magnitudes are below
1.3e−12 nm/N. The full numerical reference contributes appreciably.
These are diagnostics of stored solutions, without directed rounding
or a guarantee that long double is wider on another host.

同一命令输出 balance_m_N。对已存全阶解 u 和降阶解 q₀，分开用复长
双精度施加质量、体刚度和切线矩阵。上式三项依次对应 reduced、direct、
dual，复数相加，closure 保留有符号余差。有效位 64 位、维数 24 时，
10 和 20 kHz 受载区全阶项幅值分别为 1.049e−10、5.368e−9 nm/N，
总差幅值分别为 1.010e−10、6.197e−9 nm/N，闭合差幅值小于
1.3e−12 nm/N。全阶数值参照的贡献不可忽略。只诊断已存解，未作定向
舍入，其他平台的长双精度未必加宽。

### Correct the full field / 修正全阶场

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_modal_residual --factor 2 --enrich 2 --iterations 3
```

Keep the original comparison. Separately apply three corrections to
the full solution. Form each residual f₀−Au in complex long double as
above, solve for a correction using a double precision sparse LU,
and accumulate in complex long double. Inspect direct.refinements for
the residual norm and magnitude of change relative to step zero at
each patch. The refined balance uses the stored displacement difference
before projection. The stopping count is fixed. Residuals can increase.

保留原对照，另对全阶解修正三次。用上述复长双精度计算 f₀−Au，
双精度稀疏 LU 求修正，复长双精度累加。direct.refinements 给出
残差范数和各面域相对初始值的改变量幅值。修正后的分解先算存储位移
差再投影。次数固定，残差可能回升。

Synthetic 24-dimensional reduction, 64 significand bits for residuals.
At 10 and 20 kHz the full residual norms fell from 2.39e−13 and
2.69e−12 N to 1.15e−16 and 1.16e−15 N. Driven differences dropped from
9.85e−11 and 1.30e−8 nm/N to 1.51e−11 and 5.49e−9 nm/N. **All three
patches at both frequencies still exceed the original estimates**.
The raw differences also changed relative to the prior run. This
does not account for rounding in the reduced residual or its bound.

合成降阶维数 24，残差有效位 64。10、20 kHz 全阶残差范数从
2.39e−13、2.69e−12 N 降至 1.15e−16、1.16e−15 N。受载区差值
从 9.85e−11、1.30e−8 nm/N 降至 1.51e−11、5.49e−9 nm/N。
两频点三面域仍均超出原估计。未经修正的差值相对前次也发生变化。
尚未计入降阶残差及估计值计算中的舍入误差。

### Reapply the reduced field / 对降阶位移重施算子

Use the same command with three iterations. The original residual
reuses AV and forms f−(AV)c for a basis V and coefficients c. Under
reapplied, first store q=Vc, then form r=f₀−Aq₀ and sⱼ=fⱼ−Aᵀqⱼ in
complex long double. The real and imaginary fields report the signed
correction qⱼᵀr in m/N. The remainder estimate is
√(1+γ²) ‖r‖H⁻¹ ‖sⱼ‖H⁻¹ under the assumptions above. The radius adds
the magnitude of the correction. Metric solves use double precision.
Compare the refined reference difference to the radius, then subtract
the complex correction and compare the remaining magnitude to the
remainder. These checks do not use the reference to set the estimates.

仍用三次迭代的命令。原算法复用 AV，以基 V 和系数 c 计算 f−(AV)c。
reapplied 先保存 q=Vc，再用复长双精度计算原方程和转置残差 r、sⱼ。
实虚部给出带符号修正 qⱼᵀr（m/N）。在上文假设下，余项按上式估计，
度量矩阵求解用双精度。半径再加修正的模。用修正后全阶参照的差值
核对半径，减去复修正后再核对余项。估计不使用参照值。

At dimension 24 the 10 and 20 kHz driven radii become 2.790e−11 and
8.694e−9 nm/N. After subtracting the correction, differences are
6.16e−13 and 2.34e−10 nm/N against 1.329e−11 and 3.083e−9 nm/N.
All six comparisons now fit both estimates in this run. Original
exceedances remain visible. The two calculations differ at roundoff
scale. Neither provides a floating-point enclosure or a check of
changes in the active contact set.

维数 24 时 10、20 kHz 受载区半径变为 2.790e−11、8.694e−9 nm/N。
扣除修正后差值为 6.16e−13、2.34e−10 nm/N，余项估计分别为
1.329e−11、3.083e−9 nm/N。本次六项均落入两种估计。保留原越界，
两种算法差别位于舍入量级。均未包络浮点误差或检验活动接触区改变。
