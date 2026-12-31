# Moving triangle surfaces / 随动三角面

After installation use the synthetic study from the checkout.
安装后从检出目录运行四体合成算例。

```python
import json
from os_physics import follower_contact
with open("studies/follower_contact.json") as f:
    result = follower_contact.solve(**json.load(f))
for step in result["history"]:
    shoe = step["bodies"]["shoe"]
    print(shoe["force_N"], shoe["heat_W"], step["residual"])
```

Use outward triangle winding, one local index space per body and a
common frame. Supply current nodes_m (including pose and displacement
once) and temperature_K at each configuration. Keep node identity.
Each directed pair gives a positive search_m and normal penalty kn_Pa_m.
Use one direction per body pair. At each of three degree-two quadrature
points per source triangle, search all allowed targets with opposing
normals. Accept orthogonal projections inside a target triangle within
search_m, choosing the smallest absolute distance, then body name and
face index. Check candidates and changed_body. A missed projection has
a null target. Unmapped samples may include deep penetration or edge
contact. Reduce step and mesh size and check sensitivity to the search
band. No swept collision test, edge projection or global height axis.

Gap is positive along the target outward normal. At nonpositive gap
the source receives pressure kn_Pa_m times penetration along that
normal and heat flux (h_W_m2K + slope_W_KN × pressure) times target
minus source temperature. Integrate on current source area. Scatter
opposite loads_N and nodal_power_W to both skins with P1 shape weights.
Moments use the frame origin. The two 50 mm² source facets see 100
and 200 kPa, hence (10,0,5) N and −0.25 W. The side opens and the base
gives way to a warmer insert, giving +0.10 W. Configurations are prescribed.
For coupled use the caller updates deformation and temperature and checks
equilibrium. No friction, history law, impact dynamics or thermal storage.

三角面按外法向绕序，每体独立编号，所有体共用坐标系。逐帧给当前节点
（位姿与位移各计一次）和绝对温度，节点身份保持不变。每对体只声明
一个方向。每个源三角取三点二次积分，遍查允许的目标体及法向相对的面。
在 search_m 内取正投影落入三角形的最近面，等距按体名和面号排序。
检查候选数、换伴和未映射面积。深穿透或边缘接触可能漏检，需检查步长、
网格与搜索宽度。无扫掠碰撞检查或棱边投影，不要求共用高度轴。

沿目标外法向为正间隙。闭合时按穿透量乘法向罚刚度得压力，热导按
常数项加压力斜率项，正热流进入源体。按源面当前面积积分，按两侧
一次形函数分配相反节点力与热功率，关于原点核对力矩。两个 50 mm²
源面分别受压 100、200 kPa，合力 (10,0,5) N，净入热 −0.25 W。
侧面开离、底面换成更热的嵌件后净入热 +0.10 W。各帧由调用者指定，
耦合使用须自行更新变形和温度、核对平衡。未含摩擦、历史本构、冲击与储热。

### Split the contact envelope / 分割接触包络

For minimum_gap pairs use split=true in follower_contact or
advance.follower in partition_history. The current source triangle is
subdivided in barycentric coordinates at projected target footprints,
search limits, winning signed-gap intersections and opening lines. A
six-point positive rule integrates each triangle of the resulting polygons,
including cubic products of linear pressure, temperature and test functions.
Read source_shape and area_m2 per sample. Variable quadrature IDs are local
to one configuration and changed_body is null. In coupled solves these
coordinates are frozen for a correction and recomputed on the next iterate.
No area_fraction with this option. Check sensitivity to
floating-point ties and slivers. Many competing facets can be expensive.
See tests/test_follower_envelope.py for analytic slice integrals at a crossing
and a small footprint missed by the original three sites.

全用 minimum_gap 时，在 follower_contact 或分材历史的
advance.follower 设 split=true。按目标投影边界、搜索范围、最小有符号
间隙交线及开闭线分片，三角化后六点正权积分至三次项。样点查看
source_shape 和 area_m2，编号只在本次构形内有效，changed_body 为空。
联立求解单次修正冻结样点，下次重建。不支持固定面积份额。
注意浮点近等间隙、薄片与多面竞争的计算量。测试以分段解析积分
核对交叉斜面及原三点漏掉的小覆盖区。

### Sliding across competitors / 多伙伴竞争滑移

In partition_history, set advance.follower.split=true and competition="minimum_gap"
on each pair. Supply the usual friction law per sliding pair. Set carry=true
on both intervals to transfer through an edit. Keep split enabled when continuing.
See tests/test_partition_panels.py for a moving seam and a cut with replacement.
The standalone follower_contact.solve still evaluates prescribed states without friction.

State panels store source barycentric triangles. Each correction splits the last
accepted panels against the current envelope. On newly subdivided panels the
six positive weights define an affine least-squares fit of old target coordinates
and elastic extension before Coulomb return. An unchanged panel retains its sites.
A partner or receiving material switch starts a fresh spring. Slip work heats
both nodal traces by the pair's heat_to_source, while wear_m3_J tracks removed
volume on source material without advancing the surface. During a split each
child inherits the parent work and volume in proportion to its reference area.
At mesh edits the transfer averages over coplanar same-material panel intersections.
Target point survival, partner, target material and friction law gate spring
transfer. Read skin_transfer for discarded and projected energy and wear.
Moments retained on old quadrature are estimates on partial cuts. Affine
projection can overshoot near slip transitions. Refine mesh and time separately.
History size grows with crossings. Slivers and gap ties can make a panel
ambiguous and stop continuation.

分材历史设置 advance.follower.split=true，各对使用 competition="minimum_gap"，
逐对给 friction。跨改形的两个区间都启用 carry，延续时保持 split。独立
follower_contact.solve 仍为给定构形无摩擦。参见 tests/test_partition_panels.py。
每次修正从上个已接受步的源面重心三角片重新分割。未分割保留样点，子片用
六点正权仿射拟合旧目标坐标和切簧，再做库仑回归。伙伴或对侧材料变更重置切簧。
按 heat_to_source 分热至两侧节点，wear_m3_J 仅累计源面磨耗体积，不移动表面。
分片时按参考面积比例继承累积滑功和磨耗。改形按共面同材料分片交叠平均，
切簧还核对伙伴、对侧材料、旧锚点保留和摩擦律。查看 skin_transfer 的弃置能、
投影能变和磨耗。部分切除时旧点保留力矩为估计值，粘滑边缘仿射投影可能过冲。
分别加密空间和时间。多次交越会增加历史量，薄片及等间隙歧义可能阻止延续。

### Replace only part of a skin / 仅更换部分表面

A geometry group selects triangles. A separate identity marks the piece
of surface material occupying each triangle. For example, after fitting
a new insert of the same material in the same location, set
`advance.follower.identities={"seat":["original","insert-2"]}` for
a two-face seat. Pass the same identities to partition_contact.registration
when reviewing the new expected record. Supply one nonempty string per face
in mesh patch order on each listed body. Repeat a string for all faces of
one continuous piece. Omission is a separate unlabelled identity.

Use carry across edits. Matching still requires geometric and material
survival. A new source identity discards that area's spring and located
wear history. A new target identity discards the spring and preserves
source wear. Unchanged labelled geometry and pair definitions reuse split
quadrature during transfer. Check skin_transfer[source].identities and
discarded_J. This describes the surface history only. A bulk replacement
also needs a material edit or separately sourced fields. See
tests/test_partition_wear.py for changing a seat and then a source
independently. An unlabelled coincident seam can still fail the panel
coverage check.

面组用于选择三角形，另用身份标签标出各片实物。同材原位更换两片座面
中的第二片，可按网格面组次序设置
`advance.follower.identities={"seat":["original","insert-2"]}`，
复核新 expected 时也传给 partition_contact.registration。
列出的体每面给一个非空字符串，连续同一实物多面可共用标记。省略算独立
无标记身份。两段启用 carry，仍须核几何及材料存续。换源面丢弃对应切簧
及定位磨耗，换目标面丢弃对应切簧并保留源面磨耗。有身份标记且构形、
材料和接触对完全不变时，转移沿用原分片样点。查看
skin_transfer[source].identities 和 discarded_J。标签仅管表面历史，
更换体材料另用分材改形或有来源的场。无标签的重合细缝仍可能超出分片
覆盖判据。见 tests/test_partition_wear.py。
