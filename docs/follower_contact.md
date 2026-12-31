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

For frictionless minimum_gap pairs use split=true in follower_contact or
advance.follower in partition_history. The current source triangle is
subdivided in barycentric coordinates at projected target footprints,
search limits, winning signed-gap intersections and opening lines. A
six-point positive rule integrates each triangle of the resulting polygons,
including cubic products of linear pressure, temperature and test functions.
Read source_shape and area_m2 per sample. Variable quadrature IDs are local
to one configuration and changed_body is null. In coupled solves these
coordinates are frozen for a correction and recomputed on the next iterate.
No friction, area_fraction or carry with this option. Check sensitivity to
floating-point ties and slivers. Many competing facets can be expensive.
See tests/test_follower_envelope.py for analytic slice integrals at a crossing
and a small footprint missed by the original three sites.

无摩擦且全用 minimum_gap 时，在 follower_contact 或分材历史的
advance.follower 设 split=true。按目标投影边界、搜索范围、最小有符号
间隙交线及开闭线分片，三角化后六点正权积分至三次项。样点查看
source_shape 和 area_m2，编号只在本次构形内有效，changed_body 为空。
联立求解单次修正冻结样点，下次重建。不支持摩擦、固定面积份额或切簧
延续。注意浮点近等间隙、薄片与多面竞争的计算量。测试以分段解析积分
核对交叉斜面及原三点漏掉的小覆盖区。
