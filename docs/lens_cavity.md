# Finite mirror returns / 有限次外部反射

Extend the [single reflection](lens.md) setup as follows.

在已有镜片算例配置外部平面镜，可单独设置镜面反射次数和内部反射阶数。

```python
from os_physics import examples, solve, instrument
case = examples.load("lens_clamp")
case.pop("stress_optic")
case.update(order=1, curvature_per_m=[0.,0.], pad_forces_N=0, gravity_m_s2=[0.,0.,0.])
case["refraction"] = dict(
    source="synthetic", index=1.5, reflections=True,
    origins_m=[[.002,.001,-.001]], directions=[[0,0,1]],
    return_plane_z_m=-.001, transmission_plane_z_m=.01, return_orders=2,
    external_mirror=True, mirror_bounces=3, mirror_radius_m=.008, max_visits=39,
    path_optic=dict(wavelength_m=500e-9, coefficient_per_Pa=0., max_difference_Pa=1.e6))
ref = solve(case)["refraction"]
out = instrument.lens_reentries(ref, 0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]],
                                include_returns=True)
print(len(out["reentry_indices"]), out["incident_W"], out["incoherent_W"])
```

The ideal conducting plane at transmission_plane_z_m has an optional
circular radius about x=y=0. Defaults are infinite radius and one bounce.
Inspect mirror_action at each plane arrival. Escaped rays miss the mirror,
truncated rays would continue beyond mirror_bounces, and reflected rays
feed the next generation. These intermediate powers are never extra outputs.
Every return undergoes a fresh solid trace. The default max_visits=4096
bounds mirror launches per original ray per geometry and wavelength. Exceeding
it raises an error. For N internal orders allow up to (N+1)^b visits at
generation b and sum over generations.

Use include_returns=True for interference with the lens-only returns.
Provide spatial modes in arrival list order for separated parallel rays.
Each reentry_indices list contains the visit orders followed by the upstream
arrival index. A one-element list identifies a lens-only path. Visits are
breadth first, ordered by initial transmission then successive downstream
return indices. The example has 39 visits, 117 external and three lens-only
arrivals. Vary both truncations independently. Finite coherent sums can
exceed incident power. The default mirror is lossless. This model excludes
aperture diffraction and infinite resonator convergence.

可选的圆形理想导体镜以 x=y=0 为中心，默认无限大、反射一次。
镜面到达记录 mirror_action 分别标出越界逸出 escaped、次数截断 truncated
和进入下一轮的 reflected。中间功率不能另算输出。每次反射后重新追迹实体。
每条入射线在每个几何和波长下默认最多访问镜面 4096 次，超额报错。
内部 N 阶时，第 b 轮至多 (N+1)^b 次，预算需按各轮求和。

include_returns=True 时先列原镜片回程，再按反射轮次、初透射阶和后续
下游返回阶依次列出各次上游到达，分离的平行光束按此顺序给出空间模式。
reentry_indices 在每条访问 orders 后追加上游到达阶，单元素指镜片自身回程。
例中 39 次镜面反射产生 117 路外腔返回，加镜片自身 3 路。分别改变两种
截断检查收敛，有限项相干和可能超过入射功率。默认镜面无损。未计孔径衍射
或无限腔收敛。合成平板正入射由 test_mirror_reentry 对照几何级数，
同时检查偏轴逸出和非整周期光程。

## Mirror heat and directional power / 镜面吸热与方向功率

```python
case["refraction"]["mirror_absorptance"] = .36
ref = solve(case)["refraction"]
for coherent in (False, True):
    budget = instrument.lens_cavity(ref, 0, power_W=1., coherent=coherent,
                                    jones_xyz=[[1,0],[0,0],[0,0]])
    print(budget["absorbed_W"], budget["upstream"]["power_W"], budget["residual_W"])
    print(budget["reflected"]["flux_xyz_W"])
```

Use a constant opaque mirror absorptance A in [0,1] across wavelengths.
Each reflection multiplies the ideal conductor field by sqrt(1−A).
A=1 terminates an intercepted path with mirror_action absorbed.
The incident port includes only actual interactions. Read point_m and
absorbed_W in its rays for point heat loads. No spot area or temperature
is inferred. The reflected port reports the new launches, including
those subsequently missing the lens. Each flux_xyz_W sums ray power
times propagation unit vector in the trace frame. These vectors describe
direction in W. Use scalar power_W for energy accounting.

The residual subtracts upstream power (including prompt returns), escaped
power, truncated arrivals before the next interaction and mirror heat
from launch power. It includes missing internal orders and uncollected
light. Inspect the trace for misses and stops. Default accounting adds
powers. Coherent accounting sums fields within each port, requiring
coincident parallel arrivals. Its signed residual diagnoses finite sums,
with no interference between the retained and discarded orders included
in the balance. For the synthetic example above, heat and upstream
power are 0.349473 and 0.650417 W by power addition, or 0.360138 and
0.640676 W with coherent residual −0.000814 W. The lossless coherent
upstream result remains 1.001024 W at 1 W input.

不透光镜的吸收率 A 在各波长相同，范围 0 到 1。理想导体反射场每次乘
sqrt(1−A)，全吸收时标记 absorbed 并停止。incident 只含实际参与作用的
到达，在 rays 读取 point_m 和 absorbed_W 作为点热源，光斑面积与温度
须另给模型。reflected 包括反射后错过镜片的光。flux_xyz_W 为各路功率
乘追迹坐标系单位传播向量之和，单位 W。收支用标量 power_W。

residual_W 从入射扣除含原镜片返回的 upstream、逸出 escaped、下次
作用前截断的 truncated 与镜面吸热。缺失内反射阶和未收集光都可能影响
差额，脱靶和遮挡见追迹。默认加功率，相干模式要求同一端口各路重合且
平行，端口内叠加场，收支不含保留项与舍弃项间干涉。上述合成算例吸热
与上游功率分别为 0.349473 和 0.650417 W，相干时为 0.360138 和
0.640676 W，差额 −0.000814 W。无损镜相干回程仍为 1.001024 W，
超过 1 W 入射。

## Steady mirror feedback / 镜面稳态反馈

Continue with the synthetic plate above. Remove the circular aperture
because exterior triangles now define the reflecting patch.

沿用上面的合成平板。用实体外表面三角片限定反射区，去掉圆形口径。

```python
case["refraction"].pop("mirror_radius_m", None)
case["refraction"].update(mirror_absorptance=.36, mirror_bounces=2)
mirror = examples.load("solid")
mirror.pop("delta_K")
mirror.update(frame=case["frame"], fixed=[0,1,4,5,9,10,11],
              nodes_m=[[0,0,.01],[.01,0,.01],[0,.01,.01],[0,0,.02]])
launch = dict(ray=0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])
out = instrument.mirror_feedback(
    case, mirror=mirror, triangles=[[0,1,2]], reference_K=300., launches=[launch],
    network=dict(links=[[i,3,.01] for i in range(3)], fixed_K={3:300.}),
    tolerance_W=1e-10)
print(out["history"], sum(out["thermal"]["sink_W"]))
print(out["refraction"]["displaced"][0]["reentries"][0]["direction"])
```

Supply a P1 solid in the lens frame, a steady thermal network in the
same node order and one or more mutually incoherent launches at one
wavelength. Each launch accepts lens_cavity arguments including coherent
for coincident paths. A tilted mirror can break that coincidence.
From zero optical load, solve temperatures and displacements relative
to reference_K, then retrace every bounce on the moved patch.
Each mirror_hit records the triangle index, normal and barycentric
weights used to distribute the absorbed power. Compare applied power_W
and retraced_W node by node. Their absolute differences sum to mismatch_W.
Above tolerance_W the default relaxation=1 applies the whole update.
Reduce it for oscillation. Exceeding max_iterations (default 30) raises
an unresolved error. The example takes three solves, reaches 324.408 K
and rejects 0.348667 W to the bath. The peak is mesh dependent for
point loads. The lens receives no mirror heat.

For direct traces supply refraction.mirror_surface with reference_m and
displaced_m arrays of triangle coordinates (N × 3 × 3) beyond the assembly.
The nearest hit sets optical length. Escapes use transmission_plane_z_m.
Use a single exposed reflecting sheet without self-shadowing or multiple
mirror-to-mirror reflections. Only selected triangles participate.
Nonparallel edge ties and reflections outside the upstream hemisphere
are unsupported.

镜体为镜片坐标系下的一阶实体，稳态热网络按相同节点排序。单波长各入射
彼此独立，每条可按 lens_cavity 设置相干求和，镜面倾转后可能不再重合。
从零光热载荷起算，求温度和相对 reference_K 的热变形，逐次在变形面重追。
mirror_hit 给出面片序号、法向和吸热分配的重心权重。power_W 与 retraced_W
逐节点绝对差之和为 mismatch_W。超过 tolerance_W 时按 relaxation 更新，
默认 1，振荡可减小，超出 max_iterations（默认 30）报未决。例中三轮达
324.408 K，向热浴散热 0.348667 W。点热源峰值依赖网格，不向镜片传热。

也可直接传入 refraction.mirror_surface，其 reference_m 与 displaced_m
为装配体下游的 N × 3 × 3 三角片坐标。光程按最近交点，逸出用
transmission_plane_z_m。仅选中面片参与。限无自遮挡、无镜间互反射的
单层反射面，法向歧义的棱边命中和未指向上游的反射会报错。

## External spot / 外部光斑

Continue with the case and mirror above, now with a smaller absorbing
triangle. Supply measured or computed powers crossing each xy pixel
in W, or mean irradiance on that plane in W/m². Rows index increasing
y and columns increasing x. Do not apply another cosine. In this
synthetic example one pixel is dark and the last straddles the mirror.

沿用上面的镜片和镜体，改为较小的全吸收三角片。输入实测或计算的穿过
xy 面各像素的功率 W，或在该平面上的平均辐照度 W/m²。行按 y 递增，
列按 x 递增，不再乘方向余弦。下例为合成光斑，中间像素为暗区，末像素
跨过镜面边缘。

```python
case["refraction"].update(mirror_absorptance=1.)
mirror.update(fixed=[0,1,4,9,10,11],
              nodes_m=[[0,0,.01],[.005,0,.01],[0,.005,.01],[0,0,.02]])
spot = dict(x_edges_m=[.001,.002,.003,.005], y_edges_m=[.001,.0015], z_m=-.001,
            directions=[0,0,1], jones_xyz=[[1,0],[0,0],[0,0]], source="synthetic",
            frame="cell", wavelength_m=500e-9, irradiance_W_m2=[[1e6,0,5e5]],
            subdivisions=2)
out = instrument.spot_feedback(
    case, spot=spot, mirror=mirror, triangles=[[0,1,2]], reference_K=300.,
    network=dict(links=[[i,3,.05] for i in range(3)], fixed_K={3:300.}),
    tolerance_W=1e-10)
print(out["spot"], sum(out["thermal"]["sink_W"]))
```

Use instrument.lens_spot separately to generate a lens case and launches.
The spot replaces the original ray list. Give directions and unit transverse
Jones vectors globally or per pixel. For a power-only relay interface use
pixel_W instead of irradiance_W_m2, e.g. a grid_cascade output port's
pixel_W slice with consistent pitch, coordinate registration and wavelength.
This requires a separate direction and polarization model. It discards
interpixel phases and angular structure. Each positive pixel emits
subdivisions² independent midpoint rays (default one). Check convergence
at aperture edges. Pixel maps in out["spot"] refer to the launch plane.
The 1 W example gives 0.692308 W heat and 0.230769 W escape at this
sampling. Upstream, truncated and residual maps complete the budget.

可单独调用 instrument.lens_spot 生成替换原始射线的镜片工况与入射列表。
方向及横向单位琼斯向量可统一给定或逐像素指定。也可用 pixel_W 代替
irradiance_W_m2，例如 grid_cascade 的某一输出端口像素功率，须核对
间距、坐标和波长。此时须另给方向与偏振模型，丢弃像素间相位和角谱结构。
非暗像素按每轴 subdivisions 等分，默认每轴一份，以独立中点射线求和。
边缘需检查采样收敛。out["spot"] 按入射面像素记账。本例采样下 1 W
入射，吸热 0.692308 W，逸出 0.230769 W。另列上游、截断和余差。

## Joint transient / 镜片和镜体联合瞬态

Start at the **steady mirror feedback** example, before changing the
triangle for the spot. Use a synthetic insulated network with one thermal
bridge between mirror vertex 0 and the lens rear center. This isolates the
exchange mode of the pair. All remaining vertices store heat independently.

从**镜面稳态反馈**一节的算例接续，尚未为外部光斑改变三角片。
合成绝热网络仅在镜体 0 号节点和镜片背面中心间设一条热桥，以单独检查
两点间热交换。其余节点各自储热。

```python
nr, nt, nz = case["shape"]
n = len(mirror["nodes_m"]) + (1 + nr*nt)*(nz+1)
out = instrument.mirror_transient(
    case, mirror=mirror, triangles=[[0,1,2]], reference_K=300., launches=[launch],
    network=dict(links=[[0,4,.01]], initial_K=[300.]*n,
                 capacity_J_K=[.02]*n, path_energy=True),
    times_s=[0.,1.,3.], launch_scale=[1.,0.], tolerance_W=1e-10)
for row in out["steps"]:
    print(row["time_s"], row["absorbed_J"], row["thermal"]["temperature_K"][4],
          row["lens"]["surfaces"]["front"]["sag_rms_m"])
```

Number mirror nodes first, then lens vertices in lens_clamp.geometry order.
Use a bonded lens without thermal or delta_K. Supply constant network data
including capacities and starting temperatures for both bodies. Add links
within and between them, or baths, as appropriate. Each interval can scale
all launch powers together (default 1) and add a separate extra_power_W
vector over both bodies. A lens_spot result supplies lens and launches.
By default only mirror absorption feeds back optically. Any lens heat from outside
this model must be accounted for independently.

Each backward Euler trial repeats the entire interval from the accepted
temperatures. Both solids deform quasi-statically before each retrace.
Inspect applied_J versus retraced absorbed_J, background_J and the thermal
interval ledger at each end time. Thermal times_s within a step are local.
For the 1 W pulse, the mirror absorbs 0.348667 J. The lens center rises to
303.051 K and continues to 305.085 K in the dark. Front residual RMS grows
from 0.175 to 0.291 nm. Check time refinement for fast changes or crossings
between endpoints. This is a lumped network with specified conductances,
without mechanical coupling between bodies or a calibrated mount model.

先排镜体节点，再按 lens_clamp.geometry 顺序排镜片顶点。采用粘结支承，
镜片不另给 thermal 或 delta_K。两体统一给定初温、热容等恒定网络参数，
按需要设置体内和体间导热及热浴。每段可共同缩放各入射功率（默认 1），
另用 extra_power_W 给出两体全部节点的附加功率。可用 lens_spot 生成
lens 与 launches。默认仅镜面吸收参与光热反馈，模型外镜片热源须独立计量。

隐式欧拉每轮都从上个接受温场重算整段，按两体准静态变形重追光路。
逐段核对施加的 applied_J、重追的 absorbed_J、附加的 background_J
和热账。每步内热网时间从零算起。例中 1 W 脉冲使镜体吸收 0.348667 J，
镜片中心升至 303.051 K，关光后继续升至 305.085 K，前面残余 RMS 从
0.175 增至 0.291 nm。快速变化或步间越界需加密时间检查。集总热网采用
指定热导，未联立两体力学或标定实际支架。

### Bulk absorption / 镜片体吸收

Set `case["refraction"]["absorption_per_m"] = 100.` before the joint
transient above. This synthetic power attenuation coefficient in m⁻¹
gives 0.530447 J in the lens and 0.208254 J in the mirror during the
pulse. Read lens_absorbed_J and mirror_absorbed_J separately. Their
sum is absorbed_J. In each lens_cavity budget, absorbed_W remains the
mirror contribution and lens_absorbed_W sums lens_power_W in vertex
order. Both reduce residual_W. Do not add either to extra_power_W.

在联合瞬态示例之前设 `case["refraction"]["absorption_per_m"] = 100.`。
该合成功率衰减系数以 m⁻¹ 计，脉冲期间镜片、镜体分别吸收 0.530447、
0.208254 J。分项 lens_absorbed_J 与 mirror_absorbed_J 之和为 absorbed_J。
逐条 lens_cavity 收支中 absorbed_W 仍为镜体吸热，lens_absorbed_W
为按顶点排列的 lens_power_W 之和，余差扣除两项。勿再计入 extra_power_W。

Each complete internal pass, including ghosts and reentry, attenuates
field amplitude by exp(−αL/2). Integrate exponential power loss against
linear tetrahedral shape functions along the displaced ray, then retrace
after updating both temperatures and shapes. Use straight P1 path_optic,
external_mirror, one wavelength and incoherent paths. Blocked partial
passes and omitted orders stay unresolved in the residual. This scalar
loss model leaves interface Fresnel coefficients unchanged. The mirror
accepts solid.material_ids per cell. Supply thermal capacities and links
independently, including bridges across the two bodies.

每个完整内程（含内反射与再入射）按 exp(−αL/2) 衰减场振幅，沿变形后
光线对指数功率损耗乘线性四面体形函数积分，更新两体温度与形变后重追。
需直线 P1 path_optic、external_mirror、单波长与非相干路径。中途受阻的
不完整程和省略阶留在余差中。标量衰减不改变界面菲涅耳系数。镜体按
solid.material_ids 逐单元指定材料，热容、导热及两体热桥须另给。

## Counterpropagating fields / 正反向复场

Replace the single launch above with peak SI phasors at the source plane.
Each pixel supplies two transverse waves along a specified axis and its
negative, in a lossless nonmagnetic medium. This synthetic example sends
1 W forward and 0.25 W backward. Its net crossing is 0.75 W.

用入射平面的峰值 SI 复振幅替换上节单条入射。每像素假设无损非磁介质
中沿指定轴正反向的两束横波。合成例中正行 1 W，反行 0.25 W，净过面
功率 0.75 W。

```python
from scipy.constants import mu_0, c
Z = mu_0*c
a = (2*Z/1e-6)**.5
field = instrument.lens_field(case, x_edges_m=[.0015,.0025],
    y_edges_m=[.0005,.0015], z_m=-.001, directions=[0,0,1],
    electric_V_m=[[[[1.5*a,0],[0,0],[0,0]]]],
    magnetic_A_m=[[[[0,0],[.5*a/Z,0],[0,0]]]],
    source="synthetic", frame="cell", wavelength_m=500e-9)
print(field["launch_W"], field["reverse_W"], field["net_W"], field["closure_W"])
```

Use field["lens"] and field["launches"] in mirror_transient or
mirror_feedback. Inputs have axes y, x, xyz, real/imaginary. Set directions
globally or per pixel toward positive z. With unit direction d and impedance
Z = μ₀c / ambient_index, the forward and reverse electric fields are
(E ± Z H × d)/2. Each power uses area times d_z times squared field norm
divided by 2Z. The signed diagnostic uses Re(E × H*)/2 directly. closure_W
sums absolute pixel differences between both accounts. Negative net pixels
are retained. Only forward power and its normalized Jones state launch, so
provide some forward illumination. Reverse power is diagnostic and separate
from downstream reflections. No interpixel interference or general angular
spectrum recovery. Check the opposed-wave assumption independently.

将 field["lens"] 和 field["launches"] 传给 mirror_transient 或
mirror_feedback。输入按 y、x、xyz、实虚部排列，正 z 方向的单位轴 d
可统一或逐像素指定。阻抗 Z = μ₀c / ambient_index，正反向电场分别为
(E ± Z H × d)/2，各自模方乘面积和 d_z 再除以 2Z 得过面功率。另直接
用 Re(E × H*)/2 算有符号通量，保留净回流像素，closure_W 为两种净功率
算法逐像素绝对差之和。仅正行功率与归一化琼斯态进入追迹，须有正行
照明。反行功率独立列账，不与下游反射相加。没有像素间干涉或一般角谱
恢复，需独立确认反向共轴假设。

## Finite aperture exchange / 有限孔径联算

In a read-only OS Photonics checkout (tested at
33a92b21a18306c5a9f610c6d7b97b477fe9a5d1), run this Python snippet
with bytecode writing disabled. Save the result outside either checkout.
The source is a synthetic circularly polarized square aperture.

在只读 OS Photonics 检出目录运行下段 Python，禁用字节码写入，
结果另存到仓外。源为合成圆偏振方孔。

```python
from os_photonics.finite_aperture import solve
import json
packet = solve(source="synthetic circular",
    plane=dict(ex=[[[1,0]]], ey=[[[0,1]]], field_unit_v_m=1e7,
               wavelength_nm=500, dx_nm=1000, dy_nm=1000),
    origin_nm=[0,0], target_origin_nm=[-500,-500], shape=[2,2],
    dx_nm=1000, dy_nm=1000, gap_nm=100000, subcells=10)
with open("/tmp/ap97.json", "w") as f:
    json.dump(packet, f)
```

In the **joint transient** setup above, with the original steady example
mirror, align parallel axes by adding a translation to the Photonics
output coordinates. The origin is the first sample center.

按上面**镜片和镜体联合瞬态**设置，使用稳态示例的原始镜体。
两坐标轴平行，在 Photonics 输出坐标上加平移，原点指首个采样中心。

```python
import json
with open("/tmp/ap97.json") as f:
    packet = json.load(f)
spot = instrument.aperture_spot(case, packet, translation_m=[.002,.001,-.0011], frame="cell")
row, = instrument.mirror_transient(
    spot["lens"], launches=spot["launches"], mirror=mirror, triangles=[[0,1,2]],
    reference_K=300., network=dict(links=[[0,4,.01]], initial_K=[300.]*n,
    capacity_J_K=[.02]*n, path_energy=True), times_s=[0,1], tolerance_W=1e-10)["steps"]
print(spot["launch_W"], row["absorbed_J"], spot["longitudinal_E2_fraction"])
```

For each pixel check signed normal flux against the exported phasors,
assign the real Poynting direction and project E perpendicular to it
for the Jones state. The discarded squared norm fraction peaks at
1.58e−11 here. Backflow or grazing flux prevents a forward launch.
Midpoint quadrature yields 0.424356 mW and the mirror absorbs 147.959 µJ
in one second. Vary both source subcells and observation pitch. This
local ray approximation discards spatial interference between pixels,
and the projection fraction alone cannot establish accuracy.

逐像素由复场复核有符号法向通量，取实坡印廷矢量方向，将电场投影至
垂直面求琼斯态。本例舍弃模方占比最大 1.58e−11。回流或掠射无法作为
正行射线。中点积分 0.424356 mW，镜体一秒吸收 147.959 µJ。须分别
改变源细分及观测间距。局部射线近似丢弃像素间干涉，不能仅凭投影
损失判断精度。

Holding the 2 µm square window fixed, change shape to [8,8], both
observation pitches to 250 nm and target_origin_nm to [−875,−875].
Input becomes 0.424257 mW at subcells=10 and 0.424253 mW at 20.
These changes are numerical comparisons without a measurement.

固定 2 µm 方窗，改用 8×8 点、双轴 250 nm 间距、首中心 [−875,−875] nm。
源每轴细分 10 与 20 时入射功率分别为 0.424257 和 0.424253 mW。
这是数值对照，未用实测。

## Cooling jacket / 液冷夹套

Reuse the joint transient geometry and n above. Append two mixed coolant
volumes after the glass. Connect the first to the mirror and the second
to the lens. Stop flow in the dark, then restart with a colder supply.

沿用联合瞬态几何与 n。镜片之后追加两个混合液腔，第一个连接镜体，
第二个连接镜片。关光后停流，再以更低温度供液。

```python
case["refraction"].update(absorption_per_m=100., return_orders=1, mirror_bounces=1)
stream = dict(source="synthetic", nodes=[n,n+1], capacity_rate_W_K=[.02,0.,.04],
              inlet_K=[299.,290.,298.])
out = instrument.mirror_transient(
    case, mirror=mirror, triangles=[[0,1,2]], reference_K=300., launches=[launch],
    network=dict(links=[[0,n,.01],[4,n+1,.03]], initial_K=[300.]*(n+2),
                 capacity_J_K=[.02]*(n+2), coolant_streams=[stream]),
    auxiliary_nodes=2, times_s=[0.,1.,3.,4.], launch_scale=[1.,0.,0.], tolerance_W=1e-10)
for row in out["steps"]:
    heat = row["thermal"]
    print(heat["temperature_K"][-1], sum(heat["intervals"][0]["coolant_J"][0]))
```

The synthetic outlet goes from 301.250 to 301.799 to 300.691 K.
The stream removes 0.045000, 0 and 0.107650 J, already in environment_J.
This low-order trace illustrates coupling. Refine reflection orders and
time separately. Specify flow and inlet per interval or as constants,
including individual feeds with thermal.solve fluid tables. With fluid
inventory_kg give zero capacity_J_K on those liquid nodes. Include all
auxiliary nodes in initial_K and extra_power_W vectors. They start at
auxiliary_offset and contribute no structural degrees of freedom.
Flow is prescribed without a hydraulic pressure solve.

合成出口温度依次为 301.250、301.799、300.691 K。流体带走 0.045000、
0、0.107650 J，已计入 environment_J。此低阶追迹仅示范耦合，应分别加密
反射阶和时间。流量与入口温度可为常数或逐段值，支持 thermal.solve
流体物性表及逐支路 feeds。用 inventory_kg 给出液体存量时对应热容
capacity_J_K 置零。initial_K 和 extra_power_W 向量须包含全部附加节点，
从 auxiliary_offset 起编号，无结构自由度。给定流量，未联立水力压差。

## Pressure-driven jacket / 压差驱动夹套

Continue with the cooling jacket example. Replace the prescribed stream
with a temperature-dependent circuit. Switch off the pump after one
second. During coast-down the last interval raises the downstream pressure.

沿用夹套算例，将指定流量改为温变流阻管路。一秒后停泵，惯性续流，
最后一段升高下游压力。

```python
law = dict(temperature_K=[280.,320.],
           segment_resistance_Pa_s_m3=[[7e9,3e9],[6e9,4e9]])
branch = dict(a="a", b="b", nodes=[n,n+1], law=law, inertance_Pa_s2_m3=1e9,
              pump=dict(head_Pa=[50.,0.,0.], curve_Pa_s2_m6=0., drive_efficiency=.8),
              heat_to_segments=dict(pump=[1.,0.], resistance=[.5,.5]))
cooling = dict(ports=dict(a=dict(pressure_Pa=0., temperature_K=299.),
                          b=dict(pressure_Pa=[0.,0.,100.], temperature_K=298.)),
               branches=[branch], heat_capacity_J_m3K=4e6, source="synthetic", tolerance_K=1e-10)
out = instrument.mirror_transient(
    case, mirror=mirror, triangles=[[0,1,2]], reference_K=300., launches=[launch],
    network=dict(links=[[0,n,.01],[4,n+1,.03]], initial_K=[300.]*(n+2),
                 capacity_J_K=[.02]*(n+2)), cooling=cooling,
    auxiliary_nodes=2, times_s=[0.,1.,3.,4.], launch_scale=[1.,0.,0.], tolerance_W=1e-10)
for step in out["steps"]:
    jacket = step["cooling"]
    print(jacket["network"]["flow_m3_s"], step["thermal"]["temperature_K"][-2:],
          jacket["deposited_J"], step["thermal"]["intervals"][0]["imbalance_J"])
```

The signed synthetic flows are 4.599, 0.225 and −9.134 µL/s. Use
hydraulic.solve ports, pumps and optional initial_flow_m3_s. Give each
branch distinct auxiliary nodes ordered a to b. Give resistance_Pa_s_m3
or sum linearly interpolated segment resistances at end temperatures.
No extrapolation. Pressure, reservoir temperature, branch resistance,
pump head, efficiency and idle loss may be scalars or interval lists.
Mix incoming flows at storage-free junctions. Use thermal links for wall
and axial conduction. Specify liquid storage in capacity_J_K. Constant
volumetric heat capacity, fixed geometry and single-phase liquid only.
Omit network.coolant_streams.

Each optical trial repeats the hydraulic and thermal solve from the last
accepted state until the largest jacket temperature correction meets
tolerance_K. Adjust cooling.relaxation and max_iterations (defaults 1
and 50). Check residuals_K and junction_residual_W (incoming minus outgoing
enthalpy rates) separately from thermal imbalance. network contains one
interval of hydraulic diagnostics, streams gives actual advection order
and mixed inlets. Only heat_to_segments fractions of pump losses and
resistive dissipation enter deposited_J, already included in thermal input.
No automatic conversion of hydraulic work or numerical inertia loss to heat.
Call lens_cooling.solve independently with one interval and scalar commands.

合成流量依次为 4.599、0.225、−9.134 µL/s。沿用 hydraulic.solve 端口、
泵和可选初流量。各支路按 a 到 b 排列独占附加节点。直接给支路流阻，
或将各段按步末温度线性插值得到的流阻相加，禁止外推。压强、供温、
支路流阻、泵压升指令、效率与待机损耗均可逐段给定。无存量接头按
来流混合。壁面与轴向导热用 links，液体存热计入 capacity_J_K。
限固定几何、单相定体积热容液体，不并用给定流量流股。

每次光热试算都从已接受温度和流量重算，直到夹套最大温差满足 tolerance_K。
可调松弛系数和迭代上限，默认 1 和 50。另查温差历程和各接头进减出焓流残差。
network 保留单步水力诊断，streams 给实际输运顺序和混合入口。
仅 heat_to_segments 指定份额的泵损和流阻耗散计入 deposited_J，
已含于热输入。水力功和惯性离散损失不自动转热。可用标量指令单独调用
lens_cooling.solve。双材料镜体的独立四容积递推核对见 tests/test_lens_cooling.py。

## Separate pump clock and mixed returns / 独立流体时钟与有限回流箱

```python
from os_physics import examples, project, lens_cooling
job = examples.load("analysis/mirror_transient")
job["cooling"]["flow_times_s"] = [0,.25,2.,4.]
result = project.run(job, "mirror_transient")
for step in result["steps"]:
    for r in step["cooling"]["substeps"]:
        print(r["end_s"], r["network"]["flow_m3_s"])
```

List commands now follow flow_times_s from zero through the last optical
time. Advance pressure, inertia and the complete thermal network at the union
of both clocks. Hold the trial optical power and background over the optical
interval. Retrace at its end and replay all substeps on every correction.
Inspect thermal.times_s (local), history_K and intervals, including path_energy
when enabled. Each cooling.substeps row gives global seconds and the zero-based
command index. At cooling level deposited_J sums the window and residuals_K
concatenates iterations. Flow and other instantaneous diagnostics describe
the last substep. Refine both clocks separately.

指令数组改按 flow_times_s 分段，须从零到光学末时刻。两钟并集上联立水力、
惯性与完整热网络。光学区间内试算功率和背景保持，末端重追光线，每次修正
均从区间初态重算全部子步。热历程用局部秒，substeps 给全局秒及零基指令号。
外层 deposited_J 为区间总量，residuals_K 串接各步，流量等瞬时量取末子步。
合成例在 0.25、1、2、3、4 秒的流量依次为 3.574、0.429、0.040、−9.182、
−9.891 µL/s。需分别检查两钟加密。

```python
net = dict(initial_K=[306.,300.,299.], capacity_J_K=[1.,2.,5.], times_s=[0,2])
branches = [dict(a="tank", b="j", nodes=[i], resistance_Pa_s_m3=1.,
                 pump=dict(head_Pa=h, curve_Pa_s2_m6=0.))
            for i,h in enumerate([[2,0,0],[0,2,0]])]
heat, jacket = lens_cooling.solve(
    net, [1.,0.,0.], 0, ports=dict(tank=dict(pressure_Pa=0.)), branches=branches,
    heat_capacity_J_m3K=1., tolerance_K=1e-11, source="synthetic",
    flow_times_s=[0,.25,1.,2.], return_nodes={"tank":2})
print(heat["history_K"], jacket["substeps"][1]["returns"])
```

Map each selected junction (including a closed loop pressure datum) to a
distinct free auxiliary node with positive capacity_J_K equal to liquid
volume times heat_capacity_J_m3K. Use the same option in mirror cooling.
All outlets draw the implicit tank temperature. Incoming streams mix by
capacity rate. Each tank adds one stream after the branches. Its advected_J
is positive inward and already contributes to stored_J alongside local
loads and links. Junction residuals subtract that advective contribution.
No level dynamics, gas phase or stratification. The synthetic closed loop
has unit volumetric capacity and alternates two opposing pumps before
stopping. See the independent three-volume balance in test_lens_cooling.py.

回流箱映射混合接头或闭环表压基准到独占自由附加节点，正热容等于液体体积
乘体积热容。镜片夹套同用。各出口取隐式箱温，入口按热容流率混合。
各箱在支路之后追加一条流股。advected_J 正值流入，与本地载荷及导热共同
计入 stored_J，不重复累加。接头残差已扣除箱内对流净输入。单相定容全混，
不解液位、气相或分层。合成闭环两泵交替后停流，5 J/K 箱温从 299 K 经
299.07309、299.62478 K 后保持。三容积独立递推见 test_lens_cooling.py。

## Coherent propagation before ray sampling / 转射线前的双向相干传播

Use the finite aperture exchange above with a denser observation grid.
This read-only OS Photonics example used commit
11611e5eebcd78af5a59d935d12137982927a8b8 with Python -B. Run outside
the checkout with its path in PYTHONPATH, then clear PYTHONPATH.

沿用上文只读 Photonics 有限孔径接口，改用密网格。仓外将检出目录加入
PYTHONPATH 并用 python -B 运行，第二段仅需安装版 Physics。

```python
from os_photonics.finite_aperture import solve
import json
packet = solve(source="synthetic circular",
    plane=dict(ex=[[[1,0]]], ey=[[[0,1]]], field_unit_v_m=1e7,
               wavelength_nm=500, dx_nm=1000, dy_nm=1000),
    origin_nm=[0,0], target_origin_nm=[-700,-700], shape=[8,8],
    dx_nm=200, dy_nm=200, gap_nm=100000, subcells=10)
with open("plane100.json","w") as f:
    json.dump(packet,f)
```

```python
from os_physics import aperture_waves, instrument, examples, project
import json
with open("plane100.json") as f:
    p = json.load(f)
a = aperture_waves.solve(p, forward_m=1e-6, reverse_m=1e-6, impedance_ohm=376.730313)
print(a["input_W"], a["forward"]["signed_W"], a["reverse"]["signed_W"])
job = examples.load("analysis/mirror_transient")
spot = instrument.aperture_spot(job["lens"], a["forward"], frame="cell",
                                translation_m=[.002,.001,-.001101])
job.update(lens=spot["lens"], launches=spot["launches"])
print(project.run(job,"mirror_transient")["steps"][0]["absorbed_J"])
```

Use peak phasors with exp(−iωt) on a uniform periodic xy grid. Supply both
fields in the same layout even for a mixed input. Set medium impedance to
match the exporter (default μ₀c/n). At each transverse Fourier frequency
take u along the frequency and v = z × u. For normalized axial wave number
w with nonnegative real and imaginary parts, the electric u and v amplitudes
are (Eu ± w Z Hv)/2 and (Ev ∓ Z Hu/w)/2. Propagate outward with the full
carrier and decay evanescent waves. Sum complex fields before computing
signed flux. There is no padding. Frequencies with |w| ≤ grazing_cos
(default 1e−7) are omitted. Inspect omitted_bins and omitted_W alongside
the maximum component errors against all six supplied fields at the input.
The normal components independently check the reconstruction.
input_W equals both source_signed_W values added to cross_W (including
evanescent interference) and omitted_W, up to rounding.

The synthetic 271.620717 µW patch gives +271.620920 µW and −0.203209 nW.
This small reverse estimate can arise from periodic extension of a cropped
outgoing field. Peak reconstruction differences are 725.24 V/m and 1.918 A/m.
Check window, pitch and grazing sensitivity before inferring reflection.
Only a forward plane without local backflow can enter aperture_spot.
The resulting 64 independent rays give 197.480 µJ absorption in the first
second. Ray sampling ends spatial interference. The separate coherent cavity
truncation excess remains unchanged.

采用 exp(−iωt) 峰值复场，混合输入同样按上文格式给全套电磁场。等距 xy
网格周期延拓，不补零。阻抗匹配上游，默认 μ₀c/n。按各横向频率的切向场
分解正反波，各自朝外推进，保留载波与倏逝衰减，先叠复场后算有符号通量。
归一轴向波数模不超过 grazing_cos 的频点略去。复核遗漏数、遗漏功率及
六分量重建最大误差，法向分量独立检查。两向源平面功率加交叉项与遗漏项
应等于输入，交叉项可含倏逝干涉。合成截窗输入 271.620717 µW，分解后
正向 271.620920 µW，反向 −0.203209 nW。峰差 725.24 V/m、1.918 A/m。
周期延拓本身即可产生反向估计，须改窗宽、采样距和掠射阈值复核。仅无局部
回流的正向面能转为射线。此后像元独立，64 条射线首秒吸收 197.480 µJ。
原相干腔截断超量保留。

### Return from a deformed finite pupil / 有限形变孔径的返回波

Use the installed return_wave.solve independently with a separated forward
plane and P1 triangle data. For this optional transfer check, use a read-only
OS Photonics checkout c2ec695b24a486fb895b6070f04beb0d68e4a801 as above.
The illumination and displacement are independent synthetic inputs.

```python
from os_photonics.finite_aperture import solve
from os_physics import aperture_waves,examples,return_wave
p=solve(source="synthetic circular", plane=dict(ex=[[[1,0]]],ey=[[[0,1]]],
    field_unit_v_m=1e7,wavelength_nm=500,dx_nm=1000,dy_nm=1000),
    origin_nm=[0,0],target_origin_nm=[-700,-700],shape=[8,8],
    dx_nm=200,dy_nm=200,gap_nm=100000,subcells=10)
a=aperture_waves.solve(p,impedance_ohm=376.730313)
s=examples.solve("analysis/mirror_transient")["steps"][0]["lens"]
r=return_wave.solve(a["forward"],s["case"]["nodes_m"],s["surfaces"]["back"]["triangles"],
    s["fields"]["displacement_m"],frame=s["frame"],translation_m=[.002,.001,-.0001],
    reflection=[-1,0],source="synthetic test reflection")
print(a["forward"]["signed_W"],a["reverse"]["signed_W"],r["mapped"],r["phase_rad"][0][0])
for m in (1,2,4):
    b=solve(**r["request"],target_origin_nm=[-700,-700],shape=[8,8],
            dx_nm=200,dy_nm=200,gap_nm=5000,subcells=m)
    print(m,sum(map(sum,b["flux_z_W_m2"]))*4e-14,b["plane"]["ex"][3][3])
```

Use coincident axes and add translation_m to the incoming plane coordinates
in metres to place it in the mechanical frame. Center samples outside the
reference xy triangles emit zero. Inspect unmapped_yx and signed
incident_outside_W. The continuous graph must be single valued with no
overlaps, using a dimensionless barycentric edge tolerance of 1e−12.
For peak phasors with exp(−iωt), multiply both tangential components by
the supplied complex field coefficient and exp(4πinΔz/λ) at each sample.
Δz includes the original height relative to the plane and total axial motion
once. The return frame rotates about the incoming x axis by π, reversing
the rows and Ey. Target coordinates are in that frame.

The sampled 8×8 window 5 µm away receives 147.694, 146.375 and
146.049 µW with 1, 2 and 4 source subdivisions per axis. The normal
incidence phase screen neglects lateral shifts, slope polarization,
shadowing and repeated scattering. Check pupil pitch, window and propagation
quadrature independently. No absolute reflected power or closed-loop
prediction follows from this test.

把入射面坐标转米并加平移，和实体同轴。对单值无重叠一次三角网格按
参考 xy 插值，边缘重心容差 1e−12，中心未覆盖处置零，另报孔外入射
有符号功率。相位采用参考高度差加一次总轴向位移，给复振幅反射系数。
返回系绕 x 转半圈，行反序、Ey 换号。合成光场与独立热态位移组合，
64 点均覆盖，首点相移 −0.038719 rad。返回 5 µm 后固定窗口积分随
源细分从 147.694 变到 146.049 µW。仅近法向薄相位屏，未计横移、坡度
偏振、遮挡与多次散射，需分别查窗宽、采样和积分，不推断实物反射率。

### Heat and read the same beam / 同束加热与相干接收

The optional synthetic benchmark uses unmodified OS Photonics
2eaf274317859c28ec53a657a8a35eeaa16d2c5d and OS Optics
edf7a9e28d51be02d736c5dc08bbd1c3da8c2996. After checking out those
revisions alongside this repository, install locally in a fresh Python
3.12 environment. The optional imports occur only in the benchmark.

```sh
python -m pip install . ../os-photonics ../os-optics
OPENBLAS_NUM_THREADS=1 python benchmarks/hot_return.py
```

Use photothermal_return.solve with an aperture_waves forward plane,
a mirror_transient job omitting launches and the same translation_m for
heating and return. One flux ray per pixel heats the mirror and glass.
The complex field at step (zero-based end of interval) uses the square
root of the launch power scale. Only the first Fresnel reflection at
the nominally flat P1 entrance returns coherently. The phase screen
uses the hot displacement once. Inspect unmapped_yx, incident_outside_W
and truncated_W. No transverse propagation inside the 1 µm screen gap,
coherent thermal interference, coating, multiple coherent returns or
feedback from the receiver. Optical return power is diagnostic and
must not be added to the ray budget.

The Photonics input retains the −0.203209 nW reverse estimate. All 64
forward pixels map. At 1 s, 271.62092 µW launched gives 197.479536 µJ
absorbed, 5.207678 µW truncated in the ray tree. First phase 25.133662 rad
includes the gap. Propagate both return components 5 µm via OS Optics
angular_spectrum in mm. Band-limit sines 0.305/0.539/0.788 at padding
2/4/8 give 6.056/6.085/5.923 µW on the original 1.6 µm square and
2.738/2.794/2.679 µW in its uniform x mode. Padding remains unresolved.
receive projects peak complex E (V/m, shape 2×y×x) onto a normalized
mode on that same grid using area divided by twice the wave impedance.
Scalar near-normal power ignores longitudinal fields.

可选跨仓脚本使用上述两个只读提交。给正向面、去掉 launches 的瞬态输入
和共用平移量，逐像元按通量发射加热光线。指定步末按功率倍率平方根缩放
复场，利用一次网格入口热位移求平面首界面的菲涅耳反射。示例 64 点均映射，
首秒吸收 197.479536 µJ，光线树截断 5.207678 µW，反向估计仍为
−0.203209 nW。首点相位含 1 µm 间隔，不算间隔内横向衍射、热源相干干涉、
膜系和多次相干反射。返回功率仅供诊断，勿再计入射线账。
OS Optics 将两分量推进 5 µm，原方窗内按同网格归一参考模投影峰值复电场，
近法向标量功率忽略纵分量。补零 2、4、8 倍时均匀 x 模接收分别为
2.738、2.794、2.679 µW，尚未收敛。纯合成，无接收端反传。

## Coherent return ports / 多端口相干接收

Run `os-physics --analysis return_ports studies/return_ports.json --fields truncated_W,reflected/unmapped_yx,available_W,unrouted_W,mode_rejected_W,combined`.
One separated input drives the transient. Split its first hot reflection
in return coordinates x,−y,−z. Supply one complex 2×2 Jones matrix per
port, constant or [y,x,2,2] on that grid. Encode each scalar as a real,
imaginary pair. At every pixel the summed J†J must be ≤ I (allowing
1e−12 roundoff). Each port emits a finite request and projects onto
one local mode, as in coherent_return. Optional mixer.order lists each
port once. Rows of mixer.matrix act on the ordered complex amplitudes
in √W. Use a passive matrix and a common phase reference.

The synthetic 400 Ω example splits 0.4 mW equally then recombines into
bright and dark channels. Power differences can have signed roundoff.
This near-normal estimate excludes unilluminated return cells and does
not replace the signed incident flux or heating budget. Do not sum the
input, port and mixed readings. The offline solver omits propagation
between splitting and detection. For independent distances run
`python benchmarks/hot_return.py` with both optional engines installed.
It sends the same two split fields through 5 and 5.25 µm before mode
projection and coherent addition. Check padding sensitivity (#2619).

同一入射场只求一次热响应，对热态入口首反射按返回坐标逐像素分光。
各口给常数或逐像素二阶 Jones 矩阵和本地模式，复数用实虚对，
各口合计不得放大任意偏振。每口保留有限面请求及投影。可按 order
逐一列出端口，以无源矩阵对同相位基准的复振幅再合束。合成例将
0.4 mW 等分后再成明暗两路。功率差保留舍入符号，分别检查未路由、
模式拒收、合束损耗、未覆盖及截断。近法向估算与有符号通量、光热账
分开核对，勿累加不同级读数。离线不另传播，跨仓脚本另算 5 和
5.25 µm 两路后再相干合束，补零误差仍待核查。仅真实软件联调，无实测。

### Coherent parallel plates / 相干平行板

Use `etalon.solve(**job)` on studies/etalon.json. Supply the same
vector_half_space packet as coherent_return and layer order along +z.
The ambient medium is identical before and after the stack. Use positive
real n and nonnegative extinction k for exp(−iωt). Optional forward_m
propagates to the entrance on the periodic aperture. Tangential peak
fields there drive a normal-incidence approximation in each pixel.
Complex Fresnel recursion sums all internal reflections. Integrate the
standing-wave intensity in each layer for pixel_W, including interference.
Use reflected.request in split_return via the reflected object. The
reflected frame is (x,−y,−z), the transmitted frame is unchanged. Both
requests locate the corresponding stack boundary. No diffraction inside,
wedge, thermal update or coupling to the separate mirror ray heat budget.
Check incident_W against waves.forward.signed_W before interpretation,
especially for oblique and evanescent fields.

合成双片间隔 125 nm，法向入射 10 mW，反射 0.428188、透射 6.849040、
吸收 2.722773 mW。按 +z 给出平行层及复折射率 n+i k，前后同介质。
各层给左右两端入射振幅相对系数和驻波积分吸收功率，像素按入射坐标。
返回场翻转 y 和 Ey。仅入口前可选周期传播，层内按法向独立像素，不含
衍射、楔角和热反馈，不与原镜片光线热账累加。跨仓 hot_return 另将此
模型的反射场传播 5 µm，补零 2/4/8 收集 2.931/2.991/2.868 µW，
仍有明显敏感性，见 #2619。此为合成软件联调，非实测。

### Spatial coherent heating / 横向相干自热

```sh
python - <<'PY'
import json
from os_physics import examples
j = examples.load("analysis/hot_etalon")
j.pop("laminate")
j["spatial"] = {"rear_m":[[0.,125e-9]]}
for i,c in enumerate(j["coupling"]):
    c.pop("node")
    c.update(nodes=[[i,i+1]],alpha_z_per_K=1e-5)
j["network"] = dict(initial_K=[300]*4,capacity_J_K=[1e-5]*4,
                    links=[[0,1,.001],[1,2,.001],[2,3,.001]])
with open("pixels.json","x") as f:
    json.dump(j,f)
PY
os-physics --analysis hot_etalon pixels.json --fields steps/2/front_m,steps/2/optical_node_W,steps/2/reflection
```

hot_etalon.solve accepts spatial={} for a fixed rear or a prescribed rear_m
grid in +z. Each layer maps incoming pixels [y][x] to zero-based thermal
nodes. Multiple deposits add. Use network links laterally and through depth.
Assign effective capacities and conductances independently. Local thickness
is nominal times (1 + alpha_z_per_K times temperature rise). The front moves
by rear displacement minus total thickness change. Coefficients use input
pixel order and the original external planes. Reflection includes the
round trip to the displaced front. Transmission subtracts the external
medium phase of the thickness change. Reverse requests already flip y and
Ey. Responses use the last converged trial and original illumination even
during cooling. Use split_return on final_unit_response.reflected.

Only independent normal columns, no lateral diffraction inside the stack,
ray steering or coupled plate bending. Use small slopes and verify sampling
separately. The quarter-wave offset above is a phase control. A uniform
laminate cannot be specified together with spatial. The optional hot_return
benchmark uses synthetic inputs and actual Photonics 496f81a62983a23bbc161b34411afaea915c73f7
and Optics b5dcfee35b8551d1bc087110bab065b6b0ce49fe. At 20 ms the 8×8 grid
absorbed 1.482725 µJ. The two arms propagate 5 and 5.25 µm. Bright output
2.818, 2.855 and 2.741 µW at padding 2, 4 and 8 remains unresolved (#2619).

横向模式按入射网格逐层指定节点，吸热累加，可横向连通并沿深度分层。
自定有效热容和热导。沿 +z 给定背面位移，缺省为零，前面位移等于背面
位移减总厚度增量。局部厚度按温差线性伸长，反射加前面位移往返相位，
透射扣除厚度变化所占外界介质相位。复系数按原入射次序，返回请求已
翻转 y 和 Ey。关光时末次响应仍按原光包。正入射独立柱，忽略层内横向
衍射、转向及整体弯曲，不能同时用均温层板。示例四分之一波长位移仅核
相位。跨仓合成双臂补零仍未收敛，须另核采样与小斜率假设。

### Elastic backing and external feedback / 弹性背板与外腔反馈

```sh
os-physics --run-example analysis/hot_backing --fields steps/0/rear_m,steps/0/cavity,steps/0/absorbed_W
os-physics --example analysis/hot_backing > backing.json
os-physics --analysis hot_etalon backing.json --fields steps/0/backing/stress_Pa
```

Use spatial.backing in place of rear_m. Add translation_m to the optical
coordinates in metres to enter the structure frame, with parallel axes.
Align the nominal rear of the stack with the selected flat exterior
triangles. Each solid vertex takes the trial temperature at thermal_nodes
minus reference_K. The solid solve includes the prescribed constraints
and loads at every iteration. Sample total +z displacement at reference
pixel centres with the solid's P1 or P2 shape functions. Do not add pose
again. Partial coverage stops the solve with missing [y,x] indices.
The backing supplies mechanics only. Assume index matching beyond the
stack and account for thermal storage and lateral conduction in network.
No film traction on the backing, lateral walkoff or large rotations.

Optional spatial.cavity puts a lossless coupler distance_m upstream.
Use the separated forward field (after forward_m) as illumination at
that coupler. Stack coordinates still use the original reference plane.
The external and internal reflection amplitudes are −amplitude and
+amplitude. Both transmissions are positive sqrt(1−amplitude²).
Iterate complex fields with periodic scalar angular spectrum propagation
in both directions. Require propagating bins and near-normal incidence.
Stop on the field update norm divided by the launched norm. Refine
max_rounds, tolerance, aperture and pitch independently. No padding.
The ordinary powers refer to the stack, including recirculating incident
power. cavity reports external incident and reflected power and balance
after subtracting stack transmission and absorption. Its final unit field
uses lab x,y components in input pixel order. The usual reverse request
still describes reflection at the stack. Never add both reflected powers.

合成背板采用二次四面体。光学坐标转米加 translation_m，轴平行，名义
背面须落在指定外三角面上。逐热迭代按 thermal_nodes 绑定顶点温度，
取参考像素处总位移 z 分量，不再叠加刚体位姿。未覆盖即列索引报错。
忽略膜对背板的力、横向走离和大转角，背板光学按匹配介质，热容与热导
另由热网提供。10 ms 时两点约 −15.593 和 −90.441 pm，可按自由热弯曲
−α(dT/dz)(x²+y²)/2 核对。外腔用周期标量角谱往返，入射场指定在输入镜，
内外反射振幅符号相反。15 轮后外部入射 10 mW、反射 2.84321 mW、吸收
2.03580 mW。膜堆局部与外腔反射勿相加。仅近法向传播频点，未补零，
此例不解决 #2619，也未做实测。

### Film loading and finite round trips / 膜载荷和有限孔径往返

```python
from os_physics import examples, hot_etalon
job = examples.load("analysis/hot_backing")
job["spatial"]["backing"]["membrane"] = dict(
    thickness_m=1e-8, stress_Pa=[1e8,2e8,-3e7], slope_Pa_K=[1e6,0,0])
job["spatial"]["cavity"]["finite"] = dict(
    padding=3, stack_mask=[[1,.5]], entrance_mask=[[.2,1]])
step = hot_etalon.solve(**job)["steps"][0]
print(step["backing"]["membrane"]["force_N"], step["rear_m"], step["cavity"])
```

Provide an independently characterized membrane over the listed backing
triangles. Inputs may be uniform or per triangle. Use positive thickness,
tension-positive [xx,yy,xy] stress at reference_K in backing axes and
optional slopes per K. Linear backing temperatures drive the prescribed
stress at each trial. Virtual work on the solid is minus the area integral
of thickness times stress contracted with in-plane virtual strain.
A degree-two triangle rule gives vertex and P2 midpoint loads, added to
existing forces. Inspect these loads, net force and moment about the frame
origin. No film stiffness, transverse shear, offset couple, delamination or
inference from optical loss. Avoid duplicating an existing film load.

Omit finite for the periodic model. Otherwise use integer padding ≥ 2.
At each leg zero-extend the source, propagate scalar transverse amplitudes
with the full carrier on the padded FFT grid, discard nonpropagating and
undersampled bins, then crop and multiply by the receiving amplitude mask
(real 0 to 1, default unity). For wavelength λ in the medium, gap d and
padded width L, retain |fx|λ ≤ 1/sqrt(1+(2d/L)²), similarly for y.
stack_mask applies on arrival at the stack and entrance_mask on return
to the coupler. Direct input reflection bypasses both. The cavity ledger
uses the two converged coherent fields once. removed_W sums spectral,
outside-window and stop terms for both legs. Spectral loss depends on the
numerical grid. No removed power heats the stack. Check aperture, pitch,
padding and residual independently. The stack's incident_W measures the
circulating field. cavity.incident_W measures the external input.

For an optional read-only check with Python 3.12 use OS Photonics
09ed08c0fe423cb85d2244eed7308ce3e1e86b06 and OS Optics
1d9c85ddb706a3e8d6a5bd394435c904dc61062e with their Python dependencies.

```sh
PYTHONPATH="$PHOTONICS:$OPTICS/src" python -B benchmarks/finite_feedback.py
```

The synthetic 8×8 packet uses Photonics vector_half_space. Given the
same hot reflection coefficients, summing 60 separately propagated beams
with Optics angular_spectrum agreed within 1.37e-9 V/m at the coupler.
Padding 2,4,8 gave 20.576,19.385,19.114 µW absorbed. Agreement at each
discretization does not establish convergence (#2619).

合成两像元例在 10 ms 后背面为 −24.853 和 −113.429 pm。10 mW 入射，
3.42781 mW 从入口反射，2.68398 mW 被滤频、截窗和光阑去除，膜堆吸收
1.10603 mW。有限模式每程补零、带限、裁窗并乘接收端振幅掩码，直接反射
不经过光阑。只按收敛总场分账，滤频损失不作膜热源。省略 finite 保持周期模型。
膜应力按背板面片或全局给定 [xx,yy,xy]，拉正，可叠加相对参考温度的一次项。
负内虚功转为顶点和二次边中点载荷，原载荷保留。膜厚和应力需独立给出，
不含膜刚度、偏心力偶或脱层。上述跨仓检查只核给定网格上的传播，补零
敏感性仍保留于 #2619，无实测。

### Lateral spreading inside a bonded stack / 膜内横向传播与面内弹性

Use a fresh directory and an installed package.
在新目录运行以下合成例。

```python
import json
from os_physics import examples, hot_etalon
job = examples.load("analysis/hot_backing")
job["spatial"]["lateral"] = dict(padding=3,tolerance=1e-11,max_rounds=150)
job["spatial"]["cavity"]["finite"] = dict(padding=3)
job["spatial"]["backing"]["membrane"] = dict(thickness_m=1e-8,
    stress_Pa=[1e8,1e8,0],elastic=dict(source="synthetic",E_Pa=70e9,nu=.2))
job["coupling"][0]["dn_per_strain"] = [.2,.3,0]
with open("lateral.json","x") as f:
    json.dump(job,f)
row = hot_etalon.solve(**job)["steps"][0]
print(row["absorbed_W"],row["removed_W"],row["cavity"]["imbalance_W"])
print(row["backing"]["strain_xy"],row["backing"]["surface_membrane"]["elastic_J"])
```

```sh
os-physics --analysis hot_etalon lateral.json --fields steps/0/absorbed_W,steps/0/removed_W
```

The 10 mW example absorbs 1.078013 mW and loses 0.318219 mW inside
the finite stack to band limits and cropping. External losses are separate
in cavity.removed_W. Only absorbed power heats the nodes. Use the cavity
balance for the full instrument and the step balance for the stack.

Each nominal real layer defines a power-normalized reference medium.
Between normal-incidence Fresnel interfaces, use two padded half steps of
scalar angular-spectrum diffraction with the reference carrier removed.
Crop at each half step. At the centre apply the complete local complex slab
scattering matrix between those same reference media, including the carrier.
Iterate both incident directions together. Inspect layer_rounds and
layer_residual (Euclidean port change divided by incident field norm).
For a nonlocal stack there is no per-pixel reflection coefficient. Read
reflected_xy_V_m and transmitted_xy_V_m in lab axes as [polarization,y,x,pair]
at the input packet scale before power_factor. The output request still
transforms the reflected y axis. Vary physical window, pitch and padding.
This split approximation assumes slow transverse variation and near-normal
incidence. It omits polarization conversion, evanescent transport and
diffraction within the local slab's internal reflections.

Optional elastic adds bonded isotropic plane stress in the xy plane to the
P1 or P2 backing. stress_Pa and slope_Pa_K still specify stress at zero
strain. For free thermal dilation α, use −Eα/(1−ν) on both normal slopes.
surface_membrane reports the quadratic elastic term alone and its restoring
forces in vertex then edge order. The solid also accepts surface_membrane
directly with triangles, thickness_m, E_Pa, nu and source. Section and
bulk energy audits are unavailable with this term. At each thermal trial,
dn_per_strain multiplies [εxx, εyy, 2εxy] on the backing surface, sampled
from the first covering triangle on edges. Supply independent film and
optical data. No eccentric couple, delamination or through-thickness strain
recovery.

For a separate check use Photonics 7d0d6898d83d6b505f025ff63f820f9ccfd47c5e
and Optics 2a8831081b4629a4695d88df8b34fef1d9f00e09.
Run `PYTHONPATH="$PHOTONICS:$OPTICS/src" python -B benchmarks/layer_spread.py`
from the checkout. The 5 µm index-matched window tests both half steps
against Optics in mm. The lossy multilayer limit and the stress-free
dilation check are in tests/test_hot_backing.py.

两像元例吸收 1.078013 mW，膜内带限与截窗去除 0.318219 mW，外腔去除
另列。仅吸收加热。按标称实折射率将每层分作两次半步标量角谱传播，扣去
参考载波，中央局部复膜片含完整相位与内反射。实介质界面按近法向菲涅耳
关系，双向迭代至端口场变化相对入射场范数达标。非局域响应直接返回原入射
标度的实验室 xy 复场，不给逐点反射率。检查窗口、采样、补零和迭代残差；
不含偏振转换、倏逝波或局部膜片内部多反射的横向走离。

弹性选项把平面应力刚度装入背板，原应力为零应变时的膜应力。均匀自由
热胀时两个正应力温度斜率均为 −Eα/(1−ν)。储能仅含应变二次项，恢复力
先顶点后边点，暂不与截面或体能量审计合用。每次温度试算用背板表面
[εxx, εyy, 2εxy] 更新折射率，共边取首片。物性须另给，不含偏心力偶、
脱层和厚度应变恢复。只读跨仓对照为合成数据，补零敏感性仍见 #2619。

### Principal axes and eccentric films / 偏振主轴与偏心膜

Use the installed analysis/hot_backing case with the following edits.
The material laws are synthetic and independent of the optical packet.

```python
from os_physics import examples, hot_etalon
job = examples.load("analysis/hot_backing")
back = job["spatial"]["backing"]
back["structure"]["order"] = 2
back["membrane"] = dict(thickness_m=1e-7,stress_Pa=[1e8,0,0],offset_m=-5e-8,
    elastic=dict(source="synthetic",E_Pa=70e9,nu=.23))
job["coupling"][0]["plane_stress_nu"] = .25
law = dict(source="synthetic",axis_rad=.3,delta_n=.023,slope_xy=[[.01,0],[0,0]])
job["spatial"].pop("cavity")
job["spatial"]["lateral"] = dict(padding=3,tolerance=1e-11,max_rounds=250,
                                slices=2,principal=[law,None,None])
r = hot_etalon.solve(**job)
print(r["final_unit_response"]["layers"][0]["slice_absorbed_W"])
```

slices divides each physical layer equally. Each slice has its own two
ports, local complex slab and two half distances. Iterate reflected and
transmitted fields across slices. Within a slice the local internal
reflections still have zero lateral travel. Check slice count, sampling,
padding and aperture. Cropping at more planes changes the boundary model.
principal gives one entry per layer. Null keeps the scalar model. Rotate
lab xy onto the first axis at axis_rad from +x and the second at +π/2
relative to it. Use n and n+delta_n with common extinction. slope_xy gives
lab lateral metres per nominal axial metre for each axis. Reverse travel
reverses the Fourier shift. Both axes share reference diffraction. This
near-normal approximation omits vector interface effects at high angles.

plane_stress_nu treats alpha_z_per_K as isotropic free dilation and uses
εzz = αΔT − ν(εxx+εyy−2αΔT)/(1−ν), with backing surface strains. It
excludes intrinsic thickness changes. offset_m locates the film centroid
along signed z from the P2 surface. The in-plane strain at distance z
adds −z times the transverse displacement Hessian, including twice the
mixed derivative in engineering shear. Integrate prescribed stress and
elastic stiffness through thickness. This is an elementwise bending
approximation. Slopes can jump at element edges. Check mesh dependence.
Omitting offset retains membrane-only stiffness.

Run benchmarks/principal_return.py as for layer_spread.py with Photonics
30e19eec077ee747a78531970cb446e17367dc4f and the same Optics revision.
Four half steps per pass shift x and y by separate signed pixels.
The independent 14-return sum gives maximum field difference below
3e-8 V/m for padding 2, 4 and 8. Transmission varies from 113.038 to
115.438 µW (#2619). The wide-grid Jones check uses two scalar recursions.

每物理层等分 slices 片，片间往返逐次传播，单片内部反射仍局域。
主轴自 +x 旋转 axis_rad，第二轴再转直角，实折射率依次为 n 和
n+delta_n。两轴消光相同，各给实验室 xy 每标称轴向米的横移，反向
符号相反。共用参考衍射，限近法向。加片会改变截窗，需分别核对。
plane_stress_nu 以各向同性自由热应变和表面面内应变恢复厚度，未计本征
厚变。offset_m 为膜中心相对 P2 表面的有符号 z 距离，按单元横向位移
二阶导数装配偏心力偶和厚度积分刚度，跨边斜率可跳，须验网格。
上述光学和机械输入均为合成。14 次往返独立级数虽吻合，补零敏感性仍在。

### Pixel axes and vector interfaces / 像素主轴与层间矢量传递

```python
from os_physics import examples, hot_etalon
j = examples.load("analysis/hot_backing")
b = j["spatial"]["backing"]
b["structure"]["order"] = 2
b["membrane"] = dict(thickness_m=1e-7,stress_Pa=[4e7,0,1e7])
j["spatial"] = dict(backing=b,lateral=dict(
    vector_ports=True,padding=3,tolerance=1e-11,max_rounds=250))
j["coupling"][0]["principal_per_strain"] = dict(source="synthetic",coefficient=2.)
r = hot_etalon.solve(**j)["steps"][0]
print(r["principal"][0],r["optical_node_W"])
```

At each thermal iteration the first axis follows the larger in-plane
principal strain. The second index minus the first equals coefficient
times the principal strain difference. The scalar thermal and strain
laws give their mean. At degeneracy the axis is immaterial. Alternatively
prescribe axis_rad and delta_n independently as scalars or y,x maps in
lateral.principal. Use zero walk-off with pixel axes. Supply independent
material evidence and inspect the backing registration.

With vector_ports the two real reference admittances are the nominal
index and that index plus the split. Rotate each into lab axes. At
every interface solve tangential field continuity for both polarizations
and both propagation directions. Each local complex slab uses those same
real reference ports. The half-step diffraction still uses a common scalar
reference index in normalized amplitudes. For varying axes rotate into
the local basis only at the screen. This near-normal approximation excludes
evanescent coupling and vector diffraction. Check padding, slicing and
aperture separately. Without vector_ports retain scalar reference ports.

上例每次热迭代按背板面内大主应变方向取首轴，次轴折射率减首轴等于
给定系数乘主应变差，标量热光与应变定律给均值。也可在 principal 中
逐层直接给角度和折射率差，各为标量或 y,x 像素表。空间变轴暂限零走离。
矢量端口取标称实折射率及其加上分裂值，在全局轴上按切向电磁场连续
联立两侧入射和出射波。局部复膜层采用对应实端口，半步衍射仍用公共
标量参考折射率。限近法向，无倏逝耦合，需另核材料、配准与空间离散。

Run benchmarks/principal_return.py with the optional engines for a
synthetic circular input, independent 14-round series and two padding
sweeps. 第二组次轴加 0.05，补零 2/4/8 的透射分别为
112.228、114.244、114.609 µW。保留 #2619，跨仓接口一致不能证明收敛。

### Eccentric film seams / 偏心膜跨边弯矩

```python
b["membrane"] = dict(thickness_m=1e-7,stress_Pa=[1e8,0,0],
    elastic=dict(source="synthetic",E_Pa=70e9,nu=.23),
    offset_m=-5e-8,slope_penalty=100)
j["coupling"][0]["strain_plane"] = "film"
print(hot_etalon.solve(**j)["steps"][0]["backing"]["membrane"])
```

Continue the preceding example. An elastic film reports centroid strain
[xx, yy, engineering xy] and total plane stresses [xx, yy, xy] in Pa
at lower and higher z, including prescribed stress. Use face_yx for the
chosen triangle at an edge. Set strain_plane on each layer that should
sample the film centre for index, principal splitting and thickness.
Default sampling remains on the backing. Offsets use the signed distance
from backing to film centre. With no offset input only membrane strain acts.

For P2 with explicit offset, slope_penalty adds symmetric interior penalty
terms. Couple the sum of outward normal slopes to the average normal
bending moment including prestress. Use two Gauss points per interior edge.
Multiply the dimensionless penalty by the larger adjacent value of
E h (offset² + h²/12) / ((1−ν²) altitude). Check conditioning, mesh and
penalty sensitivity. Too small a value can lose coercivity, too large a
value can lock the trace. Boundary edges remain free. The reported elastic
energy includes numerical seam terms. No exact slope continuity or fracture.

接上例。上下按 z 从低到高，面内正应力与剪应力含规定应力。按层选择
膜中心应变或默认背板表面，影响折射率、主轴及厚度。跨边取两侧外法向
斜率和、平均法向弯矩及对称项，两点高斯积分，边界自由。无量纲罚因子
需核稳定性、病态与锁死，弹能包含跨边数值项。test_film_seams 去掉外腔和
主轴分裂后取 10、100、1000，斜率跳变 RMS 为 34.11、20.47、4.31 µrad。
有限罚因子仍有跳变，未模拟脱层。另用折线位移与常预应力虚功核对跨边项。
