# Lens temperature and retention / 镜片温度与限位

```sh
os-physics --run-example lens_heat --fields thermal/peak_K,thermal/balance_W,fields/stop_resultants,surfaces/front/sag_rms_m
```

Use thermal instead of delta_K. Source powers are distributed over actual
faceted area. A patch may be front or back, with optional suffix _clear,
_band or a zero-based sector like _0 on the band. Baths use the same labels.
Other assembly heat options include times_s, initial_K, capacity_J_m3K and
per-source power_scale by interval. The end state drives stress optics and
surface fits. The seat remains bonded. Optional pad_stops on front sectors
react only to +z displacement above gap_m, independently of dead loads
pad_forces_N. No thermal feedback from opening. Check active_area_range_m2
and refine subdivisions before interpreting partial contact.

thermal 和 delta_K 二选一。按实际三角面面积均布总功率，热源和热浴用
front、back 全面，或加 _clear 通光区、_band 外环、_0 等从零编号的外环扇区。
瞬态可传 assembly 的时间、初温、体积热容和各源逐区间倍率。末态用于应力
光学和面形拟合。背面座仍粘结，前面 pad_stops 只在 +z 位移超过间隙时
施压，与恒力独立。开离不影响传热。部分接触需检查面积上下界并细分。
合成例 0.23 W 输入，峰温约 305.85 K，零间隙挡块受力约 14.34 mN，
另一处 1 µm 间隙开离。平板稳态的独立基准为温升 q(1/h+z/k)。

## Refraction on displaced facets / 变形曲面折射

```sh
os-physics --run-example lens_heat --fields refraction/reference,refraction/displaced
```

Launch paired origins_m and directions below the lens in its frame with
positive z direction. Use homogeneous index and ambient_index (default 1).
The first exterior hit must lie on the clear back, the second on the clear
front. Contact with an opaque rim or band blocks the ray, including ties.
A miss, inconsistent edge normals, unresolved exit or critical incidence
and total reflection each leave a status. Only transmitted rows have a
usable exit direction. Facet normals follow vertex order and either sign
gives the same Snell construction. Facet indices address vertices followed
by mid_edges. Quadratic motion uses four planar subfaces per triangle.
Both states trace the same launches with physical displacements counted once.
Cost scales with exterior facets times rays. No GRIN
or internal reflections. The stress_optic probes remain independent.

在同一坐标系从镜片下方沿正 z 分量发射，逐条保留参考和变形结果。光线必须
先后穿过背面和前面通光区，外环或侧壁遮挡，棱边法向不唯一时报告状态。
只用 transmitted 的出射方向。顶点后依次编号边中点，二阶位移用四片平面
近似每个三角形，法向正负按节点顺序。采用均匀折射率，热场通过变形影响路径。
不计梯度折射和内反射，独立应力光学探针仍沿参考轴向直线。

## Polarization along the internal ray / 折射路径偏振

`os-physics --run-example lens_path --fields refraction/displaced/0`

Every transmitted row gives a complex 3×3 transmission matrix (real,
imag) in frame xyz. Multiply a transverse incident vector. Its squared
norm ratio gives power transmission through two bare lossless interfaces,
including rotation of the incidence plane. No common phase. The
unpolarized_fraction averages two orthogonal incident polarizations.

Optional refraction.path_optic on linear tetrahedra adds stress retardance
to the displaced result. Clip the internal ray against displaced cells.
Project cell stress onto the two transverse_basis columns. Multiply
retarders in travel order, with signed splitting coefficient_per_Pa times
principal stress difference, positive phase for higher index. Supply
vacuum wavelength_m and a validity limit max_difference_Pa. An internal
facet trace with ambiguous stress raises an error. Integrate scalar
index + dn_per_K × delta_K separately for optical_path_m. Small
perturbations only. Both interfaces and ray geometry keep nominal indices.
Per ray, clipping scans all tetrahedra.

透射行用装配 xyz 下的实虚部矩阵作用于横向入射矢量，模方比为双裸面
单程透过率，去掉共同相位，非偏振取两个正交输入平均。一次四面体
可加 path_optic，在变形网格沿折射段裁剪，按 transverse_basis 两列
投影应力。沿程依次乘延迟矩阵，主应力差乘系数给折射率差，高折射率
取正相位。指定真空波长及应力差上限。内面应力不唯一时报错。温变
折射率单独积分标量光程，界面和路径仍用标称折射率，限小扰动。
合成首束穿过六个单元，几何长度 4.348787 mm，光程 6.523353 mm，
非偏振透过率约 92.16%。其余两束遮挡和未相交，不输出透射矩阵。

### Rays in a temperature gradient / 温度梯度折射

`os-physics --run-example lens_gradient --fields refraction/displaced/0`

With refraction.gradient true, displaced P1 cells use n = index +
dn_per_K × delta_K, including both bare interfaces. The reference
keeps nominal index. Follow momentum p and position x with dx/dt = p,
dp/dt = n grad n, ds/dt = n. Stop at each facet. Transport the two
transverse axes without spin about the ray and integrate the stress
retarder in this basis. Stress changes phase only. The final Fresnel
operator uses the actual exit direction and local index. The heated
synthetic path gives indices 1.50003383 and 1.50004613 and optical
length 6.523356 mm. Inspect segment endpoints and evaluation counts.
Stress limits are sampled at accepted steps. Interior edge crossings,
unresolved exits and trajectory budget exhaustion raise errors. Check
mesh and gradient sensitivity. The stepper can miss tangencies and
multiple crossings within one step. No reflected branch.

设置 refraction.gradient 为真后，变形一次元内折射率取标称值加
dn_per_K 乘节点温差插值，两界面用局部值，参考构形仍用标称值。
逐面追踪动量和弧长，平行搬移横向基，沿途积分应力相位，应力不改变轨迹。
合成受热例入出射折射率约 1.50003383、1.50004613，光程 6.523356 毫米。
各段给出终点、方向及方程求值数。应力限值仅检查接受步，内部棱边、
出口未分辨或超步数预算报错。单步可能遗漏相切或多次穿越，需核对网格和
梯度敏感性，不追踪反射。横向线性梯度平板解析对照见 test_lens_clamp。

### Separate rear seat / 曲面背座开离与再接触

`os-physics --run-example lens_seat --fields contact/history/1/resultants,optical_history/1/refraction/displaced/0/path/optical_path_m`

In lens_clamp replace the bonded seat with guide, contact, moves_m and
friction_fraction. The bilateral guide acts on the front band and keeps
the lens supported during lift. The separate rigid rear seat follows the
faceted back normals and translates by the absolute xyz vector in each
interval. Supply the surface_contact law and bath_K in contact. The
fraction of slip work entering the glass applies at the endpoint. Give
constant absorbed powers by named patch, volumetric capacity, initial
temperature and a clock starting at zero. Use the returned case to replay
contact alone. Each optical_history sample uses its own temperatures and
deformation. Top-level optical outputs correspond to the last step.
P1 by default, small motions, fixed pairs, no simultaneous front stops.

将双向导向设在前环，背座按后环各片法向单边接触，逐步给绝对平移量。
即使背座开离，前导向仍约束镜片。按命名面施加恒定吸热功率，背座温度
和热导定律在 contact 内给出，滑功按步末分热。合成 0.23 W 下背座轴向力
2.766、0、2.770 N，开离时仍经间隙导热约 0.08108 W。首条光线三步光程
6.523204、6.523218、6.523210 mm。逐步重求面形、折射与偏振，顶层取末步。
默认 P1、小位移、固定配对，不联用前限位。case 单独复算接触。

### Quadratic optical fields / 二阶光学场

```python
from os_physics import examples, solve
job = examples.load("lens_seat")
job["refraction"]["quadratic"] = True
for sample in solve(job)["optical_history"]:
    ray = sample["refraction"]["displaced"][0]
    print(sample["time_s"], ray["path"]["optical_path_m"], ray["transmission"]["unpolarized_fraction"])
```

With gradient and path_optic, quadratic enables optical reconstruction.
At each shared edge midpoint, fit a quadratic in xyz to nearby vertex
temperatures and P1 displacements (24 nearest including ties, doubling
until full rank). For bonded order 2 solids use solved midpoint motion.
Inspect path.temperature and path.displacement for provenance. The
reference mesh remains faceted. Intersect the displaced six-node faces
and use the ten-node cell mapping to transform index gradients. Recompute
the transverse stress splitting from displacement derivatives at each
integration stage for constant isotropic elasticity. Hydrostatic terms
cancel. Contact, heat balance, surface fits and straight probes are unchanged.

Use smooth fields, small strains and non-grazing incidence. Recovery can
overshoot at hot spots or contact edges. A single Newton seed per candidate
face can miss multiple or grazing roots. Check refinement and compare
against P1. See test_lens_clamp for exact axial quadratic index, linear
shear stress and parabolic normal checks.

启用 gradient、path_optic 后可选 quadratic。共享边中点用最近 24 个
顶点（含并列点，不满秩时加倍）二次拟合温度与一次元位移，粘结座二阶固体
直接采用求解的中点位移。path 中记录来源。保持参考网格分片平面，变形后
六节点曲面求交，十节点体映射更新折射率梯度和法向，沿途用位移导数重算
各向同性材料横向应力差并积分偏振。本例接触和传热仍用一次元，原面形拟合及
直线探针不变。限光滑场、小应变、非掠入射，热点与接触边缘可能过冲，
单初值牛顿法可能漏多根及相切点，需细化对比。上述合成三步光程约为
6.523204、6.523217、6.523209 毫米。

### Elastic barrel / 弹性镜筒

```python
from os_physics import examples, solve
job = examples.load("lens_seat")
job["seat"]["contact"].pop("interior_level")
job["seat"]["barrel"] = dict(height_m=.006, layers=2, conductivity_W_mK=15.,
    capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
    material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
job["refraction"]["quadratic"] = True
result = solve(job)
for row in result["contact"]["history"]:
    print(row["resultants"][0]["force_N"][2], sum(row["heat_out_W"]), row["imbalance_J"])
```

Extrude the faceted back band along −z by height_m in layers axial
divisions. Apply moves_m to the clamped base and couple this base to
contact.bath_K through conductance_W_m2K. Opposing nodes at the lens
interface carry paired contact, heat flow and split friction heat.
Omit interior_level. The barrel is opaque. Launch below its base.
Inspect blocked_barrel in reference and displaced traces. Fields and
contact history cover both bodies, glass first. Top-level thermal,
volume_m3 and optical path fields refer to glass only. Use small
displacements with fixed pairs. No radial sleeve or rolling contact.

背面外环沿负 z 挤出，分 layers 层。筒底夹持，按 moves_m 移动，并按
conductance_W_m2K 向 contact.bath_K 热浴散热。镜筒与玻璃对面节点配对，
传递接触力、热流并分配摩擦热，需去掉 interior_level。从筒底下方发射，
参考和变形时均检查镜筒遮挡。fields 与 contact 历史先玻璃后镜筒，
顶层 thermal、体积与光程仅玻璃。限小位移固定配对，不含侧套及滚动。
合成例接触轴力约 2.709、0、2.729 N，开离时经间隙向镜筒传热 0.07295 W。

### Radial sleeve / 径向侧套

```python
from os_physics import examples, solve
job = examples.load("lens_seat")
job["seat"]["sleeve"] = dict(
    contact=dict(job["seat"]["contact"], gap_m=2e-7, bath_K=299.),
    moves_m=[[1e-6,0,0], [0,0,0], [-1e-6,0,0]],
    rotation_rad=[[0,0,0], [0,0,0], [0,0,1e-5]], friction_fraction=.5)
seat = job["seat"]
seat["contact"].pop("interior_level")
seat["sleeve"]["contact"].pop("interior_level")
seat["barrel"] = dict(height_m=.006, layers=2, conductivity_W_mK=15.,
    capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
    material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
seat["sleeve"]["shell"] = dict(seat["barrel"], height_m=.002)
job["refraction"]["origins_m"][2] = [.016,.0001,-.01]
result = solve(job)
for row, optical in zip(result["contact"]["history"],result["optical_history"]):
    sleeve = row["resultants"][1]
    print(sleeve["force_N"], sleeve["closed_m2"], row["imbalance_J"],
          optical["refraction"]["displaced"][0]["path"]["optical_path_m"])
    print([r["status"] for r in optical["refraction"]["displaced"]])
```

Add seat.sleeve to the separate seat. The second contact patch follows
the full polygonal rim. Give absolute translations and optional small
rotation vectors about the frame origin per interval. gap_m is a normal
law offset on coincident facets. It leaves the mesh and optical outline
unchanged. Without shell, the rigid thermal support has no optical solid.
With shell, omit interior_level on this patch and give barrel properties
using height_m for radial thickness at the vertices. The outer wall
follows the prescribed motion and exchanges heat with the sleeve bath.
The elastic shell blocks incident rays (blocked_sleeve). The rear barrel
is optional. By default the barrel and sleeve do not touch. Check fixed pairs and
small motions at the corners.

在分离背座上增设覆盖整个多边形外缘的第二接触区，逐段给绝对平移和
可选绕原点小转角向量。gap_m 表示重合面间的法向接触偏置，网格及遮挡
轮廓不变。省略 shell 时为无光学实体的刚性热支撑。弹性套取消该区
interior_level，沿顶点径向挤出 height_m，外壁按指定运动夹持并连接
侧套热浴，检查入射遮挡。可独立选用弹性背筒，两者之间默认无接触，限小位移
固定配对。合成例侧套 x 向力为 2.020、0、−1.993 N，第一条光线光程为
6.523308、6.523218、6.523106 mm，另两条分别被背筒和侧套遮挡。

### Barrel flange against sleeve / 背筒法兰与侧套接触

Continue the radial sleeve example with both elastic parts.
在上述双弹性件算例中继续运行。

```python
law = {k:v for k,v in seat["contact"].items() if k != "bath_K"}
seat["flange"] = dict(contact=dict(law, mu=.02), friction_fraction=.6)
result = solve(job)
for row in result["contact"]["history"]:
    face = row["resultants"][2]
    print(face["force_N"][2], face["closed_m2"], face["cumulative_slip_work_J"])
```

The barrel extends to the outer radius of the sleeve over its full depth,
including the driven base and thermal bath. The third contact pairs its new
top annulus with the sleeve's rear face. Use the paired P1 contact law,
without bath or interior subdivision. The fraction of slip heat assigned
to the barrel is 0.6 here. Use small motion relative to facet size.
Synthetic axial load on the barrel is −15.279, 0, −15.304 N. The third
ray now encounters barrel material before the sleeve.

背筒全深度扩展至侧套外径，底面随动和热浴一同扩展。第三接触区使用一阶
配对节点连接法兰顶面和侧套后端面，不另设热浴或内部细分，要求位移远小于
面片尺寸。例中滑移热的 60% 归背筒。合成算例闭合面积依次为 192、0、
192 mm²，背筒轴向接触力依次为 −15.279、0、−15.304 N，累计滑功
0.5061 µJ。第三条光线先被背筒遮挡。

### Reflected fields at the two interfaces / 双界面反射场

```python
from os_physics import examples, solve
job = examples.load("lens_seat")
job["refraction"].update(reflections=True, quadratic=True)
for step in solve(job)["optical_history"]:
    ray = step["refraction"]["displaced"][0]
    print([h["reflection"]["unpolarized_fraction"] for h in ray["hits"]],
          ray["transmission"]["unpolarized_fraction"])
```

For each resolved dielectric hit, reflection gives a unit direction and
a power-normalized complex 3×3 map from launch polarization in assembly
axes to the reflected wave at point_m. The front reflection remains
inside the lens and includes entry transmission and any modeled interior
retardance. As in transmission, add common propagation phase separately.
Total internal reflection retains relative phase with positive imaginary
transmitted cosine. No coatings, return tracing or repeated bounces.
The first synthetic step splits incident power into 0.04000277,
0.03840427 and 0.92159297. A plane plate at normal incidence with
index 1.5 in air gives 0.04, 0.0384 and 0.9216 analytically.

在各已解析介质界面返回反射方向及功率归一的三维复矩阵，将装配轴入射偏振
映至交点处反射场。前表面反射仍在镜片内部，已含入射透射及所选应力延迟，
共同传播相位需另计。全反射保留相对相位。不含镀膜、回程追迹和多次反射。
合成首步两处反射及直透份额如上，空气中折射率 1.5 平板正入射解析结果
分别为 4%、3.84% 和 92.16%。

### Direct quadratic conduction and expansion / 直接二阶传热与热膨胀

```python
from os_physics import examples, solve
job = examples.load("lens_gradient")
job["order"] = job["thermal"]["order"] = 2
job["refraction"]["quadratic"] = True
result = solve(job)
print(result["thermal"]["history"], result["thermal"]["peak_K"])
print(result["surfaces"]["front"]["sag_rms_m"])
print(result["refraction"]["displaced"][0]["path"]["temperature"])
```

Synthetic steady lens, 0.23 W in and out, peak at sampled nodes 306.02204 K,
front RMS 3.10309 nm. The bonded mount and front stops use quadratic
elasticity. The thermal load integrates quadratic temperature times affine
strain exactly via cell means and barycentric covariances. Replay
`solve(result["case"])` for the final solid with cell-average stresses.
Quadratic gradient rays consume solved edge temperatures directly. Thermal
order defaults to 1. For moving seats set both orders together.

合成稳态算例输入和排出均为 0.23 W，节点最高温 306.02204 K，前表面均方根
残差 3.10309 nm。粘接镜座和前挡块使用二阶弹性。单元均温和重心坐标协方差
精确传递二次温度对仿射应变的热载荷，复算结构给出单元平均应力。
二阶梯度追迹直接读取求解出的边中点温度。传热默认一阶，摩擦移动座两阶次须一致。

`os_physics.quadratic_heat.solve` accepts straight tetrahedra, constant scalar
conductivity per material and constant volumetric generation (scalar or per cell).
Use fluxes with faces and inward_W_m2, baths with faces, h_W_m2K and bath_K,
or contacts with faces, other and h_W_m2K. By default match coincident but distinct
triangles vertex by vertex. Contact power is positive from faces to other.
For backward Euler supply times_s, uniform initial_K and capacity_J_m3K per
material. History records rates in W, fields are final. Conductances are fixed,
independent of pressure. See tests/test_quadratic_heat.py for two stacked
prisms with a 1 K jump, 1 W transfer and an analytic parabolic temperature.

独立接口采用直边四面体、按材料给定常数标量导热率、均匀或逐单元体热源。
表面热流向内为正，热浴排出为正。默认接触两面节点分离、坐标逐点重合，
正功率从 faces 流向 other，接触换热系数固定，与压力无关。
给定时间序列、均匀初温及逐材料体积热容时采用后向欧拉，逐步记录功率，
返回末态温度场。双棱柱解析测试含 1 K 界面温差、1 W 传热及抛物线温度。

### Heated lens to matched ports / 热镜色散与合束

```python
from os_physics import examples, instrument, solve
import numpy as np
job = examples.load("lens_gradient")
job["refraction"]["dispersion"] = [dict(wavelength_m=650e-9, index=1.49,
    ambient_index=1., dn_per_K=8e-6, coefficient_per_Pa=3e-12)]
r = solve(job)["refraction"]
q = 2**-.5
for line in [r, *r["spectrum"]]:
    s = np.cross(line["directions"][0], [0,0,1])
    s /= np.linalg.norm(s)
    port = instrument.lens_port(line, 0, power_W=1., plane_z_m=.01,
        jones_xyz=[[float(x),0] for x in s])
    reference = dict(port, optical_path_m=.022)
    out = instrument.combine([port, reference], wavelength_m=line["wavelength_m"],
        source="synthetic mode-matched reference", unitary=[[[q,0],[q,0]],[[q,0],[-q,0]]])
    print(port["optical_path_m"], [p["incident_W"] for p in out["ports"]])
```

Supply additional discrete wavelengths in dispersion with explicit glass
and ambient indices, thermal slope and stress coefficient. Each retraces
the same mechanical state with its own refraction and retardance. Use
path_optic and a transmitted displaced ray. The Jones field includes the
two Fresnel transmissions and stress operator. Optical path adds the
ambient legs from launch and to a clear downstream z plane. The example
assumes a reference matched to the outgoing polarization, power, position
and direction at each wavelength. Combine each line separately, then sum
powers for mutually incoherent lines. No interpolation or beam overlap fit.

在主波长外逐行给出折射率、环境折射率、温度斜率和应力系数，共用热力场，
逐波长重算折射与延迟。选有 path_optic 的变形后直透光，复场含两次菲涅耳透射
和应力效应，光程补入发射至入射面、出射至无遮挡下游平面的环境段。合成参考臂
光程 22 mm，逐线匹配偏振、功率、位置和方向。互不相干的谱线分开合束再加功率，
不插值、不拟合模式重叠。

At 532 and 650 nm the first port gives 1.8210 and 1.5888 W. Setting
both orders to 2 and refraction.quadratic to true as above gives
1.8401 and 1.6831 W. The dark output is sensitive to mesh and phase.
合成两谱线首端功率如上。二阶求解改变暗端结果，仍需独立网格收敛验证。

### Upstream return plane / 反射回程与遮挡

```python
from os_physics import examples, solve, instrument
import numpy as np
job = examples.load("lens_gradient")
job["refraction"].update(reflections=True, return_plane_z_m=-.01)
r = solve(job)["refraction"]
s = np.cross(r["directions"][0], [0,0,1])
s /= np.linalg.norm(s)
for i, beam in enumerate(r["displaced"][0]["returns"]):
    print(beam["status"], beam["optical_path_m"], beam["unpolarized_fraction"])
    print(instrument.lens_port(r, 0, return_index=i, power_W=1.,
        jones_xyz=[[float(x),0] for x in s]))
```

Place a plane at or below all launches. Return 0 reflects at entry, return
1 reflects once inside at the front and exits through the back. The latter
retraces the medium including index gradients and stress where enabled.
Fields refer to the original launch. Use only returned paths as upstream
ports. For a barrel or sleeve obstruction, point and power refer to the
first obstruction. Other statuses include opaque glass boundary, critical
reflection and propagation away from the plane. These branches refine
the existing reflection ledger. Never add both. The optional
downstream mirror below permits one external bounce. No detector
aperture or return heating.

回程面在所有发射点或其下方。第零路为入射面反射，第一路在前面内反射一次，
按原介质模型重算回程后由背面出射。合成热镜光程 20.55520 和 34.06308 mm，
非偏振份额 4.00059% 和 3.68577%。只用 returned 路径作上游端口，背筒或
侧套遮挡则记录至首个障碍。回程细分已有反射功率，不重复计能。下文可选外部镜面
允许一次再次入射。未模拟探测孔径或回程吸热。

### Repeated internal reflections / 多次内反与相干回程

Set `refraction.return_orders=3` with the return plane above. The first
thermal gradient ray gives optical paths 20.55520, 34.06308, 50.57298
and 68.65277 mm. Each extra order follows two more internal legs,
including enabled gradient and stress transport. The path member of a
return describes its final internal leg. optical_path_m covers the entire
route. The default is one internal return plus the direct reflection.
Check truncation by increasing the order. Add `refraction.transmission_plane_z_m=.02`
beyond the entire lens to trace the direct beam and up to return_orders
extra downstream branches in `transmissions`. Only transmitted records
reach this plane. Obstructions terminate at first impact. The original
transmission field is the direct interface value, already counted.
Use `instrument.lens_transmissions` with the same arguments as lens_returns
below to combine parallel paths. Both sums truncate the internal series.

For parallel returns on a common mode (e.g. a flat unloaded plate at
normal incidence) call
`instrument.lens_returns(ref, 0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])`.
The Jones phase is relative to the first arrived path in list order.
Separated parallel returns require spatial_modes as in mode_overlap,
one profile per returned path in plane coordinates, excluding the ray
phase. Inspect incident_W, incoherent_W and interference_W. Align
nonparallel rays separately before combining.

设置回程面及 return_orders，逐次追踪玻璃内部往返，默认一次。逐腿处理
折射率梯度、应力及反射偏振。检查各阶状态和累计光程，增加阶数检查截断。
另设 transmission_plane_z_m 在镜片下游，transmissions 逐阶给出直达和往返
透射，遮挡止于首个障碍。原 transmission 为直达面值，不重复相加。
instrument.lens_transmissions 与 lens_returns 同参，按截断阶数叠加。
同点平行回程按复振幅和光程相干叠加，平行错位需为
每条到达路径提供共同平面上的复模式，另计光程相位。方向不同须先对准。
test_coherent_plate 用折射率 1.5 的无载平板，五阶回程与有限几何级数
核对整波和半波条件，正交模式恢复非相干功率。

### External mirror / 透射后的外部返回

For further bounces and finite apertures see [Finite mirror returns / 有限次外部反射](lens_cavity.md).

Add `external_mirror=True` to refraction with both planes. The
transmission plane must lie beyond all solids. Each transmitted order
reflects once at this infinite ideal conductor. Its direction changes
from (x,y,z) to (x,y,−z) and electric field to (−Ex,−Ey,Ez).
Inspect `ref["displaced"][0]["reentries"]` for the first launch.
Each visit records the original transmission_index, reflected launch
and new front-to-back trace. Its hits describe local interface
responses from the mirror. Plane operators and optical_path_m in
upstream and downstream refer to the original launch. Upstream
transmitted paths reach the return plane. Downstream returned paths
stop upon reaching the mirror again. Misses, obstructions and unresolved
paths remain distinct. Do not also count the first transmissions as
outputs.

Use `instrument.lens_reentries(ref, 0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])`
with path_optic for parallel upstream arrivals after the one bounce.
The result excludes the original lens_returns. Supply spatial_modes
in forward then reverse order for separated rays. Check truncation by
varying return_orders on both passes. This does not solve an external
resonator.

在两个平面齐备时启用 external_mirror，透射面须在全部实体下游。
每个透射阶在无限理想导体平面反射一次，由前向背重新求交、折射和
追踪内部多程。逐路查看 reentries，区分未命中、遮挡和未决。
hits 以镜面为起点，upstream 和 downstream 的场算子与光程以原始
发射为起点。上游透射到达原回程面，下游反射到达镜面即停。首程透射
是中间量，不能重复计功率。lens_reentries 只叠加外部一次返回的
平行到达光，不含原始镜片反射。reentry_indices 为正反两程阶数对。
合成 test_plate_series 对照二阶截断的九路几何级数及剩余功率，
test_walkoff 核对斜入射横移和脱靶。该模型未求解外腔共振。

### Quadratic moving seats / 二阶移动镜座

```python
from os_physics import examples, solve
job = examples.load("lens_seat")
job["order"] = job["thermal"]["order"] = 2
job["refraction"]["quadratic"] = True
job["seat"]["moves_m"][2][0] = 5e-6
r = solve(job)
for h, optical in zip(r["contact"]["history"], r["optical_history"]):
    face = h["resultants"][0]
    print(face["closed_m2"], face["slip_work_J"], sum(h["heat_out_W"]),
          h["imbalance_J"], optical["refraction"]["displaced"][0]["path"]["temperature"])
```

The synthetic curved glass receives 0.23 W. Rear contact transfers 0.18298,
0.07811 and 0.15063 W. The open middle step still conducts through the film.
At reclosure with 5 µm lateral travel, the endpoint law gives 2.54996 µJ
of slip work and deposits 60% in the glass. Each ray reads the corresponding
step's solved mid-edge temperatures and displacements. Set both orders and
enable quadratic for gradient rays also when adding the barrel and sleeve.
Their opaque silhouettes still use flat facets through moved corner nodes.
This example checks coupling and energy accounting. It does not establish
peak temperature accuracy or resolve slip before reclosure.

合成镜片输入 0.23 W，背座逐步带走 0.18298、0.07811、0.15063 W。
中步完全脱开，气隙仍传热。末步横移 5 µm 并重新接触，按步末定律计算
滑功 2.54996 µJ，60% 回到玻璃。梯度光线逐步取已求解的边中点温度和位移。
弹性镜筒、侧套及其法兰同样可设二阶，遮挡轮廓仍用角点变形后的平面片。
本例验证耦合与热账，未验证峰温精度或解析再接触前的滑移。

For a general `surface_contact` case, use `structure.order=2`. Supply thermal
times_s from zero, scalar or per-vertex initial_K (midpoints start at the
endpoint average), reference_K, per-material conductivity_W_mK and
capacity_J_m3K. Optional generation_W_m3 and fluxes follow quadratic_heat,
baths use faces, conductance_W_m2K and temperature_K. See
[test_quadratic_contact](../tests/test_quadratic_contact.py) for matching
deformable bodies. Use prescribed_m for constrained vertices, with linear
interpolation to constrained edges. The backward Euler solve uses consistent
capacity. Output capacity_J_K contains signed row sums for energy accounting.
Initial values, capacity, friction_nodal_W and foundation_loads_N list vertices
then mid_edges. Step temperatures have separate mid_temperature_K.

一般 surface_contact 设置 structure.order=2。瞬态时钟从零开始，初温可为
标量或逐顶点给出，边中点初温取两端均值。按材料给常数导热率与体积热容，
另给参考温度。体热源与面热流沿用 quadratic_heat，外部热浴同一次元。
约束边中点位移由端点线性插值。后向欧拉用一致热容矩阵，capacity_J_K
为有符号行和，仅供热账。初温、热容、摩擦热和导向力先列顶点再列边中点，
逐步温度的中点另列。

Both traces use six points per triangle with degree-four integration on
each of 4**interior_level subdivisions (default level zero). Pressure,
Coulomb friction, gap film and contact flux share samples. Signed shape
functions distribute each side's heat separately. Reported closed area
is sampled, without front clipping. Thermal loads integrate P2 temperature
against affine strain. Stress is cell averaged. Small motions and fixed
material pairing only. No remapping, rail, ties, cavity or coolant.

两面共用每个子三角形六点四次求积，默认不细分，可用 interior_level 每级
四分。压力、库仑摩擦、间隙膜与热交换共点，两侧热源分别用有符号形函数
分配。接触面积由采样估计，不裁切接触前沿。热载荷积分二次温度与仿射应变
乘积，应力按单元平均。限小位移和固定材料配对，不支持重映射、导轨、拉杆、
辐射腔、冷却流路。

### Restart a P2 seat / 二阶镜座续算

For the quadratic moving example above use the resolved surface_contact
case from `solve(job)["case"]`. Call `field_store.stream(folder, case,
source="lens", revision="local", stop=1)`, then replace stop with
`resume=True`. Replay the whole history with `replay_from=0` instead.
Read mid_temperature and mid_displacement on each step in mid_edges order.
`field_store.audit(folder, start=1)` integrates endpoint temperature changes
with tetrahedral weights −1/20 per vertex and 1/5 per edge midpoint.

取已解析的接触输入，首步后中断，保持同一网格、载荷序列和版本续算，
保留温度与位移中点、摩擦锚点及累计滑功。可从零回放逐步比对。
区间热账用两端温差按顶点 −1/20、边中点 1/5 积分。此入口仅续算接触，
光学历史仍由镜片入口整程求出。见 test_quadratic_contact 的 test_stream_lens。

### Independent seat meshes / 接座两面独立剖分

Set nonmatching=true on a P2 surface_contact patch with outward wound
faces and other on the same plane. Give overlap_m2 for partial coverage.
Each clipped triangle uses the degree-four rule on both quadratic traces.
The overlap node lists now include midside indices following all vertices
in global numbering. Check transfer.balance_N and balance_Nm. Pairing
is fixed in reference coordinates throughout the run and replay.

二阶接触可在同一平面用不同网格。两侧三角形按外法向排序，部分覆盖须给
交叠面积。在交叠子三角形用四次求积，两侧各自插值至同一位置。
反力核算包含边中点，编号续在全部顶点之后。test_split_partner 一面对两面，
均压 4 Pa、面积 0.5 m²，合力 2 N，原点力矩为 (2/3,−2/3,0) N·m。
配对固定于参考面，未做步间重新剖分。

### Independent rear rings / 背筒独立分圈

In the P2 moving seat set the rear curvature to zero and add
`radial_bands=2` to `seat.barrel`. Keep the polygon sectors, clear
aperture and rim fixed. The barrel builds its own radial rows and
triangles. Check `contact.overlap["0"].area_m2` and the resolved faces
on both sides. Without a flange. Use a flat rear band or the faceted option below. Fixed
material pairing throughout the solve.

二阶移动座背面曲率设零，给 seat.barrel 增加 radial_bands=2。
背筒独立划分径向网格，保留扇区、通光口径和外缘。无外伸法兰，平背或以下分片背面，
步间配对固定。test_independent_barrel 以玻璃 12 片、背筒 24 片核对
多边形环面积、逐步热账与透射路径。

With radial_bands set, add `sector_splits=2` for two barrel divisions
per glass sector, or give a positive integer per sector starting at +x
toward +y. These divide straight polygon edges and keep every corner,
so refining the seat preserves the common footprint. Use remesh_from
below to carry state across different counts.

指定径向圈数后，加 sector_splits=2 可将每扇区背筒周向二分。
也可从 +x 朝 +y 逐区给正整数。沿弦细分，保留多边形角点和接触面积。
test_barrel_sectors 用 [3,1,1,1,1,2] 在接缝两侧局部加密，玻璃 12 片、
背筒 18 片，换网格后核对分体显热、热账和透射。

For a curved rear give both radial_bands and sector_splits. Each
band-sector has a separate plane and normal. On curved backs radial_bands
subdivides **each** glass seat band. On flat backs it divides the entire seat.
Sum areas and reactions over all rear patches (sector zero first,
then any sleeve, then remaining sectors, inner band to outer band). P1 and P2 barrel sources
use `thermal.sources.foil = {"patch":"barrel_base","power_W":0.1,
"source":"synthetic"}` or patch `barrel_contact` on the barrel side
of the glass interface. Power is uniform per true facet area.
Keep the same pairing within a run. Across runs, remesh_from accepts
changes to barrel subdivisions with the same glass facets and ordered
contact laws. Each facet transfers its own friction history. Changes to
glass curvature or corner placement change the domain and are excluded.

曲面背座同时给 radial_bands 和 sector_splits，前者指定每圈玻璃接触带的
背筒径向分格数，平背仍为总径向格数。由内圈至外圈顺序编号。
每扇区独立计算平面和法向，首扇区后为可选侧套，再接其余扇区。
合计各背座分片面积和反力。背筒底面或接触面均可按实际面积均布
热源，适用一阶和二阶。test_curved_heater 合成六扇区 12 对 18 片，
玻璃 0.23 W 加背筒 0.1 W，另计摩擦热。换网格时保留玻璃分片、位置和配对律。
test_remesh_curved_bands 用双圈六扇区，背筒从 24 片改为 56 片，
按梯形面积、分体显热、逐片累计滑功和接续时钟复核。

### Remesh between P2 steps / 步间重网格

Use `r = quadratic_remesh.transfer(old["case"], old["contact"], new["case"])`
on two resolved lens results and `solve(r["case"])` for the continued
surface_contact fields. Supply only the next loads on a new local
clock starting at zero. Add previous_end_s to recover global seconds.
Keep the same domains, one material ID per separate solid and ordered
planar patch laws. Interpolate P2 at vertices and edge midpoints, then
shift each material uniformly to preserve integrated sensible heat.
Inspect materials for correction_K and Joules. Equal-area transport
averages friction anchors and carries cumulative work. The next step
re-equilibrates. Inspect contact_transfer for moment changes. Small
meshes only. No local energy or peak preservation guarantee.

两次独立镜座计算取旧结果和新算例，按上式重启接触求解。新案仅给后续载荷，
时间从零计。保持各实体域、独立材料编号和有序平面接触定律。二阶插值后
按体均匀校正显热，检查校正温度及热量。等面积搬移摩擦锚点并保留累计功，
再平衡前检查力矩变化。限小网格，不保证局部能量或峰温。未自动重跑光路。

### Retrace a rebuilt seat / 换网格后重追迹

For the planar P2 seat above, use the previous lens result directly.
Set both orders to 2 and enable refraction.quadratic. Supply absolute
support positions on the next local clock. A cold solve of the next
mesh is unnecessary.

```python
old = solve(job)
job["seat"]["barrel"]["radial_bands"] = 2
job["thermal"]["times_s"] = [0, 1]
job["seat"]["moves_m"] = [[8e-6, 0, 1e-6]]
continued = solve(dict(job, remesh_from=old))
print(continued["remesh"]["materials"])
for row in continued["optical_history"]:
    print(row["elapsed_s"], row["refraction"]["displaced"][0])
```

The transfer above replaces initial temperatures and supplies friction
history before the first new solve. Keep the same material domains and
patch laws. Inspect each new time_s (local) and elapsed_s (cumulative).
Use continued as the next remesh_from. The returned case alone replays
contact on its local clock.

双二阶平背镜座可直接传上次镜片结果。保持各实体域及接触定律，给定
下一段局部时钟、绝对支座位置和光学参数。先搬移温度与摩擦历史，再求解
新段各步的接触、面形和已请求的应力光学与折射。无需先冷启动新网格。
检查 remesh.materials 的分体显热与温度修正。光学历史保留本段 time_s
及跨段累计 elapsed_s。传入完整续算结果可继续换网格。

### Switch P2 heat loads / 二阶热分段变载

Pass `times_s=[0,1,3,4], loads=[{}, {"generation_W_m3":2}, {"baths":[] }]`
to transient quadratic_heat.solve, stream or journal. Each interval replaces
the named lists (fluxes, baths, contacts) or volume generation on the original
case, without carrying overrides forward. Storage stays on the same mesh.
Top-level input_W is the final rate. Use history for interval rates and
stream for interval joules. Replay both clock and load iterators from the
start on journal resume. Accepted steps survive a later invalid load.

每段按原始工况替换指定项，空表可撤掉换热，下一段未指定则恢复原值。
网格及热容固定。顶层输入功率取末段，逐段功率看 history，能量看 stream。
断点重启从头重放时钟和载荷，已发布段逐项核对，后续输入错误保留前面成果。
合成双棱柱先输入 1 W 一秒，再断开接触施加 4 W/m² 两秒，最后换冷浴，
三段外加热量为 1、4、0 J。见 tests/test_quadratic_heat.py。

### Temperature-dependent P2 conduction / 二阶温变张量

For quadratic_heat or a lens_gradient thermal input with both orders set
to 2, try the following material in place of the constant conductivity.

```python
thermal.update(conductivity_W_mK=[[[1.4,.1,0],[.1,1.6,0],[0,0,1.5]]],
               conductivity_law=dict(reference_K=[300], range_K=[[280,380]],
                                     slope_W_mK2=[[[.01,0,0],[0,.01,0],[0,0,.005]]]))
```

Use one scalar or symmetric tensor per material in mesh axes. Positive
definiteness is checked at both limits. P2 gradient products are quadratic,
so pairing their nodal interpolant with temperature through the consistent
mass integrates the affine correction exactly on straight tetrahedra.
Newton starts from the constant-conductivity solve each step. Inspect
newton_iterations and last_update_K. The validity check covers final
nodes and midpoints only. Check interior extrema and refinement separately.

双二阶镜片或直接二阶热输入均可用上例。按材料给网格轴下的标量或对称张量，
两端正定，热容仍为常量。形函数梯度乘积为二次式，与温度用一致质量矩阵
精确积分。每步从常导热解开始，牛顿迭代最多 30 次，末次最大修正不超过
1e−10 K。有效范围仅核对收敛后的顶点和边中点，另查单元内极值。
合成双棱柱以 T=303−z K、轴向热导率 2+0.5(T−300)、体热源 −0.5 W/m³
核对全节点解，另将张量和瞬态几何共同旋转比较。

### P2 enthalpy / 二阶焓法

For transient quadratic_heat.solve, stream or journal, pass capacity_J_m3K
at the material references and optionally
`capacity_law=dict(reference_K=[299,300], slope_J_m3K2=[.5,.25], range_K=[[298,320]]*2)`.
Storage uses the enthalpy difference over each interval. Exact degree-six
shape products integrate the residual and Newton tangent on affine cells.
Check nodal ranges and refine for interior extrema. Contacts may switch at
interval boundaries. See test_affine_capacity for the two-material heat ledger.

二阶瞬态可同时给温变热容与热导。按各材料参考温度给体积热容，范围内须为正。
按步积分焓差，与接触传热同解。只核对顶点和边中点的有效范围。
合成双棱柱单步从 300 K 起，热容 2、3 J/(m³ K)，体热源分别 6、6.5 W/m³，
用上述热容斜率，一秒后均为 302 K。分步时中间温度可不同，须另计接触换热。

### P2 property tables / 二阶分段物性

Use one table per material for either law in quadratic_heat.solve, stream,
journal or a lens with both orders set to 2. For one material try

```python
thermal.update(conductivity_W_mK=[1.5], capacity_J_m3K=[2e6],
    conductivity_law=dict(tables=[dict(temperature_K=[280,310,350],
                                       conductivity_W_mK=[1.4,1.5,1.3])]),
    capacity_law=dict(tables=[dict(temperature_K=[280,300,350],
                                   capacity_J_m3K=[1.8e6,2e6,2.5e6])],
                      quadrature_order=5))
```

Tables give absolute values with linear interpolation. Conductivity may
use symmetric positive definite tensors. The separate constant inputs for
each tabulated law are Newton predictors. Choose representative values.
Each integration point uses the exact piecewise enthalpy difference,
even on cooling across multiple intervals. For spatial integration compare
quadrature_order (default 4 per axis, 64 points per cell) and refine the
mesh where a knot crosses a cell. Within one segment the rule integrates
degree-six polynomials exactly. Trials use constant extension outside the
table. Accepted fields are checked on the entire tetrahedron using the
quadratic Bernstein hull and stationary values including faces and edges
in floating point. This check applies to each table at the end of the
step and to capacity at initialization.

每种物性独立选择按材料分表，给出递增的绝对温度与对应物性值，线性插值。
热导可填正定对称张量。另给常数用于牛顿初猜。每个积分点按分段梯形面积
求焓差，支持反向跨段。单元内跨段时空间积分有误差，需要提高积分阶数
并加密网格。试探迭代越界暂用端值，接受解前用二次式控制系数及各维
驻值核查温度范围，热容表还查初值。合成双棱柱试验 test_tabulated_cycle
按 12.5 和 11 W/m³ 加热一秒，越过 301 K 折点，同达 303 K，
反向等量抽热后回到 300 K。

### Nonmatching P2 heat contacts / 异网格二阶热接触

In quadratic_heat.solve, stream or journal, use outward wound faces with
separate global vertex IDs on opposite planar boundaries, for example
`contacts=[dict(faces=[[3,4,5]], other=[[6,12,7],[6,8,12]], nonmatching=True, h_W_m2K=2)]`.
Full coverage is required by default. For partial contact specify the
expected positive overlap_m2 on this entry. Plane tolerance tolerance_m
defaults to 1e-10 m. Each clipped triangle integrates the two quadratic
temperature traces and their products by the consistent face mass matrix.
Heat flows only on the overlap. Check contact_W and contact_coverage
in solve history or journal rows by zero-based contact index (string
key for coverage). Loads can replace the contact list at interval
boundaries. This fixed-area law excludes pressure and in-step motion.

两侧按外法向绕序，分离节点，共面异剖分。默认须全部覆盖，部分接触须给
预期交叠面积。按裁剪后三角片的二次形函数积分，仅交叠区参与换热。
逐段可换整组接触，核对功率、平面偏差、两面未覆盖面积与逐片覆盖率。
未计压力和步内移动。test_nonmatching_heat 用双棱柱一面对两面，
完整覆盖 0.5 m² 时传热 1 W，平移半条底边后为 0.125 m²，
核对接收侧储热，再联用分段物性核对续算全场。

### Heat the seat from a grid port / 网格端口照射镜座

For a heated contact seat with an elastic barrel, add a named source.
Use a stage from instrument.grid_cascade or supply the same three
fields. Launch toward +z from the grid's lower left in the lens frame.

```python
stage = dict(source="synthetic", pitch_m=[.005,.0002], pixel_W=[[[.4,.2]]])
beam = dict(stage=stage, port=0, frame="cell", origin_m=[.0105,.0009,-.01],
            targets=dict(barrel_base=.75), max_hits=2)
job["thermal"]["sources"] = dict(beam=dict(solid_stop=beam))
first = solve(job)
print(first["case"]["metadata"]["solid_stops"]["beam"])
beam["geometry"] = "previous"
second = solve(dict(job, remesh_from=first))
```

Choose the opaque patches explicitly. Each target value is the absorbed
fraction, with specular reflection of the remainder. Omitted faces are
invisible, including glass. Use disjoint targets. Inspect faces, patches,
paths, absorbed_W, escaped_W and unresolved_W separately. Only absorbed
watts enter the thermal solve, distributed uniformly on each hit reference
triangle. Friction and other sources add separately. Refine samples per
pixel axis and the mesh. The initial geometry defaults to reference.
For P2 continuation on the same mesh, previous uses the last displaced
vertices. All powers hold throughout the new run. Use one interval per run
to update at every step. Mid-edge motion and in-step changes are excluded
from interception. The optical detector still uses the newly solved figure.

在带背筒的热接触座上可直接接收网格功率。按镜片坐标系从左下角沿 +z 发射。
显式给出不重叠的不透明目标及吸收率，余量镜面反射，未列面不参与遮挡。
查看逐面吸热、逸出与反射截断未决量，只有吸热按命中三角片参考面积均布。
摩擦热和其他热源单列。默认用参考几何，二阶同网格续算可按前次末态顶点
重新追迹。每次求解内保持功率，逐步更新可每次只算一段。未计拦截面的
边中点变形与步内移动。按 samples 和网格检查收敛。

test_barrel_interception 合成双圈六扇区入射 0.6 W，背筒吸热 0.3 W、
逸出 0.3 W。首秒前表面残余面形 RMS 从无光时 0.572 nm 变为
0.414 nm。续算交点高度改变约 0.648 µm，按底面平移独立核对。
