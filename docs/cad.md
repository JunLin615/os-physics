# STEP to thermoelastic fields / STEP 到热弹性场

Install Physics and optional Gmsh (tested with 5.0.0 and system libGLU).
Use a trusted single solid. For the public [sleeve](https://github.com/JunLin615/os-mech/blob/4aaa65afc94c96e04954efefe855059d5789a540/examples/sleeve.json)
export once with OS Mech at that commit in its environment. Only the
STEP file crosses into Physics. Run in fresh output paths.

安装 Physics 及可选 Gmsh，测试环境有系统 libGLU。限可信单实体。
公开阶梯套筒在上述版本 Mech 环境中导出一次。仅 STEP 传入 Physics。
在新路径运行以下命令。

~~~sh
os-mech run ../os-mech/examples/sleeve.json --step sleeve.step
# Physics environment
python -m pip install . gmsh
python -m os_physics.cad sleeve.step > catalog.json
python -m os_physics.cad sleeve.step docs/sleeve.json > solved.json
~~~

For another part inspect with cad.prepare(path). Copy selected face
objects into geometry.groups by role as in [the job](sleeve.json).
Call cad.solve(path, **job) or cad.prepare(path, **job["geometry"]) for
a mesh compatible with gmsh.read and import_solid. Only meshing requires
Gmsh. Use one process per session. Replay solved["case"] with os_physics.solve.
The importer requests mm, matching surface type, area, bounding box
and area center in the STEP frame before placement. Each must identify
one unused face within absolute tolerances. Never bind by index.
These checks cannot prove topology equivalence. Review changed files
and use geometry.expected for additional registered mesh checks
including oriented area. Check case.metadata.cad for file hash,
CAD and mesh volumes, face assignments, discrete patch areas and counts.

新零件先用 cad.prepare(path) 枚举面，按用途把面对象复制到各组。
导入统一为毫米，在定位前按类型、面积、包围盒和面积形心唯一匹配，
超出绝对容差、歧义或重复均拒绝。不要依赖编号。不能证明拓扑等价，
文件变动须复核。可用 geometry.expected 加验定位后的有向面积等。
审计保存文件摘要、两种体积、标签、网格面面积和规模。剖分独占一个
进程，导出 case 可脱离 Gmsh 用 os_physics.solve 复算。

Group power is distributed over its discrete area. Pressure acts inward
on outward triangles, vector tractions and fixed axes use the target frame.
Use geometry.placement with local_frame, row axes and origin_m. Returned
surfaces use SI in that frame. Each history row reconstructs the physical
surface as (points_m + residual_m) @ rotation.T + translation_m.
Use this once or use points_m + displacement_m. Relative pose uses
the datum group. This returns a faceted surface, without rewriting the STEP.

按离散面积均布总功率。正压向内，牵引向量及固定轴按目标系。
定位用行轴及米制原点。返回米制曲面按上述位姿和残差重建一次，
或直接加总位移。相对位姿相对 datum。不回写 CAD 曲面。

Synthetic steady example with size_mm 3, seat heating 2 W and outer
convection gives 522 nodes, 1443 tetrahedra, 3931.78 mm³ versus Mech
3934.84 mm³, peak 300.179 K and seat residual RMS 12.98 nm. Changing
seat radius from 11.5 to 11.7 mm rejects the old binding. P1 geometry
and stress need refinement. No measurements or contact in this job.

合成稳态内壁加热 2 W、外壁对流。522 点、1443 单元，离散体积
3931.78 mm³，Mech 为 3934.84 mm³。峰温 300.179 K，内壁残差
RMS 12.98 nm。座半径由 11.5 改为 11.7 mm 后拒绝旧绑定。
线性几何与应力仍需加密，无接触和实测。
