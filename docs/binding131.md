# Keep boundary identity after a rebuild / 重建后核对边界身份

After installing with `uv pip install .`, run outside the checkout.
This synthetic example splits the hot mount into two new groups. The
independent target uses the other diagonal. One trial omits half the seat.
非编辑安装后在仓外运行。安装面拆为两个新标签，独立目标用另一条对角线。
第二种方案故意漏掉半面。

~~~sh
python - <<'PY'
from os_physics import examples
import json
job = examples.load("mesh_contact")
m = job["mount"]["bodies"]["hot"]["mesh"]
a,b = m["faces"].pop("mount")
m["faces"].update(first=[a], second=[b])
p,q,r,s = [0,0,0], [0,0,.01], [0,.01,.01], [0,.01,0]
m["bind_boundaries"] = dict(mount=dict(groups=["first","second"], region="pad",
                                       footprint_m=[[p,q,s],[q,r,s]]))
key = "mount/bodies/hot/mesh/bind_boundaries/mount/groups"
batch = dict(base=job, designs=dict(full={}, partial={key:["first"]}),
             scenarios=dict(on={}), metrics=dict(T=dict(
                 path="fields/response/steps/*/temperature_K/*",
                 unit="K", reduce="max", goal="min")))
with open("binding.json","x") as f:
    json.dump(batch,f)
PY
os-physics --analysis frontier binding.json --fields frontier,designs/partial/cases/on
~~~

Set mesh.bind_boundaries on native SI or MSH inputs read by
mesh_project.read_mesh. Supply each physical name with a nonempty
list of original groups, one adjacent input cell region and independent
outward planar triangles in metres in the registered mesh frame before
follower motion. Each original tag can be used once. Unlisted tags
remain unchanged and cannot be shadowed. Original expected checks run
first. Use tolerance_m for coplanarity and coverage_tolerance for
uncovered fractions on both sides (defaults 1e-10). Inspect boundary_audit
on the grid, in mount.case.metadata.bodies[name] or, for followers,
mount.boundary_audit[name]. Only declared patches are checked. Obtain
the footprint from design data independently of the rebuilt tags.
This does not remap dynamic states or prove curved surface identity.

原生 SI 和 MSH 均可在网格输入的 bind_boundaries 下按物理面名给出原标签列表、
相邻输入体区名、独立设计提供的外向平面三角形（随动前已配准坐标，米）。
每个原标签只能使用一次，未列标签保持原名，不可覆盖。原 expected 检查先执行。
共面公差 tolerance_m 和双向未覆盖比例容限 coverage_tolerance 默认均为 1e-10。
核查网格或装配各体的 boundary_audit。只查声明的面，不能从待检标签本身
推导目标。未做动态状态重映射或曲面认证。
