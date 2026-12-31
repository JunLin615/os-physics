# Two-way relay on disk / 磁盘上的双向热光传播

Install OS Physics and the optional moving-pupil dependencies in the
[guide](../README.md#move-the-pupil-with-the-solid--光面随热态刚体运动).
Use a fresh trusted directory with a single writer. With the repository
path in `repo`, run outside the checkout.

按首页移动光面一节安装各引擎，设置 repo 为源码绝对路径。在仓外新目录运行，
一个缓存只用一个写入进程。以下把小算例转成源块。大源可直接提供分块迭代器。

~~~sh
python "$repo/benchmarks/relay_mask.py" > job.json
python - <<'PY'
import json, numpy as np
from os_physics import relay_blocks
j = json.load(open("job.json"))
s = j["sheets"][0]
s["directional_masks"] = dict(front=s.pop("masks"))
json.dump(j,open("direction.json","w"))
for d in j["drives"]:
    p = d["plane"]
    ex,ey = [np.array(p.pop(k)) for k in ("ex","ey")]
    x = np.stack([ex,ey],axis=-2)
    chunks = (a[...,0]+1j*a[...,1] for a in np.split(x,len(x)))
    p["rows_key"] = relay_blocks.store("dirpath",list(x.shape[:2]),chunks)
json.dump(j,open("blocks.json","w"))
j["iterations"] = 2
json.dump(j,open("first.json","w"))
PY
python -m os_physics.thermal_relay first.json --field-cache dirpath --revision v1 --source-rows 1 --block-rows 1 > pause.json
python -m os_physics.thermal_relay blocks.json --field-cache dirpath --revision v1 --source-rows 1 --block-rows 1 --resume pause.json > restart.json
python -m os_physics.thermal_relay direction.json > direct.json
python "$repo/benchmarks/relay_memory.py" 0
python "$repo/benchmarks/relay_memory.py" 4
~~~

Set `field_cache=dict(root="dirpath",revision="v1",source_rows=1,block_rows=1)`
in `thermal_relay.solve_cached`. Use normal_flux and omit launch and tile
budgets. Inline ex,ey remain supported. To avoid full source JSON, replace
both with rows_key from store. Supply ordered complex blocks shaped
(rows,width,2), Ex then Ey in units of field_unit_v_m. Keep original
wavelength, pitches and frame with the drive. Every strip starts at its
first pixel centre along v. Sum complex strip fields before computing
branch power, then sum phased drives before computing launch power.

Inspect a sheet's outgoing field with
`relay_blocks.load("dirpath",sheet["reverse"]["rows_key"])[0]` for row 0,
Ex,Ey in V/m, in the sheet chart before reversing the propagation normal.
The same applies to forward. Nonconverged checkpoints refer to incoming
planes by digest. With components=4 the two extra channels are Hx,Hy times
signed vacuum impedance, positive for forward and negative for reverse.
A null reference is an unilluminated boundary. Keep the entire directory
for resume. The cache hashes file contents, geometry, direction, drives,
source strip height, revision and propagation code. Bump revision for
other implementation or environment changes. Checkpoints are between
sweeps. Changing source_rows changes summation order and requires a new run.

输入可保留 ex、ey 或改成 rows_key。每块形状为行数、宽、2，复数 Ex、Ey
的标度沿用 field_unit_v_m。按源行平移首像素中心，按接收行累加复振幅，
相干合成后才算功率。正反出射场均可按摘要读回，单位 V/m。未收敛时保存
轮间入射场摘要，四分量后两项是带方向符号的真空阻抗乘以 Hx、Hy。
空引用表示暗边界。重启保留整个目录，缓存核对文件、几何、方向、源、
源块高度、版本和传播代码。改变其他实现或环境时自行换版本。不可混用
旧 launch 或 tile_budget。改变源块行数须重新计算。

For one synthetic 128×128 source with 3×3 subcells and a 2×2 receiver,
separate Linux processes measured peak RSS of 85,704 KiB direct and
65,264 KiB with four source rows. Both delivered 0.1235275081 mW.
This measures one hop only. Mapped pages can count toward RSS. Scalar
heat maps, thermal probes, phase, geometry, solutions and JSON histories
remain in memory. Use history_limit to bound retained sweeps. Budget
disk for distinct fields and read time for full integrity checks.

合成单跳实测整场、四行源块的进程峰值分别为 85,704、65,264 KiB，
功率均为 0.1235275081 mW。内存映射页面也可能计入驻留集。此结果仅限
该次传播。标量热流、热探针、相位、几何、热解和 JSON 历史仍占内存，
可设 history_limit 限制轮数。需预留各个不同场的磁盘和全文校验时间。

After resuming the two-sweep directional example, both it and the direct
calculation converged in 14 sweeps, absorbing 1.830981 and 0.094145 mW.
The absolute heat mapping discrepancies were below 5e-17 W.
两轮后重启的分向示例与整场直算都在第 14 轮收敛，吸收分别为
1.830981、0.094145 mW，热映射差绝对值均小于 5e-17 W。
