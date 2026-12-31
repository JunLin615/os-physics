# Recovering steady fields and probes / 稳态场和探针续算

Use [the two-sided fixture](relay130.md) to create base.json and dual.json
outside the checkout. Keep a trusted single-writer directory. Set
OPENBLAS_NUM_THREADS=1. Each invocation below adds two iterations.
仓外按上组说明生成输入，单线程、专用可信目录。每次调用增加两轮。
这里的历史是定点迭代序列，不能当作物理升温时间序列。

~~~sh
python - <<'PY'
import json
j=json.load(open('dual.json'))
j.update(iterations=2,history_limit=1)
json.dump(j,open('two.json','w'))
PY
python -m os_physics.thermal_relay two.json --field-cache keep --revision v1 --block-rows 1 --source-rows 1 --receiver-rows 1 --solution-rows 64 > first.json
python -m os_physics.thermal_relay two.json --field-cache keep --revision v1 --block-rows 1 --source-rows 1 --receiver-rows 1 --solution-rows 64 --resume first.json > next.json
python - <<'PY'
import json
from os_physics import relay_archive, relay_blocks
r=json.load(open('next.json'))
for step in relay_archive.history('keep',r['history_key']):
    s=step['sheets'][0]
    print(step['completed'],step['converged'],s['absorbed_W'],s['thermal_mapping_error_W'])
    print(step['detector']['samples'][0]['reading_rad'])
    print(relay_blocks.load('keep',s['receiver_keys'][0],5)[0,:,4])
    print(max(max(b) for b in relay_archive.blocks('keep',s['solution_key'],'thermal','temperature_K')))
full=relay_archive.solution('keep',r['sheets'][0]['solution_key'])
print(full['solid']['displacement_m'][0])
PY
~~~

In thermal_relay.solve_cached, field_cache.solution_rows sets the maximum
list length before splitting along the first axis. The inline solution
keeps selection and the vertex error for rigid registration and readout.
Use solution_key for the complete heated_facets result. blocks reads one
named list in order. history returns fixed-point sweeps newest first even
when history_limit trims the inline report. Check converged before using
any detector result. Keep all files. The cold and loaded solve each use the
actual input model as cache identity. Probe strips also bind geometry,
coverage inputs, hot solution, wavelength and incident watts. Restart
verifies archived fields and planes, including old sweeps. Changing the
detector invalidates a checkpoint. Change revision for any dependency,
build or environment change. A killed process can repeat from the last
saved checkpoint or the original input and reuse completed solves and
probe strips. An interrupted sparse solve itself must run again.

solution_rows 控制场数组首维分块大小。内嵌结果只保留选面和顶点误差；
solution_key 取完整解，blocks 按序读取指定列表。history 从新到旧读回
各轮，包括超过 history_limit 的部分。须先检查收敛。冷热求解分别按输入
模型缓存，探针条带另绑定几何、遮挡条件、热解、波长和入射功率。续算核验
旧轮场和光面摘要，变更测区拒绝重启。保留全部文件，依赖或环境变化须改
revision。进程中断可从上一份检查点或原输入重跑，复用完整热解和已完成
探针条带。未完成的稀疏求解须重新计算。

## Cost check / 开销复算

~~~sh
cat > bench131.py <<'PY'
import json,resource,sys,time
from os_physics import thermal_relay
j=json.load(open("base.json"))
s=j["sheets"][0]
s["directional_masks"]=dict(front=s.pop("masks"))
s["station"]["thermal_rounds"]=1
s["rear_depth_m"]=.02
j["detector"]=dict(near=1,far=0,origin_m=[.04,.0002,.0031],direction=[-1,0,0],
                   axes=[[0,1,0],[0,0,1]],baseline_m=.024)
j.update(iterations=3,history_limit=1)
opts=dict(root=sys.argv[1],revision="r1",source_rows=1,block_rows=1,receiver_rows=1)
if sys.argv[1]!="inline":
    opts["solution_rows"]=64
t=time.perf_counter()
r=thermal_relay.solve_cached(**j,field_cache=opts)
print(len(json.dumps(r)),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,time.perf_counter()-t,r["detector"]["samples"][0]["reading_rad"],[(s["absorbed_W"],s["thermal_mapping_error_W"]) for s in r["sheets"]])
PY
python bench131.py inline
python bench131.py archived
python bench131.py archived
~~~

Three unfinished sweeps of the synthetic dual-skin setup. Separate Linux
processes using Mech a482689, Render 384662c and Photonics c4edc05.

| mode / 模式 | JSON bytes | peak RSS KiB | solve + JSON seconds |
| --- | ---: | ---: | ---: |
| inline / 原输出 | 298880 | 109956 | 2.90 |
| archived / 首次归档 | 57496 | 109884 | 4.30 |
| same archive / 复用 | 57496 | 103912 | 1.20 |

All three gave 1.83050874 and 0.08509334 mW, absolute mapping errors
below 3e-17 W and detector readings (0.0951354, 1.6673833) µrad.
Cold RSS was essentially unchanged. Geometry, selections and an active
sparse solve remain resident. Archive space grows with distinct fields.
Single runs include variable costs and give no general speed guarantee.

三轮合成试算尚未收敛，三次功率与测区读数一致，见上。首次运行峰值基本
持平，几何、选面和当前稀疏求解仍驻留。不同场持续占用磁盘。单次计时
不能代表一般性能。双面仍沿用薄片光学近似，未计体内传播和折射。
