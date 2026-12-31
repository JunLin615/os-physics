# Strip-wise heat and independent detector / 分块回热与独立测区

Use the [disk relay setup](relay129.md) including the optional Mech,
Render, Photonics and Shapely engines. Run outside the checkout with
OPENBLAS_NUM_THREADS=1, repo set to its path, and a new trusted cache.

按[分块传播](relay129.md)安装各引擎。仓外执行，repo 指向仓库，单线程、
可信空缓存且单写入进程。合成固定束只读两个被动测区，无需 Optics。

~~~sh
python "$repo/benchmarks/relay_mask.py" > base.json
python - <<'PY'
import json
j=json.load(open("base.json"))
s=j["sheets"][0]
s["directional_masks"]=dict(front=s.pop("masks"))
s["station"]["thermal_rounds"]=1
s["rear_depth_m"]=.02
j["detector"]=dict(near=1,far=0,origin_m=[.04,.0002,.0031],direction=[-1,0,0],
                   axes=[[0,1,0],[0,0,1]],baseline_m=.024)
json.dump(j,open("dual.json","w"))
PY
python -m os_physics.thermal_relay dual.json --field-cache dual --revision r1 --source-rows 1 --block-rows 1 --receiver-rows 1 > dual.out
python - <<'PY'
import json
from os_physics import relay_blocks
j=json.load(open("dual.out"))
print(j["converged"],j["completed"],j["detector"]["samples"][0])
for s in j["sheets"]:
    print(s["absorbed_W"],s["thermal_mapping_error_W"])
    for k in s["receiver_keys"]:
        print(relay_blocks.load("dual",k,5)[0])
PY
~~~

In thermal_relay.solve_cached set field_cache.receiver_rows alongside
source_rows and normal_flux. Mesh refinement marks the union of visible
triangles. Both sides contribute to six integrated P2 basis loads per face.
The equivalent nodal samples can have negative vertex weights. One hot
solution serves all strips. Read each receiver_keys map as five real channels
in forward pixel order. These are incident W, coverage, real and imaginary
visible phase integral normalized by full cell area, and visible P2 mean K
(zero sentinel if coverage is zero). A shared chart without directional
masks has one map with summed incident W. Separate charts give front then
back. Read each history heat_keys entry with components=1 for W per pixel.
Keep all cache files. Resume checks retained heat and wave digests. Change
revision for other software changes. Keep source_rows and receiver_rows fixed.

按可见面并集加密，每面保留六个二次形函数的积分载荷，允许等效顶点权重为负。
同一热解逐带回算。receiver_keys 五通道依次为入射瓦数、覆盖率、按整格面积
归一的可见复相量实虚部和可见区二次温度均值 K。无覆盖处温度零为占位值。
共面无遮挡差异时合并入射功率，否则先前后背。历史 heat_keys 用单通道读每格
吸收瓦数。保留缓存，重启核对热与光摘要及分块设置，其他软件变动请更换版本。

Optional positive sheet rear_depth_m places a second material chart that
far behind the front along minus u cross v. Supply the actual projected
separation in metres and check the selected CAD skin covers both sides.
Its local v and row order reverse together. Use the local outward phase
on reflection. Check rear_chart and choose clearance that sees the intended
skin. Masks still follow the specified owners. The optical gap and scalar
splitter remain thin. There is no bulk propagation, internal refraction or
separate rigid optical gap registration at the rear.

可选 rear_depth_m 沿前面负法向移到背面投影基准，局部 v 轴和行序同时反转。
须自行核对厚度、射线起点余量和两侧 CAD 选面。背反射采用背面外法向残余相位。
厚度影响受热位置和表面响应，片间传播仍用薄片模型，未解体内传播、折射和
背面独立光学间距。

The optional detector or thermal_relay.readout(report, **detector) takes
zero-based near and far sheet indices. Use one CAD frame. The first hit
on each passive skin gives a material reading along the two calibrated axes.
The steady sample uses time zero as a label. Check relay_converged before
interpreting the total, rigid-only and residual readings.
固定束按 CAD 坐标分别取两片首交点，近远片序号从零算。零秒仅是稳态标记。
先核收敛，再比较总读数、刚体和残余贡献。

In the synthetic 20 mm run above, sweep 14 met both tolerances. Absorption
was 1.83019457 and 0.07925288 mW, including 4.073125 µW on the first rear
skin. Thermal mapping errors were below 5e-17 W. The independent fixed
probe read (0.09513, 1.66733) µrad, including (0.11401, 0.10126) µrad from
residual shape. No measured data were used.
上述合成 20 mm 例在第 14 轮满足两个收敛条件。前片背面吸收 4.073125 µW。
独立固定束总读数和其中的形变贡献见上。未用实测。

## Process RSS / 进程峰值

Run each mode in a new process using base.json above.
按上方生成 base.json 后分别启动进程。

~~~sh
cat > bench.py <<'PY'
import json, resource, sys
from os_physics import thermal_relay
j=json.load(open('base.json'))
s=j['sheets'][0]
s['directional_masks']={'front':s.pop('masks')}
n=int(sys.argv[1])
s['grid'].update(shape=[n,n],dx_nm=2000/n,dy_nm=2000/n,subcells=1)
s['grid']['frame']['origin_nm'][:2]=[1000/n-1000]*2
s['station']['origin_m'][1:]=[(1000/n-1000)*1.e-9,.003+(1000/n-1000)*1.e-9]
j.update(iterations=3)
rows=int(sys.argv[2])
if rows:
    j['field_cache']=dict(root='cache'+str(n),revision='r1',source_rows=rows,block_rows=rows,receiver_rows=rows)
result=thermal_relay.solve_cached(**j)
print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,[(a["absorbed_W"],a["thermal_mapping_error_W"],a["back_W"]) for a in result['sheets']])
PY
python bench.py 48 0
python bench.py 48 4
~~~

Linux peak RSS was 167452 and 117328 KiB in a development run before
adding rear depth and detector options. Two moving sheets, two coherent
sources, one directional mask, 48² and 2² pixels, three full sweeps.
Both gave 1.8621616 and 0.0820267 mW absorbed and 0.2148751 mW on the
first return. This is a cost comparison at fixed work. Mapped pages may
count. CAD, sparse solves, solution JSON and inline drives stay resident.
Use rows_key drives for large sources.

开发中加入背面和测区选项前，两片随动、双源、分向遮挡的整链三轮实测峰值
如上，吸收功率与回程一致。固定轮数比较未收敛。映射页面也可能计入 RSS，
几何、热弹性解及其 JSON 和内嵌源仍驻留。大源宜用 rows_key。
