# Moving interfaces on named assemblies / 命名装配的运动接触

Install with `uv pip install . meshio`. Run outside the checkout.
仓外非编辑安装后用以下合成例核对跨边、离面和逐侧传热。

~~~sh
python - <<'PY'
import json
from os_physics import examples
mount = examples.load("analysis/follower_slip")
mount["steps"] = mount["steps"][:1]
mount["steps"][0]["loads"]["shoe"]["translation_m"][0] = .001665
command = dict(dt_s=1e-6, loads=[dict(face=["shoe","z-"],force_N=[900,0,0])])
job = dict(kind="mesh_contact", mount=mount, search="follower",
           follower=dict(rho_kg_m3={k:2700 for k in mount["bodies"]}),
           segments=[command]*4)
json.dump(job, open("tracking.json","w"))
PY
os-physics tracking.json --fields response/steps/1/stops/partner_changes,response/steps/1/stops/target,response/steps/1/slip_J
~~~

At 2 µs sites 0 and 1 leave the skin, site 4 moves to triangle 0
on pair 0 with about 18.56 kPa shear. The interval generates 1.416 µJ
of sliding heat. These are discrete synthetic results. Check step size
and how far the contact moves in one step before interpreting them.
At each accepted endpoint the source quadrature stays material, with
handoff areas. Search the deformed target skins with the follower
distance, orientation, competition and lane rules. Transport active
shear by minimal normal rotation on the same body and clip to the new
Coulomb disk. Opening or changing body clears the spring. Report the
potential jump in remap_J as parameter work. Only interval slip heats
the two sides. A missing partner has target null and zero force and
conduction. Its zero gap is a placeholder. Target entries give
[pair index, triangle index] in exported skin order.

2 微秒时 0、1 号点离面，4 号点跨至第 0 对的 0 号三角面，保留约
18.56 kPa 剪力，段内滑移热 1.416 微焦。须核步长和单步滑距。保持交接时的
源积分点面积，各段末在变形面按原随动距离、朝向、竞争和分区规则重搜。
同体按法向最小转角传递剪力再按新摩擦限截断。开离或换体清弹簧，
势能差 remap_J 计入参数功，只有段内滑移生热。target 为配对及面序号，
无对应时为 null，力和热导为零，零间隙仅占位。

Use the [follower input](contact129.md) as mount, with rho_kg_m3
and optional observations under follower. Supply viscous_s, sparse_modes,
segments, restart and detector at top level. The direct alternative is
follower_solid.coupled_pulse.search=true then solid_pulse.solve.
For [paired preload](contact129.md) supply stage and choose search
"area" or "swept" with optional layers "share" or "front". Swept
uses midpoint traces and requires uniform initial shear for nonmatching
patches. For swept event trials put sweep_fraction and optional
sweep_curve on the command. Add e.g.
`"events":{"max_step_s":1e-6,"tolerance_s":1e-8,"max_substeps":200}`
for either family. Inspect response.commands for brackets and
response.steps for accepted substeps. Event bisection needs a sampled
change and can miss intermediate visits. With moving search inspect
interfaces[i].history[j].interval for transferred and dissipated heat
and endpoint for updated tractions and fields. Empty sample_indices
means that pair did not participate at that phase.

随动装配把原输入放入 mount，follower 内给密度和可选观测，黏性、稀疏模态、
驱动、重启和探测器放顶层。也可在 coupled_pulse 设 search=true 导出。
成对预紧装配用 stage 选步，search 可选 area 或 swept，可加 layers
分配或前层。扫掠用中点积分，非匹配初始剪力须均匀。扫掠事件命令可加
sweep_fraction、sweep_curve。两类都可用上述 events 细分，查 commands
括区和 steps 子步。二分依赖采样变化，可能漏掉中间短窗。运动模式逐对查
interval 热量和 endpoint 牵引及场，sample_indices 为空表示该阶段未参与。

Small incremental strain and split thermal steps only. No follower static
reset, finite-spin friction history, wear or decaying reentry in this
pulse mode. Retain #2921 for reclosure sensitivity.
仅小应变增量、分步传热。随动脉冲未接静态重置、有限自旋摩擦历史、磨损、
重入衰减。复接触步长敏感见 #2921。
