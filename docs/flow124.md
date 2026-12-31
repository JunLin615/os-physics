# Suspended gas in pressure-driven loops / 变压回路悬浮气体

After a local install, run outside the checkout with root set to the checkout.
Use a new file for the exported case. 安装后在仓外运行，root 指向源仓，导出到新文件。

~~~sh
export PYTHONPATH="$root/tests"
python -c 'from test_coolant_phases import hot; import json; print(json.dumps(hot()))' > hot.json
os-physics --analysis coolant_waves hot.json > hot-result.json
python -m unittest test_coolant_phases test_coolant_spool test_coolant_mean test_coolant_waves test_coolant_tanks test_coolant_transport test_coolant_jacket test_coolant_exchange test_coolant_bubbles
~~~

Alternatively edit the installed study from [the spool guide](flow123.md).
Add phases with tank_class_K in tank order, pipe_class_K in pipe then cell
order, and relaxation_s_inv shared throughout. Each leaf pair gives fine
then coarse gas values. Give every liquid cell a distinct jacket node with
capacity equal to full cell volume times liquid density times specific
heat. Link extra nodes as walls. Use coolant_waves.history or solve as
before. Omit phases for the original single-temperature approximation.

也可修改[滑阀](flow123.md)安装例，增加 phases。按罐给气温，按管逐格给气温，
全网共用两类换热速率。每对数均先细泡后粗泡。每管格独占一个夹套节点，
热容按满格液体计算，另接壁节点。沿用 history 或 solve。不传 phases 保留原模型。

Each detected flow piece withdraws from the old stirred state. Two classes
of ideal gas travel at carrier speed. At the old line pressure (mean of
endpoints) exchange heat, merge, separate and transport as in coolant_bubbles.
Use cp = γR/(γ−1). At each pressure transfer multiply temperature by
(p2/p1)^((γ−1)/γ). Map feed to line pressure and outlet to new receiver
pressure. Compress retained gas separately, then mix tank enthalpies
and relax with tank liquid. Update the acoustic coefficients using local
mass-weighted gas temperature. Apply wall heat, drag and pump losses in
a separate thermal solve after line transport. Refine jacket steps for
splitting and mixing, transport steps for gas exchange.

按检测到的换向分段，从旧混合态取液。两类理想气泡跟随液流，以旧两端
均压进行管内换热、并泡、分离与输运。进管、出管、留罐及留管气体各按
上式等熵变温，罐内再混焓、与液体换热。声学系数使用各格气体质量加权
温度。管内输运后另解壁热、阻力和泵损。细化夹套步检查分裂和混合误差，
细化输运步检查气液换热。

Read jacket.phases.initial_K before transport, jacket.initial_K before
wall heat and jacket.temperature_K afterwards. transport.lines entries
give exchange at old pressure and final_class_K after compression. Tanks
give class_K, net liquid_change_J and internal heat_to_liquid_J.
transport_error_J sums line liquid transport storage, tank liquid change,
suspended gas enthalpy change and separated enthalpy minus pressure_work_J.
This last term is an external enthalpy correction for dilute tracers.
No displacement feedback to the mean momentum or cushion, no phase change.
Add wall-stage thermal.stored_J separately when checking total storage.

夹套三组温度分别为输运前、壁热前及末态。管内 exchange 为旧压，末态气温
另列。罐液总变化已含气液换热。输运残差为管液输运储能、罐液变化、悬浮
气焓变化及分离焓之和减气泡变压功。后者为稀薄示踪气体的外部焓修正，
不反馈排量到平均动量与气垫，无相变。总储能另加壁热阶段的储能。

Synthetic 8 ms example with reversals and a finite wall gives 323.129709 K
wall, −20.45563 µJ gas pressure work and 3.35126 µJ separated enthalpy.
Peak absolute transport residual below 0.8 pJ. Tests also rebuild the
terminal energy independently and check the retained gas pressure law.
合成 8 毫秒例含换向与有限壁热容，末壁温、气泡变压功和分离焓见上。
独立核算终态与留罐气体解析温变。无实测，保留 #2861 和 #2889。
