"""Inline synthetic specific heat and mass flow for variable-cp calorimetry."""
import json
from pathlib import Path

case = json.loads((Path(__file__).parents[1]/"studies/calorimetry.json").read_text())
case.pop("uncertainty")
case.pop("model")
case["fluid"] = dict(source="synthetic liquid, fixed pressure",
                     csv_text="T_C,cp_J_kgK\n19,3500\n21,4500\n23,4200\n26,5000")
case["rate"].pop("W_K_per_unit")
case["rate"].update(source="synthetic mass flow in g/s",kg_s_per_unit=.001)
print(json.dumps(case))
