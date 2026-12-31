"""Headless SI models for scientific instruments."""

import inspect
import json
from importlib import import_module
from importlib.util import find_spec

_MODELS = ("parts", "joint", "film", "thermal", "frame", "transfer", "dynamic", "monitor_bracket", "monitor", "contact", "solid", "assembly", "mesh", "solid_modes", "surface_contact", "overlap", "support_drive", "shutter", "planes", "voxel", "sliding", "view_factors", "material_table", "annulus", "transmission", "rosette", "fin", "fin_pair", "type_t", "type_t_calibration", "type_t_common", "axial_stop", "type_t_window", "axial_profile", "axial_windows", "axial_cycle", "axial_bank", "axial_snapshot", "axial_bank_cycle", "thermal_overlap", "stop_bounds", "stop_motion", "stop_guide", "stop_guide_path", "guide_slab", "stop_chord", "stop_reach", "stop_gap_range", "clock_checks", "refresh_period", "refresh_clock", "refresh_scan", "refresh_band")
_MODELS += ("stage_stack",)
_MODELS += ("fin_sensor",)
_MODELS += ("fin_loaded",)
_MODELS += ("fin_impedance",)
_MODELS += ("fin_wire",)
_MODELS += ("fin_gate",)
_MODELS += ("fin_contact",)
_MODELS += ("fin_delay",)
_MODELS += ("fin_tones",)
_MODELS += ("fin_reciprocity",)
_MODELS += ("fin_flag",)
_MODELS += ("fin_timed",)
_MODELS += ("fin_codes",)
_MODELS += ("guide_strip",)
_MODELS += ("guide_section",)
_MODELS += ("guide_bow",)
_MODELS += ("type_t_conversion",)
_MODELS += ("thermal_pulses",)
_MODELS += ("tensor_grid",)
_MODELS += ("monitor_change",)
_MODELS += ("pair_impulse",)
_MODELS += ("pair_work",)
_MODELS += ("pair_heat",)
_MODELS += ("pair_memory",)
_MODELS += ("slip_work",)
_MODELS += ("axial_touch",)
_MODELS += ("force_gates",)
_MODELS += ("ray_monitor",)
_MODELS += ("component",)
_MODELS += ("lens_clamp",)
_MODELS += ("mesh_project", "mesh_pulse", "mesh_contact")


def capabilities():
    """List installed models and their inputs."""
    return {name: str(inspect.signature(import_module(f".{name}", __name__).solve))
            for name in _MODELS if find_spec(f"{__name__}.{name}")}


def solve(case):
    """Run one JSON-compatible case, preserving optional source metadata."""
    if not isinstance(case, dict):
        raise ValueError("expected an object with kind and model inputs")
    args = case.copy()
    kind = args.pop("kind", None)
    metadata = args.pop("metadata", {})
    if kind not in _MODELS or not find_spec(f"{__name__}.{kind}"):
        raise ValueError(f"choose kind from {list(capabilities())}")
    json.dumps(case, allow_nan=False)
    result = import_module(f".{kind}", __name__).solve(**args)
    json.dumps(result, allow_nan=False)
    return dict(result, kind=kind, metadata=metadata)
