"""Separate actual reported source and storage defects from flagged work."""
from fractions import Fraction as Q

from os_physics.monitor_bracket import _round


def _box(x):
    return [_round(x, -1), _round(x)]


def balance(last, marked):
    """Compare piece assignments with source pulses and cumulative storage in J."""
    history = last["pulse_history"]
    records = last["capacity_audit"]["records"]
    if not history or len(records) != last["pieces"]:
        raise ValueError("complete capacity records and pulse history required")
    pieces = [[Q(), Q()] for _ in history]
    seen = set()
    involved = Q()
    for row in records:
        i = row["source_bin"]
        if type(i) is not int or not 0 <= i < len(history) or row["piece"] in seen:
            raise ValueError("unique pieces with a valid source leg required")
        seen.add(row["piece"])
        for j, key in enumerate(("shoe_J", "platen_J")):
            value = Q(row[key])
            if value < 0:
                raise ValueError("negative assigned heat")
            pieces[i][j] += value
            if row["piece"] in marked:
                involved += value
    if not marked <= seen:
        raise ValueError("unknown marked piece")
    legs = []
    previous = deposited = assigned = Q()
    for pair, sample in zip(pieces, history, strict=True):
        shoe, platen, storage = (Q(sample[k]) for k in ("shoe_source_J", "platen_source_J", "storage_J"))
        if min(shoe, platen) < 0:
            raise ValueError("negative source")
        assigned += sum(pair)
        deposited += shoe+platen
        legs.append(dict(shoe_source_minus_assigned_J=_box(shoe-pair[0]),
                         platen_source_minus_assigned_J=_box(platen-pair[1]),
                         storage_change_minus_sources_J=_box(storage-previous-shoe-platen)))
        previous = storage
    work = Q(last["work_J"])
    return dict(legs=legs, marked_union_J=_box(involved), assigned_minus_work_J=_box(assigned-work),
                sources_minus_assigned_J=_box(deposited-assigned),
                storage_minus_sources_J=_box(previous-deposited),
                storage_minus_work_J=_box(previous-work),
                saved_defect_minus_recomputed_J=_box(Q(last["storage_error_J"])-(previous-work)))
