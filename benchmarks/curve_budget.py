"""Synthetic correlated errors on the public aluminum curve, fixed ends."""
import argparse
import json
if __package__:
    from .aluminum_motion import table
else:
    from aluminum_motion import table


def case(abscissa=False):
    sources = dict(calibration=dict(E_Pa=[2e8]*9, length_ratio=[i*2e-7 for i in range(-4,5)],
                                    mount_K=[.08,.08]),
                   installation=dict(mount_K=[.12,.12]),
                   readout=dict(final_K=[.04,-.04]))
    if abscissa:
        sources["common"] = dict(table_K=[.2]*9, mount_K=[.2]*2, final_K=[.2]*2)
        sources["table_only"] = dict(table_K=[.2]*9)
        sources["point"] = dict(table_K=[0,0,0,.2,0,0,0,0,0])
    for i in range(9):
        sources[f"length{i}"] = dict(length_ratio=[5e-7 if i == j else 0 for j in range(9)])
    return dict(table(), restraint=dict(area_m2=[1e-4]*2, mount_K=[93,107],
                                        final_K=[117,83], sources=sources))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--abscissa", action="store_true")
    print(json.dumps(case(parser.parse_args().abscissa)))
