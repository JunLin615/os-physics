"""Synthetic four-point survey with known plane, common offset and saddle."""
import json
if __package__:
    from .window_readout import case
else:
    from window_readout import case


def request():
    window = case()
    del window["weights"]
    window["xy_m"] = None
    rows = ["id,x_m,y_m,change_m,sigma_m"]
    common = {}
    for name, a, b in (("NW",-1,1),("SE",1,-1),("SW",-1,-1),("NE",1,1)):
        x, y = .005+.003*a, .005+.003*b
        value = 16e-6*x+50e-9+2e-6*(x-.005)-4e-6*(y-.005)+a*b*1e-9
        rows.append(f"{name},{x},{y},{value},1e-9")
        common[name] = 3e-9
    return dict(window=window, frame=window["frame"], wavelength_m=window["wavelength_m"],
                csv_text="\n".join(rows), source="synthetic four-point saddle", kind="synthetic",
                shared_m=dict(reference=common), remove="plane")


if __name__ == "__main__":
    print(json.dumps(request()))
