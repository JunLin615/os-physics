"""Optional OS Optics propagation and pixel electronics at the two hot stack ports."""
import argparse
import json
from pathlib import Path

import numpy as np
from . import hot_etalon, project


def capture(request, impedance_ohm, power_factor, *, distance_m, padding, detector):
    """Read a forward-oriented emitted field on a detector normal to its local z."""
    from os_optics.optics.fields.propagation import angular_spectrum
    from os_optics.results.detector import detector_response

    if (type(padding)!=int or padding<1 or not 0<distance_m<np.inf
            or not 0<=power_factor<np.inf or not 0<impedance_ohm<np.inf):
        raise ValueError("check padding, propagation distance, power scale and impedance")
    plane = request["plane"]
    raw = np.asarray([plane["ex"],plane["ey"]],float)
    if raw.ndim!=4 or raw.shape[-1]!=2 or not np.isfinite(raw).all():
        raise ValueError("expected two finite complex field arrays")
    fields = raw[...,0]+1j*raw[...,1]
    ny,nx = fields.shape[1:]
    dx,dy = plane["dx_nm"]*1e-6,plane["dy_nm"]*1e-6
    wavelength = plane["wavelength_nm"]
    if not all(0<x<np.inf for x in (dx,dy,wavelength,plane["n"])):
        raise ValueError("check pitch, wavelength and index")
    waves = [angular_spectrum(f,dx,dy,wavelength*1e-6,plane["n"],distance_m*1e3,padding)
             for f in fields]
    # The propagation grid is centred on the incident samples. Restore the
    # physical port origin (including the reflected port's reversed y).
    x0,y0 = np.asarray(request["origin_nm"])*1e-6
    x = waves[0].x+x0+(nx-1)*dx/2
    y = waves[0].y+y0+(ny-1)*dy/2
    weight = power_factor*1e-6/(2*impedance_ohm)
    density = weight*sum(abs(w.field)**2 for w in waves)
    grid = dict(u_mm=x.tolist(),v_mm=y.tolist(),shape=list(density.shape),
                u_edges_mm=(np.r_[x,x[-1]+dx]-dx/2).tolist(),
                v_edges_mm=(np.r_[y,y[-1]+dy]-dy/2).tolist())
    document = dict(status="OK",model="band-limited finite port",grid=grid,
                    wavelength_nm=wavelength,coherent_W_per_mm2=density.tolist())
    response = detector_response(document,detector)
    pixels = response.get("totals",{}).get("power_on_pixels_W")
    if pixels is None:
        raise ValueError("provide pixel pitch and fill factor and fit the array inside the padded grid")
    emitted = float(weight*dx*dy*np.sum(abs(fields)**2))
    plane_W = float(density.sum()*dx*dy)
    return dict(distance_m=distance_m,padding=padding,band_sine=list(waves[0].band_sine),
                emitted_W=emitted,plane_W=plane_W,band_removed_W=emitted-plane_W,
                outside_active_W=plane_W-pixels,irradiance=document,response=response)


def solve(*, case, reflected, transmitted):
    """Freeze the final thermal state for both independent camera exposures."""
    if (case.get("spatial") or {}).get("cavity") is not None:
        raise ValueError("internal cavity reflection is not an external camera port")
    data = hot_etalon.solve(**case)
    wave = data["final_unit_response"]
    factor = case["steps"][-1].get("power_factor",1.)
    cameras = {}
    for key,spec in (("reflected",reflected),("transmitted",transmitted)):
        camera = capture(wave[key]["request"],wave["waves"]["impedance_ohm"],factor,**spec)
        camera["port_difference_W"] = camera["emitted_W"]-data["steps"][-1][key+"_W"]
        cameras[key] = camera
    return dict(thermal=data,cameras=cameras)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text(encoding="utf8"))),
                     allow_nan=False))
