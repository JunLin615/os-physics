"""Optional OS Optics propagation and pixel electronics at the two hot stack ports."""
import argparse
import json
from pathlib import Path

import numpy as np
from . import hot_etalon, project


def _tilt(waves,x,y,dx,dy,lam,z,rotvec,centre):
    """Evaluate the retained angular spectrum on a rotated rectangular grid (mm)."""
    from scipy.spatial.transform import Rotation

    vector = np.asarray(rotvec,float)
    if vector.shape!=(3,) or not np.isfinite(vector).all():
        raise ValueError("use a finite rotation vector in radians")
    R = Rotation.from_rotvec(vector).as_matrix()
    cx,cy = centre
    u,v = x-cx,y-cy
    if R[2,2]<=0 or z+min(R[2,0]*u)+min(R[2,1]*v)<=0:
        raise ValueError("require a forward detector grid beyond the port")
    fx,fy = np.meshgrid(np.fft.fftfreq(len(x),dx),np.fft.fftfreq(len(y),dy))
    fz2 = lam**-2-fx**2-fy**2
    active = (fz2>0)&(abs(fx)*lam<=waves[0].band_sine[0])&(abs(fy)*lam<=waves[0].band_sine[1])
    k = np.column_stack((fx[active],fy[active],np.sqrt(fz2[active])))
    local = k@R
    if np.any(abs(local[:,:2])*[dx,dy]>.5+1e-12):
        raise ValueError("tilted spectrum exceeds grid Nyquist limit")
    # Phase origin of the FFT is the first sample, not the grid centre.
    phase = np.exp(2j*np.pi*(k[:,0]*(cx-x[0])+k[:,1]*(cy-y[0])))
    density = np.zeros(fx.shape)
    for wave in waves:
        spectrum = np.fft.fft2(wave.field)[active]*phase/fx.size
        field = np.zeros(fx.shape,complex)
        for j in range(0,len(k),512):
            s = slice(j,j+512)
            rows = np.exp(2j*np.pi*np.outer(v,local[s,1]))
            cols = np.exp(2j*np.pi*np.outer(local[s,0],u))
            field += (rows*spectrum[s])@cols
        density += abs(field)**2
    return R[2,2]*density


def capture(request, impedance_ohm, power_factor, *, distance_m, padding, detector, rotation_rad=None):
    """Read a forward-oriented emitted field on a local detector grid."""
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
    parallel_W = float(density.sum()*dx*dy)
    if rotation_rad is not None:
        density = weight*_tilt(waves,x,y,dx,dy,wavelength*1e-6/plane["n"],
                               distance_m*1e3,rotation_rad,detector.get("center_uv_mm",[(x[0]+x[-1])/2,(y[0]+y[-1])/2]))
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
                emitted_W=emitted,plane_W=plane_W,band_removed_W=emitted-parallel_W,
                parallel_W=parallel_W,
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
