"""First-order base acceleration and area-mean virtual accelerometers."""
import numpy as np

from .surface_contact import _array


class BaseDrive:
    def __init__(self, x, surfaces, rotation, accelerometers, *, times=None, frequencies=None):
        from .import_contact import _weights

        self.x = x
        self.times = times
        self.alpha = None
        if rotation is not None:
            required = {"origin_m", "alpha_rad_s2"}
            optional = {"alpha_imag_rad_s2"} if times is None else set()
            if not isinstance(rotation, dict) or set(rotation)-optional != required:
                raise ValueError("give base_rotation origin_m and alpha_rad_s2")
            self.arms = x - _array(rotation["origin_m"], (3,), "origin_m")
            shape = (3,) if times is None else (len(times), 3)
            self.alpha = _array(rotation["alpha_rad_s2"], shape, "alpha_rad_s2")
            if "alpha_imag_rad_s2" in rotation:
                quad = _array(rotation["alpha_imag_rad_s2"], (3,), "alpha_imag_rad_s2")
                if quad.any() and (frequencies == 0).any():
                    raise ValueError("imaginary rotation requires positive drive_Hz")
                self.alpha = self.alpha + 1j*quad

        self.faces = {}
        if accelerometers is not None:
            if not isinstance(accelerometers, dict) or not accelerometers:
                raise ValueError("give a mapping of accelerometer names to faces")
            for name, face in accelerometers.items():
                if (not isinstance(name, str) or not name or not isinstance(face, (list, tuple))
                        or not all(isinstance(k, str) for k in face) or tuple(face) not in surfaces):
                    raise ValueError("select named accelerometer faces by [body, face]")
                self.faces[name] = _weights(x, surfaces[tuple(face)])

    def field(self, translation, t=None):
        if self.alpha is None:
            return np.broadcast_to(translation, self.x.shape)
        alpha = self.alpha
        if self.times is not None:
            alpha = np.array([np.interp(t, self.times, axis) for axis in self.alpha.T])
        return translation + np.cross(alpha, self.arms)

    def readings(self, base, absolute):
        if not self.faces:
            return {}
        readings = {}
        for name, (ids, weights) in self.faces.items():
            values = {}
            for key, field in (("base", base), ("absolute", absolute)):
                mean = weights @ field[ids]
                if self.times is None:
                    values[key+"_real_m_s2"] = mean.real.tolist()
                    values[key+"_imag_m_s2"] = mean.imag.tolist()
                else:
                    values[key+"_m_s2"] = mean.tolist()
            readings[name] = values
        return dict(accelerometers=readings)
