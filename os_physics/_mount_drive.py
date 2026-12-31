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
            self.origin = _array(rotation["origin_m"], (3,), "origin_m")
            self.arms = x - self.origin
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


class Primitive:
    """Twice integrate a vector acceleration interpolated on the drive clock."""

    def __init__(self, times, acceleration, initial_speed=0.):
        self.clock = times
        self.base = acceleration
        dt = np.diff(times)[:, None]
        self.slope = np.diff(acceleration, axis=0)/dt
        self.speed = initial_speed + np.vstack((np.zeros(3), np.cumsum(
            dt*(acceleration[:-1]+acceleration[1:])/2, axis=0)))
        self.position = np.vstack((np.zeros(3), np.cumsum(
            dt*(self.speed[:-1]+dt*(2*acceleration[:-1]+acceleration[1:])/6), axis=0)))

    def __call__(self, t):
        j = max(0, self.clock.searchsorted(t)-1)
        h = t-self.clock[j]
        return self.position[j]+h*(self.speed[j]+h*(self.base[j]/2+h*self.slope[j]/6))


class BasePath:
    """Carry an already deformed assembly into its initial inertial frame."""

    def __init__(self, motion, base, velocity):
        self.translation = Primitive(motion.times, base, velocity)
        self.origin = np.zeros(3) if motion.alpha is None else motion.origin
        self.angle = None if motion.alpha is None else Primitive(motion.times, motion.alpha)

    def pose(self, t):
        from scipy.spatial.transform import Rotation

        theta = np.zeros(3) if self.angle is None else self.angle(t)
        rotation = Rotation.from_rotvec(theta).as_matrix()
        shift = self.translation(t)
        return dict(origin_m=self.origin.tolist(), translation_m=shift.tolist(),
                    rotation_rad=theta.tolist(), rotation=rotation.tolist())


def inertial_positions(points, pose):
    # Apply the pivot correction without subtracting two large absolute positions.
    arm = points - pose["origin_m"]
    return points + arm @ (np.asarray(pose["rotation"])-np.eye(3)).T + pose["translation_m"]
