"""First-order errors of uniform, axially fixed coupons sharing one material fit."""
import numpy as np


def _column(row, name, size):
    values = row.get(name, [0.]*size)
    if (not isinstance(values, list) or len(values) != size
            or any(type(v) not in (float, int) or not np.isfinite(v) for v in values)):
        raise ValueError(f"{name} needs {size} finite numbers")
    return np.array(values, float)


def _differentiate(projection, fit, residual, dx, dy):
    # Differentiate X.T @ (y-X@fit) = 0. A moving abscissa changes
    # both the predicted column and the residual's orthogonality space.
    return (projection @ (dy-dx @ fit)
            + (projection @ projection.T) @ (dx.T @ residual))


def _check(data, area, force, e, lm, lf, gain, q, limit):
    """Exact telescoping load differences in a fixed substitution order."""
    keys = {"final_E_Pa", "mount_length_ratio", "final_length_ratio", "source"}
    if (not isinstance(data, dict) or set(data) != keys or not isinstance(data["source"], str)
            or not data["source"].strip()):
        raise ValueError("check requires source, final_E_Pa, mount_length_ratio and final_length_ratio")
    er = _column(data, "final_E_Pa", len(area))
    mr = _column(data, "mount_length_ratio", len(area))
    fr = _column(data, "final_length_ratio", len(area))
    if min(er) <= 0 or min(mr) <= 0 or min(fr) <= 0:
        raise ValueError("check needs positive modulus and length ratios")
    reference = -area*er*((fr-mr)/mr)
    after_e = -area*e*((fr-mr)/mr)
    after_mount = -area*e*((fr-lm)/lm)
    # Only physical endpoints need to be valid sensor loads. Intermediate
    # substitutions split reaction error and never enter the readout model.
    margin = limit-abs(reference)
    error = force-reference
    indication = [float(delta*(gain+q*(x+y))) if gap >= 0 else None
                  for delta, x, y, gap in zip(error, force, reference, margin)]
    return dict(source=data["source"], reference_N=reference.tolist(),
                modulus_N=(after_e-reference).tolist(), mount_length_N=(after_mount-after_e).tolist(),
                final_length_N=(force-after_mount).tolist(), error_N=error.tolist(),
                reference_margin_N=margin.tolist(), indication_error_N=indication)


def evaluate(request, t, reference, modulus, length):
    if (modulus is None or not isinstance(request, dict)
            or set(request) - {"force_gain", "tare", "linearity", "standard_N", "check", "thermometer_bias_K"} != {"mount_K", "final_K", "area_m2", "sources"}):
        raise ValueError("restraint requires mechanical table, mount_K, final_K, area_m2 and sources")
    area = request["area_m2"]
    if not isinstance(area, list) or not area:
        raise ValueError("area_m2 must list the coupon areas")
    count = len(area)
    a = _column(request, "area_m2", count)
    m = _column(request, "mount_K", count)
    f = _column(request, "final_K", count)
    if "thermometer_bias_K" in request:
        bias = request["thermometer_bias_K"]
        if type(bias) not in (int, float) or not np.isfinite(bias) or min(f) <= 0:
            raise ValueError("need a finite thermometer_bias_K and positive indicated temperatures")
        f = f-bias
    if np.any(a <= 0) or np.any(np.minimum(m, f) < t[0]) or np.any(np.maximum(m, f) > t[-1]):
        raise ValueError("need positive areas and mounting and final temperatures in table range")
    sources = request["sources"]
    if not isinstance(sources, dict) or not sources:
        raise ValueError("provide named independent error sources")

    span = t[-1]-t[0]

    def basis(temp):
        z = (temp-reference)/span
        return np.column_stack((np.ones_like(z), z, z*z))

    # Linear maps from table rows to fitted coefficients, including overdetermined fits.
    design = basis(t)
    pe = np.linalg.pinv(design[:, :2], rcond=len(t)*np.finfo(float).eps)
    pl = np.linalg.pinv(design, rcond=len(t)*np.finfo(float).eps)
    bm, bf = basis(m), basis(f)
    young = np.linalg.lstsq(design[:, :2], modulus, rcond=None)[0]
    size = np.linalg.lstsq(design, length, rcond=None)[0]
    e = bf[:, :2] @ young
    lm, lf = bm @ size, bf @ size
    strain = (lf-lm)/lm
    residual_e = modulus-design[:, :2] @ young
    residual_l = length-design @ size
    effects = {}
    for name, row in sources.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(row, dict)
                or not row or set(row) - {"E_Pa", "length_ratio", "table_K", "mount_K", "final_K", "sensor_K", "standard_N"}):
            raise ValueError("each source needs a name and supported nonempty loadings")
        if "sensor_K" in row and "tare" not in request:
            raise ValueError("sensor_K loading needs tare")
        if "standard_N" in row and "standard_N" not in request:
            raise ValueError("standard_N error needs a standard load")
        dm = _column(row, "mount_K", count)
        df = _column(row, "final_K", count)
        # Keep the nominal polynomial basis fixed. Changing its center
        # or span is only a coordinate change in coefficient space.
        dz = _column(row, "table_K", len(t))/span
        dx = np.column_stack((np.zeros_like(dz), dz, 2*design[:, 1]*dz))
        dy = _differentiate(pe, young, residual_e, dx[:, :2], _column(row, "E_Pa", len(t)))
        de = bf[:, :2] @ dy + young[1]*df/span
        dl = _differentiate(pl, size, residual_l, dx, _column(row, "length_ratio", len(t)))
        dlm = bm @ dl + (size[1]+2*size[2]*bm[:, 1])*dm/span
        dlf = bf @ dl + (size[1]+2*size[2]*bf[:, 1])*df/span
        ds = (dlf-(1+strain)*dlm)/lm
        effects[name] = -a*(de*strain+e*ds)
    loadings = np.column_stack(list(effects.values()))
    covariance = loadings @ loadings.T
    force = -a*e*strain
    if not np.isfinite(covariance).all() or not np.isfinite(force).all():
        raise ValueError("nonfinite reaction or covariance, check scales")
    result = dict(free_strain=strain.tolist(), reaction_N=force.tolist(),
                  shared_N={name: values.tolist() for name, values in effects.items()},
                  covariance_N2=covariance.tolist(), std_N=np.sqrt(covariance.diagonal()).tolist())
    if "thermometer_bias_K" in request:
        result["corrected_K"] = f.tolist()
    if "check" in request and "linearity" not in request:
        raise ValueError("check requires linearity and a calibrated force range")
    if "standard_N" in request and "linearity" not in request:
        raise ValueError("standard_N requires a calibrated range in linearity")
    if ("tare" in request or "linearity" in request) and "force_gain" not in request:
        raise ValueError("tare or linearity needs force_gain")
    if "force_gain" in request:
        gain = request["force_gain"]
        if type(gain) not in (float, int) or not 0 < gain < np.inf:
            raise ValueError("force_gain must be finite and positive")
        indicated = gain*force
        observed = gain*loadings
        if "linearity" in request:
            calibration = request["linearity"]
            if (not isinstance(calibration, dict) or set(calibration) != {"quadratic_per_N", "range_N"}
                    or any(type(v) not in (float, int) or not np.isfinite(v) for v in calibration.values())):
                raise ValueError("linearity needs quadratic_per_N and range_N")
            limit, q = calibration["range_N"], calibration["quadratic_per_N"]
            if limit <= 0 or gain <= 2*abs(q)*limit or np.any(abs(force) > limit):
                raise ValueError("need monotone indication over positive range_N covering every reaction")
            indicated = force*(gain+q*force)
            observed = (gain+2*q*force[:,None])*loadings
            result.update(nonlinearity_N=(q*force*force).tolist(),
                          margin_N=(limit-abs(force)).tolist())
            if "check" in request:
                result["check"] = _check(request["check"], a, force, e, lm, lf, gain, q, limit)
        if "tare" in request:
            tare = request["tare"]
            if (not isinstance(tare, dict) or set(tare) != {"zero_N", "drift_N_K", "sensor_K", "datum_K"}
                    or any(type(tare[key]) not in (float, int) or not np.isfinite(tare[key])
                           for key in ("zero_N", "drift_N_K", "datum_K"))):
                raise ValueError("tare needs zero_N, drift_N_K, sensor_K and datum_K")
            sensor = _column(tare, "sensor_K", count)
            if min(sensor) <= 0 or tare["datum_K"] <= 0:
                raise ValueError("need positive sensor_K and datum_K")
            unloaded = tare["zero_N"] + tare["drift_N_K"]*(sensor-tare["datum_K"])
            indicated = indicated+unloaded
            result["unloaded_N"] = unloaded.tolist()
            offset = tare["drift_N_K"]*np.column_stack(
                [_column(row, "sensor_K", count) for row in sources.values()])
            observed = observed+offset
            result["unloaded_shared_N"] = {name: col.tolist() for name, col in zip(effects, offset.T)}
        if "standard_N" in request:
            # The standard replaces the coupon at the same cell temperature.
            standard = _column(request, "standard_N", count)
            if np.any(abs(standard) > limit):
                raise ValueError("standard_N outside calibrated range_N")
            delta = np.column_stack([_column(row, "standard_N", count) for row in sources.values()])
            reading = standard*(gain+q*standard)
            effects_ref = (gain+2*q*standard[:,None])*delta
            if "tare" in request:
                reading += unloaded
                effects_ref += offset
            if not np.isfinite(reading).all() or not np.isfinite(effects_ref).all():
                raise ValueError("nonfinite standard indication or loading")
            result.update(standard_indicated_N=reading.tolist(),
                          standard_shared_N={name: col.tolist() for name, col in zip(effects, effects_ref.T)})
        indicated_cov = observed @ observed.T
        if not np.isfinite(indicated).all() or not np.isfinite(indicated_cov).all():
            raise ValueError("nonfinite indicated force or covariance, check gain")
        result.update(indicated_N=indicated.tolist(),
                      indicated_shared_N={name: col.tolist() for name, col in zip(effects, observed.T)},
                      indicated_covariance_N2=indicated_cov.tolist())
    return result
