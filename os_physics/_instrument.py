"""Sample one registered CAD face and map optical heating back to the hot FE trace."""
import numpy as np

from .transfer import _power, _surface, _xyz


def sample(frame, packet, instance, face, observation, index, tolerance_m=1e-9, absorbed=None):
    if packet.get("schema") != "os-mech/observation/1" or observation["frame"] != frame:
        raise ValueError("use a Mech observation in the same world frame as the tagged face")
    matches = [part for part in packet["instances"] if part["id"] == instance]
    if len(matches) != 1 or type(face) is not int or face < 0:
        raise ValueError("select one instance and a nonnegative packet-local face")
    item = matches[0]
    vertices = _xyz(item["vertices_mm"], "world vertices")/1000
    triangles = np.asarray(item["triangles"])
    labels = np.asarray(item["triangle_faces"])
    if (triangles.ndim != 2 or triangles.shape[1] != 3 or triangles.dtype.kind not in "iu"
            or labels.shape != (len(triangles),) or labels.dtype.kind not in "iu"
            or not np.any(labels == face) or triangles.min() < 0 or triangles.max() >= len(vertices)):
        raise ValueError("check Mech triangle and face indices")
    selected = triangles[labels == face]
    ids = np.unique(selected)
    points = vertices[ids]
    faces = np.searchsorted(ids, selected)
    if type(index) is not int or not 0 <= index < len(observation["history"]):
        raise ValueError("choose an observation history index")
    row = observation["history"][index]
    x = _xyz(observation["points_m"], "reference surface")
    u = _xyz(row["displacement_m"], "surface motion")
    mapping = _surface(points, x, observation["triangles"], displacement_m=u,
                       temperature_K=row.get("temperature_K"), tolerance_m=tolerance_m)
    output = dict(observation_id=packet["observation_id"], instance=instance, face=face,
                  vertex_indices=ids.tolist(), index=index, time_s=row.get("time_s"),
                  mapping=mapping, render=None, optics=None)
    if not mapping["uncovered_indices"]:
        # Keep the CAD coordinates even where they differ slightly from the FE trace.
        moved = points + np.asarray(mapping["displacement_m"])
        rotation = np.asarray(row["rotation"], float)
        shift = np.asarray(row["translation_m"], float)
        if (rotation.shape != (3,3) or shift.shape != (3,) or not np.isfinite(shift).all()
                or not np.allclose(rotation.T @ rotation, np.eye(3), atol=1e-10, rtol=0)
                or np.linalg.det(rotation) <= 0):
            raise ValueError("supply a proper observation transform")
        local = (moved-shift) @ rotation
        output["optics"] = dict(rotation=rotation.tolist(), translation_mm=(1000*shift).tolist(),
                                local_mm=(1000*local).tolist(), residual_m=(local-points).tolist(),
                                rms_m=row["rms_m"])
        output["render"] = dict(schema="os-render/1", units="mm", objects=[
            dict(id="physical", vertices=(1000*moved).tolist(), triangles=faces.tolist())])
    if absorbed is not None:
        power = _power(_xyz(absorbed["points_mm"], "hot hits")/1000,
                       absorbed["power_W"], absorbed["total_W"], x+u,
                       observation["triangles"], tolerance_m)
        output["return_heat"] = dict(power, nodes=observation["nodes"])
    return output
