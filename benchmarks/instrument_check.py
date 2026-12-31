"""Run against optional OS Optics and OS Render Python sources."""
import numpy as np

from os_physics import examples


def check(Pose, scene):
    fields = examples.solve("workflow/instrument")["steps"]["surface"]["fields"]
    optics = fields["optics"]
    vertices, faces = scene.geometry(scene.load(fields["render"])["objects"][0])
    pose = Pose(np.asarray(optics["rotation"]), np.asarray(optics["translation_mm"]))
    delta = pose.apply_points(optics["local_mm"])-vertices
    return dict(vertices=len(vertices), triangles=len(faces), max_component_mm=float(np.max(abs(delta))))


if __name__ == "__main__":
    from os_optics.math.pose import Pose
    from os_render import scene

    print(check(Pose, scene))
