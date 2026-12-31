import unittest
from unittest.mock import patch

from os_physics import thermal_relay


class Directional(unittest.TestCase):
    def test_opposite(self):
        faces = [[[0,0,0],[1,0,0],[0,1,0]]]
        masks = dict(front=[dict(triangles_m=faces)])
        with patch.object(thermal_relay.pupil_train, "_screen") as screen:
            thermal_relay._two_screens(None,"s",None,[2,3],dict(thermal_rounds=2),masks,None,{})
            for call, (local, other) in zip(screen.call_args_list,
                                             [(faces,[]),([],faces),(faces,[])], strict=True):
                self.assertEqual(call.kwargs["blockers_m"],local)
                self.assertEqual(call.kwargs["_opposite"],other)
