"""Transient budget and JSON-compatible boundary state for optical round trips."""
import numpy as np


def pack(field):
    return np.stack((np.real(field),np.imag(field)),axis=-1).tolist()


def unpack(pairs):
    values = np.asarray(pairs,float)
    return values[...,0]+1j*values[...,1]


class Pause(Exception):
    def __init__(self, **state):
        self.state = state


class Rounds:
    def __init__(self, budget, state):
        self.remaining = budget
        self.state = state

    def take(self):
        if not self.remaining:
            raise Pause()
        self.remaining -= 1
