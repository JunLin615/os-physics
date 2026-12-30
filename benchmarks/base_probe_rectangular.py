"""Exact trailing rectangular averages for piecewise Legendre fields."""
from collections import defaultdict, deque
from fractions import Fraction as Q


class Average:
    """Zero extension before t=0 and a width of whole uniform time steps."""

    def __init__(self, steps):
        if type(steps) is not int or steps < 1:
            raise ValueError("width must contain positive whole steps")
        self.steps = steps
        self.prefix = defaultdict(int)
        self.history = deque()

    def push(self, field):
        # Scale the primitive by the window width. The local variable
        # ranges over [-1,1], so dt/width = dx/(2*steps).
        delta = defaultdict(int, field)
        if len(self.history) == self.steps:
            for k, value in self.history.popleft().items():
                delta[k] -= value
        self.history.append(dict(field))
        result = defaultdict(int, self.prefix)
        for k, v in delta.items():
            n = k[-1]
            factor = v*Q(1, 2*self.steps*(2*n+1))
            result[k[:-1]+(n+1,)] += factor
            if n:
                result[k[:-1]+(n-1,)] -= factor
            else:
                result[k] += factor
                self.prefix[k] += 2*factor
        return result
