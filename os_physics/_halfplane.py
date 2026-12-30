"""Polygon clipping with the input scalar arithmetic."""


def clip(polygon, a, b, c):
    """Intersect a CCW polygon with a+b*x+c*y >= 0."""
    out = []
    x, y = polygon[-1]
    previous = a + b * x + c * y
    for u, v in polygon:
        value = a + b * u + c * v
        if previous * value < 0:
            t = previous / (previous - value)
            out.append((x + t * (u - x), y + t * (v - y)))
        if value >= 0:
            out.append((u, v))
        x, y, previous = u, v, value
    return out
