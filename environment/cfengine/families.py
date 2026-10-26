"""Legacy digit-family helpers.

The old engine represents an infinite family by a large explicit prefix.  This
is useful for exploratory plots but is not a controlled tail treatment.
"""

def explicit_digits(family, limit=5000):
    kind = family["kind"]
    if kind == "finite":
        return list(family["values"])
    if kind == "ap":
        a, d = int(family["first"]), int(family["step"])
        return list(range(a, limit + 1, d))
    if kind == "square":
        m, dm, off = int(family["m0"]), int(family["mstep"]), int(family["offset"])
        out = []
        while m*m + off <= limit:
            out.append(m*m + off)
            m += dm
        return out
    raise ValueError("unknown family")
