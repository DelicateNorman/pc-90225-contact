"""Independent sparse proof check via inversion and Bernstein interpolation."""

from fractions import Fraction as F
from math import comb
from sympy import Matrix

d = F(22, 25)
q = d**6
a = F(81, 100)
t = F(9, 64)
l = F(1, 8)
mu = F(23, 20) * q
# diameter cutoff, thresholds and Taylor constants
assert 4 * a * a < 3 * (1 - t + t * t)
assert (1 - t) ** 3 > F(1, 2)
assert 6 * F(19, 128) < 1
assert F(3, 2) * q - 1 - 6 * l < 0
for r, err, relative in [
    (F(13, 4), F(1, 128), 6 * F(1, 64) / F(13, 4)),
    (2 + a, abs(l - t), F(3, 20)),
]:
    assert q * (r - t) ** 6 > F(156, 42)
    assert 6 * err / r + 3 * t * t / r**2 * (r / (r - t)) ** 8 < relative

spheres = [
    (F(h, 20), F(w, 1000))
    for h, w in [(17, 330), (20, 128), (24, 110), (28, 74), (32, 74), (36, 5)]
]
assert 1 - q + q * q / 2 + l * (12 - 6 * q) - 2 * (
    sum(w for h, w in spheres) + mu / (8 * a**3)
) > F(1, 10)


def supply(r):
    # Invert through the unit sphere. The exterior density becomes constant
    # on the ball of radius 1/2. Use the intersection volume of two balls.
    h = F(1, 2)
    b = a / (r * r - a * a)
    x = r / (r * r - a * a)
    if x >= b + h:
        ratio = 0
    elif x + b <= h:
        ratio = b**3
    else:
        ratio = (
            (h + b - x) ** 2 * (x * x + 2 * x * (b + h) - 3 * (b - h) ** 2) / (16 * x)
        )
    val = mu * ratio / a**3
    for radius, w in spheres:
        cosine = (r * r + radius**2 - a * a) / (2 * r * radius)
        val += w * max(0, 1 - cosine) / 2
    return val


def score(r, angle):
    # angle parameter runs from the far side towards the second endpoint.
    near = r * r
    far = (r + 1) ** 2 * (1 - angle) + max(1, (r - 1) ** 2) * angle

    def potential(z):
        return (1 / z**3 - q) / z**3

    new = (1 - t) * near + t * far - t * (1 - t)
    deriv = (far - near - 1) * (6 - 3 * q * near**3) / near**7
    return (
        (supply(r) + 2 * potential(near) - potential(new) - l * deriv)
        * r**14
        * new**6
        * (r + a) ** 4
    )


def grid(n):
    return [F(i, n) for i in range(n + 1)]


def change(n):
    return Matrix(
        [
            [comb(n, i) * v**i * (1 - v) ** (n - i) for i in range(n + 1)]
            for v in grid(n)
        ]
    ).inv()


# The derivative term includes an affine factor multiplying new**6,
# so the angular degree is seven. Evaluate one extra node on each axis.
def basis(deg, v):
    return Matrix(
        [[comb(deg, i) * v**i * (1 - v) ** (deg - i) for i in range(deg + 1)]]
    )


L = change(31)
R = change(7).T
points = [100, 119, 166, 181, 200, 201, 221, 241, 261, 281]
counts = 0
for x, y in zip(points, points[1:]):
    for k in [0, 1]:
        rows = []
        for z in grid(31):
            r = F(y, 100) - F(y - x, 200) * (z + k)
            rows.append([score(r, t0) for t0 in grid(7)])
        matrix = L * Matrix(rows) * R
        z, t0 = F(1, 2), F(2, 5)
        r = F(y, 100) - F(y - x, 200) * (z + k)
        assert (basis(31, z) * matrix * basis(7, t0).T)[0] == score(r, t0)
        assert min(matrix) > 0
        counts += len(matrix)
print("Inversion check:", counts, "strictly positive Bernstein coefficients")
