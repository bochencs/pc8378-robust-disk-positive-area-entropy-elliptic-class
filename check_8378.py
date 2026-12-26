"""Finite exact controls for identities in the sphere proof. No asymptotic claims."""

from fractions import Fraction as Q
from itertools import product

def add(x, y):
    return tuple(a + b for a, b in zip(x, y))

def scale(c, v):
    return tuple(c * a for a in v)

def det(v, w):
    return v[0] * w[1] - v[1] * w[0]

def matvec(a, v):
    return tuple(sum(b * c for b, c in zip(row, v)) for row in a)

def matmul(a, b):
    return tuple(tuple(sum(a[i][l] * b[l][j] for l in range(2))
                       for j in range(2)) for i in range(2))

def rational_angle(x):
    return 2 * x / (1 + x * x), (1 - x * x) / (1 + x * x)

def test_boundary_variations():
    identity = ((Q(1), Q(0)), (Q(0), Q(1)))
    zero = (Q(0), Q(0))
    count = 0
    for n in range(2, 10):
        for kick in [-9, -2, 3, 10]:
            matrices = []
            for j in range(n):
                sine, cosine = rational_angle(Q(j + 1, j + 4))
                rotation = ((cosine, -sine), (sine, cosine))
                matrices.append(matmul(((1, kick), (0, 1)), rotation))
            columns = [identity]
            for mat in matrices:
                columns.append(matmul(mat, columns[-1]))
            if not all(mat[0][0] for mat in columns):
                continue
            c = columns[-1][0][1] / columns[-1][0][0]
            v = [matvec(a, (1, 0)) for a in columns]
            u = [matvec(a, (-c, 1)) for a in columns]
            assert u[-1][0] == 0 and u[-1][1] == 1 / v[-1][0]
            for j in range(n):
                slope = columns[j][0][1] / v[j][0]
                next_slope = columns[j + 1][0][1] / v[j + 1][0]
                assert next_slope - slope == matrices[j][0][1] / (v[j][0] * v[j+1][0])
                for source in [(Q(1), Q(0)), (Q(0), Q(1))]:
                    alpha, gamma = det(source, u[j]), det(v[j], source)
                    values = [scale(-alpha, v[l]) if l <= j else scale(gamma, u[l])
                              for l in range(n + 1)]
                    assert values[0][1] == values[-1][0] == 0
                    for l in range(n):
                        forcing = source if j == l else zero
                        assert values[l+1] == matvec(matrices[l], add(values[l], forcing))
                    count += 1
    return count

def test_exponents():
    count = 0
    c = Q(99, 100)
    def compositions(n):
        if not n:
            yield ()
        for first in range(1, n+1):
            for tail in compositions(n-first):
                yield (first,) + tail
    for orders in compositions(4):
        for depths in product([1, 2, 3, 5, 100, 101, 710], repeat=len(orders)):
            weight = sum(a*d for a, d in zip(orders, depths))
            exponent = depths[0] + depths[-1] - Q(94, 100)*weight
            for d, e in zip(depths, depths[1:]):
                exponent += min(d, e) - c*max(d, e)
            assert exponent <= -Q(42,100) * weight
            count += 1
    for l in [0, 1, 2, 10, 99, 100, 101, 10000]:
        for j in [1, 2, 3, 5, 100, 101, 710, 10000]:
            assert 20*min(l,j) - 19*max(l,j) + 16*l - 32*j <= -15*j
    return count

def test_profile_and_trace():
    meridians = [rational_angle(x) for x in [Q(1,5), Q(1,4), Q(1,3)]]
    rotations = []
    for i, (sine, cosine) in enumerate(meridians):
        s2, c2 = meridians[(i+1) % 3]
        a, b = sine*c2 + cosine*s2, cosine*c2 - sine*s2
        assert a*sine + b*cosine == c2
        assert -b*sine + a*cosine == s2
        assert a > 0 and b > 0
        rotations.append((a,b))
    assert len(set(b/a for a,b in rotations)) == 3
    for a, b in rotations:
        for rho, t in meridians:
            for sine, cosine in meridians:
                r_height = b - a*t*cosine/rho
                r_angle = -a*rho*sine
                assert r_height/r_angle == (-b/(a*rho) + t*cosine/(1-t*t))/sine
    for kick in [Q(1), Q(13), Q(1000)]:
        mats = []
        for i, (rho, _) in enumerate(meridians):
            ratio = meridians[(i+1)%3][0]/rho
            mats.append(((-1/ratio, -kick*ratio), (0, -ratio)))
        h = matmul(mats[2], mats[1])
        g = matmul(h, mats[0])
        assert g[0][0] == g[1][1] == -1
        shear = -rotations[0][0]*meridians[0][0]
        for mixed in [-2, 0, 3]:
            variation = matmul(h, ((kick*shear, mixed), (shear, 0)))
            assert variation[0][0] + variation[1][1] == shear*(kick*h[0][0]+h[0][1]) < 0

def test_labels():
    for j, k, phase in product(range(6), range(6), range(3)):
        labels = [((phase + j + m) % 3, (phase-k-m) % 3) for m in range(4)]
        assert sum(a != b for a,b in labels) >= 2

if __name__ == '__main__':
    print('Linear boundary and increment tests', test_boundary_variations())
    print('Fourth derivative exponent tests', test_exponents())
    test_profile_and_trace()
    test_labels()
    print('Angular profiles, elliptic trace variation and rotation labels passed')
