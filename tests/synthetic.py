"""Synthetic point clouds with known answers, for tests and CloudCompare smoke runs.

Pure numpy, no pycc. Conventions follow DSEPy (`stereonet.f_vnorm2clar_v02`):
x = East, y = North, z = Up; a plane is (dip 0-90, dip direction 0-360) in degrees;
its normal is the upward unit normal
    n = (sin(dip) sin(dipdir), sin(dip) cos(dipdir), cos(dip)),
so that f_vnorm2clar_v02(n) returns (dipdir, dip) back.
Lines are (trend 0-360, plunge 0-90), plunging downward, trend as a compass azimuth.

Every generator returns (xyz (N, 3), normals (N, 3), answers dict). The answers are set
by the inputs (exact geometry), not measured from the points; the tests fit the points
and compare. Per-point labels are in the answers (key "label").
All default orientations, sizes, spacings, point counts, noises and seeds are own choice
(test fixtures, no source); only toppling_column's criterion has one.
"""

import sys

import numpy as np


def plane_normal(dip, dipdir):
    """Upward unit normal of a plane (dip, dip direction) in degrees."""
    d, a = np.radians(dip), np.radians(dipdir)
    return np.array([np.sin(d) * np.sin(a), np.sin(d) * np.cos(a), np.cos(d)])


def line_orientation(v):
    """(trend, plunge) in degrees of a line with direction v, taken pointing down."""
    v = np.asarray(v, float) / np.linalg.norm(v)
    if v[2] > 0:
        v = -v
    return float(np.degrees(np.arctan2(v[0], v[1])) % 360.0), float(np.degrees(np.arcsin(-v[2])))


def _basis(n):
    """Two unit vectors spanning the plane of normal n: (strike, down-dip)."""
    n = np.asarray(n, float)
    h = np.hypot(n[0], n[1])
    if h < 1e-12:  # horizontal plane: any in-plane pair
        return np.array([1.0, 0.0, 0.0]), np.array([0.0, -1.0, 0.0])
    down = np.array([n[0] * n[2] / h, n[1] * n[2] / h, -h])  # steepest descent in the plane
    return np.cross(down, n), down


def _rect(rng, centre, n, size_u, size_v, n_pts):
    """n_pts uniform points on a size_u x size_v rectangle of the plane (centre, n)."""
    u, v = _basis(n)
    a = rng.uniform(-size_u / 2, size_u / 2, n_pts)
    b = rng.uniform(-size_v / 2, size_v / 2, n_pts)
    return centre + a[:, None] * u + b[:, None] * v


def _triangle(rng, p0, p1, p2, n_pts):
    """n_pts uniform points in the triangle p0 p1 p2."""
    r1, r2 = rng.random(n_pts), rng.random(n_pts)
    flip = r1 + r2 > 1
    r1[flip], r2[flip] = 1 - r1[flip], 1 - r2[flip]
    return p0 + r1[:, None] * (p1 - p0) + r2[:, None] * (p2 - p0)


def _finish(rng, xyz, normals, noise, normal_noise_deg):
    """Add seeded Gaussian noise: noise (m) on points, normal_noise_deg (deg) on normals."""
    if noise:
        xyz = xyz + rng.normal(0.0, noise, xyz.shape)
    if normal_noise_deg:
        normals = normals + rng.normal(0.0, np.radians(normal_noise_deg), normals.shape)
        normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    return xyz, normals


DEFAULT_SETS = ({"dip": 70.0, "dipdir": 180.0, "spacing": 2.0},
                {"dip": 45.0, "dipdir": 90.0, "spacing": 1.5},
                {"dip": 80.0, "dipdir": 300.0, "spacing": 3.0})


def planar_slope(sets=DEFAULT_SETS, n_planes=4, patch=6.0, pts_per_patch=400,
                 face=(60.0, 160.0), noise=0.0, normal_noise_deg=0.0, seed=0):
    """A planar slope face plus joint sets, each set = n_planes parallel square patches.

    Plane j of set k passes through j * spacing_k * n_k (origin at the slope toe), so the
    normal spacing of set k is exactly spacing_k.
    shortcut: patches are full squares that cross each other, not a real stepped outcrop
    surface; enough for orientation / spacing / membership checks.

    Answers: "sets" (dip, dipdir, spacing per set), "face" (dip, dipdir),
    "label" per point (-1 = slope face, k = set k), "plane" per point (index j in its set).
    """
    rng = np.random.default_rng(seed)
    n_face = plane_normal(*face)
    parts = [_rect(rng, np.zeros(3), n_face, 3 * patch, 3 * patch, 4 * pts_per_patch)]
    normals, labels, planes = [np.tile(n_face, (len(parts[0]), 1))], [np.full(len(parts[0]), -1)], [np.zeros(len(parts[0]), int)]
    for k, s in enumerate(sets):
        n = plane_normal(s["dip"], s["dipdir"])
        for j in range(n_planes):
            parts.append(_rect(rng, j * s["spacing"] * n, n, patch, patch, pts_per_patch))
            normals.append(np.tile(n, (pts_per_patch, 1)))
            labels.append(np.full(pts_per_patch, k))
            planes.append(np.full(pts_per_patch, j))
    xyz, nrm = _finish(rng, np.vstack(parts), np.vstack(normals), noise, normal_noise_deg)
    answers = {"sets": [dict(s) for s in sets], "face": {"dip": face[0], "dipdir": face[1]},
               "label": np.concatenate(labels), "plane": np.concatenate(planes)}
    return xyz, nrm, answers


def wedge(plane_a=(60.0, 135.0), plane_b=(60.0, 225.0), length=10.0, width=4.0,
          pts_per_face=2000, noise=0.0, normal_noise_deg=0.0, seed=0):
    """Two planes through the origin meeting along their line of intersection.

    Each face is the strip of its plane on the upper side of the other plane (the base of
    the wedge block), from the origin up the intersection line over `length`, `width` wide.
    Default answer (symmetric planes 60/135 and 60/225): trend 180, plunge
    atan(tan 60 * cos 45) = 50.77 deg (apparent dip of either plane along 180).

    Answers: "planes" [(dip, dipdir)] * 2, "trend", "plunge" of the intersection, "label"
    per point (0 = plane A, 1 = plane B).
    """
    rng = np.random.default_rng(seed)
    na, nb = plane_normal(*plane_a), plane_normal(*plane_b)
    line = np.cross(na, nb)
    line /= np.linalg.norm(line)
    if line[2] < 0:
        line = -line  # up the intersection, into the slope
    parts, normals = [], []
    for n, other in ((na, nb), (nb, na)):
        w = np.cross(n, line)
        w *= np.sign(w @ other)  # side of the other plane's upper half-space
        t, s = rng.uniform(0, length, pts_per_face), rng.uniform(0, width, pts_per_face)
        parts.append(t[:, None] * line + s[:, None] * w)
        normals.append(np.tile(n, (pts_per_face, 1)))
    trend, plunge = line_orientation(line)
    xyz, nrm = _finish(rng, np.vstack(parts), np.vstack(normals), noise, normal_noise_deg)
    answers = {"planes": [{"dip": plane_a[0], "dipdir": plane_a[1]},
                          {"dip": plane_b[0], "dipdir": plane_b[1]}],
               "trend": trend, "plunge": plunge,
               "label": np.repeat([0, 1], pts_per_face)}
    return xyz, nrm, answers


def toppling_column(b=1.0, h=4.0, depth=1.5, base=(30.0, 180.0), base_size=8.0,
                    pts_per_m2=200, noise=0.0, normal_noise_deg=0.0, seed=0):
    """A rectangular block of base width b (down-dip) and height h standing on a base plane.

    Block sides are perpendicular to the base (Hoek & Bray block-on-incline geometry).
    Toppling criterion of that geometry: b/h < tan(base dip) (Hoek & Bray 1981, Rock
    Slope Engineering, 3rd ed., ch. 10 block-on-incline chart; page not checked).

    Answers: "b", "h", "b_over_h", "base" (dip, dipdir), "topples" (b/h < tan dip),
    "label" per point (0 = base plane, 1..5 = block faces: top, down-dip, up-dip, two sides),
    "axes" (down-dip, strike, base normal unit vectors, block corner at the origin).
    """
    rng = np.random.default_rng(seed)
    n = plane_normal(*base)
    strike, down = _basis(n)
    count = lambda area: max(int(area * pts_per_m2), 10)

    def box_face(origin, e1, l1, e2, l2):
        m = count(l1 * l2)
        return origin + rng.uniform(0, l1, m)[:, None] * e1 + rng.uniform(0, l2, m)[:, None] * e2

    base_pts = _rect(rng, b / 2 * down + depth / 2 * strike, n, base_size, base_size,
                     count(base_size ** 2))
    base_pts = base_pts[~((((base_pts @ down) >= 0) & ((base_pts @ down) <= b))
                          & (((base_pts @ strike) >= 0) & ((base_pts @ strike) <= depth)))]
    faces = [(base_pts, n),
             (box_face(h * n, down, b, strike, depth), n),               # top
             (box_face(b * down, strike, depth, n, h), down),           # down-dip face
             (box_face(np.zeros(3), strike, depth, n, h), -down),       # up-dip face
             (box_face(np.zeros(3), down, b, n, h), -strike),           # side
             (box_face(depth * strike, down, b, n, h), strike)]         # other side
    xyz = np.vstack([f[0] for f in faces])
    nrm = np.vstack([np.tile(f[1], (len(f[0]), 1)) for f in faces])
    label = np.concatenate([np.full(len(f[0]), i) for i, f in enumerate(faces)])
    xyz, nrm = _finish(rng, xyz, nrm, noise, normal_noise_deg)
    answers = {"b": b, "h": h, "b_over_h": b / h, "base": {"dip": base[0], "dipdir": base[1]},
               "topples": bool(b / h < np.tan(np.radians(base[0]))), "label": label,
               "axes": {"down": down, "strike": strike, "normal": n}}
    return xyz, nrm, answers


DEFAULT_KEYBLOCK = ({"dip": 70.0, "dipdir": 180.0, "point": (0.0, 0.0, 0.0)},    # slope face
                    {"dip": 35.0, "dipdir": 180.0, "point": (0.0, 0.0, -2.0)},   # base joint
                    {"dip": 70.0, "dipdir": 280.0, "point": (-3.0, 0.0, 0.0)},   # side joints
                    {"dip": 70.0, "dipdir": 80.0, "point": (3.0, 0.0, 0.0)})     # (~95 m3 block)


def key_block(planes=DEFAULT_KEYBLOCK, pts_per_m2=200, noise=0.0, normal_noise_deg=0.0,
              seed=0):
    """Tetrahedral block bounded by four planes (dip, dipdir, a point on the plane).

    Four planes in general position bound one tetrahedron; vertex i is the meeting point of
    the three planes other than plane i, and face i is the triangle on plane i.

    Answers: "planes" (as given), "vertices" (4, 3), "volume" (|det| / 6), "label" per
    point (index of the plane), "centroid".
    """
    rng = np.random.default_rng(seed)
    normals = np.array([plane_normal(p["dip"], p["dipdir"]) for p in planes])
    offsets = np.array([normals[i] @ np.asarray(p["point"], float) for i, p in enumerate(planes)])
    verts = np.array([np.linalg.solve(normals[[j for j in range(4) if j != i]],
                                      offsets[[j for j in range(4) if j != i]]) for i in range(4)])
    xyz, nrm, label = [], [], []
    for i in range(4):
        tri = verts[[j for j in range(4) if j != i]]
        area = 0.5 * np.linalg.norm(np.cross(tri[1] - tri[0], tri[2] - tri[0]))
        m = max(int(area * pts_per_m2), 10)
        xyz.append(_triangle(rng, *tri, m))
        nrm.append(np.tile(normals[i], (m, 1)))
        label.append(np.full(m, i))
    xyz, nrm = _finish(rng, np.vstack(xyz), np.vstack(nrm), noise, normal_noise_deg)
    volume = abs(np.linalg.det(verts[1:] - verts[0])) / 6.0
    answers = {"planes": [dict(p) for p in planes], "vertices": verts, "volume": float(volume),
               "centroid": verts.mean(axis=0), "label": np.concatenate(label)}
    return xyz, nrm, answers


def wedge_block(plane_a=(60.0, 135.0), plane_b=(60.0, 225.0), face=(70.0, 180.0), crest=4.0,
                pts_per_m2=200, noise=0.0, normal_noise_deg=0.0, seed=0):
    """`wedge` planes A, B (through the origin) closed by a slope face (through the origin) and a
    flat crest z = crest: a tetrahedron (key_block geometry, labels 0 face, 1 A, 2 B, 3 crest).

    Answers: as key_block, plus "trend", "plunge" of the A-B intersection (wedge convention).
    """
    planes = ({"dip": face[0], "dipdir": face[1], "point": (0.0, 0.0, 0.0)},
              {"dip": plane_a[0], "dipdir": plane_a[1], "point": (0.0, 0.0, 0.0)},
              {"dip": plane_b[0], "dipdir": plane_b[1], "point": (0.0, 0.0, 0.0)},
              {"dip": 0.0, "dipdir": 0.0, "point": (0.0, 0.0, crest)})
    xyz, nrm, ans = key_block(planes, pts_per_m2, noise, normal_noise_deg, seed)
    ans["trend"], ans["plunge"] = line_orientation(np.cross(plane_normal(*plane_a), plane_normal(*plane_b)))
    return xyz, nrm, ans


def planar_block(face=60.0, base=35.0, side_dip=80.0, back=80.0, dipdir=180.0, half_width=2.0,
                 back_at=5.0, height=6.0, pts_per_m2=200, noise=0.0, normal_noise_deg=0.0, seed=0):
    """Planar sliding block: slope face and base through the origin (toe), both dipping to `dipdir`
    (default 180), side joints side_dip/(dipdir +/- 90) through +/- half_width along the strike axis
    (cos dipdir, -sin dipdir, 0) (x = -/+ 2 for dipdir 180), a back joint back/dipdir through (0, back_at, 0) along the dip axis, flat top z = height.

    Face, base, back and top contain the strike axis, so the block is a quadrilateral cross-section
    Q in the (dip axis, z) plane extruded between the side joints, whose width is
    w(z) = 2 (half_width - z cot side_dip). Exact volume V = int_Q w dA = 2 A (half_width - z_Q cot side_dip),
    A and z_Q the area and centroid height of Q (shoelace).
    Labels: 0 face, 1 base, 2 side (dipdir + 90), 3 side (dipdir - 90), 4 back, 5 top.
    Answers: "planes" (dip, dipdir, point), "vertices" (8, 3), "volume", "label".
    """
    rng = np.random.default_rng(seed)
    a = np.radians(dipdir)
    t = -np.array([np.sin(a), np.cos(a), 0.0])  # horizontal, into the slope (against dip direction)
    st = np.array([np.cos(a), -np.sin(a), 0.0])  # strike axis (x for dipdir 180)
    tan = lambda d: np.tan(np.radians(d))
    # Q corners (t, z): face-base, base-back, back-top, top-face; lines z = t tan(face|base), z = (t - back_at) tan(back)
    t1 = back_at * tan(back) / (tan(back) - tan(base))
    Q = np.array([[0.0, 0.0], [t1, t1 * tan(base)],
                  [back_at + height / tan(back), height], [height / tan(face), height]])
    y, z = Q[:, 0], Q[:, 1]
    cross = y * np.roll(z, -1) - np.roll(y, -1) * z
    A = cross.sum() / 2
    zq = ((z + np.roll(z, -1)) * cross).sum() / (6 * A)
    cot = 1 / tan(side_dip)
    volume = 2 * A * (half_width - zq * cot)
    half = half_width - z * cot
    lo = Q[:, :1] * t + z[:, None] * [0, 0, 1] - half[:, None] * st  # side -strike
    hi = lo + 2 * half[:, None] * st
    quads = [np.array([lo[i], lo[(i + 1) % 4], hi[(i + 1) % 4], hi[i]]) for i in range(4)]
    polys = [quads[3], quads[0], hi, lo, quads[1], quads[2]]  # label order
    planes = [{"dip": face, "dipdir": dipdir, "point": (0.0, 0.0, 0.0)},
              {"dip": base, "dipdir": dipdir, "point": (0.0, 0.0, 0.0)},
              {"dip": side_dip, "dipdir": (dipdir + 90) % 360, "point": tuple(half_width * st)},
              {"dip": side_dip, "dipdir": (dipdir - 90) % 360, "point": tuple(-half_width * st)},
              {"dip": back, "dipdir": dipdir, "point": tuple(back_at * t)},
              {"dip": 0.0, "dipdir": 0.0, "point": (0.0, 0.0, height)}]
    xyz, nrm, label = [], [], []
    for k, (poly, pl) in enumerate(zip(polys, planes)):
        for tri in (poly[[0, 1, 2]], poly[[0, 2, 3]]):
            m = max(int(0.5 * np.linalg.norm(np.cross(tri[1] - tri[0], tri[2] - tri[0])) * pts_per_m2), 10)
            xyz.append(_triangle(rng, *tri, m))
            nrm.append(np.tile(plane_normal(pl["dip"], pl["dipdir"]), (m, 1)))
            label.append(np.full(m, k))
    xyz, nrm = _finish(rng, np.vstack(xyz), np.vstack(nrm), noise, normal_noise_deg)
    answers = {"planes": planes, "vertices": np.vstack([lo, hi]), "volume": float(volume),
               "label": np.concatenate(label)}
    return xyz, nrm, answers


def slope_cut_cloud(xyz, ans, ground_id, joint_ids, half=10.0, step=0.2, trace=0.1, noise=0.0, seed=0):
    """A planar rock cut through a generator's block, as DSE would see it (E3e pipeline test 10, smoke).

    Points: square grid (side 2 half, spacing step) on the generator plane ground_id, centred on the
    block, Gaussian noise `noise` (m) normal to it. Joint j = joint_ids[k] gets DS = k + 1, cl = 1 on the
    grid points within `trace` of its plane, and A-D = plane FITTED on the generator points labelled j
    (facet_export.best_fit_plane, D = -n.centroid): the DSE fields of the cut. Other points: DS = cl = 0.
    Returns (points (n, 3), fields dict name -> (n,)) for FakeCloud.
    """
    from facet_export import _plane_basis, best_fit_plane
    rng = np.random.default_rng(seed)
    pl = ans["planes"][ground_id]
    n0, p0 = plane_normal(pl["dip"], pl["dipdir"]), np.asarray(pl["point"], float)
    c = ans["vertices"].mean(axis=0)
    c = c - (n0 @ (c - p0)) * n0
    u, v = _plane_basis(n0)
    g = np.arange(-half, half + step / 2, step)
    a, b = (m.ravel() for m in np.meshgrid(g, g))
    P = c + a[:, None] * u + b[:, None] * v + rng.normal(0.0, noise, len(a))[:, None] * n0 if noise else \
        c + a[:, None] * u + b[:, None] * v
    F = {k: np.zeros(len(P)) for k in ("Discontinuity Set (DS)", "Cluster id (cl)", "A", "B", "C", "D")}
    for k, j in enumerate(joint_ids):
        pc, pn = best_fit_plane(xyz[ans["label"] == j])
        on = np.abs(P @ pn - pn @ pc) < trace
        F["Discontinuity Set (DS)"][on], F["Cluster id (cl)"][on] = k + 1, 1
        for name, val in zip("ABCD", (*pn, -pn @ pc)):
            F[name][on] = val
    return P, F


class FakeCloud:
    """The slice of the pycc cloud API that stereonet._cluster_plane_groups and kinematics_cc read."""

    class _SF:
        def __init__(self, values):
            self.values = values

        def asArray(self):
            return self.values

    def __init__(self, points, fields):
        self._p, self._names, self._sf = points, list(fields), [self._SF(np.asarray(v)) for v in fields.values()]

    def points(self):
        return self._p

    def size(self):
        return len(self._p)

    def getScalarFieldIndexByName(self, name):
        return self._names.index(name) if name in self._names else -1

    def getScalarField(self, i):
        return self._sf[i]


def save_xyz(path, xyz, normals, label=None):
    """ASCII cloud CloudCompare opens directly: header '//X Y Z Nx Ny Nz [Label]'."""
    cols, names = [xyz, normals], "X Y Z Nx Ny Nz"
    if label is not None:
        cols.append(np.asarray(label, float)[:, None])
        names += " Label"
    np.savetxt(path, np.hstack(cols), fmt="%.6f", header="//" + names, comments="")


if __name__ == "__main__":  # python tests/synthetic.py OUTDIR -> one .xyz per generator
    import os
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(out, exist_ok=True)
    for name, gen in (("slope", planar_slope), ("wedge", wedge),
                      ("toppling", toppling_column), ("keyblock", key_block),
                      ("wedgeblock", wedge_block), ("planarblock", planar_block)):
        p, nr, ans = gen()
        save_xyz(os.path.join(out, f"synthetic_{name}.xyz"), p, nr, ans["label"])
        print(name, len(p))
