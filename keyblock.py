"""Key block theory, set level (E4a; SPEC E4, user answer U9 = both set level and E3 blocks). Pure numpy/scipy.

Design (text also proposed for dev/DESIGN_E4.md):
1. Input: joint sets (dip, dipdir[, phi]) as infinite planes through one point, free faces (dip, dipdir) with the
   rock BELOW each face. Several free faces = a convex rock corner (slope face + upper ground face): the rock is
   the intersection of the lower half-spaces, so the excavation pyramid EP is the intersection of the moved
   rock-side half-spaces (Goodman 1995 p. 396: EP = intersection of the moved free surfaces, SP = complement).
2. Joint pyramids (Goodman 1995 p. 396): one JP per code "d1 d2 ... dn", digit i = 0 upper half-space of set i
   (block side of the upward normal n_i = kinematics.plane_normal), 1 lower half-space. Face normal into the
   block m_i = n_i (digit 0) or -n_i (digit 1), the convention of kinematics (DESIGN_E3 2.6). A vertical set has
   a horizontal "upward" normal pointing to its dip direction.
3. Shi's theorem (Goodman 1995 p. 396, Fig. 24): a block is finite iff its block pyramid JP n EP = {0}; it is
   removable iff it is finite and its JP is not empty. Types: "infinite" (JP n EP != {0}), "tapered" (JP empty,
   finite, not removable), "removable". JP non-empty = interior point exists = kinematics.removable LP (shared
   with E3). JP n EP = {0} for the closed cone {s : a_k . s >= 0}: Stiemke's alternative, the a_k span R3 and
   some y > 0 has sum y_k a_k = 0 (LP feasibility with y >= 1). A cone touching EP only along a line (joint
   strike parallel to the slope face, no lateral release) is infinite.
4. Mode under the resultant A (default gravity (0,0,-1); pass W g + other forces for water, bolts, seismic):
   kinematics.mode_analysis unchanged (lifting / single face i / double face ij, Goodman & Shi ch. 9 via
   SWedge theory manual 3 pp. 12-15, Goodman 1995 p. 397 Fig. 26). Labels as Goodman Fig. 26: "0" lifting,
   "1" sliding on set 1, "13" on sets 1 and 3, "-" no mode (held).
5. Stability (Goodman 1995 p. 398: "A key-block is a block that is removable; it also has a sliding mode and it is
   unstable without support"): cohesionless limit equilibrium on the sliding faces, FS = sum N_i tan(phi_i) / D
   (D = driving force along the sliding direction s, N_i normal forces, from mode_analysis; Hoek & Bray vector
   method, SWedge theory manual 4.4). Lifting: FS = 0. Classes: "key block" (removable, mode, FS < 1),
   "potential key block" (removable, sliding mode, FS >= 1, held by friction), "stable" (removable without a
   mode = safe even without friction, tapered, infinite). FS = 1 counts as stable: own choice (to confirm).
6. Not here (E4b/E4c): key-block check of E3's real blocks, GUI tab, stereogram, concave excavations (rock =
   union of half-spaces), rotation modes, cohesion and water pressure terms (E5 does them on real blocks).
Tolerances (1e-9 LP / rank): float64 round-off guards, own choice as kinematics (to confirm).
"""

import itertools

import numpy as np
from scipy.optimize import linprog

from kinematics import PHI_DEFAULT, mode_analysis, plane_normal, removable


def _pointed(rows, tol=1e-9):
    """True iff {s : rows . s >= 0} = {0} (Stiemke: rank 3 and y >= 1 with rows^T y = 0 feasible)."""
    R = np.asarray(rows, float).reshape(-1, 3)
    if len(R) < 4 or np.linalg.matrix_rank(R, tol=tol) < 3:
        return False
    res = linprog(np.zeros(len(R)), A_eq=R.T, b_eq=np.zeros(3), bounds=[(1, None)] * len(R), method="highs")
    if res.status not in (0, 2):
        raise RuntimeError(f"finiteness LP failed: {res.message}")
    return res.status == 0


def jp_normals(sets, code):
    """Unit normals into the block of JP `code` (list of (3,) arrays)."""
    return [plane_normal(s[0], s[1]) * (1.0 if c == "0" else -1.0) for s, c in zip(sets, code)]


def analyse_jp(sets, code, free_faces, A=(0.0, 0.0, -1.0), tol=1e-9):
    """Shi's theorem + mode + class of one JP. sets: (dip, dipdir[, phi deg]); free_faces: (dip, dipdir), rock
    below. -> dict(code, type "removable"|"tapered"|"infinite", mode, label, faces, s, N, D, fs, cls)."""
    M = jp_normals(sets, code)
    faces = [dict(label=i, m=m, area=0.0, polygon=np.zeros((0, 3))) for i, m in enumerate(M)]
    nonempty = removable(dict(faces=faces), tol)
    rows = M + [-plane_normal(*f[:2]) for f in free_faces]
    kind = "infinite" if nonempty and not _pointed(rows, tol) else ("removable" if nonempty else "tapered")
    out = dict(code=code, type=kind, mode=None, label="", faces=(), s=None, N=None, D=0.0, fs=np.inf, cls="stable")
    if kind != "removable":
        return out
    m = mode_analysis(faces, A, tol)
    phi = np.radians([s[2] if len(s) > 2 else PHI_DEFAULT for s in sets])
    if m["mode"] == "lifting":
        fs = 0.0
    elif m["mode"] == "none":
        fs = np.inf
    else:
        res = float(np.sum(m["N"] * np.tan(phi)))
        fs = res / m["D"] if m["D"] > tol * np.linalg.norm(A) else np.inf
    label = {"lifting": "0", "none": "-"}.get(m["mode"], "".join(str(i + 1) for i in m["faces"]))
    cls = "stable" if m["mode"] == "none" else ("key block" if fs < 1 else "potential key block")
    out.update(mode=m["mode"], label=label, faces=m["faces"], s=m["s"], N=m["N"], D=m["D"], fs=fs, cls=cls)
    return out


def analyse_sets(sets, free_faces, A=(0.0, 0.0, -1.0), tol=1e-9):
    """All 2^n JPs of the joint sets (codes in binary order "00..0" first) -> list of analyse_jp dicts."""
    return [analyse_jp(sets, "".join(c), free_faces, A, tol) for c in itertools.product("01", repeat=len(sets))]
