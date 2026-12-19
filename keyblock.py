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
   mode or with no driving force D ~ 0 = safe even without friction, tapered, infinite). FS = 1 counts as
   stable: own choice (to confirm).
6. Not here (E4c): GUI tab, stereogram, concave excavations (rock = union of half-spaces), rotation modes, cohesion
   and water pressure terms at set level (E5 does them on real blocks).
7. E4b, key-block check of E3's real blocks (check_blocks, summary). Set orientation = mean upward normal of the
   set's planes (disc set_ids). JP code of a block: one digit per set (sorted set ids): "0" / "1" = the side of
   the set's planes the block lies on (m . n_set > 0 -> above, "0"), "x" = no face of that set. A set with faces
   on both sides (a slab between two planes of the set, or the step of a non-persistent joint in a fused
   non-convex block) takes the side of the larger face area and is listed in both_sides: own choice (to
   confirm, U125; Goodman & Shi's code describes one corner). Set level for the block = analyse_jp on its
   present sets with free face = the block's local slope face (E3 slope_face, rock below; U126). Block class
   reuses the analyse_blocks row (removable, mechanism, mode) and, if given, the E5 FS (factor_of_safety FS
   by block id): "not removable" (kinematics.removable false), "key block" (falling, sliding with FS < 1 or
   E3's friction test), "rotation" (toppling: block theory's key block is translational, rotation is a separate
   extension, Goodman 1995 pp. 400-401; K3 s84), "unresolved" (ambiguous, K3), "potential key block" (sliding
   mode held by friction), "stable" (no mode), "error" (U127, U128). agrees = same class as the set level ("not removable" = set type
   tapered or infinite); a disagreement gets a note (finite persistence, both sides, curved ground, friction).
Tolerances (1e-9 LP / rank): float64 round-off guards, own choice as kinematics (to confirm).
"""

import itertools

import numpy as np
from scipy.optimize import linprog

from kinematics import PHI_DEFAULT, mode_analysis, plane_normal, removable
from rock_blocks import dip_dipdir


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
    # D ~ 0 (sliding direction horizontal within round-off): no driving force, held without friction -> stable
    cls = "stable" if m["mode"] == "none" or fs == np.inf else ("key block" if fs < 1 else "potential key block")
    out.update(mode=m["mode"], label=label, faces=m["faces"], s=m["s"], N=m["N"], D=m["D"], fs=fs, cls=cls)
    return out


def analyse_sets(sets, free_faces, A=(0.0, 0.0, -1.0), tol=1e-9):
    """All 2^n JPs of the joint sets (codes in binary order "00..0" first) -> list of analyse_jp dicts."""
    return [analyse_jp(sets, "".join(c), free_faces, A, tol) for c in itertools.product("01", repeat=len(sets))]


# ---------------------------------------------------------------- E4b: E3 blocks (design item 7)

def set_orientations(disc, set_props=None, phi=PHI_DEFAULT):
    """{set id: (dip, dipdir, phi)}: mean upward normal of the set's planes (signs aligned to its first plane,
    vertical planes have either horizontal sign); phi = set_props[set][0] or the global phi."""
    N, sid = np.asarray(disc["normals"], float), np.asarray(disc["set_ids"], int)
    out = {}
    for s in sorted(set(sid.tolist())):
        n = N[sid == s]
        n = (n * np.sign(n @ n[0])[:, None]).sum(axis=0)
        out[s] = (*dip_dipdir(n), float((set_props or {}).get(s, (phi,))[0]))
    return out


def block_code(block, disc, sets):
    """JP code of a Block (design item 7) -> (code, both_sides set ids). sets: set_orientations dict."""
    ids = list(sets)
    area = np.zeros((len(ids), 2))  # face area above / below each set
    for f in block["faces"]:
        if f["label"] >= 0:
            i = ids.index(int(disc["set_ids"][f["label"]]))
            area[i, int(np.asarray(f["m"]) @ plane_normal(*sets[ids[i]][:2]) < 0)] += f["area"]
    code = "".join("x" if not a.any() else str(int(a[1] > a[0])) for a in area)
    return code, tuple(s for s, a in zip(ids, area) if a.all())


def _block_class(row, fs):
    if row["mechanism"] == "error":
        return "error"
    if not row["removable"]:
        return "not removable"
    if row["mode"] in ("single", "double") and fs is not None and row["mechanism"] in ("planar", "wedge", "stable"):
        return "key block" if fs < 1 else "potential key block"
    if row["mechanism"] in ("toppling", "ambiguous"):  # K3
        return "rotation" if row["mechanism"] == "toppling" else "unresolved"
    if row["mechanism"] != "stable":
        return "key block"
    return "potential key block" if row["mode"] in ("single", "double") else "stable"


def check_blocks(blocks, rows, disc, fs=None, set_props=None, phi=PHI_DEFAULT, A=(0.0, 0.0, -1.0)):
    """Key-block check of E3 blocks (design item 7). rows: kinematics.analyse_blocks(blocks, disc, ...) (same
    order or ids); fs: optional {block id: E5 FS}. -> one dict per block: id, code, both_sides, volume, cls,
    mechanism, mode, set_level (analyse_jp dict on the present sets, None without a slope face), agrees, note."""
    sets = set_orientations(disc, set_props, phi)
    by_id = {r["id"]: r for r in rows}
    out = []
    for b in blocks:
        row = by_id[b["id"]]
        code, both = block_code(b, disc, sets)
        cls = _block_class(row, (fs or {}).get(b["id"]))
        present = [s for s, c in zip(sets, code) if c != "x"]
        face = row.get("slope_face") or b.get("slope_face")
        sl = None if face is None or not present else analyse_jp(
            [sets[s] for s in present], code.replace("x", ""), [tuple(face)[:2]], A)
        set_cls = None if sl is None else ("not removable" if sl["type"] != "removable" else sl["cls"])
        note = ""
        if set_cls is not None and set_cls != cls and cls != "error":
            if cls == "not removable" and both:
                note = f"faces on both sides of set(s) {list(both)}: a slab or a step of a non-persistent joint"
            elif cls == "not removable":
                note = "the block's plane orientations differ from the set means"
            elif set_cls == "not removable":
                note = f"set level {sl['type']}: the real block is closed by finite joints / the local ground"
            elif row["mechanism"] in ("toppling", "sliding+toppling"):
                note = "toppling (not in set-level block theory)"
            else:
                note = "mode or friction differs (plane vs set-mean orientation, E3 facet / E5 strength vs set phi)"
        out.append(dict(id=b["id"], code=code, both_sides=both, volume=float(b["volume"]), cls=cls,
                        mechanism=row["mechanism"], mode=row["mode"], set_level=sl,
                        agrees=set_cls is not None and set_cls == cls, note=note))
    return out


def summary(checked):
    """Per-run table for the E4 GUI: one dict per JP code (sorted): code, n, volume (m3), counts {class: n},
    n_agree."""
    out = {}
    for c in checked:
        e = out.setdefault(c["code"], dict(code=c["code"], n=0, volume=0.0, counts={}, n_agree=0))
        e["n"] += 1
        e["volume"] += c["volume"]
        e["counts"][c["cls"]] = e["counts"].get(c["cls"], 0) + 1
        e["n_agree"] += bool(c["agrees"])
    return [out[k] for k in sorted(out)]
