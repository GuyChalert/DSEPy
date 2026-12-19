"""Bolt catalogue for E7 (dev/DESIGN_E7.md 1; SPEC E7, user answers U30/U31). Pure Python, no pycc / tkinter.

Shipped file data/bolt_catalogue.csv (sources: dev/DESIGN_E7_catalogue.md) + a user file that survives updates,
%APPDATA%/DSE/bolt_catalogue_user.csv (same folder as settings.json, gui_config._settings_path).
Same bar = same (type, maker, diameter_mm). Shipped duplicates: newest `date` wins (U31). User rows: non-empty
cells override, new bars are added (U30). Prices: "user", "indicative" (shipped, with source and date, U30) or "none".
Non-EUR prices (U180): converted with the row's own rate_to_eur (EUR per 1 unit of `currency`, no internet lookup);
without a valid rate the bar keeps no price ("none") and a warning is logged.
"""

import csv
import logging
import math
import os

log = logging.getLogger(__name__)

COLUMNS = ("type", "maker", "diameter_mm", "yield_kN", "ultimate_kN", "unit_price_per_m", "currency",
           "source_url", "date", "notes", "rate_to_eur", "kind", "bond_kN_per_m", "anchor_kN", "plate_kN", "permanent")
NUMERIC = ("diameter_mm", "yield_kN", "ultimate_kN", "unit_price_per_m", "rate_to_eur", "bond_kN_per_m", "anchor_kN",
           "plate_kN")
# Bolt kinds (1l-B, dev/DESIGN_E7.md 3.4). Friction bolts and expansion shells are temporary support unless the row
# says permanent=yes (Hoek PRE "Rockbolts and cables" pp. 8, 14: corrosion; U189).
KINDS = ("grouted_bar", "resin_bar", "hollow_bar", "strand", "split_set", "swellex", "expansion_shell")
FRICTION_KINDS = ("split_set", "swellex")
TEMPORARY_KINDS = FRICTION_KINDS + ("expansion_shell",)
_KIND_WORDS = (("split set", "split_set"), ("swellex", "swellex"), ("expansion", "expansion_shell"),
               ("resin", "resin_bar"), ("hollow", "hollow_bar"), ("self-drilling", "hollow_bar"),
               ("cable", "strand"), ("strand", "strand"))
SHIPPED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "bolt_catalogue.csv")
# Design load = factor x yield (U31). 0.7: installed working tension "approximately 70% of the capacity of the
# bolt" (Hoek, Practical Rock Engineering 2007, "Rockbolts and cables" p. 3, PDF p. 290). Own choice, to confirm U171.
LOAD_FACTOR = 0.7


def user_path():
    """User catalogue path (APPDATA/DSE, as gui_config._settings_path)."""
    base = os.environ.get("APPDATA") or os.environ.get("LOCALAPPDATA") or ""
    return os.path.join(base, "DSE", "bolt_catalogue_user.csv")


def _num(s):
    try:
        return float(s.replace(",", ".") if isinstance(s, str) else s)  # "4,77": decimal comma (Excel FR / DE)
    except (TypeError, ValueError):
        return math.nan


def _key(r):
    return (r["type"].strip(), r["maker"].strip(), round(_num(r["diameter_mm"]), 3))


def _read(path):
    """Rows of a catalogue CSV (COLUMNS as stripped text). Excel's "CSV UTF-8" BOM and ";" separator (FR / DE
    locales) are read; a file without a "type" column raises ValueError, so it is never rewritten with empty keys."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        head = f.readline()
        f.seek(0)
        reader = csv.DictReader(f, delimiter=";" if head.count(";") > head.count(",") else ",")
        if reader.fieldnames is not None and "type" not in reader.fieldnames:  # empty file: no rows
            raise ValueError(f"{path}: no 'type' column")
        return [{c: (r.get(c) or "").strip() for c in COLUMNS} for r in reader]


def load_catalogue(shipped=SHIPPED, user=None):
    """Merged catalogue -> list of dict (COLUMNS as text, NUMERIC as float (NaN if empty), price_status).
    user None -> user_path(); a missing user file is fine."""
    rows = {}
    for r in _read(shipped):
        k = _key(r)
        if k not in rows or r["date"] > rows[k]["date"]:  # ISO dates compare as text (U31: newer sheet wins)
            rows[k] = dict(r, price_status="indicative" if r["unit_price_per_m"] else "none")
    user = user_path() if user is None else user
    if user and os.path.exists(user):
        for r in _read(user):
            k = _key(r)
            base = rows.get(k, dict.fromkeys(COLUMNS, ""))
            new = dict(base, **{c: v for c, v in r.items() if v})
            new["price_status"] = ("user" if r["unit_price_per_m"] else
                                   base.get("price_status", "none") if new["unit_price_per_m"] else "none")
            rows[k] = new
    out = []
    for r in rows.values():
        r = dict(r, **{c: _num(r[c]) for c in NUMERIC})
        cur = r["currency"].upper()
        if cur not in ("", "EUR") and not math.isnan(r["unit_price_per_m"]):
            rate = r["rate_to_eur"]
            if rate > 0:  # NaN > 0 is False
                r["notes"] = (r["notes"] + "; " if r["notes"] else "") + \
                    f"{r['unit_price_per_m']:g} {cur} x {rate:g} EUR/{cur}"
                r.update(unit_price_per_m=r["unit_price_per_m"] * rate, currency="EUR")
            else:
                log.warning("bolt catalogue: %s %s %g mm priced in %s without rate_to_eur: no price",
                            r["type"], r["maker"], r["diameter_mm"], cur)
                r.update(unit_price_per_m=math.nan, price_status="none")
        r["kind"] = kind(r)
        out.append(r)
    return out


def save_user_rows(rows, path=None):
    """Write user rows (dicts with COLUMNS keys; missing keys empty) to the user file, creating its folder."""
    path = path or user_path()
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp"  # write then replace: a failed write never leaves the user's prices half written
    try:
        with open(tmp, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, COLUMNS, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow({c: "" if isinstance(r.get(c), float) and math.isnan(r[c]) else r.get(c, "")
                            for c in COLUMNS})
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def kind(row):
    """The row's `kind`, or one guessed from the type text (rows written before 1l-B have no kind)."""
    k = (row.get("kind") or "").strip().lower()
    if k:
        if k not in KINDS:
            raise ValueError(f"bolt catalogue: unknown kind {k!r} ({row.get('type')}); one of {KINDS}")
        return k
    t = row["type"].lower()
    return next((k for w, k in _KIND_WORDS if w in t), "grouted_bar")


def permanent(row):
    """False for temporary-only bars: permanent=no, or a TEMPORARY_KINDS kind without permanent=yes."""
    p = (row.get("permanent") or "").strip().lower()
    return p == "yes" if p in ("yes", "no") else kind(row) not in TEMPORARY_KINDS


def design_load(row, factor=LOAD_FACTOR):
    """P_d = factor x yield (kN) (U31); NaN if the row has no yield."""
    return factor * row["yield_kN"]


def quote_request(maker, items, sender="", project=""):
    """Plain-text quote request to one maker (U30). items: list of dict(type, diameter_mm, metres[, count]).
    Pure function: the user sends it."""
    lines = [f"To: {maker}", f"Subject: Request for quotation - rock bolts{' - ' + project if project else ''}", "",
             "Dear Sir or Madam,", "", "Please quote the following rock bolts (unit price in EUR per metre, "
             "excluding VAT):", ""]
    for it in items:
        n = f", {int(it['count'])} bolts" if it.get("count") else ""
        lines.append(f"- {it['type']}, diameter {it['diameter_mm']:g} mm: {it['metres']:.1f} m{n}")
    lines += ["", "Please also state couplers, nuts, plates and centralisers if needed, delivery time and cost, "
              "minimum order, and how long the offer is valid.", "", "Kind regards,", sender]
    return "\n".join(lines).rstrip() + "\n"
