"""E7a bolt catalogue (dev/DESIGN_E7.md 1; U30/U31): load, newer sheet wins, user overrides, design load, quote text.
Worked examples are exact (text / float equality, tolerance 1e-12 where stated)."""

import csv

import pytest

import bolt_catalogue as bc

HEAD = list(bc.COLUMNS)


def _write(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(HEAD)
        w.writerows(rows)
    return str(path)


def _find(cat, typ, maker="M"):
    return [r for r in cat if r["type"] == typ and r["maker"] == maker]


def test_shipped_catalogue_and_design_load():
    """31 shipped rows (DESIGN_E7_catalogue.md + 3 Split Set rows s89), unique bars; Minova R51N yield 630 kN (brochure p. 11);
    P_d = 0.7 x yield (U31, [PRE] Rockbolts p. 3), 1e-12."""
    cat = bc.load_catalogue(user="")
    assert len(cat) == 31
    r = _find(cat, "self-drilling hollow bar R51N", "Minova")[0]
    assert r["yield_kN"] == 630 and bc.design_load(r) == pytest.approx(441.0, abs=1e-12)
    priced = [r for r in cat if r["unit_price_per_m"] == r["unit_price_per_m"]]
    assert len(priced) == 5 and all(r["price_status"] == "indicative" and r["source_url"] and r["date"] for r in priced)
    assert all(r["price_status"] == "none" for r in cat if r not in priced)


@pytest.mark.parametrize("order", [0, 1])
def test_newer_sheet_wins(tmp_path, order):
    """Same bar on a 2021-10 brochure (yield 640) and a 2026-06-15 sheet (630): the newer wins in any file order (U31)."""
    rows = [["R51-800", "M", "51", "640", "800", "", "EUR", "old", "2021-10", ""],
            ["R51-800", "M", "51", "630", "800", "", "EUR", "new", "2026-06-15", ""]]
    cat = bc.load_catalogue(_write(tmp_path / "s.csv", rows[::-1] if order else rows), user="")
    assert len(cat) == 1 and cat[0]["yield_kN"] == 630 and cat[0]["source_url"] == "new"


def test_user_overrides_win(tmp_path):
    """User price overrides the shipped one (status "user"), empty user cells keep the shipped values, new bars are
    added (U30); a priced shipped bar the user did not touch stays "indicative"."""
    shipped = _write(tmp_path / "s.csv", [["A", "M", "32", "230", "280", "", "EUR", "u1", "2026-03", ""],
                                          ["B", "M", "25", "246", "270", "4.77", "EUR", "u2", "2026-07-01", ""]])
    user = _write(tmp_path / "u.csv", [["A", "M", "32", "", "", "18.5", "EUR", "", "", "my quote"],
                                       ["C", "N", "40", "600", "700", "30", "EUR", "", "2026-12-17", ""]])
    cat = bc.load_catalogue(shipped, user)
    a, b, c = _find(cat, "A")[0], _find(cat, "B")[0], _find(cat, "C", "N")[0]
    assert (a["unit_price_per_m"], a["price_status"], a["yield_kN"], a["source_url"], a["notes"]) == \
        (18.5, "user", 230.0, "u1", "my quote")
    assert b["price_status"] == "indicative" and c["price_status"] == "user" and c["yield_kN"] == 600


def test_user_file_path_and_round_trip(tmp_path, monkeypatch):
    """User file under %APPDATA%/DSE (as settings.json); save_user_rows -> load_catalogue gives the rows back."""
    monkeypatch.setenv("APPDATA", str(tmp_path))
    assert bc.user_path() == str(tmp_path / "DSE" / "bolt_catalogue_user.csv")
    shipped = _write(tmp_path / "s.csv", [["A", "M", "32", "230", "280", "", "EUR", "u1", "2026-03", ""]])
    bc.save_user_rows([dict(type="A", maker="M", diameter_mm=32.0, yield_kN=float("nan"), unit_price_per_m=9.0)])
    a = bc.load_catalogue(shipped)[0]
    assert a["unit_price_per_m"] == 9.0 and a["price_status"] == "user" and a["yield_kN"] == 230


def test_quote_request_text():
    """Plain text per maker (U30): maker, each bar with metres and count, EUR per metre asked."""
    t = bc.quote_request("Minova", [dict(type="R32N", diameter_mm=32, metres=123.45, count=12)], "Me", "Slope 4")
    assert t.startswith("To: Minova\n") and "Slope 4" in t and "- R32N, diameter 32 mm: 123.5 m, 12 bolts" in t
    assert "EUR per metre" in t and t.endswith("Me\n")


def test_excel_user_file_bom_semicolon_decimal_comma(tmp_path):
    """s74: a user file saved by Excel ("CSV UTF-8" BOM, ";" separator, "18,5" decimal comma, FR / DE locales) keeps
    its type column and price (before: BOM -> type "" for every row, and Set price rewrote the file without types);
    a file without a "type" column raises instead of being read as empty keys. Exact values."""
    shipped = _write(tmp_path / "s.csv", [["A", "M", "32", "230", "280", "", "EUR", "u1", "2026-03", ""]])
    user = tmp_path / "u.csv"
    user.write_text(";".join(HEAD) + "\nA;M;32;;;18,5;EUR;;2026-12-17;é\n", encoding="utf-8-sig")
    a = bc.load_catalogue(shipped, str(user))[0]
    assert (a["type"], a["unit_price_per_m"], a["price_status"], a["notes"]) == ("A", 18.5, "user", "é")
    bad = tmp_path / "bad.csv"
    bad.write_text("Typ,Hersteller\nA,M\n", encoding="utf-8")
    with pytest.raises(ValueError):
        bc._read(str(bad))
    empty = tmp_path / "e.csv"
    empty.write_text("", encoding="utf-8")
    assert bc._read(str(empty)) == []


def test_save_user_rows_replaces_whole_file(tmp_path):
    """s74: save writes a temp file then replaces the user file; no temp file is left behind."""
    path = tmp_path / "DSE" / "u.csv"
    bc.save_user_rows([dict(type="A", maker="M", diameter_mm="32", unit_price_per_m="9")], str(path))
    bc.save_user_rows([dict(type="B", maker="M", diameter_mm="25", unit_price_per_m="5")], str(path))
    assert [r["type"] for r in bc._read(str(path))] == ["B"] and not (tmp_path / "DSE" / "u.csv.tmp").exists()


def test_non_eur_price_converted_or_dropped(tmp_path, caplog):
    """U180: a USD row with rate_to_eur 0.9 -> 10 x 0.9 = 9 EUR/m (exact); a GBP row without a rate -> no price."""
    shipped = _write(tmp_path / "s.csv", [["A", "M", "32", "230", "280", "10", "usd", "", "2026-12", "", "0.9"],
                                          ["B", "M", "25", "246", "270", "5", "GBP", "", "2026-12", "", ""],
                                          ["C", "M", "40", "600", "700", "7", "EUR", "", "2026-12", "", ""]])
    cat = bc.load_catalogue(shipped, user="")
    a, b, c = _find(cat, "A")[0], _find(cat, "B")[0], _find(cat, "C")[0]
    assert (a["unit_price_per_m"], a["currency"]) == (pytest.approx(9.0, abs=1e-12), "EUR") and "USD" in a["notes"]
    assert b["unit_price_per_m"] != b["unit_price_per_m"] and b["price_status"] == "none"
    assert c["unit_price_per_m"] == 7.0 and "without rate_to_eur" in caplog.text
