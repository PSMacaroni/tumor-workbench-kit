import math
from datetime import date, timedelta

from tumorkit.model import INFERENCE, PLACEHOLDER, Entry, add_version, new_file
from tumorkit.workbench import labs_kinetics as k

NOW = "2026-01-01T00:00:00+00:00"


def day(n: int) -> str:
    return (date(2026, 1, 1) + timedelta(days=n)).isoformat()


def pts(*pairs, unit="U/mL"):   # (day, value) -> points as series() gives them
    return [{"date": day(d), "value": v, "unit": unit} for d, v in pairs]


def lab(analyte, d, v, unit="U/mL", low=None, high=None):   # a synthetic lab entry
    return Entry(kind="lab", name=analyte, date=d, workbench="labs", result=f"{v} {unit}",
                 details={"analyte": analyte, "value": v, "unit": unit, "low": low,
                          "high": high, "ref_source": "the lab report", "ref_cite": "",
                          "known": False, "reported": f"{v} {unit}"})


def treatment(name, start, end=None):
    return Entry(kind="treatment", name=name, date=start, end_date=end, details={})


def file_of(entries):
    return add_version(new_file("P-0001", "Synthetic", "breast", kind="synthetic", now=NOW),
                       entries, "synthetic values", now=NOW)


def test_an_exact_doubling_series_gives_its_doubling_time():
    s = k.summary(pts((0, 10), (10, 20), (20, 40)))
    fit = s["fit"]
    assert math.isclose(fit["slope_per_day"], math.log(2) / 10)
    assert math.isclose(fit["doubling_days"], 10) and fit["half_life_days"] is None
    lo, hi = fit["time_ci"]
    assert math.isclose(lo, 10) and math.isclose(hi, 10)  # a perfect fit: no spread
    assert fit["evidence"] == INFERENCE and fit["source"].kind == PLACEHOLDER
    assert s["change"] == 30 and s["change_pct"] == 300 and s["why_no_fit"] == ""


def test_a_halving_series_gives_its_half_life():
    fit = k.summary(pts((0, 80), (7, 40), (14, 20)))["fit"]
    assert math.isclose(fit["half_life_days"], 7) and fit["doubling_days"] is None


def test_a_constant_series_has_slope_zero_and_no_doubling_time():
    fit = k.summary(pts((0, 5), (10, 5), (20, 5)))["fit"]
    assert fit["slope_per_day"] == 0 and fit["doubling_days"] is None
    assert fit["half_life_days"] is None and fit["time_ci"] is None


def test_the_interval_is_the_hand_computed_t_interval():
    # ln values 0, 1, 1 at days 0, 7, 14: slope 7/98, residual sum 1/6, one degree of freedom
    fit = k.summary(pts((0, 1.0), (7, math.e), (14, math.e)))["fit"]
    assert math.isclose(fit["slope_per_day"], 1 / 14)
    half = 12.706 * math.sqrt((1 / 6) / 98)
    lo, hi = fit["slope_ci"]
    assert math.isclose(lo, 1 / 14 - half) and math.isclose(hi, 1 / 14 + half)
    assert fit["time_ci"][1] is None  # the slope's interval reaches below zero: no upper bound


def test_two_points_or_a_short_span_give_no_fit():
    s = k.summary(pts((0, 10), (30, 20)))
    assert s["fit"] is None and "at least 3" in s["why_no_fit"]
    s = k.summary(pts((0, 10), (5, 20), (13, 40)))
    assert s["fit"] is None and "13 days" in s["why_no_fit"]
    assert k.summary([])["fit"] is None and k.summary(None)["n"] == 0
    assert k.summary(5)["n"] == 0 and k.baseline_band("text") is None
    assert k.baseline_band(pts((0, 1), (1, 2), (2, 3)), before=5) is None
    assert k.baseline_band(pts((0, 1), (1, 2), (2, 3)), before="soon") is None


def test_a_zero_value_is_left_out_of_the_fit_and_said():
    s = k.summary(pts((0, 0), (10, 10), (20, 20), (30, 40)))
    assert "1 value of zero or below" in s["left_out"]
    assert s["fit"]["n"] == 3 and math.isclose(s["fit"]["doubling_days"], 10)
    assert s["nadir"] == {"date": day(0), "value": 0} and s["from_nadir_pct"] is None


def test_nadir_peak_and_change_from_the_nadir():
    s = k.summary(pts((0, 50), (20, 20), (40, 30)))
    assert s["first"]["value"] == 50 and s["latest"] == {"date": day(40), "value": 30}
    assert s["nadir"] == {"date": day(20), "value": 20} and s["peak"]["value"] == 50
    assert s["change"] == -20 and s["from_nadir_pct"] == 50


def test_bad_points_are_refused_and_counted():
    bad = [{"date": day(0), "value": math.nan}, {"date": day(1), "value": math.inf},
           {"date": "soon", "value": 3}, {"date": day(2), "value": "6,500"},
           {"date": day(3), "value": True}, "not a point"]
    s = k.summary(bad + pts((0, 10), (10, 20), (20, 40)))
    assert s["n"] == 3 and s["refused"].startswith("6 values") and s["fit"]


def test_mixed_units_split_the_series_and_the_summary_refuses_them():
    f = file_of([lab("Marker X", "2026-01-05", 10, "U/mL"), lab("Marker X", "2026-02-05", 12,
                                                                 "U/mL"),
                 lab("Marker X", "2026-03-05", 3, "ng/mL"), lab("Marker X", "2026-04-05", 4,
                                                                "ng/mL")])
    s = k.series(f, "Marker X")
    assert [p["value"] for p in s] == [3, 4] and {p["unit"] for p in s} == {"ng/mL"}
    assert "2 earlier values in U/mL left out" in s[0]["split"]
    mixed = k.summary(pts((0, 1), (20, 2)) + pts((40, 3), unit="ng/mL"))
    assert mixed["fit"] is None and "more than one unit" in mixed["why_no_fit"]
    assert k.series(f, "not here") == [] and k.series(f, ["a", "list"]) == []
    assert k.moves_together(f, ["x"], "Marker X") is None


def test_one_unit_and_undated_values_leave_the_series_whole():
    f = file_of([lab("Marker X", "2026-01-05", 10), lab("Marker X", None, 99),
                 lab("Marker X", "2026-02-05", 12)])
    s = k.series(f, "Marker X")
    assert [p["value"] for p in s] == [10, 12] and s[0]["split"] == ""


def windows_file():
    return file_of([
        lab("A", "2026-02-10", 50), lab("A", "2026-03-15", 30), lab("A", "2026-04-10", 20),
        lab("A", "2026-04-25", 25), lab("A", "2026-05-20", 40),
        lab("B", "2026-01-01", 7),     # 59 days before the start: no baseline
        treatment("Drug one", "2026-03-01", "2026-05-01"),
        treatment("Drug two", "2026-06-01")])


def test_windows_give_the_baseline_the_nadir_on_treatment_and_the_first_value_after():
    one, two = k.windows(windows_file())
    assert (one["name"], one["start"], one["end"]) == ("Drug one", "2026-03-01", "2026-05-01")
    a = one["analytes"]["A"]
    assert a["baseline"]["value"] == 50 and a["nadir"]["value"] == 20
    assert a["after"]["value"] == 40 and a["after_note"] == ""
    b = one["analytes"]["B"]
    assert b["baseline"] is None and "placeholder" in b["baseline_note"]
    assert one["source"].kind == PLACEHOLDER and "30 days" in one["source"].cite
    assert two["end"] == "ongoing" and two["analytes"]["A"]["after"] is None
    assert "ongoing" in two["analytes"]["A"]["after_note"]
    assert two["analytes"]["A"]["baseline"]["value"] == 40  # 12 days before the start


def test_a_value_on_the_start_day_is_the_baseline():
    f = file_of([lab("A", "2026-03-01", 9), lab("A", "2026-03-10", 4),
                 treatment("Drug", "2026-03-01")])
    [w] = k.windows(f)
    assert w["analytes"]["A"]["baseline"]["value"] == 9 and w["analytes"]["A"]["nadir"][
        "value"] == 4


def test_a_withdrawn_or_undated_treatment_has_no_window():
    f = file_of([lab("A", "2026-03-01", 9), treatment("Drug", "2026-03-01"),
                 Entry(kind="treatment", name="Undated", details={})])
    g = add_version(f, withdraw=["e0002"], event="wrong line", now=NOW)
    assert [w["name"] for w in k.windows(f)] == ["Drug"] and k.windows(g) == []


def test_baseline_band_needs_three_values_before_the_date():
    p = pts((0, 10), (10, 14), (20, 12), (60, 40))
    band = k.baseline_band(p, before=day(20))
    assert (band["median"], band["low"], band["high"], band["n"]) == (12, 10, 14, 3)
    assert band["from"] == day(0) and band["to"] == day(20)
    assert band["source"].kind == PLACEHOLDER
    assert k.baseline_band(p, before=day(10)) is None
    assert k.baseline_band(p)["n"] == 4 and k.baseline_band([]) is None
    assert k.baseline_band(pts((0, 1), (1, 2)) + pts((2, 3), unit="ng/mL")) is None


def pair_file(a_values, b_values, gap=1):
    return file_of([lab("A", day(30 * i), v) for i, v in enumerate(a_values)]
                   + [lab("B", day(30 * i + gap), v) for i, v in enumerate(b_values)])


def test_moves_together_needs_four_shared_dates_within_three_days():
    m = k.moves_together(pair_file([1, 2, 3, 4], [10, 20, 30, 40]), "A", "B")
    assert m["n"] == 4 and math.isclose(m["rho"], 1.0) and m["evidence"] == INFERENCE
    assert m["source"].kind == PLACEHOLDER and "4 shared dates" in m["text"]
    assert k.moves_together(pair_file([1, 2, 3], [10, 20, 30]), "A", "B") is None
    assert k.moves_together(pair_file([1, 2, 3, 4], [10, 20, 30, 40], gap=4), "A", "B") is None
    assert k.moves_together(pair_file([1, 1, 1, 1], [10, 20, 30, 40]), "A", "B") is None
    assert k.moves_together(pair_file([1, 2, 3, 4], [10, 20, 30, 40]), "A", "A") is None


def test_no_leader_is_named_below_eight_lagged_pairs():
    # B repeats A's previous value, but 4 lagged pairs are too few to tell it from chance
    m = k.moves_together(pair_file([1, 4, 2, 5, 3], [0, 1, 4, 2, 5]), "A", "B")
    assert m["lead"] is None and m["lagged_n"] == 4 and m["lead_days"] is None
    assert math.isclose(m["rho_a_first"], 1.0)
    assert "too few shared dates to say whether one leads (4 lagged pairs" in m["text"]


def test_the_leader_is_the_one_whose_values_the_other_follows_a_step_later():
    a = [1, 4, 2, 5, 3, 8, 6, 9, 7, 10]
    m = k.moves_together(pair_file(a, [0] + a[:-1]), "A", "B")
    assert m["lagged_n"] == 9 and m["lead"] == "A" and m["lead_days"] == 30
    assert m["rho_a_first"] > abs(m["rho"]) and "A leads by a median 30 days" in m["text"]


def test_the_baseline_window_edge_is_30_days():
    def f(days_before):
        return file_of([lab("A", day(60 - days_before), 5), treatment("Drug", day(60))])
    assert k.windows(f(30))[0]["analytes"]["A"]["baseline"]["value"] == 5
    assert k.windows(f(31))[0]["analytes"]["A"]["baseline"] is None


def test_ties_share_their_rank():
    assert k._ranks([3, 1, 3, 2]) == [3.5, 1.0, 3.5, 2.0]
