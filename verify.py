#!/usr/bin/env python3
"""Recompute the numbers in "Ten probable duplicate entries in the CNEOS fireball database".

python3 verify.py             check the paper against the files in data/
python3 verify.py --figures   also redraw the figures
"""

import argparse
import csv
import json
import sys
import textwrap
from collections import Counter
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import obspy
from obspy.geodetics import gps2dist_azimuth

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

HOUR, DAY = 3600, 86400  # seconds
LISTS = 10000  # shuffled lists of each kind
FLASH = datetime(2017, 10, 9, 12, 51, 48)
REPORT = "2017.282.004632"  # report filed under 9 October 2017, 00:46:32
ATLANTIC = (1.9, -20.6)  # listed position of the fireball of March 2022
NIGHTS = {"24 March": datetime(2022, 3, 24, 3, 43, 42), "25 March": datetime(2022, 3, 25, 3, 43, 41)}

results = []


def check(label, passed):
    results.append(bool(passed))
    text = f"[{'PASS' if passed else 'FAIL'}] {label}"
    print(textwrap.fill(text, 110, initial_indent="  ", subsequent_indent=" " * 9, break_on_hyphens=False))


def rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def seconds(date):
    return (datetime.fromisoformat(date) - datetime(1970, 1, 1)).total_seconds()


def geodesic(a, b):
    """Distance in km and initial bearing in degrees from a to b on the WGS84 ellipsoid."""
    metres, bearing, _ = gps2dist_azimuth(a[0], a[1], b[0], b[1])
    return metres / 1000, bearing


# ------------------------------------------------------------------ Section 2


def cneos(copy):
    """One copy of the list as arrays, north and east positive, nan where the list gives nothing."""
    table = json.loads((DATA / f"cneos_{copy}.json").read_text())
    entries = [dict(zip(table["fields"], r)) for r in table["data"]]
    number = lambda key: np.array([np.nan if e[key] is None else float(e[key]) for e in entries])
    sign = lambda key, plus: np.array([1 if e[key] == plus else -1 for e in entries])
    return {
        "date": np.array([e["date"] for e in entries]),
        "t": np.array([seconds(e["date"]) for e in entries]),
        "lat": number("lat") * sign("lat-dir", "N"),
        "lon": number("lon") * sign("lon-dir", "E"),
        "altitude": number("alt"),
        "speed": number("vel"),
        "energy": number("energy"),
        "impact": number("impact-e"),
    }


def section_data():
    print("Section 2. The list, its older copies and the light-curve reports")
    now = cneos("2026-12-24")
    count = [len(now["t"])] + [int(np.isfinite(now[k]).sum()) for k in ("lat", "altitude", "speed")]
    check(
        "%d entries on 24 December 2026, %d with a position, %d with an altitude, %d with a speed"
        % tuple(count),
        count == [1074, 888, 602, 363],
    )
    archive = rows("archived_copies.csv")
    copies = [r["copy_ut"][:10] for r in archive]
    pages = [r["copy_ut"][:10] for r in archive if "api" not in r["address"]]
    check(
        f"{len(copies)} archived copies from {copies[0]} to {copies[-1]}, the {len(pages)} up to {pages[-1]}"
        " as web pages",
        (len(copies), copies[0], copies[-1]) == (39, "2013-09-10", "2026-10-07")
        and (pages, pages[-1]) == (copies[:16], "2016-09-25"),
    )
    index = json.loads((DATA / "cneos_report_index.json").read_text())
    reports = {r["peak_date"].strip(): r["filename_txt"] or r["filename"] for r in index}
    numerical = sum(name.endswith(".txt") for name in reports.values())
    check(
        f"{len(reports)} light-curve reports, {numerical} as numbers and {len(reports) - numerical} as"
        f" pictures, the newest for {max(reports)}",
        (len(reports), numerical, max(reports)) == (969, 818, "2024-06-03 01:13:51"),
    )
    covered = [str(d) for d in now["date"] if d <= max(reports)]
    missing = [d for d in covered if d not in reports]
    check(
        f"{len(covered)} entries up to that date, {len(missing)} of them without a report, "
        f"{len(covered) - len(missing)} with one",
        (len(covered), len(missing)) == (996, 27),
    )
    return now, reports, missing, len(covered)


# ------------------------------------------------------------------ Section 3


def off(gap, period):
    """Distance of a time difference from the nearest whole number of periods, in seconds."""
    return np.minimum(gap % period, period - gap % period)


def pair_rule(e, i, j, longest=DAY):
    """The rule of Section 3.1 for the entries i and j; `longest` limits the gap if a position is missing."""
    gap = np.abs(e["t"][i] - e["t"][j])
    hours, days = off(gap, HOUR) <= 2, off(gap, DAY) <= 2
    lat, lon = e["lat"], e["lon"]
    place = (np.abs(lat[i] - lat[j]) <= 0.15) & (np.abs(lon[i] - lon[j]) <= 0.15)
    mirrored = np.abs(np.abs(lat[i]) - np.abs(lat[j])) <= 0.15
    mirrored &= np.abs(np.abs(lon[i]) - np.abs(lon[j])) <= 0.15
    unknown = np.isnan(lat[i]) | np.isnan(lat[j])
    energy = np.abs(np.log(e["energy"][i] / e["energy"][j])) <= np.log(1.1)
    near = (gap >= HOUR - 2) & (gap <= longest + 2)
    return (mirrored & days) | (place & hours) | (unknown & energy & hours & near)


def combinations(e):
    return np.triu_indices(len(e["t"]), 1)


def dates(e, i, j, found):
    return {frozenset((str(e["date"][a]), str(e["date"][b]))) for a, b in zip(i[found], j[found])}


def read_pairs(now):
    """The two rows of each pair from pairs.csv, the entry without a report first, compared with the list."""
    table, agree = {}, True
    for r in rows("pairs.csv"):
        table.setdefault(int(r["pair"]), []).append(r)
    columns = {
        "latitude_deg": "lat",
        "longitude_deg": "lon",
        "altitude_km": "altitude",
        "speed_km_s": "speed",
        "radiated_energy_1e10_J": "energy",
        "impact_energy_kt": "impact",
    }
    for k, both in table.items():
        for r in both:
            n = list(now["date"]).index(r["time_ut"])
            for name, key in columns.items():
                agree &= bool(np.isclose(float(r[name] or "nan"), now[key][n], equal_nan=True))
            cells = [r[name] or "-" for name in columns]
            print(
                "    %2s  %s  %5s %6s  %4s km  %4s km/s  %5s x 10^10 J  %5s kt  right: %s"
                % (k if r is both[0] else "", r["time_ut"], *cells, r["right_entry"])
            )
    check("pairs.csv holds ten pairs and agrees with the list in every value", len(table) == 10 and agree)
    return table


def times(table):
    return {k: frozenset(r["time_ut"] for r in both) for k, both in table.items()}


def section_search(now):
    print("\nSection 3.1. Search (the ten pairs, first line: no report, second line: with a report)")
    table = read_pairs(now)
    ten = times(table)
    i, j = combinations(now)
    found = dates(now, i, j, pair_rule(now, i, j))
    check(
        f"the rule finds {len(found)} pairs in the list, all but numbers 6 and 9",
        len(found) == 8 and found == {ten[k] for k in ten if k not in (6, 9)},
    )
    first, second = np.array(
        [[list(now["date"]).index(r["time_ut"]) for r in both] for both in table.values()]
    ).T
    clock = off(np.abs(now["t"][first] - now["t"][second]), HOUR) <= 1
    place = np.all([now[k][first] == now[k][second] for k in ("lat", "lon")], axis=0)
    given = np.isfinite(now["lat"][first])
    check(
        f"minute and second agree within 1 s in {clock.sum()} of the {len(table)} pairs, the position in"
        f" {place.sum()} of the {given.sum()} that have one, and one or both in every pair",
        (clock.sum(), place.sum(), given.sum()) == (9, 6, 7) and (clock | place).all(),
    )
    a, b = (list(now["date"]).index(r["time_ut"]) for r in table[9])
    apart = timedelta(seconds=float(now["t"][a] - now["t"][b]))
    check(
        f"pair 9: same position and energy, {apart} apart on one day",
        str(apart) == "12:05:16" and all(now[k][a] == now[k][b] for k in ("lat", "lon", "energy")),
    )
    may = cneos("2025-05-28")
    p, q = combinations(may)
    days = off(np.abs(may["t"][p] - may["t"][q]), DAY) <= 2
    longer = dates(may, p, q, pair_rule(may, p, q, 61.5 * DAY) & days & np.isnan(may["lat"][p]))
    check(
        "pair 6: the only one in the copy of 28 May 2025 if entries without a position may lie two months"
        " apart",
        longer == {ten[6]},
    )
    return table, may


def wider_comparison(now, table, missing):
    """Agreement in any two of position (0.2 degrees, whatever the signs), energy (a tenth) and clock time
    (2 s, or minute and second alone for entries less than three days apart)."""
    i, j = combinations(now)
    ten = times(table)
    gap = np.abs(now["t"][i] - now["t"][j])
    size = [np.abs(np.abs(now[k][i]) - np.abs(now[k][j])) for k in ("lat", "lon")]
    place = np.maximum(*size) < 0.25
    clock = (off(gap, DAY) <= 2) | (off(gap, HOUR) <= 2) & (gap < 3 * DAY)
    energy = np.abs(np.log(now["energy"][i] / now["energy"][j])) < np.log(1.1001)
    alike = dates(now, i, j, place.astype(int) + clock + energy >= 2)
    others = alike - set(ten.values())
    check(
        f"of {len(i):,} combinations {len(alike)} agree in two of position, energy and clock time,"
        f" {len(alike) - len(others)} of them in Table 1",
        (len(i), len(alike), len(others)) == (576201, 12, 3),
    )
    for p in sorted(map(sorted, others)):
        print("    not in Table 1: " + " and ".join(p))
    check(f"in these {len(others)} both entries have a report", not set(missing) & set().union(*others))
    same = np.abs(now["lat"][i] - now["lat"][j]) <= 0.15
    same &= off(np.abs(now["lon"][i] - now["lon"][j]), 360) <= 0.15
    only = sorted(map(sorted, dates(now, i, j, same) - alike))
    check(
        "only the position is shared by "
        + " and by ".join(f"{a[:10]} and {b[:10]}" for a, b in only)
        + ", all with a report",
        len(only) == 2 and not set(missing) & set().union(*only),
    )
    single = set(missing) - set().union(*ten.values())
    check(
        f"none of the {len(single)} other entries without a report is among them",
        len(single) == 17 and not single & set().union(*alike),
    )


def same_pictures(now):
    a, b = (list(now["date"]).index(d) for d in ("1995-01-04 04:16:17", "1996-12-17 04:16:17"))
    d = geodesic((now["lat"][a], now["lon"][a]), (now["lat"][b], now["lon"][b]))[0]
    check(
        f"4 January 1995 and 17 December 1996: same clock time and energy, positions {d:.0f} km apart",
        now["energy"][a] == now["energy"][b] == 4.1 and round(d) == 4333,
    )
    pictures = rows("report_pictures.csv")
    count = Counter(p["sha256"] for p in pictures)
    shared = [p["report"] for p in pictures if count[p["sha256"]] > 1]
    check(
        f"{len(pictures)} pictures in {len({p['report'] for p in pictures})} reports, {len(shared) // 2} of"
        " them in two reports: "
        + " and ".join(sorted(set(shared))),
        len(pictures) == 258 and sorted(shared) == ["1995.004.041617.pdf"] * 2 + ["1996.352.041617.pdf"] * 2,
    )


def deal(e, rng, lists=LISTS):
    """Pairs in lists with the same times, but positions and energies dealt out again among the entries."""
    i, j = combinations(e)
    near = off(np.abs(e["t"][i] - e["t"][j]), HOUR) <= 2
    i, j, placed, count = i[near], j[near], np.where(np.isfinite(e["lat"]))[0], []
    for _ in range(lists):
        new = {**e, "lat": e["lat"].copy(), "lon": e["lon"].copy(), "energy": rng.permutation(e["energy"])}
        order = rng.permutation(placed)
        new["lat"][placed], new["lon"][placed] = e["lat"][order], e["lon"][order]
        count.append(pair_rule(new, i, j).sum())
    return np.array(count)


def retime(e, rng, longest=DAY, whole_days=False):
    """Pairs in lists with the same dates, positions and energies, but random times of day."""
    i, j = combinations(e)
    date = e["t"] // DAY * DAY
    size = [np.abs(np.abs(e[k][i]) - np.abs(e[k][j])) for k in ("lat", "lon")]
    likely = (np.maximum(*size) <= 0.15) | np.isnan(size[0]) & (np.abs(date[i] - date[j]) <= longest + DAY)
    i, j, count = i[likely], j[likely], []
    for _ in range(LISTS):
        new = {**e, "t": date + rng.integers(0, DAY, len(date))}
        found = pair_rule(new, i, j, longest)
        if whole_days:
            found &= off(np.abs(new["t"][i] - new["t"][j]), DAY) <= 2
        count.append(found.sum())
    return np.array(count)


def section_chance(now, may, table):
    print(f"\nSection 3.2. The same rule in shuffled lists ({LISTS:,} of each kind)")
    rng = np.random.default_rng(20261224)
    single = ~np.isin(now["date"], [both[0]["time_ut"] for both in table.values()])
    n = deal(now, rng)
    check(
        f"positions and energies dealt out again: {n.mean():.2f} pairs on average, at most {n.max()}",
        (round(n.mean(), 2), n.max()) == (0.14, 3),
    )
    one = {k: v[single] for k, v in now.items()}
    n = np.concatenate([deal(one, rng), deal(one, np.random.default_rng(1), 4 * LISTS)])
    check(
        f"the same without the ten entries that lack a report: {n.mean():.3f} pairs on average",
        round(n.mean(), 3) == 0.003,
    )
    n = retime(now, rng)
    check(
        f"random times of day: {n.mean():.3f} pairs on average, at most {n.max()}",
        (round(n.mean(), 3), n.max()) == (0.016, 2),
    )
    n = (retime(may, rng, 61.5 * DAY, whole_days=True) > 0).sum()
    check(f"random times of day: a pair like number 6 in {n} of {LISTS:,} lists", n == 65)


def section_reports(table, reports, missing, covered, may):
    print("\nSection 3.3. Reports and origin of the pairs")
    named = all(reports.get(both[1]["time_ut"]) == both[1]["light_curve_report"] for both in table.values())
    without = sum(both[0]["time_ut"] in missing for both in table.values())
    check(
        f"in all {len(table)} pairs one entry has a report and the other has none",
        named and without == len(table) == 10,
    )
    share = 20 * (1 - len(missing) / covered) ** 2
    check(
        f"two entries taken at random would both have one in {share:.0f} of 20 cases",
        round(share) == 19,
    )
    index = json.loads((DATA / "cneos_report_index_2024-06-12.json").read_text())
    early = {r["peak_date"] for r in index}
    listed = int((may["date"] <= max(early)).sum())
    had = [[k for k, both in table.items() if both[n]["time_ut"] in early] for n in (0, 1)]
    check(
        f"before the revision {len(early)} of {listed} entries up to {max(early)[:10]} had a report,"
        f" {len(had[0]) or 'none'} of the ten without one today, the other entry in"
        f" pairs {' and '.join(map(str, had[1]))}",
        (len(early), listed, max(early)[:10]) == (853, 929, "2022-08-21")
        and early <= set(may["date"])
        and had == [[], [4, 6]],
    )


def section_origin(may, table, reports):
    june = cneos("2025-06-29")
    gap = np.abs(may["t"][:, None] - june["t"][None, :])
    after, shift = june["date"][gap.argmin(1)], gap.min(1)
    kept, moved, second = (shift == 0).sum(), (shift > 0).sum(), (shift == 1).sum()
    most = np.ceil(shift.max() / 60)
    check(
        f"revision of June 2025: of {len(shift)} entries {kept} kept their time and {moved} moved, {second}"
        f" of them by 1 s and none by more than {most:.0f} minutes",
        (len(shift), kept, moved, second, most) == (1022, 824, 198, 155, 22)
        and len(set(after)) == len(shift),
    )
    before, since = (sum(str(d) in reports for d in when[shift > 0]) for when in (may["date"], after))
    check(
        f"{before or 'none'} of the moved entries stood at the time of a present report before, {since} did"
        " so afterwards",
        (before, since) == (0, 197),
    )
    old, new = (
        next((e["lat"][n], e["lon"][n]) for n, d in enumerate(e["date"]) if d.startswith("2014-01-08"))
        for e in (may, june)
    )
    d = geodesic(old, new)[0]
    check(  # the position in the report is quoted by Fernando et al. (2024)
        f"8 January 2014: moved by {d:.0f} km from {-old[0]} S, {old[1]} E to {-new[0]} S, {new[1]} E, the"
        " position in its report",
        (old, new, round(d)) == ((-1.3, 147.6), (-1.2, 147.1), 57),
    )
    added = [str(d) for d, t in zip(june["date"], june["t"]) if np.abs(may["t"] - t).min() > HOUR]
    older = [d for d in added if d < "2025"]
    paired = [d for d in older if any(d == r["time_ut"] for both in table.values() for r in both)]
    check(
        f"{len(added)} entries were added, {len(older)} for fireballs before 2025, all {len(older)} at the"
        f" time of a report and {len(paired)} of them in the pairs",
        (len(added), len(older), len(paired)) == (15, 12, 8) and all(d in reports for d in older),
    )
    history = {}
    for r in rows("entry_history.csv"):
        history.setdefault(r["entry_ut"], []).append(r)
    first = {k: [history[r["time_ut"]][0]["first_copy"] for r in both] for k, both in table.items()}
    late = [
        k
        for k, (without, with_report) in first.items()
        if without < "2025-06" and with_report == "2025-06-29"
    ]
    check(
        "the entry with the report is first seen on 29 June 2025, the other before, in pairs "
        + ", ".join(map(str, late)),
        late == [1, 2, 3, 5, 7, 8, 9, 10],
    )
    values = ("latitude_deg", "longitude_deg", "altitude_km", "radiated_energy_1e10_J", "impact_energy_kt")
    early, again = history["2008-05-15 11:29:55"]
    march = history["2008-03-15 11:29:55"][0]
    check(
        f"pair 4: 15 May entered on {early['date_received'][:10]}, 15 March on {march['date_received'][:10]}"
        " with the same values",
        (early["date_received"][:10], march["date_received"][:10]) == ("2015-07-29", "2015-08-14")
        and all(early[v] == march[v] for v in values),
    )
    copies = [r["copy_ut"][:10] for r in rows("archived_copies.csv")]
    alone = [c for c in copies if early["last_copy"] < c < again["first_copy"]]
    years = (seconds(alone[-1]) - seconds(alone[0])) / DAY / 365.25
    check(
        f"15 May stands in the copies up to {early['last_copy']} and again from {again['first_copy']}, those"
        f" of {years:.1f} years between hold 15 March alone",
        (early["last_copy"], again["first_copy"]) == ("2016-06-17", "2022-03-28")
        and round(years, 1) == 5.4
        and march["last_copy"] > alone[-1],
    )
    a, b = (history[r["time_ut"]][0] for r in table[6])
    minutes = np.ceil((seconds(a["date_received"]) - seconds(b["date_received"])) / 60)
    check(
        f"pair 6: both entered on {b['date_received'][:10]} within {minutes:.0f} minutes, with equal energies"
        f" up to the copy of {b['last_copy']}",
        (minutes, b["date_received"][:10], b["last_copy"]) == (3, "2016-07-19", "2025-05-28")
        and a["impact_energy_kt"] == b["impact_energy_kt"],
    )


# ------------------------------------------------------------------ Section 4


def smooth(light):
    """Running mean over 20 ms of a light curve in steps of 5 ms, padded by four steps."""
    return np.convolve(np.pad(light, 4), np.ones(4) / 4, "same")


def lowest(share):
    """Function giving the median of the lowest `share` of the values of a light curve, of three at least."""
    return lambda light: np.median(np.sort(light)[: max(3, int(share * len(light)))])


def report_curves(background=lowest(0.3), smoothed=True):
    """Light curves of all reports with numbers, above their background and smoothed."""
    file = np.load(DATA / "report_light_curves.npz")
    parts = np.split(file["light"].astype(float), np.cumsum(file["steps"])[:-1])
    curves = {str(name): light - background(light) for name, light in zip(file["report"], parts)}
    return {name: smooth(light) for name, light in curves.items()} if smoothed else curves


def main_glow(ms, energy):
    """Start in ms and smoothed light of a flash, from its brightest frame out to gaps of more than 50 ms."""
    frame, where = np.unique(ms, return_inverse=True)
    light = np.bincount(where, energy)
    group = np.r_[0, np.cumsum(np.diff(frame) > 50)]
    glow = group == group[light.argmax()]
    start = int(frame[glow][0])
    return start, smooth(np.bincount((frame[glow] - start) // 5, light[glow]))


def goes16():
    """Time in ms after 12:51:48 UT, latitude, longitude and energy of the detections of 9 October 2017."""
    lines = (DATA / "goes16_2017-10-09_125148.csv").read_text().splitlines()
    table = np.array([s.split(",") for s in lines if s[:1].isdigit()], float)
    return table[:, 0].astype(int) - int(1000 * seconds(str(FLASH))), table[:, 2], table[:, 1], table[:, 3]


def match(report, flash):
    """Best correlation of two light curves over all shifts that keep the peak of the flash inside the report,
    with zero light outside both curves, and that shift in steps."""
    a, b = len(report), len(flash)
    shift = np.arange(-b, a + 1)
    size = np.maximum(a, shift + b) - np.minimum(0, shift)
    product = np.correlate(np.pad(report, b), flash, "valid") - report.sum() * flash.sum() / size
    spread = ((report**2).sum() - report.sum() ** 2 / size) * ((flash**2).sum() - flash.sum() ** 2 / size)
    peak = shift + flash.argmax()
    value = np.where((peak >= 0) & (peak < a), product / np.sqrt(spread), -1)
    return value.max(), int(shift[value.argmax()])


def maxima(light):
    """Steps at which a curve is highest within 45 ms on either side and above a fifth of its maximum."""
    high = [k for k in range(9, len(light) - 9) if light[k] == light[k - 9 : k + 10].max()]
    return np.array([k for k in high if light[k] > light.max() / 5])


def quoted_infrasound(site):
    """Arrivals of 9 October 2017 at two stations, quoted from Ott et al. (2021), and the listed position."""
    names, away, aside, speed, hours = [], [], [], [], []
    for r in rows("infrasound_2017-10-09.csv"):
        d, bearing = geodesic((float(r["latitude_deg"]), float(r["longitude_deg"])), site)
        arrival = seconds(r["signal_start_ut"])
        names.append(r["station"])
        away.append(round(d))
        aside.append(abs(bearing - float(r["back_azimuth_deg"])))
        speed.append(round(d / (arrival - seconds(str(FLASH))), 2))
        hours.append((arrival - seconds("2017-10-09 00:46:32")) / HOUR)
    check(
        "infrasound at %s and %s, %d and %d km away: mean speeds of %.2f and %.2f km/s from 12:51:48"
        % (*names, *away, *speed),
        (away, speed) == ([517, 1132], [0.31, 0.31]),
    )
    check(
        f"it came from within {np.ceil(max(aside)):.0f} degrees of the listed position and would have taken"
        f" {min(hours):.1f} hours or more from 00:46:32",
        max(aside) <= 5 and min(hours) > 12,
    )


def section_bolivia(now):
    print("\nSection 4.2. 9 October 2017: the report of 00:46:32 and the flash of 12:51:48")
    ms, lat, lon, energy = goes16()
    centre = np.average(lat, weights=energy), np.average(lon, weights=energy)
    n = list(now["date"]).index(str(FLASH))
    site = now["lat"][n], now["lon"][n]
    quoted_infrasound(site)
    d = geodesic(site, centre)[0]
    check(
        f"GOES-16: {len(ms)} detections from {ms.min() / 1000:.1f} to {ms.max() / 1000:.1f} s after 12:51:48"
        f" at {-centre[0]:.1f} S {-centre[1]:.1f} W, {d:.0f} km from the listed position",
        (len(ms), round(ms.min() / 1000, 1), round(ms.max() / 1000, 1), round(d)) == (430, 0.2, 1.5, 64),
    )
    curves = report_curves()
    start, flash = main_glow(ms, energy)
    value = {name: match(curve, flash)[0] for name, curve in curves.items()}
    best, second = sorted(value, key=value.get, reverse=True)[:2]
    check(
        f"the report of 00:46:32 matches the flash with {value[REPORT]:.2f}, the best of {len(value)}"
        f" reports, the next reaches {value[second]:.2f}",
        best == REPORT and (len(value), round(value[best], 2), round(value[second], 2)) == (818, 0.93, 0.89),
    )
    raw = report_curves(lambda light: 0, smoothed=False)[REPORT]
    share = lowest(0.3)(raw) / raw.max()
    first, last = lambda light: np.median(light[:5]), lambda light: np.median(light[-5:])
    trials = []
    for background in (lambda light: 0, lowest(0.1), lowest(0.5), first, last):
        trial = [
            match(curve, flash)[0] for name, curve in report_curves(background).items() if name != REPORT
        ]
        this = match(report_curves(background)[REPORT], flash)[0]
        trials.append((round(this, 2), sum(x > this for x in trial)))
    (plain, better), *others = trials
    check(
        f"its background is {share:.2f} of its peak; not subtracted, the match is {plain:.2f} and {better}"
        f" reports reach more; with four other estimates it is {min(others)[0]:.2f} to {max(others)[0]:.2f},"
        " always the best",
        (round(share, 2), plain, better) == (0.18, 0.87, 14)
        and (min(others), max(others)) == ((0.92, 0), (0.93, 0)),
    )
    shift = match(curves[REPORT], flash)[1]
    a, b = 5 * maxima(flash), 5 * (maxima(curves[REPORT]) - shift)
    apart = np.abs(a - b).max() if len(a) == len(b) else np.inf
    check(
        f"{len(a)} maxima in the flash and {len(b)} in the report, which coincide within {apart} ms",
        len(a) == len(b) == 3 and apart == 10,
    )

    file = np.load(DATA / "goes_light_curves.npz")
    cut = np.cumsum(file["detections"])[:-1]
    parts = zip(np.split(file["time_ms"].astype(int), cut), np.split(file["energy_fJ"].astype(float), cut))
    flashes = {str(name): main_glow(*part)[1] for name, part in zip(file["report"], parts)}
    own = np.array([match(curves[name], f)[0] for name, f in flashes.items()])
    other = [match(curves[name], f)[0] for mine, f in flashes.items() for name in flashes if name != mine]
    years = sorted(name[:4] for name in flashes)
    check(
        f"{len(own)} other fireballs of {years[0]} to {years[-1]}: median {np.median(own):.2f} for the same"
        f" fireball, {np.median(other):.2f} for different ones",
        (len(own), years[0], years[-1]) == (83, "2019", "2024")
        and (round(np.median(own), 2), round(np.median(other), 2)) == (0.93, 0.77),
    )
    top = np.array([max(match(curve, f)[0] for curve in curves.values()) for f in flashes.values()])
    check(
        f"for {(own >= top).sum()} of them the right report is the best of all {len(curves)}",
        (own >= top).sum() == 18,
    )
    better = sum(match(curves[REPORT], f)[0] >= value[REPORT] for f in flashes.values())
    check(f"{better or 'none'} of their flashes matches the report of 00:46:32 equally well", better == 0)
    plain = report_curves(lambda light: 0)
    own = np.array([match(plain[name], f)[0] for name, f in flashes.items()])
    other = [match(plain[name], f)[0] for mine, f in flashes.items() for name in flashes if name != mine]
    top = np.array([max(match(curve, f)[0] for curve in plain.values()) for f in flashes.values()])
    alike = [match(plain[REPORT], f)[0] for f in flashes.values()]
    right = match(plain[REPORT], flash)[0]
    check(
        f"without the subtraction the medians are {np.median(own):.2f} and {np.median(other):.2f}, the right"
        f" report is the best for {(own >= top).sum()}, but {sum(x > right for x in alike)} of the 83"
        f" flashes matches the report of 00:46:32 better ({max(alike):.3f}) than the right one ({right:.3f})",
        (round(np.median(own), 2), round(np.median(other), 2), (own >= top).sum()) == (0.93, 0.77, 18)
        and (sum(x > right for x in alike), round(max(alike), 3), round(right, 3)) == (1, 0.88, 0.867),
    )
    return start, flash, curves[REPORT], shift


def recording(night):
    """Pressure at the sensors of I50GB, ten samples a second from 04:47 to 05:15 UT, and their positions."""
    date = NIGHTS[night]
    lines = [s.split("|") for s in (DATA / "i50gb_sensors.txt").read_text().splitlines()[1:]]
    site = {s[1]: (float(s[4]), float(s[5])) for s in lines}
    start = obspy.UTCDateTime(date.replace(hour=4, minute=47, second=0))
    pressure, places = [], []
    for trace in obspy.read(str(DATA / f"i50gb_{date:%Y-%m-%d}.mseed")).merge(method=1):
        trace.data = np.asarray(trace.data, float) - np.mean(trace.data)
        trace.filter("bandpass", freqmin=0.05, freqmax=4.2, corners=4, zerophase=True)
        time = trace.times() + float(trace.stats.starttime - start)
        pressure.append(np.interp(np.arange(28 * 600) / 10, time, trace.data))
        places.append(site[trace.stats.station])
    return np.array(pressure), np.array(places)


def beams(pressure, places, towards):
    """Highest F ratio within 12 degrees of a bearing, and where it comes from, in windows of 60 s every 20 s.

    The F ratio compares the power that all sensors share, if they are read with the delays of a wave from one
    bearing at one speed, with the rest. We take the geometric mean of 0.4 to 1.6 Hz and 1 to 3.5 Hz.
    """
    bearings, speeds = np.arange(0, 360, 3.0), np.array([0.30, 0.32, 0.34, 0.36, 0.39, 0.42, 0.46, 0.52])
    centre, n = places.mean(0), len(places)
    east = (places[:, 1] - centre[1]) * 111.32 * np.cos(np.radians(centre[0]))
    north = (places[:, 0] - centre[0]) * 110.57
    path = np.outer(east, np.sin(np.radians(bearings))) + np.outer(north, np.cos(np.radians(bearings)))
    lead = (path[:, :, None] / speeds).reshape(n, -1)
    near = np.repeat(np.abs((bearings - towards + 180) % 360 - 180) <= 12, len(speeds))
    frequency, best = np.fft.rfftfreq(600, 0.1), []
    for k in range(0, pressure.shape[1] - 599, 200):
        window = pressure[:, k : k + 600]
        window = (window - window.mean(1, keepdims=True)) * np.hanning(600)
        spectrum, ratio = np.fft.rfft(window, axis=1), 1
        for low, high in ((0.4, 1.6), (1.0, 3.5)):
            band = (frequency >= low) & (frequency <= high)
            s = spectrum[:, band] / np.sqrt((np.abs(spectrum[:, band]) ** 2).sum(1, keepdims=True))
            beam = np.einsum("sf,sbf->bf", s, np.exp(-2j * np.pi * frequency[band] * lead[:, :, None]))
            share = (np.abs(beam) ** 2).sum(1) / n**2
            ratio = ratio * np.sqrt((n - 1) * share / (1 - share))
        ratio = np.where(near, ratio, 0)
        best.append((ratio.max(), bearings[ratio.argmax() // len(speeds)]))
    return np.array(best).T


def section_ascension():
    print("\nSection 4.3. March 2022: infrasound at Ascension Island")
    pressure, places = {}, None
    for night in NIGHTS:
        pressure[night], places = recording(night)
    d, towards = geodesic(places.mean(0), ATLANTIC)
    early, late = d / 0.34 / 60, d / 0.24 / 60
    check(
        f"the listed position lies {d:.0f} km away at a bearing of {towards:.0f} degrees, so sound at 0.34 to"
        f" 0.24 km/s takes {early:.0f} to {late:.0f} minutes",
        (round(d), round(towards), round(early), round(late)) == (1289, 327, 63, 90),
    )
    others = rows("i50gb_control_nights.csv")
    first, last = min(r["night"] for r in others), max(r["night"] for r in others)
    usual = np.array([float(r["f_ratio_within_12_deg_of_source"]) for r in others])
    check(
        f"{len(usual)} other nights from {first} to {last}: highest F ratio {np.median(usual):.1f} in the"
        f" median, {usual.max():.1f} at most",
        (len(usual), round(np.median(usual), 1), round(usual.max(), 1)) == (49, 3.3, 7.0)
        and (first, last) == ("2022-02-26", "2022-04-20"),
    )
    curves, peak = {}, {}
    for night, date in NIGHTS.items():
        ratio, bearing = beams(pressure[night], places, towards)
        start = (date.replace(hour=4, minute=47, second=0) - date).total_seconds()
        minutes = (start + 30 + 20 * np.arange(len(ratio))) / 60
        curves[night], k = (minutes, ratio), ratio.argmax()
        peak[night] = ratio[k], bearing[k], minutes[k]
    ratio, bearing, _ = peak["25 March"]
    check(
        f"25 March: {ratio:.1f} from {bearing:.0f} degrees with {len(places)} sensors, above all other"
        " nights",
        (round(ratio, 1), bearing, len(places)) == (11.6, 327, 8) and ratio > usual.max(),
    )
    loud = curves["25 March"][0][curves["25 March"][1] > usual.max()]
    slow, fast = d / loud.max() / 60, d / loud.min() / 60
    check(
        f"above {usual.max():.1f} from {loud.min():.0f} to {loud.max():.0f} minutes after the flash, mean"
        f" speed {slow:.2f} to {fast:.2f} km/s",
        (round(loud.min()), round(loud.max()), round(slow, 2), round(fast, 2)) == (70, 74, 0.29, 0.31),
    )
    ratio, bearing, _ = peak["24 March"]
    count = int((usual >= ratio).sum())
    check(
        f"24 March: {ratio:.1f} from {bearing:.0f} degrees, reached on {count} of {len(usual)} other nights",
        (round(ratio, 1), bearing, count) == (3.2, 336, 26),
    )
    ratio, bearing = beams(pressure["24 March"] + pressure["25 March"], places, towards)
    check(
        f"the recording of 25 March added to that of 24 March gives {ratio.max():.1f} from"
        f" {bearing[ratio.argmax()]:.0f} degrees",
        round(ratio.max(), 1) == 8.0 and bearing[ratio.argmax()] == 327,
    )
    return curves, usual.max()


def section_april():
    print("\nSection 4.4. The other seven pairs: April 2011, the order in which the rows were entered")
    entered = sorted((seconds(r["date_received"]), r["entry_ut"]) for r in rows("order_of_entry.csv"))
    sessions = [[]]
    for k, row in enumerate(entered):
        if k and row[0] - entered[k - 1][0] > 600:
            sessions.append([])
        sessions[-1].append(row[1])
    day = lambda date: int(date[8:10])
    falls = lambda s: [k for k in range(len(s) - 1) if day(s[k + 1]) < day(s[k])]
    long = [s for s in sessions if len(s) >= 10]
    sorted_by_day = [s for s in long if len(falls(s)) < 0.2 * len(s)]
    close = int((np.diff([time for time, _ in entered]) <= 60).sum())
    count = sum(map(len, sorted_by_day))
    check(
        f"{len(entered)} rows with a time stamp, {close} of the {len(entered) - 1} steps at most a minute"
        f" long; in {len(sorted_by_day)} of {len(long)} sessions of ten or more rows, with {count} rows, the"
        " day of the month rises",
        (len(entered), close, len(sorted_by_day), len(long), count) == (693, 537, 12, 19, 296),
    )
    back = [([None] + s)[k : k + 3] for s in sorted_by_day for k in falls(s)]
    odd = {row: (before, after) for before, row, after in back if day(after) > 5}
    for row, (before, after) in odd.items():
        print(f"    {row} stands between {before[:10]} and {after[:10]}")
    check(
        f"the day falls back {len(back)} times, {len(back) - len(odd)} times where a new list begins and"
        f" {len(odd)} times after a row of pairs 6 and 7",
        len(back) == 7
        and sorted(odd) == ["2011-04-17 11:21:44", "2011-04-27 11:21:44", "2011-04-27 20:38:09"],
    )
    before, after = next(
        (s[k - 1][:10], s[k + 1][:10])
        for s in sorted_by_day
        for k, d in enumerate(s)
        if d == "2002-06-02 04:28:20"
    )
    check(
        f"the entry of 2 June 2002 stands between {before} and {after}, where day 2 belongs and day 6"
        " does not",
        (before, after) == ("2002-04-02", "2002-04-03"),
    )
    fits = {row: [d for d in (17, 27) if day(a) <= d <= day(b)] for row, (a, b) in odd.items()}
    check(
        "day 17 fits the places of both rows dated 27 April, neither day fits that of the row dated 17 April",
        [fits[row] for row in sorted(odd)] == [[], [17], [17]],
    )


def section_open(table):
    ahead = {k: seconds(b["time_ut"]) - seconds(a["time_ut"]) for k, (a, b) in table.items()}
    two = [k for k in ahead if ahead[k] == 2 * HOUR]
    check(
        f"in pairs {', '.join(map(str, two))} the older entry lies exactly 2 hours before the report",
        two == [1, 5, 8],
    )


# ------------------------------------------------------------------ Section 5


def section_consequences(now, table):
    print("\nSection 5. Consequences")
    large = int((now["impact"] >= 1).sum())
    doubled = [k for k, both in table.items() if float(both[0]["impact_energy_kt"]) >= 1]
    check(
        f"{len(table)} surplus entries in a list of {len(now['t'])}",
        (len(table), len(now["t"])) == (10, 1074),
    )
    check(
        f"{large} entries reach 1 kt, only number {doubled[0]} of the pairs is among them",
        (large, doubled) == (119, [2]),
    )
    height = [k for k, both in table.items() if both[0]["altitude_km"]]
    speed = [k for k, both in table.items() if both[0]["speed_km_s"]]
    none = not any(both[1]["altitude_km"] or both[1]["speed_km_s"] for both in table.values())
    check(
        "only the entry without a report gives an altitude in pairs %s and a speed in pairs %s"
        % (", ".join(map(str, height)), ", ".join(map(str, speed))),
        (height, speed) == ([3, 4, 7, 10], [3, 4, 10]) and none,
    )


# ------------------------------------------------------------------ Figures


def figures(table, bolivia, ascension):
    import logging
    import matplotlib

    matplotlib.use("Agg")
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    import matplotlib.pyplot as plt

    ink, warm, grey = "#173757", "#c8501e", "#6b6b6b"
    plt.rcParams.update(
        {"font.family": "cmr10", "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True}
    )
    plt.rcParams.update({"font.size": 9.5, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    plt.rcParams.update({"xtick.major.width": 0.6, "ytick.major.width": 0.6})
    (HERE / "figures").mkdir(exist_ok=True)

    def save(fig, name):
        nothing = {"CreationDate": None, "Creator": None, "Producer": None}
        fig.savefig(HERE / "figures" / name, bbox_inches="tight", pad_inches=0.03, metadata=nothing)
        print(f"figures/{name} written")

    # Figure 1: the copies that hold each entry
    year = lambda date: 1970 + seconds(date) / DAY / 365.2425
    fig, a = plt.subplots(figsize=(6.26, 1.95))
    fig.subplots_adjust(left=0.233, right=0.995, bottom=0.105, top=0.91)
    a.axvline(year("2025-06-23"), color=grey, lw=0.6, ls=(0, (4, 3)))
    a.text(
        year("2025-06-23"), -0.7, "revision of June 2025", ha="center", va="bottom", color=grey, fontsize=8.5
    )
    copies = [year(r["copy_ut"]) for r in rows("archived_copies.csv")]
    a.plot(copies, np.zeros(len(copies)), "|", color=grey, ms=5, mew=0.7)
    history = rows("entry_history.csv")
    labels = ["copies of the list"]
    for k, both in table.items():
        for r, side, colour in zip(both, (-0.17, 0.17), (ink, warm)):
            runs = [[h["first_copy"], h["last_copy"]] for h in history if h["entry_ut"] == r["time_ut"]]
            if k == 6:  # one run, although the energy of 17 April changed in June 2025
                runs = [[runs[0][0], runs[-1][1]]]
            for run in runs:
                a.plot([year(d) for d in run], [k + side] * 2, color=colour, lw=2.3, solid_capstyle="butt")
        days = [datetime.fromisoformat(r["time_ut"]) for r in sorted(both, key=lambda r: r["time_ut"])]
        names = [f"{t.day} {t:%B}" for t in days]
        if days[0].month == days[1].month:
            names = [str(days[0].day), names[1]] if days[0].day != days[1].day else [names[1]]
        labels.append(f"{', '.join(names)} {days[0].year}   {k:2d}")
    a.set(ylim=(10.6, -0.5), xlim=(2013.4, 2026.95), yticks=range(11), xticks=range(2014, 2027, 2))
    a.set_yticklabels(labels, fontsize=8.5)
    a.tick_params(axis="y", length=0)
    a.spines[["top", "right", "left"]].set_visible(False)
    save(fig, "copies.pdf")

    # Figure 2: the records of 2017 and 2022
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.26, 2.05))
    fig.subplots_adjust(left=0.085, right=0.995, bottom=0.18, top=0.905, wspace=0.21)
    start, flash, report, shift = bolivia
    a.plot((start + 5 * (np.arange(len(flash)) - 4)) / 1000, flash / flash.max(), color=warm, lw=1.3)
    a.plot(
        (start + 5 * (np.arange(len(report)) - shift - 4)) / 1000, report / report.max(), color=ink, lw=0.9
    )
    a.text(1.36, 0.95, "GOES-16", color=warm, fontsize=8.5)
    a.text(1.36, 0.82, "report filed\nunder 00:46:32", color=ink, fontsize=8.5, va="top", linespacing=1.15)
    a.set(xlim=(0.35, 1.95), ylim=(-0.22, 1.08), yticks=(0, 0.5, 1))
    a.set(xlabel="seconds after 12:51:48 UT", ylabel="light / maximum")
    a.set_title("(a) Bolivia, 9 October 2017", loc="left", fontsize=9.5)
    curves, highest = ascension
    b.axhline(highest, color=grey, lw=0.8, ls=(0, (4, 3)))
    b.text(91, highest + 0.35, "highest of 49 other nights", ha="right", color=grey, fontsize=8.5)
    b.plot(*curves["24 March"], color=warm, lw=1.1)
    b.plot(*curves["25 March"], color=ink, lw=1.1)
    b.text(73.6, 10.6, "25 March", color=ink, fontsize=8.5)
    b.text(85.6, 3.7, "24 March", ha="center", color=warm, fontsize=8.5)
    b.set(xlim=(63, 91), ylim=(0, 12.4), yticks=(0, 5, 10))
    b.set(xlabel="minutes after the listed time", ylabel="F ratio")
    b.set_title("(b) Ascension Island, March 2022", loc="left", fontsize=9.5)
    for panel in (a, b):
        panel.spines[["top", "right"]].set_visible(False)
    save(fig, "records.pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--figures", action="store_true", help="redraw the figures")
    arguments = parser.parse_args()
    now, reports, missing, covered = section_data()
    table, may = section_search(now)
    wider_comparison(now, table, missing)
    same_pictures(now)
    section_chance(now, may, table)
    section_reports(table, reports, missing, covered, may)
    section_origin(may, table, reports)
    bolivia = section_bolivia(now)
    ascension = section_ascension()
    section_april()
    section_open(table)
    section_consequences(now, table)
    if arguments.figures:
        print()
        figures(table, bolivia, ascension)
    failed = results.count(False)
    print(f"\n{len(results) - failed} of {len(results)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
