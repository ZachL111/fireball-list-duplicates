# Data

All files were downloaded on 24 December 2026 and need no login. The light-curve
report, both indexes of the reports and the copies of the CNEOS list are
unchanged. The recordings (`.mseed`) are cut to the minutes used, with no value
changed. The tables were extracted from the named sources. All times are UT
except `date_received`. An empty cell means that the source gives no value.

| File | Content | Source |
|---|---|---|
| `pairs.csv` | The ten pairs, two rows each (columns below) | compiled from the files of this table and from the evidence in the paper |
| `cneos_2025-05-28.json`, `cneos_2025-06-29.json` | Fireball list before and after the revision of June 2025 | Internet Archive copies of the [CNEOS fireball list](https://cneos.jpl.nasa.gov/fireballs/), NASA/JPL |
| `cneos_2026-12-24.json` | Fireball list on 24 December 2026 | [CNEOS](https://cneos.jpl.nasa.gov/fireballs/), NASA/JPL |
| `cneos_report_index.json` | Index of the 969 light-curve reports | [CNEOS](https://cneos.jpl.nasa.gov/fireballs/lc/), NASA/JPL |
| `cneos_report_index_2024-06-12.json` | Index of the 853 reports before the revision, the same on 12 June 2024 and 3 June 2025 | Internet Archive copies of [2024](https://web.archive.org/web/20240612235733/https://cneos.jpl.nasa.gov/fireballs/lc/lc_files.json) and [2025](https://web.archive.org/web/20250603023521/https://cneos.jpl.nasa.gov/fireballs/lc/lc_files.json) |
| `cneos_report_2017-282.txt` | Light-curve report filed under 9 October 2017, 00:46:32 | [CNEOS](https://cneos.jpl.nasa.gov/fireballs/lc/2017.282.004632.txt), NASA/JPL |
| `report_light_curves.npz` | Light curves of the 818 reports that give numbers | computed from the reports on the same site |
| `report_pictures.csv` | Size and checksum of the 258 pictures in the 151 other reports | same |
| `reports_1995-004_1996-352.txt` | Text of the reports of 4 January 1995 and 17 December 1996 | CNEOS reports [1995-004](https://cneos.jpl.nasa.gov/fireballs/lc/1995.004.041617.pdf) and [1996-352](https://cneos.jpl.nasa.gov/fireballs/lc/1996.352.041617.pdf) |
| `reports_1995-004_1996-352_intensity.png`, `reports_1995-004_1996-352_integrated.png` | The two pictures that both reports show | same |
| `archived_copies.csv` | Date, number of entries, address and SHA-256 of 39 copies of the list, 2013 to 2026, a selection from those of the archive | [Internet Archive](https://web.archive.org/) |
| `entry_history.csv` | Entries of the ten pairs and of 1995 and 1996 in these copies | extracted from the same copies |
| `order_of_entry.csv` | Time stamp `Date Received` of 693 rows, taken as the time of entry | hidden column in the source text of the copies of 2013 to 2016 |
| `goes16_2017-10-09_125148.csv` | Detections of the flash of 9 October 2017, 12:51:48, by the lightning mapper of GOES-16 (NOAA's public archive of this instrument begins on 13 February 2018) | NASA's list of fireballs seen by the lightning mappers, [record](https://neo-bolide.ndc.nasa.gov/#/eventdetail/5d0d4644bceaa433f042ae47) and [file](https://neo-bolide.ndc.nasa.gov/csv/5d0d45fabceaa433f042a477_OR_GLM-L2-LCFA_G16_s20172821251400_e20172821252000_c20172821252025.nc.csv) |
| `infrasound_2017-10-09.csv` | Arrival of the sound of this fireball at two infrasound stations | times and directions from [Ott et al. 2021](https://doi.org/10.1051/0004-6361/202141106), Table B.2 (whose distances of 559 and 1067 km and speeds of 308 and 285 m/s refer to the position of the flash and the middle of the signal), station positions from [Hupe et al. 2022](https://doi.org/10.5194/essd-14-4201-2022), Table A1 |
| `goes_light_curves.npz` | Light of 83 other fireballs of 2019 to 2024 with a report in numbers and an unbroken flash of at least 0.25 s in the lightning mappers of GOES-16 to GOES-18 | extracted from [NOAA files](https://registry.opendata.aws/noaa-goes) |
| `i50gb_2022-03-24.mseed`, `i50gb_2022-03-25.mseed`, `i50gb_sensors.txt` | Infrasound array I50GB on Ascension Island, 04:47 to 05:15: pressure and sensor positions | [EarthScope](https://service.earthscope.org/), network IM |
| `i50gb_control_nights.csv` | Highest F ratio in the same minutes of 49 other nights, 26 February to 20 April 2022, without 23 and 26 March (left out beforehand) and 16 March (no recording) | computed from the same archive |

## Columns

**`pairs.csv`.** The first row of a pair is the entry without a light-curve
report, the second row the entry with a report.

| Column | Meaning |
|---|---|
| `pair` | Number of the pair in Table 1 of the paper, in order of time |
| `time_ut` | Date and time of the entry, which identify it in the list |
| `light_curve_report` | File name of its report, empty if it has none |
| `latitude_deg`, `longitude_deg` | Position, north and east positive |
| `altitude_km`, `speed_km_s` | Altitude and speed at peak brightness |
| `radiated_energy_1e10_J`, `impact_energy_kt` | Radiated energy in units of 10^10 J, impact energy in kilotons of TNT |
| `first_copy` | Date of the earliest of the 39 copies that has the entry |
| `added_june_2025` | `yes` if the entry is missing on 28 May 2025 and present on 29 June 2025 |
| `difference` | In what the two entries differ |
| `right_entry` | `yes`, `no`, `likely`, `unlikely` or `not known` |
| `evidence` | What this rests on, or why it is open |
| `flagged_2026-11-01` | `yes` if the pair was noted on 1 November 2026 by the GitHub project 3i-atlas-anomaly-console, file [data/spatial-test.json](https://github.com/Samizdat-Publications/3i-atlas-anomaly-console/blob/c0684212ac8e4073ffb1077c793299a43c121101/data/spatial-test.json), read on 24 December 2026 |

**`entry_history.csv`.** One row for each unbroken run of copies in which an
entry keeps the same values. `date_received` is the time stamp `Date Received`,
where a page of 2013 to 2016 has one, and is taken as the time of entry. The
pages do not state its time zone. It is probably that of California, since 682
of the 693 stamps lie between 7:00 and 16:00. `first_copy` and `last_copy` are
the ends of the run. Nine further copies of 2015 to 2026 agree with this table.
One of them, of 15 July 2016, still holds both entries of pair 4.

**`infrasound_2017-10-09.csv`.** `signal_start_ut` and `signal_end_ut` enclose
the signal at the station, and `back_azimuth_deg` is the bearing it came from,
in degrees from north through east.

**`report_light_curves.npz`.** `report` holds the names of the reports, `steps`
the number of steps in each curve, and `light` all curves in one row, averaged
in steps of 5 ms and given in thousandths of the largest value. Steps without a
value are filled in linearly. They occur in 800 of the 818 curves and make up 1
in 31 steps in the median and 8 in 10 at most.

**`goes_light_curves.npz`.** `report` holds the report of the same fireball,
`detections` the number of steps of 1 ms with light, `time_ms` their time in
milliseconds after the listed second and `energy_fJ` their energy in
femtojoules. The flash is the longest unbroken one within 150 km of the listed
position and 5 s of the listed time. All light within 40 km of its centre is
added up.

## Details of the measurements

These steps are not all in the paper, but they affect the numbers.

**Light curves (Section 4.2).** A flash ends on either side of its brightest
frame at the first gap of more than 50 ms. The background is subtracted from a
report before both curves are smoothed, with four empty steps added at each end.
The correlation is that of Pearson over the time covered by either curve, with
zero light outside each of them. Only shifts are allowed that keep the brightest
moment of the flash within the report. The main maxima are those that are
highest within 45 ms on either side and above a fifth of the peak.

**Infrasound (Section 4.3).** In each of the two bands all sensors are scaled to
the same power. The windows have a Hann taper. The bearings lie 3 degrees apart,
and the speeds go from 0.30 to 0.52 km/s. All 51 nights were measured in this
way. If the recording of 25 March is shifted by -6 to 18 minutes before it is
added to that of 24 March, the highest F ratio is 4.6 to 11.1 and exceeds 7.0 in
95 of 145 cases.

**Sessions (Section 4.4).** The column `Date Received` is also in a page of 27
March 2017, with 14 further rows, which change none of the counts of sessions. A
session is a run of rows without a pause of more than ten minutes. Its rows
count as sorted if the day of the month falls back in fewer than a fifth of the
steps.

## Terms and acknowledgements

The files keep the terms of their providers. None of the providers has reviewed
or approved this work.

- **CNEOS, NASA/JPL.** Data of U.S. Government sensors, published by NASA/JPL's
  Center for Near Earth Object Studies (https://cneos.jpl.nasa.gov/fireballs/,
  retrieved on 2026-12-24), in the public domain. Older versions of the list
  are copies in the Wayback Machine of the Internet Archive.
- **NASA's list of fireballs seen by the lightning mappers.** "This research has
  made use of the neo-bolide.ndc.nasa.gov website, which was developed and
  operated by NASA's Asteroid Threat Assessment Project thanks to funding from
  NASA's Planetary Defense Coordination Office."
- **NOAA.** "NOAA Geostationary Operational Environmental Satellites (GOES) 16,
  17, 18 & 19 was accessed on 2026-12-24 from
  https://registry.opendata.aws/noaa-goes." `goes_light_curves.npz` was cut out
  of these files and is not original NOAA data.
- **Infrasound of 9 October 2017.** Quoted from T. Ott et al., Astron.
  Astrophys. 654 (2021), A98, and P. Hupe et al., Earth Syst. Sci. Data 14
  (2022), 4201-4230 ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).
- **EarthScope.** "Data were accessed from the NSF NGF data archive operated by
  EarthScope Consortium (NSF award 2435260)." Network IM, International
  Miscellaneous Stations,
  [doi:10.7914/vefq-vh75](https://doi.org/10.7914/vefq-vh75),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
