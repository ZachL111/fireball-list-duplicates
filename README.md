# Ten probable duplicate entries in the CNEOS fireball database

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](fireball-list-duplicates.pdf) | [LaTeX source](fireball-list-duplicates.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

On 24 December 2026 NASA's public
[fireball list](https://cneos.jpl.nasa.gov/fireballs/), kept by the Center for
Near Earth Object Studies (CNEOS), had 1074 entries. Ten fireballs very probably
stand in it twice, under two dates or two hours. The entries of such a pair
agree in minute and second, in position, or in both. In every pair exactly one
entry has a light-curve report, which shows the light of the flash against time.
Eight of the pairs arose in June 2025, when an entry matching a report was added
and the older entry stayed. CNEOS describes the events added then as new.

| | Entry without a report (UT) | Entry with a report (UT) | Right entry |
|---:|---|---|---|
| 1 | 29 May 2000, 16:46:28 | 29 May 2000, 18:46:28 | not known |
| 2 | 2 June 2002, 04:28:20 | 6 June 2002, 04:28:20 | 6 June |
| 3 | 11 June 2007, 09:47:05 | 10 June 2007, 09:47:05 | not known |
| 4 | 15 March 2008, 11:29:55 | 15 May 2008, 11:29:55 | not known |
| 5 | 13 May 2009, 20:20:16 | 13 May 2009, 22:20:16 | not known |
| 6 | 27 April 2011, 11:21:44 | 17 April 2011, 11:21:44 | 17 April likely |
| 7 | 27 April 2011, 20:38:09 | 17 April 2011, 20:38:09 | 17 April likely |
| 8 | 20 August 2011, 20:01:37 | 20 August 2011, 22:01:37 | not known |
| 9 | 9 October 2017, 12:51:48 | 9 October 2017, 00:46:32 | 12:51:48 |
| 10 | 24 March 2022, 03:43:42 | 25 March 2022, 03:43:41 | 25 March |

Earlier papers support the entries named for pairs 2 and 9, and infrasound,
which is sound below the range of hearing, supports that of pair 10, though from
a single station. For pairs 6 and 7 the order of the rows in older copies of the
list points to 17 April.

A rule built on the agreement of the entries finds all pairs but 6 and 9, and in
shuffled lists 0.14 pairs on average. The evidence is weakest for pairs 5 and 6,
which have no position and unequal energies. Pairs 2, 4, 7, 9 and 10 had been
noted on 1 November 2026 by a
[public software project](https://github.com/Samizdat-Publications/3i-atlas-anomaly-console/blob/c0684212ac8e4073ffb1077c793299a43c121101/data/spatial-test.json).
Positions and energies are in [data/pairs.csv](data/pairs.csv).

## Files

| File | Contents |
|---|---|
| [fireball-list-duplicates.pdf](fireball-list-duplicates.pdf), [fireball-list-duplicates.tex](fireball-list-duplicates.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The packages that the program needs |
| [data/](data/README.md) | The ten pairs, copies of the list and of the report index, light curves and infrasound, with sources and terms |
| [figures/](figures) | The two figures of the paper |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reading the argument

1. **Section 3.** The search, the rate of chance agreements, and the older
   copies of the list that show how the pairs arose.
2. **Section 4.** Which entry is right, from a paper of 2002, the lightning
   mapper on GOES-16, infrasound and the order of the rows in older copies.
3. **Sections 5 and 6.** What the pairs mean for users of the list, and where
   independent records are missing.

## Reproduction

Run the following with Python 3.9 or later.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program checks 54 statements of the paper against the files in `data/` and
takes about 15 seconds. The expected output is in
[verification.txt](verification.txt). With the option `--figures` the program
also redraws the figures. To rebuild the PDF, use Tectonic or two passes of
pdfLaTeX.

```sh
tectonic fireball-list-duplicates.tex
```

## Status and disclosure

This is an unrefereed preprint and has not undergone human peer review. The
verifier covers the arithmetic and the stated comparisons. It does not vouch for
the source data. Section 7 of the paper lists what the verifier leaves out.
Independent records exist for three of the ten pairs.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** and
**Claude Fable 5.2** (Anthropic) as AI research assistants. AI tools helped find
the duplicates, write the analysis code and prepare the manuscript.

The [MIT licence](LICENSE) covers the code and the text. The files in `data/`
keep the terms of their providers, given in [data/README.md](data/README.md).
