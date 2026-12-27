# Verifying Heat readings on a cubic torus

**Version 1.0.0 · 27 December 2026**

Run every command from the folder containing this file, with Python 3.11 (tested with 3.11.9). Use `-I -B` as shown and never disable assertions: the checks are assertions, and `verify_all.py` refuses to run under `python -O`.

## 1. Short checks (standard library only)

```text
python -I -B verify_all.py --files
python -I -B verify_all.py --quick
```

The first compares every file listed in `SHA256SUMS` with its digest and ends with `Verified 45 files using SHA256SUMS`. The second runs five exact checks (six_pairs, six_slopes, seven_pair, seven_rational, bounds) in about two seconds and ends with `PASS all 5 requested arithmetic checks.` The short checks alone do not establish the universal conclusion.

## 2. Full proof (needs python-flint 0.9.0)

python-flint 0.9.0 is not included in this package. Install it in the Python environment you use, for example:

```text
python -m pip install -r requirements.txt
```

(`requirements.txt` contains the single line `python-flint==0.9.0`.) On systems that block unsigned binary modules python-flint may fail to load; the short checks above do not need it. Then either run everything in one command:

```text
python -I -B verify_all.py --all
```

or the same 14 checks split into four commands, which may run separately and in any order:

```text
python -I -B verify_all.py --other
python -I -B verify_all.py --band 0
python -I -B verify_all.py --band 1
python -I -B verify_all.py --band 2
```

`--other` runs eleven checks and ends with `PASS all 11 requested arithmetic checks.`; each `--band` ends with `PASS all 1 requested arithmetic checks.`; `--all` ends with `PASS all 14 requested arithmetic checks.` On one native core `--other` took about six minutes and each band about 12 to 17 minutes. The largest step needed about 670 MiB of memory. Timing and diagnostic decimal output play no role in the inequalities.

**On Windows**, `verify_all.py` starts each check in a separate process without a console window, so the progress lines and diagnostic numbers of the individual checks are not shown; only the `Checking ...` lines and the final `PASS` line appear. To see a check's own output, run it directly, as on page 46 of the paper, for example:

```text
python -I -B verify/bounds.py
python -I -B verify/eight_integer.py 0
```

## 3. What each check supports

| Claim | Argument to read | Checks |
|---|---|---|
| All lists through dimension five | Pages 2–15 | cube_integer, cube_strips |
| Six measurements can have two regular answers | Pages 16–17 | six_pairs, six_slopes |
| An explicit list of seven with distinct answers | Page 18 | seven_pair |
| An open family of seven and the higher-dimensional construction | Pages 19–22 | seven_rational and seven: the signs of the derivatives in (16) at one point (page 19). Pages 20–22 are proved by hand. |
| The sixth determinant outside the short interval | Pages 35–42 | six_integer, cube6_middle, cube6_strips |
| At most seven contacts for different displacements in dimension six | Pages 23–34, with the earlier signs | bounds and all three bands of eight_integer |
| The two transition brackets and the best inverse exponents | Pages 35–45 | the sixth-determinant checks, followed by the analytic argument |

The fixed seven-reading pair alone suffices for the lower bound in dimension six. The regularity and openness assertions require the further arguments in the paper. The programs check the finite inequalities; the reduction of the infinite series to these inequalities is proved in the text and is not checked by any program. The first five orders and the sixth use some of the same analytic identities, so two implementations cannot alone exclude a shared error in those identities. `verify/bounds.py` contains one assertion (`s + loss < 72/65`) that the proof does not use.

**The margin rule in eight_integer.** In the grid-margin inequality a lower bound on the left must dominate an upper bound on the right. For the factor 2 − (7/6)^j this selects the upper edge when the factor is nonnegative and the lower edge when it is negative. The routine is `check_margin` in [eight_integer.py](verify/eight_integer.py). An early implementation chose the wrong edge; the version here uses the rule above, and the proof uses only these corrected comparisons. The three bands test 213, 159 and 195 nodes, including 39 additional points on each side of each band, with 137,088 coefficient intervals per node. The two shared endpoints count separately because the operators differ across the breaks.

## 4. Recorded output

The folder [logs](logs) holds the standard output of one earlier run of each check, for comparison. Last lines:

| Check | Last line | Peak MiB |
|---|---|---:|
| six_pairs | `PASS. Two regular answers on open data. A fixed seventh time separates these boxes.` | 9 |
| cube_integer | `PASS all compact orders through 5 q <= 18/25` | 405 |
| cube_strips | `PASS all three regions. Endpoint coefficients tested 13500` | 66 |
| six_slopes | `PASS six transverse crossings` | 9 |
| seven | `PASS 7 readings in dimension 6` | 12 |
| seven_pair | `PASS seven readings, distinct displacements, all crossings transverse` | 10 |
| seven_rational | `PASS independent contraction, minors and width transversality` | 8 |
| eight_integer 0, 1, 2 | `All requested bands passed: [b]` | 314 |
| bounds | `PASS scalar bounds. 10^12 times the interpolation sum, floored: 992940543928` | 7 |
| cube6_middle | `PASS rank-six middle` | 8 |
| cube6_strips | `PASS both strips` | 54 |
| six_integer | `PASS exact two contacts and signs in the full compact interval` | 659 |

Some lines begin or end with an elapsed time in seconds, which varies.

## 5. Rebuilding the guide, the figure and the PDF

`python -I -B generate/view.py fresh.html` writes a copy of the guide identical to HEAT_EXPLORER.html. `python -I -B generate/profile_tex.py` prints the figure source in `source/crossings.tex` (identical up to line endings). The PDF was built from `source/paper.tex` with Tectonic 0.17.0; another TeX distribution may change pagination.

## 6. Reproduction and internal review

On the files of this version every command of this guide passed from a fresh extraction on Windows (Python 3.11.9, python-flint 0.9.0): `--files`, `--quick`, `--other` and the three bands. `--files` and `--quick` also passed on Linux under WSL (Python 3.12.16). The guide and the figure regenerate as stated in section 5. The review was internal and AI-assisted. The mathematics was refereed on the text of draft 0.3. This version differs from that draft by edition marks and by the author's final pass: wording, three plan paragraphs, definitions of terms and the references. A second reader checked every changed sentence that belongs to a statement or a proof. Two internal readers replayed all 14 checks in full, including the three bands of eight_integer (567 node tests). Pages 16–22 were also certified by one reader's own interval code, which shares no code with this package. The band implementation itself was replayed and tested on samples, not written a second time. There is no independent human referee report.
