# Heat readings on a cubic torus

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25701018.svg)](https://doi.org/10.5281/zenodo.25701018)

**bigjokker · Version 1.0.0 · 27 December 2026**

[Read the paper](paper.pdf) · [Verify](VERIFY.md) · [Interactive guide](HEAT_EXPLORER.html) · [TeX source](source/paper.tex) · [Licenses](LICENSE.md)

On a known six-dimensional cubic torus, **eight readings of the heat kernel always suffice** to determine the relative position of two points up to isometry. Seven can give two different answers. In each dimension d from one to five the sharp count is d. This is a computer-assisted proof: the paper reduces the infinite series to finite inequalities, and the accompanying programs check those inequalities in exact or interval arithmetic.

## See the seven matches

Open [HEAT_EXPLORER.html](HEAT_EXPLORER.html) locally. It works offline and makes no network requests. On the seven-reading chart, select 0.37 and then 0.1. The two answers agree at the first selection. The second separates them. The fourth sorted cosine differs by more than 0.18. Here q = exp(−t), so moving right goes to an earlier time.

The plotted values come from high-precision evaluations at the two rational centers. The zeros at the marked readings refer to exact solutions in the two certified boxes. The plotted curve illustrates where to look. The proof uses bounds for all omitted terms and roundings.

The lower panel covers a different experiment. It uses the heat value and five successive derivatives at a single time. The transition buttons refer to the two exact boundary values, displayed approximately. Both boundaries give unique answers, with weaker stability.

## Read the argument

[paper.pdf](paper.pdf) (47 pages) uses angular periods 2π. A time of multiplicity r means the value followed by derivatives through order r−1. Each counts as one reading. The universal result includes these schedules.

| Pages | Question |
|---|---|
| 2–5 | What does a pair determine, and how do errors affect recovery? |
| 6–15 | Why do the first five determinants have positive sign? |
| 16–22 | Where do six or seven observations fail? |
| 23–25 | How does a differential inequality rule out an eighth contact? |
| 26–34 | How are the six spatial variables and the time continuum controlled? |
| 35–42 | Where does the sixth determinant change sign? |
| 43–45 | Which fixed six-reading schedules work, and with what stability? |
| 46–47 | How can another reader check the calculations? |

## Verify

From the folder containing this file, with Python 3.11 and assertions enabled, run the short checks first:

```text
python -I -B verify_all.py --files
python -I -B verify_all.py --quick
```

They use only the standard library. The full proof also needs python-flint 0.9.0, which is not included:

```text
python -m pip install -r requirements.txt
python -I -B verify_all.py --all
```

`--all` runs 14 checks and takes about an hour on one core; it can be split into four commands. The [verification guide](VERIFY.md) gives the split commands, the expected output of every check, which claim each one supports, and what rests on the arguments in the text.

## Rebuild the illustration and the paper

```text
python -I -B generate/view.py fresh.html
python -I -B generate/profile_tex.py
```

The first command writes a new copy of the guide, identical to HEAT_EXPLORER.html. The second prints the figure source used in [crossings.tex](source/crossings.tex). To rebuild the PDF, run Tectonic on [paper.tex](source/paper.tex) from the `source` folder; this version used Tectonic 0.17.0. A different TeX distribution may change pagination.

## Scope

The result concerns a known cubic torus with a point pair, and the recovery target is the relative position up to isometry. The proof compares ideal heat values and derivatives. Its Hölder exponents describe stability on the model for a fixed schedule; they give no uniform error constant as times approach a failing schedule. Please cite the title, author and version in [CITATION.cff](CITATION.cff).

The PDF has no structure tags, which may affect screen readers. The TeX sources in [source](source/) and these Markdown guides are plain text.

The author used AI assistance in research, proof development, programming, writing and testing. Review was internal and AI-assisted. There is no independent human referee report. The programs are under the MIT License and the paper, TeX source, guide, documentation and metadata under CC BY 4.0 ([LICENSE.md](LICENSE.md)).
