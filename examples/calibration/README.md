# From the tests of a material to its numbers

```bash
python -m toporlogy calibrate examples/calibration/rubber.yaml --out runs/rubber
```

reads the tables of the tests, fits a law and writes three files:

| File | Content |
|:---|:---|
| `card.yaml` | the material card: law, numbers with class and error bar, their correlation, the range of the tests. In an analysis: `material: {card: runs/rubber/card.yaml}`. It is written only if the tests determine every number that was fitted |
| `calibration.json` | the whole record: digests of the file and of every table, numbers, misfit of every test, the verdict on tests that were held out, fits without one test, what the tests cannot tell. The same file and tables give the same bytes |
| `report.html` | the same as a page with the points and the curves of the law |

The exit code is 0, 1 when a number is not determined or a test that was held out is farther away than allowed, 2 for a mistake in the file.

| Example | What it shows |
|:---|:---|
| `rubber.yaml` | Yeoh's law from two strips and a wide strip; an inflated sheet is held out. The bulk modulus is given, because specimens with free sides do not feel it |
| `steel.yaml` | Chaboche's law from a pull and a test back and forth; a second test back and forth is held out. The page shows that the pull alone would have given `b = 146` instead of 12 |

**Both data sets are invented** (with the numbers in the head of each file and a random scatter). They show the way and are no properties of a material.

## The file

```yaml
name: rubber of a bearing
units: {stress: MPa}
data: measured                    # or synthetic; decides what the card says about its numbers
date: 2026-12-27                  # a card needs one
law: yeoh                         # mooney_rivlin, yeoh, gent, arruda_boyce, ogden; j2, chaboche
terms: 1                          # of ogden and chaboche
fixed: {kappa: {value: 1500, reason: "…", range: [1000, 2500]}}
bounds: {C10: [0.1, 1.0]}         # only where a start needs help
scatter: 2 %                      # one standard deviation, of the largest stress of a test; or a stress
tests:
  first strip: {file: tension.csv, kind: uniaxial}
  wide strip: {file: strip.csv, kind: planar, x: elongation, y: force per area, strain: true}
  inflation: {file: inflation.csv, kind: equibiaxial, held_out: true}
accept: {misfit: 0.1}             # for the tests that are held out; write it down before you look at them
source: {title: …, link: …, licence: …, read: …}
```

| Kind of test | x | y |
|:---|:---|:---|
| `uniaxial` | length over first length, sides free | force over first area |
| `planar` | the same for a wide strip whose width is held | force over first area |
| `equibiaxial` | the same in both directions of a sheet | force of one direction over first area |
| `bar` | strain of a bar along any path, back and forth as well (metals) | stress |

The tables have a line with the names of the columns. Commas separate the columns; with semicolons or tabs between the names, as Excel writes them in many countries, `1,05` is read as 1.05.

Numbers under `fixed`, `bounds` and `scatter` are in the unit of the file.

`strain: true` says that a column has the change of length over the first length where the first three kinds ask for the length.

## What the result does not say

Error bars rest on the scatter that the file states. A curve with thousands of points does not make them vanish: points that follow each other count as fewer, and the page says as how many. An error that is the same along a whole curve, such as a load cell that reads 2 % too much or a wrong thickness, cannot be seen in one test and is in no error bar. A test that is held out says something about tests like it, not about another batch, another temperature or another speed.
