# SPC Fab Monitor

Simulates per-lot film-thickness metrology and runs X-bar/R, EWMA, Western Electric rules and Cp/Cpk on it.

## Why fabs use SPC

A fab runs the same step on thousands of wafers. Every measurement wobbles a little, so you cannot react to each one. SPC separates normal wobble from a real change (a drifting chamber, a worn part) by drawing control limits from the process's own history. A point outside the limits, or an unlikely pattern, says "something changed" before parts go out of spec and yield drops.

## Quick start

```
pip install -r requirements.txt
python spc.py --lots 50 --shift-at 30 --shift 1.5 --seed 1
python test_spc.py
```

Options: `--wafers` (per lot, 2-10, default 5), `--sites` (per wafer, default 9), `--target`, `--lsl`, `--usl` (nm), `--out` (PNG path). `--shift` is in sigma units of a single wafer measurement, applied from lot index `--shift-at` (0-based) onward. Without `--shift-at` the process stays in control. Control limits come from the lots before the shift (or all lots if no shift).

## Sample output

```
X-bar: CL 99.90  LCL 98.62  UCL 101.17 nm
R:     CL 2.21  LCL 0.00  UCL 4.67 nm
WE rule 1: 32, 33, 34, ...
EWMA out of limits: 32, 33, 34, ...
Cp 1.40  Cpk 1.22  (sigma within = 0.95 nm)
```

![SPC chart](chart.png)

Top to bottom: X-bar, R, EWMA. Red circles mark flagged lots.

## How it works

Each lot is a subgroup of n wafers; each wafer value is the mean of its site readings.

- X-bar/R: limits are `xbarbar +/- A2*Rbar` for the mean and `D3*Rbar`, `D4*Rbar` for the range (standard constants for n = 2-10). Within-process sigma is `Rbar/d2`.
- EWMA: `z = 0.2*x + 0.8*z_prev`, limits `+/- 3*sigma*sqrt(0.2/1.8*(1-0.8^(2i)))`. It reacts to small sustained shifts that a plain X-bar chart sees slowly.
- Western Electric rules on the X-bar chart (sigma = `A2*Rbar/3`):
  1. One point beyond 3 sigma.
  2. Two of three in a row beyond 2 sigma, same side.
  3. Four of five in a row beyond 1 sigma, same side.
  4. Eight in a row on one side of the centre line.
- Cp = `(USL-LSL) / (6*sigma)`, Cpk = `min(USL-mean, mean-LSL) / (3*sigma)`. Cp is the spec width relative to the process spread; Cpk also penalises being off-centre. Cpk of 1.33 or more is a common target.

## Related

[wafer-yield-simulator](https://github.com/justintime1888/wafer-yield-simulator): die yield, defect clustering and cost per good die.

## License

MIT
