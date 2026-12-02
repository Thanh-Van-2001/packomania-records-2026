# 2,120 improved packings of equal circles

This repository holds **2,120 packings of N equal circles** in 16 containers. Each one has a larger circle radius than the best packing listed on [Packomania](https://www.packomania.com) (E. Specht) on 1 December 2026.

The packings were submitted to Packomania on 2 December 2026. They are not yet listed there.

## Results

| Table | Container | Previous table last updated | New records | N range | Largest gain (radius) |
|---|---|---|---|---|---|
| crc | 1 × a rectangles, a = 0.1, 0.2, …, 0.8 | 2010–2013 | 1,170 | 31–437 | +1.96e-4 (N = 115, a = 0.8; +0.46 %) |
| ccq | circular quadrant | 2011 | 488 | 57–600 | +2.96e-5 (N = 105) |
| crt | isosceles right triangle | 2011 | 177 | 54–299 | +2.21e-5 (N = 79) |
| cxd | regular 16-gon | 2023 | 110 | 25–200 | +8.58e-5 (N = 148) |
| cpt | regular pentagon | 2023 | 92 | 47–200 | +1.88e-5 (N = 132) |
| cpd | regular 15-gon | 2023 | 47 | 43–122 | +1.32e-4 (N = 69) |
| chx | regular hexagon | 2020 | 10 | 32–110 | +1.09e-5 (N = 32) |
| chp, coc, cno, cdc, chd, cdd, ctd, crd, ced | regular 7-, 8-, 9-, 10-, 11-, 12-, 13-, 14- and 17-gons | 2020–2023 | 26 | 19–48 | +3.86e-5 (7-gon, N = 44) |

Most gains are small. The median gain is about 3e-5 of the radius, and 582 of the packings improve the radius by more than 0.01 %. `summary.csv` lists the old and new radius of every packing.

## Files

- `packings/<table>/<name>.pck`: one file per packing, in the Packomania submission format. Line 1 is the radius, rounded down to 30 digits. Line 2 is the author. Each further line is the centre `x y` of one circle. File names follow the Packomania coordinate files, for example `crt163.pck` or `crc150_0.500000000000.pck`.
- `summary.csv`: table, packing, N, previous record radius, new radius and gain.
- `verify_pck.py`: independent check of every file (see below).
- `code/`: the search code (`pack2.py`), the exact-decimal check against the record table (`verify_pack.py`), and the script that merged the runs into the submission (`build_submission.py`).

## Containers

These are the conventions of the Packomania coordinate files. Packomania's own record coordinates reproduce the listed record radii under them, which was checked to 1e-30 for the rectangles and to the 12 printed digits for the polygons.

- **crt:** x ≥ 0, y ≥ 0, x + y ≤ 1.
- **ccq:** x ≥ 0, y ≥ 0, x² + y² ≤ 1.
- **crc:** [−1/2, 1/2] × [−a/2, a/2].
- **Regular K-gons:** circumradius 1, centred at the origin, with one side horizontal at the bottom.

## Verification

```
pip install mpmath
python verify_pck.py
```

For every file, the script computes the radius allowed by the centres in 50-digit decimal arithmetic. That radius is the smaller of half the least distance between two centres and the least distance from a centre to the boundary.

The script then checks two things:
- the computed radius is at least the radius written in line 1;
- the radius in line 1 is larger than the previous record in `summary.csv`.

Only packings that beat the previous record by more than 1e-9 are included.

## How they were found

The search starts from the current Packomania packing for each N and runs basin hopping:
- **Moves:** move one to four circles into the largest holes, or shift all centres slightly at random.
- **Relaxation:** remove overlaps with L-BFGS.
- **Local optimisation:** sequential linear programming on the centres and the radius.

In each LP step, the distances between nearby circles and the distances to the boundary are linearised. Because the linearised distance never exceeds the true distance, a step is kept only if the true feasible radius grows. Each N ran for 3 to 15 minutes on one CPU core.

The runs used three machines over about 30 hours. Two practical notes:
- The HiGHS LP solver in SciPy 1.8 sometimes stalls or aborts. Each LP call therefore has a time limit, and each run has a hard timeout.
- For the 7- to 14-gons and the 17-gon, the Packomania tables stop at N = 48, so only N ≤ 48 was searched.

## Credits

- **Previous packings and the record tables:** Eckard Specht, [Packomania](https://www.packomania.com), and the researchers credited there. Every search started from a Packomania packing.
- **Search, checks and write-up:** Thanh Van Nguyen (Tsinghua Shenzhen International Graduate School, Tsinghua University), with AI assistance (Claude, Anthropic) for code and checks.

## Licence

MIT (see `LICENSE`).
