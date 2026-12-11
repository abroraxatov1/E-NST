# Data of the first paper
Measured K depletion profiles of oilseed rape (soil K in umol per 100 g soil; dC = bulk value minus the measured content; bulk 295 (low), 517 (untreated), 1365 (high)).
Source: the thesis (Kuchenbuch 1983); the day-7 profiles are also published in Kuchenbuch and Jungk (1984); digitized by R. Kuchenbuch.

| file | columns | note |
|---|---|---|
| `{low,untreated,high}_NH4OAc_d7.csv`, `{...}_HCl_d7.csv` | distance_mm, dC_umol_100g | day 7 |
| `{low,untreated,high}_NH4OAc_d4.csv` | distance_mm, Kexch_umol_100g, dC_umol_100g | day 4, corrected files of 3 Dec 2026 (replace the day-4 sheets of the time-course workbook, which contain a digitization error: the point at 0.49 mm with -28 in "K1 depl profile 4"). low: re-digitized points 0.1 to 1.2 mm (10 Nov), workbook points beyond 1.2 mm; untreated and high: workbook points, duplicates removed. Lowest K content: 151, 164, 196. |

Read the columns BY NAME: the day-4 files have the K content in the second and dC in the third column. `tests/test_data_files.py` checks the files.
Negative dC far from the root is measurement scatter and stays in the files; the high treatment does not return to dC = 0 within 10 mm (real depletion).
`dC_table_d7.csv`: summary table of the day-7 profiles (Prof. Kuchenbuch).
`nst3/`: transcribed NST 3.0 printouts of Norbert Claassen's runs (21 Nov 2026) for the verification.
