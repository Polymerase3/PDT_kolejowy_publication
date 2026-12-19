# Input data

The data of the study are patient data and are not in this repository. `demo/demo_input.xlsx` has the same format
with invented values: it is written by [`tools/make_demo_data.R`](../tools/make_demo_data.R), which does not read the
data of the study. Its continuous values have three decimals and those of the study at most two, so none of them can be a
measured value; codes (sex, eye, SRF grade, lines of the visual acuity chart) use the same set of values by necessity.

Files that the analysis writes to this folder (`processed/`, `key/`) are ignored by git. `key/` holds the names that
belong to the patient IDs: never share it.

## Format

One Excel workbook with the sheet `Arkusz1`: the first row holds the headings, then one row per eye. The columns are
read by their position, and `R/00_clean_data.R` stops if a heading does not fit.

| Columns | Content | Values |
|---|---|---|
| 1 | Eye ID (not used) | text |
| 2, 3 | Surname, first name; replaced by an ID (`P001`, ...) | text |
| 4 | Sex | `K` female, `M` male |
| 5 | Age at PDT, years | number |
| 6 | Eye | `OP` right, `OL` left |
| 7–27 | Baseline | see below |
| 29–49 | Week 1 | see below |
| 51–71 | Month 1 | see below |
| 73–93 | Month 3 | see below |
| 95–115 | Month 6 | see below |

Columns 28, 50, 72 and 94 only hold the name of the visit. Each visit has the same 21 columns:

| Position | Content | Name in the code |
|---|---|---|
| 1 | Best-corrected visual acuity, decimal (0.1 to 1.0) | `visus_dec`, `logmar` |
| 2, 3 | Central subfield thickness, mean and minimum, µm | `cst`, `cst_min` |
| 4 | Whole macula volume, mm³ | `wmv` |
| 5 | Subretinal fluid: at baseline `1` present, `0` absent; at follow-up `0`, `+`, `++`, `+++` (or `1`, present without a grade) | `srf_any`, `srf_grade` |
| 6 | Central choroidal thickness, µm | `cct` |
| 7–9 | LSFG, macula: MV, MT, MV − MT | `mv`, `mt`, `mv_mt` |
| 10 | LSFG, macula: mean blur rate | `mbr` |
| 11 | Heading "waveform parameters", empty | – |
| 12–20 | LSFG, macula: fluctuation, skew, BOS, BOT, rising rate, falling rate, FAI, ATI, RI | `fluctuation` ... `ri` |
| 21 | LSFG, optic nerve head: mean blur rate | `onh_mbr` |

Empty cells are missing values. Eyes without subretinal fluid at baseline are excluded.
