# Data

Raw specimen data are not included in this repository. Individual-level
carapace width and body weight measurements are available from the
corresponding author on reasonable request.

To run the pipeline, place the raw file here as `Ev_population_data.csv`
with one row per specimen and these columns:

| Column | Description |
|---|---|
| `ID` | unique specimen identifier |
| `Month` | full month name of collection |
| `Year` | year of collection |
| `Serial_Number` | specimen number within that month's sample |
| `Site` | Gewakhali, Hiron Point, or Pashakhali |
| `Sex` | M or F |
| `BW_g` | body weight, grams |
| `CW_mm` | carapace width, millimetres |
| `Sample_Date` | date of collection (YYYY-MM-DD) |

`scripts/01_prepare_data.R` derives everything else (month labels,
log-transforms, Fulton's K) from these fields.
