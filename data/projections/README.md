# External projections (ZiPS, Steamer, ...)

`compare_projections.R` reads one CSV per system and season from this folder.

## File names

`<system>_<season>.csv`, where `<season>` is the season being projected (the
preseason projection for that year):

```
steamer_2022.csv  steamer_2023.csv  steamer_2024.csv  steamer_2025.csv  steamer_2026.csv
zips_2022.csv     zips_2023.csv     zips_2024.csv     zips_2025.csv     zips_2026.csv
```

Any system name made of letters and digits works (`atc_2024.csv`, ...). The script
only compares seasons for which **every** system has a file.

## How to get them

1. On FanGraphs, open the Projections page (`fangraphs.com/projections`).
2. Choose the system (ZiPS or Steamer), batters, all positions.
3. For past seasons use the **Historical Preseason Projections** selector (ZiPS 2010-2026,
   Steamer 2012-2026). FanGraphs lists this as **members-only data**, so it needs your
   own FanGraphs membership. These files are exported by hand; nothing in this project
   logs in to FanGraphs or scrapes behind the membership.
4. Use the table's **Export Data** button and save the CSV with the name above.
5. Make sure the table shows **all** players (not just a qualified-player subset).

## What the script needs

Two columns, found by name regardless of case:

* `PlayerId` (FanGraphs player id; also accepted: `playerid`, `IDfg`)
* `wRC+`

If your export uses different column names, tell me and I will add them.

## Current-season snapshot (public)

The projections for the **upcoming** season are public. Export Steamer and ZiPS for 2027
now (`steamer_2027.csv`, `zips_2027.csv`) and commit them: together with the 2027
projections that `run_projection.R` saves to `snapshots/`, they make a **prospective** test,
scored once the 2027 season is over, that cannot have been tuned on the outcome.
