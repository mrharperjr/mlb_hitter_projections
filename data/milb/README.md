# data/milb/ — hand-exported FanGraphs minor-league batting

One CSV per season, named `milb_<season>.csv` (for example `milb_2026.csv`). These take priority over the web pull.

Export: open the leaderboard with `season` and `season1` set to the year, keeping `level=milb`,
`groupby=player,level`, `qual=0`, `stats=bat`, `type=8`, then use **Export Data**.

Format (confirmed on 2026): 26 columns including Name, Team, Level, G, PA, HR, BB%, K%, ISO, BABIP, wOBA, xwOBA, wRC+,
PlayerId (FanGraphs minor-league id, "sa..."), and MLBAMID (used to link to MLB). One row per player and level;
a Team of "- - -" is the player's total across teams at that level. There is no age column (added from the Chadwick register).
