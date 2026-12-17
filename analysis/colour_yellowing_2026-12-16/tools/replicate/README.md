# Replicate experiment: is iron yellowing a reproducible, heritable strain trait?

Question: do the four strains below show the same iron-specific yellowing (and the same lack of it) when re-grown on new plates, in independent plate sets, against controls on the same plates?

Strains (chosen from the control-subtracted iron-vs-Cr/Cu ranking in induction/iron_vs_crcu_contrast.json):
- 310 DBVPG_7539 and 123 TFCN_25-333Y-2: strongest iron-yellow relative to chromium and copper
- 303 DBVPG_6092 and 274 DBVPG_6803: strongest pink/red on chromium and copper relative to iron

Design: 4 strains x 5 conditions (no-metal control, Fe 10, Fe 20, Cu 10, Cu 20) x 2 replicate plates x 3 independent plate sets (R1-R3, separate days) = 120 spots. Each plate set has its own randomised well order (well_index). Use a fresh plate set per day, and keep the no-metal control on every plate.

Analysis plan (fixed before scoring):
1. Per strain, per condition: control-subtracted b* (yellow) and a* (red), with colonies centred on plate and size-adjusted, as in the main analysis.
2. Reproducibility: ICC of the iron shift across plate sets (R1-R3), and across replicate plates within a set.
3. Pass criteria: the high-iron-yellow strains stay above the pink strains on iron by at least the original contrast in at least 2 of 3 plate sets, and the iron shift has ICC > 0.5. Copper is a second, independent check.
4. If the ranking holds, the strains are a valid contrast for the heritability and genome-association work. If it does not, treat the original iron yellowing as plate/batch-driven.

Colony handling: one colony per spot; record the colony size, which the analysis needs for adjustment. Score with the same imaging settings as the main screen.
