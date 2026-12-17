# Iron yellowing across Rhodotorula strains: analysis report

Status: 2026-12-16. Analysis of the heavy-metal colony screen; gene-level test pending.
Owner: Jason Stajich. Analysis folder: analysis/colour_yellowing_2026-12-16/.

## 1. Question

Some Rhodotorula strains turn yellower than their own no-metal control when grown on iron, while others do not. Is that a reproducible, mappable trait, and is it heritable and linked to genome content?

## 2. Data

- Source: the heavy-metal array screen, canonical table all_metals_measurementmeta.parquet (about 774,000 colony rows) under ArrayedHeavyMetalScreen/Data/DIRP on the HPCC shared folder. Colony colour is the ColorLab L, a, b GeoMedian columns; size is Size_Area.
- Strains: 320 with colour data, 277 with proteomes and a phylogeny. Of the 320, 321 have at least two treatments (the breadth panels cover all of them).
- Metals: cadmium, chromium, copper, iron, lead, zinc. Each metal was screened in four plate runs; each strain was screened in one run per metal (zero strains appear in two runs of the same metal).
- Control colonies: strains named Control* are excluded. Concentration 0 is the no-metal control.
- Note: this analysis read the parquet export, not the DuckDB database that the repository's CLAUDE.md names as the phenotype store. The DuckDB route should be used for the final version; see section 9.

## 3. How yellowing is computed

Each step is in scripts/induction.py (strain responses), scripts/color_adjusted.py (size adjustment) and the HPCC copies of these scripts.

1. Filter. Keep colonies with Size_Area of at least 800 pixels, all three colour values present, and a strain that is not a Control.
2. Size adjustment. For each channel (L, a, b), fit value = b0 + b1 log(area) + b2 log(area)^2 on the 118,819 control colonies (concentration 0). Each colony's adjusted value = raw value minus its fitted term plus the control mean. This removes the strong dependence of colour on colony size (Spearman rho 0.85 between chroma and area on controls).
3. Plate centring. Group colonies by Metadata_capture_datetime (one plate image). For each plate with at least five colonies, take the median adjusted value of all its colonies and subtract it from each colony. This removes plate-to-plate background differences. Colonies on plates with fewer than five colonies are dropped.
4. Cell medians. For each strain, metal and concentration, take the median centred value across colonies, requiring at least 10 colonies per cell.
5. Response. For each strain and metal, the response at each nonzero concentration is the cell median minus the cell median of the same strain's concentration-0 colonies on the same metal's plates. The strain-by-metal yellowing score is the mean of these responses across nonzero concentrations (requires at least two concentrations). Output: results/strain_metal_response.tsv, 1,816 strain-metal pairs.
6. Sign convention. Delta b* above zero means yellower (more yellow, less blue). Delta a* above zero means redder. Delta L* above zero means lighter.
7. Yes/no call. A strain is called yellow on a metal if its yellowing score is above +2 units. The threshold is my choice, not calibrated; the sensitivity to it has not been checked. Iron: 21 of 249 strains are yes (8%). Per-strain yes/no calls for all metals are in results/tip_yellow_calls.tsv.

Colour is relative to each plate's control and each run, not an absolute colour; differences between plates or runs cannot be compared directly.

## 4. Reliability of the shift

Split-half reliability: each strain's responses at the lower half of its concentrations are compared with its responses at the upper half, across strains (Spearman rho).

| Metal | Delta b* rho | Delta a* rho | Delta L* rho |
|---|---|---|---|
| Iron | 0.83 | 0.86 | 0.87 |
| Copper | 0.88 | 0.58 | 0.69 |
| Cadmium | 0.76 | 0.47 | 0.27 |
| Chromium | 0.59 | 0.50 | 0.67 |
| Zinc | 0.22 | 0.31 | 0.41 |
| Lead | 0.06 | 0.25 | 0.30 |

Iron and copper yellowing are reproducible across concentrations within a strain. Lead and zinc responses are not.

Cross-metal correlation of delta b* across strains (Spearman): iron is essentially uncorrelated with every other metal (-0.09 to +0.05). Cadmium, lead and zinc correlate with each other at 0.46 to 0.49; copper and chromium at 0.52. So iron yellowing is not a general metal response; cadmium, lead, zinc, copper and chromium share a red-versus-yellow axis instead.

## 5. Iron yellowing against copper and chromium

Contrast = iron delta b* minus the mean of chromium and copper delta b*. Strongest yellow on iron relative to chromium and copper: 310 DBVPG_7539 (+7.8), 123 TFCN_25-333Y-2 (+6.9), 251 TFCN_17-333P-8 (+6.2), 243 DBVPG_4950 (+5.6), 277 DBVPG_10882 (+5.5), 116 TFCN_25-0-2E333-9 (+5.0). Strongest the other way (pink or red on copper and chromium, not iron): 274 DBVPG_6803, 275 DBVPG_10075, 188 DBVPG_4380, 44 TFCN_7-9-2, 230 DBVPG_3773. Full table: results/iron_vs_crcu_contrast.json.

Strain 123 (TFCN_25-333Y-2) is yellow on iron (+5.9) but goes redder and less yellow on cadmium, lead and zinc (delta b* -9 to -12, delta a* +7 to +12). It shows little change on chromium and copper relative to its own control. An earlier informal reading that it turns yellow on cadmium and lead was not supported: the shift there is toward red.

Figures: both embedded in section 7, with PDF links.

## 6. Heritability and phylogenetic structure

Model: variance components on the 277-tip IQ-TREE phylogeny (LG+G4, Brownian covariance with a ridge of 0.01 times the mean diagonal, normalised). The trait is the standardised strain yellowing score; h2 is the variance share attributed to the phylogenetic covariance. Likelihood is profiled over h2; significance by 499 permutations of trait values across tips.

| Trait | n | h2 (95% profile CI) | Permutation p |
|---|---|---|---|
| Iron delta b* | 249 | 0.96 (0.86-0.98) | 0.002 |
| Copper delta b* | 269 | 0.99 | 0.002 |
| Cadmium delta b* | 263 | 0.99 (0.96-0.99) | 0.002 |
| Chromium delta b* | 265 | 0.97 (0.86-0.99) | 0.002 |
| Zinc delta b* | 263 | 0.96 (0.82-0.99) | 0.002 |
| Lead delta b* | 260 | 0.61 (0.00-0.91) | 0.012 |
| Iron delta L* and delta a* | 249 | 0.00 | 1.0 |

Interpretation: these h2 values are very high for every metal's yellowing, including copper, cadmium and chromium. They do not single out iron. A very large lineage (227 of 277 tips form one clade) dominates the covariance, so the model mostly contrasts that lineage with the rest. Centring trait values within the main clades (5 or 10 clusters) left iron h2 at 0.95. The estimates therefore measure lineage-level structure, which can include batch structure, not iron-specific heritability.

Pagel's lambda (phylogenetic signal, phylosig): iron 0.91 (p = 5e-6), copper 0.99 (p = 5e-22), cadmium 0.97 (p = 2e-8), chromium 0.94 (p = 6e-7), zinc 0.92 (p = 2e-6), lead 0.48 (p = 0.09). Table: results/phylosig_lambda.tsv.

## 7. Figures

Figure 1: per-metal yellowing on the tree. Each strain's delta b* for each metal, as a heatmap column (blue is less yellow, red is yellower). Built by scripts/phylo_traits.R with ggtree.

![Per-metal yellowing on the 277-tip tree](figures/tree_db_by_metal.png)

PDF: [tree_db_by_metal.pdf](figures/tree_db_by_metal.pdf)

Figure 2: iron yes/no calls per strain, and ancestral P(yellow) on the internal nodes (ace, ARD model, discrete).

![Iron yes/no calls and ancestral states](figures/tree_yes_no_ancestral_iron.png)

PDF: [tree_yes_no_ancestral_iron.pdf](figures/tree_yes_no_ancestral_iron.pdf)

Figure 3: the full 277-tip tree with readable isolate labels (each tip shows isolate, numeric ID and species), with the same per-metal heatmap as Figure 1.

![Full tree with isolate labels, per-metal yellowing](figures/tree_db_by_metal_labelled.png)

PDF: [tree_db_by_metal_labelled.pdf](figures/tree_db_by_metal_labelled.pdf)

Figure 4: R. mucilaginosa subtree (199 tips), same heatmap. Rooted at the midpoint of the subtree.

![R. mucilaginosa subtree with per-metal yellowing](figures/tree_mucilaginosa_db.png)

PDF: [tree_mucilaginosa_db.pdf](figures/tree_mucilaginosa_db.pdf)

Figure 5: R. dairenensis subtree (10 tips) with three outgroups: the three non-dairenensis tips nearest the dairenensis clade by tree distance (TFCN_186DK3-2 [16] and DBVPG_10348 [302], both unnamed Rhodotorula sp., and DBVPG_6660 [315], R. mucilaginosa). Two dairenensis proteomes share the isolate name DBVPG_3853 (IDs 192 and 195), so labels carry the numeric ID. Two tips have no colour data for any metal (see the heatmap).

![R. dairenensis subtree with outgroups](figures/tree_dairenensis_db.png)

PDF: [tree_dairenensis_db.pdf](figures/tree_dairenensis_db.pdf)

Ancestral values: results/iron_ancestral_nodes.tsv (node id, P(yellow), ancestral delta b* from fastAnc). These are reconstructions and have not yet been interpreted.

## 8. Batch check and replicates (what did not resolve it)

- Run correction. Each metal was screened in four runs, and each strain was screened in only one run per metal. Removing each run's median shift per compound changed nothing (means identical; heritability unchanged at iron h2 0.955). Run and metal are confounded, so this check cannot separate batch from the metal effect. See results/strain_metal_response_runadj.tsv and results/heritability_runadj.json.
- Replicate experiment (designed, not run). 4 strains (two iron-yellow, two not) x 5 conditions (no-metal control, Fe 10, Fe 20, Cu 10, Cu 20) x 2 replicate plates x 3 independent plate sets = 120 spots. Pass criteria: iron ranking holds in at least 2 of 3 plate sets and iron ICC above 0.5 across plate sets. Analysis script: scripts/replicate_analysis.py (tested on a simulated fixture only). Design files: replicate_design/ in the working folder on HPCC (not yet in this repository).

## 9. Genome association

Pfam presence/absence (fam277_presence.tsv, 24 families; minimum 3 carriers and 3 non-carriers) tested against yellowing with the phylogenetic GLS (scripts/assoc_iron.py; inverse of the ridge Brownian covariance).

- Iron: 11 families testable. None at q < 0.05 or q < 0.2. Best PF10181 (beta -1.47, p 0.077, q 0.84, 20 carriers). Table: results/gls_iron_db.tsv.
- Copper (comparison): 14 families testable. None at q < 0.05; PF12141 at q 0.18 (6 carriers, p 0.013). Table: results/gls_copper_db.tsv.

Limits: the presence table covers only 24 Pfam families, so the test is far too narrow to be informative. A gene-level test is needed.

Gene-level test (not done). The existing OrthoFinder run (Results_Nov29) covers only 69 species and cannot be used. A new orthogroup-only OrthoFinder run on all 277 proteomes (2,192,005 proteins; median 7,387 per proteome) was submitted to HPCC as SLURM job 33192502 (highclock, 64 CPUs, 7-day limit). At the time of writing it was pending with reason AssocGrpCpuLimit (the account's CPU cap is in use). Once it completes, the plan is: orthogroup presence/absence, the same phylogenetic GLS for iron and copper yellowing, Benjamini-Hochberg correction across orthogroups, and ancestral reconstruction for any hit.

## 10. Colour context (size-adjusted, 320 strains)

- Size-adjusted strain colours: results/strain_colours_sizeadj.tsv.
- PCA on the standardised strain L, a, b: variance 36%, 35%, 29% for PC1-PC3. Clusters (k-means) by silhouette: best k = 6 (0.37). Bootstrap stability (80% subsamples, adjusted Rand index): median 0.78 (IQR 0.64-0.90), lower than the unadjusted 0.93. Results: results/clustering_sizeadj.json, results/clusters_sizeadj.tsv.
- Colour validation (control plates): replicate-plate delta E within a strain median 5.6; between-strain median 7.8 (size-adjusted). Intraclass correlations for strain identity: L* 0.13, a* 0.38, b* 0.44. Colour is therefore a weak strain identifier on single colonies. Results: results/colour_validation_sizeadj.json.
- Widest colour ranges across treatments (max delta E between treatments per strain): results/colour_variation.tsv. Strain 277 (DBVPG_10882) has the widest range (delta E 47), followed by 123 (39.6) and 314 (32.8).

## 11. Caveats

1. Yes/no threshold (+2) is arbitrary and the binary calls are sensitive to it. Iron yes calls: 48 at +1, 29 at +1.5, 21 at +2, 4 at +3 (of 249). Copper: 105, 101, 85, 49 (of 269). Cadmium: 67, 31, 17, 4 (of 263). Chromium drops from 50 at +1 to 3 at +2. Base the analysis on the continuous score; treat yes/no as a display convenience.
2. Heritability and association are dominated by lineage structure; they cannot separate genetics from batch or plate effects in this design.
3. Each strain-metal pair comes from one plate run, so batch and metal are confounded.
4. Colour is relative to the plate control. Dark copper, lead and chromium colonies can partly reflect dark plate backgrounds.
5. The iron phenotype has not been measured on independent plates. The replicate experiment in section 8 is the test.
6. The Pfam association used 24 families and is not informative.
7. The ancestral reconstructions are not yet interpreted; their support has not been checked.

## 12. Reproduction

See run.sh in this folder for the ordered steps. Inputs are on the HPCC: the screen parquet (ArrayedHeavyMetalScreen Data/DIRP), the phenotype working folder (_workdir/rhodo_mannoprotein_2026-12-11), the 277-tip tree (tree277/iq.treefile and brownian_cov.json), and the Pfam presence table (fam277_presence.tsv). Scripts here are copies of the HPCC versions; the HPCC paths are hard-coded and should be parameterised before the scripts are reused.

## 13. Open items

1. Check the sensitivity of the yes/no call to the threshold.
2. Gene-level orthogroup test (job 33192502), once the job runs.
3. Replicate experiment, if plates are run; then run the replicate analysis.
4. Move the analysis to the DuckDB phenotype database (per CLAUDE.md) rather than the parquet export.
5. Interpret the ancestral reconstructions.
