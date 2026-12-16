#!/usr/bin/env bash
# Ordered record of the iron-yellowing analysis. Run on the HPCC (SLURM) unless noted.
# Paths are the HPCC working folders used on 2026-12-11 to 2026-12-16; they are hard-coded in the scripts.
set -euo pipefail
W=/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/rhodo_mannoprotein_2026-12-11

# 1. Colour size adjustment and strain colours (job 33121081): scripts/color_adjusted.py
# 2. Strain-by-metal responses (control-subtracted, plate-centred): scripts/induction.py -> induction/strain_metal_response.tsv
#    Run-corrected variant (no effect, see report section 8): scripts/induction_runadj.py
# 3. Split-half reliability, cross-metal correlations, contrast ranking: run inside scripts/induction.py output
# 4. Heritability (variance components on the 277-tip tree): scripts/heritability.py
#    Clade-centred variant: scripts/heritability_clades.py (not copied here; see report section 6)
# 5. Phylogenetic signal, yes/no calls, ancestral states and figures (R 4.5.2): scripts/phylo_traits.R
# 6. Pfam phylogenetic GLS: scripts/assoc_iron.py -> induction/gls_iron_db.tsv, gls_copper_db.tsv
# 7. Replicate analysis (run once the plates are imaged): scripts/replicate_analysis.py
# 8. Gene-level orthogroup test: OrthoFinder -og on the 277 proteomes (SLURM job 33192502, pending); not yet run.

echo "Inputs: ${W}; see YELLOWING_ANALYSIS.md"
