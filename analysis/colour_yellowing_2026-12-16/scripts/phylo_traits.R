suppressMessages({library(ape); library(ggtree); library(ggplot2); library(phytools)})
W <- "/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/rhodo_mannoprotein_2026-12-11"
OUT <- file.path(W, "phylo_traits"); dir.create(OUT, showWarnings = FALSE)
tr <- read.tree(file.path(W, "tree277/iq.treefile"))
tr <- midpoint.root(tr)
resp <- read.delim(file.path(W, "induction/strain_metal_response.tsv"), stringsAsFactors = FALSE)
metals <- c("Iron","Copper","Cadmium","Chromium","Zinc","Lead")
tips <- tr$tip.label
M <- matrix(NA_real_, length(tips), length(metals), dimnames = list(tips, metals))
for (m in metals) {
  sub <- resp[resp$metal == m, ]
  M[, m] <- sub$db[match(tips, sub$strain)]
}
cat("tips", length(tips), "with iron", sum(!is.na(M[, "Iron"])), "\n")
# yes/no yellowing call: mean control-subtracted b* above +2 (yellower than the plate control by >2 units)
B <- ifelse(is.na(M), NA, ifelse(M > 2, "yes", "no"))
write.table(data.frame(strain = tips, M, check.names = FALSE), file.path(OUT, "tip_db_by_metal.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(strain = tips, B, check.names = FALSE), file.path(OUT, "tip_yellow_calls.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# phylogenetic signal per metal (Pagel lambda)
sig <- do.call(rbind, lapply(metals, function(m) {
  ok <- !is.na(M[, m]); pt <- keep.tip(tr, tips[ok]); x <- M[ok, m]; names(x) <- tips[ok]
  ps <- phylosig(pt, x, method = "lambda", test = TRUE)
  data.frame(metal = m, n = sum(ok), lambda = round(ps$lambda, 3), p = signif(ps$P, 3))
}))
write.table(sig, file.path(OUT, "phylosig_lambda.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(sig)
# ancestral states for iron yellowing: continuous (fastAnc) and binary (ARD marginal probabilities)
ok <- !is.na(M[, "Iron"]); pt <- keep.tip(tr, tips[ok]); x <- M[ok, "Iron"]; names(x) <- tips[ok]
fa <- fastAnc(pt, x, vars = FALSE, CI = FALSE)
bx <- factor(ifelse(x > 2, "yes", "no"), levels = c("no", "yes"))
ac <- ace(bx, pt, type = "discrete", model = "ARD")
pyes <- ac$lik.anc[, "yes"]
node_tab <- data.frame(node = as.integer(names(pyes)) , p_yes_iron = round(pyes, 3), anc_db_iron = round(fa[as.character(names(pyes))], 2))
write.table(node_tab, file.path(OUT, "iron_ancestral_nodes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("iron binary yes tips", sum(bx == "yes"), "of", length(bx), "\n")
# figure 1: tree with continuous yellowing per metal as heatmap columns
hm <- as.data.frame(M); rownames(hm) <- tips
p1 <- ggtree(tr, linewidth = 0.2) + geom_tiplab(size = 1.2, offset = 0.001, align = TRUE, linesize = 0.05)
g1 <- gheatmap(p1, hm, offset = 0.01, width = 0.8, colnames_position = "top", colnames_angle = 0, colnames_offset_y = 1, hjust = 0.5, font.size = 2.5) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, na.value = "grey90", name = "delta b* (yellow +)")
ggsave(file.path(OUT, "tree_db_by_metal.png"), g1, width = 10, height = 22, dpi = 110, limitsize = FALSE)
# figure 2: tree with yes/no yellowing calls per metal and iron ancestral probability at nodes
bb <- as.data.frame(ifelse(is.na(M), NA, ifelse(M > 2, 1, 0))); rownames(bb) <- tips
p2 <- ggtree(tr, linewidth = 0.2)
d2 <- data.frame(node = as.integer(names(pyes)), p = pyes)
p2 <- p2 %<+% d2 + geom_point2(aes(subset = !isTip, colour = p), size = 0.6) + scale_colour_gradient(low = "white", high = "#b2182b", name = "P(iron yellow), ancestral")
g2 <- gheatmap(p2, bb, offset = 0.01, width = 0.8, colnames_position = "top", font.size = 2.5, hjust = 0.5) +
  scale_fill_gradient(low = "white", high = "#b2182b", na.value = "grey90", name = "yellow (b*>2)")
ggsave(file.path(OUT, "tree_yes_no_ancestral_iron.png"), g2, width = 10, height = 22, dpi = 110, limitsize = FALSE)
cat("wrote figures and tables to", OUT, "\n")
