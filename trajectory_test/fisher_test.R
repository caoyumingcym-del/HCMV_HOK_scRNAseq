## Enrichment of literature kinetic classes in each HCMV expression trajectory.
## One-sided Fisher's exact test per trajectory x class; background = genes with a literature class.
## Genes with two classes (e.g. "Delayed Early;Late") count toward both.
d <- read.delim("trajectory_literature_classes.tsv", stringsAsFactors = FALSE)
traj_names <- c("Immediate Early", "Early", "Delayed Early", "Early-Late", "Late")
d <- d[d$literature_class != "-", ]
cls <- strsplit(d$literature_class, ";")
classes <- traj_names
res <- do.call(rbind, lapply(1:5, function(t) do.call(rbind, lapply(classes, function(k) {
  inT <- d$trajectory == t; inK <- sapply(cls, function(x) k %in% x)
  tab <- table(factor(inT, c(TRUE, FALSE)), factor(inK, c(TRUE, FALSE)))
  ft <- fisher.test(tab, alternative = "greater")
  data.frame(trajectory = paste0(t, ": ", traj_names[t]), class = k, matched = k == traj_names[t],
             n_traj_classified = sum(inT), n_overlap = sum(inT & inK),
             expected = round(sum(inT) * sum(inK) / nrow(d), 1),
             odds_ratio = round(unname(ft$estimate), 2), p = ft$p.value)
}))))
res$FDR <- p.adjust(res$p, "BH")
res$p <- signif(res$p, 2); res$FDR <- signif(res$FDR, 2)
write.table(res, "trajectory_class_fisher_all.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("Classified genes:", nrow(d), "\n\n## Matching class per trajectory\n")
print(res[res$matched, -3], row.names = FALSE)
cat("\n## Any class with FDR < 0.1\n"); print(res[res$FDR < 0.1, -3], row.names = FALSE)
## global association: primary (first-listed) class vs trajectory
prim <- sapply(cls, `[`, 1)
gt <- table(trajectory = d$trajectory, class = factor(prim, classes))
print(gt)
set.seed(1)
cat("\nGlobal Fisher's exact test (simulated p, 1e5 reps): p =",
    signif(fisher.test(gt, simulate.p.value = TRUE, B = 1e5)$p.value, 2), "\n")
