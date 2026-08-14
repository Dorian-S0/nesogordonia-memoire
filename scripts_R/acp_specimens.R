for (loc in c("C.utf8", "en_US.UTF-8")) {
  ok <- suppressWarnings(try(Sys.setlocale("LC_ALL", loc), silent = TRUE))
  if (!inherits(ok, "try-error") && ok != "") break
}

library(ggplot2)
library(FactoMineR)
library(patchwork)

# BR courts = specimens morpho seuls. BR0000006295745 = M25-1153 (seul aussi en genetique)
LABEL_MAP <- c(
  "BR0000006295745" = "M25-1153",
  "type"    = "holtzii (type)",
  "BR9656"  = "BR9656",
  "BR2714"  = "BR2714", "BR2721" = "BR2721",
  "BR2684"  = "BR2684", "BR2707" = "BR2707",
  "BR7763"  = "BR7763",
  "BR3230"  = "BR3230", "BR3261" = "BR3261",
  "BR3506"  = "BR3506", "BR5698" = "BR5698",
  "BR3797"  = "BR3797", "BR3988" = "BR3988",
  "BR3995"  = "BR3995", "BR4008" = "BR4008"
)

df_long <- read.csv("nesogordonia_morpho_clean_raw.csv", stringsAsFactors = FALSE)
df_long <- df_long[df_long$type_photo == "fleur", ]
df_long$flower_id <- paste(df_long$taxon, df_long$id_specimen, df_long$numero_fleur, sep = "_")

TAXONS <- c("dewevrei", "leplaei", "kabingaensis", "holtzii", "perpulchra")
PAL <- c(dewevrei = "#1b9e77", leplaei = "#d95f02", kabingaensis = "#7570b3",
         holtzii = "#e7298a", perpulchra = "#66a61e")

ratio_par_piece <- function(data, cl, cw, nom) {
  sub <- data[data$caractere %in% c(cl, cw) & !is.na(data$tag_piece), ]
  sub <- aggregate(valeur_mm ~ flower_id + id_specimen + taxon + tag_piece + caractere, sub, mean)
  w <- reshape(sub, idvar = c("flower_id", "id_specimen", "taxon", "tag_piece"),
               timevar = "caractere", direction = "wide")
  names(w) <- gsub("valeur_mm\\.", "", names(w))
  w <- w[!is.na(w[[cl]]) & !is.na(w[[cw]]), ]
  w$ratio <- w[[cl]] / w[[cw]]
  out <- aggregate(ratio ~ id_specimen + taxon, w, mean)
  names(out)[3] <- nom
  out
}
ratio_petal <- ratio_par_piece(df_long, "petal_length", "petal_width", "ratio_petal_LW")

moy_spec <- aggregate(valeur_mm ~ id_specimen + taxon + caractere, df_long, mean)
wide <- reshape(moy_spec, idvar = c("id_specimen", "taxon"), timevar = "caractere", direction = "wide")
names(wide) <- gsub("valeur_mm\\.", "", names(wide))
wide$taxon <- factor(wide$taxon, levels = TAXONS)
wide$ratio_staminode_stamen <- wide$staminode_length / wide$stamen_length
wide$ratio_style_ovary <- wide$style_length / wide$ovary_length
wide$ratio_petal_sepal <- wide$petal_length / wide$sepal_length
wide <- merge(wide, ratio_petal, by = c("id_specimen", "taxon"), all.x = TRUE)

VARS_ACP <- c("staminode_length", "ratio_staminode_stamen", "ratio_style_ovary",
              "ratio_petal_sepal", "ratio_petal_LW", "petal_length", "ovary_length")
mat <- wide[, c("id_specimen", "taxon", VARS_ACP)]
mat$taxon <- factor(mat$taxon, levels = TAXONS)

cat("N specimens :", nrow(mat), "\n")
print(table(mat$taxon))
print(colSums(is.na(mat[, VARS_ACP])))

# Imputation par moyenne du taxon (repli sur moyenne generale si taxon vide)
mat_imp <- mat
for (v in VARS_ACP) {
  moy_gen <- mean(mat_imp[[v]], na.rm = TRUE)
  for (tx in TAXONS) {
    idx <- mat_imp$taxon == tx & is.na(mat_imp[[v]])
    moy_tx <- mean(mat_imp[[v]][mat_imp$taxon == tx], na.rm = TRUE)
    if (any(idx)) mat_imp[[v]][idx] <- ifelse(is.na(moy_tx), moy_gen, moy_tx)
  }
}

pca_in <- mat_imp[, c("taxon", VARS_ACP)]
res_pca <- PCA(pca_in, quali.sup = 1, scale.unit = TRUE, graph = FALSE)
pct <- round(res_pca$eig[, 2], 1)

print(round(res_pca$var$contrib[, 1:2], 1))
print(round(res_pca$var$cos2[, 1:2], 2))
print(dimdesc(res_pca, axes = 1:2, proba = 0.1))

coords <- as.data.frame(res_pca$ind$coord[, 1:2])
names(coords) <- c("Dim1", "Dim2")
coords$taxon <- mat_imp$taxon
coords$spec <- mat_imp$id_specimen
coords$label <- ifelse(!is.na(LABEL_MAP[coords$spec]), LABEL_MAP[coords$spec], coords$spec)

n_tax <- table(coords$taxon)
g_ind <- ggplot(coords, aes(x = Dim1, y = Dim2, colour = taxon, fill = taxon)) +
  { if (any(n_tax >= 3))
      stat_ellipse(data = coords[coords$taxon %in% names(n_tax[n_tax >= 3]), ],
                   type = "norm", level = 0.68, alpha = 0.13, geom = "polygon", show.legend = FALSE) } +
  geom_point(size = 3.5, alpha = 0.9) +
  geom_text(aes(label = label), size = 2.4, colour = "grey35", vjust = -0.9, hjust = 0.5, show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
  scale_colour_manual(values = PAL, name = "Taxon") +
  scale_fill_manual(values = PAL) +
  labs(
    title = "ACP morphométrique florale — niveau spécimen",
    subtitle = paste0("Dim1=", pct[1], "% | Dim2=", pct[2], "% | n=", nrow(coords),
                       " spécimens | imputation par moyenne du taxon"),
    x = paste0("Dim1 (", pct[1], "%)"),
    y = paste0("Dim2 (", pct[2], "%)")
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right", plot.subtitle = element_text(size = 9, colour = "grey40"))

vc <- as.data.frame(res_pca$var$coord[, 1:2])
names(vc) <- c("Dim1", "Dim2")
vc$var <- rownames(vc)
vc$cos2 <- rowSums(vc[, 1:2]^2)
cercle <- data.frame(x = cos(seq(0, 2 * pi, length = 200)), y = sin(seq(0, 2 * pi, length = 200)))

g_var <- ggplot(vc, aes(x = Dim1, y = Dim2)) +
  geom_path(data = cercle, aes(x = x, y = y), colour = "grey70", linewidth = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
  geom_segment(aes(x = 0, y = 0, xend = Dim1, yend = Dim2, colour = cos2),
               arrow = arrow(length = unit(0.25, "cm")), linewidth = 0.9) +
  geom_label(aes(x = Dim1 * 1.18, y = Dim2 * 1.18, label = var),
             size = 3.2, colour = "grey15", fill = "white", label.size = 0.2) +
  scale_colour_gradient(low = "#deebf7", high = "#08519c", name = "cos²") +
  coord_equal(xlim = c(-1.5, 1.5), ylim = c(-1.5, 1.5)) +
  labs(title = "ACP morphométrique florale — variables",
       x = paste0("Dim1 (", pct[1], "%)"), y = paste0("Dim2 (", pct[2], "%)")) +
  theme_bw(base_size = 12)

fig <- g_ind + g_var + plot_annotation(tag_levels = "A")

SORTIE <- "output"
dir.create(SORTIE, showWarnings = FALSE)
ggsave(file.path(SORTIE, "acp_figure_finale.pdf"), fig, device = "pdf", width = 28, height = 13, units = "cm")
ggsave(file.path(SORTIE, "acp_figure_finale_hd.png"), fig, width = 28, height = 13, units = "cm", dpi = 300)

cat("Fichiers écrits dans :", SORTIE, "\n")
