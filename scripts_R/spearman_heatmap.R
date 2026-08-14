for (loc in c("C.utf8", "en_US.UTF-8")) {
  ok <- suppressWarnings(try(Sys.setlocale("LC_ALL", loc), silent = TRUE))
  if (!inherits(ok, "try-error") && ok != "") break
}

library(ggplot2)

df_large <- read.csv("nesogordonia_morpho_par_fleur.csv", stringsAsFactors = FALSE)

TAXONS <- c("dewevrei", "leplaei", "kabingaensis", "holtzii", "perpulchra")
df_large$taxon <- factor(df_large$taxon, levels = TAXONS)

LABELS_CAR <- c(
  filament_length = "Long. filament", ovary_length = "Long. ovaire",
  ovary_width = "Larg. ovaire", petal_length = "Long. petale",
  petal_width = "Larg. petale", sepal_length = "Long. sepale",
  sepal_width = "Larg. sepale", stamen_length = "Long. etamine",
  staminode_length = "Long. staminode", style_length = "Long. style",
  ratio_staminode_stamen = "Stam./Etam.", ratio_filament_stamen = "Fil./Etam.",
  ratio_style_ovary = "Style/Ovaire", ratio_petal_sepal = "Petale/Sepale",
  ratio_petal_LW = "Petale L/l", ratio_sepal_LW = "Sepale L/l"
)

car_bruts <- c("filament_length", "ovary_length", "ovary_width", "petal_length",
               "petal_width", "sepal_length", "sepal_width", "stamen_length",
               "staminode_length", "style_length")
car_ratios <- c("ratio_staminode_stamen", "ratio_filament_stamen",
                "ratio_style_ovary", "ratio_petal_sepal", "ratio_petal_LW", "ratio_sepal_LW")

all_vars <- c(car_bruts, car_ratios)
mat <- df_large[, all_vars]
rho <- cor(mat, method = "spearman", use = "pairwise.complete.obs")

# variables reordonnees par hierarchie (blocs colineaires)
dist_rho <- as.dist(1 - abs(rho))
hc <- hclust(dist_rho, method = "complete")
ord <- hc$order
rho_ord <- rho[ord, ord]

rho_long <- data.frame(
  var1 = factor(rep(rownames(rho_ord), ncol(rho_ord)), levels = rownames(rho_ord)),
  var2 = factor(rep(colnames(rho_ord), each = nrow(rho_ord)), levels = colnames(rho_ord)),
  rho  = as.vector(rho_ord)
)
rho_long$lab1 <- factor(LABELS_CAR[as.character(rho_long$var1)], levels = LABELS_CAR[rownames(rho_ord)])
rho_long$lab2 <- factor(LABELS_CAR[as.character(rho_long$var2)], levels = LABELS_CAR[colnames(rho_ord)])

g2 <- ggplot(rho_long, aes(x = lab2, y = lab1, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = ifelse(abs(rho) > 0.5 & as.character(var1) != as.character(var2),
                                sprintf("%.2f", rho), "")),
            size = 2.6, colour = "white", fontface = "bold") +
  scale_fill_gradientn(colours = c("#2166ac", "#92c5de", "#f7f7f7", "#f4a582", "#d6604d"),
                        limits = c(-1, 1), name = expression(rho["S"])) +
  labs(title = "Correlations de Spearman entre variables morphologiques",
       subtitle = "Variables reordonnees par hierarchie (complete linkage sur 1-|rho|)\nChiffres = |rho| > 0.50",
       x = NULL, y = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = element_text(size = 9),
        panel.grid = element_blank(),
        legend.key.height = unit(1.8, "cm"))

ggsave("g2_heatmap_spearman.png", g2, width = 10, height = 9, dpi = 150)
cat("Heatmap Spearman ecrit : g2_heatmap_spearman.png\n")
