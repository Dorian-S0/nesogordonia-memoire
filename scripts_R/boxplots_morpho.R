for (loc in c("C.utf8", "en_US.UTF-8")) {
  ok <- suppressWarnings(try(Sys.setlocale("LC_ALL", loc), silent = TRUE))
  if (!inherits(ok, "try-error") && ok != "") break
}
library(ggplot2)

df_long <- read.csv("nesogordonia_morpho_clean_raw.csv", stringsAsFactors = FALSE)
df_long <- df_long[df_long$type_photo == "fleur", ]
df_long$flower_id <- paste(df_long$taxon, df_long$id_specimen, df_long$numero_fleur, sep = "_")

df_large <- read.csv("nesogordonia_morpho_par_fleur.csv", stringsAsFactors = FALSE)
df_large$row_id <- seq_len(nrow(df_large))

TAXONS <- c("dewevrei", "leplaei", "kabingaensis", "holtzii", "perpulchra")
PAL <- c(dewevrei = "#1b9e77", leplaei = "#d95f02", kabingaensis = "#7570b3",
         holtzii = "#e7298a", perpulchra = "#66a61e")

df_long$taxon <- factor(df_long$taxon, levels = TAXONS)
df_large$taxon <- factor(df_large$taxon, levels = TAXONS)

LABELS_CAR <- c(
  filament_length = "Long. filament", ovary_length = "Long. ovaire",
  ovary_width = "Larg. ovaire", petal_length = "Long. pétale",
  petal_width = "Larg. pétale", sepal_length = "Long. sépale",
  sepal_width = "Larg. sépale", stamen_length = "Long. étamine",
  staminode_length = "Long. staminode", style_length = "Long. style",
  ratio_staminode_stamen = "Stam./Étam.", ratio_filament_stamen = "Fil./Étam.",
  ratio_style_ovary = "Style/Ovaire", ratio_petal_sepal = "Pét./Sép.",
  ratio_petal_LW = "Pét. L/l", ratio_sepal_LW = "Sép. L/l"
)

car_bruts <- c("filament_length", "ovary_length", "ovary_width", "petal_length",
               "petal_width", "sepal_length", "sepal_width", "stamen_length",
               "staminode_length", "style_length")

car_ratios <- c("ratio_staminode_stamen", "ratio_filament_stamen",
                "ratio_style_ovary", "ratio_petal_sepal",
                "ratio_petal_LW", "ratio_sepal_LW")

TH <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 38, hjust = 1, size = 9),
        strip.background = element_rect(fill = "grey92"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank())

# G1a : longueurs absolues (source df_long)
sub_brut <- df_long[df_long$caractere %in% car_bruts & !is.na(df_long$valeur_mm), ]
sub_brut$label_car <- factor(LABELS_CAR[sub_brut$caractere], levels = LABELS_CAR[car_bruts])
n_brut <- aggregate(id_specimen ~ taxon + label_car, sub_brut, FUN = function(x) length(unique(x)))
names(n_brut)[3] <- "n"

g1a <- ggplot(sub_brut, aes(x = taxon, y = valeur_mm, fill = taxon)) +
  geom_boxplot(alpha = 0.75, outlier.size = 1.2, outlier.alpha = 0.5,
               width = 0.55, colour = "grey35", linewidth = 0.4) +
  geom_text(data = n_brut, aes(x = taxon, y = Inf, label = paste0("n=", n)),
            vjust = 1.5, size = 2.8, colour = "grey30", inherit.aes = FALSE) +
  scale_fill_manual(values = PAL, name = "Taxon") +
  facet_wrap(~label_car, scales = "free_y", ncol = 4) +
  labs(title = "Longueurs absolues par taxon", x = NULL, y = "mm") +
  TH

# G1b : ratios biologiques (source df_large reshapé)
sub_rat <- reshape(df_large[, c("row_id", "taxon", car_ratios)],
                    varying = car_ratios, v.names = "valeur_mm",
                    timevar = "caractere", times = car_ratios, direction = "long")
sub_rat$row_id <- NULL
sub_rat$id <- NULL
sub_rat <- sub_rat[!is.na(sub_rat$valeur_mm), ]
sub_rat$taxon <- factor(sub_rat$taxon, levels = TAXONS)
sub_rat$label_car <- factor(LABELS_CAR[sub_rat$caractere], levels = LABELS_CAR[car_ratios])

# n reel de fleurs mesurees sur les deux organes du ratio (avant imputation)
vrai_n_ratio <- function(car_l) {
  chars <- switch(car_l,
    ratio_staminode_stamen = c("staminode_length", "stamen_length"),
    ratio_filament_stamen  = c("filament_length", "stamen_length"),
    ratio_style_ovary      = c("style_length", "ovary_length"),
    ratio_petal_sepal      = c("petal_length", "sepal_length"),
    ratio_petal_LW         = c("petal_length", "petal_width"),
    ratio_sepal_LW         = c("sepal_length", "sepal_width")
  )
  fl <- df_long[df_long$type_photo == "fleur", ]
  fl$flower_id <- paste(fl$taxon, fl$id_specimen, fl$numero_fleur, sep = "_")
  has_both <- tapply(fl$caractere[fl$caractere %in% chars],
                      fl$flower_id[fl$caractere %in% chars],
                      function(x) all(chars %in% x))
  fl_ok <- names(has_both[has_both])
  fl_sub <- unique(fl[fl$flower_id %in% fl_ok, c("taxon", "id_specimen", "flower_id")])
  tapply(fl_sub$id_specimen, fl_sub$taxon, function(x) length(unique(x)))
}

n_rat_list <- lapply(car_ratios, function(r) {
  ns <- vrai_n_ratio(r)
  data.frame(taxon = factor(names(ns), levels = TAXONS),
             label_car = factor(LABELS_CAR[r], levels = LABELS_CAR[car_ratios]),
             n = as.numeric(ns))
})
n_rat <- do.call(rbind, n_rat_list)

g1b <- ggplot(sub_rat, aes(x = taxon, y = valeur_mm, fill = taxon)) +
  geom_boxplot(alpha = 0.75, outlier.size = 1.2, outlier.alpha = 0.5,
               width = 0.55, colour = "grey35", linewidth = 0.4) +
  geom_text(data = n_rat, aes(x = taxon, y = Inf, label = paste0("n=", n)),
            vjust = 1.5, size = 2.8, colour = "grey30", inherit.aes = FALSE) +
  scale_fill_manual(values = PAL, name = "Taxon") +
  facet_wrap(~label_car, scales = "free_y", ncol = 3) +
  labs(title = "Ratios biologiques par taxon", x = NULL, y = "ratio (sans unité)") +
  TH

SORTIE <- "output"
dir.create(SORTIE, showWarnings = FALSE)

ggsave(file.path(SORTIE, "boxplot_longueurs.pdf"), g1a, device = "pdf", width = 32, height = 22, units = "cm")
ggsave(file.path(SORTIE, "boxplot_ratios.pdf"), g1b, device = "pdf", width = 26, height = 18, units = "cm")
ggsave(file.path(SORTIE, "boxplot_longueurs_hd.png"), g1a, width = 32, height = 22, units = "cm", dpi = 300)
ggsave(file.path(SORTIE, "boxplot_ratios_hd.png"), g1b, width = 26, height = 18, units = "cm", dpi = 300)

cat("Fichiers écrits dans :", SORTIE, "\n")
