library(ape)
library(treeio)
library(ggtree)
library(ggplot2)
library(dplyr)
library(ggtext)
library(patchwork)
library(maps)

col_africa  <- "#E8956D"
col_mada    <- "#5B9FBF"
col_mayotte <- "#9B7FBD"
col_out     <- "#AAAAAA"

# ---- Arbre ----
tree <- read.astral("iqtree-BS50_sp_v2_rooted.tre")

tip_labels <- data.frame(
  label = c(
    "C_caricifolia", "B_hsienmu", "E_spectabilis",
    "M25_861_clean", "M25_854_clean", "M25_1137_clean", "M25_842_clean",
    "M25_853_clean", "M25_860_clean", "M25_858_clean", "M25_846_clean",
    "M25_857_clean", "M25_1001_clean", "M25_833_clean", "M25_1000_clean",
    "M25_831_clean", "M25_837_clean", "M25_835_clean", "M25_838_clean",
    "M8388_clean", "M25_848_clean", "N_crassipes_PAFTOL039625",
    "M25_1148_clean", "M8422_clean", "M25_844_clean"
  ),
  main_name = c(
    "Cola caricifolia", "Burretiodendron hsienmu", "Eriolaena spectabilis",
    "N. kabingaensis var. kabingaensis (B)", "N. sp.",
    "N. holtzii (Kenya)", "N. holtzii (Tanzania)",
    "N. kabingaensis var. leplaei",
    "N. kabingaensis var. kabingaensis (A)",
    "N. kabingaensis var. dewevrei",
    "N. kabingaensis var. kabingaensis (C)",
    "N. tricarpellata", "N. normandii", "N. crassipes", "N. fertilis",
    "N. ambalabeensis", "N. stylosa", "N. pachyneura", "N. sp.",
    "N. suzanae (Mayotte)", "N. micrantha", "N. crassipes",
    "N. perrieri", "N. crassipes", "N. abrahamii"
  ),
  mnumber = c(
    "", "", "",
    "M25_861", "M25_854", "M25_1137", "M25_842",
    "M25_853", "M25_860", "M25_858", "M25_846",
    "M25_857", "M25_1001", "M25_833", "M25_1000",
    "M25_831", "M25_837", "M25_835", "M25_838",
    "M8388", "M25_848", "PAFTOL039625",
    "M25_1148", "M8422", "M25_844"
  ),
  group = c(
    "out", "out", "out",
    "africa", "africa", "africa", "africa",
    "africa", "africa", "africa", "africa",
    "mada", "mada", "mada", "mada",
    "mada", "mada", "mada", "mada",
    "mayotte", "mada", "mada", "mada", "mada", "mada"
  ),
  stringsAsFactors = FALSE
)

tip_labels$html_label <- ifelse(
  tip_labels$mnumber == "",
  paste0("<i>", tip_labels$main_name, "</i>"),
  paste0("<i>", tip_labels$main_name, "</i>",
         "   <span style='color:#BBBBBB; font-size:8pt'>(", tip_labels$mnumber, ")</span>")
)

tree@phylo$tip.label <- tip_labels$html_label[match(tree@phylo$tip.label, tip_labels$label)]
tip_labels$label <- tip_labels$html_label
n_tips <- length(tree@phylo$tip.label)

p_tree <- ggtree(tree, branch.length = "none", color = "#444444", linewidth = 0.6) +
  theme_tree() +
  xlim(NA, 60)

p_tree <- p_tree +
  geom_richtext(
    data = p_tree$data %>% filter(isTip),
    aes(x = x, y = y, label = label),
    hjust = 0, nudge_x = 0.4,
    size = 2.6, fill = NA, label.color = NA,
    label.padding = unit(c(0, 0, 0, 0), "lines")
  )

p_tree <- p_tree +
  geom_nodelab(
    aes(label = ifelse(!is.na(pp1), round(pp1, 2), "")),
    size = 2.1, hjust = 1.2, vjust = -0.4, color = "#444444"
  )

pie_data <- as_tibble(tree) %>%
  filter(!is.na(q1), node > n_tips) %>%
  select(node, q1, q2, q3)

pies <- nodepie(pie_data, cols = 2:4,
                 color = c(q1 = col_mada, q2 = col_africa, q3 = "#DDDDDD"),
                 alpha = 0.95)
p_tree <- p_tree + geom_inset(pies, width = 0.08, height = 0.08)

p_tree <- p_tree +
  theme(legend.position = "none", plot.margin = margin(10, 5, 10, 10))

# ---- Carte ----
world <- map_data("world")

africa_countries <- c("Democratic Republic of the Congo", "Cameroon", "Gabon",
                       "Liberia", "Ghana", "Nigeria", "Uganda", "Kenya", "Tanzania",
                       "Ivory Coast")

region      <- world %>% filter(long >= -20 & long <= 55 & lat >= -30 & lat <= 15)
africa_fill <- region %>% filter(region %in% africa_countries)
mada_fill   <- region %>% filter(region %in% "Madagascar")

p_map <- ggplot() +
  geom_polygon(data = region, aes(x = long, y = lat, group = group),
               fill = "#F0EDE8", color = "#CCCCCC", linewidth = 0.2) +
  geom_polygon(data = africa_fill, aes(x = long, y = lat, group = group),
               fill = col_africa, color = "white", linewidth = 0.2, alpha = 0.75) +
  geom_polygon(data = mada_fill, aes(x = long, y = lat, group = group),
               fill = col_mada, color = "white", linewidth = 0.2, alpha = 0.75) +
  annotate("point", x = 45.15, y = -12.8, size = 2.5, color = "white",
           fill = col_mada, shape = 21, stroke = 0.8) +
  annotate("text", x = 46.2, y = -12.0, label = "Mayotte", size = 2.0,
           color = col_mada, fontface = "italic", hjust = 0) +
  coord_fixed(xlim = c(-18, 52), ylim = c(-28, 12), ratio = 1) +
  annotate("rect", xmin = -16.5, xmax = -13.5, ymin = -21, ymax = -20,
           fill = col_africa, alpha = 0.75, color = NA) +
  annotate("text", x = -12.8, y = -20.5, label = "Clade africain", size = 2.0,
           hjust = 0, color = col_africa) +
  annotate("rect", xmin = -16.5, xmax = -13.5, ymin = -23.5, ymax = -22.5,
           fill = col_mada, alpha = 0.75, color = NA) +
  annotate("point", x = -15, y = -23.0, size = 1.8,
           fill = col_mada, color = "white", shape = 21, stroke = 0.5) +
  annotate("text", x = -12.8, y = -22.4, label = "Clade OIO", size = 2.0,
           hjust = 0, color = col_mada) +
  annotate("text", x = -12.8, y = -23.6, label = "(Madagascar + Mayotte)", size = 1.8,
           hjust = 0, color = col_mada) +
  annotate("rect", xmin = -16.5, xmax = -13.5, ymin = -26, ymax = -25,
           fill = col_out, alpha = 0.75, color = NA) +
  annotate("text", x = -12.8, y = -25.5, label = "Outgroups", size = 2.0,
           hjust = 0, color = col_out) +
  theme_void() +
  theme(plot.margin = margin(10, 10, 10, 0))

# ---- Assemblage ----
final <- p_tree + p_map +
  plot_layout(widths = c(2.8, 1.6)) +
  plot_annotation(
    title = "Phylogenie de Nesogordonia Baill. (ASTRAL-III, RUN4, BS >= 50)",
    theme = theme(plot.title = element_text(size = 9, face = "bold.italic", hjust = 0, margin = margin(b = 8)))
  )

ggsave("phylogenie_nesogordonia.pdf", plot = final, width = 36, height = 22, units = "cm", dpi = 300)
ggsave("phylogenie_nesogordonia.png", plot = final, width = 36, height = 22, units = "cm", dpi = 300)

cat("Figure exportee : phylogenie_nesogordonia.pdf\n")
