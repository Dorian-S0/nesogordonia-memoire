# Nesogordonia — mémoire

Scripts et données utilisés pour l'analyse morphologique et phylogénomique de *Nesogordonia* (Dombeyoideae, Malvaceae) dans le cadre du mémoire.

## Infos 

**scripts_R/** — les scripts qui produisent les figures du mémoire : une ACP florale par spécimen, des boxplots de mesures et de ratios floraux, une heatmap de corrélations de Spearman, et la figure de l'arbre phylogénétique ASTRAL-III avec une carte de distribution.

**data/** — les données de mesures brutes. Le dossier `floral/` contient les mesures florales (pétales, sépales, étamines, style, ovaire...), en deux formats : une ligne par mesure, et une ligne par fleur avec les ratios déjà calculés. Le dossier `vegetatif/` contient les mesures foliaires (longueur, largeur, surface de feuille, pétiole), fusionnées à partir des exports d'annotation d'images d'herbier, un par taxon.

**pipeline_bioinfo/** — la documentation du pipeline bioinformatique complet (nettoyage des reads, assemblage HybPiper, filtrage HybPhaser, alignement, arbres de gènes, arbre d'espèces), avec les commandes et paramètres exacts utilisés. Le sous-dossier `external/HybPhaser/` contient les scripts du pipeline HybPhaser tels quels, non modifiés.

## HybPhaser

Les scripts dans `pipeline_bioinfo/external/HybPhaser/` viennent du pipeline HybPhaser (Nauheimer et al. 2021, https://github.com/LarsNauheimer/HybPhaser, licence GPL-3.0). il n'ont pas été écrits, je les utilise tels quels — seul le fichier de configuration a été adapté à mes données. La licence originale est incluse dans ce dossier.

> Nauheimer, L., Weigner, N., Joyce, E., Crayn, D., Clarke, C., & Nargar, K. (2021). HybPhaser: A workflow for the detection and phasing of hybrids in target capture data sets. *Applications in Plant Sciences*, 9(7), e11441.



Les protocoles utilisés et cités dans le mémoire se trouvent ici : `protocoles/references/references_labo.zip`.
