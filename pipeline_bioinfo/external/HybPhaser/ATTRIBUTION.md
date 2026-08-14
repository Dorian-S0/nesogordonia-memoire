# Origine de ces scripts

Les 4 fichiers de ce dossier (`1_generate_consensus_sequences.sh`, `1a_count_snps.R`,
`1b_assess_dataset.R`, `1c_generate_sequence_lists.R`) sont des copies **non modifiées**
du pipeline HybPhaser :

> Nauheimer, L., Weigner, N., Joyce, E., Crayn, D., Clarke, C., & Nargar, K. (2021).
> HybPhaser: A workflow for the detection and phasing of hybrids in target capture
> data sets. *Applications in Plant Sciences*, 9(7), e11441.
> https://doi.org/10.1002/aps3.11441

Code source original : https://github.com/LarsNauheimer/HybPhaser
Licence : GNU GPL-3.0 (texte complet dans le fichier `LICENSE` de ce dossier).

Seul le fichier `config.txt` du pipeline a été personnalisé pour ce mémoire
(chemins, seuils) — voir `../config_RUN4.txt`. Aucune ligne de code de ces
4 scripts n'a été modifiée.

Ces fichiers sont inclus ici uniquement pour la reproductibilité exacte de
l'analyse (RUN4). Le crédit du code revient entièrement aux auteurs de HybPhaser.
