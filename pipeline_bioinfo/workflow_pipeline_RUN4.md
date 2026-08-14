# Pipeline Nesogordonia — RUN4 (DIAMOND + HybPhaser)

Outils : Trimmomatic 0.39, HybPiper 2.3.4, DIAMOND 2.1.24, MAFFT v7.525, TrimAl v1.5.rev1, IQ-TREE 3.1.1, ASTRAL-III 5.7.8

## 0. Nettoyage des reads (Trimmomatic)

```bash
TrimmomaticPE \
  sample_R1.fastq.gz sample_R2.fastq.gz \
  sample_clean-READ1.fastq sample_unpaired_R1.fastq \
  sample_clean-READ2.fastq sample_unpaired_R2.fastq \
  ILLUMINACLIP:TruSeq3-PE.fa:2:30:10 \
  LEADING:3 TRAILING:3 \
  SLIDINGWINDOW:4:15 \
  MINLEN:36 \
  -threads 20
```

## 1. Assemblage des loci cibles (HybPiper, DIAMOND)

```bash
conda activate hybpiper

while read sample; do
  hybpiper assemble \
    -t_dna mega353.fasta \
    -r 01_clean_reads/${sample}-READ1.fastq 01_clean_reads/${sample}-READ2.fastq \
    --prefix ${sample} \
    --diamond \
    --cpu 10
done < namelist.txt

hybpiper stats -t_dna mega353.fasta gene namelist.txt
hybpiper recovery_heatmap seq_lengths.tsv
```

## 2. Filtrage des paralogues (HybPhaser)

```bash
conda activate hybpiper

bash 1_generate_consensus_sequences.sh
Rscript 1b_assess_dataset.R
Rscript 1c_generate_sequence_lists.R
```

Seuil clé dans `config.txt` : `target_sequence_length_coverage = 0.30`

## 3. Alignement multiple (MAFFT)

```bash
conda activate hybpiper

ls hybphaser_output_folder/03_sequence_lists/loci_consensus/*.fasta > genenames.txt

parallel --jobs 2 \
  'aln=$(echo {} | sed "s|.*/||; s|_consensus.fasta||")
   mafft --localpair --maxiterate 1000 --adjustdirectionaccurately --thread 10 {} \
   > 03_alignments/${aln}_consensus.aligned.fasta' \
  :::: genenames.txt
```

## 4. Filtrage des alignements (TrimAl)

```bash
conda activate hybpiper

for f in 03_alignments/*.fasta; do
  base=$(basename $f .fasta)
  trimal -in "$f" -out "04_trimmed/${base}_trim.fasta" -gt 0.8
done
```

## 5. Arbres de gènes (IQ-TREE)

```bash
conda activate hybpiper

parallel --jobs 2 \
  'aln={}
   base=$(basename $aln _trim.fasta)
   iqtree -s "$aln" -st DNA -m MFP -B 1000 -nt AUTO -ntmax 10 -seed 12345 \
     -pre "05_iqtrees/${base}"' \
  :::: 04_trimmed/*.fasta
```

`-st DNA` obligatoire avec IQ-TREE 3 sur données d'herbier (détection automatique du type de séquence non fiable).

## 6. Arbre d'espèces (ASTRAL-III)

```bash
conda activate Astral

cat 05_iqtrees/*.treefile > iqtrees.trees

nw_ed iqtrees.trees 'i & b<=50' o > iqtree-BS50.trees

java -jar astral.5.7.8.jar -i iqtree-BS50.trees -o iqtree-BS50_sp.tre

nw_reroot iqtree-BS50_sp.tre C_caricifolia > iqtree-BS50_sp_v2_rooted.tre
```
