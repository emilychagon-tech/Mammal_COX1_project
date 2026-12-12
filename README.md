# COX1 evolution in marine and terrestrial mammals

## Introduction

There are physiological adaptations that marine mammals have evolve independently to survive prolonged periods underwater where limited oxygen is available. Mitochondrial gene COX1 encodes for subunit I of cytochrome c oxidase, which is a very important component of Complex IV in the mitochondrial electron transport chain. Since this is such an important component when it comes to aerobic energy production, we decided to investigate the effect changes have on it. 
We hypothesis that marine mammals showcase higher ratios of nonsynonymous to synonymous substitutions (ω) because of selective pressures resulting from repeated exposure to hypoxia. To find out we will be using phylogenetic reconstruction, codon substitution models, and amino acid sequence comparisons from COX1 coding sequence from twenty mammals.


## Methods

20 mammal’s species were selected:
10 marine mammals 
10 terrestrial mammals
The species selected were chosen to represent the independent evolutionary transitions from aquatic environment. COX1 coding sequences were taken from NCBI GenBank using Biopython (Benson et al., 2013; Cock et al., 2009).
Protein sequences were aligned using MAFFT v7 (Katoh and Standley, 2013).


## Results

Our maximum likelihood phylogeny showcased cetaceans and pinnipeds as different clades with an ultrafast bootstrap support of 82% and 98%, seen in Figured 1. We had strong support from closely releated species, such as orcas and bottlenose dolphins (100%) and blue and humpback whales (100%). However, we can still see low support for several deeper evolutionary relationships. 

![COX1 maximum-likelihood tree. Blue highlights mark marine mammal branches.](media/image_readme.png)

**Figure 1.** Maximum-likelihood tree of 20 mammals based on *COX1* coding sequences. Blue highlights identify marine mammal branches.

Our branch model analysis did reveal a significant difference in selective pressure when it came to the marine and background linages (LRT = 31.27, P = 2.25 × 10⁻⁸). Marine mammals showcased around 2.67-fold higher ω than background lineages (Table 1).

**Table 1.** Maximum-likelihood estimates for codeml branch models on the *COX1* gene tree.

| Model | lnL | Parameters | ω | P-value |
| :--- | :--- | :--- | :--- | :--- |
| **Null** | −11483.232107 | 40 | 0.00583 | - |
| **Alternative** | −11467.598317 | 41 | Background: 0.00369;<br>Marine: 0.00987 | 2.25 × 10⁻⁸ |

There was a strong purifying selection because both of the ω values remained considerably below one. However, there is a somewhat relaxed purifying selection observed from the higher ω coming from marine mammals. In our amino acid comparison w could not identified a fixed group-specific differences between the marine mammals and terrestrial mammals. 

## Discussion

Our findings are conclusive with our original hypothesis that COX1 has a different selective pressure in marine mammals. Even previous studies have identified certain differences in evolutionary rates when it came to genes coding for oxygen availability and hypoxia tolerance (Nery et al., 2013; Tian et al., 2016).
However, our results cannot determine a positive selection or establish causal relationship when it comes to hypoxia and observed evolutionary differences. There are limitations to our study such as single mitochondrial gene, limited taxonomic sampling, and using an inferred gene tree instead of an established species tree. Future studies that would incorporate mitochondrial genes as well as functional analyses could give a better understanding of molecular adaptation when it came to aquatic environments. 


## Reproduce the analysis

Run the commands from the repository root in a Bash shell with Python 3.10+, Biopython, MAFFT, IQ-TREE 2, and PAML installed. The deposited FASTAs are the original inputs. To reproduce the reported results, use the FASTA files already in `data/`. No email is needed for those steps.

Downloading the sequences again, run this command from the repository root with your own email address. It searches current NCBI records and rewrites the local FASTAs and metadata.

```bash
NCBI_EMAIL="your-email@example.com" python scripts/download_sequences.py
```

```bash
mkdir -p results/{alignment,iqtree,statistics} results/paml/{M0,M2,M0_check,M2_check}

mafft --auto data/COX1_protein.fasta > results/alignment/COX1_aligned.faa
python scripts/rebuild_codon_alignment.py paml > results/alignment/COX1.phy
python scripts/rebuild_codon_alignment.py fasta > results/alignment/COX1_aligned.fasta

iqtree2 -s results/alignment/COX1_aligned.fasta -st DNA -m MFP \
  -B 1000 -alrt 1000 -T 2 --seed 42 -pre results/iqtree/COX1
python scripts/root_tree.py
python scripts/label_tree.py

(cd results/paml/M0 && codeml ../../../scripts/M0.ctl)
(cd results/paml/M2 && codeml ../../../scripts/two_ratio.ctl)
(cd results/paml/M0_check && codeml ../../../scripts/M0_check.ctl)
(cd results/paml/M2_check && codeml ../../../scripts/M2_check.ctl)
python scripts/likelihood_test.py > results/statistics/LRT_results.txt
python scripts/compare_amino_acids.py > results/statistics/amino_acid_changes.csv
```

The historical PAL2NAL invocation used `pal2nal.pl results/alignment/COX1_aligned.faa data/COX1_cds.fasta -codontable 2 -nogap -output paml` (or `-output fasta` for the nucleotide FASTA). The included rebuild script explicitly reproduces the column filtering observed in both original codon files.

## References

1.	Ponganis PJ. 2011. Diving mammals. Comprehensive Physiology 1:447–465.
2.	Mirceta S, et al. 2013. Evolution of mammalian diving capacity traced by myoglobin net surface charge. Science 340:1234192.
3.	Nery MF, Arroyo JI, Opazo JC. 2013. Accelerated evolutionary rate of the myoglobin gene in long-diving whales. Journal of Molecular Evolution 76:380–387.
4.	Tian R, et al. 2016. Evolutionary genetics of hypoxia tolerance in cetaceans during diving. Genome Biology and Evolution 8:827–839.
5.	Benson DA, et al. 2013. GenBank. Nucleic Acids Research 41:D36–D42.
6.	Cock PJA, et al. 2009. Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics 25:1422–1423.
7.	Katoh K, Standley DM. 2013. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution 30:772–780.
8.	Suyama M, Torrents D, Bork P. 2006. PAL2NAL: robust conversion of protein sequence alignments into the corresponding codon alignments. Nucleic Acids Research 34:W609–W612.
9.	Kalyaanamoorthy S, et al. 2017. ModelFinder: fast model selection for accurate phylogenetic estimates. Nature Methods 14:587–589.
10.	Hoang DT, et al. 2018. UFBoot2: improving the ultrafast bootstrap approximation. Molecular Biology and Evolution 35:518–522.
11.	Minh BQ, et al. 2020. IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. Molecular Biology and Evolution 37:1530–1534.
12.	Yang Z. 2007. PAML 4: phylogenetic analysis by maximum likelihood. Molecular Biology and Evolution 24:1586–1591.
