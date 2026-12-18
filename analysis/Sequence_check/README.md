# Human and mouse PPP1CC and PRDX4

This note accompanies the discussion of the two mouse studies in the combined manuscript. The six human sperm peptide sequences come from Supplementary Data S7, T8 of the manuscript and the public PXD037531 data.

## PPP1CC

The selected human transcript ENST00000340766.9 encodes PP1γ2 (ENSP00000341779.5, NP_001231903.1). The human and mouse PP1γ2 proteins have 335 identical residues across their full 337-residue sequences. The differences occur at position 4 (human Leu, mouse Ile) and position 316 (human Ala, mouse Gly). The last 23 residues, which distinguish PP1γ2 from PP1γ1 in these sequences, agree at 22 positions. The single human PP1γ2 peptide from Supplementary Data S7, T8 overlaps position 316. These observations identify the corresponding human form for the mouse experiment reported by Dey et al. [Dey et al. (2025)](https://doi.org/10.1530/REP-24-0256)

## PRDX4

Yim et al. identified an alternative first exon, termed exon 1A, in a 257-residue testis form in mice. They also reported a human transcript with this exon encoding a predicted 257-residue protein (historical Ensembl transcript ENST00000418872). The GENCODE v47 transcript selected in this study is ENST00000379349.5. Its translation, ENSP00000368654.1, has 185 annotated residues. Ensembl flags the 3′ coding end as incomplete. The annotation therefore leaves the protein’s tail unresolved. [Yim et al. (2011)](https://doi.org/10.1074/jbc.M111.257220) · [Ensembl archive](https://grch37.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000123131) · [Human Protein Atlas](https://www.proteinatlas.org/ENSG00000123131-PRDX4/structure)

The archived 257-residue human RefSeq prediction XP_005274495.1 and the 257-residue mouse RefSeq prediction XP_011246146.1 had 231 identical residues in 257 alignment columns (89.88%). The mouse sequence contains both amino-terminal segments reported by Yim et al. at the published positions. This percentage describes the two 257-residue reference sequences. The separate comparison in ../Comparison/compare_models.py confirms identity of all 185 annotated residues with the start of XP_005274495.1.

All five PRDX4 peptide strings from Supplementary Data S7, T8 matched the longer human reference exactly. They also occurred in a second, longer human prediction (XP_016884720.1). All five were absent from the conventional human PRDX4 precursor (NP_006397.1). Two of the five peptide strings overlap, with the shorter contained entirely in the longer. These findings support the alternative amino-terminal region in the public human sperm data. The peptides cannot determine how far the protein extends at its carboxyl terminus. The original within-gene specificity count refers to the translations in GENCODE v47.

Yim et al. detected the variant in mouse spermatids and reported that it was below detection in mature sperm. Homma et al. found that males lacking the testis variant, or lacking both PRDX4 forms, remained fertile under their experimental conditions. [Yim et al. (2011)](https://doi.org/10.1074/jbc.M111.257220) · [Homma et al. (2020)](https://doi.org/10.1038/s41598-020-74667-9)

## Files and reproduction

`data/reference_proteins.fasta` contains the versioned public amino acid sequences used for the primary comparisons and the conventional protein controls. `data/sources.tsv` gives the source for each record. `data/sperm_peptides.tsv` contains the six relevant rows and four identifying fields from Supplementary Data S7, T8. Exact human peptide searches use the reported amino acid letters with no substitutions. This is a reference-sequence check of previously reported peptide matches.

`results/identity.tsv` gives residue counts and identity percentages. The two denominators are all alignment columns and columns in which both sequences have a residue. `results/alignments.fasta` contains the aligned sequences. `results/peptide_locations.tsv` gives every exact match in the tested human proteins, with one-based inclusive positions. `results/peptide_conservation.tsv` shows the corresponding mouse segment for each of the six reported human peptide strings.

Run from the unpacked folder with Python 3.10 or later. The script uses the standard library.

```bash
python compare_isoforms.py --output-dir reproduced
python -m unittest discover -s tests -v
```

To reproduce all seven supplied comparisons, include the two selected GENCODE translations from the supplied v47 translation FASTA. The script checks both the protein and transcript version for each entry and writes the extra results to the chosen output directory.

```bash
python compare_isoforms.py --gencode-fasta ../Comparison/reference/gencode.v47.pc_translations.fa.gz --output-dir checked_v47
```

Pairwise alignments use global Needleman–Wunsch scoring with +2 for an exact match, −1 for a substitution and −4 for each gap position. Each of the two primary full-length alternative-form alignments is ungapped. The conventional forms are included as controls. No genome-wide screen or peptide-spectrum reassessment forms part of this comparison.
