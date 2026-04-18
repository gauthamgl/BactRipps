# BactRiPP v14.0

> **B**acteriocin and **RiPP** discovery pipeline — a BAGEL5-inspired, multi-evidence computational framework for detecting bacteriocins, RiPPs, and colicin/proticin-like toxins in bacterial genomes and plasmids.

[![Python 3.8+](https://img.shields.io/badge/python-3.8%2B-blue.svg)](https://www.python.org/)
[![Pipeline](https://img.shields.io/badge/pipeline-14--stage-green.svg)]()
[![Genome Target](https://img.shields.io/badge/target-Proteus%20mirabilis%20HI4320-orange.svg)]()
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

---

## Overview

BactRiPP v14.0 is a 14-stage computational pipeline for discovering bacteriocins and ribosomally synthesized post-translationally modified peptides (RiPPs) in bacterial genomes. It integrates five independent evidence channels — *de novo* ORF discovery, leader peptide detection, machine learning ensemble classification, genomic cluster analysis, and homology/HMM validation — into a single weighted scoring framework.

**v14.0 introduces dedicated detection for colicins and proticins**, specifically targeting the putative colicin **PMIP30** (~488 aa) and immunity protein **PMIP31** (~73 aa) encoded on the conjugative virulence plasmid **pHI4320** of *Proteus mirabilis* HI4320 (GenBank: AM942759 + AP009063).

---

## Why BactRiPP?

Many bacteriocins are missed by standard genome annotation because:

- They are **small peptides** (15–200 aa) routinely excluded to limit false positives
- They show **rapid sequence divergence**, making BLAST unreliable for novel discovery
- They reside on **plasmids** absent from chromosome-only analyses
- Large colicins/proticins (300–600 aa) fall into a size gap between small RiPPs and conventional proteins

BactRiPP addresses all of these by combining 6-frame small ORF scanning, ML ensemble classification, and BGC cluster reconstruction in a single pipeline.

---

## Key Features

| Feature | Details |
|:--------|:--------|
| ORF discovery | Prodigal (meta mode) + 6-frame scan, 15–600 aa |
| ML ensemble | 8 calibrated classifiers on ~692 sequence features |
| Leader detection | GG, FNLD, Sec-signal, TonB-box, microcin motifs |
| BGC reconstruction | Sliding-window AOI detection → full cluster assembly |
| RiPP classes | 10+ classes including new `Proticin_Colicin` (300–600 aa) |
| Validation | DIAMOND homology + HMMER profile-HMM (Pfam-A) |
| Colicin-specific | Sec-signal leader, colicin Pfam HMMs, PMIP31 immunity detection |
| Output | CSV predictions, annotated FASTA, BGC table, 4-panel plots |

---

## Pipeline Architecture

```
INPUT: Bacterial genome FASTA (chromosome + plasmid)
       │
       ▼
 PHASE 1: ORF DISCOVERY
 ├── [Stage 1]  Prodigal ORF prediction (meta mode)
 ├── [Stage 2]  6-frame small ORF scan (15–600 aa, BAGEL5-style)
 ├── [Stage 3]  Sequence cleaning (strip *, X characters)
 └── [Stage 4]  Soft gatekeeper filter
       │
       ▼
 PHASE 2: FEATURE ANALYSIS
 ├── [Stage 5]  Leader peptide analysis (GG, Sec, FNLD, microcin)
 ├── [Stage 6]  ML ensemble (8 calibrated classifiers, ~692 features)
 └── [Stage 7]  Biosynthetic gene classification (BAGEL5-style)
       │
       ▼
 PHASE 3: CLUSTER ANALYSIS
 ├── [Stage 8]  AOI detection (sliding genomic window)
 └── [Stage 9]  BGC assembly and RiPP class assignment
       │
       ▼
 PHASE 4: OUTPUT
 ├── [Stage 10] Integrated scoring (weighted 5-channel evidence)
 ├── [Stage 11] Report generation + 4-panel plots
 └── [Stage 12] Save CSVs, FASTA, cluster data
       │
       ▼
 PHASE 5: VALIDATION
 ├── [Stage 13] DIAMOND homology search (bacteriocin DB)
 └── [Stage 14] HMMER profile-HMM scan (Pfam-A)
       │
       ▼
OUTPUT: Ranked candidates, BGC map, validated subset, plots
```

---

## Requirements

### Python Packages

```
biopython
pandas
numpy
scikit-learn
matplotlib
seaborn
tqdm
```

Install with:

```bash
pip install biopython pandas numpy scikit-learn matplotlib seaborn tqdm
```

### External Tools

| Tool | Purpose | Install |
|:-----|:--------|:--------|
| [Prodigal](https://github.com/hyattpd/Prodigal) | ORF prediction | `conda install -c bioconda prodigal` |
| [DIAMOND](https://github.com/bbuchfink/diamond) | Protein homology search | `conda install -c bioconda diamond` |
| [HMMER](http://hmmer.org/) | Profile-HMM domain scan | `conda install -c bioconda hmmer` |

All three must be available on your `PATH`.

---

## Installation

```bash
git clone https://github.com/your-org/BactRiPP.git
cd BactRiPP
pip install -r requirements.txt
```

The pipeline will clone the BPAGS (Bacteriocin Peptides Annotated Genomic Sequences) training dataset automatically on first run via the environment setup cell.

---

## Quick Start

### 1. Prepare your input

Provide a genome FASTA containing **both chromosome and plasmid sequences** as separate records in a single file:

```bash
cat AM942759.fna AP009063.fna > proteus_HI4320_full.fna
```

> ⚠️ **Important:** If only the chromosomal FASTA is provided, plasmid-encoded bacteriocins like PMIP30 will not be detected.

### 2. Run the pipeline

Open `BactRiPP_v14.ipynb` in Jupyter and run cells sequentially, or execute the standalone script:

```bash
python run_bactRiPP.py --input proteus_HI4320_full.fna --outdir results/
```

### 3. Proteus mirabilis / colicin-specific report

Run the dedicated reporter (Cell 8 of the notebook) after the main pipeline:

```python
report_proteus_hi4320_colicin(
    predictions_csv="results/production_bacteriocin_predictions.csv",
    validated_csv="results/bacteriocin_validated_final.csv"   # optional
)
```

This performs three targeted searches:
- **PMIP30** — putative colicin (468–508 aa)
- **PMIP31** — immunity protein (53–93 aa)
- Full ranked candidate table

---

## Scoring System

Each candidate receives a continuous score in [0, 1] combining five evidence channels:

| Component | Max Weight | Description |
|:----------|:---------:|:-----------|
| ML Ensemble | 35 | 8-model vote; weight scales with vote count |
| Leader Peptide | 25 | Confidence-weighted leader detection |
| Genomic Context | 15 | Nearby biosynthetic/immunity/transport genes |
| BGC Cluster | 15 | Cluster completeness score |
| Physicochemistry | 10 | Cationic (+4), amphipathic (+3), Cys-rich (+3) |

**Penalties** apply for transmembrane domains in mature region (×0.78), low net charge (×0.90), and gatekeeper soft flags (×0.93).

### Confidence Labels

| Score | Label |
|:------|:------|
| ≥ 0.85 | Very High |
| ≥ 0.65 | High |
| ≥ 0.50 | Medium |
| < 0.50 | Low |

---

## Output Files

| File | Description |
|:-----|:-----------|
| `production_bacteriocin_predictions.csv` | All candidates with features and scores |
| `production_bacteriocin_sequences.faa` | Annotated candidate sequences (FASTA) |
| `biosynthetic_gene_clusters.csv` | BGC-level summary (class, completeness, genes) |
| `prediction_summary.txt` | Human-readable counts and statistics |
| `bactRiPP_report_plots.png` | 4-panel visualisation (score dist., pie, scatter, bar) |
| `bacteriocin_validated_final.csv` | Candidates with DIAMOND + HMM validation merged |
| `hmmscan_results.domtblout` | Raw HMMER domain table |
| `diamond_results.tsv` | Raw DIAMOND alignment output |
| `bactRiPP_results_<timestamp>.zip` | Full output archive |

---

## v14.0 Changes

This release adds dedicated colicin and proticin detection. Six targeted upgrades were applied:

1. **New `Proticin_Colicin` RiPP class** — covers 300–600 aa, requires immunity context gene
2. **`Class_III_Large` size range expanded** — upper bound raised 350 → 600 aa
3. **Colicin biosynthetic signatures** — `Colicin_Immunity`, `TonB_receptor`, `OmpF_like` added to classifier
4. **6-frame ORF scan extended** — `max_aa` raised 200 → 600 aa
5. **Sec-signal leader detection** — canonical n/h/c-region + AXA cleavage + TonB-box motif
6. **Colicin Pfam HMMs + keywords** — PF09068, PF01206, PF11570, PF03515, PF17109 added; `proticin`, `klebicin`, `PMIP30` keywords added to DIAMOND validator

---

## Biological Background

### Bacteriocins and RiPPs

Bacteriocins are ribosomally synthesized proteinaceous toxins secreted by bacteria to kill closely related competitors. RiPPs (Ribosomally synthesized and Post-translationally modified Peptides) are a broader superfamily that includes lantibiotics, thiopeptides, microcins, and sactipeptides. Their encoding genes cluster in **Biosynthetic Gene Clusters (BGCs)** containing structural, modification, transport, and immunity genes.

### *Proteus mirabilis* HI4320 and Proticins

*P. mirabilis* HI4320 is a nosocomial uropathogen carrying the 36-kb conjugative virulence plasmid **pHI4320**. The plasmid encodes a putative colicin-like operon:

- **PMIP30** (~488 aa) — putative proticin / colicin precursor; kills competing bacteria via TonB-dependent receptor binding and pore formation or nuclease activity
- **PMIP31** (~73 aa) — cognate immunity protein; protects the producing cell by blocking the active site

Proticins are structurally and mechanistically analogous to *E. coli* colicins, but produced by *Proteus* species from plasmid-encoded operons.

---

## Limitations

- ML models are trained on **known bacteriocins**; entirely novel classes may be under-scored
- Leader detection is **motif-based**; completely novel leader structures may be missed
- DIAMOND validation requires **database coverage**; sequences with < 30% identity to any entry will be `UNVALIDATED`
- Plasmid-encoded candidates **require plasmid sequence** to be included in the input FASTA
- All results are **computational predictions** requiring experimental wet-lab validation

---

## Citation

If you use BactRiPP in your research, please cite this repository and the following key tools:

- **BAGEL**: van Heel *et al.* (2018). *Nucleic Acids Research*, 46, W278–W281.
- **Prodigal**: Hyatt *et al.* (2010). *BMC Bioinformatics*, 11, 119.
- **DIAMOND**: Buchfink *et al.* (2021). *Nature Methods*, 18, 366–368.
- **HMMER**: Eddy (2011). *PLOS Computational Biology*, 7(10), e1002195.
- **RiPP nomenclature**: Arnison *et al.* (2013). *Natural Product Reports*, 30, 108–160.
- ***P. mirabilis* HI4320 genome**: Pearson *et al.* (2008). *Journal of Bacteriology*, 190(11), 4027–4037.

---

## License

MIT License. See [LICENSE](LICENSE) for details.
