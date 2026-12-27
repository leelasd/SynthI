# Macrocycle Core Enumeration & Chemical Space Analysis Workflow

A reproducible, end-to-end **SynthI + RDKit + PubChem** workflow for retrosynthetic decomposition, endocyclic core replacement, unnatural-peptide turn hopping, and chemical space diversity profiling of macrocyclic drugs—demonstrated on Revolution Medicines' published **RAS(ON) tri-complex macrocyclic inhibitors** (**RMC-6236 / daraxonrasib**, **RMC-7977**, **RMC-6291 / elironrasib**, and **RMC-9805 / zoldonrasib**).

---

## Table of Contents
1. [Motivation & Overview](#1-motivation--overview)
2. [How SynthI Handles Macrocycles (and How to Enumerate Endocyclic Cores)](#2-how-synthi-handles-macrocycles-and-how-to-enumerate-endocyclic-cores)
3. [Directory Structure](#3-directory-structure)
4. [Quick Start (Reproducible Pipeline)](#4-quick-start-reproducible-pipeline)
5. [Step-by-Step Workflow Details](#5-step-by-step-workflow-details)
   - [Step 1: Native BB Classification, Synthonization & Indole Core Search](#step-1-native-bb-classification-synthonization--indole-core-search)
   - [Step 2: Two-Phase Orthogonal Macrocycle Enumeration (1,680 Designs)](#step-2-two-phase-orthogonal-macrocycle-enumeration-1680-designs)
   - [Step 3: Chemical Space, bRo5 Permeability & Diversity Analysis](#step-3-chemical-space-bro5-permeability--diversity-analysis)
6. [Key Scientific Findings & Showcase Designs](#6-key-scientific-findings--showcase-designs)
7. [Practical Engineering Notes & Known SynthI Caveats](#7-practical-engineering-notes--known-synthi-caveats)
8. [Data Sources & Citations](#8-data-sources--citations)

---

## 1. Motivation & Overview

Macrocyclic peptides and peptidomimetics (such as the sanglifehrin-inspired 18-membered RAS(ON) tri-complex glues) offer unique binding geometry for flat protein–protein interfaces while maintaining beyond-Rule-of-5 (bRo5) oral bioavailability through conformational pre-organization and shielded hydrogen-bond donors.

Standard automated analogue generators typically restrict enumeration to **exocyclic side chains** (caps and solubilizing handles) while keeping the macrocycle core static. This workflow demonstrates how to use **SynthI's native synthon language and dummy-atom coupling framework** to enumerate **both endocyclic core modules simultaneously**:

- **Heterobicyclic aromatic cores** (indoles, 7-azaindoles, fluoro/CF₃-indoles, exit-vector regioisomers, and `+1 CH₂` homologs discovered natively from **PubChem** via `searchForSynthonAnalogues()`).
- **Unnatural peptide turn elements** (12 commercially accessible **PubChem** α-, β-, cyclic, fluorinated, spiro, and N-methylated amino acids classified and synthonized natively by `SynthI_BBs`).
- **Exocyclic amide caps & N1-alkylators** (e.g., trans-2-methylcyclopropyl, 3-oxabicyclo[3.1.0]hexane, 2,2-difluorocyclopropyl, oxetane-3-carbonyl; N-Et vs N-CH₂CF₃).

Across the full combinatorial matrix, the pipeline assembles and cyclizes **1,680 / 1,680 unique chemically valid macrocycles (0 reaction failures)**, recovers **exact RMC-6236 (daraxonrasib)** as an internal validation anchor, spans **five ring sizes (14- to 18-membered)**, achieves high internal scaffold diversity (**`1 − mean pairwise Tanimoto = 0.570`**), and places **82.1% (1,379 / 1,680)** in a compact oral macrocyclic peptide permeability sweet spot (`MW ≤ 720`, `cLogP 2.0–5.5`, `HBD ≤ 2`, `TPSA ≤ 140 Å²`).

---

## 2. How SynthI Handles Macrocycles (and How to Enumerate Endocyclic Cores)

### 2.1 Retrosynthetic Ring-Opening (`SetupForMacrocycles.xml`)
When [`fragmentation.__firstMolCut`](../../src/SynthI.py) encounters any ring containing **> 11 atoms** (all four Revolution Medicines reference compounds contain an **18-membered ring**), it automatically switches Stage 1 from acyclic rules (`config/Setup.xml`) to macrocycle ring-opening rules (`config/SetupForMacrocycles.xml`). On **RMC-6236**, Stage 1 immediately identifies:
- **`MR1.2_0` (Macrolactamization / N-acylation of piperazic acid)**
- **`MR2.1_0` (Macrolactonization at the neopentyl ester)**
- **`MR6.2_0` (Chan-Evans-Lam C–N coupling)**

Subsequent stages hand off cleanly to standard `R1–R13` rules, decomposing RMC-6236 into **213 synthetic pathways / 134 synthons** and RMC-7977 into **248 pathways / 156 synthons** (sharing **44 identical core synthons**).

### 2.2 Why Stock `analoguesLibraryGeneration()` Skips Macrocycle Closure — And the Orthogonal Fix
In stock [`src/SynthI.py`](../../src/SynthI.py), `analoguesLibraryGeneration()` skips `MR*` pathways (`if "MR" in comb.name: continue`) for three technical reasons:
1. **Unimolecular vs. Bimolecular SMARTS Grouping**: `config/SetupForMacrocycles.xml` places parentheses on the product side (`[C:1][#23].[N:2][#74]>>([C:1]-[N:2])`), which RDKit interprets as an *intermolecular* 2-molecule reaction rather than an *intramolecular* ring closure. Placing parentheses on the **reactant** side (`([C:1][#23].[N:2][#74])>>[C:1]-[N:2]`) enables unimolecular ring closure via `RunReactants((seco_mol,))`.
2. **Chemoselective Ordering (Preventing Oligomerization)**: Mixing two bifunctional synthons that both carry `[V]` (`:10`) and `[W]` (`:20`) leads to head-to-tail polymerization. Ordering the couplings orthogonally eliminates self-reaction completely:

| Phase | Reaction | SynthI Dummy Atoms | Chemoselectivity Guarantee |
| :--- | :--- | :--- | :--- |
| **Phase 1a** | Intermolecular Suzuki (`R12.1`) | Core `[c:1][#23]` (`V`) + Thiazole-AA `[c:2][#108]` (`Hs`) | Free `-OH` and `-COOH` remain untouched |
| **Phase 1b** | Intermolecular Esterification (`R2.1`) | Biaryl `C-O[#74]` (`W`) + UAA `C(=O)[#23]` (`V`) | Builds the linear seco-ester precursor cleanly |
| **Phase 2** | **Unimolecular Macrolactamization** | `([#6;$([#6](=[#8])[#6]):1][#23:3].[#7;A;+0:2][#74:4])>>[#6:1]-[#7:2]` | 1-argument `RunReactants((seco_vw,))` closes the macrocycle cleanly |

---

## 3. Directory Structure

```text
examples/macrocycle_enumeration/
├── README.md                                  # This workflow documentation
├── data/
│   ├── reference_macrocycles.csv              # PubChem CIDs, SMILES & InChIKeys (RMC-6236/7977/6291/9805)
│   ├── pubchem_unnatural_peptides.smi         # 14 curated PubChem unnatural amino acid BBs
│   ├── pubchem_indole_replacements.smi        # 287 SynthI-classified PubChem indole-replacement BBs
│   ├── pubchem_indole_Synthmode.smi           # Pre-indexed SynthI library (1,592 unique synthons)
│   └── enumerated_1680_macrocycles.csv        # All 1,680 valid macrocycles + descriptors + PCA/t-SNE coords
├── scripts/
│   ├── synthonize_and_search_cores.py         # Step 1: Native SynthI classification, synthonization & core search
│   ├── enumerate_macrocycles.py               # Step 2: 2-phase orthogonal assembly & unimolecular ring closure
│   └── analyze_chemical_space.py              # Step 3: Morgan PCA/t-SNE, bRo5 profiling & RDKit 2D grids
└── figures/
    ├── pubchem_uaas_grid.png                  # RDKit grid of the 12 PubChem unnatural peptide BBs
    ├── chemspace_pca_tsne.png                 # Morgan r=2 PCA & t-SNE chemical space map (N=1,680)
    ├── bro5_property_space.png                # bRo5 MW vs cLogP & TPSA vs HBD permeability space
    ├── diversity_distributions.png            # Tanimoto similarity continuum & ring-size histogram
    ├── closest_6.png                          # RDKit 2D structures: Top 6 closest to RMC-6236
    ├── novel_6.png                            # RDKit 2D structures: Top 6 most novel / diverse designs
    └── oral_sweetspot_6.png                   # RDKit 2D structures: Top 6 oral permeability sweet-spot designs
```

---

## 4. Quick Start (Reproducible Pipeline)

Run all three steps from the repository root using [`uv`](https://docs.astral.sh/uv/) (or any Python environment with `rdkit`, `pandas`, `numpy`, `scikit-learn`, and `matplotlib`):

```bash
# Step 1: Classify & synthonize PubChem unnatural peptides + 287 indole replacements,
#         then run native SynthI searchForSynthonAnalogues() on 4 indole core topologies
uv run --with rdkit python3 examples/macrocycle_enumeration/scripts/synthonize_and_search_cores.py

# Step 2: Enumerate all 1,680 core-hopped macrocycles (0 failures, recovers exact RMC-6236)
uv run --with rdkit --with pandas python3 examples/macrocycle_enumeration/scripts/enumerate_macrocycles.py

# Step 3: Run chemical space PCA/t-SNE, internal diversity, bRo5 profiling & RDKit 2D grids
uv run --with rdkit --with pandas --with numpy --with scikit-learn --with matplotlib \
    python3 examples/macrocycle_enumeration/scripts/analyze_chemical_space.py
```

All scripts accept CLI flags (`--help`) to point at your own vendor building-block `.smi` catalogs, custom reference CSVs, or custom output paths.

---

## 5. Step-by-Step Workflow Details

### Step 1: Native BB Classification, Synthonization & Indole Core Search

[`scripts/synthonize_and_search_cores.py`](scripts/synthonize_and_search_cores.py) demonstrates why you do **not** need to hand-pick bioisosteres. Instead, you feed raw PubChem/vendor SMILES directly into SynthI's native stack:

1. **PubChem Unnatural Peptide Building Blocks (`data/pubchem_unnatural_peptides.smi`)**:
   13 of 14 unnatural amino acids auto-classify (`Aminoacids_AlphaAmino_Acid` or `Aminoacids_BetaAmino_Acid`) and synthonize directly into bifunctional `[CH:10]=O / [NH:20]` synthons:

   ![PubChem Unnatural Peptide Building Blocks](figures/pubchem_uaas_grid.png)

   > **Conformational Ring-Size Takeaway**: In RMC-6236, piperazic acid is acylated at its β-hydrazide nitrogen (a **4-atom `C(=O)–CH–NH–N` backbone span**), producing an 18-membered macrocycle. Standard cyclic α-amino acids (pipecolic acid, 4,4-difluoroproline, azetidine-2-COOH, Aib, ACPC) span **3 atoms (`C(=O)–CH–N`)** and contract the ring by 1 atom, whereas **cyclic β-amino acids such as nipecotic acid (CID 4498)** span **4 atoms (`C(=O)–CH–CH₂–N`)**—preserving the exact 18-membered ring size while replacing the hydrazide `N–N` bond.

2. **PubChem Indole-Replacement Building Blocks (`data/pubchem_indole_replacements.smi`)**:
   Running 287 classified PubChem heterobicycles through `SynthI_BBs` generates **1,592 unique indexed synthons** (`data/pubchem_indole_Synthmode.smi`). Querying `searchForSynthonAnalogues(synth_lib, simTh=0.30)` automatically retrieves **126 synthetically compatible drop-in replacements** across four core topologies—including **7-azaindoles** (`CID 10307932`, `CID 24729605`), **benzimidazoles** (`CID 71651963`), **4-/6-/7-Br exit-vector regioisomers**, **fluorinated/CF₃ indoles**, and **`+1 CH₂` linker homologs** (`5-bromo-1H-indole-3-ethanol`, `CID 122956`).

   Because `searchForSynthonAnalogues()` enforces exact mark and marked-atom valence equality (`self.marks == cand.marks`), any query requiring `[nH:20]` (for `R5.1` N-alkylation) automatically filters out O/S heterobicycles lacking an NH handle—preventing synthetically dead proposals.

---

### Step 2: Two-Phase Orthogonal Macrocycle Enumeration (1,680 Designs)

[`scripts/enumerate_macrocycles.py`](scripts/enumerate_macrocycles.py) stitches two complementary tracks in one unified chemical space:

- **Track A — Pure 3-Handle PubChem Cores (1,440 macrocycles)**:
  15 real 3-handle PubChem cores (native SynthI hits: 4-/5-/6-/7-Br indole-3-methanols & -3-ethanols, α-Me & α-CF₃ indole alcohols, fluoro/CF₃-indoles, and 4-/5-Br-7-azaindoles) × 2 N1-alkylators (`N-Et`, `N-CH₂CF₃`) × 12 PubChem unnatural peptide turns × 4 commercial exocyclic caps. Requires **zero C2-H activation**.
- **Track B — Full Tri-Complex Cores (240 macrocycles)**:
  5 C2-pyridine-piperazine-bearing cores (N-Et-indole, N-Et-7-azaindole, benzofuran, benzothiophene, N-CH₂CF₃-indole) × 12 PubChem unnatural peptide turns × 4 commercial caps. Anchors **exact RMC-6236 (`MC_1441`, `Sim = 1.000`)** inside the enumerated library.

---

### Step 3: Chemical Space, bRo5 Permeability & Diversity Analysis

[`scripts/analyze_chemical_space.py`](scripts/analyze_chemical_space.py) featurizes **100% of all 1,680 macrocycles** plus the four Revolution Medicines reference landmarks (`data/reference_macrocycles.csv`) with 2048-bit Morgan (`r=2`) fingerprints and RDKit physicochemical descriptors.

#### Chemical Space Topology (PCA & t-SNE)
![PCA and t-SNE Chemical Space](figures/chemspace_pca_tsne.png)

#### Oral Macrocycle bRo5 Permeability Space
![bRo5 Property Space](figures/bro5_property_space.png)

#### Tanimoto Similarity Continuum & Ring-Size Distribution
![Diversity and Ring-Size Distributions](figures/diversity_distributions.png)

---

## 6. Key Scientific Findings & Showcase Designs

### Quantitative Library Summary

| Metric | Value | Notes |
| :--- | :--- | :--- |
| **Total Enumerated Macrocycles** | **1,680** (0 failures) | 1,440 Track A + 240 Track B |
| **Exact RMC-6236 Recovery** | **Yes (`Sim = 1.000`)** | Internal validation of 3-step orthogonal cyclization |
| **Tanimoto to RMC-6236 (`Morgan r=2`)** | **0.227 → 1.000** | Median = `0.34` (Track A: `0.32`, Track B: `0.65`) |
| **Internal Pairwise Diversity (`1 − T`)** | **0.570** | Mean pairwise Tanimoto = `0.430` (50,000 random pairs) |
| **Macrocycle Ring-Size Spectrum** | **14 – 18 atoms** | 14 (216), 15 (720), 16 (360), 17 (300), 18 (84) |
| **AbbVie/Kihlberg bRo5 Pass Rate** | **1,680 / 1,680 (100.0%)** | `MW ≤ 1000, cLogP −2..10, HBD ≤ 5, HBA ≤ 15, TPSA ≤ 250, RotB ≤ 20` |
| **Oral Peptide Sweet Spot** | **1,379 / 1,680 (82.1%)** | `MW ≤ 720, cLogP 2.0–5.5, HBD ≤ 2, TPSA ≤ 140 Å²` |

### Core-Family Comparison

| Core Family | Count | Mean MW (Da) | Mean cLogP | Mean TPSA (Å²) | Tanimoto vs RMC-6236 (Min–Max) |
| :--- | ---: | ---: | ---: | ---: | :---: |
| `TriComplex-Indole` | 48 | 815.3 | 5.64 | 132.2 | `0.67 – 1.00` |
| `TriComplex-TFE-Indole` | 48 | 869.3 | 6.19 | 132.2 | `0.61 – 0.90` |
| `TriComplex-7-Azaindole` | 48 | 816.3 | 5.04 | 145.1 | `0.58 – 0.88` |
| `TriComplex-Benzothiophene` | 48 | 804.3 | 5.88 | 127.3 | `0.53 – 0.81` |
| `TriComplex-Benzofuran` | 48 | 788.2 | 5.42 | 140.4 | `0.52 – 0.80` |
| `Indole-MeOH` (Track A) | 96 | 552.9 | 3.32 | 103.6 | `0.29 – 0.56` |
| `Indole-EtOH` (Track A) | 288 | 566.9 | 3.37 | 103.6 | `0.24 – 0.55` |
| `Indole-Regio` (4/6/7-Br) | 288 | 552.9 | 3.32 | 103.6 | `0.24 – 0.53` |
| `7-Azaindole` (Track A) | 192 | 553.8 | 2.72 | 116.5 | `0.23 – 0.53` |
| `Indole-αSubst` (α-Me/α-CF₃) | 192 | 593.9 | 4.16 | 103.6 | `0.27 – 0.52` |
| `Subst-Indole` (7-Me) | 96 | 566.9 | 3.63 | 103.6 | `0.26 – 0.49` |
| `Fluoro-Indole` (F / 6-CF₃) | 288 | 587.5 | 3.76 | 103.6 | `0.23 – 0.47` |

### Showcase 1 — Closest 6 Designs to RMC-6236 (`Sim = 0.83 – 0.90`)
Immediate fast-follower core/turn/cap hops (`MC_1633` N-CH₂CF₃ indole, `MC_1489` 7-azaindole, `MC_1477` oxetane cap, `MC_1451` nipecotic acid exact 18-ring β-AA swap, `MC_1448` N-Me-Ala, `MC_1442` pipecolic acid):

![Top 6 Closest Designs to RMC-6236](figures/closest_6.png)

### Showcase 2 — Most Novel & Structurally Diverse 6 Designs (`Sim = 0.23 – 0.27`)
Deep scaffold hops combining 4-/7-Br fluoro-indoles and 7-azaindoles with spiro-ACPC, β-alanine, and fluorinated prolines across 14–16 membered rings:

![Top 6 Most Novel Designs](figures/novel_6.png)

### Showcase 3 — Top 6 Oral Macrocyclic Peptide Sweet-Spot Designs
Compact, low-HBD (`HBD = 1–2`), high-permeability macrocycles (`MW 521–590 Da`, `cLogP 2.4–3.6`, `TPSA 105–118 Å²`)—notably including **`MC_0577`** (`6-Br-Indole-3-EtOH` CID 18942297 + piperazic acid), which hits an **exact 18-membered macrocycle at MW 535.7 Da**:

![Top 6 Oral Permeability Sweet-Spot Designs](figures/oral_sweetspot_6.png)

---

## 7. Practical Engineering Notes & Known SynthI Caveats

1. **RDKit Version Compatibility (2021.03 vs. 2025+)**:
   SynthI's core rules in `config/Setup.xml` (`R10`, `R12`, `R13`) expect RDKit 2021.03 dummy-atom SMILES (`*[V]c`), whereas RDKit 2025+ serializes aromatic dummy bonds as `[*][V][c]`. If running `src/SynthI.py` fragmentation under modern RDKit, normalize `[*][V][c] → *[V]c` and `[*][V][C] → *[V]C` prior to label lookup (or use the pinned environment in `SynthI_environment.yml`).
2. **Stereochemistry Preservation**:
   `UsefulFunctions.readMol()` invokes `RemoveStereochemistry()` during classification and fragmentation. For chiral peptide/macrocycle leads (where L/D stereochemistry governs Cyclophilin A binding and cis/trans amide pre-organization), re-enumerate or enforce stereocenters before 3D conformer generation (`ETKDGv3`) and docking/co-folding.
3. **Uncommon Heterocyclic Building Blocks**:
   Cyclic hydrazino-acids such as piperazic acid (`CID 2762538`) are not yet present in `config/SMARTSLibNew.json` and return `[]` in `BBClassifier()`. Add custom SMARTS entries to `config/SMARTSLibNew.json` and `config/BB_Marks.xml` when onboarding specialized internal monomer collections.
4. **Macrocycle 2D Depiction (`rdCoordGen` vs. Legacy `Compute2DCoords`)**:
   RDKit's legacy 2D coordinate generator (`SetPreferCoordGen(False)`) can crush or warp fused heterocycles (indole/thiazole) inside 14–18-membered macrocycles. [`scripts/analyze_chemical_space.py`](scripts/analyze_chemical_space.py) explicitly invokes Schrödinger's **CoordGen** engine (`rdCoordGen.AddCoords(mol, params)` with `params.minimizerPrecision = params.sketcherBestPrecision`, followed by `NormalizeDepiction`, `StraightenDepiction`, and `PrepareMolForDrawing`) to produce clean, unstrained macrocycle layouts.

---

## 8. Data Sources & Citations

- **SynthI**: Zabolotna Y., Volochnyuk D. M., Ryabukhin S. V., Gavrylenko K., Oksiuta O., Horvath D., Marcou G., Varnek A. *SynthI: Open-source tool for synthons-based library design* (Laboratoire de Chémoinformatique, Université de Strasbourg & IOC NAS Ukraine).
- **PubChem**: Reference RAS(ON) macrocycles (`CID 164726578`, `164726623`, `156336120`, `168201327`), unnatural amino acid building blocks, and 287 classified indole-replacement building blocks were retrieved via **PubChem PUG-REST** (Kim et al., *Nucleic Acids Research*).
- **RDKit**: Open-source cheminformatics toolkit (BSD 3-Clause License, Landrum et al.).
