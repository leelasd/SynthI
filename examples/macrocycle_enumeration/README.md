# Stereodefined Macrocycle Core Enumeration & Chemical Space Analysis Workflow

A reproducible, **100% stereodefined and 3D docking-ready SynthI + RDKit + PubChem** workflow for retrosynthetic decomposition, endocyclic core replacement, chiral unnatural-peptide turn hopping, and chemical space diversity profiling of macrocyclic drugs—demonstrated on Revolution Medicines' published **RAS(ON) tri-complex macrocyclic inhibitors** (**RMC-6236 / daraxonrasib**, **RMC-7977**, **RMC-6291 / elironrasib**, and **RMC-9805 / zoldonrasib**).

---

## Table of Contents
1. [Motivation & Overview](#1-motivation--overview)
2. [How SynthI Handles Macrocycles & Stereochemistry](#2-how-synthi-handles-macrocycles--stereochemistry)
3. [Directory Structure](#3-directory-structure)
4. [Quick Start (Reproducible Pipeline)](#4-quick-start-reproducible-pipeline)
5. [Step-by-Step Workflow Details](#5-step-by-step-workflow-details)
   - [Step 1: Native BB Classification, Synthonization & Indole Core Search](#step-1-native-bb-classification-synthonization--indole-core-search)
   - [Step 2: Stereochemistry-Preserving Orthogonal Macrocycle Enumeration (2,028 Designs)](#step-2-stereochemistry-preserving-orthogonal-macrocycle-enumeration-2028-designs)
   - [Step 3: Chiral Chemical Space, bRo5 Permeability & Diversity Analysis](#step-3-chiral-chemical-space-bro5-permeability--diversity-analysis)
6. [Key Scientific Findings & Showcase Designs](#6-key-scientific-findings--showcase-designs)
7. [Practical Engineering Notes, Stereochemistry & Docking Readiness](#7-practical-engineering-notes-stereochemistry--docking-readiness)
8. [Data Sources & Citations](#8-data-sources--citations)

---

## 1. Motivation & Overview

Macrocyclic peptides and peptidomimetics (such as the sanglifehrin-inspired 18-membered RAS(ON) tri-complex glues) offer unique binding geometry for flat protein–protein interfaces while maintaining beyond-Rule-of-5 (bRo5) oral bioavailability through conformational pre-organization and shielded hydrogen-bond donors.

Standard automated analogue generators typically restrict enumeration to **exocyclic side chains** (caps and solubilizing handles) while keeping the macrocycle core static—and stock `SynthI` strips stereochemistry during `UsefulFunctions.readMol()`, which produces flat SMILES that would assign random, wrong diastereomers if passed directly to 3D conformer generation or docking.

This workflow resolves both limitations using **SynthI's native synthon language and dummy-atom coupling framework** while enforcing **strict end-to-end tetrahedral stereochemical integrity**:

- **Heterobicyclic aromatic cores** (indoles, 7-azaindoles, fluoro/CF₃-indoles, exit-vector regioisomers, and `+1 CH₂` homologs discovered natively from **PubChem** via `searchForSynthonAnalogues()`, with racemic secondary alcohols explicitly resolved into discrete `(R)`/`(S)` diastereomers).
- **Chiral unnatural peptide turn elements** (13 stereodefined **PubChem** α-, β-, cyclic, fluorinated, spiro, and N-methylated amino acids—including `(3S)`-piperazic acid and both `(3R)`- and `(3S)`-nipecotic acid enantiomers—classified and synthonized natively by `SynthI_BBs`).
- **Stereodefined exocyclic amide caps & N1-alkylators** (`(1S,2S)`-2-methylcyclopropyl, *exo*-3-oxabicyclo[3.1.0]hexane, `(S)`-2,2-difluorocyclopropyl, oxetane-3-carbonyl; `N-Et` vs `N-CH₂CF₃`).

Across the full combinatorial matrix, the pipeline assembles and cyclizes **2,028 / 2,028 unique, 100% stereodefined macrocycles (0 reaction failures, 0 unassigned tetrahedral stereocenters)**, recovers **exact clinical RMC-6236 (daraxonrasib) by full stereochemical InChIKey (`FVICRBSEYSHKFY-JYQNNKODSA-N`)**, passes **6 / 6 3D `ETKDGv3` + `MMFF94s` stereochemical retention checks**, spans **five ring sizes (14- to 18-membered)**, achieves high chiral scaffold diversity (**`1 − mean pairwise Tanimoto = 0.571`**), and places **83.7% (1,697 / 2,028)** in a compact oral macrocyclic peptide permeability sweet spot (`MW ≤ 720`, `cLogP 2.0–5.5`, `HBD ≤ 2`, `TPSA ≤ 140 Å²`).

---

## 2. How SynthI Handles Macrocycles & Stereochemistry

### 2.1 Retrosynthetic Ring-Opening (`SetupForMacrocycles.xml`)
When [`fragmentation.__firstMolCut`](../../src/SynthI.py) encounters any ring containing **> 11 atoms** (all four Revolution Medicines reference compounds contain an **18-membered ring**), it automatically switches Stage 1 from acyclic rules (`config/Setup.xml`) to macrocycle ring-opening rules (`config/SetupForMacrocycles.xml`). On **RMC-6236**, Stage 1 immediately identifies:
- **`MR1.2_0` (Macrolactamization / N-acylation of piperazic acid)**
- **`MR2.1_0` (Macrolactonization at the neopentyl ester)**
- **`MR6.2_0` (Chan-Evans-Lam C–N coupling)**

Subsequent stages hand off cleanly to standard `R1–R13` rules, decomposing RMC-6236 into **213 synthetic pathways / 134 synthons** and RMC-7977 into **248 pathways / 156 synthons** (sharing **44 identical core synthons**).

### 2.2 Opt-In Stereochemistry Preservation in Core SynthI (`src/`)
Stock SynthI calls `RemoveStereochemistry()` inside [`UsefulFunctions.readMol()`](../../src/UsefulFunctions.py) and [`SynthI.fragmentMolecule()`](../../src/SynthI.py) for flat synthon library matching. To support stereodefined medicinal chemistry workflows without breaking legacy CLI scripts, both entry points now accept backward-compatible opt-in flags:
- `UsefulFunctions.readMol(smiles, removeStereo=False)` — preserves all `@`/`@@` tetrahedral stereocenters (default remains `removeStereo=True`).
- `SynthI.fragmentMolecule(smiles, SynthIfragmentor, preserveStereo=True)` — skips `RemoveStereochemistry()` before retrosynthetic cutting (default remains `preserveStereo=False`).

### 2.3 Why Stock `analoguesLibraryGeneration()` Skips Macrocycle Closure — And the Orthogonal Fix
In stock [`src/SynthI.py`](../../src/SynthI.py), `analoguesLibraryGeneration()` skips `MR*` pathways (`if "MR" in comb.name: continue`) for two technical reasons:
1. **Unimolecular vs. Bimolecular SMARTS Grouping**: `config/SetupForMacrocycles.xml` places parentheses on the product side (`[C:1][#23].[N:2][#74]>>([C:1]-[N:2])`), which RDKit interprets as an *intermolecular* 2-molecule reaction rather than an *intramolecular* ring closure. Placing parentheses on the **reactant** side (`([C:1][#23].[N:2][#74])>>[C:1]-[N:2]`) enables unimolecular ring closure via `RunReactants((seco_mol,))`.
2. **Chemoselective Ordering (Preventing Oligomerization)**: Mixing two bifunctional synthons that both carry `[V]` (`:10`) and `[W]` (`:20`) leads to head-to-tail polymerization. Ordering the couplings orthogonally eliminates self-reaction while RDKit `ReactionFromSmarts` propagates every `@`/`@@` stereocenter intact:

| Phase | Reaction | SynthI Dummy Atoms | Chemoselectivity & Stereo Guarantee |
| :--- | :--- | :--- | :--- |
| **Phase 1a** | Intermolecular Suzuki (`R12.1`) | Core `[c:1][#23]` (`V`) + `(S)`-Thiazole-AA `[c:2][#108]` (`Hs`) | Free `-OH`, `-COOH`, and all chiral centers remain untouched |
| **Phase 1b** | Intermolecular Esterification (`R2.1`) | Biaryl `C-O[#74]` (`W`) + Chiral UAA `C(=O)[#23]` (`V`) | Builds the stereodefined linear seco-ester precursor cleanly |
| **Phase 2** | **Unimolecular Macrolactamization** | `([#6;$([#6](=[#8])[#6]):1][#23:3].[#7;A;+0:2][#74:4])>>[#6:1]-[#7:2]` | 1-argument `RunReactants((seco_vw,))` closes the ring with `isomericSmiles=True` |
| **Phase 3** | **Unassigned Stereo Expansion & Audit** | `EnumerateStereoisomers(onlyUnassigned=True, unique=True)` | Resolves racemic secondary-alcohol cores into discrete `(R)`/`(S)` isomers; asserts **0 unassigned centers** |

---

## 3. Directory Structure

```text
examples/macrocycle_enumeration/
├── README.md                                       # This workflow documentation
├── data/
│   ├── reference_macrocycles.csv                   # PubChem CIDs, Isomeric SMILES & InChIKeys (RMC-6236/7977/6291/9805)
│   ├── pubchem_unnatural_peptides.smi              # 13 stereodefined chiral/achiral PubChem unnatural amino acid BBs
│   ├── pubchem_indole_replacements.smi             # 287 SynthI-classified PubChem indole-replacement BBs
│   ├── pubchem_indole_Synthmode.smi                # Pre-indexed SynthI library (1,592 unique synthons)
│   └── enumerated_macrocycles_stereodefined.csv    # All 2,028 stereodefined macrocycles + InChIKeys + CIP + PCA/t-SNE
├── scripts/
│   ├── synthonize_and_search_cores.py              # Step 1: Native SynthI classification, synthonization & core search
│   ├── enumerate_macrocycles.py                    # Step 2: Stereodefined orthogonal assembly, closure & 3D validation
│   └── analyze_chemical_space.py                   # Step 3: Chiral Morgan PCA/t-SNE, bRo5 profiling & CoordGen 2D grids
└── figures/
    ├── pubchem_uaas_grid.png                       # RDKit CoordGen grid of the 13 stereodefined PubChem peptide BBs
    ├── chemspace_pca_tsne.png                      # Chiral Morgan r=2 PCA & t-SNE chemical space map (N=2,028)
    ├── bro5_property_space.png                     # bRo5 MW vs cLogP & TPSA vs HBD permeability space
    ├── diversity_distributions.png                 # Chiral Tanimoto similarity continuum & ring-size histogram
    ├── closest_6.png                               # RDKit CoordGen 2D structures: Top 6 closest to RMC-6236
    ├── novel_6.png                                 # RDKit CoordGen 2D structures: Top 6 most novel / diverse designs
    └── oral_sweetspot_6.png                        # RDKit CoordGen 2D structures: Top 6 oral sweet-spot designs
```

---

## 4. Quick Start (Reproducible Pipeline)

Run all three steps from the repository root using [`uv`](https://docs.astral.sh/uv/) (or any Python environment with `rdkit`, `pandas`, `numpy`, `scikit-learn`, and `matplotlib`):

```bash
# Step 1: Classify & synthonize PubChem unnatural peptides + 287 indole replacements,
#         then run native SynthI searchForSynthonAnalogues() on 4 indole core topologies
uv run --with rdkit python3 examples/macrocycle_enumeration/scripts/synthonize_and_search_cores.py

# Step 2: Enumerate all 2,028 stereodefined macrocycles (0 failures, 0 unassigned centers,
#         exact full-InChIKey RMC-6236 recovery, + 3D ETKDGv3/MMFF94s stereo validation)
uv run --with rdkit --with pandas \
    python3 examples/macrocycle_enumeration/scripts/enumerate_macrocycles.py --validate_3d

# Step 3: Run chiral chemical space PCA/t-SNE, internal diversity, bRo5 profiling & CoordGen 2D grids
uv run --with rdkit --with pandas --with numpy --with scikit-learn --with matplotlib \
    python3 examples/macrocycle_enumeration/scripts/analyze_chemical_space.py
```

All scripts accept CLI flags (`--help`) to point at your own vendor building-block `.smi` catalogs, custom reference CSVs, or custom output paths.

---

## 5. Step-by-Step Workflow Details

### Step 1: Native BB Classification, Synthonization & Indole Core Search

[`scripts/synthonize_and_search_cores.py`](scripts/synthonize_and_search_cores.py) demonstrates why you do **not** need to hand-pick bioisosteres. Instead, you feed raw PubChem/vendor SMILES directly into SynthI's native stack:

1. **Chiral PubChem Unnatural Peptide Building Blocks (`data/pubchem_unnatural_peptides.smi`)**:
   12 of 13 stereodefined unnatural amino acids auto-classify (`Aminoacids_AlphaAmino_Acid` or `Aminoacids_BetaAmino_Acid`) and synthonize directly into bifunctional `[CH:10]=O / [NH:20]` synthons (including enantiopure `(3S)`-morpholine-3-carboxylic acid `CID 1501894`, `(3R)`-nipecotic acid `CID 1796510`, and `(3S)`-nipecotic acid `CID 6575389`), while `(3S)`-hexahydropyridazine-3-carboxylic acid (`CID 1712209`, L-piperazic acid) uses a dedicated β-hydrazide tagging SMARTS:

   ![Chiral PubChem Unnatural Peptide Building Blocks](figures/pubchem_uaas_grid.png)

   > **Conformational Ring-Size Takeaway**: In RMC-6236, `(3S)`-piperazic acid is acylated at its β-hydrazide nitrogen (a **4-atom `C(=O)–CH–NH–N` backbone span**), producing an 18-membered macrocycle. Standard cyclic α-amino acids (L-pipecolic acid, `(2S)`-4,4-difluoroproline, L-azetidine-2-COOH, `(3S)`-morpholine-3-COOH, Aib, ACPC) span **3 atoms (`C(=O)–CH–N`)** and contract the ring by 1 atom, whereas **both `(3R)`- and `(3S)`-nipecotic acid** (`CID 1796510` / `CID 6575389`) span **4 atoms (`C(=O)–CH–CH₂–N`)**—preserving the exact 18-membered ring size while replacing the hydrazide `N–N` bond and letting you test both epimers directly in 3D docking.

2. **PubChem Indole-Replacement Building Blocks (`data/pubchem_indole_replacements.smi`)**:
   Running 287 classified PubChem heterobicycles through `SynthI_BBs` generates **1,592 unique indexed synthons** (`data/pubchem_indole_Synthmode.smi`). Querying `searchForSynthonAnalogues(synth_lib, simTh=0.30)` automatically retrieves **126 synthetically compatible drop-in replacements** across four core topologies—including **7-azaindoles** (`CID 10307932`, `CID 24729605`), **benzimidazoles** (`CID 71651963`), **4-/6-/7-Br exit-vector regioisomers**, **fluorinated/CF₃ indoles**, and **`+1 CH₂` linker homologs** (`5-bromo-1H-indole-3-ethanol`, `CID 122956`).

   Because `searchForSynthonAnalogues()` enforces exact mark and marked-atom valence equality (`self.marks == cand.marks`), any query requiring `[nH:20]` (for `R5.1` N-alkylation) automatically filters out O/S heterobicycles lacking an NH handle—preventing synthetically dead proposals.

---

### Step 2: Stereochemistry-Preserving Orthogonal Macrocycle Enumeration (2,028 Designs)

[`scripts/enumerate_macrocycles.py`](scripts/enumerate_macrocycles.py) stitches two complementary tracks in one unified, **100% stereodefined** chemical space:

- **Track A — Pure 3-Handle PubChem Cores (1,768 stereodefined macrocycles)**:
  15 real 3-handle PubChem cores (13 achiral + 2 racemic α-Me/α-CF₃ secondary alcohols `CID 18965686` and `CID 15687722` explicitly resolved into discrete `(R)`/`(S)` diastereomers → 17 stereochemically distinct core templates) × 2 N1-alkylators (`N-Et`, `N-CH₂CF₃`) × 13 chiral/achiral PubChem unnatural peptide turns × 4 stereodefined exocyclic caps (`17 × 2 × 13 × 4 = 1,768`). Requires **zero C2-H activation**.
- **Track B — Full Tri-Complex Cores (260 stereodefined macrocycles)**:
  5 C2-`(S)`-1-methoxyethyl-pyridine-piperazine cores (N-Et-indole, N-Et-7-azaindole, benzofuran, benzothiophene, N-CH₂CF₃-indole) × 13 chiral/achiral PubChem unnatural peptide turns × 4 stereodefined caps (`5 × 13 × 4 = 260`). Anchors **exact clinical RMC-6236 (`MC_1769`, `FVICRBSEYSHKFY-JYQNNKODSA-N`, all 5 chiral centers `(S)`, `ChiralSim = 1.000`)** inside the enumerated library.

Running with `--validate_3d` embeds 6 representative macrocycles across 14- to 18-membered rings (including clinical `MC_1769` and the `(3R)`/`(3S)` nipecotic acid diastereomeric pair `MC_1779` / `MC_1780`) via `AllChem.ETKDGv3(useMacrocycleTorsions=True)` + `MMFF94s` and verifies **6 / 6 exact 3D-to-2D InChIKey stereochemical retention** using `Chem.AssignStereochemistryFrom3D()`.

---

### Step 3: Chiral Chemical Space, bRo5 Permeability & Diversity Analysis

[`scripts/analyze_chemical_space.py`](scripts/analyze_chemical_space.py) featurizes **100% of all 2,028 stereodefined macrocycles** plus the four Revolution Medicines reference landmarks (`data/reference_macrocycles.csv`, isomeric SMILES) with 2048-bit **chiral Morgan (`r=2`, `useChirality=True`)** fingerprints and RDKit physicochemical descriptors.

#### Chiral Chemical Space Topology (PCA & t-SNE)
![Chiral PCA and t-SNE Chemical Space](figures/chemspace_pca_tsne.png)

#### Oral Macrocycle bRo5 Permeability Space
![bRo5 Property Space](figures/bro5_property_space.png)

#### Chiral Tanimoto Similarity Continuum & Ring-Size Distribution
![Diversity and Ring-Size Distributions](figures/diversity_distributions.png)

---

## 6. Key Scientific Findings & Showcase Designs

### Quantitative Library Summary

| Metric | Value | Notes |
| :--- | :--- | :--- |
| **Total Stereodefined Macrocycles** | **2,028** (0 failures) | 1,768 Track A + 260 Track B |
| **Unassigned Tetrahedral Stereocenters** | **0 / 2,028 (0.0%)** | Defined centers per molecule: `1` (78), `2` (377), `3` (507), `4` (507), `5` (429), `6` (130) |
| **Exact Clinical RMC-6236 Recovery** | **Yes (`MC_1769`)** | Full InChIKey match `FVICRBSEYSHKFY-JYQNNKODSA-N` (all 5 centers `(S)`, `ChiralSim = 1.000`) |
| **3D `ETKDGv3` + `MMFF94s` Stereo Check** | **6 / 6 Passed (100%)** | `AssignStereochemistryFrom3D()` InChIKey matches 2D input across 14–18-membered rings |
| **Chiral Tanimoto to RMC-6236 (`r=2`)** | **0.220 → 1.000** | Median = `0.324` (Track A: `0.315`, Track B: `0.630`) |
| **Internal Pairwise Diversity (`1 − T`)** | **0.571** | Mean pairwise chiral Tanimoto = `0.429` (50,000 random pairs; PC1 = `14.1%`, PC2 = `9.4%`) |
| **Macrocycle Ring-Size Spectrum** | **14 – 18 atoms** | 14 (216), 15 (888), 16 (496), 17 (316), 18 (112) |
| **AbbVie/Kihlberg bRo5 Pass Rate** | **2,028 / 2,028 (100.0%)** | `MW ≤ 1000, cLogP −2..10, HBD ≤ 5, HBA ≤ 15, TPSA ≤ 250, RotB ≤ 20` |
| **Oral Peptide Sweet Spot** | **1,697 / 2,028 (83.7%)** | `MW ≤ 720, cLogP 2.0–5.5, HBD ≤ 2, TPSA ≤ 140 Å²` |

### Core-Family Comparison

| Core Family | Count | Mean MW (Da) | Mean cLogP | Mean TPSA (Å²) | Chiral Tanimoto vs RMC-6236 (Min–Max) |
| :--- | ---: | ---: | ---: | ---: | :---: |
| `TriComplex-Indole` | 52 | 815.9 | 5.66 | 131.8 | `0.66 – 1.00` |
| `TriComplex-TFE-Indole` | 52 | 869.9 | 6.21 | 131.8 | `0.59 – 0.90` |
| `TriComplex-7-Azaindole` | 52 | 816.9 | 5.06 | 144.7 | `0.57 – 0.88` |
| `TriComplex-Benzothiophene` | 52 | 804.9 | 5.90 | 126.8 | `0.52 – 0.81` |
| `TriComplex-Benzofuran` | 52 | 788.8 | 5.44 | 140.0 | `0.51 – 0.80` |
| `Indole-MeOH` (Track A) | 104 | 553.5 | 3.35 | 103.2 | `0.29 – 0.56` |
| `Indole-EtOH` (Track A) | 312 | 567.5 | 3.39 | 103.2 | `0.24 – 0.55` |
| `Indole-Regio` (4/6/7-Br) | 312 | 553.4 | 3.35 | 103.2 | `0.23 – 0.54` |
| `Indole-αSubst` (α-Me/α-CF₃, resolved `(R)`/`(S)`) | 416 | 594.5 | 4.18 | 103.2 | `0.27 – 0.53` |
| `7-Azaindole` (Track A) | 208 | 554.4 | 2.74 | 116.1 | `0.23 – 0.53` |
| `Subst-Indole` (7-Me) | 104 | 567.5 | 3.65 | 103.2 | `0.25 – 0.50` |
| `Fluoro-Indole` (F / 6-CF₃) | 312 | 588.1 | 3.78 | 103.2 | `0.22 – 0.47` |

### Showcase 1 — Closest 6 Designs to RMC-6236 (`ChiralSim = 0.83 – 0.90`)
Immediate stereodefined fast-follower core/turn/cap hops—including the resolved `(3R)` vs `(3S)` nipecotic acid 18-membered diastereomeric pair (`MC_1779` `YCSVOOWXXHXRDW-BXWQMTJMSA-N` vs `MC_1780` `YCSVOOWXXHXRDW-CJLBQOKLSA-N`), `MC_1977` (N-CH₂CF₃ indole), `MC_1808` (oxetane cap), `MC_1821` (7-azaindole), and `MC_1776` (N-Me-L-Ala):

![Top 6 Closest Designs to RMC-6236](figures/closest_6.png)

### Showcase 2 — Most Novel & Structurally Diverse 6 Designs (`ChiralSim = 0.22 – 0.26`)
Deep scaffold hops combining 4-/7-Br fluoro-indoles and 7-azaindoles with spiro-ACPC, β-alanine, L-tert-leucine, L-cyclohexylglycine, Aib, and `(3S)`-morpholine-3-COOH paired with the *exo*-oxabicyclo cap across 14–16 membered rings:

![Top 6 Most Novel Designs](figures/novel_6.png)

### Showcase 3 — Top 6 Oral Macrocyclic Peptide Sweet-Spot Designs
Compact, low-HBD (`HBD = 1–2`), high-permeability stereodefined macrocycles (`MW 494–535 Da`, `cLogP 2.5–4.3`, `TPSA 93.5–106.4 Å²`)—including **`MC_0001`** (`(3S)`-piperazic acid 16-ring), **`MC_0116`** (`5-Br-Indole-3-EtOH` + `(3S)`-nipecotic acid 17-ring, `HBD = 1`), and **`MC_0749`** (resolved α-Me diastereomer + `(3R)`-nipecotic acid):

![Top 6 Oral Permeability Sweet-Spot Designs](figures/oral_sweetspot_6.png)

---

## 7. Practical Engineering Notes, Stereochemistry & Docking Readiness

1. **Stereochemistry Preservation & 3D Docking Readiness**:
   - **Tetrahedral stereocenters (`@`/`@@`)**: Guaranteed 100% assigned across all 2,028 products (`unassigned_stereocenters == 0`). Every row in `data/enumerated_macrocycles_stereodefined.csv` includes canonical Isomeric SMILES, full stereochemical `inchikey`, and modern CIP assignments (`chiral_centers`), so downstream 3D embedding (`ETKDGv3` with `useMacrocycleTorsions=True`), docking (`Vina`/`smina`/Glide), or co-folding (Boltz-2 / AlphaFold 3) never invents random diastereomers.
   - **Axial chirality / Atropisomerism (Important for Track B Tri-Complex Docking)**: The sterically hindered C2 indole–pyridine biaryl axis in RMC-6236 and Track B tri-complex analogues exhibits atropisomerism (*R*a/*S*a axial chirality), which is not represented as tetrahedral `@`/`@@` in 2D SMILES. When generating 3D conformer ensembles for Track B compounds, sample both biaryl dihedral basins (or restrain the indole–pyridine torsion to match the bioactive co-crystal pose in Cyclophilin A / KRAS) before scoring.
2. **RDKit Version Compatibility (2021.03 vs. 2025+)**:
   SynthI's core rules in `config/Setup.xml` (`R10`, `R12`, `R13`) expect RDKit 2021.03 dummy-atom SMILES (`*[V]c`), whereas RDKit 2025+ serializes aromatic dummy bonds as `[*][V][c]`. If running `src/SynthI.py` fragmentation under modern RDKit, normalize `[*][V][c] → *[V]c` and `[*][V][C] → *[V]C` prior to label lookup (or use the pinned environment in `SynthI_environment.yml`).
3. **Uncommon Heterocyclic Building Blocks**:
   Cyclic hydrazino-acids such as `(3S)`-piperazic acid (`CID 1712209`) are not yet present in `config/SMARTSLibNew.json` and return `[]` in `BBClassifier()`. Add custom SMARTS entries to `config/SMARTSLibNew.json` and `config/BB_Marks.xml` when onboarding specialized internal monomer collections.
4. **Macrocycle 2D Depiction (`rdCoordGen` + `wedgeBonds=True`)**:
   RDKit's legacy 2D coordinate generator (`SetPreferCoordGen(False)`) can crush or warp fused heterocycles (indole/thiazole) inside 14–18-membered macrocycles. [`scripts/analyze_chemical_space.py`](scripts/analyze_chemical_space.py) explicitly invokes Schrödinger's **CoordGen** engine (`rdCoordGen.AddCoords(mol, params)` with `params.minimizerPrecision = params.sketcherBestPrecision`, followed by `NormalizeDepiction`, `StraightenDepiction`, and `PrepareMolForDrawing(mol, wedgeBonds=True)`) to produce unstrained macrocycle layouts with crisp wedge/dash stereobonds.

---

## 8. Data Sources & Citations

- **SynthI**: Zabolotna Y., Volochnyuk D. M., Ryabukhin S. V., Gavrylenko K., Oksiuta O., Horvath D., Marcou G., Varnek A. *SynthI: Open-source tool for synthons-based library design* (Laboratoire de Chémoinformatique, Université de Strasbourg & IOC NAS Ukraine).
- **PubChem**: Reference RAS(ON) macrocycles (`CID 164726578`, `164726623`, `156336120`, `168201327`), stereodefined unnatural amino acid building blocks (`CID 1712209`, `439227`, `16486`, `1501894`, `15216102`, `6119`, `535`, `164608`, `5288725`, `736848`, `1796510`, `6575389`, `239`), chiral cap acids (`CID 6995699`, `7171884`), and 287 classified indole-replacement building blocks were retrieved via **PubChem PUG-REST** (Kim et al., *Nucleic Acids Research*).
- **RDKit**: Open-source cheminformatics toolkit (BSD 3-Clause License, Landrum et al.).
