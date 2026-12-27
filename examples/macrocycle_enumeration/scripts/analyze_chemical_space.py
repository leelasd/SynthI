#!/usr/bin/env python3
"""
Step 3: Chemical Space, Diversity, bRo5 Permeability Analysis & RDKit 2D Showcase Generation.

Reads the enumerated macrocycle CSV and PubChem clinical reference compounds, computes:
  - 2048-bit Morgan (r=2) fingerprint PCA & t-SNE embeddings (100% dataset featurized)
  - Internal pairwise diversity (1 - mean pairwise Tanimoto over 50,000 random pairs)
  - AbbVie/Kihlberg bRo5 oral macrocycle property space plots (MW vs cLogP, TPSA vs HBD)
  - Tanimoto similarity continuum & ring-size distribution histograms
  - RDKit 2D molecular structure grids for Closest, Most Novel, and Oral Sweet-Spot designs

Usage:
    python3 examples/macrocycle_enumeration/scripts/analyze_chemical_space.py
"""

import argparse
import csv
from pathlib import Path
import warnings

warnings.filterwarnings("ignore")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Descriptors, Draw, Lipinski, rdCoordGen, rdDepictor, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE

RDLogger.DisableLog("rdApp.*")

EXAMPLE_DIR = Path(__file__).resolve().parents[1]


def style_axis(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle="--", alpha=0.35, linewidth=0.7)


def compute_macrocycle_2d_coords(mol):
    """Generate unstrained 2D coordinates using Schrodinger CoordGen (high-precision macrocycle minimizer) with wedge/dash stereo."""
    has_macrocycle = any(len(r) >= 10 for r in mol.GetRingInfo().AtomRings())
    if has_macrocycle:
        params = rdCoordGen.CoordGenParams()
        params.minimizerPrecision = params.sketcherBestPrecision  # 3.0 = highest precision macrocycle layout
        rdCoordGen.AddCoords(mol, params)
        rdDepictor.NormalizeDepiction(mol, canonicalize=1)
        rdDepictor.StraightenDepiction(mol)
    else:
        rdDepictor.SetPreferCoordGen(True)
        rdDepictor.Compute2DCoords(mol)
        rdDepictor.NormalizeDepiction(mol, canonicalize=1)
        rdDepictor.StraightenDepiction(mol)
    rdMolDraw2D.PrepareMolForDrawing(mol, wedgeBonds=True)


def render_rdkit_grid_png(smiles_list, legends, out_path: Path, mols_per_row=3, sub_img_size=(480, 360)):
    mols = []
    for smi in smiles_list:
        m = Chem.MolFromSmiles(smi)
        compute_macrocycle_2d_coords(m)
        mols.append(m)
    opts = Draw.MolDrawOptions()
    opts.legendFontSize = 15
    opts.bondLineWidth = 2.0
    opts.padding = 0.08
    opts.fixedBondLength = 26
    img = Draw.MolsToGridImage(
        mols,
        molsPerRow=mols_per_row,
        subImgSize=sub_img_size,
        legends=legends,
        drawOptions=opts,
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    img.save(str(out_path))


def main():
    parser = argparse.ArgumentParser(
        description="Run chiral chemical space PCA/t-SNE, bRo5 profiling, and CoordGen RDKit showcase generation."
    )
    parser.add_argument(
        "--input_csv",
        type=Path,
        default=EXAMPLE_DIR / "data" / "enumerated_macrocycles_stereodefined.csv",
    )
    parser.add_argument(
        "--references",
        type=Path,
        default=EXAMPLE_DIR / "data" / "reference_macrocycles.csv",
    )
    parser.add_argument(
        "--peptides",
        type=Path,
        default=EXAMPLE_DIR / "data" / "pubchem_unnatural_peptides.smi",
    )
    parser.add_argument(
        "--figures_dir",
        type=Path,
        default=EXAMPLE_DIR / "figures",
    )
    args = parser.parse_args()
    args.figures_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.input_csv)
    refs = []
    with open(args.references, "r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            m = Chem.MolFromSmiles(row["isomeric_smiles"])
            refs.append(
                {
                    "name": row["name"],
                    "MW": Descriptors.MolWt(m),
                    "cLogP": Descriptors.MolLogP(m),
                    "TPSA": rdMolDescriptors.CalcTPSA(m),
                    "HBD": Lipinski.NumHDonors(m),
                    "mol": m,
                }
            )

    n = len(df)
    fps = []
    X_enum = np.zeros((n, 2048), dtype=np.float32)
    for i, smi in enumerate(df["smiles"]):
        m = Chem.MolFromSmiles(smi)
        fp = AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048, useChirality=True)
        fps.append(fp)
        arr = np.zeros((2048,), dtype=np.float32)
        DataStructs.ConvertToNumpyArray(fp, arr)
        X_enum[i] = arr

    X_refs = np.zeros((len(refs), 2048), dtype=np.float32)
    for i, r in enumerate(refs):
        fp = AllChem.GetMorganFingerprintAsBitVect(r["mol"], 2, nBits=2048, useChirality=True)
        arr = np.zeros((2048,), dtype=np.float32)
        DataStructs.ConvertToNumpyArray(fp, arr)
        X_refs[i] = arr

    rng = np.random.default_rng(42)
    i_idx = rng.integers(0, n, size=50000)
    j_idx = rng.integers(0, n, size=50000)
    mask = i_idx != j_idx
    pair_sims = [DataStructs.TanimotoSimilarity(fps[a], fps[b]) for a, b in zip(i_idx[mask], j_idx[mask])]
    internal_mean = float(np.mean(pair_sims))
    internal_div = 1.0 - internal_mean

    X_all = np.vstack([X_enum, X_refs])
    pca = PCA(n_components=50, random_state=42)
    X_pca50 = pca.fit_transform(X_all)
    var_pc1, var_pc2 = 100.0 * pca.explained_variance_ratio_[0], 100.0 * pca.explained_variance_ratio_[1]
    X_tsne = TSNE(n_components=2, perplexity=35, random_state=42, init="pca", learning_rate="auto").fit_transform(X_pca50)

    df["PC1"] = X_pca50[:n, 0]
    df["PC2"] = X_pca50[:n, 1]
    df["tSNE1"] = X_tsne[:n, 0]
    df["tSNE2"] = X_tsne[:n, 1]
    df.to_csv(args.input_csv, index=False)

    for idx, r in enumerate(refs):
        r["PC1"], r["PC2"] = float(X_pca50[n + idx, 0]), float(X_pca50[n + idx, 1])
        r["tSNE1"], r["tSNE2"] = float(X_tsne[n + idx, 0]), float(X_tsne[n + idx, 1])

    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11.5, "axes.titleweight": "bold"})
    ref_colors = ["#D62728", "#FF7F0E", "#9467BD", "#E377C2"]
    COL_A, COL_B = "#1F77B4", "#E67E22"

    sim_col = "ChiralSim_RMC6236" if "ChiralSim_RMC6236" in df.columns else "Sim_RMC6236"
    sim_label = "Chiral Tanimoto Similarity to RMC-6236 (Morgan r=2)" if sim_col == "ChiralSim_RMC6236" else "Tanimoto Similarity to RMC-6236 (Morgan r=2)"

    # Plot 1: PCA + t-SNE
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), layout="constrained")
    pca_off = {"RMC-6236": (8, 8), "RMC-7977": (8, -16), "RMC-6291": (-62, 10), "RMC-9805": (-68, -18)}
    tsne_off = {"RMC-6236": (8, 12), "RMC-7977": (-56, -18), "RMC-6291": (-66, 12), "RMC-9805": (8, -18)}

    ax = axes[0]
    sc = ax.scatter(df["PC1"], df["PC2"], c=df[sim_col], cmap="viridis", s=16, alpha=0.72, edgecolors="none", rasterized=True)
    fig.colorbar(sc, ax=ax, shrink=0.88, pad=0.02, label=sim_label)
    for rc, col in zip(refs, ref_colors):
        ax.scatter(rc["PC1"], rc["PC2"], marker="*", s=240, c=col, edgecolors="#111111", linewidths=0.9, zorder=10)
        ax.annotate(rc["name"], (rc["PC1"], rc["PC2"]), xytext=pca_off[rc["name"]], textcoords="offset points",
                    fontsize=8.5, fontweight="bold", arrowprops=dict(arrowstyle="-", color=col, lw=0.9),
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=col, alpha=0.92))
    ax.set_xlabel(f"PC1 ({var_pc1:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var_pc2:.1f}% variance)")
    ax.set_title(f"A. Chiral Morgan FP PCA (N = {n:,} Macrocycles)")
    style_axis(ax)

    ax = axes[1]
    ring_palette = {14: "#7F7F7F", 15: "#1F77B4", 16: "#2CA02C", 17: "#FF7F0E", 18: "#D62728"}
    for rv in sorted(df["MacroRing"].unique()):
        sub = df[df["MacroRing"] == rv]
        ax.scatter(sub["tSNE1"], sub["tSNE2"], s=16, alpha=0.72, color=ring_palette.get(rv, "#17BECF"),
                   edgecolors="none", label=f"{rv}-ring (n={len(sub)})", rasterized=True)
    for rc, col in zip(refs, ref_colors):
        ax.scatter(rc["tSNE1"], rc["tSNE2"], marker="*", s=240, c=col, edgecolors="#111111", linewidths=0.9, zorder=10)
        ax.annotate(rc["name"], (rc["tSNE1"], rc["tSNE2"]), xytext=tsne_off[rc["name"]], textcoords="offset points",
                    fontsize=8.5, fontweight="bold", arrowprops=dict(arrowstyle="-", color=col, lw=0.9),
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, alpha=0.92))
    ax.set_xlabel("t-SNE 1")
    ax.set_ylabel("t-SNE 2")
    ax.set_title("B. Chemical Space Islands by Macrocycle Ring Size")
    ax.legend(frameon=True, fontsize=8.5, loc="upper left", markerscale=1.4)
    style_axis(ax)
    fig.savefig(args.figures_dir / "chemspace_pca_tsne.png", dpi=220)
    plt.close(fig)

    # Plot 2: bRo5 Property Space
    track_a = df[df["track"].str.startswith("Track A")]
    track_b = df[df["track"].str.startswith("Track B")]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), layout="constrained")
    mw_off = {"RMC-6236": (8, 12), "RMC-7977": (8, -16), "RMC-6291": (8, -14), "RMC-9805": (-68, 12)}
    tpsa_off = {"RMC-6236": (-55, 14), "RMC-7977": (-20, -24), "RMC-9805": (-26, 16), "RMC-6291": (-56, -24)}

    ax = axes[0]
    ax.add_patch(plt.Rectangle((450, 2.0), 270, 3.5, fill=True, facecolor="#2CA02C", edgecolor="#2CA02C",
                               linestyle="--", linewidth=1.3, alpha=0.14, label="Oral Sweet Spot (MW<=720, cLogP 2-5.5)"))
    ax.scatter(track_a["MW"], track_a["cLogP"], s=18, alpha=0.55, color=COL_A, label=f"Track A: 3-Handle PubChem (n={len(track_a)})", edgecolors="none")
    ax.scatter(track_b["MW"], track_b["cLogP"], s=24, alpha=0.72, color=COL_B, label=f"Track B: Full Tri-Complex (n={len(track_b)})", edgecolors="none")
    for rc, col in zip(refs, ref_colors):
        ax.scatter(rc["MW"], rc["cLogP"], marker="*", s=240, c=col, edgecolors="#111111", linewidths=0.9, zorder=10)
        ax.annotate(rc["name"], (rc["MW"], rc["cLogP"]), xytext=mw_off[rc["name"]], textcoords="offset points",
                    fontsize=8.5, fontweight="bold", arrowprops=dict(arrowstyle="-", color=col, lw=0.9),
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, alpha=0.92))
    ax.axvline(1000, color="#666666", linestyle=":", linewidth=1.2, label="bRo5 MW <= 1000 Da")
    ax.set_xlabel("Molecular Weight (Da)")
    ax.set_ylabel("RDKit cLogP")
    ax.set_title("A. bRo5 Size-Lipophilicity Landscape")
    ax.legend(frameon=True, fontsize=8, loc="lower right")
    style_axis(ax)

    ax = axes[1]
    ax.add_patch(plt.Rectangle((70, 0.55), 70, 1.72, fill=True, facecolor="#2CA02C", edgecolor="#2CA02C",
                               linestyle="--", linewidth=1.3, alpha=0.14, label="High-Permeability Zone (HBD<=2, TPSA<=140)"))
    ax.scatter(track_a["TPSA"], track_a["HBD"] + rng.uniform(-0.16, 0.16, size=len(track_a)), s=16, alpha=0.52, color=COL_A, edgecolors="none", label="Track A: 3-Handle PubChem")
    ax.scatter(track_b["TPSA"], track_b["HBD"] + rng.uniform(-0.16, 0.16, size=len(track_b)), s=22, alpha=0.68, color=COL_B, edgecolors="none", label="Track B: Full Tri-Complex")
    for rc, col in zip(refs, ref_colors):
        ax.scatter(rc["TPSA"], rc["HBD"], marker="*", s=240, c=col, edgecolors="#111111", linewidths=0.9, zorder=10)
        ax.annotate(rc["name"], (rc["TPSA"], rc["HBD"]), xytext=tpsa_off[rc["name"]], textcoords="offset points",
                    fontsize=8.5, fontweight="bold", arrowprops=dict(arrowstyle="-", color=col, lw=0.9),
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, alpha=0.92))
    ax.set_ylim(0.5, 2.55)
    ax.set_yticks([1, 2])
    ax.set_xlabel("Topological Polar Surface Area - TPSA (A^2)")
    ax.set_ylabel("Hydrogen Bond Donors (HBD, jittered)")
    ax.set_title("B. Oral Macrocyclic Peptide Permeability Window")
    ax.legend(frameon=True, fontsize=8, loc="lower left")
    style_axis(ax)
    fig.savefig(args.figures_dir / "bro5_property_space.png", dpi=220)
    plt.close(fig)

    # Plot 3: Diversity & Ring-Size Distributions
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), layout="constrained")
    bins = np.linspace(0.20, 1.00, 33)
    axes[0].hist(track_a[sim_col], bins=bins, alpha=0.70, color=COL_A, label=f"Track A (med={track_a[sim_col].median():.2f})")
    axes[0].hist(track_b[sim_col], bins=bins, alpha=0.80, color=COL_B, label=f"Track B (med={track_b[sim_col].median():.2f})")
    axes[0].axvline(internal_mean, color="#D62728", linestyle="--", linewidth=1.4, label=f"Mean Pairwise Internal Sim = {internal_mean:.2f}")
    axes[0].set_xlabel(sim_label)
    axes[0].set_ylabel("Number of Enumerated Macrocycles")
    axes[0].set_title("A. Chemical Similarity & Diversity Continuum")
    axes[0].legend(frameon=True, fontsize=8.5)
    style_axis(axes[0])

    ring_counts = df.groupby(["MacroRing", "track"]).size().unstack(fill_value=0)
    ring_counts.plot(kind="bar", stacked=True, ax=axes[1], color=[COL_A, COL_B], width=0.65)
    axes[1].set_xlabel("Macrocycle Ring Size (atoms)")
    axes[1].set_ylabel("Number of Enumerated Macrocycles")
    axes[1].set_title("B. Ring-Size Expansion & Contraction Across Library")
    axes[1].tick_params(axis="x", rotation=0)
    axes[1].legend(title="", frameon=True, fontsize=8.5)
    style_axis(axes[1])
    fig.savefig(args.figures_dir / "diversity_distributions.png", dpi=220)
    plt.close(fig)

    # Render RDKit 2D PNG showcases (Closest, Most Novel, Oral Sweet Spot, PubChem UAAs)
    def pick_diverse(sub_df, k=6, by_key=("core_family", "peptide"), distinct_both=False):
        picks, seen_a, seen_b = [], set(), set()
        for _, row in sub_df.iterrows():
            a, b = row[by_key[0]], row[by_key[1]]
            if distinct_both:
                if a in seen_a or b in seen_b:
                    continue
                seen_a.add(a)
                seen_b.add(b)
            else:
                if (a, b) in seen_a:
                    continue
                seen_a.add((a, b))
            picks.append(row)
            if len(picks) == k:
                break
        if len(picks) < k and distinct_both:
            picked_ids = {r["id"] for r in picks}
            for _, row in sub_df.iterrows():
                if row["id"] in picked_ids or row[by_key[1]] in seen_b:
                    continue
                seen_b.add(row[by_key[1]])
                picked_ids.add(row["id"])
                picks.append(row)
                if len(picks) == k:
                    break
        return picks

    closest = pick_diverse(df[~df["is_exact_RMC6236"]].sort_values(sim_col, ascending=False), 6, distinct_both=False)
    novel = pick_diverse(df.nsmallest(max(120, int(0.15 * n)), sim_col).sort_values(sim_col), 6, distinct_both=True)
    oral = pick_diverse(df[df["Oral_SweetSpot"]].sort_values(sim_col, ascending=False), 6, distinct_both=True)

    render_rdkit_grid_png(
        [r["smiles"] for r in closest],
        [f"{r['id']} | Sim={r[sim_col]:.2f} | {r['MacroRing']}-ring | MW {r['MW']:.0f}" for r in closest],
        args.figures_dir / "closest_6.png",
    )
    render_rdkit_grid_png(
        [r["smiles"] for r in novel],
        [f"{r['id']} | Sim={r[sim_col]:.2f} | {r['MacroRing']}-ring | MW {r['MW']:.0f}" for r in novel],
        args.figures_dir / "novel_6.png",
    )
    render_rdkit_grid_png(
        [r["smiles"] for r in oral],
        [f"{r['id']} | {r['MacroRing']}-ring | MW {r['MW']:.0f} | cLogP {r['cLogP']:.1f} | HBD {r['HBD']}" for r in oral],
        args.figures_dir / "oral_sweetspot_6.png",
    )

    # Render PubChem unnatural peptides grid
    uaa_smiles, uaa_legends = [], []
    with open(args.peptides, "r", encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) >= 4 and parts[3] not in ("L-homoproline", "hexahydropyridazine-3-carboxylic acid"):
                uaa_smiles.append(parts[0])
                uaa_legends.append(f"{parts[3]} ({parts[2]})")
    render_rdkit_grid_png(uaa_smiles, uaa_legends, args.figures_dir / "pubchem_uaas_grid.png", mols_per_row=4, sub_img_size=(300, 220))

    print(
        f"Analysis complete: N={n}, Internal Diversity (1-T)={internal_div:.3f}, "
        f"PC1={var_pc1:.1f}%, PC2={var_pc2:.1f}% -> figures saved to {args.figures_dir}"
    )


if __name__ == "__main__":
    main()
