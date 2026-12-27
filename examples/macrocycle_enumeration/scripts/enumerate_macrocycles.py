#!/usr/bin/env python3
"""
Step 2: Stereochemistry-Preserving Orthogonal Macrocycle Core Enumeration (Docking-Ready).

Preserves 100% of tetrahedral stereocenters (@/@@) across all 3 orthogonal assembly steps:
    Phase 1a (Intermolecular Suzuki R12.1):      Core-[V] + (S)-Thiazole-AA-[Hs] -> Biaryl
    Phase 1b (Intermolecular Ester R2.1):        Biaryl-O[W] + Chiral-UAA-C(=O)[V] -> Linear Seco-Precursor
    Phase 2  (Unimolecular Macrolactamization):  ([C(=O):1][#23].[N:2][#74]) >> [C:1]-[N:2]

Key Stereochemical Guarantees:
  1. Never strips stereochemistry (no RemoveStereochemistry calls; always outputs IsomericSMILES).
  2. Uses stereodefined PubChem chiral building blocks (L-amino acids, (3S)-piperazic acid,
     (3R)- and (3S)-nipecotic acid, (1S,2S)-2-Me-cPr cap, (S)-2,2-diF-cPr cap, exo-oxabicyclo cap).
  3. Explicitly expands any genuinely unassigned stereocenters (e.g. racemic secondary-alcohol
     indole cores) via EnumerateStereoisomers(onlyUnassigned=True) into discrete (R)/(S) diastereomers.
  4. Asserts 0 unassigned tetrahedral stereocenters across 100% of enumerated macrocycles AND
     verifies exact full-InChIKey stereochemical recovery of clinical RMC-6236
     (FVICRBSEYSHKFY-JYQNNKODSA-N).
  5. Optional --validate_3d runs ETKDGv3 (useMacrocycleTorsions=True) + MMFF94s 3D conformer
     embedding and verifies stereochemical retention via AssignStereochemistryFrom3D.

Usage:
    python3 examples/macrocycle_enumeration/scripts/enumerate_macrocycles.py --validate_3d
"""

import argparse
import csv
from pathlib import Path

import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import (
    AllChem,
    Descriptors,
    Lipinski,
    inchi,
    rdChemReactions as Reactions,
    rdMolDescriptors,
)
try:
    from rdkit.Chem.rdEnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
except ImportError:
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

RDLogger.DisableLog("rdApp.*")

EXAMPLE_DIR = Path(__file__).resolve().parents[1]


def clean_mol_stereo(mol):
    """Canonical ISOMERIC SMILES round-trip preserving all @/@@ tetrahedral stereocenters."""
    smi = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    out = Chem.MolFromSmiles(smi)
    if out is not None:
        Chem.SanitizeMol(out)
        Chem.AssignStereochemistry(out, cleanIt=True, force=True)
    return out


def audit_stereocenters(mol):
    """Return (cip_summary_str, n_defined, n_unassigned) using modern CIP rules."""
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    n_unassigned = sum(1 for _, cip in centers if cip == "?")
    n_defined = len(centers) - n_unassigned
    cip_str = ",".join(f"{idx}:{cip}" for idx, cip in centers)
    return cip_str, n_defined, n_unassigned


def load_reference_macrocycles(path: Path):
    refs = {}
    with open(path, "r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            mol = Chem.MolFromSmiles(row["isomeric_smiles"])
            refs[row["name"]] = {
                "cid": int(row["pubchem_cid"]),
                "inchikey": row["inchikey"],
                "smiles": Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True),
                "mol": mol,
                "fp": AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048),
                "chiral_fp": AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048, useChirality=True),
            }
    return refs


def load_smi_by_cid(path: Path):
    by_cid = {}
    by_name = {}
    with open(path, "r", encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            smi = parts[0]
            cid_str = parts[2].replace("CID_", "") if len(parts) > 2 else ""
            name = parts[3] if len(parts) > 3 else ""
            if cid_str.isdigit():
                by_cid[int(cid_str)] = {"smiles": smi, "cid": int(cid_str), "name": name}
            if name:
                by_name[name] = {"smiles": smi, "cid": int(cid_str) if cid_str.isdigit() else 0, "name": name}
    return by_cid, by_name


def validate_3d_etkdg(df: pd.DataFrame, sample_ids: list):
    """Embed stereodefined macrocycles in 3D via ETKDGv3 (macrocycle torsions) + MMFF94s and verify 3D chirality."""
    print("\n=== 3D Docking-Readiness Validation (ETKDGv3 Macrocycle Torsions + MMFF94s) ===")
    passed = 0
    for cid in sample_ids:
        row = df[df["id"] == cid].iloc[0]
        mol2d = Chem.MolFromSmiles(row["smiles"])
        ik2d = inchi.MolToInchiKey(mol2d)

        mol3d = Chem.AddHs(Chem.Mol(mol2d))
        params = AllChem.ETKDGv3()
        params.useMacrocycleTorsions = True
        params.randomSeed = 42
        params.maxIterations = 1000
        res = AllChem.EmbedMolecule(mol3d, params)
        if res != 0:
            # Fallback with random coords enabled for strained 14-membered rings
            params.useRandomCoords = True
            res = AllChem.EmbedMolecule(mol3d, params)
        if res == 0:
            if AllChem.MMFFHasAllMoleculeParams(mol3d):
                AllChem.MMFFOptimizeMolecule(mol3d, maxIters=500)
            mol3d_noh = Chem.RemoveHs(mol3d)
            Chem.AssignStereochemistryFrom3D(mol3d_noh)
            ik3d = inchi.MolToInchiKey(mol3d_noh)
            stereo_ok = (ik2d == ik3d)
            if stereo_ok:
                passed += 1
            print(
                f"  {cid} ({row['MacroRing']}-ring | {row['core_name'][:26]:26s} | {row['peptide']:18s}): "
                f"3D Embedded=OK | 3D Stereo Matches 2D InChIKey={stereo_ok} ({ik3d})"
            )
        else:
            print(f"  {cid}: 3D Embedding FAILED")
    print(f"3D Stereo Validation Passed: {passed} / {len(sample_ids)}")
    return passed == len(sample_ids)


def main():
    parser = argparse.ArgumentParser(
        description="Enumerate 100% stereodefined, docking-ready core-hopped macrocycles."
    )
    parser.add_argument("--references", type=Path, default=EXAMPLE_DIR / "data" / "reference_macrocycles.csv")
    parser.add_argument("--peptides", type=Path, default=EXAMPLE_DIR / "data" / "pubchem_unnatural_peptides.smi")
    parser.add_argument("--cores", type=Path, default=EXAMPLE_DIR / "data" / "pubchem_indole_replacements.smi")
    parser.add_argument("--output", type=Path, default=EXAMPLE_DIR / "data" / "enumerated_macrocycles_stereodefined.csv")
    parser.add_argument("--validate_3d", action="store_true", help="Run ETKDGv3 3D conformer + stereo retention check.")
    args = parser.parse_args()

    refs = load_reference_macrocycles(args.references)
    _, pep_by_name = load_smi_by_cid(args.peptides)
    core_by_cid, _ = load_smi_by_cid(args.cores)

    # 13 Chiral / Achiral PubChem Unnatural Peptide Turn Elements (zero racemic inputs!)
    peptide_specs = [
        ("(3S)-Piperazic acid", "(3S)-hexahydropyridazine-3-carboxylic acid", "Cyclic Hydrazide (Parent)"),
        ("L-Pipecolic acid", "L-pipecolic acid", "Cyclic α-AA (6-ring)"),
        ("L-Azetidine-2-COOH", "L-azetidine-2-carboxylic acid", "Cyclic α-AA (4-ring)"),
        ("(3S)-Morpholine-3-COOH", "(3S)-morpholine-3-carboxylic acid", "Cyclic α-AA (O-6-ring)"),
        ("(2S)-4,4-diF-Proline", "(2S)-4,4-difluoroproline", "Fluorinated α-AA (5-ring)"),
        ("Aib (2-Me-Ala)", "2-aminoisobutyric acid", "α,α-Disubstituted"),
        ("ACPC (spiro-cPr)", "1-aminocyclopropanecarboxylic acid", "Spiro-α-AA"),
        ("N-Me-L-Alanine", "N-methyl-L-alanine", "N-Methylated α-AA"),
        ("L-tert-Leucine", "L-tert-leucine", "Bulky Lipophilic α-AA"),
        ("L-Cyclohexylglycine", "L-cyclohexylglycine", "Cycloaliphatic α-AA"),
        ("(3R)-Nipecotic acid", "(3R)-nipecotic acid", "Cyclic β-AA (3R, 6-ring)"),
        ("(3S)-Nipecotic acid", "(3S)-nipecotic acid", "Cyclic β-AA (3S, 6-ring)"),
        ("Beta-alanine", "beta-alanine", "Linear β-AA"),
    ]

    # 4 Stereodefined Commercial Exocyclic Cap Acids coupled to (S)-thiazole-alanine boronic ([Hs]=#108)
    # Verified exact CIP match to RMC-6236 ((1S,2S)-2-Me-cPr + (S)-thiazole-Ala) and RMC-7977 (exo-oxabicyclo)!
    cap_pool = [
        ("(1S,2S)-2-Me-cPr (RMC-6236)", "C[C@H]1C[C@@H]1C(=O)N[C@@H](Cc1nc([Hs])cs1)C(=O)O"),
        ("exo-Oxabicyclo (RMC-7977)", "O=C(N[C@@H](Cc1nc([Hs])cs1)C(=O)O)[C@@H]1[C@H]2COC[C@@H]12"),
        ("(S)-2,2-diF-cPr", "O=C(N[C@@H](Cc1nc([Hs])cs1)C(=O)O)[C@H]1CC1(F)F"),
        ("Oxetane-3-CO", "O=C(N[C@@H](Cc1nc([Hs])cs1)C(=O)O)C1COC1"),
    ]

    # Track A: 15 Verified 3-Handle PubChem Indole-Replacement Cores (racemic α-Me/α-CF3 alcohols expanded cleanly below!)
    pubchem_3handle_specs = [
        (4272891, "5-Br-Indole-3-MeOH", "Indole-MeOH", False),
        (122956, "5-Br-Indole-3-EtOH (+1C)", "Indole-EtOH", False),
        (53414552, "4-Br-Indole-3-MeOH (4-vec)", "Indole-Regio", False),
        (53414917, "6-Br-Indole-3-MeOH (6-vec)", "Indole-Regio", False),
        (76846690, "7-Br-Indole-3-MeOH (7-vec)", "Indole-Regio", False),
        (16203889, "4-Br-Indole-3-EtOH (4-vec,+1C)", "Indole-EtOH", False),
        (18942297, "6-Br-Indole-3-EtOH (6-vec,+1C)", "Indole-EtOH", False),
        (18965686, "5-Br-Indole-αMe-MeOH", "Indole-αSubst", False),
        (15687722, "5-Br-Indole-αCF3-MeOH", "Indole-αSubst", False),
        (92133675, "4-Br-7-F-Indole-3-MeOH", "Fluoro-Indole", False),
        (24729605, "5-Br-7-Azaindole-3-MeOH", "7-Azaindole", True),
        (24729564, "4-Br-7-Azaindole-3-MeOH", "7-Azaindole", True),
        (74891977, "7-Br-5-F-Indole-3-MeOH", "Fluoro-Indole", True),
        (21102199, "5-Br-7-Me-Indole-3-MeOH", "Subst-Indole", True),
        (75175973, "5-Br-6-CF3-Indole-3-MeOH", "Fluoro-Indole", True),
    ]

    rxn_cho_to_ch2oh = Reactions.ReactionFromSmarts("[c:1][CH1:2]=[O:3]>>[c:1][CH2:2][OH:3]")
    rxn_br_to_v = Reactions.ReactionFromSmarts("[c:1][Br,I:2]>>[c:1][#23]")
    rxn_n_et = Reactions.ReactionFromSmarts("[nH:1]>>[n:1]CC")
    rxn_n_tfe = Reactions.ReactionFromSmarts("[nH:1]>>[n:1]CC(F)(F)F")

    all_cores = []
    for cid, label, family, needs_red in pubchem_3handle_specs:
        smi = core_by_cid[cid]["smiles"]
        m = Chem.MolFromSmiles(smi)
        if needs_red:
            m = clean_mol_stereo(rxn_cho_to_ch2oh.RunReactants((m,))[0][0])
        m_v = clean_mol_stereo(rxn_br_to_v.RunReactants((m,))[0][0])
        for alk_name, rxn_alk in [("N-Et", rxn_n_et), ("N-CH2CF3", rxn_n_tfe)]:
            m_alk = clean_mol_stereo(rxn_alk.RunReactants((m_v,))[0][0])
            all_cores.append(
                {
                    "track": "Track A: Pure 3-Handle PubChem Core",
                    "core_name": f"{label} ({alk_name})",
                    "core_family": family,
                    "core_cid": cid,
                    "n1_group": alk_name,
                    "smiles_v": Chem.MolToSmiles(m_alk, canonical=True, isomericSmiles=True),
                }
            )

    # Track B: 5 Full Tri-Complex Cores with exact clinical (S)-1-methoxyethyl pyridine stereochemistry!
    track_b_cores = [
        ("RMC-6236 Indole + (S)-Pyr-Pip (N-Et)", "TriComplex-Indole", 24905, "N-Et",
         "CCn1c(-c2cc(N3CCN(C)CC3)cnc2[C@H](C)OC)c(CC(C)(C)CO)c2cc([V])ccc21"),
        ("7-Azaindole + (S)-Pyr-Pip (N-Et)", "TriComplex-7-Azaindole", 10307932, "N-Et",
         "CCn1c(-c2cc(N3CCN(C)CC3)cnc2[C@H](C)OC)c(CC(C)(C)CO)c2cc([V])cnc21"),
        ("Benzofuran + (S)-Pyr-Pip (O-core)", "TriComplex-Benzofuran", 90015, "None (O)",
         "CO[C@@H](C)c1ncc(N2CCN(C)CC2)cc1-c1oc2ccc([V])cc2c1CC(C)(C)CO"),
        ("Benzothiophene + (S)-Pyr-Pip (S-core)", "TriComplex-Benzothiophene", 2776578, "None (S)",
         "CO[C@@H](C)c1ncc(N2CCN(C)CC2)cc1-c1sc2ccc([V])cc2c1CC(C)(C)CO"),
        ("N-TFE-Indole + (S)-Pyr-Pip (RMC-9805-like)", "TriComplex-TFE-Indole", 24905, "N-CH2CF3",
         "FC(F)(F)Cn1c(-c2cc(N3CCN(C)CC3)cnc2[C@H](C)OC)c(CC(C)(C)CO)c2cc([V])ccc21"),
    ]
    for cname, fam, cid, n1g, smi_v in track_b_cores:
        all_cores.append(
            {
                "track": "Track B: Full Tri-Complex (C2-Pyr-Pip)",
                "core_name": cname,
                "core_family": fam,
                "core_cid": cid,
                "n1_group": n1g,
                "smiles_v": smi_v,
            }
        )

    # Orthogonal 3-step reactions (preserving tetrahedral stereocenters!)
    rxn_suzuki = Reactions.ReactionFromSmarts("[#6;a:1][#23:3].[#6;a:2][#108:4]>>[#6:1]-[#6:2]")
    rxn_tag_alc = Reactions.ReactionFromSmarts("[C;X4:1][O;H1:2]>>[C:1][O:2][#74]")
    rxn_tag_acid = Reactions.ReactionFromSmarts("[C:1](=[O:2])[O;H1:3]>>[C:1](=[O:2])[#23]")
    rxn_ester = Reactions.ReactionFromSmarts(
        "[#6;$([#6](=[#8])[#6]):1][#23:3].[#8;+0;$([#8][C;X4]):2][#74:4]>>[#8:2]-[#6:1]"
    )
    rxn_tag_seco_amine = Reactions.ReactionFromSmarts(
        "[#7;A;+0;!$([#7]C=O);!$([#7]1[#6][#6][#7][#6][#6]1);!H0:1]>>[#7:1][#74]"
    )
    rxn_tag_pipz_n = Reactions.ReactionFromSmarts(
        "[#7;A;+0;H1;r6;$([#7]([#6;H2])[#7;H1][#6]C(=O)O):1]>>[#7:1][#74]"
    )
    rxn_macro_lactam = Reactions.ReactionFromSmarts(
        "([#6;$([#6](=[#8])[#6]):1][#23:3].[#7;A;+0:2][#74:4])>>[#6:1]-[#7:2]"
    )

    stereo_opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True, tryEmbedding=False)

    peptides_v = []
    for disp, raw_name, ptype in peptide_specs:
        rec = pep_by_name[raw_name]
        pm = Chem.MolFromSmiles(rec["smiles"])
        pv = clean_mol_stereo(rxn_tag_acid.RunReactants((pm,))[0][0])
        peptides_v.append({"name": disp, "cid": rec["cid"], "ptype": ptype, "mol_v": pv})

    caps_mols = [(cname, Chem.MolFromSmiles(csmi)) for cname, csmi in cap_pool]

    records = []
    seen = set()
    failures = 0

    for core in all_cores:
        core_mol = Chem.MolFromSmiles(core["smiles_v"])
        for cap_name, cap_mol in caps_mols:
            suz = clean_mol_stereo(rxn_suzuki.RunReactants((core_mol, cap_mol))[0][0])
            suz_w = clean_mol_stereo(rxn_tag_alc.RunReactants((suz,))[0][0])

            for p in peptides_v:
                est = rxn_ester.RunReactants((p["mol_v"], suz_w))
                if not est:
                    failures += 1
                    continue
                seco = clean_mol_stereo(est[0][0])
                seco_v = clean_mol_stereo(rxn_tag_acid.RunReactants((seco,))[0][0])
                tag_rxn = rxn_tag_pipz_n if "Piperazic" in p["name"] else rxn_tag_seco_amine
                seco_vw = clean_mol_stereo(tag_rxn.RunReactants((seco_v,))[0][0])
                mc_prods = rxn_macro_lactam.RunReactants((seco_vw,))
                if not mc_prods:
                    failures += 1
                    continue
                mc_raw = clean_mol_stereo(mc_prods[0][0])

                # Expand ONLY truly unassigned stereocenters (e.g. racemic α-Me/α-CF3 secondary alcohols)
                _, _, n_un = audit_stereocenters(mc_raw)
                if n_un > 0:
                    isomers = [clean_mol_stereo(iso) for iso in EnumerateStereoisomers(mc_raw, options=stereo_opts)]
                else:
                    isomers = [mc_raw]

                for iso_idx, mc in enumerate(isomers):
                    mc_smi = Chem.MolToSmiles(mc, canonical=True, isomericSmiles=True)
                    if mc_smi in seen:
                        continue
                    seen.add(mc_smi)

                    cip_str, n_def, n_unassigned = audit_stereocenters(mc)
                    ik = inchi.MolToInchiKey(mc)

                    fp = AllChem.GetMorganFingerprintAsBitVect(mc, 2, nBits=2048)
                    cfp = AllChem.GetMorganFingerprintAsBitVect(mc, 2, nBits=2048, useChirality=True)
                    mw = Descriptors.MolWt(mc)
                    clogp = Descriptors.MolLogP(mc)
                    tpsa = rdMolDescriptors.CalcTPSA(mc)
                    hbd = Lipinski.NumHDonors(mc)
                    hba = Lipinski.NumHAcceptors(mc)
                    rotb = Lipinski.NumRotatableBonds(mc)
                    fsp3 = rdMolDescriptors.CalcFractionCSP3(mc)
                    macro_ring = max(len(r) for r in mc.GetRingInfo().AtomRings())

                    bro5 = mw <= 1000 and -2 <= clogp <= 10 and hbd <= 5 and hba <= 15 and tpsa <= 250 and rotb <= 20
                    oral_sweet = mw <= 720 and 2.0 <= clogp <= 5.5 and hbd <= 2 and tpsa <= 140

                    core_label = core["core_name"]
                    if len(isomers) > 1:
                        core_label = f"{core_label} [diast {iso_idx+1}/{len(isomers)}]"

                    records.append(
                        {
                            "id": f"MC_{len(records)+1:04d}",
                            "track": core["track"],
                            "core_name": core_label,
                            "core_family": core["core_family"],
                            "core_cid": core["core_cid"],
                            "n1_group": core["n1_group"],
                            "peptide": p["name"],
                            "peptide_cid": p["cid"],
                            "peptide_type": p["ptype"],
                            "cap": cap_name,
                            "smiles": mc_smi,
                            "inchikey": ik,
                            "chiral_centers": cip_str,
                            "defined_stereocenters": int(n_def),
                            "unassigned_stereocenters": int(n_unassigned),
                            "MW": round(mw, 2),
                            "cLogP": round(clogp, 2),
                            "TPSA": round(tpsa, 2),
                            "HBD": int(hbd),
                            "HBA": int(hba),
                            "RotB": int(rotb),
                            "Fsp3": round(fsp3, 3),
                            "MacroRing": int(macro_ring),
                            "Sim_RMC6236": round(DataStructs.TanimotoSimilarity(fp, refs["RMC-6236"]["fp"]), 4),
                            "ChiralSim_RMC6236": round(DataStructs.TanimotoSimilarity(cfp, refs["RMC-6236"]["chiral_fp"]), 4),
                            "Sim_RMC7977": round(DataStructs.TanimotoSimilarity(fp, refs["RMC-7977"]["fp"]), 4),
                            "Sim_RMC6291": round(DataStructs.TanimotoSimilarity(fp, refs["RMC-6291"]["fp"]), 4),
                            "Sim_RMC9805": round(DataStructs.TanimotoSimilarity(fp, refs["RMC-9805"]["fp"]), 4),
                            "bRo5_Pass": bool(bro5),
                            "Oral_SweetSpot": bool(oral_sweet),
                            "is_exact_RMC6236": (ik == refs["RMC-6236"]["inchikey"]),
                        }
                    )

    df = pd.DataFrame(records)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)

    max_unassigned = int(df["unassigned_stereocenters"].max())
    exact_6236_match = bool(df["is_exact_RMC6236"].any())
    print(f"Enumerated {len(df)} unique STEREODEFINED macrocycles (failures={failures}) -> {args.output}")
    print(f"Max unassigned tetrahedral stereocenters across all {len(df)} molecules: {max_unassigned}")
    print(f"Exact FULL-InChIKey stereochemical recovery of clinical RMC-6236 ({refs['RMC-6236']['inchikey']}): {exact_6236_match}")
    print(f"Ring sizes: {df['MacroRing'].value_counts().sort_index().to_dict()}")
    print(f"bRo5 pass: {int(df['bRo5_Pass'].sum())}/{len(df)} | Oral Sweet Spot: {int(df['Oral_SweetSpot'].sum())}/{len(df)}")

    assert max_unassigned == 0, f"ERROR: Found {max_unassigned} unassigned stereocenters!"
    assert exact_6236_match, "ERROR: Failed to recover exact clinical stereoisomer of RMC-6236!"

    if args.validate_3d:
        # Validate exact recovered RMC-6236 + closest core hop + (3R)/(3S) nipecotic pair + top novel + top oral
        r6236_id = df[df["is_exact_RMC6236"]].iloc[0]["id"]
        c_az = df[df["core_family"] == "TriComplex-7-Azaindole"].sort_values("ChiralSim_RMC6236", ascending=False).iloc[0]["id"]
        c_nip_r = df[(df["core_family"] == "TriComplex-Indole") & (df["peptide"] == "(3R)-Nipecotic acid")].iloc[0]["id"]
        c_nip_s = df[(df["core_family"] == "TriComplex-Indole") & (df["peptide"] == "(3S)-Nipecotic acid")].iloc[0]["id"]
        c_oral = df[df["Oral_SweetSpot"]].sort_values("ChiralSim_RMC6236", ascending=False).iloc[0]["id"]
        c_nov = df.sort_values("ChiralSim_RMC6236", ascending=True).iloc[0]["id"]
        ok_3d = validate_3d_etkdg(df, [r6236_id, c_az, c_nip_r, c_nip_s, c_oral, c_nov])
        assert ok_3d, "ERROR: 3D ETKDGv3 stereochemical validation failed!"


if __name__ == "__main__":
    main()
