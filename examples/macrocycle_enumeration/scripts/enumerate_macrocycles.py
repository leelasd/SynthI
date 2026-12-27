#!/usr/bin/env python3
"""
Step 2: Two-Phase Orthogonal Macrocycle Core Enumeration (1,680 Valid Macrocycles).

Assembles endocyclic macrocycle core replacements (PubChem 3-handle heterobicyclic cores +
full tri-complex cores) x PubChem unnatural peptide turns x commercial exocyclic caps using
SynthI's heavy-element dummy-atom convention ([V]=#23 for :10, [W]=#74 for :20, [Hs]=#108 for :21):

    Phase 1a (Intermolecular Suzuki R12.1):      Core-[V] + Thiazole-AA-[Hs] -> Biaryl
    Phase 1b (Intermolecular Ester R2.1):        Biaryl-O[W] + UAA-C(=O)[V]  -> Linear Seco-Precursor
    Phase 2  (Unimolecular Macrolactamization):  ([C(=O):1][#23].[N:2][#74]) >> [C:1]-[N:2]

Usage:
    python3 examples/macrocycle_enumeration/scripts/enumerate_macrocycles.py
"""

import argparse
import csv
from pathlib import Path

import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Descriptors, Lipinski, rdChemReactions as Reactions, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

EXAMPLE_DIR = Path(__file__).resolve().parents[1]


def clean_mol(mol):
    """Canonical SMILES round-trip to normalize aromaticity and explicit hydrogens."""
    smi = Chem.MolToSmiles(mol, canonical=True)
    out = Chem.MolFromSmiles(smi)
    if out is not None:
        Chem.SanitizeMol(out)
    return out


def load_reference_macrocycles(path: Path):
    refs = {}
    with open(path, "r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            mol = Chem.MolFromSmiles(row["canonical_smiles"])
            Chem.RemoveStereochemistry(mol)
            refs[row["name"]] = {
                "cid": int(row["pubchem_cid"]),
                "smiles": Chem.MolToSmiles(mol, canonical=True),
                "mol": mol,
                "fp": AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048),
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


def main():
    parser = argparse.ArgumentParser(
        description="Enumerate 1,680 core-hopped macrocycles via orthogonal SynthI dummy-atom assembly + unimolecular macrolactamization."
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
        "--cores",
        type=Path,
        default=EXAMPLE_DIR / "data" / "pubchem_indole_replacements.smi",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=EXAMPLE_DIR / "data" / "enumerated_1680_macrocycles.csv",
    )
    args = parser.parse_args()

    refs = load_reference_macrocycles(args.references)
    _, pep_by_name = load_smi_by_cid(args.peptides)
    core_by_cid, _ = load_smi_by_cid(args.cores)

    # 12 Distinct PubChem Unnatural Peptide Turn Elements (including piperazic acid parent)
    peptide_specs = [
        ("Piperazic acid", "hexahydropyridazine-3-carboxylic acid", "Cyclic Hydrazide (Parent)"),
        ("Pipecolic acid", "pipecolic acid", "Cyclic α-AA (6-ring)"),
        ("L-Azetidine-2-COOH", "L-azetidine-2-carboxylic acid", "Cyclic α-AA (4-ring)"),
        ("3-Morpholine-COOH", "3-morpholinecarboxylic acid", "Cyclic α-AA (O-6-ring)"),
        ("4,4-Difluoroproline", "4,4-difluoroproline", "Fluorinated α-AA (5-ring)"),
        ("Aib (2-Me-Ala)", "2-aminoisobutyric acid", "α,α-Disubstituted"),
        ("ACPC (spiro-cPr)", "1-aminocyclopropanecarboxylic acid", "Spiro-α-AA"),
        ("N-Me-L-Alanine", "N-methyl-L-alanine", "N-Methylated α-AA"),
        ("L-tert-Leucine", "L-tert-leucine", "Bulky Lipophilic α-AA"),
        ("L-Cyclohexylglycine", "L-cyclohexylglycine", "Cycloaliphatic α-AA"),
        ("Nipecotic acid", "nipecotic acid", "Cyclic β-AA (6-ring)"),
        ("Beta-alanine", "beta-alanine", "Linear β-AA"),
    ]

    # 4 Commercial Exocyclic Cap Acids coupled onto the thiazole-alanine boronic partner ([Hs]=#108)
    cap_pool = [
        ("2-Me-cPr (RMC-6236)", "CC1CC1C(=O)NC(Cc1nc([Hs])cs1)C(=O)O"),
        ("Oxabicyclo (RMC-7977)", "O=C(NC(Cc1nc([Hs])cs1)C(=O)O)C1C2COCC21"),
        ("2,2-diF-cPr", "O=C(NC(Cc1nc([Hs])cs1)C(=O)O)C1CC1(F)F"),
        ("Oxetane-3-CO", "O=C(NC(Cc1nc([Hs])cs1)C(=O)O)C1COC1"),
    ]

    # 15 Verified 3-Handle PubChem Indole-Replacement Cores (native SynthI analogue hits)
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
        Chem.RemoveStereochemistry(m)
        if needs_red:
            m = clean_mol(rxn_cho_to_ch2oh.RunReactants((m,))[0][0])
        m_v = clean_mol(rxn_br_to_v.RunReactants((m,))[0][0])
        for alk_name, rxn_alk in [("N-Et", rxn_n_et), ("N-CH2CF3", rxn_n_tfe)]:
            m_alk = clean_mol(rxn_alk.RunReactants((m_v,))[0][0])
            all_cores.append(
                {
                    "track": "Track A: Pure 3-Handle PubChem Core",
                    "core_name": f"{label} ({alk_name})",
                    "core_family": family,
                    "core_cid": cid,
                    "n1_group": alk_name,
                    "smiles_v": Chem.MolToSmiles(m_alk, canonical=True),
                }
            )

    # Track B: 5 Full Tri-Complex Cores (C2 pyridine-piperazine installed; anchors exact RMC-6236)
    track_b_cores = [
        ("RMC-6236 Indole + Pyr-Pip (N-Et)", "TriComplex-Indole", 24905, "N-Et",
         "CCn1c(-c2cc(N3CCN(C)CC3)cnc2C(C)OC)c(CC(C)(C)CO)c2cc([V])ccc21"),
        ("7-Azaindole + Pyr-Pip (N-Et)", "TriComplex-7-Azaindole", 10307932, "N-Et",
         "CCn1c(-c2cc(N3CCN(C)CC3)cnc2C(C)OC)c(CC(C)(C)CO)c2cc([V])cnc21"),
        ("Benzofuran + Pyr-Pip (O-core)", "TriComplex-Benzofuran", 90015, "None (O)",
         "COC(C)c1ncc(N2CCN(C)CC2)cc1-c1oc2ccc([V])cc2c1CC(C)(C)CO"),
        ("Benzothiophene + Pyr-Pip (S-core)", "TriComplex-Benzothiophene", 2776578, "None (S)",
         "COC(C)c1ncc(N2CCN(C)CC2)cc1-c1sc2ccc([V])cc2c1CC(C)(C)CO"),
        ("N-TFE-Indole + Pyr-Pip (RMC-9805-like)", "TriComplex-TFE-Indole", 24905, "N-CH2CF3",
         "FC(F)(F)Cn1c(-c2cc(N3CCN(C)CC3)cnc2C(C)OC)c(CC(C)(C)CO)c2cc([V])ccc21"),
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

    # Orthogonal 3-step reactions (note parenthesized reactant grouping for unimolecular ring closure!)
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

    peptides_v = []
    for disp, raw_name, ptype in peptide_specs:
        rec = pep_by_name[raw_name]
        pm = Chem.MolFromSmiles(rec["smiles"])
        Chem.RemoveStereochemistry(pm)
        pv = clean_mol(rxn_tag_acid.RunReactants((pm,))[0][0])
        peptides_v.append({"name": disp, "cid": rec["cid"], "ptype": ptype, "mol_v": pv})

    caps_mols = [(cname, Chem.MolFromSmiles(csmi)) for cname, csmi in cap_pool]

    records = []
    seen = set()
    failures = 0

    for core in all_cores:
        core_mol = Chem.MolFromSmiles(core["smiles_v"])
        for cap_name, cap_mol in caps_mols:
            suz = clean_mol(rxn_suzuki.RunReactants((core_mol, cap_mol))[0][0])
            suz_w = clean_mol(rxn_tag_alc.RunReactants((suz,))[0][0])

            for p in peptides_v:
                est = rxn_ester.RunReactants((p["mol_v"], suz_w))
                if not est:
                    failures += 1
                    continue
                seco = clean_mol(est[0][0])
                seco_v = clean_mol(rxn_tag_acid.RunReactants((seco,))[0][0])
                tag_rxn = rxn_tag_pipz_n if p["name"] == "Piperazic acid" else rxn_tag_seco_amine
                seco_vw = clean_mol(tag_rxn.RunReactants((seco_v,))[0][0])
                mc_prods = rxn_macro_lactam.RunReactants((seco_vw,))
                if not mc_prods:
                    failures += 1
                    continue
                mc = clean_mol(mc_prods[0][0])
                mc_smi = Chem.MolToSmiles(mc, canonical=True)
                if mc_smi in seen:
                    continue
                seen.add(mc_smi)

                fp = AllChem.GetMorganFingerprintAsBitVect(mc, 2, nBits=2048)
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

                records.append(
                    {
                        "id": f"MC_{len(records)+1:04d}",
                        "track": core["track"],
                        "core_name": core["core_name"],
                        "core_family": core["core_family"],
                        "core_cid": core["core_cid"],
                        "n1_group": core["n1_group"],
                        "peptide": p["name"],
                        "peptide_cid": p["cid"],
                        "peptide_type": p["ptype"],
                        "cap": cap_name,
                        "smiles": mc_smi,
                        "MW": round(mw, 2),
                        "cLogP": round(clogp, 2),
                        "TPSA": round(tpsa, 2),
                        "HBD": int(hbd),
                        "HBA": int(hba),
                        "RotB": int(rotb),
                        "Fsp3": round(fsp3, 3),
                        "MacroRing": int(macro_ring),
                        "Sim_RMC6236": round(DataStructs.TanimotoSimilarity(fp, refs["RMC-6236"]["fp"]), 4),
                        "Sim_RMC7977": round(DataStructs.TanimotoSimilarity(fp, refs["RMC-7977"]["fp"]), 4),
                        "Sim_RMC6291": round(DataStructs.TanimotoSimilarity(fp, refs["RMC-6291"]["fp"]), 4),
                        "Sim_RMC9805": round(DataStructs.TanimotoSimilarity(fp, refs["RMC-9805"]["fp"]), 4),
                        "bRo5_Pass": bool(bro5),
                        "Oral_SweetSpot": bool(oral_sweet),
                        "is_exact_RMC6236": mc_smi == refs["RMC-6236"]["smiles"],
                    }
                )

    df = pd.DataFrame(records)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)
    print(f"Enumerated {len(df)} unique valid macrocycles (failures={failures}) -> {args.output}")
    print(f"Exact RMC-6236 recovered: {bool(df['is_exact_RMC6236'].any())}")
    print(f"Ring sizes: {df['MacroRing'].value_counts().sort_index().to_dict()}")
    print(f"bRo5 pass: {int(df['bRo5_Pass'].sum())}/{len(df)} | Oral Sweet Spot: {int(df['Oral_SweetSpot'].sum())}/{len(df)}")


if __name__ == "__main__":
    main()
