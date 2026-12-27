#!/usr/bin/env python3
"""
Step 1: Native SynthI Building-Block Classification, Synthonization, and Core Analogue Search.

Demonstrates how to process PubChem-sourced unnatural peptide building blocks and
heterobicyclic indole-replacement building blocks through SynthI's native pipeline:
    BBClassifier -> mainSynthonsGenerator -> readSyntonLib -> searchForSynthonAnalogues

Usage:
    python3 examples/macrocycle_enumeration/scripts/synthonize_and_search_cores.py
"""

import argparse
import os
import sys
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REPO_ROOT = Path(__file__).resolve().parents[3]
EXAMPLE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

import SynthI
import SynthI_BBs
import SynthI_Classifier
import UsefulFunctions


def load_smi_catalog(path: Path):
    """Load tab-delimited SMILES catalog (skipping header row)."""
    rows = []
    with open(path, "r", encoding="utf-8") as fh:
        header = fh.readline()
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            rows.append(
                {
                    "smiles": parts[0],
                    "id": parts[1] if len(parts) > 1 else f"BB_{len(rows)+1}",
                    "cid": parts[2] if len(parts) > 2 else "",
                    "name": parts[3] if len(parts) > 3 else "",
                }
            )
    return rows


def synthonize_catalog(rows, out_synthmode: Path):
    """Run native SynthI_Classifier + SynthI_BBs and emit a Synthmode.smi library."""
    synth_lib_rows = {}
    bb_meta = {}

    for item in rows:
        smi = item["smiles"]
        if not smi or "." in smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None or any(a.GetIsotope() != 0 for a in mol.GetAtoms()):
            continue

        classes = SynthI_Classifier.BBClassifier(molSmiles=smi)
        if not classes:
            continue
        syn_dict = SynthI_BBs.mainSynthonsGenerator(smi, keepPG=False, returnDict=True)
        bb_meta[item["id"]] = {
            "smiles": smi,
            "cid": item["cid"],
            "name": item["name"],
            "classes": classes,
            "synthons": list(syn_dict.keys()),
        }
        for syn, cls_set in syn_dict.items():
            if syn not in synth_lib_rows:
                synth_lib_rows[syn] = {"ids": [], "classes": set(), "bbs": []}
            if item["id"] not in synth_lib_rows[syn]["ids"]:
                synth_lib_rows[syn]["ids"].append(item["id"])
                synth_lib_rows[syn]["classes"].update(cls_set)
                synth_lib_rows[syn]["bbs"].append(smi)

    out_synthmode.parent.mkdir(parents=True, exist_ok=True)
    with open(out_synthmode, "w", encoding="utf-8") as out:
        for idx, (syn, info) in enumerate(synth_lib_rows.items(), 1):
            out.write(
                f"{syn} {'+'.join(info['ids'])} {'+'.join(sorted(info['classes']))} "
                f"{'.'.join(info['bbs'])} {len(info['ids'])} LIB_{idx}\n"
            )
    return bb_meta, synth_lib_rows


def main():
    parser = argparse.ArgumentParser(
        description="Classify, synthonize, and query PubChem peptide & indole-core building blocks with native SynthI."
    )
    parser.add_argument(
        "--peptides",
        type=Path,
        default=EXAMPLE_DIR / "data" / "pubchem_unnatural_peptides.smi",
        help="Input PubChem unnatural peptide BB SMILES file.",
    )
    parser.add_argument(
        "--cores",
        type=Path,
        default=EXAMPLE_DIR / "data" / "pubchem_indole_replacements.smi",
        help="Input PubChem indole-replacement BB SMILES file.",
    )
    parser.add_argument(
        "--out_synthlib",
        type=Path,
        default=EXAMPLE_DIR / "data" / "pubchem_indole_Synthmode.smi",
        help="Output Synthmode.smi file for the indole-replacement library.",
    )
    parser.add_argument(
        "--sim_th",
        type=float,
        default=0.30,
        help="Morgan r=2 Tanimoto threshold for searchForSynthonAnalogues.",
    )
    args = parser.parse_args()

    print("=== 1. Native SynthI Classification & Synthonization: PubChem Unnatural Peptides ===")
    pep_rows = load_smi_catalog(args.peptides)
    for item in pep_rows:
        classes = SynthI_Classifier.BBClassifier(molSmiles=item["smiles"])
        syns = SynthI_BBs.mainSynthonsGenerator(item["smiles"], keepPG=False, returnDict=True)
        bifunc = [s for s in syns if ":10" in s and ":20" in s]
        print(
            f"  {item['name']:38s} | {item['cid']:12s} | bifunc={bifunc[0] if bifunc else 'None (custom rule needed)'}"
        )

    print("\n=== 2. Native SynthI Indexing: PubChem Indole-Replacement Building Blocks ===")
    core_rows = load_smi_catalog(args.cores)
    bb_meta, synth_rows = synthonize_catalog(core_rows, args.out_synthlib)
    print(f"Classified {len(bb_meta)} / {len(core_rows)} BBs -> {len(synth_rows)} unique synthons")
    print(f"Wrote SynthI library: {args.out_synthlib}")

    print("\n=== 3. Native searchForSynthonAnalogues() on Reference Indole Core Topologies ===")
    synth_lib = UsefulFunctions.readSyntonLib(
        str(args.out_synthlib), Ro2Filtration=False, FindAnaloguesOfMissingBBs=True
    )
    ref_queries = [
        ("5-bromo-1H-indole (2-handle: Br + NH)", "Brc1ccc2[nH]ccc2c1"),
        ("5-bromo-1H-indole-3-carbaldehyde (3-handle: Br + NH + CHO)", "O=Cc1c[nH]c2ccc(Br)cc12"),
        ("5-bromo-1H-indole-3-methanol (3-handle: Br + NH + CH2OH)", "OCc1c[nH]c2ccc(Br)cc12"),
        ("5-bromo-2-chloro-1H-indole (dihalo: Br + Cl + NH)", "Brc1ccc2[nH]c(Cl)cc2c1"),
    ]
    for label, ref_smi in ref_queries:
        ref_syns = SynthI_BBs.mainSynthonsGenerator(ref_smi, keepPG=False, returnDict=True)
        best_syn = max(ref_syns.keys(), key=lambda s: (s.count(":"), ":10" in s and ":20" in s))

        q_pos = SynthI.synthon(best_syn, SynthLibProvided=True)
        q_pos.searchForSynthonAnalogues(synth_lib, simTh=-1)

        q_fp = SynthI.synthon(best_syn, SynthLibProvided=True)
        q_fp.searchForSynthonAnalogues(synth_lib, simTh=args.sim_th)

        print(f"\n  Query: {label}")
        print(f"    Synthon: {best_syn}")
        print(
            f"    Hits: {len(q_pos.bbAnalogues)} Positional-Variation | "
            f"{len(q_fp.bbAnalogues)} Total (PosVar + Tanimoto >= {args.sim_th})"
        )
        for asyn, bb_ids in list(q_fp.bbAnalogues.items())[:5]:
            first_id = bb_ids.split("+")[0]
            title = bb_meta.get(first_id, {}).get("name", first_id)
            print(f"      - {asyn:38s} <- {first_id} ({title[:48]})")


if __name__ == "__main__":
    main()
