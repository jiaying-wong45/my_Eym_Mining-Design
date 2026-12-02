"""Check the proposed Model B reaction features on synthetic inputs."""

import argparse
import json
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

import numpy as np
from drfp import DrfpEncoder
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

from ..sources import digest
from .inputs import read_json, rows

FP_SIZE = 2048
SIDE_FINGERPRINT = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=FP_SIZE, includeChirality=True)


def reaction_blocks(left, right, cofactors=((), ())):
    components = tuple(tuple(sorted(side.split("."))) for side in (left, right))
    if components[0] == components[1]:
        raise ValueError("Direction is undefined when both sides are identical")
    sides, stereo = [], []
    for side in components:
        bits = np.zeros(FP_SIZE, dtype=np.uint8)
        specified = unspecified = 0
        for smiles in side:
            molecule = Chem.MolFromSmiles(smiles)
            if molecule is None or molecule.GetNumAtoms() == 0:
                raise ValueError("Each reaction component must be a complete SMILES")
            bits |= SIDE_FINGERPRINT.GetFingerprintAsNumPy(molecule)
            for site in Chem.FindPotentialStereo(molecule):
                if site.specified == Chem.StereoSpecified.Specified:
                    specified += 1
                else:
                    unspecified += 1
        sides.append(bits)
        stereo.append((specified, unspecified))
    fingerprint, = DrfpEncoder.encode([".".join(components[0]) + ">>" + ".".join(components[1])], n_folded_length=FP_SIZE)
    return {"drfp": fingerprint, "reactants": sides[0], "products": sides[1],
            "signed_change": sides[1].astype(np.int8) - sides[0].astype(np.int8),
            "direction": 1 if components[0] < components[1] else -1,
            "stereo": tuple(stereo), "side_cofactor_ids": tuple(tuple(sorted(ids)) for ids in cofactors)}


def check_features():
    # Ethanol and ethanal are separate substrates/products in the direction check.
    forward = reaction_blocks("CCO", "CC=O", ((1,), (2,)))
    reverse = reaction_blocks("CC=O", "CCO", ((2,), (1,)))
    enantiomers = [reaction_blocks(s, "CC=O") for s in ("C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O")]
    checks = {"drfp_forward_equals_reverse": bool(np.array_equal(forward["drfp"], reverse["drfp"])),
              "direction_flips": forward["direction"] == -reverse["direction"],
              "side_fingerprints_swap": bool(np.array_equal(forward["reactants"], reverse["products"])
                                              and np.array_equal(forward["products"], reverse["reactants"])),
              "signed_change_flips": bool(np.array_equal(forward["signed_change"], -reverse["signed_change"])
                                          and np.any(forward["signed_change"])),
              "side_cofactor_annotations_swap": forward["side_cofactor_ids"] == reverse["side_cofactor_ids"][::-1],
              "explicit_enantiomers_remain_distinct": bool(not np.array_equal(enantiomers[0]["reactants"], enantiomers[1]["reactants"])),
              "unassigned_stereo_reported": reaction_blocks("CC(O)C(=O)O", "CC=O")["stereo"][0] == (0, 1)}
    if not all(checks.values()):
        raise ValueError(f"Feature validation failed: {checks}")
    return {"drfp_version": version("drfp"), "rdkit_version": version("rdkit"), "fingerprint_bits": FP_SIZE,
            "fixtures": "synthetic reaction pairs only", "checks": checks}


def check_licensed_reactions(table, scope):
    checksum = digest(table)
    allowed = read_json(scope)
    if table.name != "reactions.csv" or checksum != allowed["feature_source_hashes"]["reactions.csv"]:
        raise ValueError("Reaction table does not match the confirmed source hash")
    included = set(allowed["reaction_ids"])
    checked = set()
    counts = dict.fromkeys(("drfp_invariant", "direction_flips", "side_channels_swap", "signed_change_flips", "has_unspecified_stereo"), 0)
    started = perf_counter()
    for row in rows(table):
        rid = row["reaction_id"]
        if rid not in included:
            continue
        if row["license_state"] != "cleared_with_attribution" or rid in checked:
            raise ValueError("Invalid licensed reaction ID")
        checked.add(rid)
        left, right = row["canonical_reactants"], row["canonical_products"]
        forward, reverse = reaction_blocks(left, right), reaction_blocks(right, left)
        counts["drfp_invariant"] += np.array_equal(forward["drfp"], reverse["drfp"])
        counts["direction_flips"] += forward["direction"] == -reverse["direction"]
        counts["side_channels_swap"] += np.array_equal(forward["reactants"], reverse["products"]) and np.array_equal(
            forward["products"], reverse["reactants"])
        counts["signed_change_flips"] += np.array_equal(forward["signed_change"], -reverse["signed_change"])
        counts["has_unspecified_stereo"] += any(unspecified for _, unspecified in forward["stereo"])
    if checked != included or any(n != len(included) for name, n in counts.items() if name != "has_unspecified_stereo"):
        raise ValueError("A licensed reaction failed the feature property checks")
    return {"counts": {"selected": len(checked), **counts}, "failed": [], "wall_seconds": round(perf_counter() - started, 2),
            "reaction_table_sha256": checksum, "feature_arrays_persisted": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--licensed-table", type=Path)
    parser.add_argument("--scope", type=Path)
    args = parser.parse_args()
    if bool(args.licensed_table) != bool(args.scope):
        parser.error("Use --licensed-table and --scope together")
    result = check_licensed_reactions(args.licensed_table, args.scope) if args.licensed_table else check_features()
    print(json.dumps(result, indent=2))
