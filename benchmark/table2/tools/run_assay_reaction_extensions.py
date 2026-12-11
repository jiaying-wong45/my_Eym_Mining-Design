"""Score reaction-level queries derived from each published assay transformation."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from functools import lru_cache
from io import BytesIO
import json
import re
from zipfile import ZipFile

import openpyxl
from rdkit import Chem, RDLogger
from rdkit.Chem import rdChemReactions
from rdkit.Chem.MolStandardize import rdMolStandardize

from prepare_fixed_panels import source_rows
from run_catnip_panel import literature_scope
from run_cpu_extensions import sheet, summarize
from run_mmseqs_panels import rank_metrics
from run_mmseqs_public import DATA, ROOT, digest, records
from run_named_cpu_cases import SOURCE_ZIP
from run_snapshot_baselines import HISTORY, HISTORICAL_TABLE, directed, history, scores_for


HALOGENATION_PANELS = ("A05", "B02")
SCOPED_BASELINES = ("A06", "A09", "A10", "A11", "A12", *HALOGENATION_PANELS)
DATASETS = ("A04", "A06", "A07", "A08", "A09", "A10", "A11", "A12", "A13", *HALOGENATION_PANELS)
BKACE = frozenset({"2.3.1.247", "2.3.1.317", "2.3.1.318", "2.3.1.319"})
AUDITS = "my_Eym_Mining-Design-main/results/final_data_completion/"
NITRILE = Chem.MolFromSmarts("[#6]#[N]")
NITRILE_HYDROLYSIS = rdChemReactions.ReactionFromSmarts("[#6:1]#[N]>>[#6:1](=O)O")
ESTER_HYDROLYSIS = rdChemReactions.ReactionFromSmarts("[CX3:1](=[O:2])[O:3][c:4]>>[C:1](=[O:2])O.[O:3][c:4]")
NITROPHENOL = Chem.MolToSmiles(Chem.MolFromSmiles("Oc1ccc([N+](=O)[O-])cc1"))
CARBONYL = Chem.MolFromSmarts("[$([CX3](=[OX1])([#6])[#6]),$([CH1](=[OX1])[#6])]=[OX1]")
AMINE = Chem.MolFromSmarts("[NX3;H1,H2;!$(N-[C,S,P]=[O,S,N])]")
AMINATION = rdChemReactions.ReactionFromSmarts(
    "[$([CX3](=[OX1])([#6])[#6]),$([CH1](=[OX1])[#6]):1]=[OX1].[NX3;H1,H2;!$(N-[C,S,P]=[O,S,N]):2]>>[C:1]-[N:2]")
GLUCOSYLATION = rdChemReactions.ReactionFromSmarts(
    "[#6;R:1]-[O:2]-[P:3].[O;H1:4]-[c:5]>>[#6:1]-[O:4]-[c:5].[OH:2]-[P:3]")
PHENOL = Chem.MolFromSmarts("[O;H1]-[c]")
A10_ACCEPTORS = {3, 4, 30}
GT_RAW = "Goldman_shared/GT_raw/"
# KEGG C00029. The workbook's UDPGlc drawing has an extra linker carbon.
UDP_GLUCOSE = "O=c1ccn([C@@H]2O[C@H](COP(=O)(O)OP(=O)(O)O[C@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)[C@@H](O)[C@H]2O)c(=O)[nH]1"
# KEGG C12249, checked against the complete astragalin InChIKey.
ASTRAGALIN = "O=c1c(O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)c(-c2ccc(O)cc2)oc2cc(O)cc(O)c12"
LEWIS_CONFIRMED_PRODUCTS = {
    "naringenin": {
        "1-F05": "OC1=C2C(O[C@H](C3=CC=C(O)C=C3)CC2=O)=C(Br)C(O)=C1",
        "1-F11": "OC1=C2C(O[C@H](C3=CC=C(O)C=C3)CC2=O)=CC(O)=C1Br",
    },
    "pindolol": {
        "1-F11": "CC(C)NCC(O)COc1ccc(Br)c2[nH]ccc12",
        "2-C01": "CC(C)NCC(O)COc1cccc2[nH]c(Br)cc12",
    },
}
PROTOCOLS = {
    "A04": "Black nitrilase assay; single nitrile to carboxylic acid plus ammonia; published assay labels",
    "A06": "Fisher–Lewis L-tryptophan chloride screen; exact RebH sequence and measured activity for RHEA:26495",
    "A07": "Robinson OleA p-nitrophenyl ester hydrolysis assay; original FASTA-matched candidates",
    "A08": "Bastard BKACE assay; three substrate structures match unique directed Rhea 2025 BKACE reactions; labels from the published panel",
    "A09": "Yang GT1 donor screen; exact UGT78D1 and UGT78D2 sequences and positive donor labels, with independently established kaempferol 3-O products",
    "A10": "Yang GT1 acceptor screen with named UDP-glucose standardized to KEGG C00029; single phenolic acceptor site; connectivity-level reaction and original product-ion grades",
    "A11": "HaloS Sub1A8 measured pool; literature-verified 6-bromotryptophan connectivity, with stereochemistry unspecified as in its assay input",
    "A12": "CATNIP expressed UniProt roster and two exact flavonoid products from the literature subset",
    "A13": "IRED diversification carbonyl screen; connectivity-only reductive amination; author FIA-MS hit labels",
    **{dataset: "Fisher–Lewis screen candidates; four individually characterized monobromination products from the supporting information; "
                "unassigned activities are outside the known-positive set" for dataset in HALOGENATION_PANELS},
}


def composition(side):
    mol = Chem.MolFromSmiles(side)
    return Counter(atom.GetAtomicNum() for atom in Chem.AddHs(mol).GetAtoms()), Chem.GetFormalCharge(mol)


def products(template, reagents, unspecified_center=None):
    candidates = set()
    for group in template.RunReactants(reagents):
        try:
            for mol in group:
                if unspecified_center is not None:
                    for atom in mol.GetAtoms():
                        if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") == unspecified_center:
                            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                Chem.SanitizeMol(mol)
        except ValueError:
            continue
        candidates.add(tuple(sorted(Chem.MolToSmiles(mol, isomericSmiles=True) for mol in group)))
    return candidates


@lru_cache(maxsize=None)
def hydrolysis(dataset, substrate):
    mol = Chem.MolFromSmiles(substrate)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return None
    if dataset == "A04":
        if len(mol.GetSubstructMatches(NITRILE)) != 1:
            return None
        choices = {(*result, "N") for result in products(NITRILE_HYDROLYSIS, (mol,))}
        left = f"{substrate}.O.O"
    else:
        choices = {result for result in products(ESTER_HYDROLYSIS, (mol,)) if NITROPHENOL in result}
        left = f"{substrate}.O"
    if len(choices) != 1:
        return None
    right = ".".join(next(iter(choices)))
    if composition(left) == composition(right):
        return directed(f"{left}>>{right}")
    return None


@lru_cache(maxsize=None)
def reductive_amination(carbonyl, amine):
    reagents = tuple(Chem.MolFromSmiles(s) for s in (carbonyl, amine))
    if any(mol is None or len(Chem.GetMolFrags(mol)) != 1 for mol in reagents):
        return None
    if len(reagents[0].GetSubstructMatches(CARBONYL)) != 1 or len(reagents[1].GetSubstructMatches(AMINE)) != 1:
        return None
    choices = products(AMINATION, reagents)
    if len(choices) != 1:
        return None
    product, = next(iter(choices))
    # H2 only balances reducing equivalents in this connectivity-level query.
    left, right = f"{carbonyl}.{amine}.[H][H]", f"{product}.O"
    if composition(left) == composition(right):
        return directed(f"{left}>>{right}")
    return None


def read_hydrolysis(dataset, assays, evidence):
    suffix, audit_name = {"A04": ("nitrilase_binary.csv", "a04_original_ordinal_readouts.csv"),
                          "A07": ("olea_binary.csv", "a07_original_activity_crosscheck.csv")}[dataset]
    member, = (name for name in assays.namelist() if name.startswith(dataset + "_") and name.endswith("/" + suffix))
    columns, observations = source_rows(assays, member)
    audit = list(records(evidence, AUDITS + audit_name))
    if dataset == "A04":
        vetted = {(row["source_smiles"], row["sequence_sha256"]): row["published_binary_label"] for row in audit
                  if row["source_sheet_agreement"] == "matches_available_source_maximum"}
    else:
        vetted = {int(row["frozen_csv_row"]): row for row in audit}
    for lineno, row in enumerate(observations, 2):
        substrate, seq = row["SUBSTRATES"], row["SEQ"]
        label = row[columns[-1]] == "1"
        if dataset == "A04":
            if vetted.get((substrate, digest(seq))) != row[columns[-1]]:
                continue
        else:
            checked = vetted[lineno]
            if digest(seq) != checked["curated_sequence_sha256"]:
                raise ValueError(f"A07 sequence audit mismatch at row {lineno}")
            if checked["curated_sequence_exactly_matches_author_fasta"] != "True":
                continue
            if (checked["assay_status"] == "detected") != label:
                raise ValueError(f"A07 label audit mismatch at row {lineno}")
        yield substrate, hydrolysis(dataset, substrate), seq, label


def read_amines(assays):
    base = "A13_IRED_RedAm/mendeley_v2/"
    _, sequences = source_rows(assays, base + "IRED_sequences_cavities.csv", ";")
    _, measurements = source_rows(assays, base + "div-screen_carbonyl.csv", ";")
    proteins = {row["enzyme"]: row["sequence"].strip().upper() for row in sequences}
    for row in measurements:
        seq = proteins.get(row["enzyme"], "")
        carbonyl, amine = row["carbonyl_SMILES"].strip(), row["amine_SMILES"].strip()
        if seq.isalpha() and carbonyl and amine:
            yield carbonyl + "||" + amine, reductive_amination(carbonyl, amine), seq, row["hit"].strip().lower() == "yes"


def gt_sequences(assays):
    fasta = assays.read(GT_RAW + "sequence_file.txt").decode("ascii").split(">")
    sequences = {}
    for record in fasta:
        if record.strip():
            name, *lines = record.splitlines()
            sequences[name.strip().upper()] = "".join(lines).upper().removesuffix("*")
    return sequences


def gt_book(assays, name):
    return closing(openpyxl.load_workbook(BytesIO(assays.read(GT_RAW + name)), read_only=True, data_only=True))


def verified_udp_glucose():
    molecule = Chem.MolFromSmiles(UDP_GLUCOSE)
    if Chem.MolToInchiKey(molecule) != "HSCJRCZFDFQWRP-JZMIEXBBSA-N":
        raise ValueError("UDP-glucose identity differs from KEGG C00029")
    return molecule


def read_glucosylation(assays):
    sequences = gt_sequences(assays)
    donor = verified_udp_glucose()
    member, = (name for name in assays.namelist() if name.startswith("A10_") and name.endswith("gt_acceptors_chiral_binary.csv"))
    columns, processed = source_rows(assays, member)
    recorded = defaultdict(dict)
    for row in processed:
        raw = row["SUBSTRATES"]
        recorded[raw][row["SEQ"]] = row[columns[-1]]
    by_structure = defaultdict(list)
    for raw in recorded:
        by_structure[Chem.MolToSmiles(Chem.MolFromSmiles(raw))].append(raw)
    with gt_book(assays, "gt_acceptor_data.xlsx") as book:
        headers, *rows = book.active.values
    for number, name, raw, *grades in rows:
        if number not in A10_ACCEPTORS:
            continue
        acceptor = Chem.MolFromSmiles(raw)
        hydroxyls = [atom for atom in acceptor.GetAtoms() if atom.GetSymbol() == "O" and atom.GetTotalNumHs()]
        if len(hydroxyls) != 1 or len(acceptor.GetSubstructMatches(PHENOL)) != 1:
            raise ValueError(f"{name} no longer has a unique phenolic hydroxyl")
        target, = by_structure[Chem.MolToSmiles(acceptor)]
        left = f"{UDP_GLUCOSE}.{target}"
        options = products(GLUCOSYLATION, (donor, acceptor), unspecified_center=1)
        right = ".".join(next(iter(options))) if len(options) == 1 else None
        reaction = directed(f"{left}>>{right}") if right and composition(left) == composition(right) else None
        if not reaction:
            raise ValueError(f"No unambiguous balanced glucosylation query for {name}")
        for enzyme, grade in zip(headers[3:], grades, strict=True):
            if grade not in {1, 2, 3}:
                continue
            sequence = sequences[enzyme.upper()]
            detected = grade in {2, 3}
            if recorded[target].get(sequence) != str(int(detected)):
                raise ValueError(f"Author and curated activity disagree for {name}, {enzyme}")
            yield target, reaction, sequence, detected


def read_confirmed_donors(assays):
    sequences = gt_sequences(assays)
    with gt_book(assays, "gt_acceptor_data.xlsx") as book:
        acceptor, = [row[2] for row in book.active.values if row[0] == 23 and row[1] == "Kaempferol"]
    with gt_book(assays, "gt_donor_data.xlsx") as book:
        headers, *rows = book["fixed"].values
    donors = {row[0]: row[1:] for row in rows if row[0] in {"UDPGlc", "UDPRha"}}
    member = "A09_Glycosyltransferase_donors/goldman_processed/gt_donors_chiral_binary.csv"
    columns, table = source_rows(assays, member)
    uncharger = rdMolStandardize.Uncharger()

    def neutral(raw):
        return Chem.MolToSmiles(uncharger.uncharge(Chem.MolFromSmiles(raw)), isomericSmiles=True)

    recorded = defaultdict(dict)
    for row in table:
        recorded[neutral(row["SUBSTRATES"])][row["SEQ"]] = row[columns[-1]]
    with ZipFile(HISTORY) as archive:
        rhamnose, = [row for row in records(archive, "dataset/RHEA/2025-02-05/rhea_rxn2uids.csv")
                     if row["RHEA_ID"] == "61165" and row["UniprotID"] == "Q9S9P6"]
        glucose_sequences = {row["sequence"] for row in records(archive, HISTORICAL_TABLE)
                             if row["MASTER_ID"] == "61180" and row["UniprotID"] == "Q9LFJ8"}
    rhamnose_rxn = directed(rhamnose["CANO_RXN_SMILES"])
    left, right = rhamnose_rxn.split(">>")
    udp, = [smi for smi in right.split(".") if Chem.MolToInchiKey(Chem.MolFromSmiles(smi)) ==
            "XCCTYIAWTASOJW-XVFCMESISA-N"]
    if Chem.MolToInchiKey(Chem.MolFromSmiles(ASTRAGALIN)) != "JPUKWEQWGBDDQB-QSOFNFLRSA-N":
        raise ValueError("Kaempferol glucoside identity differs from KEGG C12249")
    acceptor = neutral(acceptor)
    rhamnose_donor, = [smi for smi in left.split(".") if Chem.MolToInchiKey(Chem.MolFromSmiles(smi)) ==
                      "DRDCJEIZVLVWNC-SLBWPEPYSA-N"]
    true_donors = {"UDPRha": rhamnose_donor, "UDPGlc": Chem.MolToSmiles(verified_udp_glucose())}
    confirmed_sequences = {"UDPRha": {rhamnose["sequence"]}, "UDPGlc": glucose_sequences}
    for donor, enzyme in (("UDPRha", "UGT78D1"), ("UDPGlc", "UGT78D2")):
        raw, *grades = donors[donor]
        sugar = true_donors[donor]
        original = recorded[neutral(raw)]
        reactants = f"{sugar}.{acceptor}"
        reaction = rhamnose_rxn if donor == "UDPRha" else directed(f"{reactants}>>{ASTRAGALIN}.{udp}")
        before, after = reaction.split(">>")
        if set(before.split(".")) != {sugar, acceptor} or composition(reactants) != composition(after):
            raise ValueError(f"Unbalanced or inconsistent A09 reaction for {donor}")
        confirmed = sequences[enzyme]
        if confirmed not in confirmed_sequences[donor] or original.get(confirmed) != "1":
            raise ValueError(f"A09 missing the verified {enzyme} sequence and positive donor observation")
        for name, grade in zip(headers[2:], grades, strict=True):
            if grade not in {1, 2, 3}:
                continue
            sequence = sequences[name.upper()]
            observed = original.get(sequence)
            if observed is None:
                continue
            if observed != str(int(grade in {2, 3})):
                raise ValueError(f"A09 donor grade disagrees with the original table: {donor} {name}")
            yield acceptor, reaction, sequence, sequence == confirmed


def read_confirmed_halogenation(assays, dataset):
    names = {row[0]: row[1] for row in sheet(assays, "cdx_to_smiles.xlsx") if row[0] in LEWIS_CONFIRMED_PRODUCTS}
    soluble = {str(row[0]).strip() for row in sheet(assays, "soluble_protein_ids.xlsx") if row[0]}
    identified = defaultdict(set)
    for _, _, construct, sequence, *_ in sheet(assays, "si_005.xlsx"):
        key = str(construct).strip()
        if key in soluble and sequence:
            identified[key].add(str(sequence).strip().upper())
    if any(len(identified[key]) != 1 for key in soluble):
        raise ValueError("A soluble construct has no unique verified sequence")
    roster = {key: next(iter(sequences)) for key, sequences in identified.items()}
    pools = {name: set(roster.values()) for name in names}
    if dataset == "A05":
        member, = (name for name in assays.namelist() if name.startswith("A05_") and name.endswith("_binary.csv"))
        _, processed = source_rows(assays, member)
        pools = defaultdict(set)
        structures = {Chem.MolToSmiles(Chem.MolFromSmiles(raw)): name for name, raw in names.items()}
        for raw in {row["SUBSTRATES"] for row in processed}:
            mol = Chem.MolFromSmiles(raw)
            if mol is not None and (name := structures.get(Chem.MolToSmiles(mol))):
                pools[name].update(row["SEQ"] for row in processed if row["SUBSTRATES"] == raw)
    for name, products_by_construct in LEWIS_CONFIRMED_PRODUCTS.items():
        organic_substrate = names[name]
        for construct, product in products_by_construct.items():
            reaction = directed(f"{organic_substrate}>>{product}")
            substrate_atoms = composition(organic_substrate)[0]
            product_atoms = composition(product)[0]
            # The isolated product differs by replacing one hydrogen with bromine.
            if (not reaction or product_atoms - substrate_atoms != Counter({35: 1}) or
                    substrate_atoms - product_atoms != Counter({1: 1}) or roster[construct] not in pools[name]):
                raise ValueError(f"Inconsistent author product or construct for {name} {construct}")
            for sequence in sorted(pools[name]):
                yield organic_substrate, reaction, sequence, sequence == roster[construct]


@lru_cache(maxsize=1)
def tryptophan_chlorination():
    with ZipFile(HISTORY) as archive:
        target, = [row for row in records(archive, "dataset/RHEA/2025-02-05/rhea_rxn2uids.csv")
                   if row["RHEA_ID"] == "26495" and row["UniprotID"] == "Q8KHZ8"]
        reference, = [row for row in records(archive, HISTORICAL_TABLE)
                      if row["MASTER_ID"] == "26494" and row["UniprotID"] == "P95480"]
    reaction = directed(target["CANO_RXN_SMILES"])
    if reaction is None or directed(reference["CANO_RXN_SMILES"]) != reaction:
        raise ValueError("Tryptophan chlorination target and historical reference disagree")
    return reaction, target["sequence"], reference["sequence"]


def read_tryptophan_chlorination(assays):
    substrate, = [row[1] for row in sheet(assays, "cdx_to_smiles.xlsx") if row[0] == "L-Trp"]
    reaction, confirmed, _ = tryptophan_chlorination()
    member = "A06_Halogenase_chlorination/goldman_processed/halogenase_NaCl_binary.csv"
    columns, table = source_rows(assays, member)
    labels = {row["SEQ"]: row[columns[-1]] for row in table if row["SUBSTRATES"] == substrate}
    construct, = [row[3] for row in sheet(assays, "si_005.xlsx") if row[2] == "RebH"]
    if construct != confirmed or labels.get(confirmed) != "1":
        raise ValueError("The assayed RebH sequence and activity must match the curated positive")
    for sequence in sorted(labels):
        yield substrate, reaction, sequence, sequence == confirmed


@lru_cache(maxsize=1)
def halos_reference():
    with ZipFile(HISTORY) as archive:
        entries = {row["UniprotID"]: row["sequence"] for row in records(archive, "dataset/RHEA/2025-02-05/all_enzymes.csv")
                   if row["UniprotID"] in {"A1E280", "E9P162"}}
    if set(entries) != {"A1E280", "E9P162"}:
        raise ValueError("Incomplete published Thal and SttH sequence records")
    return entries


def read_halos_bromination(assays):
    # HaloS Fig. S30 reports the assay signal. The specific product connectivity
    # is supported by DOI 10.1038/s41467-024-47387-1 and PMID 21424165.
    base = "A11_HaloS/experiment/"
    _, enzymes = source_rows(assays, base + "enzymes.csv")
    _, labels = source_rows(assays, base + "experiment_label.csv")
    _, id_rows = source_rows(assays, base + "id.csv")
    _, data_rows = source_rows(assays, base + "data.csv")
    _, reactions = source_rows(assays, base + "reactions.csv")
    index, = {int(data["reaction"]) for ids, data in zip(id_rows, data_rows, strict=True)
              if ids["reaction"] == "Sub1A8"}
    substrate = reactions[index]["substrates"]
    if Chem.MolToInchiKey(Chem.MolFromSmiles(substrate)).split("-")[0] != "QIVBCDIJIAJPQS":
        raise ValueError("HaloS Sub1A8 no longer matches tryptophan connectivity")
    # PubChem 9856996, projected to connectivity to match the original input.
    product = "c1cc2c(cc1Br)[nH]cc2CC(C(=O)O)N"
    reaction = directed(f"{substrate}>>{product}")
    sequences = {row["uniprots"]: row["sequences"] for row in enzymes}
    measured = {row["enzyme"]: row["label"] for row in labels if row["substrate"] == "Sub1A8"}
    if (sequences["A1E280"] != halos_reference()["A1E280"] or
            digest(sequences["5LV9"]) != "20cc7f295c558f76e1ac42a7c0bfcfda0355e1077443121b33f7611d14294bfd" or
            any(measured[key] != "1" for key in ("A1E280", "5LV9"))):
        raise ValueError("HaloS measured positives disagree with Thal or PDB 5LV9 sequence evidence")
    for key, label in measured.items():
        if label in {"0", "1"}:
            yield substrate, reaction, sequences[key], key in {"A1E280", "5LV9"}


def read_catnip_literature():
    proteins, reactions = literature_scope()
    for reaction, (substrate, positive, _, _) in reactions.items():
        for key, sequence in proteins.items():
            yield substrate, reaction, sequence, key == positive


def read_bkace(assays, evidence):
    member = "A08_BKACE/goldman_processed/duf_binary.csv"
    columns, table = source_rows(assays, member)
    audit = list(records(evidence, AUDITS + "a08_bkace_panel_reconciliation.csv"))
    excluded = {row["aligned_sequence_sha256"] for row in audit
                if row["publisher_cloning_status"].lower() in {"not_cloned", "not cloned"}
                or row["clone_aa_field_status"] == "differs_from_alignment"}
    uncharger = rdMolStandardize.Uncharger()

    def neutral(smiles):
        mol = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(uncharger.uncharge(mol), isomericSmiles=True) if mol is not None else None

    substrates = {smiles: neutral(smiles) for smiles in {row["SUBSTRATES"] for row in table}}
    choices = defaultdict(set)
    with ZipFile(HISTORY) as archive:
        for row in records(archive, "dataset/RHEA/2025-02-05/rhea_rxn2uids.csv"):
            codes = set(re.findall(r"\d+\.\d+\.\d+\.\d+", row.get("EC number", ""))) & BKACE
            if not codes or not (reaction := directed(row["CANO_RXN_SMILES"])):
                continue
            possible = {neutral(smiles) for smiles in reaction.split(">>")[0].split(".")}
            for smiles, key in substrates.items():
                if key is not None and key in possible:
                    choices[smiles].add(reaction)
    for row in table:
        smiles, seq = row["SUBSTRATES"], row["SEQ"]
        compatible = choices[smiles]
        if digest(seq) not in excluded:
            yield smiles, next(iter(compatible)) if len(compatible) == 1 else None, seq, row[columns[-1]] == "1"


def load_panel(dataset):
    proteins, reagents, labels = {}, defaultdict(set), defaultdict(lambda: defaultdict(set))
    with ZipFile(DATA / "测试集.zip") as assays, ZipFile(SOURCE_ZIP) as evidence:
        if dataset == "A13":
            inputs = read_amines(assays)
        elif dataset in HALOGENATION_PANELS:
            inputs = read_confirmed_halogenation(assays, dataset)
        elif dataset == "A06":
            inputs = read_tryptophan_chlorination(assays)
        elif dataset == "A09":
            inputs = read_confirmed_donors(assays)
        elif dataset == "A12":
            inputs = read_catnip_literature()
        elif dataset == "A10":
            inputs = read_glucosylation(assays)
        elif dataset == "A11":
            inputs = read_halos_bromination(assays)
        elif dataset == "A08":
            inputs = read_bkace(assays, evidence)
        else:
            inputs = read_hydrolysis(dataset, assays, evidence)
        observed = set()
        for substrate, reaction, seq, positive in inputs:
            observed.add(substrate)
            if reaction is None:
                continue
            key = digest(seq)
            proteins[key] = seq
            reagents[reaction].add(substrate)
            labels[reaction][key].add(positive)
    queries = {}
    for reaction, binary in sorted(labels.items()):
        pool = {key for key, values in binary.items() if len(values) == 1}
        positives = {key for key in pool if binary[key] == {True}}
        if positives:
            queries[reaction] = (pool, positives, sorted(reagents[reaction]))
    return proteins, queries, {"measured_substrate_queries": len(observed), "scored_reactions": len(queries),
                               "source": PROTOCOLS[dataset]}


def run(dataset, source):
    proteins, queries, receipt = load_panel(dataset)
    # Preserve the already-scored broad EC baselines on the original assay panels.
    for method in (("R1",) if dataset in SCOPED_BASELINES else ("R0", "R1")):
        evaluated = []
        for reaction, (pool, positives, labels) in queries.items():
            scores = scores_for(method, reaction, pool, source)
            if scores is not None:
                evaluated.append({"query": reaction, "source_substrates": labels,
                                  **rank_metrics(scores, positives, len(pool))})
        summarize(dataset, method, PROTOCOLS[dataset], evaluated)
    receipt.update(proteins=len(proteins), tested_pairs=sum(len(row[0]) for row in queries.values()))
    print(dataset, json.dumps(receipt), flush=True)
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="*", metavar="DATASET")
    args = parser.parse_args()
    selected = args.datasets or DATASETS
    if set(selected) - set(DATASETS):
        parser.error("Unknown reaction assay dataset")
    RDLogger.DisableLog("rdApp.*")
    source = history()
    manifest = ROOT / "manifests/assay_reaction_extensions.json"
    receipts = json.loads(manifest.read_text(encoding="utf-8")) if manifest.is_file() else {}
    with ThreadPoolExecutor(max_workers=len(selected)) as pool:
        jobs = {dataset: pool.submit(run, dataset, source) for dataset in selected}
        receipts.update({dataset: result.result() for dataset, result in jobs.items()})
    pending = manifest.with_suffix(".tmp")
    pending.write_text(json.dumps(receipts, indent=2) + "\n", encoding="utf-8")
    pending.replace(manifest)


if __name__ == "__main__":
    main()
