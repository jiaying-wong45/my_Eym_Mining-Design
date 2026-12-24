"""Reconstruct coordinates for close, naturally occurring sequence homologs."""

import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from difflib import SequenceMatcher
from importlib.util import find_spec
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from .seeds import global_alignment
from .sources import RAW, ROOT, digest, write_json

RESIDUE_CODES = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    strict=True,
))
THREE_TO_ONE = {code: residue for residue, code in RESIDUE_CODES.items()}
BACKBONE = {"N", "CA", "C", "O"}
MIN_IDENTITY = 0.70
MIN_ANCHORED_COVERAGE = 0.92
MAX_GAP = 8
METHOD_VERSION = "pdbfixer-openmm-2"
BACKBONE_METHOD_VERSION = "pdbfixer-openmm-backbone-2"
MIN_BACKBONE_IDENTITY = 0.40
MIN_BACKBONE_COVERAGE = 0.86
MAX_BACKBONE_GAP = 16
TEMPLATE_STATUS_LABELS = {
    "no_template": "本地建模缺少序列相似度和主链覆盖率足够的模板",
    "no_region": "未找到相似且有连续主链坐标的局部模板",
    "not_configured": "本地建模环境尚未配置",
    "unsupported_sequence": "本地建模遇到非标准残基",
    "prediction_failed": "本地坐标重建失败",
    "unusable_model": "本地模型未通过全序列或坐标连续性校验",
}


@dataclass(frozen=True)
class Template:
    sequence: str
    source: dict
    atoms: dict


def worker_python():
    if configured := os.getenv("ENZYME_MINER_TEMPLATE_PYTHON"):
        path = Path(configured)
        return str(path) if path.is_file() else None
    environment = ROOT / "data" / "tools" / "template_model_env"
    path = environment / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    if path.is_file():
        return str(path)
    if find_spec("openmm") and find_spec("pdbfixer"):
        return sys.executable
    return None


def read_template(sequence, source, positions):
    path = RAW / source["file"]
    if path.suffix.lower() != ".pdb":
        return None
    try:
        if digest(path) != source["sha256"]:
            return None
        lines = path.read_text(encoding="ascii", errors="replace").splitlines()
    except OSError:
        return None
    return template_from_pdb(sequence, source, positions, lines)


def template_from_pdb(sequence, source, positions, lines):
    chain = source["chain"] if source["chain"] != "空白链" else " "
    residues = {}
    for line in lines:
        if line.startswith("ENDMDL"):
            break
        if (not line.startswith("ATOM  ") or line[21:22] != chain or line[16:17] not in {" ", "A"}
                or line[17:20] not in THREE_TO_ONE or line[76:78].strip() in {"H", "D"}):
            continue
        name = line[12:16].strip()
        if name == "OXT":
            continue
        try:
            if not all(math.isfinite(float(line[index:index + 8])) for index in (30, 38, 46)):
                continue
        except ValueError:
            continue
        residues.setdefault(line[22:27], {}).setdefault(name, line)
    observed = [atoms for atoms in residues.values() if "CA" in atoms]
    symbols = "".join(THREE_TO_ONE[atoms["CA"][17:20]] for atoms in observed)
    start = source["residue_start"] if source.get("partial") else 1
    stop = source["residue_end"] if source.get("partial") else len(sequence)
    matched = SequenceMatcher(None, sequence[start - 1:stop], symbols, autojunk=False).get_matching_blocks()
    allowed = set(positions)
    atoms = {
        block.a + offset + start: observed[block.b + offset]
        for block in matched for offset in range(block.size)
        if block.a + offset + start in allowed and BACKBONE <= observed[block.b + offset].keys()
    }
    return Template(sequence, source, atoms) if atoms else None


def alpha_carbon_distance(left, right):
    return math.dist(
        [float(left[index:index + 8]) for index in (30, 38, 46)],
        [float(right[index:index + 8]) for index in (30, 38, 46)],
    )


def template_options(sequence, templates):
    options = []
    for template in templates:
        if len(template.atoms) < len(sequence) * MIN_BACKBONE_COVERAGE:
            continue
        alignment = global_alignment(template.sequence, sequence, template.atoms)
        identity = alignment["identity"]
        if identity < MIN_BACKBONE_IDENTITY:
            continue
        mapped = {target: origin for origin, target in alignment["mapped_positions"].items()}
        rebuild = set()
        for target, origin in mapped.items():
            neighbor = mapped.get(target + 1)
            if neighbor is None:
                continue
            distance = alpha_carbon_distance(template.atoms[origin]["CA"], template.atoms[neighbor]["CA"])
            if not 2.5 < distance < 4.6:
                rebuild.update(range(target - 1, target + 3))
        mapped = {target: origin for target, origin in mapped.items() if target not in rebuild}
        coverage = len(mapped) / len(sequence)
        ordered = [0, *sorted(mapped), len(sequence) + 1]
        gap = max(b - a - 1 for a, b in zip(ordered, ordered[1:]))
        if coverage < MIN_BACKBONE_COVERAGE or gap > MAX_BACKBONE_GAP:
            continue
        length_ratio = min(len(sequence), len(template.sequence)) / max(len(sequence), len(template.sequence))
        close = (identity >= MIN_IDENTITY and coverage >= MIN_ANCHORED_COVERAGE
                 and length_ratio >= MIN_ANCHORED_COVERAGE and gap <= MAX_GAP)
        options.append((template, mapped, identity, coverage, gap, close))
    return sorted(options, key=lambda option: (option[5], option[4] <= MAX_GAP,
                                               option[2] * option[3], option[3], -option[4]), reverse=True)


def write_target_backbone(path, sequence, template, mapping, *, backbone_only=False):
    atoms = []
    for target, origin in sorted(mapping.items()):
        target_code = RESIDUE_CODES[sequence[target - 1]]
        same_residue = sequence[target - 1] == template.sequence[origin - 1]
        for atom, line in template.atoms[origin].items():
            if atom in BACKBONE or (same_residue and not backbone_only):
                atoms.append(f"ATOM  {len(atoms) + 1:5d}{line[11:16]} {target_code} A{target:4d} {line[27:]}")
    path.write_text("\n".join([*atoms, "TER", "END", ""]), encoding="ascii")


def reconstruct(sequence, templates, python):
    if not sequence or not set(sequence) <= RESIDUE_CODES.keys():
        return None, "unsupported_sequence"
    if not (choices := template_options(sequence, templates)):
        return None, "no_template"
    for template, mapping, identity, coverage, _, close in choices:
        if not close:
            break
        saved, _ = reconstruct_with_template(sequence, template, mapping, identity, coverage, None)
        if saved:
            return saved, "available"
    status = "prediction_failed"
    for template, mapping, identity, coverage, _, _ in choices[:5]:
        saved, status = reconstruct_with_template(sequence, template, mapping, identity, coverage, python,
                                                  backbone_only=True)
        if saved:
            return saved, status
    return None, status


def reconstruct_region(sequence, templates, python, minimum_residues):
    choices = []
    for template in templates:
        mapped = global_alignment(template.sequence, sequence, template.atoms)["mapped_positions"]
        pairs = sorted(mapped.items())
        # A switch in either sequence's offset starts a different contiguous fragment.
        for _, region in groupby(enumerate(pairs), key=lambda row: (row[1][0] - row[0], row[1][1] - row[0])):
            aligned = [pair for _, pair in region]
            if len(aligned) < minimum_residues or len(aligned) == len(sequence):
                continue
            start, stop = aligned[0][1], aligned[-1][1]
            fragment = sequence[start - 1:stop]
            if not set(fragment) <= RESIDUE_CODES.keys():
                continue
            identity = sum(template.sequence[origin - 1] == sequence[target - 1] for origin, target in aligned) / len(aligned)
            if identity < MIN_BACKBONE_IDENTITY:
                continue
            mapping = {target - start + 1: origin for origin, target in aligned}
            choices.append((len(aligned) * identity, identity, start, fragment, mapping, template))
    status = "no_region"
    for _, identity, start, fragment, mapping, template in sorted(choices, key=lambda option: option[:2], reverse=True)[:3]:
        saved, status = reconstruct_with_template(fragment, template, mapping, identity, 1.0, python,
                                                  backbone_only=True, regional=True)
        if saved:
            return (*saved, start, start + len(fragment) - 1), status
    return None, status


def cached_model(sequence):
    key = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    folder = RAW / "template_models"
    try:
        index = json.loads((folder / "by_sequence" / f"{key}.json").read_text(encoding="utf-8"))
        name = index["file"]
        if not isinstance(name, str) or Path(name).name != name or not name.endswith(".pdb"):
            return None
        path = folder / name
        metadata = json.loads(path.with_suffix(".pdb.meta.json").read_text(encoding="utf-8"))
        if (metadata["sequence_sha256"] == key and metadata["template_dependent"] is True
                and metadata["method_version"] in {METHOD_VERSION, BACKBONE_METHOD_VERSION}
                and metadata["sha256"] == digest(path)):
            return path, metadata
    except (OSError, ValueError, KeyError, TypeError):
        return None
    return None


def remember_model(sequence, path, metadata):
    def quality(row):
        return row["template_sequence_identity"] * row["template_backbone_coverage"], not row["backbone_only"]

    prior = cached_model(sequence)
    if prior is None or quality(metadata) > quality(prior[1]):
        write_json(path.parent / "by_sequence" / f"{metadata['sequence_sha256']}.json", {"file": path.name})


def reconstruct_with_template(sequence, template, mapping, identity, coverage, python, *, backbone_only=False,
                              regional=False):
    target_key = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    source = template.source
    method = BACKBONE_METHOD_VERSION if backbone_only else METHOD_VERSION
    key_material = f"{method}:{target_key}:{source['sha256']}:{source['chain']}"
    if regional:
        key_material += f":region:{source.get('target_accession')}:{sorted(mapping.items())}"
    key = hashlib.sha256(key_material.encode()).hexdigest()
    folder = RAW / "template_models"
    path = folder / f"{key}.pdb"
    receipt = path.with_suffix(".pdb.meta.json")
    rejection = path.with_suffix(".geometry_rejected.json")
    staged = path.with_name(f".{path.name}.{uuid4().hex}.part")
    try:
        metadata = json.loads(receipt.read_text(encoding="utf-8"))
        if metadata["sequence_sha256"] == target_key and metadata["sha256"] == digest(path):
            if not regional:
                remember_model(sequence, path, metadata)
            return (path, metadata), "available"
    except (OSError, ValueError, KeyError, TypeError):
        pass
    if rejection.is_file():
        return None, "unusable_model"
    if not python:
        return None, "not_configured"
    try:
        folder.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=folder) as temp:
            draft = Path(temp) / "backbone.pdb"
            output = Path(temp) / "modeled.pdb"
            write_target_backbone(draft, sequence, template, mapping, backbone_only=backbone_only)
            worker = Path(__file__).with_name("template_worker.py")
            args = [python, str(worker), str(draft), str(output)]
            if backbone_only:
                args.append("--backbone-only")
            process = subprocess.run(
                args, input=sequence, encoding="ascii", errors="replace",
                capture_output=True, timeout=100, check=False,
                env={**os.environ, "OPENMM_CPU_THREADS": "1"},
            )
            if process.returncode or not output.is_file():
                if process.returncode == 3:
                    write_json(rejection, {"sequence_sha256": target_key, "method_version": method})
                    return None, "unusable_model"
                return None, "prediction_failed"
            metadata = {
                "type": "PDBFixer/OpenMM 主链同源模型" if backbone_only else "PDBFixer/OpenMM 模板重建",
                "id": "local-" + key[:12],
                "file": f"{folder.name}/{path.name}", "sha256": digest(output), "sequence_sha256": target_key,
                "template": source["id"], "template_type": source["type"], "template_url": source.get("url"),
                "template_sequence_identity": identity, "template_backbone_coverage": coverage,
                "template_dependent": True, "backbone_only": backbone_only, "method_version": method,
            }
            if regional:
                metadata.update(type="PDBFixer/OpenMM 局部同源主链模型", template_accession=source.get("target_accession"))
            shutil.copyfile(output, staged)
            os.replace(staged, path)
            write_json(receipt, metadata)
            if not regional:
                remember_model(sequence, path, metadata)
            return (path, metadata), "available"
    except (OSError, subprocess.SubprocessError):
        return None, "prediction_failed"
    finally:
        staged.unlink(missing_ok=True)
