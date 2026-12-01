"""Extract numerical observations and reference identifiers from archived publications."""

import hashlib
import json
import re
from datetime import datetime
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET

from .sources import EPMC, RAW, ROOT, digest, valid, write_json

BENCHMARKS = ROOT / "data" / "benchmarks"


def fingerprint(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def record_existing_references():
    # Earlier connectivity checks acquired these files from the same Europe PMC URLs.
    for name, endpoint in (
        ("ctp.xml", "fullTextXML"),
        ("ctp_supp.zip", "supplementaryFiles"),
    ):
        path = RAW / name
        if not valid(path, path.suffix):
            continue
        metadata = RAW / f"{name}.meta.json"
        if metadata.exists():
            continue
        write_json(metadata, {
            "file": name, "requested_url": EPMC + "PMC10992187/" + endpoint,
            "retrieved_at": datetime.fromtimestamp(path.stat().st_mtime).astimezone().isoformat(timespec="seconds"),
            "bytes": path.stat().st_size, "sha256": digest(path), "license": "CC BY 4.0，附录依原论文",
            "release": None, "method": "curl 初始获取，本地格式和校验值复核",
        })


def extract_pen_sources():
    archive = RAW / "penicillin_supp.zip"
    names = {
        "penicillin_supp.pdf": "41467_2026_72466_MOESM1_ESM.pdf",
        "penicillin_source.xlsx": "41467_2026_72466_MOESM4_ESM.xlsx",
    }
    if not archive.is_file():
        return None
    source_meta = json.loads((RAW / (archive.name + ".meta.json")).read_text(encoding="utf-8"))
    if source_meta["sha256"] != digest(archive):
        raise ValueError("青霉素 G 补充文件存档校验失败。")
    with ZipFile(archive) as package:
        for local, original in names.items():
            path = RAW / local
            path.write_bytes(package.read(original))
            if not valid(path, path.suffix):
                raise ValueError(f"补充文件格式错误 {local}")
            write_json(RAW / f"{local}.meta.json", {
                **source_meta, "file": local, "bytes": path.stat().st_size, "sha256": digest(path),
                "archive_member": original, "archive_sha256": source_meta["sha256"],
            })
    return RAW / "penicillin_supp.pdf"


def pen_reference_sequences(pdf):
    from pypdf import PdfReader

    reader = PdfReader(pdf)
    text = "\n".join(reader.pages[index].extract_text() for index in (12, 13))
    sequences = {}
    for label, body in re.findall(r"(?m)^([^\r\n]+):\s*\nAmino acid sequence:\s*([A-Z\s*]+?)(?=Coding sequence:)", text):
        sequence = re.sub(r"[\s*]", "", body)
        if len(sequence) >= 100:
            sequences[label.strip()] = fingerprint(sequence)
    names = {
        "TabS": ("tabs", "TabS"),
        "Epimerase": ("epi", "Epi"),
        "PhlA": ("phla", "PhlA"),
        "caIPNS (S185R)": ("ipns", "caIPNS S185R"),
    }
    if any(label not in sequences for label in names):
        raise ValueError("补充材料的蛋白序列标签提取不完整。")
    return {
        step: [{
            "name": name, "sha256": sequences[label], "source": "Saha 等论文补充材料第 13–14 页",
            "note": "严格比较论文构建体的氨基酸序列，保留标签和变体差异。",
        }]
        for label, (step, name) in names.items()
    }


def ctp_observations():
    path = RAW / "ctp.xml"
    if not path.is_file():
        return []
    article = ET.parse(path)
    table = next(
        (element for element in article.findall(".//table-wrap")
         if " ".join(element.findtext("label", "").split()) == "Table 1"),
        None,
    )
    if table is None:
        raise ValueError("CTP 论文的表 1 未找到。")
    readings = []
    for row in table.findall(".//tbody/tr"):
        values = []
        for cell in row.findall("td"):
            parts = [cell.text or ""]
            for child in cell:
                if child.tag not in ("sup", "xref"):
                    parts.extend(child.itertext())
                parts.append(child.tail or "")
            values.append("".join(parts).strip())
        if len(values) >= 3:
            activity = re.search(r"([\d.]+)\s*±\s*([\d.]+)", values[2])
            if activity:
                readings.append({
                    "name": values[0], "organism": values[1], "value": float(activity[1]),
                    "error": float(activity[2]), "unit": "U/mg", "locator": "Table 1",
                    "doi": "10.1186/s40643-023-00724-6",
                })
    return readings


def main():
    record_existing_references()
    pdf = extract_pen_sources()
    references = {
        "ctp": {
            step: [{"name": name, "note": "论文参考来源已记录，本次未核验到精确构建体序列。"}]
            for step, name in {
                "cda": "SrCDA", "nk": "PtNK A220L/H252A", "umpk": "SlUMPK R117A",
                "ndk": "DaNDK", "ctps": "AaCTPS I19T/R34G/R262H", "ppk": "SlPPK",
            }.items()
        },
        "penicillin_g": pen_reference_sequences(pdf) if pdf else {},
    }
    if pdf:
        references["penicillin_g"]["ipns"].append({
            "name": "caIPNS S185R/R87L", "note": "末端基准双突变体，附录中该序列段记录的是单突变体。",
        })
    write_json(BENCHMARKS / "references.json", references)
    write_json(BENCHMARKS / "ctp_table_1.json", ctp_observations())


if __name__ == "__main__":
    main()
