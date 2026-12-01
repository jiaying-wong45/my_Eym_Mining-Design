"""Read printed reaction equations with local Windows OCR."""

import json
import os
import re
import subprocess
import sys
import unicodedata
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image, ImageOps

from .reactions import split_reaction_arrows


def read_image_lines(data):
    if os.name != "nt":
        raise ValueError("当前运行环境未提供 Windows 图片识别，请手动填写反应式。")

    with TemporaryDirectory() as folder:
        path = Path(folder) / "reaction.png"
        try:
            with Image.open(BytesIO(data), formats=("PNG", "JPEG")) as source:
                if source.width * source.height > 25_000_000:
                    raise ValueError("图片像素过多，请裁剪到反应式区域后重试。")
                image = ImageOps.exif_transpose(source).convert("RGBA")
                image.thumbnail((3800, 3800), Image.Resampling.LANCZOS)
                image = Image.alpha_composite(Image.new("RGBA", image.size, "white"), image)
                image.convert("RGB").save(path)
        except (OSError, Image.DecompressionBombError) as error:
            raise ValueError("无法读取图片，请上传有效的 PNG 或 JPEG 文件。") from error

        bundled = Path(__file__).parent.parent / "data/tools/template_model_env/Scripts/python.exe"
        python = str(bundled) if bundled.is_file() else sys.executable
        script = Path(__file__).with_name("windows_ocr_worker.py")
        try:
            output = subprocess.run(
                [python, str(script), str(path.resolve())], capture_output=True, encoding="utf-8",
                errors="replace", timeout=20, creationflags=subprocess.CREATE_NO_WINDOW,
            )
            if output.returncode == 3:
                raise ValueError("当前运行环境缺少 Windows OCR 组件，请手动填写反应式。")
            output.check_returncode()
            lines = json.loads(output.stdout)
        except (OSError, subprocess.SubprocessError, json.JSONDecodeError) as error:
            raise ValueError("本地图片识别未完成，请尝试裁剪图片或手动填写反应式。") from error
        if lines is None:
            raise ValueError("Windows 尚无可用的 OCR 语言，请手动填写反应式。")
        return [restore_arrows(image, line) for line in lines]


def arrow_from_pixels(image, box):
    x, y, width, height = map(round, box)
    if width < 9 or height < 5 or width < 1.3 * height:
        return None
    gray = np.asarray(image.crop((x, max(0, y - height), x + width, min(image.height, y + 2 * height))).convert("L"),
                      dtype=np.int16)
    border = np.concatenate((gray[0], gray[-1], gray[:, 0], gray[:, -1]))
    contrast = np.abs(gray - np.median(border))
    ink = contrast > max(24, 0.45 * contrast.max())
    rows = np.flatnonzero(ink.any(axis=1))
    if not len(rows):
        return None
    ink = ink[rows[0]:rows[-1] + 1]
    height = len(ink)
    if not 5 <= height <= width / 1.3:
        return None
    shaft = np.flatnonzero(ink.sum(axis=1) >= 0.55 * width)
    if not len(shaft) or shaft[0] == 0 or shaft[-1] >= height - 1:
        return None
    upper, lower = ink[:shaft[0]], ink[shaft[-1] + 1:]
    edge = max(3, round(width * 0.4))
    left = all(side[:, :edge].sum() >= 2 and side[:, edge:].sum() <= side[:, :edge].sum() * 0.18
               for side in (upper, lower))
    right = all(side[:, -edge:].sum() >= 2 and side[:, :-edge].sum() <= side[:, -edge:].sum() * 0.18
                for side in (upper, lower))
    return "←" if left else "→" if right else None


def restore_arrows(image, line):
    words = [word["text"] for word in line["words"]]
    for index, word in enumerate(line["words"]):
        if word["text"] in {"一", "乛", "—", "–", "−", "-", "_"}:
            if arrow := arrow_from_pixels(image, word["box"]):
                words[index] = arrow
    return " ".join(words) if words else line["text"]


def reaction_lines(lines):
    matches = []
    for raw in lines:
        text = unicodedata.normalize("NFKC", raw).strip()
        text = re.sub(r"(?<=[\u3400-\u9fff])\s+(?=[\u3400-\u9fff])", "", text)
        text = re.sub(r"<\s*([=一—–−-])\s*>", lambda match: "<=>" if match[1] == "=" else "<->", text)
        text = re.sub(r"[一—–−-]\s*>", "->", text)
        text = re.sub(r"=\s*>", "=>", text)
        text = re.sub(r"<\s*[一—–−-]", "<-", text)
        parts = split_reaction_arrows(text)
        if len(parts) >= 3 and any(token != "=" for token in parts[1::2]) and all(p.strip() for p in parts[::2]):
            matches.append(text)
    return list(dict.fromkeys(matches))
