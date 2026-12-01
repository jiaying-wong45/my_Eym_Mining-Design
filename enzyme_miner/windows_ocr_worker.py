"""Run the installed Windows OCR language engine in the local worker."""

import asyncio
import json
import sys
from pathlib import Path


async def recognize_image(path):
    from winrt.windows.graphics.imaging import BitmapDecoder
    from winrt.windows.media.ocr import OcrEngine
    from winrt.windows.storage import StorageFile

    engine = OcrEngine.try_create_from_user_profile_languages()
    if engine is None:
        return None
    file = await StorageFile.get_file_from_path_async(str(path))
    with await file.open_read_async() as stream:
        decoder = await BitmapDecoder.create_async(stream)
        with await decoder.get_software_bitmap_async() as bitmap:
            result = await engine.recognize_async(bitmap)
            return [
                {"text": line.text, "words": [
                    {"text": word.text, "box": [word.bounding_rect.x, word.bounding_rect.y,
                                               word.bounding_rect.width, word.bounding_rect.height]}
                    for word in line.words
                ]} for line in result.lines
            ]


if __name__ == "__main__":
    packages = Path(__file__).resolve().parents[1] / "data/tools/reaction_ocr"
    if packages.is_dir():
        sys.path.insert(0, str(packages))
    try:
        lines = asyncio.run(recognize_image(Path(sys.argv[1])))
    except ImportError:
        sys.exit(3)
    print(json.dumps(lines))
