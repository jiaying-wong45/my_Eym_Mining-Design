"""FP32 file-backed ProtT5 weights and upstream preprocessing."""

from pathlib import Path
import os
import tempfile

import torch

from .compatibility.inputs import read_json
from .sources import digest, write_json


def native_length(author, tokenizer, sequences, *, limit=None):
    lengths = [min(len(seq), limit) if limit is not None else len(seq) for seq in sequences]
    width = limit if limit is not None else max(lengths)
    values = [author.preprocess_seq_for_prott5(seq, max_len=width) for seq in sequences]
    result = tokenizer(values, return_tensors="pt", padding=True, truncation=False)
    if result["attention_mask"].sum(dim=1).tolist() != [length + 1 for length in lengths]:
        raise ValueError("ProtT5 token count does not match the residue count plus EOS")
    return dict(result)


def write_windows_fp32(source, output):
    """Read checkpoint storage in bounded blocks without PyTorch's Windows ZIP mapping."""
    from torch._subclasses.fake_tensor import FakeTensorMode

    with FakeTensorMode():
        state = torch.load(source, weights_only=True, map_location="cpu", mmap=True)
    entries = {}
    block_bytes = 4 * 1024 * 1024
    file_size = source.stat().st_size
    with source.open("rb") as stream:
        for key, weight in state.items():
            offset = getattr(weight.untyped_storage(), "_checkpoint_offset", None)
            size = weight.numel() * weight.element_size()
            if offset is None or not weight.is_contiguous() or weight.dtype != torch.float16:
                raise ValueError(f"Unsupported ProtT5 checkpoint storage for {key}")
            start = offset + weight.storage_offset() * weight.element_size()
            if start < 0 or start + size > file_size:
                raise ValueError(f"ProtT5 checkpoint storage is out of bounds for {key}")
            entries[key] = {"offset": output.tell() // 4, "shape": list(weight.shape), "count": weight.numel()}
            stream.seek(start)
            for position in range(0, size, block_bytes):
                length = min(block_bytes, size - position)
                data = bytearray(stream.read(length))
                if len(data) != length:
                    raise ValueError(f"Incomplete ProtT5 checkpoint storage for {key}")
                values = torch.frombuffer(data, dtype=weight.dtype).float().numpy()
                output.write(memoryview(values).cast("B"))
    return entries


def fp32_weights(source, cache, source_sha256):
    """Convert exact half-weight values to FP32 once, incrementally, on disk."""
    blob, receipt = cache / "weights.f32", cache / "weights.json"
    cache.mkdir(parents=True, exist_ok=True)
    if blob.is_file() and receipt.is_file():
        try:
            manifest = read_json(receipt)
            if (manifest["source_sha256"] == source_sha256 and blob.stat().st_size == manifest["bytes"]
                    and digest(blob) == manifest["sha256"]):
                return blob, manifest
        except (OSError, ValueError, KeyError):
            pass
    with tempfile.NamedTemporaryFile(dir=cache, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            if os.name == "nt":
                entries = write_windows_fp32(source, handle)
            else:
                entries = {}
                source_state = torch.load(source, weights_only=True, map_location="cpu", mmap=True)
                for key, weight in source_state.items():
                    entries[key] = {"offset": handle.tell() // 4, "shape": list(weight.shape), "count": weight.numel()}
                    weight.detach().float().contiguous().numpy().tofile(handle)
                del source_state
            handle.flush()
            os.fsync(handle.fileno())
        except BaseException:
            handle.close()
            temporary.unlink(missing_ok=True)
            raise
    try:
        temporary.replace(blob)
    finally:
        temporary.unlink(missing_ok=True)
    manifest = {"source_sha256": source_sha256, "bytes": blob.stat().st_size, "sha256": digest(blob), "tensors": entries}
    write_json(receipt, manifest)
    return blob, manifest


class FullEncoder:
    def __init__(self, author, model_dir, cache, expected_sha, device, *, max_protein_length=None, dtype=torch.float32):
        from transformers import T5Config, T5EncoderModel, T5Tokenizer

        folder = model_dir / "prott5"
        self.author = author
        self.device = torch.device(device)
        self.max_protein_length = max_protein_length
        self.dtype = dtype
        self.tokenizer = T5Tokenizer.from_pretrained(folder, do_lower_case=False, local_files_only=True)
        config = T5Config.from_pretrained(folder, local_files_only=True)
        with torch.device("meta"):
            self.model = T5EncoderModel(config)
        blob, manifest = fp32_weights(folder / "pytorch_model.bin", cache, expected_sha)
        # Inference never writes these weights. A shared file mapping avoids
        # charging Windows commit for a private view of the entire FP32 file.
        self.weights = torch.from_file(str(blob), shared=True, size=manifest["bytes"] // 4, dtype=torch.float32)
        state = {key: self.weights.narrow(0, item["offset"], item["count"]).view(item["shape"])
                 for key, item in manifest["tensors"].items()}
        self.model.load_state_dict(state, strict=True, assign=True)
        self.model.eval().to(device=self.device, dtype=self.dtype)
        self.cache_receipt = {"sha256": manifest["sha256"], "bytes": manifest["bytes"]}

    @torch.inference_mode()
    def encode(self, sequences):
        inputs = native_length(self.author, self.tokenizer, sequences, limit=self.max_protein_length)
        inputs = {key: value.to(self.device) for key, value in inputs.items()}
        with torch.autocast("cuda", dtype=torch.bfloat16, enabled=self.dtype == torch.bfloat16):
            output = self.model(**inputs)
        vectors = self.author.mean_pool_reps(output.last_hidden_state, inputs["attention_mask"]).detach().cpu()
        if vectors.dtype != torch.float32 or not bool(vectors.isfinite().all()):
            raise ValueError("Nonfinite or non-FP32 ProtT5 embedding")
        return vectors
