"""Run the verified upstream EzHit entry point with a selected encoder dtype."""

import os
import runpy
import sys
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
from uuid import uuid4


def resumable_forward(model, folder, torch, output_type):
    """Checkpoint the upstream encoder's unchanged hidden states by padded input batch."""
    forward = model.forward
    folder.mkdir(parents=True, exist_ok=True)

    def run(*args, **kwargs):
        if args or kwargs.keys() != {"input_ids", "attention_mask"}:
            return forward(*args, **kwargs)
        inputs = (kwargs["input_ids"], kwargs["attention_mask"])
        key = sha256()
        for tensor in inputs:
            key.update(str((tensor.shape, tensor.dtype)).encode("ascii"))
            key.update(tensor.detach().contiguous().cpu().numpy().tobytes())
        path = folder / f"{key.hexdigest()}.pt"
        if path.is_file():
            hidden = torch.load(path, map_location="cpu", weights_only=True)
            if (not isinstance(hidden, torch.Tensor) or hidden.shape[:2] != inputs[0].shape
                    or hidden.ndim != 3 or hidden.shape[-1] != model.config.d_model
                    or not hidden.is_floating_point() or not hidden.isfinite().all()):
                raise ValueError(f"Invalid ProtT5 batch checkpoint: {path.name}")
            return output_type(last_hidden_state=hidden)
        output = forward(**kwargs)
        hidden = output.last_hidden_state.detach().cpu()
        if hidden.isfinite().all():
            partial = folder / f".{uuid4().hex}.part"
            try:
                torch.save(hidden, partial)
                partial.replace(path)
            finally:
                partial.unlink(missing_ok=True)
        return output

    return run


def main():
    precision, cpu_fp32_linear, script, *arguments = sys.argv[1:]
    import torch
    from transformers import T5Config, T5EncoderModel
    from transformers.modeling_outputs import BaseModelOutput

    original = T5EncoderModel.from_pretrained
    linear = torch.nn.functional.linear
    completed = 0
    cache = os.environ.get("ENZYME_MINER_EZHIT_CACHE")
    cache_input = os.environ.get("ENZYME_MINER_EZHIT_NAMESPACE")
    offload = os.environ.get("ENZYME_MINER_EZHIT_OFFLOAD")

    def batch_done(_module, _inputs, _output):
        nonlocal completed
        completed += 1
        print(f"[ProtT5] encoded batch {completed}", flush=True)

    def load(*args, **kwargs):
        kwargs["dtype"] = getattr(torch, precision)
        kwargs.pop("torch_dtype", None)
        if offload:
            config = T5Config.from_pretrained(args[0], local_files_only=True)
            kwargs["device_map"] = {"shared": "cpu", "encoder.embed_tokens": "cpu", "encoder.final_layer_norm": "cpu",
                                    **{f"encoder.block.{index}": "disk" for index in range(config.num_layers)}}
            kwargs["offload_folder"] = offload
        model = original(*args, **kwargs)
        if offload:
            def keep_dispatched(device):
                if torch.device(device).type != "cpu":
                    raise ValueError("Disk-offloaded encoder was prepared for the CPU")
                return model

            model.to = keep_dispatched
        if cache:
            import transformers

            runtime = (cache_input, torch.__version__, transformers.__version__, torch.backends.cpu.get_cpu_capability(), torch.get_num_threads(),
                       torch.get_num_interop_threads(), sys.platform)
            namespace = sha256(repr(runtime).encode("utf-8")).hexdigest()
            model.forward = resumable_forward(model, Path(cache) / namespace, torch, BaseModelOutput)
        model.register_forward_hook(batch_done)
        return model

    def cpu_linear(inputs, weight, bias=None):
        if inputs.device.type == "cpu" and inputs.dtype == weight.dtype == torch.float16:
            output = linear(inputs.float(), weight.float(), bias.float() if bias is not None else None)
            return output.to(inputs.dtype)
        return linear(inputs, weight, bias)

    sys.path.insert(0, str(Path(script).parent))
    sys.argv = [script, *arguments]
    with ExitStack() as stack:
        stack.enter_context(patch.object(T5EncoderModel, "from_pretrained", side_effect=load))
        if cpu_fp32_linear == "1":
            stack.enter_context(patch.object(torch.nn.functional, "linear", cpu_linear))
        runpy.run_path(script, run_name="__main__")


if __name__ == "__main__":
    main()
