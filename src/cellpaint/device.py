"""Optional GPU support. The 52-well main task needs no training; this is for models trained on the
public reference sets (LINCS cpg0004, JUMP cpg0016) in the bonus block. Install torch separately:
https://pytorch.org/get-started/locally/ (pick the CUDA build that matches your driver)."""
from __future__ import annotations


def get_device(prefer: str = "cuda") -> str:
    try:
        import torch
    except ImportError:
        return "cpu"
    if prefer == "cuda" and torch.cuda.is_available():
        return "cuda"
    if prefer in ("cuda", "mps") and getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def describe() -> str:
    try:
        import torch
    except ImportError:
        return "torch not installed: running on CPU (numpy/scikit-learn only)"
    if torch.cuda.is_available():
        return f"CUDA {torch.version.cuda}, GPU: {torch.cuda.get_device_name(0)}"
    return f"torch {torch.__version__}, no CUDA device: CPU"
