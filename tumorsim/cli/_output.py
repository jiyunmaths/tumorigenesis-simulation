"""Output directories that never silently replace an earlier run."""
from __future__ import annotations

from pathlib import Path


def prepare_output(out: Path, products: tuple[str, ...], overwrite: bool) -> Path:
    """Create `out` for a new run. If it already holds files this command writes (glob
    patterns in `products`), stop unless `overwrite` is set; with it, delete only those
    files, so a shorter rerun cannot leave stale figures beside the new results."""
    existing = sorted(p for pattern in products for p in out.glob(pattern)) if out.exists() else []
    if existing and not overwrite:
        raise SystemExit(f"{out}/ already holds results of an earlier run ({len(existing)} files, "
                         f"e.g. {existing[0].name}). Pass --overwrite to replace them, or "
                         f"--out to write somewhere else.")
    for p in existing:
        p.unlink()
    out.mkdir(parents=True, exist_ok=True)
    return out
