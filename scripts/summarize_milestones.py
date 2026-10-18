"""Table of milestone times across runs, grouped by run name without the seed.

    python -m scripts.summarize_milestones [outputs/evolution]
"""
from __future__ import annotations

import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from tumorsim.genotype import key_label

MILESTONES = ("APC-null cell", "APC-null crypt", "APC+KRAS cell", "adenoma", "carcinoma",
              "angiogenesis", "immune escape")


def main() -> None:
    root = Path(sys.argv[1] if len(sys.argv) > 1 else "outputs/evolution")
    groups: dict[str, list[Path]] = defaultdict(list)
    for run in sorted(root.glob("*_seed*")):
        if (run / "milestones.json").exists():
            groups[re.sub(r"_seed\d+", "", run.name)].append(run)   # keeps a _3d suffix

    header = f"{'runs':<28}{'n':>3}  " + "".join(f"{m:>24}" for m in MILESTONES)
    print("milestone day: median [min–max] (k/n runs that reached it)\n" + header)
    for name, runs in groups.items():
        times = {m: [] for m in MILESTONES}
        for run in runs:
            reached = json.loads((run / "milestones.json").read_text())
            for m in MILESTONES:
                if m in reached:
                    times[m].append(reached[m])
        cells = []
        for m in MILESTONES:
            t = times[m]
            cells.append(f"{np.median(t):5.1f} [{min(t):.1f}–{max(t):.1f}] {len(t)}/{len(runs)}"
                         if t else f"— 0/{len(runs)}")
        print(f"{name:<28}{len(runs):>3}  " + "".join(f"{c:>24}" for c in cells))

    print("\ndominant driver genotype at the end of each run:")
    for name, runs in groups.items():
        for run in runs:
            final = np.load(run / "timeseries.npz")["genotypes"][-1]
            key = int(np.argmax(final[1:]) + 1) if final[1:].any() else 0
            print(f"  {run.name:<36} {key_label(key)} ({final[key]} cells)")


if __name__ == "__main__":
    main()
