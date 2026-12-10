"""Local web GUI to run, pause, step and reset a simulation.

    tumorsim-gui [--port 8765]     (or: python -m scripts.gui)
"""
from __future__ import annotations

import argparse

from tumorsim.gui.server import serve


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--host", default="127.0.0.1", help="use 0.0.0.0 to allow other machines")
    args = ap.parse_args()
    serve(args.port, args.host)


if __name__ == "__main__":
    main()
