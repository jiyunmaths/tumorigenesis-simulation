"""Shim for `python -m scripts.run_evolution`; the command lives in `tumorsim.cli.run_evolution` and is
installed as `tumorsim-evolution`."""
from tumorsim.cli.run_evolution import *  # noqa: F401,F403
from tumorsim.cli.run_evolution import main

if __name__ == "__main__":
    main()
