"""Shim for `python -m scripts.run_homeostasis`; the command lives in `tumorsim.cli.run_homeostasis` and is
installed as `tumorsim-homeostasis`."""
from tumorsim.cli.run_homeostasis import *  # noqa: F401,F403
from tumorsim.cli.run_homeostasis import main

if __name__ == "__main__":
    main()
