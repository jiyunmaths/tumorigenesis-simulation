"""Shim for `python -m scripts.gui`; the command lives in `tumorsim.cli.gui` and is
installed as `tumorsim-gui`."""
from tumorsim.cli.gui import *  # noqa: F401,F403
from tumorsim.cli.gui import main

if __name__ == "__main__":
    main()
