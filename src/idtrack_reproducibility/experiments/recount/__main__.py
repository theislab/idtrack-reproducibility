"""`python -m idtrack_reproducibility.experiments.recount <step>`: the same command line as `cli.py`."""
import sys

from idtrack_reproducibility.experiments.recount.cli import main

sys.exit(main())
