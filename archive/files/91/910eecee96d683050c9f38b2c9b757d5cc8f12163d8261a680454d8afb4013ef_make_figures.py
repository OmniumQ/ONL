"""Regenerate ONL-centred publication graphics from recorded sources."""
from pathlib import Path
import runpy
runpy.run_path(str(Path(__file__).resolve().parents[1]/"figures/ucm/generate.py"), run_name="__main__")

runpy.run_path(str(Path(__file__).resolve().parent / "make_operations_R04.py"), run_name="__main__")
