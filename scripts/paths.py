"""Keep regenerated outputs separate from the reference evidence."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "evidence"
OUTPUT = Path(os.environ.get("CKKSOPT_RESULTS") or ROOT / "build" / "results").resolve()
if EVIDENCE == OUTPUT or EVIDENCE in OUTPUT.parents:
    raise ValueError("Choose a result directory outside evidence/")
