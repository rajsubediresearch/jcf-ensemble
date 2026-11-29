"""Repository folders. The root is the repository (parent of src/), or $JCF_ROOT."""
import os
from pathlib import Path

ROOT = Path(os.environ.get("JCF_ROOT", Path(__file__).resolve().parents[2]))
DATA = ROOT / "data"
MEMBERS = ROOT / "members"      # fitted member draws, one .npz per (dataset, model, window); not in git
RESULTS = ROOT / "results"      # score tables, summaries, figures
LOGS = RESULTS / "logs"


def members_dir(key, tag=""):
    d = MEMBERS / f"{key}{tag}"
    d.mkdir(parents=True, exist_ok=True)
    return d


def results_dir():
    RESULTS.mkdir(parents=True, exist_ok=True)
    return RESULTS


def logs_dir():
    LOGS.mkdir(parents=True, exist_ok=True)
    return LOGS
