"""Loading and filtering of the Tsuboyama_2023 ProteinGym assays."""
import re
import pandas as pd
from config import DMS_DIR, ASSAY_TAG

MUT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")


def assay_files():
    return sorted(p for p in DMS_DIR.glob("*.csv") if ASSAY_TAG in p.name)


def load_assay(path):
    df = pd.read_csv(path)
    df.insert(0, "DMS_filename", path.name)
    return df


def classify(mutant: str) -> str:
    """'single' | 'multiple' | 'other' (deletion/insertion/odd notation)."""
    if ":" in mutant:
        return "multiple"
    return "single" if MUT_RE.match(mutant) else "other"
