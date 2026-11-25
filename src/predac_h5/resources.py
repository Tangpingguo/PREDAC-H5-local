"""Access files bundled with the package."""

from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent / "data"
ASSET_DIR = Path(__file__).resolve().parent / "assets"

MODEL_PATH = DATA_DIR / "rf_model.pkl"
METADATA_PATH = DATA_DIR / "metadata.json"
FEATURE_IMPORTANCE_PATH = DATA_DIR / "feature_importance.csv"
REFERENCE_FASTA = DATA_DIR / "reference_H5Nx.fasta"
REFERENCE_METADATA = DATA_DIR / "reference_metadata.csv"
REFERENCE_PROVENANCE = DATA_DIR / "reference_provenance.json"
LEGACY_VACCINE_FASTA = DATA_DIR / "vaccine_H5N1.fasta"
LEGACY_VACCINE_ALIASES = DATA_DIR / "legacy_vaccine_aliases.csv"
STANDARD_FASTA = DATA_DIR / "standardSeq_H5N1.fasta"
VACCINE_FASTA = LEGACY_VACCINE_FASTA


def require_data_file(path: Path) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"packaged data file is missing: {path}")
    return path
