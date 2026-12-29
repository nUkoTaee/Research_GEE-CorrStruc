"""Archive this research supplement only; retain the previous complete backup."""
import hashlib
import json
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[2]
FOLDER = ROOT / "research/outputs/mechanism_audit_v01"
FILES = sorted(p for p in FOLDER.iterdir() if p.is_file())
FILES += [ROOT / "research/RESEARCH_UPDATE_20261026.txt"]
FILES += [ROOT / "research/tools" / name for name in (
    "deep_failure_audit.py", "audit_tolerance_precision.py", "audit_residual_structures.py", "test_mechanism_audits.py")]
DEST = ROOT / "research/deliverables/Research_update_20261026.zip"

if __name__ == "__main__":
    DEST.parent.mkdir(parents=True, exist_ok=True)
    payload = {"Practicum/" + p.relative_to(ROOT).as_posix(): p.read_bytes() for p in FILES}
    hashes = {name: hashlib.sha256(content).hexdigest() for name, content in payload.items()}
    with zipfile.ZipFile(DEST, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for name, content in payload.items():
            archive.writestr(name, content)
        archive.writestr("UPDATE_SHA256.json", json.dumps(hashes, indent=2))
    with zipfile.ZipFile(DEST) as archive:
        assert archive.testzip() is None
        for name, expected in hashes.items():
            assert hashlib.sha256(archive.read(name)).hexdigest() == expected
    print(json.dumps(dict(archive=str(DEST), files=len(payload), bytes=DEST.stat().st_size,
                          sha256=hashlib.sha256(DEST.read_bytes()).hexdigest(), verified=True), indent=2))
