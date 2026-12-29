"""Package the validated research source without running any simulation."""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[2]
RESEARCH = ROOT / "research"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    destination = Path(args.out).resolve()
    if not destination.is_relative_to(ROOT):
        raise ValueError("Package destination must be inside this workspace")
    if destination.exists():
        raise FileExistsError("Use a new package name; never overwrite a delivered bundle")

    source_files = sorted(RESEARCH.glob("*.py"))
    source_digest = hashlib.sha256()
    for path in source_files:
        source_digest.update(path.name.encode())
        source_digest.update(path.read_bytes())
    reference = json.loads((RESEARCH / "outputs/pilot_safeguarded_v01/manifest.json").read_text())
    assert source_digest.hexdigest() == reference["source_hash"], "Core source differs from validated pilot"

    files = source_files + [RESEARCH / "requirements.txt", RESEARCH / "PROTOCOL.md"]
    files += sorted((RESEARCH / "local_run").glob("*"))
    files += [RESEARCH / "tools/test_solver_strategies.py"]
    files += [RESEARCH / "outputs/pilot_v02/G12_outside/rep_00024.json",
              RESEARCH / "outputs/pilot_v02/B01_ind/rep_00010.json"]
    diagnostic = RESEARCH / "outputs/solver_diagnosis_v01"
    files += sorted(diagnostic.glob("*.csv")) + [diagnostic / "SOLVER_REPORT.md",
              diagnostic / "rescued_original_cases.json", diagnostic / "new_joint_failures.json"]
    for run in ["pilot_v02", "pilot_safeguarded_v01", "pilot_two_stage_v01"]:
        folder = RESEARCH / "outputs" / run
        files += [folder / name for name in ["AUDIT.json", "PILOT_AUDIT.md", "manifest.json",
                  "execution.json", "fit_errors.csv", "audit_fit_rates.csv"]]

    payloads = {str(p.relative_to(ROOT)).replace("\\", "/"): p.read_bytes() for p in files if p.is_file()}
    assert len(payloads) == len(files), "Missing or duplicate bundle inputs"
    payloads["README.zh-CN.md"] = (RESEARCH / "local_run/README.zh-CN.md").read_bytes()
    hashes = {name: hashlib.sha256(content).hexdigest() for name, content in sorted(payloads.items())}
    manifest = dict(bundle_version="2026-10-07-v1", core_source_sha256=source_digest.hexdigest(),
                    formal_simulation_started=False, file_sha256=hashes,
                    evidence_note="Pilot raw results are limited to two regression-test fixtures. Included audits describe the complete original runs; do not re-summarize the partial fixture folders.")
    payloads["BUNDLE_MANIFEST.json"] = json.dumps(manifest, ensure_ascii=False, indent=2).encode("utf-8")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(destination, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for name, content in sorted(payloads.items()):
            archive.writestr(name, content)
    with zipfile.ZipFile(destination) as archive:
        assert archive.testzip() is None
        assert set(archive.namelist()) == set(payloads)
        for name, digest in hashes.items():
            assert hashlib.sha256(archive.read(name)).hexdigest() == digest
        # Verify the exact source-hash algorithm used by the checkpoint runner.
        packed_source = hashlib.sha256()
        for path in source_files:
            packed_source.update(path.name.encode())
            packed_source.update(archive.read("research/" + path.name))
        assert packed_source.hexdigest() == reference["source_hash"]
    print(json.dumps(dict(path=str(destination), files=len(payloads), bytes=destination.stat().st_size,
                          sha256=hashlib.sha256(destination.read_bytes()).hexdigest(),
                          core_source_sha256=source_digest.hexdigest(), verification="passed"), indent=2))


if __name__ == "__main__":
    main()
