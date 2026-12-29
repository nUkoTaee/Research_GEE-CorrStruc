"""Make and fully hash-verify a whole-project migration ZIP, without simulations."""
import hashlib
import json
import os
from pathlib import Path
import stat
import zipfile

ROOT = Path(__file__).resolve().parents[2]
DEST = ROOT / "research/deliverables/migration_20261007"
ARCHIVE = DEST / "Practicum_complete_20261007.zip"
EXCLUDED = {".git", "pytest-cache-files-2ios6o18", DEST.relative_to(ROOT).as_posix()}
MANIFEST = "Practicum/PROJECT_MIGRATION_MANIFEST.json"


def inventory():
    files, directories = [], []
    def fail(error):
        raise error
    for folder, dirnames, filenames in os.walk(ROOT, topdown=True, onerror=fail, followlinks=False):
        base = Path(folder)
        dirnames[:] = sorted(d for d in dirnames if (base / d).relative_to(ROOT).as_posix() not in EXCLUDED)
        for name in dirnames + sorted(filenames):
            path = base / name
            info = path.lstat()
            if path.is_symlink() or getattr(info, "st_file_attributes", 0) & 0x400:
                raise RuntimeError(f"Reparse point needs explicit review: {path}")
            if stat.S_ISDIR(info.st_mode):
                directories.append(path)
            elif stat.S_ISREG(info.st_mode):
                files.append((path, info.st_size, info.st_mtime_ns))
            else:
                raise RuntimeError(f"Unsupported file type: {path}")
    return sorted(files), sorted(directories)


def main():
    if ARCHIVE.exists():
        raise FileExistsError(f"Refusing to overwrite: {ARCHIVE}")
    files, directories = inventory()
    DEST.mkdir(parents=True, exist_ok=True)
    print(f"Packing {len(files)} files, {sum(size for _,size,_ in files)/1024**2:.2f} MiB", flush=True)
    checksums = {}
    with zipfile.ZipFile(ARCHIVE, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=6, allowZip64=True) as target:
        target.writestr("Practicum/", b"")
        for directory in directories:
            target.writestr("Practicum/" + directory.relative_to(ROOT).as_posix() + "/", b"")
        for number, (path, size, modified) in enumerate(files, 1):
            relative = path.relative_to(ROOT).as_posix()
            name = "Practicum/" + relative
            if name == MANIFEST:
                raise RuntimeError("Reserved manifest path already exists")
            digest = hashlib.sha256()
            info = zipfile.ZipInfo.from_file(path, arcname=name)
            info.compress_type = zipfile.ZIP_DEFLATED
            with path.open("rb") as source, target.open(info, "w", force_zip64=True) as output:
                while block := source.read(1024 * 1024):
                    digest.update(block)
                    output.write(block)
            current = path.stat()
            if (current.st_size, current.st_mtime_ns) != (size, modified):
                raise RuntimeError(f"File changed while packaging: {relative}")
            checksums[name] = {"bytes": size, "sha256": digest.hexdigest()}
            if number % 2000 == 0 or number == len(files):
                print(f"Packed {number}/{len(files)}", flush=True)
        target.writestr(MANIFEST, json.dumps({
            "project": "Practicum", "migration_date": "2026-10-07",
            "file_count": len(files), "source_bytes": sum(size for _,size,_ in files),
            "excluded_paths": {".git": "Repository metadata is separate from migration files",
                               "pytest-cache-files-2ios6o18": "Unreadable disposable pytest cache; no study dependency",
                               DEST.relative_to(ROOT).as_posix(): "Migration output itself; avoid recursive inclusion"},
            "environment_note": "Windows .research-venv is included as backup; recreate a virtual environment on the destination device.",
            "files": checksums,
        }, ensure_ascii=False, indent=2).encode("utf-8"))
    assert inventory() == (files, directories), "Project inventory changed during packaging"
    print("Verifying every archived file against SHA-256...", flush=True)
    with zipfile.ZipFile(ARCHIVE) as archive:
        names = archive.namelist()
        assert len(names) == len(set(names)), "Duplicate archive entries"
        assert {n for n in names if not n.endswith("/")} == set(checksums) | {MANIFEST}
        embedded = json.loads(archive.read(MANIFEST))
        assert embedded["files"] == checksums
        for number, (name, expected) in enumerate(checksums.items(), 1):
            digest = hashlib.sha256()
            count = 0
            with archive.open(name) as source:
                while block := source.read(1024 * 1024):
                    count += len(block)
                    digest.update(block)
            assert count == expected["bytes"] and digest.hexdigest() == expected["sha256"], name
            if number % 4000 == 0 or number == len(checksums):
                print(f"Verified {number}/{len(checksums)}", flush=True)
    archive_digest = hashlib.sha256()
    with ARCHIVE.open("rb") as source:
        while block := source.read(1024 * 1024):
            archive_digest.update(block)
    digest = archive_digest.hexdigest()
    checksum_path = ARCHIVE.with_suffix(".zip.sha256")
    with checksum_path.open("x", encoding="utf-8") as output:
        output.write(f"{digest}  {ARCHIVE.name}\n")
    print(json.dumps({"archive": str(ARCHIVE), "files": len(files), "archive_bytes": ARCHIVE.stat().st_size,
                      "sha256": digest, "verification": "all file SHA-256 hashes and ZIP CRCs passed"}, indent=2), flush=True)


if __name__ == "__main__":
    main()
