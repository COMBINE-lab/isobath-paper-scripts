"""Auditable validation access: preregister datasets, freeze code/config, record scoring.

This is a reproducibility guard, not an access-control security boundary. Once
validation results inform a change, that validation round must be called
development. A code hash cannot erase prior human/agent access to the results.
"""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as src:
        for b in iter(lambda: src.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def source_hashes(root):
    root = Path(root)
    files = list((root / "crates").rglob("*.rs")) + list((root / "crates").rglob("Cargo.toml"))
    files += list((root / "python").glob("*.py"))
    files += list((root / "scripts").glob("revision_*.py"))
    files += [root / "Cargo.toml", root / "Cargo.lock", root / "python/pyproject.toml", root / "python/uv.lock"]
    return {str(p.relative_to(root)): digest(p) for p in sorted(files)}


def write_new(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    # Never overwrite a freeze/access record, even with an identical command.
    with path.open("x") as out:
        json.dump(value, out, indent=2)
        out.write("\n")


def freeze(protocol, config, binary, root, out):
    p = json.loads(Path(protocol).read_text())
    if p.get("role") != "locked_validation" or not p.get("datasets") or not p.get("endpoints"):
        raise ValueError("Protocol must declare locked validation, datasets, and endpoints")
    config_data = json.loads(Path(config).read_text())
    write_new(out, dict(schema=1, created=now(), protocol_path=str(Path(protocol).resolve()),
                        protocol_sha256=digest(protocol), config_path=str(Path(config).resolve()),
                        config_sha256=digest(config), config=config_data,
                        binary_path=str(Path(binary).resolve()), binary_sha256=digest(binary),
                        source_root=str(Path(root).resolve()), sources=source_hashes(root)))


def verify(freeze_file):
    f = json.loads(Path(freeze_file).read_text())
    for key in ("protocol", "config", "binary"):
        if digest(f[f"{key}_path"]) != f[f"{key}_sha256"]:
            raise ValueError(f"Frozen {key} has changed")
    if source_hashes(f["source_root"]) != f["sources"]:
        raise ValueError("Method/evaluator source changed after freeze; do not score this round")
    return f


def authorize(freeze_file, dataset, out):
    f = verify(freeze_file)
    p = json.loads(Path(f["protocol_path"]).read_text())
    if dataset not in p["datasets"]:
        raise ValueError(f"Dataset {dataset!r} is not in this protocol")
    write_new(out, dict(schema=1, created=now(), dataset=dataset,
                        freeze_sha256=digest(freeze_file), freeze_path=str(Path(freeze_file).resolve()),
                        status="scoring_authorized", interpretation="confirmatory_once; subsequent tuning consumes this round"))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="action", required=True)
    fr = sub.add_parser("freeze")
    for arg in ("protocol", "config", "binary", "out"):
        fr.add_argument("--" + arg, required=True, type=Path)
    fr.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ve = sub.add_parser("verify")
    ve.add_argument("--freeze", required=True, type=Path)
    au = sub.add_parser("authorize")
    au.add_argument("--freeze", required=True, type=Path)
    au.add_argument("--dataset", required=True)
    au.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    if a.action == "freeze":
        freeze(a.protocol, a.config, a.binary, a.root, a.out)
    elif a.action == "verify":
        verify(a.freeze)
        print("Frozen code, binary, evaluator and configuration match")
    else:
        authorize(a.freeze, a.dataset, a.out)


if __name__ == "__main__":
    main()
