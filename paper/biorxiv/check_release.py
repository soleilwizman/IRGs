"""Verify the release without modifying the checkout."""
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

base = Path(__file__).resolve().parent
if sys.flags.optimize:
    raise SystemExit("Run without -O so all audit assertions are enabled.")
for line in (base / "SHA256SUMS").read_text().splitlines():
    expected, name = line.split()
    if hashlib.sha256((base / name).read_bytes()).hexdigest() != expected:
        raise SystemExit(f"Checksum mismatch for {name}")

with tempfile.TemporaryDirectory() as tmp:
    with zipfile.ZipFile(base / "IRG_data_revised.zip") as archive:
        for name in archive.namelist():
            if name.endswith(".py") or name == "README.md":
                if (base / "code" / name).read_bytes() != archive.read(name):
                    raise SystemExit(f"Archive and repository differ for {name}")
        archive.extractall(tmp)
    subprocess.run([sys.executable, "audit.py"], cwd=tmp, check=True)
    for name in ("neighborhood.tsv", "matched.csv", "species.jsonl", "species.tsv"):
        if (base / "source" / name).read_text().splitlines() != (Path(tmp) / name).read_text().splitlines():
            raise SystemExit(f"Figure inputs differ for {name}")
print("Release checks passed.")
