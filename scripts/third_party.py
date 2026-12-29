#!/usr/bin/env python3
"""Write THIRD_PARTY_LICENSES.txt: the license texts of the linked crates."""
import json
import pathlib
import subprocess

root = pathlib.Path(__file__).resolve().parent.parent


def cargo(*args):
    return subprocess.run(
        ["cargo", *args], cwd=root, capture_output=True, text=True, check=True
    ).stdout


used = set()
for line in cargo(
    "tree", "-e", "normal", "--target", "all", "--prefix", "none", "-f", "{p}"
).splitlines():
    name, version = line.split()[:2]
    used.add((name, version.lstrip("v")))

out = [
    "Third-party software linked into tuimoledit",
    "===========================================",
    "",
]
for p in sorted(json.loads(cargo("metadata", "--format-version", "1"))["packages"],
                key=lambda p: (p["name"], p["version"])):
    if p["name"] == "tuimoledit" or (p["name"], p["version"]) not in used:
        continue
    out += [f"--- {p['name']} {p['version']} ({p['license']})", p.get("repository") or "", ""]
    directory = pathlib.Path(p["manifest_path"]).parent
    files = sorted(
        f for f in directory.iterdir()
        if f.is_file() and f.name.upper().startswith(("LICENSE", "LICENCE", "COPYING", "NOTICE", "UNLICENSE"))
    )
    if not files:
        authors = ", ".join(p.get("authors") or []) or "the crate authors"
        out += [f"(no license file in the package; copyright {authors})", ""]
    for f in files:
        out += [f"[{f.name}]", f.read_text(encoding="utf-8", errors="replace").strip(), ""]

(root / "THIRD_PARTY_LICENSES.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"{len(used) - 1} crates")
