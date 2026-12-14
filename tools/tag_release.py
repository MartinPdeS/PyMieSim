"""Create a local stable or release candidate commit and annotated tag."""

import argparse
import re
from datetime import date
from pathlib import Path
from martinpdes_maintenance import cli


def main():
    """Update configured release metadata and tag the resulting commit."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    tag = parser.parse_args().tag
    if not re.fullmatch(r"v(?:0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}(?:rc[1-9][0-9]*)?", tag):
        parser.error("Expected vX.Y.Z or vX.Y.ZrcN, for example v6.8.0rc1")
    root = Path(__file__).resolve().parents[1]
    if cli.git(root, "status", "--porcelain", "--untracked-files=all"):
        parser.error("Release creation requires a clean working tree")
    if cli.git(root, "rev-parse", "--is-shallow-repository") == "true":
        parser.error("Release creation requires a full clone")
    if cli.git(root, "tag", "--list", tag):
        parser.error(f"{tag} already exists")

    _, config = cli.load(root)
    release_date = date.today().isoformat()
    version = tag[1:]
    updates = cli.plan(root, config, version, release_date)
    citation = config["citation"]
    updates[citation] = cli.replace(updates[citation], r"^date-released: .+$", f"date-released: {release_date}")
    originals = {name: (root / name).read_bytes() for name in updates}
    try:
        for name, content in updates.items():
            (root / name).write_text(content)
        if set(cli.versions(root, config).values()) != {version}:
            raise ValueError("Inconsistent release metadata")
    except Exception:
        for name, content in originals.items():
            (root / name).write_bytes(content)
        raise
    cli.git(root, "add", "--", *updates)
    cli.git(root, "commit", "-m", f"Release {tag}")
    cli.git(root, "tag", "-a", tag, "-m", f"Release {tag}")
    print(f"Created {tag} locally")


if __name__ == "__main__":
    main()
