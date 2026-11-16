#!/usr/bin/env python3
"""
Emit refs/<version>/manifest.json — spec §4.4.

`manifest.json` is the single source of truth for reference provenance:
its version string is emitted into per-run metadata so every result is
traceable to the exact bundle used (CONSTITUTION rule 10). This script
walks a built bundle, digests every artefact, and folds in the
provenance sidecars the individual build scripts leave behind:

  * `validate/provenance.json`   — RefSeq release + download date
  * `recruit/plant_mt.masking.json` — the task 28 §3.2 masking
    parameters actually applied, panel-wide masked fraction, the worst
    per-genome offenders, and any genome dropped by the max-masked
    guard.

An auditor reading a result six months from now must be able to tell
that the `plant_mt` panel was masked, by what rule, and how much was
removed (task 28 §3.4).

Usage:
    python3 build_manifest.py --bundle refs/v2026.08 [--getorganelle-db DIR]
"""

import argparse
import hashlib
import json
import sys
from datetime import date
from pathlib import Path

CHUNK = 1 << 20

# Directories walked for artefact digests, in manifest order.
BUNDLE_DIRS = ["recruit", "validate", "proteins", "annotate"]

# Sidecars folded into the manifest rather than digested as artefacts.
PROVENANCE_SIDECAR = Path("validate/provenance.json")
MASKING_SIDECAR = Path("recruit/plant_mt.masking.json")
ANIMAL_MASKING_SIDECAR = Path("recruit/animal_mt.masking.json")
PROTEIN_PANEL_SIDECAR = Path("proteins/provenance.json")
ANNOTATE_SIDECAR = Path("annotate/provenance.json")

GETORGANELLE_URL = "https://github.com/Kinggerm/GetOrganelleDB"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle", required=True,
                   help="built bundle root, e.g. refs/v2026.08")
    p.add_argument("--getorganelle-db", default="",
                   help="GetOrganelleDB release tag or checkout path")
    p.add_argument("--carried-over", action="append", default=[],
                   metavar="COMPONENT=VERSION",
                   help="repeatable: a bundle component copied unchanged "
                        "from an earlier version, e.g. recruit=v2026.10_1")
    return p.parse_args()


def parse_carried_over(entries: list) -> dict:
    """{component: source version} from COMPONENT=VERSION strings."""
    out = {}
    for entry in entries:
        component, _, version = entry.partition("=")
        if component not in BUNDLE_DIRS or not version:
            raise ValueError(
                f"--carried-over expects one of {BUNDLE_DIRS}=VERSION, "
                f"got {entry!r}")
        out[component] = version
    return out


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(CHUNK), b''):
            digest.update(block)
    return digest.hexdigest()


def digest_tree(bundle: Path) -> dict:
    """{relative path: {bytes, sha256}} for every artefact in the bundle."""
    artefacts = {}
    for subdir in BUNDLE_DIRS:
        root = bundle / subdir
        if not root.is_dir():
            continue
        for path in sorted(root.rglob("*")):
            if not path.is_file():
                continue
            rel = path.relative_to(bundle)
            if rel in (PROVENANCE_SIDECAR, MASKING_SIDECAR,
                       ANIMAL_MASKING_SIDECAR,
                       PROTEIN_PANEL_SIDECAR, ANNOTATE_SIDECAR):
                continue
            artefacts[str(rel)] = {
                'bytes': path.stat().st_size,
                'sha256': sha256(path),
            }
    return artefacts


def read_json(path: Path):
    """Parse `path`, or return None if it is absent."""
    if not path.is_file():
        print(f"[build_manifest] WARNING: no {path}", file=sys.stderr)
        return None
    return json.loads(path.read_text())


def recruit_panels(
    masking: dict,
    getorganelle_db: str,
    animal_masking: dict = None,
) -> dict:
    """
    Per-target recruitment-panel provenance.

    `plant_pt` is a GetOrganelle seed copy. `animal_mt` is a seed copy
    with repeats masked (task 68); `plant_mt` is derived from RefSeq and
    plastid-masked. Both carry their full masking record (task 28 §3.4).
    """
    panels = {
        target: {
            'source': 'GetOrganelleDB SeedDatabase',
            'source_url': GETORGANELLE_URL,
            'release': getorganelle_db,
            'derivation': 'copied verbatim',
        }
        for target in ('plant_pt', 'animal_mt')
    }

    if animal_masking is not None:
        panels['animal_mt']['derivation'] = (
            'dustmasker repeat regions masked to N — see '
            'scripts/refdata/mask_repeats.py')
        panels['animal_mt']['masking'] = animal_masking
    else:
        print(
            "[build_manifest] WARNING: animal_mt masking report "
            "missing; panel recorded as unmasked",
            file=sys.stderr,
        )

    plant_mt = {
        'source': 'RefSeq mitochondrion, Viridiplantae subset',
        'source_file': str(PROVENANCE_SIDECAR.parent
                           / 'refseq_mt_viridiplantae.fa'),
        'derivation': (
            'plastid-derived (NUPT) regions masked to N against the '
            'plant_pt panel — see scripts/refdata/mask_panel.py'
        ),
    }
    if masking is None:
        plant_mt['masking'] = None
        print(
            "[build_manifest] WARNING: plant_mt masking report missing; "
            "manifest cannot record how the panel was derived",
            file=sys.stderr,
        )
    else:
        plant_mt['masking'] = masking
    panels['plant_mt'] = plant_mt

    return panels


def build_manifest(bundle: Path, getorganelle_db: str,
                   carried_over: dict = None) -> dict:
    provenance = read_json(bundle / PROVENANCE_SIDECAR)
    masking = read_json(bundle / MASKING_SIDECAR)
    animal_masking = read_json(bundle / ANIMAL_MASKING_SIDECAR)
    protein_panel = read_json(bundle / PROTEIN_PANEL_SIDECAR)
    annotate_refs = read_json(bundle / ANNOTATE_SIDECAR)

    manifest = {
        '$schema': 'wf5/refs-manifest/v1',
        'version': bundle.name,
        'generated_at': date.today().isoformat(),
        'refseq': provenance,
        'recruit_panels': recruit_panels(
            masking, getorganelle_db, animal_masking),
        'protein_panel': protein_panel,
        'annotate_refs': annotate_refs,
        'artefacts': digest_tree(bundle),
    }
    if carried_over:
        manifest['carried_over'] = carried_over
    return manifest


def main():
    args = parse_args()
    bundle = Path(args.bundle)
    if not bundle.is_dir():
        print(f"ERROR: no such bundle: {bundle}", file=sys.stderr)
        sys.exit(1)

    try:
        carried_over = parse_carried_over(args.carried_over)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
    manifest = build_manifest(bundle, args.getorganelle_db, carried_over)
    out = bundle / "manifest.json"
    out.write_text(json.dumps(manifest, indent=2) + "\n")
    print(
        f"[build_manifest] {out} — {len(manifest['artefacts'])} artefacts",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
