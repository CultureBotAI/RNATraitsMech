"""Check two RNA structures and an RNase P citation for #100, 2026-12-28 UTC.

Read checksummed private inputs and report only the scoped catalogue checks.
"""

import argparse
import gzip
import hashlib
import io
import json
import math
import re
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.vectors import Vector

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_atlas_loop as atlas
from scripts.adhoc import verify_go_activity as go
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/sources100"
RINGS = {"G": "N9 C8 N7 C5 C6 N1 C2 N3 C4", "C": "N1 C2 N3 C4 C5 C6"}
CONTACTS = (("O6", "N4"), ("N1", "N3"), ("N2", "O2"))


def read_cif(data: bytes) -> dict:
    return MMCIF2Dict(io.StringIO(gzip.decompress(data).decode("utf-8")))


def cis_score(g: dict, c: dict) -> float:
    """Normalized cross-product test from Yang et al. (RNAView), PMC168936."""
    def center(base, atoms):
        names = RINGS[base].split()
        return sum((atoms[name] for name in names), Vector(0, 0, 0)) / len(names)

    axis = center("C", c) - center("G", g)
    # Bio.PDB uses ** for cross product and * for dot product.
    left = axis ** (g["N9"] - g["C1'"])
    right = axis ** (c["N1"] - c["C1'"])
    scale = left.norm() * right.norm()
    if not math.isfinite(scale) or scale == 0:
        raise ValueError("Undefined orientation")
    return float((left * right) / scale)


def flank_geometry(cif: dict, units: list[str]) -> dict:
    """Measure only the flanks of the existing 2R8S loop. No general pair assignment."""
    mapped, _ = atlas.map_loop(cif, units)
    if [mapped[i]["base"] for i in (0, -1)] != ["G", "C"]:
        raise ValueError("Expected G and C flanks")
    atoms = {"G": {}, "C": {}}
    for model, chain, number, base, atom, occupancy, x, y, z in atlas.rows(
        cif, "atom_site",
        "pdbx_PDB_model_num label_asym_id label_seq_id label_comp_id label_atom_id "
        "occupancy Cartn_x Cartn_y Cartn_z",
    ):
        if (model, chain) != ("1", "A") or number not in {"48", "53"}:
            continue
        if base != {"48": "G", "53": "C"}[number] or atom in atoms[base]:
            raise ValueError("Ambiguous flank atom")
        if not 0 < float(occupancy) <= 1:
            raise ValueError("Invalid flank atom occupancy")
        coords = tuple(map(float, (x, y, z)))
        if not all(map(math.isfinite, coords)):
            raise ValueError("Nonfinite coordinate")
        atoms[base][atom] = Vector(*coords)
    g, c = atoms["G"], atoms["C"]
    try:
        score = cis_score(g, c)
        distances = {f"{a}-{b}": round(float((g[a] - c[b]).norm()), 3) for a, b in CONTACTS}
    except KeyError as exc:
        raise ValueError("Missing flank atom") from exc
    if not math.isfinite(score) or score <= 0:
        raise ValueError("Recheck the cis orientation")
    # Rounded regression values for these coordinates, not a hydrogen-bond classifier.
    if distances != {"O6-N4": 2.837, "N1-N3": 2.748, "N2-O2": 2.537}:
        raise ValueError("Recheck the three flank contacts")
    return {
        "observation_key": "2R8S/1.3/model-1/entity-1/A/48-53",
        "flanks": [units[0], units[-1]],
        "cis_score": round(score, 4),
        "heavy_atom_distances_angstrom": distances,
    }


def rnase_p(abstract: Path) -> dict:
    """Reuse the existing assessment once for the 1983 citation on Ribocentre."""
    if hashlib.sha256(abstract.read_bytes()).hexdigest() != go.DIGESTS[go.ABSTRACT.name]:
        raise ValueError("Changed RNase P abstract")
    positive = go.Assay("6197186", "E. coli M1 RNA", "pre-tRNA", "permissive")
    control = go.Assay("6197186", "E. coli M1 RNA", "4.5S precursor", "alternative substrate")
    if go.assess(positive) != "cleavage only" or go.assess(control) != "unsupported":
        raise ValueError("Reassess RNA-alone evidence")
    return {"reused_pmid": positive.pmid, "rna_alone_pre_trna": "conditional", "new_studies": 0}


SYMBOLS = "sam-15.2.tsv"
REGIONS = "pdb_full_region-15.2.txt.gz"
MODEL = "2qwy-v1-2.cif.gz"
DIGESTS = {
    SYMBOLS: "82022db6f5722d83bcf55e3492169cf65a9b6be5804d28685e1991b564fc1254",
    REGIONS: "bbd7605b7ec7766c7e354cb97fe7fe47b622d35230ec3090de6021145f54c1a2",
    MODEL: "320bdd438fcfd34eab8c621da72629df942d0431aadb6024f0555ffe1ccd521d",
}


def pinned(directory: Path, name: str) -> bytes:
    data = (directory / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGESTS[name]:
        raise ValueError(f"Changed input {name}")
    return data


def check_symbols(symbols: str) -> None:
    if symbols.splitlines() != ["RF00162\tSAM", "RF00521\tSAM_alpha"]:
        raise ValueError("Reassess Rfam symbols")


def rfam_check(symbols: str, regions: str) -> dict:
    """Check family identifiers separately from the missing structure assignment."""
    check_symbols(symbols)
    total, control, _ = region_counts(regions)
    return {
        "release": "15.2", "region_rows": total, "RF00162_rows": control,
        "RF00521_rows": 0, "2QWY_rows": 0, "assignment": "unresolved",
    }


def region_counts(regions: str) -> tuple[int, int, int]:
    """Check both flag values in the 15.0 or 15.2 table for #101, 2026-12-29 UTC."""
    control = 0
    significant = 0
    records = regions.splitlines()
    for line in records:
        row = line.split("\t")
        if (len(row) != 11 or not re.fullmatch(r"RF[0-9]{5}", row[0])
                or not re.fullmatch("[a-zA-Z0-9]{4}", row[1]) or row[10] not in ("0", "1")):
            raise ValueError("Malformed Rfam PDB region")
        # Include both significant and insignificant hits. Revisit #101 on any change.
        if row[0] == "RF00521" or row[1].upper() == "2QWY":
            raise ValueError("Reassess the RF00521 or 2QWY mapping")
        if row[0] == "RF00162":
            control += 1
            significant += row[10] == "1"
    if not significant:
        raise ValueError("Missing significant SAM-I positive control")
    return len(records), control, significant


def sam_structure(cif: dict) -> dict:
    """Check a bound complex from Gilbert et al., independent of family assignments."""
    revisions = atlas.rows(
        cif, "pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date"
    )
    models = [(a, b, date) for kind, a, b, date in revisions if kind == "Structure model"]
    if cif["_entry.id"] != ["2QWY"] or not models or models[-1] != ("1", "2", "2024-02-21"):
        raise ValueError("Expected 2QWY version 1.2")
    citations = atlas.rows(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI")
    if [(pmid, doi) for key, pmid, doi in citations if key == "primary"] != [
        ("18204466", "10.1038/nsmb.1371")
    ]:
        raise ValueError("Unexpected primary study")
    if list(atlas.rows(cif, "entity_poly", "entity_id type")) != [("1", "polyribonucleotide")]:
        raise ValueError("Unexpected RNA entity")

    # Check all three deposited copies. Measure only A/H, which share author chain A.
    expected = {
        ("1", "A", "A"), ("1", "B", "B"), ("1", "C", "C"),
        ("5", "H", "A"), ("5", "K", "B"), ("5", "O", "C"),
    }
    copies = set()
    rna, ligand = {}, {}
    sites = atlas.rows(
        cif, "atom_site",
        "pdbx_PDB_model_num auth_asym_id label_asym_id label_entity_id label_comp_id "
        "label_seq_id auth_seq_id label_atom_id label_alt_id occupancy type_symbol Cartn_x Cartn_y Cartn_z",
    )
    for model, auth, chain, entity, base, seq, number, atom, alt, occ, symbol, x, y, z in sites:
        if model != "1" or symbol in {"H", "D"}:
            continue
        if entity in {"1", "5"}:
            copies.add((entity, chain, auth))
        if chain not in {"A", "H"}:
            continue
        if auth != "A" or alt != "." or not 0 < float(occ) <= 1:
            raise ValueError("Unexpected chain, alternate or occupancy")
        if chain == "A" and entity == "1" and base in {"A", "C", "G", "U"}:
            group = rna
        elif (chain, entity, base, number, seq) == ("H", "5", "SAM", "100", "."):
            group = ligand
        else:
            raise ValueError("Unexpected component")
        coords = tuple(map(float, (x, y, z)))
        if (seq, atom) in group or not all(map(math.isfinite, coords)):
            raise ValueError("Duplicate atom or nonfinite coordinates")
        group[seq, atom] = coords
    if copies != expected:
        raise ValueError("Unexpected RNA or SAM chain inventory")
    if not ligand or {int(seq) for seq, _ in rna} != set(range(1, 53)):
        raise ValueError("Missing RNA or ligand coordinates")
    nearest = min(math.dist(a, b) for a in rna.values() for b in ligand.values())
    # Regression check for this archived copy, not a general threshold for binding.
    if round(nearest, 3) != 2.580:
        raise ValueError("Reassess the deposited RNA and SAM contact")
    return {
        "structure": "2QWY/1.2", "model": 1, "rna_label_chain": "A", "sam_label_chain": "H",
        "minimum_heavy_atom_distance_angstrom": round(nearest, 3), "pmid": "18204466",
    }


def run(directory: Path, atlas_dir: Path, abstract: Path, *, apply: bool = False) -> dict:
    units = atlas.atlas_units(atlas.verified_bytes(atlas_dir, atlas.ATLAS))
    model = read_cif(atlas.verified_bytes(atlas_dir, atlas.CIF))
    report = {
        "geometry": flank_geometry(model, units),
        "ribocentre": rnase_p(abstract),
        "rfam": rfam_check(
            pinned(directory, SYMBOLS).decode(), gzip.decompress(pinned(directory, REGIONS)).decode()
        ),
        "sam_ii": sam_structure(read_cif(pinned(directory, MODEL))),
    }
    if apply:
        hashes = {**atlas.DIGESTS, **DIGESTS, go.ABSTRACT.name: go.DIGESTS[go.ABSTRACT.name]}
        payload = {**report, "sha256": hashes}
        data = json.dumps(payload, indent=2, sort_keys=True) + "\n"
        save_once(directory / "assessment.json", data.encode())
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save the private evidence checks")
    args = parser.parse_args()
    print(json.dumps(run(PILOT, atlas.PILOT, go.ABSTRACT, apply=args.apply), indent=2))
