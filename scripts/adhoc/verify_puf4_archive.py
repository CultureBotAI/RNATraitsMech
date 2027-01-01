"""Compare historical 3BX2 files with the reviewed 1.2 model, #383 and #384, 2027-01-01 UTC.

Read private snapshots and the original partner directory. Verify the supplement
by digest only. Print one receipt without replacing the existing assessment.
"""

import argparse
from collections import Counter
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_puf4_example as puf4
from scripts.adhoc.partner_crystal import expect
from scripts.adhoc.partner_sources import snapshots
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file

# File dates identify the snapshots. The legacy revision numbers do not
# correspond one-to-one with modern major and minor revision labels.
REVISIONS = {
    "20090105": ("2008-03-11", "2008-07-22"),
    "20120102": ("2008-03-11", "2008-07-22", "2009-02-24"),
}
DIGESTS = {
    "3bx2-20090105.cif.gz": "e7f016bc987b3988f96b00bcac6a5a4d551c9c06045e04ebe65d65bfba989d4a",
    "3bx2-20120102.cif.gz": "25df9e155fd5cec1ab7a5d9fd858b9b3c2981c4bc5173fc154f73afcee29296e",
    "41594_2008_BFnsmb1390_MOESM1_ESM.pdf":
        "0c46c7c3cab42bc74c90af0b8c732eba5a2e55946b7ece970b48959dad7f1206",
}
# Project only fields present in all three archive schemas. The two older
# missing-residue tables identify positions by author chain and number only.
FIELDS = {
    "entity_poly_seq": "entity_id num mon_id",
    "pdbx_poly_seq_scheme": ("asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                             "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code"),
    "pdbx_unobs_or_zero_occ_residues": ("PDB_model_num polymer_flag occupancy_flag auth_asym_id "
                                       "auth_comp_id auth_seq_id PDB_ins_code"),
    "atom_site": ("group_PDB pdbx_PDB_model_num label_entity_id label_asym_id label_seq_id label_comp_id "
                  "label_atom_id label_alt_id auth_asym_id auth_seq_id auth_comp_id auth_atom_id "
                  "pdbx_PDB_ins_code type_symbol Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv"),
}


def projected(cif: dict, category: str, fields: str) -> Counter:
    records = rows(cif, category, fields)
    if category != "atom_site":
        return Counter(records)

    # Only the known nonpolymer rows can be left out. A record type alone
    # cannot exclude a polymer atom at the disputed position.
    allowed = {(entity, label, component)
               for entity, (component, labels) in puf4.LAYOUT.nonpolymers.items()
               for label in labels}
    polymer = Counter()
    names = fields.split()
    group = names.index("group_PDB")
    for row in records:
        if row[group] == "ATOM":
            polymer[row] += 1
            continue
        site = dict(zip(names, row, strict=True))
        key = (site["label_entity_id"], site["label_asym_id"], site["label_comp_id"])
        if (row[group] != "HETATM" or key not in allowed or site["label_seq_id"] != "."
                or site["auth_comp_id"] != site["label_comp_id"]):
            raise ValueError("Recheck excluded atom identity")
    return polymer


def compare(archive: dict, current: dict, date: str) -> None:
    """Require agreement with a verified current model, including row multiplicity."""
    if date not in REVISIONS or archive.get("_entry.id") != ["3BX2"]:
        raise ValueError("Recheck snapshot date or PDB entry")
    expect(archive, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI",
           [("primary", puf4.PMID, puf4.DOI)])
    expect(archive, "database_PDB_rev", "num date replaces",
           [(str(i), day, "3BX2") for i, day in enumerate(REVISIONS[date], 1)])
    for category, fields in FIELDS.items():
        reference = projected(current, category, fields)
        if not reference or projected(archive, category, fields) != reference:
            raise ValueError(f"Reassess {date} against 3BX2 revision 1.2 in {category}")


def run(root: Path) -> None:
    partner = root / "partner377"
    saved = partner / "assessment.json"
    result = puf4.run(partner, apply=False)
    check_file(saved)
    if encoded(result) != saved.read_bytes():
        raise ValueError("Saved 3BX2 assessment differs from the private replay")
    model = snapshots(partner, {puf4.PDB: puf4.DIGESTS[puf4.PDB]})
    current = read_cif(model[puf4.PDB])
    inputs = snapshots(root / "evidence383", DIGESTS)
    for date in REVISIONS:
        compare(read_cif(inputs[f"3bx2-{date}.cif.gz"]), current, date)


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__, allow_abbrev=False).parse_args()
    run(REPO_ROOT / ".temp")
    print("Both historical 3BX2 models agree on the checked fields. Supplement digest verified.")
