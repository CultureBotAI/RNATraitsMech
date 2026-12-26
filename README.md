# RNATraitsMech

RNATraitsMech is a knowledge base of reusable RNA traits. Each YAML record
defines a class, cites the evidence behind its definition and records who
curated it. The first records are **proposals awaiting human review**.

[Browse the records](https://culturebotai.github.io/RNATraitsMech/records/)
or [read the documentation](https://culturebotai.github.io/RNATraitsMech/).

## Three ways to describe a loop

| Record | What determines membership? | Evidence |
|---|---|---|
| [RNA tetraloop](data/traits/rna_tetraloop.yaml) | Four nucleotides in a hairpin loop | [Comparison of loop conformations](https://pubmed.ncbi.nlm.nih.gov/28673616/) |
| [GNRA tetraloop](data/traits/gnra_tetraloop.yaml) | A particular sequence pattern in that loop | [GNRA motif definition](https://pubmed.ncbi.nlm.nih.gov/28965269/) |
| [UNCG tetraloop](data/traits/uncg_tetraloop.yaml) | The UNCG sequence pattern in a four-nucleotide hairpin loop | [UNCG motif definition](https://pubmed.ncbi.nlm.nih.gov/24079463/) |
| [RNA Z-turn](data/traits/rna_z_turn.yaml) | The observed three-dimensional turn | [Analysis of alternative folds](https://pubmed.ncbi.nlm.nih.gov/27999116/) |

A curator can identify a GNRA tetraloop from its sequence and hairpin
context while leaving its fold unresolved. This distinction matters when a
source reports a pattern without observing the conformation.

## Check or browse the records

From a checkout with Git, uv and just installed, run the following commands.

```sh
just install
just qc             # local checks, tests, exports and documentation
just qc-full        # also check live terms and quotations on first use
just report
just docs-serve     # open http://127.0.0.1:8000
```

Run `just validate data/traits/gnra_tetraloop.yaml` to check a single record.
The validators compare ontology identifiers, labels and quoted text with
their sources. A person still needs to assess whether the evidence supports
the claim. Reference files stay in the ignored local cache.

## How it fits X-Mech

[MechMaker](https://github.com/monarch-initiative/mechmaker) supplies the
[DisMech](https://github.com/monarch-initiative/dismech) curation model.
[ProteinTraitsMech](https://github.com/CultureBotAI/proteintraitsmech)
supplies the five representation axes. The [RNA schema](src/rnatraitsmech/schema/rnatraitsmech.yaml)
adds RNA categories and uses the fleet's shared discussion, dataset and
history schemas. See the [domain guide](docs/DOMAIN.md) for the field
correspondence and the [roadmap](docs/ROADMAP.md) for fleet enrollment,
source releases and scientific review.

[Curators](docs/CURATION.md) work from the [ranked source queue](curation/source_queue.tsv).
The [first source survey](research/rna-trait-sources-round1.md) compares
RNA resources with ProteinTraitsMech and traces one GNRA loop through the
RNA 3D Motif Atlas and PDB.

`just export` writes the records, RDF, tables, KGX and SSSOM under
`build/export/` and reads them back. The [registry entry](registry/rnatraitsmech.md)
is a draft.

Project code is [BSD-3-Clause](LICENSE) and original records are
[CC BY 4.0](LICENSE-data.md). [MechMaker's license](LICENSE-mechmaker)
and third-party rights, including rights in quoted material, still apply.
