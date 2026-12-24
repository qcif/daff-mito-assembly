# Task 87 — Extract the trnH–psbA spacer barcode

**Phase:** Out-of-phase (barcode extraction). Touches stage 13
(`EXTRACT_BARCODES`) or a new step beside it, the locus panel, the
Barcodes tab, and specs §2, §3, §4.3, §6a.

**Status:** stub, not started. Naming, replacement and map behaviour are
decided (§3.1); §4 lists what is still open.
**Precondition:** none strictly. Best after task
81_plant_pt_conventional_frame.md, which changes `plant_pt` coordinates.

## Overview

For plants, the pipeline currently ships the coding sequence of the
chloroplast gene `psbA` as a barcode. That is not the region plant
taxonomists use. The standard barcode is the short non-coding stretch
*between* `psbA` and its neighbour, the tRNA gene `trnH-GUG`. The `psbA`
gene itself changes very little between species, while the spacer varies
a lot, so the current output has little discriminating power.

The request described this barcode as lying in an intron of `psbA`. It is
an **intergenic spacer**: outside the gene, so no change to how `psbA`
itself is called or spliced will recover it.

Barcodes are currently found by aligning proteins, which cannot find
non-coding sequence. This task adds a way to extract the spacer. The
suggested method is in-silico PCR: find where the standard laboratory
primers would bind on the assembly and take the sequence between them.
The result replaces the `psbA` coding sequence as the `psbA` barcode. The
genome map keeps showing the `psbA` gene.

## 1. Background

- `spec/03-organelles.md` already lists `trnH-psbA` as a primary plastid
  barcode, but `assets/loci.json` lists `psbA`, the gene.
- The `loci.json` description defers non-protein barcodes to a "separate
  nucleotide-based extraction path". This task would be its first use;
  `trnL`, 12S and 16S could follow later.
- Archived task 55_barcode_flanking_sequence.md rejected a fixed-length
  flank on `psbA` as a substitute.

**Feasibility check (2026-12-24)** on the existing `INT-PLANT-01-pt`
integration output (*Datura stramonium*):

| Feature | Position on `path1` |
|---|---|
| `trnH-GUG` (barrnap) | 18–92 |
| Spacer between the two genes | 93–506 (414 bp) |
| `psbA` CDS (miniprot, minus strand) | 507–1567 |
| Primer trnHf_05 `CGCGCATGGTGGATTCACAATCC` | 41, plus strand, 0 mismatches |
| Primer psbA3f `GTTATGCATGAACGTAATGCTC` | 560–581, minus strand, 0 mismatches |

The implied product is 41–581, or 541 bp with primers. The next-best site
for either primer has at least 6 mismatches. This is one species, and the
primer sequences were entered from memory: confirm them against the
original publications before use.

## 2. Candidate methods

- **A. In-silico primers (suggested).** Matches what laboratories amplify,
  so the output lines up with reference sequences. Needs a mismatch limit,
  and fails where primer sites have diverged.
- **B. Between annotated genes.** Take the sequence between `trnH-GUG` and
  `psbA`. Needs no primers, but depends on barrnap finding `trnH-GUG`;
  spec §2 records that it misses some tRNAs.
- **C. A, cross-checked by B.** Extract by primer, then confirm the
  product lies between the two genes. Prefer this if B is cheap, as
  disagreement is a useful warning (principle 18).

## 3. Constraints and proposed scope

### 3.1 Decisions (2026-12-24)

- **The locus name stays `psbA`.** A panel name means "the barcode region
  associated with this gene", which is usually, but not always, its CDS.
- **The spacer replaces the `psbA` CDS** in `barcodes.fasta`. If the
  spacer cannot be extracted, `psbA` is reported as not recovered. Never
  fall back to the CDS: the same name would then mean two different
  sequences.
- **The annotation map shows the gene, not the barcode region.** This is
  already how `bin/organelle_map.py` works: it draws annotated features
  and uses the panel only to choose labels by gene name. No change is
  needed provided it can still read the panel after any schema change.
- **This is an explicit exception, for non-CDS barcodes only,** to the
  rule that a barcode and its map feature are the same object (spec §2
  stage 13, spec §6a.2). CDS barcodes keep the rule.
- **Primers are trimmed.** In laboratory sequences those bases come from
  the primer, not the sample. The product still includes short ends of
  both genes. On the fixture: 64–559, 496 bp.
- **Primers are declared in `assets/loci.json`,** as a property of the
  locus, with that locus's mismatch limit and product length range.

### 3.2 Scope

- **Say what the sequence is (principle 18).** Because the name alone no
  longer does, `validation.tsv`, `coords.gff`, `metadata.json` and the
  Barcodes tab state the region (e.g. `trnH-psbA spacer`) and method. The
  tab explains why its coordinates differ from the `psbA` gene on the map.
  Check whether Taxodactyl can accept extra text in the FASTA header.
- **Panel schema (principle 9).** Bump to `wf5/loci-panel/v2`. Proposed:
  a plain string still means "the CDS of this gene", and an object
  describes a primer-defined locus. Example only, values to be set:

  ```json
  "plant_pt": [
    "rbcL",
    {
      "gene": "psbA",
      "region": "trnH-psbA spacer",
      "method": "primers",
      "forward": {"name": "trnHf_05", "seq": "CGCGCATGGTGGATTCACAATCC"},
      "reverse": {"name": "psbA3f", "seq": "GTTATGCATGAACGTAATGCTC"},
      "max_mismatches": "TBD",
      "product_length": ["TBD", "TBD"],
      "source": "TBD (primer citation)"
    }
  ]
  ```

  Primers are written 5'→3'. A malformed entry fails loudly at parse. The
  panel is also read by `bin/validate_barcodes.py`, `bin/collate.py`,
  `bin/organelle_map.py`, `scripts/refdata/build_proteins.py` and
  `tests/integration/assertions.sh`, so update them together.
- **Negative clarity (principle 7).** Report distinct reasons: primer
  site not found, multiple products, product length out of range. Never
  choose silently between products.
- **Different validation.** No reading frame, stop codon, genetic code or
  protein identity applies. Those fields read "not applicable", not blank
  or failed.
- **Barcode coherence (spec §2, stage 13).** The rule that each barcode
  derives from a `cds.gff` row cannot hold here. The spec and the CI
  assertion need an explicit exception with an equivalent audit trail:
  primer positions and mismatches.
- **Geometry.** Search both strands and across the origin of a circular
  contig. The locus sits close to position 1, so this matters.
- **Tooling.** Compare an existing biocontainer (e.g. `seqkit amplicon`;
  seqkit is already pinned) with a small `bin/` script (rules 12, 14).

## 4. Open questions

1. What mismatch limit and length range suit plants broadly? Spacer length
   varies widely, so test the primers across RefSeq plastomes first.
2. Are other non-coding loci (`trnL`, 12S, 16S) wanted soon? If so,
   design the panel schema for them now.

## 5. Testing

- Unit tests (100 % branch coverage): both strands, across the origin,
  mismatches at and over the limit, one site missing, multiple products,
  length out of range, non-plastid target. A missing spacer gives a
  dropped `psbA` with a reason, never the CDS. Primers are absent from
  the emitted sequence. The map still draws and labels the `psbA` gene.
  Malformed panel entries are rejected.
- Stub run passes with any new process or param.
- Integration: `INT-PLANT-01-pt` recovers the locus and it lies between
  `trnH-GUG` and `psbA`. Assert that relationship, not coordinates
  (rule 19). The existing fixture is enough.

## 6. Spec updates

- spec §2 stage 13, §3 (barcode row and `EXTRACT_BARCODES`), §4.3 (panel
  schema) and §6a.2 (Barcodes tab).

## 7. Out of scope

- `trnL`, 12S and 16S, beyond leaving room for them in the schema.
- Improving barrnap's tRNA detection.

## Outcomes

_(fill in on completion)_
