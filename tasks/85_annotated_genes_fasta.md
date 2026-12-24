# Task 85 — FASTA download of all annotated genes

**Phase:** Out-of-phase (report enhancement). Touches a `bin/*.py`
script, COLLATE outputs, the Assembly tab of `report.html`, and spec §6a.

**Status:** stub, not started. Expand §4 before execution.
**Precondition:** none. Lands before task 86_ncbi_blast_link.md, which
reuses the per-gene sequences.

## Overview

The report lets a reader download the whole assembled organelle (FASTA),
the annotation coordinates (GFF) and the recovered barcodes (FASTA). It
does not offer the sequences of the other annotated genes. To get one,
the reader has to cut it out of the assembly using the GFF, taking care
over strand and introns.

This task adds one multi-FASTA file holding the nucleotide sequence of
every annotated gene, published with the sample outputs and downloadable
from the report.

## 1. Constraints

- **One source of truth.** Sequences are cut from
  `organelle_assembly.fasta` at the coordinates in the final
  `organelle_annotation.gff`. Nothing is re-called or re-aligned.
- **Annotated genes are not barcodes.** `barcodes.fasta` stays the
  contractual output. The new file must be labelled so that nobody takes
  it for validated barcodes: it includes genes that failed or never went
  through barcode validation.
- **Single-file report** (spec §6a.1): the download is embedded and works
  offline.
- Logic lives in `bin/` with unit tests (rule 14).

## 2. Proposed scope

- Write `annotated_genes.fasta` with one record per annotated feature:
  CDS, tRNA and rRNA.
- Reuse `extract_cds_seq` (`bin/validate_barcodes.py`), which already
  handles strand and splicing. `parse_annotation_gff`
  (`bin/annotation_gff.py`) reads only mRNA/CDS rows, so tRNA and rRNA
  need extra handling.
- Headers are unique and self-describing, e.g.
  `>SAMPLE_psbA path1:507-1567(-) type=CDS source=miniprot`. Genes in
  the plastid inverted repeat occur twice, so the gene name alone is not
  unique.
- Add a "Genes FASTA" button beside the GFF button under *Genome
  annotation*. Hide it when there is no annotation.
- Leave out `secondary_loci`: they are not annotated (task 78).

## 3. Testing

- Unit tests: both strands, multi-exon, duplicated gene, tRNA/rRNA, empty
  annotation, unique headers. Report renders with and without the file.
- Stub run: the new output is declared and published.
- Integration: record count equals the GFF's gene feature count, and a
  `pass` CDS barcode's sequence equals the same gene's record. No new
  fixtures; no fixed counts (rule 19). Once task
  87_trnh_psba_spacer_barcode.md lands, `psbA` is an exception: its
  barcode is the spacer, while this file holds the gene.

## 4. Open questions

1. Spliced CDS or full genomic span (with introns) for multi-exon genes?
   Proposed: spliced CDS, stated in the header.
2. Is a protein FASTA wanted too? `TRANSLATE_ANNOTATION_CDS` already
   produces the translations.
3. Which process writes the file: COLLATE, or an existing annotation
   step that already has both the GFF and the target FASTA?

## 5. Spec updates

- spec §6a.2 (Assembly tab) and the renderer inputs list.
- spec §1 / §2: the new per-sample output.

## 6. Acceptance criteria

- The file is published and downloads from an offline copy of the report.
- flake8 clean, unit coverage maintained, stub and integration runs pass.
- A freshly rendered report is given to the user to inspect.

## Outcomes

_(fill in on completion)_
