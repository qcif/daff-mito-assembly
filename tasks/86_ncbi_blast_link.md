# Task 86 — NCBI BLAST link from the annotation table

**Phase:** Out-of-phase (report enhancement). Touches the Assembly tab of
`report.html`, `bin/report/report.py` and spec §6a. No pipeline stage
changes.

**Status:** stub, not started. Expand §4 before execution.
**Precondition:** task 85_annotated_genes_fasta.md, which provides the
per-gene sequences.

## Overview

The "Annotation statistics" table lists every protein-coding gene found
on the assembled organelle, with its position and how well it matches the
reference protein. A reader who sees a weak or surprising match will often
want to compare that gene with everything in GenBank. Today they must
extract the sequence and paste it into the NCBI website.

This task adds a link to each row that opens NCBI BLAST in a new tab with
the gene's sequence already filled in.

## 1. Constraints

- **Scope (principle 1).** Database search and taxonomic assignment
  belong to Taxodactyl. This is a convenience link for a person: the
  pipeline runs no search, and no BLAST result enters the report or
  `metadata.json`. The wording must not present it as identification.
- **Offline report (spec §6a.1).** The report must still open and work
  with no network. An outbound link the reader chooses to click is fine;
  loading anything from NCBI on open is not.
- **Data disclosure.** Clicking sends sample sequence to a third party.
  Nothing is sent before the click, the control says where it goes, and
  no sample ID or other metadata is included in the query. Sending the
  sequence this way was confirmed acceptable on 2026-12-24, as a
  convenience feature; no config switch is needed.

## 2. Proposed scope

- Add a per-row "BLAST" control to `#confidence-table` in
  `scripts/report/templates/components/assembly.html`. Consider a shared
  macro beside those in `macros/sequence-display.html`.
- Open the NCBI search form pre-filled rather than auto-submitting, so
  the reader can check the database and settings, e.g.
  `https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastn&PAGE_TYPE=BlastSearch&QUERY=<seq>`.
  Check these parameters against NCBI's current documentation.
- **Long genes.** A sequence in a URL may exceed browser or server
  limits. Test the longest plastid genes (`ycf1`, `ycf2`); if a GET link
  fails, use a small form POST or copy the sequence and open the empty
  form.
- Keep the base URL in one constant.

## 3. Testing

- Unit tests: a row with a sequence gets a correctly encoded link; a row
  without one gets no link; no sample ID appears in the link.
- Manual check of a short and a very long gene on the live site, recorded
  in Outcomes. No automated test calls NCBI (rule 19).

## 4. Open questions

1. `blastn` on the nucleotide sequence, `blastx`, or both? Proposed:
   `blastn` only.
2. Should the Barcodes tab get the same link? That moves closer to
   Taxodactyl's role, so it is not assumed here.
3. The table lists CDS features only. Do tRNA/rRNA genes need a link?

## 5. Spec updates

- spec §6a.2 (Assembly tab): the link, and that it is user-initiated.

## 6. Acceptance criteria

- Every row with a sequence opens a pre-filled NCBI search.
- The report makes no network request until the link is clicked.
- flake8 clean, unit tests pass, and a freshly rendered report is given
  to the user to inspect.

## Outcomes

_(fill in on completion)_
