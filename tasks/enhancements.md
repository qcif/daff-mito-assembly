## Worth doing now

1. **The `animal_mt` coverage gate overstates depth and so reports the wrong status** (task 68 note). It counts the full length of every recruited read, even when only 200 bp of it matched. R3-barcode20 reads 76× (`ok`) when the real mitochondrial depth is about 23× (`low_coverage`). This is a wrong status in front of users, not just untidiness, so I'd do it first. Basing the figure on aligned bases is a contained change. `INT-ANIMAL-01` also reads 294× against a cap of 300, so its expected bounds need checking at the same time.

2. **A failed diagnostic currently fails the whole sample** (task 61 item "Wider optional joins into COLLATE"). If BandageNG or `ORGANELLE_MAP` fails, the sample drops to `error`, even though the collate step already copes with those outputs being missing. The plastid map got much more complex in task 66, so this matters more now. The pattern for making them optional already exists for the NanoPlot reports.

3. **Start `plant_pt` assemblies at the conventional position** (task 76 follow-up b). Now that the chloroplast arm is finished, rotating to the GenBank convention (start of the LSC, at `trnH-GUG`) would make coordinates match reference genomes and give a stable map orientation. `animal_mt` already has a rotation step from task 76 to copy.

## Small fixes that could share one task

These are mostly in barcode extraction and reporting:
- Flag barcodes whose length isn't a whole number of codons in `validation.tsv`. Today `rbcL` at 1,451 nt, `matK` at 1,522 and `rpoB` at 3,205 all pass as valid.
- Add a guard so barcode extraction can't emit the same locus twice from one contig (task 75 f).
- Add a finding for a target longer than `expected_target_size.max_bp` (that setting is collected but never used), and mark collapsed tandem-duplicate samples in the run report (task 75 a and e).
- Link `error` rows in `run-report.html` to their logs (task 73).
- Move the barcode identity floor, currently hard-coded as `--min-identity 60` in [extract_barcodes.nf:39](modules/local/extract_barcodes.nf#L39), into `nextflow.config`. This fits the open design question about moving hard-coded script settings into parameters.

## Bigger items to schedule deliberately

- **Task 72, the Nextflow 26 strict-syntax migration (shelved).** The longer it waits, the more code it has to convert, and 26.04 can't start the workflow at all. A quiet polish phase is a good time for it, since its goal is no change in behaviour.
- **A per-position coverage depth track.** This is a real gain for the report, because depth dips show where an assembly may have gone wrong. It needs a new alignment stage, so it's a pipeline task, not a report tweak.

## Leave for now

These can't be done well yet. They need data we don't have or are expensive for unclear gain: the benchmark dataset, the deeper `plant_mt` fixture, threshold sweeps (recruitment, binning, barcode identity), masking against the full RefSeq plastid set, and the BandageNG layout determinism question.

## The todo list needs a tidy

- **The barcode identity-floor item is out of date.** It still argues from the "2/6 loci pass" numbers, but task 48's Outcomes record all 6 `animal_mt` loci now clearing the 60% floor. The item's own note says it becomes less urgent in that case. It should be rewritten or downgraded.
- Several items point to tasks 26 and 36 as upcoming, but both are now in `tasks/shelved/archived/`.
- The intron item still says `INT-PLANT-01-mt` never reaches barcode extraction, which stopped being true after task 35.

My suggested order is the coverage-gate fix, then making the diagnostics optional, then the `plant_pt` start position, with the small fixes batched into one task. I can draft any of these as task briefs, or tidy `todo.md` first.
