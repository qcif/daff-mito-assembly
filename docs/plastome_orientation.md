# How plastomes are oriented

Published chloroplast genomes are written as LSC → IRb → SSC → IRa, starting
at the end of the large single-copy region (LSC) next to `psbA`. The workflow
writes `plant_pt` assemblies the same way when the assembly graph has the
usual three pieces (LSC, inverted repeat, SSC). This makes runs comparable
with each other and with GenBank records.

## The two choices

| Region | Set by the first of these genes found | If it reads the other way |
|---|---|---|
| LSC | `psbA`, `matK`, `rps3` | the whole circle is reversed |
| SSC | `ndhF`, `ccsA`, `psaC` | only the SSC is reversed |

Both SSC orientations exist in the plant, so neither is more correct. The
conventional one is shipped as `organelle_assembly.fasta`. The other is kept as
`diagnostics/plastid_isoforms/path2.fasta` and is the second panel of the gene
map.

The genes are set by `params.rotation_anchors.plant_pt`.

## Where to see what was done

`diagnostics/rotation.json`, under `plant_pt_frame`:

| Field | Values |
|---|---|
| `lsc` | `oriented` (already conventional), `reversed`, `no_anchor` |
| `ssc` | `oriented` (already conventional), `swapped`, `no_anchor` |
| `lsc_anchor`, `ssc_anchor` | the gene used, or null |
| `junctions` | `link_consistent`, `link_inconsistent`, `not_checked` |

`plant_pt_frame` is null when the graph did not have the three usual pieces;
the assembly is then left as it was.

The report says nothing when this worked. It warns when:

- **No LSC gene was found.** The LSC may read in either direction.
- **The assembly graph does not confirm how the regions join**
  (`link_inconsistent`). Sequence and genes at the region boundaries may be
  wrong.

If no SSC gene was found, the SSC is left as assembled. There is no warning,
because both orientations are valid.

Design and measurements: [spec §3.6](../spec/03-organelles.md#36-plastid-quadripartite-canonicalisation).
