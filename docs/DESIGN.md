# gfapdefinisher design brief

The prototype has a working `finish` command that lists per-end candidate records and writes graph-contiguous FASTA and AGP outputs. `curate` replays a reviewed recipe to build the curated assembly. DF5120 is the current validation case.

## 1. Goal

A harness on top of hifiasm. It reads the hifiasm string graphs (`p_utg`, `r_utg`) and uses pre-computed biological annotations (USCOs, rDNA, telomeres, contaminant calls) to reach T2T germline chromosomes. It is not a de novo assembler. It must benefit from hifiasm's own graph refinement, so it never re-implements read walking.

It unifies two formerly separate efforts:
- chromosome-end resolution beyond somatic telomere junctions (PDE forks, rDNA, satellites);
- uncollapsed-allele / haplotype resolution in outcrossers (USCO + depth + topology).

The current benchmark is DF5120 (`nxOscSper1`). Use it to evaluate germline end recovery without isolate-specific recipes.

## 2. Principles (non-negotiable)

1. **Germline end completion requires evidence of the distal telomere, and `finish` never decides it.** A telomere at a PDE cut can cap a somatic end while the germline tip remains missing. `finish` leaves every end as found and lists, per end, the terminal record and each candidate record with its evidence (see *Candidate end records*). No end is called capped, complete or resolved by exclusion, sort order, k-mer family identity or a heuristic pick. A reviewer chooses caps and records them in a recipe that `curate` replays. For DF5120 chromosome II, the available reads are too short to resolve the rDNA array: `finish` retains the assembler's rDNA copies in a consistent rDNA orientation and records uncertain joins as AGP gaps. Internal copy order, presence, copy count, and unknown gap lengths remain uncertain.
2. **No arbitrary thresholds.** Fork classification must come from sequence composition (genuine terminal telomere vs internal telomeric repeats vs other), depth contrast and topology, not from lengths such as "stub < 10 kb". Any parameter that remains must be named, justified and read from one policy file.
3. **PDE breakpoints are inferred from the graph.** There is no external breakpoint BED. The fork is the evidence.
4. **No full read-set alignment is precomputed in production.** Round 1 inspects the graph, then extracts only relevant reads (hifiasm `A` lines, flank baiting) for targeted mapping. For prototype speed, fished alignments are precomputed (see section 5).
5. **Variable-size satellite gaps are declared, never filled by `finish`.** DF5120 chr IV and V 3' gaps are true variable-length tandem repeats (reads disagree on size). `finish` declares an N gap sized to the median of the spanning reads and records their count, length distribution and read IDs in `resolutions.tsv` and the AGP. A reviewed recipe can carry one continuous supported read sequence across the gap through `curate`, so the repeat is represented without `finish` copying read sequence or building a consensus.
6. **The output holds only sequence copied from a named input record.** `finish` writes graph-contiguous unitig sequence and declared N gaps. It writes no motif repetition, consensus, templated rDNA or tract stitched from several records. A join whose dovetail overlap lies inside a telomeric tract is not made, because it would fuse one tract from two records.
7. **Lossless graph.** Preserve GFA overlap CIGARs, `rd:i:` and `A` lines. Do not convert to a blunt variation graph (odgi/vg).
8. **Phased subgenome paths are the ideal outcrosser output**, feasibility unknown. Design data structures so a walk can carry haplotype/subgenome labels; do not promise it yet.

## 3. Architecture

- **Graph core**: bidirected segments (two ends per unitig), `S`/`L`, CIGAR-aware overlap excision (exact `kM` and indel CIGARs).
- **Provenance store**: `A` lines streamed into an indexed on-disk table (SQLite/DuckDB), not Python heap. Query by segment, read id, haplotype tag.
- **Annotation layer**: pre-computed tables projected onto nodes (telomere tracts, rDNA, USCOs, contaminant class). Annotations are inputs, never computed inside the tool.
- **Classifiers**: fork/terminus classification; haplotype/bubble classification.
- **Walker + bridge engine**: path solving, targeted read fishing and spanning-read N gaps. No consensus sequence is built.
- **Emit**: FASTA + AGP v2.1 + audit (junction table, gap table, per-end evidence).

Optional compiled core (Rust/PyO3) was suggested by the "GFA String Graph Tool Evaluation" doc for scale. Not needed for DF5120 (~45 Mb); revisit only if larger genomes demand it.

## 4. Prior art in other repos: port vs avoid

Locations: `PDE_origin/scripts/assembly/hifiasm_t2t/`, `PDE_origin/scripts/analysis/usco_haplotype_toolkit.py`, `sanger_curation/nf-core-pdefinisher/`. Read the code before reusing; line ranges from the survey may have drifted.

**Reuse (adapt, add tests):**
- GFA `S`/`L` parsing, strand-aware edge storage (`graph.py`); overlap verification and merge (`overlap.py`).
- `A`-line / `rd:i` parsing and the depth-peak calibration for `asm.log` (hom/het peak quirk when `peak_het` is -1) in `usco_haplotype_toolkit.py`.
- Bidirected reachability with homologous-pair exclusion (bubble classes) from the USCO toolkit.
- Inverted telomere palindrome detection (`telomere.py`), as an artifact check.
- AGP block accumulator and `strip_terminal_gaps` (`pde_generate_agp.py` in nf-core-pdefinisher).
- Terminus resolution hierarchy and the rDNA cassette concept from nf-core-pdefinisher, as the statement of intent for end resolution.

**Do not carry over:**
- `net_ext < 10000` somatic-stub rule and the hand-weighted candidate score (`extender.py`).
- GC window host filter (`contamination.py`); replaced by Tiara calls.
- Hardcoded DF5120 recipes and the embedded patch sequence (`recipes.py`).
- abPOA gap consensus (`gap_resolver.py`): `finish` builds no consensus sequence.
- Fixed 2 kb terminal window and fixed 6-hop BFS limit; fixed minor-allele ratio 0.35.
- Any logic that treats an rDNA end as a legitimate terminus.

### 4a. nf-core-pdefinisher (the predecessor; read it first)

Repo: `/Users/pgonzale60/Documents/research/sanger_curation/nf-core-pdefinisher` (branch `dev`). It is the source of the project's intent: resolve absolutely every chromosome end. It works on scaffolded, semi-curated assemblies plus read BAMs, and models ends as open ports with valency conservation (`curationsynthesis/models.py`: `Port`). gfapdefinisher keeps that goal but works directly on the hifiasm graph instead of on scaffolds. How the two relate long term (replacement, wrapper, or a graph front end feeding it) is undecided until a working version exists.

Pieces that state the intended behaviour, to read and mirror at the logic level:
- `terminus_resolver.py`: the terminus hierarchy (rDNA array precedence, somatic boundary vs germline tip, unitig/read capping, satellite-linked distal telomere, uncapped subtelomere walk). Reimplement against graph evidence, not BAM clips.
- `rdnacassetteresolver/.../pde_rdna_cassette_resolver.py`: single-copy anchor + rDNA monomer + distal telomeric unitig, with a complexity gatekeeper (`DEFER_COMPLEX_RDNA_LOCUS`). Basis for the cassette model to be built here.
- `telomerewalker/.../teloscaffold/repeat_scaffolder.py` and `telocapping/unitig_capper.py`: satellite-linked telomere scaffolding and unitig capping with overlap excision.
- `targetedgapassembly/.../consensus_bridge.py`: spanning-read candidates and abPOA bridging.
- `curationagpgenerator/.../pde_generate_agp.py`: AGP v2.1 block accumulator.
- `assets/curation_policy.json`: the single source of truth for parameters ("policy parameters must not be hardcoded"). Copy this pattern. Caution: its values (e.g. `min_repeats` 15, `terminal_window_bp` 10000, `chimeric_terminus_max_dist_bp` 50000) are still fixed numbers and have not been shown to be non-arbitrary; each one adopted here needs a justification or a data-derived replacement.
- Its pipeline stages (reconnaissance, synthesis, resolution engines, surgery, evaluation) are the end-to-end flow gfapdefinisher must eventually be able to replace or feed.

## 5. Inputs for DF5120

Local: `data/benchmark/DF5120/` (gitignored; re-fetch from Farm22 if missing).
Farm22 hifiasm dir: `/lustre/scratch122/tol/teams/blaxter/users/pg17/nf_scratch/assemblies/Oscheius_sp_DF5120/results/nxOscSper1.pri/hifiasm/`
Farm22 precompute dir: `.../Oscheius_sp_DF5120/analysis/gfapdefinisher_precompute/`

| File | Source | Notes |
| --- | --- | --- |
| `asm.p_utg.gfa.gz`, `asm.r_utg.gfa.gz`, `asm.p_ctg.gfa.gz`, `asm.log` | hifiasm | core graph; `asm.p_utg.fa.gz` also on Farm22 |
| `tiara_unitigs.txt` | Tiara 1.0.3 on `asm.p_utg.fa` | deep-learning contaminant call; Tiara drops sequences < 3000 bp by default, so short unitigs may have no call. Check coverage before relying on it |
| `compleasm_unitigs_full_table.tsv` | compleasm 0.2.8, `chromadorea_odb12`, on `p_utg` | S 97.34%, D 1.51%. Only `p_utg`; `r_utg` USCOs not computed |
| `barrnap_rdna.gff`, `barrnap_rdna_hits.fa` | barrnap 0.9 `--kingdom euk` | 435 features; cassette model to be built during development |
| `tidk_telomeres_telomeric_repeat_windows.tsv` | tidk 0.2.7 `search TTAGGC`, 1 kb windows | 0.2.7 is the version in the cache; confirm whether a newer tidk was intended |
| `hifi_to_flanks.paf`, `ont_to_flanks.paf`, `test_flanks.fa`, `gap3_abpoa_input.fa`, `gap3_consensus.fa` | earlier hifiasm_t2t validation | fished against specific gap flanks of an earlier run; regenerate if flank definitions change |
| `nxOscSper1.1_GRS.fasta` | curated GRS loci | recovery audit set (13 loci) |
| `nxOscSper1.germline_T2T_validated.fa` | hifiasm_t2t checkpoint | Three satellite gaps and an uncapped rDNA end |

Raw reads (not staged): HiFi `.../tol_nematodes/Oscheius_sp_DF5120/genomic_data/nxOscSper1/pacbio/nxOscSper1_DF5120_hifi.hifi.fastq.gz`; ONT `.../genomic_data/nxOscSper1/ont/nxOscSper1.ont.combined.fastq.gz`.

Known gaps: no `r_utg` USCO table; tidk run was TTAGGC only; Tiara short-unitig coverage unchecked.

## 6. Validation (not tuning targets)

The baseline below predates #98: `finish` then placed satellite and rDNA caps by k-mer and orientation heuristics and read patches by spanning reads. It now lists candidates and calls no end capped, complete or resolved. On the DF5120 baseline at `796d9f1`, `finish` used the `p_utg` graph, Tiara, Barrnap, and the staged ONT PAF and spanning reads. The six chromosome sequences carry telomeric tracts at both ends. The per-end evidence still has several open points.

- **IV 3′ and V 5′ in output coordinates.** The end ledger calls both core-unitig caps complete. Both ends have candidate germline continuations in the raw unitig graph (`r_utg`). Check the core-to-germline paths and the connections to distal telomeric sequence with ONT evidence. The output recovers only 0.2% and 15.2% of the corresponding curated terminal GRS loci, respectively.
- **II 5′.** Retain the oriented rDNA scaffold and its nine unknown-length AGP gaps. The run chooses the distal cap heuristically and marks the end `resolved=True`. Report support for the two flanks and the uncertainty of the array joins explicitly. The AGP places 397,594 bp before the core component, including the telomere-side component and gap placeholders. The cassette length fields report 8,311,179 bp because they include the core.
- **III 5′.** The satellite chain has two unknown-length gaps and zero spanning reads in the ledger. Its placement remains provisional.
- **Contamination (resolved).** The baseline emitted 157 Tiara-bacterial unitigs totaling 31,754,011 bp as standalone single-component scaffolds. None sat inside a chromosome. `finish` no longer seeds scaffolds from Tiara contaminants. It writes them to `excluded.fasta` with `excluded_by=tiara:<class>`, which leaves 15 scaffold records for DF5120. A resolution can still place a contaminant-called unitig inside a chromosome path. In PS1017, `utg000105l` (Tiara bacteria) is the germline branch of the `utg000016l` 5′ PDE fork: it has a 7,826 bp dovetail to the core and 15× depth against 50×. Its sister stub is also called bacterial. These calls suggest that Tiara misclassifies some eliminated sequence.

Using minimap2 `-x asm5` and merging query intervals at MAPQ ≥ 20, the six chromosome sequences cover 731,792 of 828,758 curated GRS bases (88.3%) across 13 loci. The same calculation gives 545,904 bases (65.9%) on the checkpoint assembly. The earlier toolkit's 97.15% used an undocumented calculation.

### End uncertainty catalog

A satellite longer than the reads, with no variants to phase its copies, cannot be assembled. `finish --nominate-super` therefore also writes `end_catalog.tsv` (one row per chromosome end) and `ambiguity_groups.tsv`. They record what the data establish at each end and which endings remain possible beyond that point.

- **Certain part and horizon.** The walk starts at the object's longest unitig and moves outward while each join is a graph overlap, read-supplied sequence, or an `ont-spanning` gap. The horizon is the last certain port. Its reason is `satellite` (next join is a `satellite-kmer` gap), `rdna` (`rna_tangle` gap), `core_telomere` (telomere on a core-depth unitig: the somatic end, with any germline extension absent from the graph), `no_telomere`, `no_graph_edge`, or `gap`.
- **Candidate endings.** These are orphan telomeric caps linked to the horizon, with the evidence for each link. The evidence types are `graph` (reachable outward), `reads:n` (spanning reads under the `finish` boundary rules), `read-anchor:n`, `satellite-kmer` (a label: the tip k-mer recurs in the cap, which never selects it) and `rdna` (rDNA horizon and rDNA-bearing cap). `read-anchor:n` counts reads that leave the horizon at its boundary and align to the cap at MAPQ ≥ `ont.min_catalog_link_mapq`, possibly inside it. A cap that another end reaches through certain joins is a resolved occurrence and links no end.
- **Groups.** Ends are grouped when they share a candidate cap or an unresolved unitig, which is the graph-collapse criterion. Ends with merely similar repeat families are not grouped. A group with two or more ends lists the fusion interpretations that sequence alone permits, for exclusion with Hi-C. Caps linked to no end appear as groups without ends.
- **Categories.** The category describes the as-found walk and is not a call. `terminal_tract` means certain joins reach a non-core unitig whose outward end carries a telomere tract. `bounded` means the candidates belong to this end only, `shared` means another end shares them, and `open` means there is no candidate. `finish_choice` records the telomeric record the scaffold holds beyond the horizon across an uncertain declared gap; it is a placement, not a cap decision. An answer is certain when it holds for every candidate.

DF5120 with ONT has eight `terminal_tract` ends. Each of the other four is `bounded`, and no two ends share an ending.

| End (published) | Output end | Horizon | Candidate endings |
| --- | --- | --- | --- |
| II 3′ | `SUPER_2:5p` | `utg000207l-`, rDNA | `utg000053l-`, `utg000098l+`, `utg000213l+`, all rDNA-bearing |
| III 5′ | `SUPER_5:5p` | `utg000103l+`, `no_telomere`; its tip carries a 132 bp satellite label | `utg000150l-` (satellite k-mer label only). Anchored reads extend up to 19.7 kb past the horizon without reaching it. |
| IV 3′ | `SUPER_3:3p` | `utg000009l+`, core telomere | `utg000056l+` (2 read anchors; curated cap), `utg000197l+` (5 spanning reads, 2 anchors), `utg000160l+` (1 spanning read). The three caps share repeat k-mers. |
| V 3′ | `SUPER_6:5p` | `utg000004l-`, core telomere | `utg000126l-` (4 spanning reads; curated cap), `utg000153l+` (15 read anchors; the somatic stub used by an older flank set) |

`utg000056l` and `utg000126l` lie beyond telomeres on core unitigs, so `finish` does not place them. The catalog lists both curated caps as candidates. Groups in PS1017 show the limit of the graph criterion. Without ONT input, most PS1017 ends stop without a telomere, and their outward graph regions merge through large tangles. One group links five ends through 53 unitigs.

#### Candidate end records

`end_candidates.json` lists every chromosome end, not only open ones, as one record. `finish` never writes a capped, complete or resolved verdict into it. Each end has an `as_found` record (the horizon unitig, which is the terminal record the scaffold ends with) and, under `candidates`, every candidate record. Both kinds carry the same observed attributes in `as_found` and in each candidate's `record`:

| Field | Meaning |
| --- | --- |
| `record`, `strand` | GFA unitig and the orientation whose outward end faces the chromosome tip |
| `length` | Unitig length in bp |
| `tract` | `repeats`, `bp`, `offset_bp` (tip to tract) and `start`/`end` (zero-based half-open on the forward record) of the terminal telomere tract, with `terminal` (meets the terminal tract policy); `null` without a tract |
| `depth`, `depth_ratio`, `depth_class` | Unitig depth, its ratio to core coverage, and `core`, `germline_like` (inside the `stoichiometry` germline ratio range) or `indeterminate`. The class is an attribute and never a cap decision. |
| `graph_links` | Ports reachable from the outward end through dovetail edges |
| `labels` | `rdna` (rDNA hits on the unitig) and `satellite` (recurring tip k-mer, `ont.satellite_label_kmer_bp` and `ont.satellite_label_min_repeats`) |

A candidate adds `spanning_reads` and `anchor_reads`, the molecule counts behind its evidence; `as_found` adds `reads_at_horizon`. Scaffold coordinates are in `horizon.reference`. `category` follows the *Categories* rule above. `version` 2 adds `as_found`, the candidate `record`, `spanning_reads` and `anchor_reads`, and lists ends that already carry a tract.

#### Anchored end candidates (`end_candidates.json`)

`finish --nominate-super` also writes `end_candidates.json` (`version` 2), the contract for Nextflow steps that approve an edit. `end_catalog.tsv` and `ambiguity_groups.tsv` keep their columns; `candidate_molecules` stays the union of every molecule behind a candidate, and the JSON separates them. One family-support change applies to both: a family supports a cap for an end only when it is also placed on that end's certain flank or on a read anchored at the horizon. Before, a family placed only on the cap was attached to every end that reached the cap.

- **Identity.** Each open end lists its horizon (port, reason, and AGP span in the output FASTA) and its candidates. A candidate has an ID `<end_id>><distal port>` and paths with IDs `<candidate_id>#<layer><n>`. `sources` records the path and SHA-256 of the primary GFA, the output `scaffolds.fasta`, and, when given, the raw GFA, the end-evidence JSON and both PAFs. `--end-evidence` must match the primary GFA digest, and the raw one when `--raw-gfa` is given.
- **Evidence types.** `family` is phase support from end-evidence families, with `molecule_ids` of their members. `anchor` is reads that leave the horizon and align to the cap. `spanning` is molecules that cross the junction, with oriented flank coordinates (`left` on the horizon port, `right` on the cap, in the walk orientation of the port) and the layers that place them. `graph` and `raw-graph` mean a path exists; `satellite-kmer` and `rdna` are as in the catalog. A molecule counts once per junction across the primary and raw layers.
- **Paths.** The primary path is the shortest oriented walk from the horizon to the cap through each distinct first hop, so alternatives through shared repeats survive. A walk is at most `ont.max_proposal_path_segments` segments. With `--raw-gfa`, a raw path joins a raw record equivalent to the horizon to one equivalent to the cap. Equivalence comes from a family consensus placed on both layers, oriented by the two placement strands. A cap's raw record uses only families placed on that cap and on none of the end's other caps, so a shared family adds no raw path for either cap.
- **Status.** Family support is shared by every member of a repeat family and never separates candidates. Only spanning molecules do. A candidate is `unique` when no other cap of its end and no other end's candidate shares its cap, unless its end is `shared` and no molecule spans its junction, which makes it `ambiguous`. It is `preferred` when it has spanning molecules that span no rival and no rival has its own, `alternative` to a preferred rival, and otherwise `ambiguous`. `unique` says only that no rival exists. `physical_support` says whether a graph path, anchored read or spanning molecule backs the candidate, so a candidate resting on `family`, `satellite-kmer` or `rdna` alone has none. Every competing candidate stays listed with its `competing_candidate_ids`. `families` list every end and cap a family supports. A family is `assigned` only if each of its ends has a `unique` or `preferred` candidate, and otherwise `unassigned`. They also carry `observed_placements` and the member tract range.
- **rDNA.** For an rDNA horizon the end carries `rdna.flank_linkage` (`confirmed`: the certain joins reaching the horizon) apart from `rdna.array`, where `sequence` and `copy_order` stay `unresolved`. `distal_flank_linkage` is `confirmed` for a candidate only when molecules span to it. The `rdna` evidence type is cap content, not linkage.

## 7. Benchmark order and Hi-C evaluation

Finish the DF5120 investigation first. Use high-coverage JU75 as the next case. Its close relationship to CEW1 and the expectation of end-only DNA elimination give a hypothesis to test when auditing chromosome ends and checking for internal GRS.

The [DF5120 graph refinement audit](DF5120_GRAPH_REFINEMENT.md) compares the existing chromosome FASTAs against both hifiasm unitig graphs. The [DF5120 terminal evidence audit](DF5120_TERMINAL_EVIDENCE.md) traces the historical curation across all 12 ends and explains which placements the staged checkpoint and regression test miss.

Keep graph-guided refinement of existing Hi-C-linked chromosome assemblies open as a design option. Start the comparison from the reviewed chromosome scaffolds and use the graph and read evidence to identify specific candidate corrections. In PS2068, account for retained allelic variants and preserve prior allele choices unless the evidence supports changing them. Compare the corrections and their support with the graph-first workflow before choosing a direction.
