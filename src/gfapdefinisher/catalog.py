"""Chromosome-end uncertainty catalog.

For every chromosome end, separate what the graph and reads establish from what
`finish` placed in the scaffold. Nothing here calls an end capped, complete or resolved:
the catalog lists the as-found terminal record and every candidate record with its evidence.

- **Certain part**: components from the core outward while each join is a graph
  overlap or read-supplied sequence.
- **Horizon**: the last certain port. Beyond it the end enters sequence the data
  cannot place: an unresolved repeat gap, or a telomere on a core-depth unitig
  (the somatic end; any germline extension is absent from the graph).
- **Candidate endings**: orphan telomeric caps linked to the horizon by graph
  reachability, spanning reads, the tip satellite k-mer, or rDNA content. Caps that
  another end reaches through certain joins are occurrences already placed and link no end.
- **Ambiguity groups**: connected components of ends and the unitigs they share.
  Two or more ends in one group admit a fusion interpretation from sequence alone.
"""

from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter, deque
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from enum import StrEnum
from io import DEFAULT_BUFFER_SIZE
from pathlib import Path
from typing import Any

from gfapdefinisher.graph import BidirectedGraph
from gfapdefinisher.models import SegmentPort, Strand
from gfapdefinisher.policy import DEFAULT_POLICY, Policy
from gfapdefinisher.resolver import (
    OntBridgingEngine,
    PafHit,
    SpanningRead,
    _port_boundary_slack,
    parse_paf_hits,
    reverse_complement,
)

CHROMOSOME_PREFIX = "SUPER_"


def tip_satellite_kmer(oriented_seq: str, window: int, policy: Policy = DEFAULT_POLICY) -> tuple[str, int] | None:
    """Return the dominant non-telomeric k-mer in the outward tip of an oriented sequence.

    The tip is the last ``window`` bases. Returns ``(kmer, count)`` when the most
    frequent k-mer recurs at least ``ont.satellite_label_min_repeats`` times and is not a
    canonical telomeric repeat; otherwise ``None``. The result labels candidates; it never
    selects or caps an end.
    """
    if len(oriented_seq) < window:
        return None
    kmer_bp = policy.ont.satellite_label_kmer_bp.value
    tip = oriented_seq[-window:]
    kmers = Counter(tip[i : i + kmer_bp] for i in range(len(tip) - kmer_bp + 1))
    if not kmers:
        return None
    top_kmer, top_cnt = kmers.most_common(1)[0]
    if top_cnt < policy.ont.satellite_label_min_repeats.value:
        return None
    if policy.telomere.motif_forward.value in top_kmer or policy.telomere.motif_reverse.value in top_kmer:
        return None
    return top_kmer, top_cnt


class EndCategory(StrEnum):
    """Structure of an end's as-found walk. It describes the evidence and calls nothing capped."""

    TERMINAL = "terminal_tract"
    BOUNDED = "bounded"
    SHARED = "shared"
    OPEN = "open"


class HorizonReason(StrEnum):
    SATELLITE = "satellite"
    RDNA = "rdna"
    CORE_TELOMERE = "core_telomere"
    NO_TELOMERE = "no_telomere"
    NO_GRAPH_EDGE = "no_graph_edge"
    GAP = "gap"


_LINKAGE_REASON = {"satellite-kmer": HorizonReason.SATELLITE, "rna_tangle": HorizonReason.RDNA}
# Gap linkages whose order and orientation the data establish; only the sequence is absent.
_CERTAIN_GAP_JOIN = {"ont-spanning": "read-gap", "graph": "graph-gap", "graph-walk": "graph-gap"}


@dataclass(frozen=True, slots=True)
class FlankHit:
    """A molecule alignment to a flank, in the walk orientation of the flank port.

    ``start``/``end`` are zero-based half-open on the flank sequence read along the
    walk; ``read_start``/``read_end`` are on the molecule as sequenced.
    """

    record: str
    orientation: str
    start: int
    end: int
    read_start: int
    read_end: int
    aligned_strand: str


@dataclass(frozen=True, slots=True)
class SpanningFlanks:
    """How one graph layer places a molecule across a junction."""

    layer: str
    walk_strand: str
    left: FlankHit
    right: FlankHit
    gap_start: int
    gap_end: int


@dataclass(frozen=True, slots=True)
class SpanningSupport:
    """An original molecule spanning a junction, once per junction across graph layers."""

    molecule_id: str
    flanks: tuple[SpanningFlanks, ...]


@dataclass(frozen=True, slots=True)
class GraphPath:
    """Oriented walk through one graph layer, from the flank port to the distal cap port."""

    layer: str
    ports: tuple[str, ...]
    anchor_families: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class CandidateEnding:
    """A telomeric cap the end may terminate in, with the evidence linking it.

    ``molecule_ids`` is the union of every molecule behind the candidate (legacy
    `candidate_molecules` column); the typed fields separate how each supports it.
    """

    port: str
    evidence: tuple[str, ...]
    family_ids: tuple[str, ...] = ()
    molecule_ids: tuple[str, ...] = ()
    family_molecule_ids: tuple[str, ...] = ()
    anchor_molecule_ids: tuple[str, ...] = ()
    spanning: tuple[SpanningSupport, ...] = ()
    paths: tuple[GraphPath, ...] = ()

    def format(self) -> str:
        return f"{self.port}[{','.join(self.evidence)}]"


@dataclass(frozen=True, slots=True)
class EndEvidenceMember:
    """Observed read end belonging to a phased telomere family."""

    end_id: str
    molecule_id: str
    read_end: str
    tract_start: int
    tract_end: int


@dataclass(frozen=True, slots=True)
class HaplotypePattern:
    """Local aggregate haplotype pattern within a phased telomere family."""

    pattern_id: str
    read_count: int
    alleles: str


@dataclass(frozen=True, slots=True)
class EndEvidenceFamily:
    """Phased telomere family record keyed by cluster_id."""

    cluster_id: str
    members: tuple[EndEvidenceMember, ...]
    haplotype_patterns: tuple[HaplotypePattern, ...] = ()


@dataclass(frozen=True, slots=True)
class ConsensusPlacement:
    """Oriented placement of a family consensus on a primary or raw graph unitig."""

    cluster_id: str
    source: str
    record: str
    strand: str
    start: int
    end: int
    target_bp: int
    consensus_start: int
    consensus_end: int
    matches: int
    alignment_bp: int
    mapq: int
    family_molecules: int
    patterns: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class PhasedEndEvidence:
    """Validated version-1 phased telomere end-evidence payload."""

    version: int
    coordinate_system: str
    graph_sha256: Mapping[str, str]
    families: tuple[EndEvidenceFamily, ...]
    consensus_placements: tuple[ConsensusPlacement, ...]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(DEFAULT_BUFFER_SIZE), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_end_evidence(path: Path, primary_gfa: Path | None = None, raw_gfa: Path | None = None) -> PhasedEndEvidence:
    """Load and validate a version-1 phased end-evidence JSON file."""
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, Mapping):
        raise ValueError("End-evidence JSON must be an object")
    version = data.get("version")
    if isinstance(version, bool) or version != 1:
        raise ValueError(f"Unsupported end-evidence version: {version!r}")
    coord_sys = data.get("coordinate_system")
    if coord_sys != "zero-based half-open on forward sequences":
        raise ValueError(f"Unsupported end-evidence coordinate_system: {coord_sys!r}")
    graph_sha256 = data.get("graph_sha256")
    if not isinstance(graph_sha256, Mapping) or not isinstance(graph_sha256.get("primary"), str):
        raise ValueError("End-evidence JSON must include graph_sha256.primary")
    for layer, gfa in (("primary", primary_gfa), ("raw", raw_gfa)):
        if gfa is None:
            continue
        expected = graph_sha256.get(layer)
        if layer == "raw" and expected is None:
            continue
        actual_sha = sha256_file(gfa)
        if expected != actual_sha:
            raise ValueError(
                f"{layer.capitalize()} GFA SHA-256 mismatch: end-evidence expects {expected}, "
                f"but {gfa} has {actual_sha}"
            )

    families: list[EndEvidenceFamily] = []
    for fam in data.get("families", []):
        members = tuple(
            EndEvidenceMember(
                end_id=str(m["end_id"]),
                molecule_id=str(m["molecule_id"]),
                read_end=str(m["read_end"]),
                tract_start=int(m["tract_start"]),
                tract_end=int(m["tract_end"]),
            )
            for m in fam.get("members", [])
        )
        patterns = tuple(
            HaplotypePattern(
                pattern_id=str(p["pattern_id"]),
                read_count=int(p["read_count"]),
                alleles=str(p["alleles"]),
            )
            for p in fam.get("haplotype_patterns", [])
        )
        families.append(
            EndEvidenceFamily(
                cluster_id=str(fam["cluster_id"]),
                members=members,
                haplotype_patterns=patterns,
            )
        )

    placements: list[ConsensusPlacement] = []
    for pl in data.get("consensus_placements", []):
        source = str(pl["source"])
        if source not in ("primary", "raw"):
            raise ValueError(f"Invalid consensus_placement source: {source!r}")
        strand = str(pl["strand"])
        if strand not in ("+", "-"):
            raise ValueError(f"Invalid consensus_placement strand: {strand!r}")
        raw_patterns = pl.get("patterns", "")
        pat_tuple = tuple(p.strip() for p in str(raw_patterns).split(",") if p.strip())
        placements.append(
            ConsensusPlacement(
                cluster_id=str(pl["cluster_id"]),
                source=source,
                record=str(pl["record"]),
                strand=strand,
                start=int(pl["start"]),
                end=int(pl["end"]),
                target_bp=int(pl["target_bp"]),
                consensus_start=int(pl["consensus_start"]),
                consensus_end=int(pl["consensus_end"]),
                matches=int(pl["matches"]),
                alignment_bp=int(pl["alignment_bp"]),
                mapq=int(pl["mapq"]),
                family_molecules=int(pl["family_molecules"]),
                patterns=pat_tuple,
            )
        )

    return PhasedEndEvidence(
        version=version,
        coordinate_system=coord_sys,
        graph_sha256=dict(graph_sha256),
        families=tuple(families),
        consensus_placements=tuple(placements),
    )


@dataclass(slots=True)
class EndCatalogEntry:
    """Certainty assessment for one chromosome end."""

    object_id: str
    side: str
    certain_ports: tuple[str, ...]
    certain_joins: tuple[str, ...]
    horizon_port: str
    horizon_reason: HorizonReason | None
    finish_choice: str | None = None
    finish_linkage: str | None = None
    tip_repeat_kmer: str | None = None
    tip_repeat_period_bp: int | None = None
    reads_at_horizon: int | None = None
    max_read_overhang_bp: int | None = None
    candidates: list[CandidateEnding] = field(default_factory=list)
    block_unitigs: tuple[str, ...] = ()
    group_id: str | None = None
    category: EndCategory = EndCategory.TERMINAL

    @property
    def end_id(self) -> str:
        return f"{self.object_id}:{self.side}"


@dataclass(slots=True)
class AmbiguityGroup:
    """Ends and candidate endings connected through shared unresolved unitigs."""

    group_id: str
    ends: tuple[str, ...]
    candidate_endings: tuple[str, ...]
    shared_unitigs: tuple[str, ...]

    @property
    def fusion_interpretations(self) -> tuple[str, ...]:
        return tuple(f"{a}<->{b}" for i, a in enumerate(self.ends) for b in self.ends[i + 1 :])


@dataclass(frozen=True, slots=True)
class _Item:
    kind: str  # "W" for a sequence component, otherwise the gap component type
    port: str | None = None
    linkage: str | None = None


def _port(sym: str) -> SegmentPort:
    return SegmentPort(sym[:-1], Strand.from_symbol(sym[-1]))


def _flip(sym: str) -> str:
    return sym[:-1] + ("-" if sym.endswith("+") else "+")


def _outward_items(records: Sequence[Any], side: str, graph: BidirectedGraph) -> list[_Item] | None:
    """Components from the object's longest unitig to the chromosome tip, in walk orientation.

    The longest unitig anchors the walk because depth alone cannot separate core
    unitigs from collapsed rDNA or satellite unitigs.
    """
    items = [
        _Item("W", port=f"{r.component_id}{r.orientation}")
        if r.component_type == "W"
        else _Item(r.component_type, linkage=str(r.orientation))
        for r in sorted(records, key=lambda r: r.part_number)
    ]
    if side == "5p":
        items = [_Item("W", port=_flip(it.port)) if it.port else it for it in reversed(items)]
    lengths = [
        (graph.segments[it.port[:-1]].length, i)
        for i, it in enumerate(items)
        if it.port and it.port[:-1] in graph.segments
    ]
    if not lengths:
        return None
    return items[max(lengths)[1] :]


def _tip_period(oriented_seq: str, kmer: str, window: int) -> int | None:
    tip = oriented_seq[-window:]
    pos = [i for i in range(len(tip) - len(kmer) + 1) if tip.startswith(kmer, i)]
    spacings = Counter(b - a for a, b in zip(pos, pos[1:], strict=False))
    return spacings.most_common(1)[0][0] if spacings else None


def _oriented_sequence(graph: BidirectedGraph, sym: str) -> str:
    seq = graph.segments[sym[:-1]].sequence or ""
    return seq if sym.endswith("+") else reverse_complement(seq)


def _compose(*strands: str) -> str:
    """Strand of a chain of relative orientations."""
    return "-" if sum(s == "-" for s in strands) % 2 else "+"


def _flank_hit(hit: PafHit, port: SegmentPort) -> FlankHit:
    forward = port.strand == Strand.FORWARD
    start, end = (hit.tstart, hit.tend) if forward else (hit.tlen - hit.tend, hit.tlen - hit.tstart)
    return FlankHit(
        record=port.name,
        orientation=port.strand.to_symbol(),
        start=start,
        end=end,
        read_start=hit.qstart,
        read_end=hit.qend,
        aligned_strand="+" if (hit.strand == "+") == forward else "-",
    )


def _spanning_support(sr: SpanningRead, left: SegmentPort, right: SegmentPort, layer: str) -> SpanningSupport:
    flanks = SpanningFlanks(
        layer=layer,
        walk_strand=sr.strand,
        left=_flank_hit(sr.left_hit, left),
        right=_flank_hit(sr.right_hit, right),
        gap_start=sr.q_from,
        gap_end=sr.q_to,
    )
    return SpanningSupport(sr.qname, (flanks,))


def _merge_span(spans: dict[str, dict[str, SpanningSupport]], tel: str, support: SpanningSupport) -> None:
    """Keep one support per molecule and junction, accumulating the layers that place it."""
    by_molecule = spans.setdefault(tel, {})
    prior = by_molecule.get(support.molecule_id)
    if prior is None:
        by_molecule[support.molecule_id] = support
        return
    extra = tuple(f for f in support.flanks if f not in prior.flanks)
    by_molecule[support.molecule_id] = SpanningSupport(prior.molecule_id, prior.flanks + extra)


def _path_order(item: tuple[tuple[str, tuple[str, ...]], set[str]]) -> tuple[bool, int, tuple[str, ...]]:
    (layer, walk), _ = item
    return (layer != "primary", len(walk), walk)


def _paths_between(
    graph: BidirectedGraph, start: str, goal: str, blocked: set[str], max_segments: int
) -> list[tuple[str, ...]]:
    """Shortest oriented walk from ``start`` to ``goal`` through each distinct first hop.

    Distinct first hops keep the alternatives a shared repeat opens, at one
    breadth-first search per hop rather than every simple path.
    """
    start_name = start[:-1]
    found: set[tuple[str, ...]] = set()
    for first in graph.neighbors(_port(start)):
        first_sym = first.to_symbol()
        if first.name in blocked or first.name == start_name:
            continue
        parent: dict[str, str | None] = {first_sym: None}
        queue = deque([(first_sym, 2)])
        while queue:
            sym, size = queue.popleft()
            if sym == goal:
                walk = [sym]
                while parent[walk[-1]] is not None:
                    walk.append(parent[walk[-1]])  # type: ignore[arg-type]
                found.add((start, *reversed(walk)))
                break
            if size >= max_segments:
                continue
            for nb in graph.neighbors(_port(sym)):
                nxt = nb.to_symbol()
                if nb.name in blocked or nb.name == start_name or nxt in parent:
                    continue
                parent[nxt] = sym
                queue.append((nxt, size + 1))
    return sorted(found, key=lambda w: (len(w), w))


def _raw_ports(
    sym: str,
    placements: Iterable[ConsensusPlacement],
    raw_by_cluster: Mapping[str, Sequence[ConsensusPlacement]],
    clusters: set[str],
) -> dict[str, set[str]]:
    """Raw-graph ports equivalent to a primary port, through shared family consensus placements.

    A family consensus placed on the primary record with strand ``p`` and on a raw
    record with strand ``r`` fixes the raw record's orientation relative to the walk.
    """
    ports: dict[str, set[str]] = {}
    for primary in placements:
        if primary.cluster_id not in clusters:
            continue
        for raw in raw_by_cluster.get(primary.cluster_id, ()):
            sign = _compose(sym[-1], primary.strand, raw.strand)
            ports.setdefault(f"{raw.record}{sign}", set()).add(primary.cluster_id)
    return ports


def build_end_catalog(
    graph: BidirectedGraph,
    ledger_map: Mapping[str, Any],
    agp_records: Iterable[Any],
    orphan_caps: Mapping[str, tuple[str, str]],
    core_coverage: float,
    paf_hits: Iterable[PafHit] | None = None,
    policy: Policy = DEFAULT_POLICY,
    end_evidence: PhasedEndEvidence | None = None,
    raw_graph: BidirectedGraph | None = None,
    raw_paf_hits: Iterable[PafHit] | None = None,
    *,
    paf_path: Path | str | None = None,
    raw_paf_path: Path | str | None = None,
) -> tuple[list[EndCatalogEntry], list[AmbiguityGroup]]:
    """Assess every end of the nominated chromosome objects.

    Args:
        graph: Primary unitig graph with sequences loaded.
        ledger_map: Port symbol to `EndEvidence`.
        agp_records: Emitted AGP records after SUPER nomination.
        orphan_caps: Segment name to (telomere port, inward port), from `identify_orphan_caps`.
        core_coverage: Median core depth used to call core-depth unitigs.
        paf_hits: Optional long-read alignments to the unitigs.
        policy: Thresholds shared with `finish`.
        end_evidence: Optional phased telomere end evidence; a family supports a cap
            only when it is also placed on the end's certain flank or anchored reads.
        raw_graph: Optional raw unitig graph for raw-layer paths, reached through
            families placed on both layers. A cap's raw record is identified only by
            families placed on that cap and on none of the end's rival caps.
        raw_paf_hits: Optional long-read alignments to the raw graph unitigs.

    Returns:
        Catalog entries ordered by object and side, and the ambiguity groups.
    """
    min_core = policy.stoichiometry.min_stem_core_ratio.value * core_coverage

    def is_core(name: str) -> bool:
        seg = graph.segments.get(name)
        return seg is not None and core_coverage > 0 and (seg.depth or 0.0) >= min_core

    def has_telomere(sym: str) -> bool:
        ev = ledger_map.get(sym)
        return bool(ev is not None and ev.has_terminal_telomere)

    def has_rdna(name: str) -> bool:
        return any(getattr(ledger_map.get(f"{name}{s}"), "rdna_hit_count", 0) > 0 for s in "+-")

    by_object: dict[str, list[Any]] = {}
    for rec in agp_records:
        if rec.object_id.startswith(CHROMOSOME_PREFIX):
            by_object.setdefault(rec.object_id, []).append(rec)

    entries: list[EndCatalogEntry] = []
    for object_id in sorted(by_object, key=lambda o: int(o[len(CHROMOSOME_PREFIX) :])):
        for side in ("5p", "3p"):
            items = _outward_items(by_object[object_id], side, graph)
            if items is not None:
                entries.append(_walk_end(object_id, side, items, graph, is_core, has_telomere))

    certain_units = {p[:-1] for e in entries for p in e.certain_ports}
    pool = {name: tel for name, (tel, _) in orphan_caps.items() if name not in certain_units}
    open_entries = [e for e in entries if e.horizon_reason is not None]
    window = policy.ont.min_anchor_bp.value * 2
    if paf_hits is None and paf_path is not None and open_entries:
        primary_targets = {e.horizon_port[:-1] for e in open_entries} | set(pool.keys())
        paf_hits = parse_paf_hits(paf_path, target_names=primary_targets, include_tags=False)
    hits_by_target: dict[str, list[PafHit]] = {}
    hits_by_read: dict[str, list[PafHit]] = {}
    for hit in paf_hits or ():
        hits_by_target.setdefault(hit.tname, []).append(hit)
        hits_by_read.setdefault(hit.qname, []).append(hit)
    engine = OntBridgingEngine(graph, ledger_map, policy)

    families_by_id: dict[str, EndEvidenceFamily] = {}
    placements_by_record: dict[str, list[ConsensusPlacement]] = {}
    raw_by_cluster: dict[str, list[ConsensusPlacement]] = {}
    records_by_cluster: dict[str, set[str]] = {}
    clusters_by_molecule: dict[str, set[str]] = {}
    if end_evidence is not None:
        families_by_id = {f.cluster_id: f for f in end_evidence.families}
        for fam in end_evidence.families:
            for member in fam.members:
                clusters_by_molecule.setdefault(member.molecule_id, set()).add(fam.cluster_id)
        for pl in end_evidence.consensus_placements:
            if pl.source == "raw":
                raw_by_cluster.setdefault(pl.cluster_id, []).append(pl)
                continue
            placements_by_record.setdefault(pl.record, []).append(pl)
            records_by_cluster.setdefault(pl.cluster_id, set()).add(pl.record)
    if (
        raw_paf_hits is None
        and raw_paf_path is not None
        and raw_graph is not None
        and end_evidence is not None
        and open_entries
    ):
        raw_targets = {pl.record for pls in raw_by_cluster.values() for pl in pls}
        if raw_targets:
            raw_paf_hits = parse_paf_hits(raw_paf_path, target_names=raw_targets, include_tags=False)
    raw_hits_by_target: dict[str, list[PafHit]] = {}
    for hit in raw_paf_hits or ():
        raw_hits_by_target.setdefault(hit.tname, []).append(hit)
    max_segments = policy.ont.max_proposal_path_segments.value

    for entry in entries:
        if entry.horizon_reason is None:
            continue
        evidence: dict[str, list[str]] = {}
        candidate_families: dict[str, set[str]] = {}
        candidate_mols: dict[str, set[str]] = {}
        family_mols: dict[str, set[str]] = {}
        anchor_mols: dict[str, set[str]] = {}
        spans: dict[str, dict[str, SpanningSupport]] = {}
        block: set[str] = set(entry.block_unitigs)
        horizon = _port(entry.horizon_port)

        # Graph: everything reachable outward without re-entering a certain path or the core.
        seen: set[str] = set()
        queue = deque([entry.horizon_port])
        while queue:
            for nb in graph.neighbors(_port(queue.popleft())):
                sym = nb.to_symbol()
                if nb.name in certain_units or sym in seen:
                    continue
                seen.add(sym)
                block.add(nb.name)
                queue.append(sym)
                if has_telomere(sym):
                    evidence.setdefault(sym, []).append("graph")

        anchored: list[tuple[PafHit, int, int]] = []
        if hits_by_target:
            for name, tel in sorted(pool.items()):
                subset = hits_by_target.get(entry.horizon_port[:-1], []) + hits_by_target.get(name, [])
                spanning = engine.collect_spanning_reads(subset, entry.horizon_port, tel)
                if spanning:
                    evidence.setdefault(tel, []).append(f"reads:{len(spanning)}")
                    candidate_mols.setdefault(tel, set()).update(sr.qname for sr in spanning)
                    for sr in spanning:
                        _merge_span(spans, tel, _spanning_support(sr, horizon, _port(tel), "primary"))
            anchored = _horizon_reads(entry, hits_by_target, policy)
            anchor_reads: dict[str, set[str]] = {}
            for hit, outward_from, outward_sign in anchored:
                for other in hits_by_read[hit.qname]:
                    if other.tname not in pool or other.mapq < policy.ont.min_catalog_link_mapq.value:
                        continue
                    if (other.qstart + other.qend) / 2 * outward_sign > outward_from * outward_sign:
                        anchor_reads.setdefault(pool[other.tname], set()).add(hit.qname)
            for tel, reads in sorted(anchor_reads.items()):
                evidence.setdefault(tel, []).append(f"read-anchor:{len(reads)}")
                candidate_mols.setdefault(tel, set()).update(reads)
                anchor_mols[tel] = reads

        oriented = _oriented_sequence(graph, entry.horizon_port)
        tip = tip_satellite_kmer(oriented, window, policy)
        if tip is not None:
            kmer, rc_kmer = tip[0], reverse_complement(tip[0])
            entry.tip_repeat_kmer = kmer
            entry.tip_repeat_period_bp = _tip_period(oriented, kmer, window)
            floor = policy.ont.min_spanning_reads.value
            for name, tel in sorted(pool.items()):
                seq = graph.segments[name].sequence or ""
                if seq.count(kmer) + seq.count(rc_kmer) >= floor:
                    evidence.setdefault(tel, []).append("satellite-kmer")
            for name, seg in graph.segments.items():
                if name in certain_units or name in orphan_caps or not seg.sequence:
                    continue
                if graph.degree(SegmentPort(name, Strand.FORWARD)) or graph.degree(SegmentPort(name, Strand.REVERSE)):
                    continue
                if (
                    seg.sequence.count(kmer) + seg.sequence.count(rc_kmer)
                    >= policy.ont.satellite_label_min_repeats.value
                ):
                    block.add(name)

        if entry.horizon_reason == HorizonReason.RDNA:
            for name, tel in sorted(pool.items()):
                if has_rdna(name):
                    evidence.setdefault(tel, []).append("rdna")

        entry_clusters: set[str] = set()
        if end_evidence is not None:
            for port_sym in entry.certain_ports:
                for pl in placements_by_record.get(port_sym[:-1], ()):
                    entry_clusters.add(pl.cluster_id)
            for hit, _, _ in anchored:
                entry_clusters.update(clusters_by_molecule.get(hit.qname, ()))

            for cid in sorted(entry_clusters):
                for name, tel in sorted(pool.items()):
                    if name in records_by_cluster.get(cid, ()):
                        evidence.setdefault(tel, [])

            # A family supports a cap for this end only through a family placed on the
            # end's flank; a family seen only on the cap says nothing about this end.
            for tel in list(evidence):
                for pl in placements_by_record.get(tel[:-1], ()):
                    cid = pl.cluster_id
                    if cid not in entry_clusters:
                        continue
                    ev_tag = f"family:{cid}"
                    if ev_tag not in evidence[tel]:
                        evidence[tel].append(ev_tag)
                    candidate_families.setdefault(tel, set()).add(cid)
                    fam = families_by_id.get(cid)
                    if fam is not None:
                        members = {m.molecule_id for m in fam.members}
                        family_mols.setdefault(tel, set()).update(members)
                        candidate_mols.setdefault(tel, set()).update(members)

        found_paths: dict[str, dict[tuple[str, tuple[str, ...]], set[str]]] = {}
        for tel in evidence:
            for walk in _paths_between(graph, entry.horizon_port, tel, certain_units, max_segments):
                found_paths.setdefault(tel, {})[("primary", walk)] = set()

        if raw_graph is not None and end_evidence is not None:
            flank_ports = _raw_ports(
                entry.horizon_port,
                placements_by_record.get(entry.horizon_port[:-1], ()),
                raw_by_cluster,
                entry_clusters,
            )
            cap_clusters = {t: {pl.cluster_id for pl in placements_by_record.get(t[:-1], ())} for t in evidence}
            for tel in evidence:
                # A family placed on rival caps cannot say which raw record is this cap's equivalent.
                specific = cap_clusters[tel] - set().union(*(c for t, c in cap_clusters.items() if t != tel))
                distal_ports = _raw_ports(tel, placements_by_record.get(tel[:-1], ()), raw_by_cluster, specific)
                for flank_sym, flank_clusters in sorted(flank_ports.items()):
                    for distal_sym, distal_clusters in sorted(distal_ports.items()):
                        if flank_sym[:-1] == distal_sym[:-1]:
                            continue
                        anchors = flank_clusters | distal_clusters
                        for walk in _paths_between(raw_graph, flank_sym, distal_sym, set(), max_segments):
                            found_paths.setdefault(tel, {}).setdefault(("raw", walk), set()).update(anchors)
                        subset = raw_hits_by_target.get(flank_sym[:-1], []) + raw_hits_by_target.get(
                            distal_sym[:-1], []
                        )
                        for sr in engine.collect_spanning_reads(subset, flank_sym, distal_sym):
                            _merge_span(spans, tel, _spanning_support(sr, _port(flank_sym), _port(distal_sym), "raw"))
                            candidate_mols.setdefault(tel, set()).add(sr.qname)

        entry.candidates = [
            CandidateEnding(
                p,
                tuple(ev),
                family_ids=tuple(sorted(candidate_families.get(p, ()))),
                molecule_ids=tuple(sorted(candidate_mols.get(p, ()))),
                family_molecule_ids=tuple(sorted(family_mols.get(p, ()))),
                anchor_molecule_ids=tuple(sorted(anchor_mols.get(p, ()))),
                spanning=tuple(spans.get(p, {})[m] for m in sorted(spans.get(p, {}))),
                paths=tuple(
                    GraphPath(layer, walk, tuple(sorted(anchors)))
                    for (layer, walk), anchors in sorted(found_paths.get(p, {}).items(), key=_path_order)
                ),
            )
            for p, ev in sorted(evidence.items())
        ]
        entry.block_unitigs = tuple(sorted(block - {c.port[:-1] for c in entry.candidates}))

    groups = _group(entries, pool)
    return entries, groups


def _walk_end(
    object_id: str,
    side: str,
    items: list[_Item],
    graph: BidirectedGraph,
    is_core: Any,
    has_telomere: Any,
) -> EndCatalogEntry:
    """Split the outward component list at the first join the data do not establish."""
    certain = [items[0].port]
    joins: list[str] = []
    reason: HorizonReason | None = None
    stop = len(items)
    prev_port = items[0].port
    gap_join: str | None = None
    for i in range(1, len(items)):
        cur = items[i]
        if cur.kind != "W":
            gap_join = _CERTAIN_GAP_JOIN.get(cur.linkage or "")
            if gap_join is None:
                reason = _LINKAGE_REASON.get(cur.linkage or "", HorizonReason.GAP)
                stop = i
                break
            continue
        assert prev_port is not None and cur.port is not None
        if gap_join is not None:
            joins.append(gap_join)
            gap_join = None
        elif prev_port[:-1] not in graph.segments or cur.port[:-1] not in graph.segments:
            joins.append("read")
        elif cur.port in {n.to_symbol() for n in graph.neighbors(_port(prev_port))}:
            joins.append("graph")
        else:
            reason = HorizonReason.NO_GRAPH_EDGE
            stop = i
            break
        certain.append(cur.port)
        prev_port = cur.port

    unitig_ports = [p for p in certain if p[:-1] in graph.segments]
    horizon = unitig_ports[-1]
    beyond = [it.port for it in items[stop:] if it.port]
    finish_choice = beyond[-1] if beyond and has_telomere(beyond[-1]) else None
    if reason is None:
        if not has_telomere(horizon):
            reason = HorizonReason.NO_TELOMERE
        elif is_core(horizon[:-1]):
            reason = HorizonReason.CORE_TELOMERE
    return EndCatalogEntry(
        object_id=object_id,
        side=side,
        certain_ports=tuple(certain),
        certain_joins=tuple(joins),
        horizon_port=horizon,
        horizon_reason=reason,
        finish_choice=finish_choice,
        finish_linkage=items[stop].linkage if stop < len(items) and items[stop].kind != "W" else None,
        block_unitigs=tuple(p[:-1] for p in beyond if p != finish_choice and p[:-1] in graph.segments),
    )


def _horizon_reads(
    entry: EndCatalogEntry, hits_by_target: Mapping[str, list[PafHit]], policy: Policy
) -> list[tuple[PafHit, int, int]]:
    """Reads anchored at the horizon boundary, with where and which way they leave it.

    Returns ``(hit, read coordinate at the boundary, +1 or -1 outward along the read)``
    and records the anchored read count and longest extension past the boundary.
    """
    port = _port(entry.horizon_port)
    anchored: list[tuple[PafHit, int, int]] = []
    overhangs: list[int] = []
    for hit in hits_by_target.get(port.name, []):
        if hit.alen < policy.ont.min_anchor_bp.value or hit.mapq < policy.ont.min_mapq.value:
            continue
        slack = _port_boundary_slack(hit, True, port.strand)
        if slack > policy.ont.max_boundary_slack_bp.value:
            continue
        same = (hit.strand == "+") == (port.strand == Strand.FORWARD)
        overhangs.append(max(0, (hit.qlen - hit.qend if same else hit.qstart) - slack))
        anchored.append((hit, hit.qend, 1) if same else (hit, hit.qstart, -1))
    entry.reads_at_horizon = len({hit.qname for hit, _, _ in anchored})
    entry.max_read_overhang_bp = max(overhangs) if overhangs else None
    return anchored


def _group(entries: list[EndCatalogEntry], pool: Mapping[str, str]) -> list[AmbiguityGroup]:
    """Union ends that share a candidate cap or an unresolved unitig; list unclaimed caps."""
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    open_entries = [e for e in entries if e.horizon_reason is not None]
    for e in open_entries:
        find(e.end_id)
        for name in [c.port[:-1] for c in e.candidates] + list(e.block_unitigs):
            parent[find(f"utg:{name}")] = find(e.end_id)

    members: dict[str, list[EndCatalogEntry]] = {}
    for e in open_entries:
        members.setdefault(find(e.end_id), []).append(e)

    groups: list[AmbiguityGroup] = []
    for idx, group_entries in enumerate(members.values(), start=1):
        gid = f"G{idx}"
        caps = sorted({c.port for e in group_entries for c in e.candidates})
        unitig_ends: dict[str, int] = Counter(
            name for e in group_entries for name in {c.port[:-1] for c in e.candidates} | set(e.block_unitigs)
        )
        for e in group_entries:
            e.group_id = gid
            if len(group_entries) > 1:
                e.category = EndCategory.SHARED
            elif e.candidates:
                e.category = EndCategory.BOUNDED
            else:
                e.category = EndCategory.OPEN
        groups.append(
            AmbiguityGroup(
                group_id=gid,
                ends=tuple(e.end_id for e in group_entries),
                candidate_endings=tuple(caps),
                shared_unitigs=tuple(sorted(n for n, c in unitig_ends.items() if c > 1)),
            )
        )

    claimed = {c.port[:-1] for e in open_entries for c in e.candidates}
    for name in sorted(set(pool) - claimed):
        groups.append(AmbiguityGroup(f"G{len(groups) + 1}", (), (pool[name],), ()))
    return groups


END_CATALOG_COLUMNS = (
    "end_id",
    "object_id",
    "side",
    "category",
    "horizon_port",
    "horizon_reason",
    "certain_ports",
    "certain_joins",
    "candidate_endings",
    "n_candidates",
    "group_id",
    "finish_choice",
    "finish_linkage",
    "block_unitigs",
    "tip_repeat_kmer",
    "tip_repeat_period_bp",
    "reads_at_horizon",
    "max_read_overhang_bp",
    "candidate_families",
    "candidate_molecules",
)

GROUP_COLUMNS = ("group_id", "n_ends", "ends", "candidate_endings", "shared_unitigs", "fusion_interpretations")


def _cell(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, tuple | list):
        return ",".join(str(v) for v in value)
    return str(value)


def emit_end_catalog(entries: Sequence[EndCatalogEntry], groups: Sequence[AmbiguityGroup], out_dir: Path) -> None:
    """Write `end_catalog.tsv` and `ambiguity_groups.tsv` into ``out_dir``."""
    with (out_dir / "end_catalog.tsv").open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(END_CATALOG_COLUMNS)
        for e in entries:
            writer.writerow(
                [
                    e.end_id,
                    e.object_id,
                    e.side,
                    e.category.value,
                    e.horizon_port,
                    _cell(e.horizon_reason and e.horizon_reason.value),
                    _cell(e.certain_ports),
                    _cell(e.certain_joins),
                    ";".join(c.format() for c in e.candidates),
                    len(e.candidates),
                    _cell(e.group_id),
                    _cell(e.finish_choice),
                    _cell(e.finish_linkage),
                    _cell(e.block_unitigs),
                    _cell(e.tip_repeat_kmer),
                    _cell(e.tip_repeat_period_bp),
                    _cell(e.reads_at_horizon),
                    _cell(e.max_read_overhang_bp),
                    ";".join(",".join(c.family_ids) for c in e.candidates)
                    if any(c.family_ids for c in e.candidates)
                    else "",
                    ";".join(",".join(c.molecule_ids) for c in e.candidates)
                    if any(c.molecule_ids for c in e.candidates)
                    else "",
                ]
            )
    with (out_dir / "ambiguity_groups.tsv").open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(GROUP_COLUMNS)
        for g in groups:
            writer.writerow(
                [
                    g.group_id,
                    len(g.ends),
                    _cell(g.ends),
                    _cell(g.candidate_endings),
                    _cell(g.shared_unitigs),
                    _cell(g.fusion_interpretations),
                ]
            )


CANDIDATES_VERSION = 2
CANDIDATES_FILE = "end_candidates.json"
_EVIDENCE_TYPE = {
    "graph": "graph",
    "reads": "spanning",
    "read-anchor": "anchor",
    "family": "family",
    "satellite-kmer": "satellite-kmer",
    "rdna": "rdna",
}
_LAYER_GRAPH = {"primary": "graph", "raw": "raw-graph"}


def _candidate_id(entry: EndCatalogEntry, cand: CandidateEnding) -> str:
    return f"{entry.end_id}>{cand.port}"


def _evidence_types(cand: CandidateEnding) -> list[str]:
    types = {_EVIDENCE_TYPE.get(tag.split(":", 1)[0], tag) for tag in cand.evidence}
    if cand.family_ids:
        types.add("family")
    if cand.anchor_molecule_ids:
        types.add("anchor")
    if cand.spanning:
        types.add("spanning")
    types.update(_LAYER_GRAPH[p.layer] for p in cand.paths)
    return sorted(types)


def _rivals(pairs: Sequence[tuple[EndCatalogEntry, CandidateEnding]]) -> dict[str, list[str]]:
    """Rivals of every candidate: other caps of the same end, and other ends claiming the same cap."""
    return {
        _candidate_id(e, c): [
            _candidate_id(oe, oc) for oe, oc in pairs if oc is not c and (oe is e or oc.port == c.port)
        ]
        for e, c in pairs
    }


def _assess(pairs: Sequence[tuple[EndCatalogEntry, CandidateEnding]]) -> tuple[dict[str, str], dict[str, list[str]]]:
    """Classify each candidate against its rivals using only molecules that discriminate.

    Family support is shared by every member of a repeat family and never
    discriminates. A candidate is ``unique`` without rivals, ``preferred`` when it
    has spanning molecules that span no rival's junction and no rival has such
    molecules of its own, ``alternative`` to a preferred rival, else ``ambiguous``.
    Without rivals it is still ``ambiguous`` when its end shares unresolved unitigs
    with another end and no molecule spans its junction: the shared region leaves a
    fusion interpretation open.
    """
    rivals = _rivals(pairs)
    spanning = {_candidate_id(e, c): {s.molecule_id for s in c.spanning} for e, c in pairs}
    shared = {_candidate_id(e, c) for e, c in pairs if e.category == EndCategory.SHARED}
    own = {cid: spanning[cid] - set().union(*(spanning[r] for r in rivals[cid])) for cid in rivals}
    status: dict[str, str] = {}
    for cid, others in rivals.items():
        if not others:
            status[cid] = "ambiguous" if cid in shared and not spanning[cid] else "unique"
        elif own[cid] and not any(own[r] for r in others):
            status[cid] = "preferred"
    for cid, others in rivals.items():
        if cid not in status:
            status[cid] = "alternative" if any(status.get(r) == "preferred" for r in others) else "ambiguous"
    return status, rivals


def _horizon_span(entry: EndCatalogEntry, agp_records: Sequence[Any]) -> dict[str, Any] | None:
    unit = entry.horizon_port[:-1]
    hits = [
        r
        for r in agp_records
        if r.object_id == entry.object_id and r.component_type == "W" and str(r.component_id) == unit
    ]
    if not hits:
        return None
    pick = min if entry.side == "5p" else max
    rec = pick(hits, key=lambda r: r.part_number)
    return {"object_id": rec.object_id, "start": rec.object_beg, "end": rec.object_end, "orientation": rec.orientation}


def _depth_class(ratio: float | None, policy: Policy) -> str | None:
    """Depth-ratio label of a record: an attribute of the candidate, never a decision to cap."""
    if ratio is None:
        return None
    stoich = policy.stoichiometry
    if ratio >= stoich.min_stem_core_ratio.value:
        return "core"
    if stoich.min_germline_depth_ratio.value <= ratio <= stoich.max_germline_depth_ratio.value:
        return "germline_like"
    return "indeterminate"


def _record_json(
    port: str,
    graph: BidirectedGraph,
    ledger_map: Mapping[str, Any],
    core_coverage: float,
    policy: Policy,
) -> dict[str, Any]:
    """Observed attributes of one oriented unitig record at its outward end.

    ``tract.start``/``end`` are zero-based half-open on the forward record sequence.
    """
    name, strand = port[:-1], port[-1]
    seg = graph.segments[name]
    ev = ledger_map.get(port)
    tract: dict[str, Any] | None = None
    if ev is not None and ev.telomere_tract_bp:
        offset = ev.telomere_offset_bp or 0
        end_o = seg.length - offset
        start_o = end_o - ev.telomere_tract_bp
        start, end = (start_o, end_o) if strand == "+" else (seg.length - end_o, seg.length - start_o)
        tract = {
            "repeats": max(ev.telomere_fwd_count, ev.telomere_rev_count),
            "bp": ev.telomere_tract_bp,
            "offset_bp": offset,
            "start": start,
            "end": end,
            "terminal": ev.has_terminal_telomere,
        }
    ratio = seg.depth / core_coverage if core_coverage > 0 and seg.depth else None
    labels: list[str] = []
    if any(getattr(ledger_map.get(f"{name}{s}"), "rdna_hit_count", 0) > 0 for s in "+-"):
        labels.append("rdna")
    if tip_satellite_kmer(_oriented_sequence(graph, port), policy.ont.min_anchor_bp.value * 2, policy) is not None:
        labels.append("satellite")
    return {
        "record": name,
        "strand": strand,
        "length": seg.length,
        "tract": tract,
        "depth": seg.depth,
        "depth_ratio": ratio,
        "depth_class": _depth_class(ratio, policy),
        "graph_links": [n.to_symbol() for n in graph.neighbors(_port(port))],
        "labels": labels,
    }


def _span_json(support: SpanningSupport) -> dict[str, Any]:
    return {
        "molecule_id": support.molecule_id,
        "layers": sorted({f.layer for f in support.flanks}),
        "flanks": [
            {
                "layer": f.layer,
                "walk_strand": f.walk_strand,
                "left": asdict(f.left),
                "right": asdict(f.right),
                "gap": {"read_start": f.gap_start, "read_end": f.gap_end},
            }
            for f in support.flanks
        ],
    }


def _placement_json(pl: ConsensusPlacement) -> dict[str, Any]:
    return {
        "cluster_id": pl.cluster_id,
        "source": pl.source,
        "record": pl.record,
        "strand": pl.strand,
        "start": pl.start,
        "end": pl.end,
        "target_bp": pl.target_bp,
        "consensus_start": pl.consensus_start,
        "consensus_end": pl.consensus_end,
        "mapq": pl.mapq,
    }


def build_end_candidates(
    entries: Sequence[EndCatalogEntry],
    agp_records: Sequence[Any],
    end_evidence: PhasedEndEvidence | None,
    sources: Mapping[str, Any],
    *,
    graph: BidirectedGraph,
    ledger_map: Mapping[str, Any],
    core_coverage: float,
    policy: Policy = DEFAULT_POLICY,
) -> dict[str, Any]:
    """Per-end candidate records anchored to the named chromosome ends.

    Every end lists the terminal record it was found with (``as_found``) and every competing
    candidate record, each with its observed attributes: coordinates, strand, tract repeats, depth
    ratio, graph links, satellite and rDNA labels, and spanning and anchor read counts. No record is
    called capped, complete or resolved. ``status`` says only whether the data separate a candidate
    from its rivals; ``family`` support never does.
    """
    pairs = [(e, c) for e in entries for c in e.candidates]
    status, rivals = _assess(pairs)
    placements = end_evidence.consensus_placements if end_evidence is not None else ()
    raw_clusters = {pl.cluster_id for pl in placements if pl.source == "raw"}

    ends: list[dict[str, Any]] = []
    for entry in entries:
        candidates: list[dict[str, Any]] = []
        for cand in entry.candidates:
            cid = _candidate_id(entry, cand)
            candidates.append(
                {
                    "candidate_id": cid,
                    "distal_port": cand.port,
                    "record": _record_json(cand.port, graph, ledger_map, core_coverage, policy),
                    "spanning_reads": len(cand.spanning),
                    "anchor_reads": len(cand.anchor_molecule_ids),
                    "status": status[cid],
                    "competing_candidate_ids": rivals[cid],
                    "physical_support": bool(cand.spanning or cand.anchor_molecule_ids or cand.paths),
                    "evidence_types": _evidence_types(cand),
                    "legacy_evidence": list(cand.evidence),
                    "family": {
                        "cluster_ids": list(cand.family_ids),
                        "molecule_ids": list(cand.family_molecule_ids),
                        "layers": (["primary"] if cand.family_ids else [])
                        + (["raw"] if raw_clusters.intersection(cand.family_ids) else []),
                    },
                    "anchors": {"molecule_ids": list(cand.anchor_molecule_ids)},
                    "spanning": {
                        "molecule_ids": [s.molecule_id for s in cand.spanning],
                        "junction_molecules": [_span_json(s) for s in cand.spanning],
                    },
                    "paths": [
                        {
                            "path_id": f"{cid}#{p.layer}{i}",
                            "layer": p.layer,
                            "ports": list(p.ports),
                            "anchor_families": list(p.anchor_families),
                        }
                        for i, p in enumerate(cand.paths)
                    ],
                    "distal_placements": [
                        _placement_json(pl)
                        for pl in placements
                        if pl.source == "primary" and pl.record == cand.port[:-1] and pl.cluster_id in cand.family_ids
                    ],
                }
            )
        record: dict[str, Any] = {
            "end_id": entry.end_id,
            "object_id": entry.object_id,
            "side": entry.side,
            "category": entry.category.value,
            "as_found": _record_json(entry.horizon_port, graph, ledger_map, core_coverage, policy)
            | {"reads_at_horizon": entry.reads_at_horizon},
            "horizon": {
                "port": entry.horizon_port,
                "reason": entry.horizon_reason.value if entry.horizon_reason else None,
                "reference": _horizon_span(entry, agp_records),
                "certain_joins": list(entry.certain_joins),
            },
            "candidates": candidates,
        }
        if entry.horizon_reason == HorizonReason.RDNA:
            record["rdna"] = {
                "flank_linkage": {
                    "state": "confirmed",
                    "port": entry.horizon_port,
                    "certain_joins": list(entry.certain_joins),
                    "reads_at_horizon": entry.reads_at_horizon,
                },
                "array": {"sequence": "unresolved", "copy_order": "unresolved", "linkage": entry.finish_linkage},
                "distal_flank_linkage": {
                    _candidate_id(entry, c): "confirmed" if c.spanning else "unconfirmed"
                    for c in entry.candidates
                    if "rdna" in c.evidence
                },
            }
        ends.append(record)

    families: list[dict[str, Any]] = []
    if end_evidence is not None:
        for fam in end_evidence.families:
            linked = [(e, c) for e, c in pairs if fam.cluster_id in c.family_ids]
            if not linked:
                continue
            by_end: dict[str, str | None] = {}
            for e, c in linked:
                cid = _candidate_id(e, c)
                if status[cid] in ("unique", "preferred"):
                    by_end[e.end_id] = cid
                else:
                    by_end.setdefault(e.end_id, None)
            tracts = [m.tract_end - m.tract_start for m in fam.members]
            families.append(
                {
                    "cluster_id": fam.cluster_id,
                    "end_ids": sorted(by_end),
                    "candidate_ids": sorted(_candidate_id(e, c) for e, c in linked),
                    "distal_ports": sorted({c.port for _, c in linked}),
                    "assignment": "assigned" if all(v is not None for v in by_end.values()) else "unassigned",
                    "assignment_by_end": dict(sorted(by_end.items())),
                    "n_molecules": len({m.molecule_id for m in fam.members}),
                    "member_tract_bp": {"min": min(tracts), "max": max(tracts)} if tracts else None,
                    "observed_placements": [
                        _placement_json(pl) for pl in placements if pl.cluster_id == fam.cluster_id
                    ],
                }
            )

    return {
        "version": CANDIDATES_VERSION,
        "coordinates": {
            "flank": "zero-based half-open on the flank sequence in the walk orientation of the listed port",
            "reference": "AGP 1-based closed positions on the object in the reference FASTA",
            "placements": "zero-based half-open on forward sequences",
        },
        "sources": dict(sources),
        "ends": ends,
        "families": families,
    }


def emit_end_candidates(payload: Mapping[str, Any], out_dir: Path) -> None:
    """Write `end_candidates.json` into ``out_dir``."""
    (out_dir / CANDIDATES_FILE).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


__all__ = [
    "AmbiguityGroup",
    "CandidateEnding",
    "ConsensusPlacement",
    "EndCatalogEntry",
    "EndCategory",
    "EndEvidenceFamily",
    "EndEvidenceMember",
    "FlankHit",
    "GraphPath",
    "HaplotypePattern",
    "HorizonReason",
    "PhasedEndEvidence",
    "SpanningFlanks",
    "SpanningSupport",
    "build_end_candidates",
    "build_end_catalog",
    "emit_end_candidates",
    "emit_end_catalog",
    "load_end_evidence",
    "sha256_file",
]
