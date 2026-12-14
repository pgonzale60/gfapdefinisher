from __future__ import annotations

import csv
import hashlib
import json
import random
from pathlib import Path
from types import SimpleNamespace

import pytest

from gfapdefinisher.catalog import (
    CandidateEnding,
    EndCatalogEntry,
    EndCategory,
    HorizonReason,
    build_end_candidates,
    build_end_catalog,
    emit_end_catalog,
    load_end_evidence,
)
from gfapdefinisher.cli import main
from gfapdefinisher.emitter import AgpGapRow, AgpRecord
from gfapdefinisher.graph import BidirectedGraph
from gfapdefinisher.resolver import PafHit


def _random_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def _ledger_ev(telomeric: bool = False, rdna_hit_count: int = 0, **extra) -> SimpleNamespace:
    """Ledger evidence with the fields the catalog and candidate records read."""
    fields = {"telomere_tract_bp": None, "telomere_offset_bp": None, "telomere_fwd_count": 0, "telomere_rev_count": 0}
    return SimpleNamespace(has_terminal_telomere=telomeric, rdna_hit_count=rdna_hit_count, **(fields | extra))


def test_ends_sharing_an_unresolved_satellite_form_one_group_with_a_fusion_interpretation():
    rng = random.Random(7)
    unit = _random_seq(rng, 132)
    while "TTAGGC" in unit * 2 or "GCCTAA" in unit * 2:
        unit = _random_seq(rng, 132)

    graph = BidirectedGraph()
    seqs = {
        "coreA": _random_seq(rng, 20000) + unit * 20,
        "coreB": _random_seq(rng, 18000) + unit * 20,
        "capL": _random_seq(rng, 3000),
        "capM": _random_seq(rng, 3000),
        "capX": unit * 10 + _random_seq(rng, 2000),
        "capY": unit * 8 + _random_seq(rng, 2000),
        "capW": _random_seq(rng, 4000),
    }
    for name, seq in seqs.items():
        graph.add_segment(name, len(seq), depth=60.0 if name.startswith("core") else 5.0, sequence=seq)
    graph.add_edge("capL+", "coreA+", "100M")
    graph.add_edge("capM+", "coreB+", "100M")

    telomeric = {"capL-", "capM-", "capX+", "capY+", "capW+"}
    ledger = {
        f"{name}{s}": SimpleNamespace(has_terminal_telomere=f"{name}{s}" in telomeric, rdna_hit_count=0)
        for name in seqs
        for s in "+-"
    }
    orphan_caps = {name: (f"{name}+", f"{name}-") for name in ("capX", "capY", "capW")}

    agp: list[AgpRecord | AgpGapRow] = []
    for obj, (cap5, core, cap3) in {"SUPER_1": ("capL", "coreA", "capX"), "SUPER_2": ("capM", "coreB", "capY")}.items():
        pos = 1
        for part, (kind, name) in enumerate([("W", cap5), ("W", core), ("U", None), ("W", cap3)], start=1):
            if kind == "U":
                agp.append(AgpGapRow(obj, pos, pos + 99, part, "U", 100, "repeat", "yes", "satellite-kmer"))
                pos += 100
                continue
            length = len(seqs[name])
            agp.append(AgpRecord(obj, pos, pos + length - 1, part, "W", name, 1, length, "+"))
            pos += length

    entries, groups = build_end_catalog(graph, ledger, agp, orphan_caps, core_coverage=60.0)
    by_end = {e.end_id: e for e in entries}

    assert by_end["SUPER_1:5p"].category == EndCategory.TERMINAL
    assert by_end["SUPER_2:5p"].category == EndCategory.TERMINAL
    for end_id, core, chosen in (("SUPER_1:3p", "coreA+", "capX+"), ("SUPER_2:3p", "coreB+", "capY+")):
        entry = by_end[end_id]
        assert entry.horizon_port == core
        assert entry.horizon_reason == HorizonReason.SATELLITE
        assert entry.tip_repeat_period_bp == 132
        assert entry.finish_choice == chosen
        assert {c.port for c in entry.candidates} == {"capX+", "capY+"}
        assert entry.category == EndCategory.SHARED

    shared = next(g for g in groups if g.ends)
    assert shared.ends == ("SUPER_1:3p", "SUPER_2:3p")
    assert shared.fusion_interpretations == ("SUPER_1:3p<->SUPER_2:3p",)
    assert set(shared.shared_unitigs) == {"capX", "capY"}
    assert [g.candidate_endings for g in groups if not g.ends] == [("capW+",)]


def _make_end_evidence_payload(primary_sha: str) -> dict:
    return {
        "version": 1,
        "coordinate_system": "zero-based half-open on forward sequences",
        "graph_sha256": {"primary": primary_sha, "raw": "deadbeef"},
        "families": [
            {
                "cluster_id": "fam_A",
                "members": [
                    {
                        "end_id": "mol_1:3p",
                        "molecule_id": "mol_1",
                        "read_end": "3p",
                        "tract_start": 10,
                        "tract_end": 210,
                    },
                    {
                        "end_id": "mol_1:5p",
                        "molecule_id": "mol_1",
                        "read_end": "5p",
                        "tract_start": 0,
                        "tract_end": 180,
                    },
                    {
                        "end_id": "mol_2:3p",
                        "molecule_id": "mol_2",
                        "read_end": "3p",
                        "tract_start": 5,
                        "tract_end": 195,
                    },
                ],
                "haplotype_patterns": [{"pattern_id": "pat_1", "read_count": 2, "alleles": "ACGT"}],
            },
            {
                "cluster_id": "fam_raw_only",
                "members": [
                    {
                        "end_id": "mol_raw:3p",
                        "molecule_id": "mol_raw",
                        "read_end": "3p",
                        "tract_start": 0,
                        "tract_end": 100,
                    }
                ],
                "haplotype_patterns": [],
            },
        ],
        "consensus_placements": [
            {
                "cluster_id": "fam_A",
                "source": "primary",
                "record": "coreA",
                "strand": "+",
                "start": 18000,
                "end": 18500,
                "target_bp": 22000,
                "consensus_start": 0,
                "consensus_end": 500,
                "matches": 495,
                "alignment_bp": 500,
                "mapq": 60,
                "family_molecules": 2,
                "patterns": "pat_1",
            },
            {
                "cluster_id": "fam_A",
                "source": "primary",
                "record": "capX",
                "strand": "+",
                "start": 0,
                "end": 500,
                "target_bp": 3000,
                "consensus_start": 0,
                "consensus_end": 500,
                "matches": 490,
                "alignment_bp": 500,
                "mapq": 50,
                "family_molecules": 2,
                "patterns": "pat_1",
            },
            {
                "cluster_id": "fam_A",
                "source": "primary",
                "record": "capY",
                "strand": "+",
                "start": 0,
                "end": 500,
                "target_bp": 3000,
                "consensus_start": 0,
                "consensus_end": 500,
                "matches": 485,
                "alignment_bp": 500,
                "mapq": 45,
                "family_molecules": 2,
                "patterns": "pat_1",
            },
            {
                "cluster_id": "fam_raw_only",
                "source": "raw",
                "record": "capX",
                "strand": "+",
                "start": 0,
                "end": 400,
                "target_bp": 3000,
                "consensus_start": 0,
                "consensus_end": 400,
                "matches": 395,
                "alignment_bp": 400,
                "mapq": 60,
                "family_molecules": 1,
                "patterns": "",
            },
        ],
    }


def test_load_end_evidence_validation(tmp_path: Path):
    gfa = tmp_path / "primary.gfa"
    gfa.write_bytes(b"H\tVN:Z:1.0\n")
    primary_sha = hashlib.sha256(gfa.read_bytes()).hexdigest()

    ev_path = tmp_path / "end_evidence.json"
    payload = _make_end_evidence_payload(primary_sha)
    ev_path.write_text(json.dumps(payload), encoding="utf-8")

    loaded = load_end_evidence(ev_path, primary_gfa=gfa)
    assert loaded.version == 1
    assert len(loaded.families) == 2
    assert len(loaded.consensus_placements) == 4

    bad_ver = {**payload, "version": 2}
    ev_path.write_text(json.dumps(bad_ver), encoding="utf-8")
    with pytest.raises(ValueError, match="Unsupported end-evidence version"):
        load_end_evidence(ev_path, primary_gfa=gfa)

    bad_coord = {**payload, "coordinate_system": "one-based closed"}
    ev_path.write_text(json.dumps(bad_coord), encoding="utf-8")
    with pytest.raises(ValueError, match="Unsupported end-evidence coordinate_system"):
        load_end_evidence(ev_path, primary_gfa=gfa)

    bad_sha = {**payload, "graph_sha256": {"primary": "0" * 64}}
    ev_path.write_text(json.dumps(bad_sha), encoding="utf-8")
    with pytest.raises(ValueError, match="Primary GFA SHA-256 mismatch"):
        load_end_evidence(ev_path, primary_gfa=gfa)


def test_end_catalog_attaches_families_and_molecules(tmp_path: Path):
    rng = random.Random(11)
    graph = BidirectedGraph()
    seqs = {
        "capL": _random_seq(rng, 3000),
        "coreA": _random_seq(rng, 20000),
        "capX": _random_seq(rng, 3000),
        "capY": _random_seq(rng, 3000),
    }
    for name, seq in seqs.items():
        graph.add_segment(name, len(seq), depth=60.0 if name == "coreA" else 5.0, sequence=seq)
    graph.add_edge("capL+", "coreA+", "100M")

    telomeric = {"capL-", "capX+", "capY+"}
    ledger = {
        f"{name}{s}": SimpleNamespace(has_terminal_telomere=f"{name}{s}" in telomeric, rdna_hit_count=0)
        for name in seqs
        for s in "+-"
    }
    orphan_caps = {name: (f"{name}+", f"{name}-") for name in ("capX", "capY")}
    agp = [
        AgpRecord("SUPER_1", 1, len(seqs["capL"]), 1, "W", "capL", 1, len(seqs["capL"]), "+"),
        AgpRecord(
            "SUPER_1",
            len(seqs["capL"]) + 1,
            len(seqs["capL"]) + len(seqs["coreA"]),
            2,
            "W",
            "coreA",
            1,
            len(seqs["coreA"]),
            "+",
        ),
    ]

    gfa = tmp_path / "primary.gfa"
    gfa.write_bytes(b"H\tVN:Z:1.0\n")
    ev_path = tmp_path / "end_evidence.json"
    ev_path.write_text(json.dumps(_make_end_evidence_payload(hashlib.sha256(gfa.read_bytes()).hexdigest())))
    end_evidence = load_end_evidence(ev_path, primary_gfa=gfa)

    entries, groups = build_end_catalog(
        graph,
        ledger,
        agp,
        orphan_caps,
        core_coverage=60.0,
        end_evidence=end_evidence,
    )
    by_end = {e.end_id: e for e in entries}
    end_3p = by_end["SUPER_1:3p"]
    # Both competing primary placements (capX+ and capY+) are retained; raw-only fam_raw_only is ignored.
    assert [c.port for c in end_3p.candidates] == ["capX+", "capY+"]
    for cand in end_3p.candidates:
        assert cand.evidence == ("family:fam_A",)
        assert cand.family_ids == ("fam_A",)
        assert cand.molecule_ids == ("mol_1", "mol_2")

    emit_end_catalog(entries, groups, tmp_path)
    with (tmp_path / "end_catalog.tsv").open() as fh:
        rows = {r["end_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert rows["SUPER_1:3p"]["candidate_families"] == "fam_A;fam_A"
    assert rows["SUPER_1:3p"]["candidate_molecules"] == "mol_1,mol_2;mol_1,mol_2"
    assert rows["SUPER_1:5p"]["candidate_families"] == ""
    assert rows["SUPER_1:5p"]["candidate_molecules"] == ""


def test_cli_finish_end_evidence_flag(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    with pytest.raises(SystemExit):
        main(["finish", "--help"])
    assert "--end-evidence" in capsys.readouterr().out

    gfa = tmp_path / "asm.gfa"
    core = "A" * 120000 + "TTAGGC" * 35
    cap_5p = "GCCTAA" * 35 + "A" * 10000
    som_5p = "GCCTAA" * 35 + "A" * 10000
    cap_orphan = "G" * 10000 + "TTAGGC" * 35
    gfa.write_text(
        f"H\tVN:Z:1.0\n"
        f"S\tcap5\t{cap_5p}\tLN:i:{len(cap_5p)}\tdp:f:6.0\n"
        f"S\tsom5\t{som_5p}\tLN:i:{len(som_5p)}\tdp:f:30.0\n"
        f"S\tcore1\t{core}\tLN:i:{len(core)}\tdp:f:60.0\n"
        f"S\tcap3\t{cap_orphan}\tLN:i:{len(cap_orphan)}\tdp:f:5.0\n"
        f"L\tcore1\t-\tcap5\t-\t100M\n"
        f"L\tcore1\t-\tsom5\t-\t100M\n",
        encoding="utf-8",
    )
    primary_sha = hashlib.sha256(gfa.read_bytes()).hexdigest()
    ev_path = tmp_path / "phased_end_evidence.json"
    ev_path.write_text(
        json.dumps(
            {
                "version": 1,
                "coordinate_system": "zero-based half-open on forward sequences",
                "graph_sha256": {"primary": primary_sha},
                "families": [
                    {
                        "cluster_id": "fam_7",
                        "members": [
                            {
                                "end_id": "read_x:3p",
                                "molecule_id": "read_x",
                                "read_end": "3p",
                                "tract_start": 0,
                                "tract_end": 120,
                            }
                        ],
                        "haplotype_patterns": [],
                    }
                ],
                "consensus_placements": [
                    {
                        "cluster_id": "fam_7",
                        "source": "primary",
                        "record": "core1",
                        "strand": "+",
                        "start": len(core) - 200,
                        "end": len(core),
                        "target_bp": len(core),
                        "consensus_start": 0,
                        "consensus_end": 200,
                        "matches": 198,
                        "alignment_bp": 200,
                        "mapq": 60,
                        "family_molecules": 1,
                        "patterns": "",
                    },
                    {
                        "cluster_id": "fam_7",
                        "source": "primary",
                        "record": "cap3",
                        "strand": "+",
                        "start": len(cap_orphan) - 200,
                        "end": len(cap_orphan),
                        "target_bp": len(cap_orphan),
                        "consensus_start": 0,
                        "consensus_end": 200,
                        "matches": 198,
                        "alignment_bp": 200,
                        "mapq": 60,
                        "family_molecules": 1,
                        "patterns": "",
                    },
                ],
            }
        ),
        encoding="utf-8",
    )

    out_dir = tmp_path / "out"
    assert (
        main(
            [
                "finish",
                "--gfa",
                str(gfa),
                "--out-dir",
                str(out_dir),
                "--nominate-super",
                "--end-evidence",
                str(ev_path),
            ]
        )
        == 0
    )
    with (out_dir / "end_catalog.tsv").open() as fh:
        rows = {r["end_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert rows["SUPER_1:3p"]["candidate_endings"] == "cap3+[family:fam_7]"
    assert rows["SUPER_1:3p"]["candidate_families"] == "fam_7"
    assert rows["SUPER_1:3p"]["candidate_molecules"] == "read_x"


def _placement(cid: str, source: str, record: str, strand: str, start: int, end: int, target_bp: int) -> dict:
    return {
        "cluster_id": cid,
        "source": source,
        "record": record,
        "strand": strand,
        "start": start,
        "end": end,
        "target_bp": target_bp,
        "consensus_start": 0,
        "consensus_end": end - start,
        "matches": end - start - 5,
        "alignment_bp": end - start,
        "mapq": 60,
        "family_molecules": 2,
        "patterns": "",
    }


def _hit(read: str, strand: str, target: str, tlen: int, tstart: int, tend: int, qstart: int, qend: int) -> PafHit:
    return PafHit(read, 4000, qstart, qend, strand, target, tlen, tstart, tend, qend - qstart, qend - qstart, 60)


def _spanning_reads(read: str, core: str, cap: str, core_len: int, cap_len: int) -> list[PafHit]:
    """A molecule crossing from the end of ``core`` into the start of ``cap``."""
    return [
        _hit(read, "+", core, core_len, core_len - 1500, core_len, 0, 1500),
        _hit(read, "+", cap, cap_len, 0, 1500, 1500, 3000),
    ]


def _two_cap_fixture(tmp_path: Path, *, rdna: bool = False, extra_placements=(), extra_families=()):
    """One chromosome whose 3p horizon (coreA+) can end in capX+ or capY+, both in family fam_A."""
    rng = random.Random(11)
    graph = BidirectedGraph()
    seqs = {name: _random_seq(rng, n) for name, n in (("capL", 3000), ("coreA", 20000), ("capX", 3000), ("capY", 3000))}
    for name, seq in seqs.items():
        graph.add_segment(name, len(seq), depth=60.0 if name == "coreA" else 5.0, sequence=seq)
    graph.add_edge("capL+", "coreA+", "100M")
    telomeric = {"capL-", "capX+", "capY+"}
    ledger = {
        f"{name}{s}": _ledger_ev(f"{name}{s}" in telomeric, int(rdna and name.startswith("cap")))
        for name in seqs
        for s in "+-"
    }
    orphan_caps = {name: (f"{name}+", f"{name}-") for name in ("capX", "capY")}
    agp: list[AgpRecord | AgpGapRow] = [
        AgpRecord("SUPER_1", 1, 3000, 1, "W", "capL", 1, 3000, "+"),
        AgpRecord("SUPER_1", 3001, 23000, 2, "W", "coreA", 1, 20000, "+"),
    ]
    if rdna:
        agp.append(AgpGapRow("SUPER_1", 23001, 23100, 3, "U", 100, "repeat", "yes", "rna_tangle"))
    payload = _make_end_evidence_payload("0" * 64)
    payload["consensus_placements"] += list(extra_placements)
    payload["families"] += list(extra_families)
    path = tmp_path / "end_evidence.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    return graph, ledger, orphan_caps, agp, load_end_evidence(path)


def _candidates(tmp_path: Path, paf_hits=None, raw_graph=None, raw_paf_hits=None, **fixture):
    graph, ledger, orphan_caps, agp, evidence = _two_cap_fixture(tmp_path, **fixture)
    entries, _ = build_end_catalog(
        graph,
        ledger,
        agp,
        orphan_caps,
        core_coverage=60.0,
        paf_hits=paf_hits,
        end_evidence=evidence,
        raw_graph=raw_graph,
        raw_paf_hits=raw_paf_hits,
    )
    payload = build_end_candidates(
        entries,
        agp,
        evidence,
        {"primary_gfa": {"path": "p.gfa", "sha256": "abc"}},
        graph=graph,
        ledger_map=ledger,
        core_coverage=60.0,
    )
    ends = {e["end_id"]: e for e in payload["ends"]}
    return payload, ends["SUPER_1:3p"], {c["candidate_id"]: c for c in ends["SUPER_1:3p"]["candidates"]}


def test_shared_family_evidence_keeps_two_candidates_ambiguous_and_unassigned(tmp_path: Path):
    payload, end, cands = _candidates(tmp_path)

    assert payload["version"] == 2
    assert payload["sources"]["primary_gfa"]["sha256"] == "abc"
    assert end["horizon"]["port"] == "coreA+"
    assert end["horizon"]["reference"] == {"object_id": "SUPER_1", "start": 3001, "end": 23000, "orientation": "+"}
    assert set(cands) == {"SUPER_1:3p>capX+", "SUPER_1:3p>capY+"}
    for cid, cand in cands.items():
        assert cand["status"] == "ambiguous"
        assert cand["competing_candidate_ids"] == [c for c in cands if c != cid]
        assert cand["evidence_types"] == ["family"]
        assert cand["family"]["molecule_ids"] == ["mol_1", "mol_2"]
        assert cand["anchors"]["molecule_ids"] == []
        assert cand["spanning"]["molecule_ids"] == []
        assert [p["record"] for p in cand["distal_placements"]] == [cid.split(">")[1][:-1]]

    (family,) = payload["families"]
    assert family["cluster_id"] == "fam_A"
    assert family["end_ids"] == ["SUPER_1:3p"]
    assert family["distal_ports"] == ["capX+", "capY+"]
    assert family["assignment"] == "unassigned"
    assert family["assignment_by_end"] == {"SUPER_1:3p": None}
    assert {(p["source"], p["record"]) for p in family["observed_placements"]} == {
        ("primary", "coreA"),
        ("primary", "capX"),
        ("primary", "capY"),
    }


def test_spanning_molecules_discriminate_without_dropping_the_rival(tmp_path: Path):
    hits = _spanning_reads("span_x", "coreA", "capX", 20000, 3000)
    _, _, cands = _candidates(tmp_path, paf_hits=hits)

    preferred, rival = cands["SUPER_1:3p>capX+"], cands["SUPER_1:3p>capY+"]
    assert preferred["status"] == "preferred"
    assert rival["status"] == "alternative"
    assert rival["competing_candidate_ids"] == ["SUPER_1:3p>capX+"]
    assert preferred["spanning"]["molecule_ids"] == ["span_x"]
    assert rival["spanning"]["molecule_ids"] == []
    # Family support still lists both caps; only the spanning molecule separates them.
    assert preferred["family"]["cluster_ids"] == rival["family"]["cluster_ids"] == ["fam_A"]
    (flanks,) = preferred["spanning"]["junction_molecules"][0]["flanks"]
    assert flanks["layer"] == "primary"
    assert flanks["left"] == {
        "record": "coreA",
        "orientation": "+",
        "start": 18500,
        "end": 20000,
        "read_start": 0,
        "read_end": 1500,
        "aligned_strand": "+",
    }
    assert (flanks["right"]["record"], flanks["right"]["start"], flanks["right"]["end"]) == ("capX", 0, 1500)


def test_a_molecule_seen_in_both_layers_counts_once_per_junction(tmp_path: Path):
    raw = BidirectedGraph()
    for name, length in (("rcore", 20000), ("rcapX", 3000), ("rcapY", 3000)):
        raw.add_segment(name, length, depth=1.0)
    raw.add_edge("rcore+", "rcapX+", "100M")
    raw.add_edge("rcore+", "rcapY+", "100M")
    placements = [
        _placement("fam_A", "raw", "rcore", "+", 18000, 18500, 20000),
        _placement("fam_X", "primary", "capX", "+", 0, 500, 3000),
        _placement("fam_X", "raw", "rcapX", "+", 0, 500, 3000),
        _placement("fam_Y", "primary", "capY", "+", 0, 500, 3000),
        _placement("fam_Y", "raw", "rcapY", "+", 0, 500, 3000),
    ]
    primary_hits = _spanning_reads("both_layers", "coreA", "capX", 20000, 3000)
    raw_hits = _spanning_reads("both_layers", "rcore", "rcapX", 20000, 3000) + _spanning_reads(
        "raw_only", "rcore", "rcapX", 20000, 3000
    )
    _, _, cands = _candidates(
        tmp_path,
        paf_hits=primary_hits,
        raw_graph=raw,
        raw_paf_hits=raw_hits,
        extra_placements=placements,
        extra_families=[
            {"cluster_id": "fam_X", "members": [], "haplotype_patterns": []},
            {"cluster_id": "fam_Y", "members": [], "haplotype_patterns": []},
        ],
    )

    cap_x, cap_y = cands["SUPER_1:3p>capX+"], cands["SUPER_1:3p>capY+"]
    assert cap_x["spanning"]["molecule_ids"] == ["both_layers", "raw_only"]
    both = next(m for m in cap_x["spanning"]["junction_molecules"] if m["molecule_id"] == "both_layers")
    assert both["layers"] == ["primary", "raw"]
    assert [f["layer"] for f in both["flanks"]] == ["primary", "raw"]
    assert both["flanks"][1]["left"]["record"] == "rcore"
    assert cap_x["status"] == "preferred"
    # The raw graph keeps the competing proposal: the same flank reaches rcapY too.
    assert [(p["layer"], p["ports"]) for p in cap_x["paths"]] == [("raw", ["rcore+", "rcapX+"])]
    assert [(p["layer"], p["ports"]) for p in cap_y["paths"]] == [("raw", ["rcore+", "rcapY+"])]
    assert cap_x["paths"][0]["anchor_families"] == ["fam_A", "fam_X"]
    assert cap_x["family"]["layers"] == ["primary", "raw"]
    assert cap_y["status"] == "alternative"
    assert cap_y["spanning"]["molecule_ids"] == []


def test_rdna_flank_linkage_is_reported_apart_from_the_unresolved_array(tmp_path: Path):
    hits = _spanning_reads("span_x", "coreA", "capX", 20000, 3000)
    _, end, cands = _candidates(tmp_path, paf_hits=hits, rdna=True)

    assert end["horizon"]["reason"] == "rdna"
    assert "rdna" in cands["SUPER_1:3p>capX+"]["evidence_types"]
    assert end["rdna"]["flank_linkage"]["state"] == "confirmed"
    assert end["rdna"]["array"] == {"sequence": "unresolved", "copy_order": "unresolved", "linkage": "rna_tangle"}
    assert end["rdna"]["distal_flank_linkage"] == {
        "SUPER_1:3p>capX+": "confirmed",
        "SUPER_1:3p>capY+": "unconfirmed",
    }


def test_cli_finish_writes_end_candidates_and_keeps_the_catalog_contract(tmp_path: Path):
    gfa = tmp_path / "asm.gfa"
    core = "A" * 120000 + "TTAGGC" * 35
    cap_5p = "GCCTAA" * 35 + "A" * 10000
    cap_orphan = "G" * 10000 + "TTAGGC" * 35
    gfa.write_text(
        f"H\tVN:Z:1.0\n"
        f"S\tcap5\t{cap_5p}\tLN:i:{len(cap_5p)}\tdp:f:6.0\n"
        f"S\tsom5\t{cap_5p}\tLN:i:{len(cap_5p)}\tdp:f:30.0\n"
        f"S\tcore1\t{core}\tLN:i:{len(core)}\tdp:f:60.0\n"
        f"S\tcap3\t{cap_orphan}\tLN:i:{len(cap_orphan)}\tdp:f:5.0\n"
        f"L\tcore1\t-\tcap5\t-\t100M\n"
        f"L\tcore1\t-\tsom5\t-\t100M\n",
        encoding="utf-8",
    )
    raw = tmp_path / "raw.gfa"
    raw.write_text(
        "H\tVN:Z:1.0\nS\trcore\t*\tLN:i:20000\nS\trcap3\t*\tLN:i:10210\nL\trcore\t+\trcap3\t+\t100M\n",
        encoding="utf-8",
    )
    raw_paf = tmp_path / "raw.paf"
    raw_paf.write_text(
        "ont_1\t4000\t0\t1500\t+\trcore\t20000\t18500\t20000\t1450\t1500\t60\n"
        "ont_1\t4000\t1500\t3000\t+\trcap3\t10210\t0\t1500\t1450\t1500\t60\n",
        encoding="utf-8",
    )
    evidence = tmp_path / "evidence.json"
    evidence.write_text(
        json.dumps(
            {
                "version": 1,
                "coordinate_system": "zero-based half-open on forward sequences",
                "graph_sha256": {
                    "primary": hashlib.sha256(gfa.read_bytes()).hexdigest(),
                    "raw": hashlib.sha256(raw.read_bytes()).hexdigest(),
                },
                "families": [{"cluster_id": "fam_7", "members": [], "haplotype_patterns": []}],
                "consensus_placements": [
                    _placement("fam_7", "primary", "core1", "+", len(core) - 200, len(core), len(core)),
                    _placement(
                        "fam_7", "primary", "cap3", "+", len(cap_orphan) - 200, len(cap_orphan), len(cap_orphan)
                    ),
                    _placement("fam_7", "raw", "rcore", "+", 19800, 20000, 20000),
                    _placement("fam_7", "raw", "rcap3", "+", 10010, 10210, 10210),
                ],
            }
        ),
        encoding="utf-8",
    )

    def finish(out: Path, *extra: str) -> dict:
        base = ["finish", "--gfa", str(gfa), "--out-dir", str(out), "--nominate-super", "--end-evidence", str(evidence)]
        assert main(base + list(extra)) == 0
        return json.loads((out / "end_candidates.json").read_text())

    primary_only = finish(tmp_path / "primary")
    with_raw = finish(tmp_path / "raw", "--raw-gfa", str(raw), "--raw-ont-paf", str(raw_paf))

    for name, payload in (("primary", primary_only), ("raw", with_raw)):
        assert payload["version"] == 2
        fasta = tmp_path / name / "scaffolds.fasta"
        assert payload["sources"]["reference_fasta"]["sha256"] == hashlib.sha256(fasta.read_bytes()).hexdigest()
    assert primary_only["sources"].keys() == {"primary_gfa", "reference_fasta", "end_evidence"}
    assert with_raw["sources"]["raw_gfa"]["sha256"] == hashlib.sha256(raw.read_bytes()).hexdigest()

    (cand,) = [c for e in with_raw["ends"] if e["end_id"] == "SUPER_1:3p" for c in e["candidates"]]
    assert cand["candidate_id"] == "SUPER_1:3p>cap3+"
    assert cand["status"] == "unique"
    assert [p["ports"] for p in cand["paths"]] == [["rcore+", "rcap3+"]]
    assert cand["spanning"]["molecule_ids"] == ["ont_1"]
    (plain,) = [c for e in primary_only["ends"] if e["end_id"] == "SUPER_1:3p" for c in e["candidates"]]
    assert plain["paths"] == [] and plain["spanning"]["molecule_ids"] == []

    # Raw-layer input adds evidence but leaves the endings and families the catalog reports unchanged.
    def legacy(out: str) -> dict[str, tuple[str, str]]:
        with (tmp_path / out / "end_catalog.tsv").open() as fh:
            return {
                r["end_id"]: (r["candidate_endings"], r["candidate_families"])
                for r in csv.DictReader(fh, delimiter="\t")
            }

    assert legacy("primary") == legacy("raw")
    assert legacy("raw")["SUPER_1:3p"] == ("cap3+[family:fam_7]", "fam_7")

    with pytest.raises(SystemExit):
        main(["finish", "--gfa", str(gfa), "--out-dir", str(tmp_path / "bad"), "--raw-ont-paf", str(raw_paf)])


def _two_chromosome_candidates(tmp_path: Path, paf_hits=None):
    """Two chromosomes whose open 3p ends both see caps capX and capY through family fam_A."""
    rng = random.Random(5)
    graph = BidirectedGraph()
    seqs = {
        name: _random_seq(rng, n)
        for name, n in (
            ("capL", 3000),
            ("coreA", 20000),
            ("capM", 3000),
            ("coreB", 18000),
            ("capX", 3000),
            ("capY", 3000),
        )
    }
    for name, seq in seqs.items():
        graph.add_segment(name, len(seq), depth=60.0 if name.startswith("core") else 5.0, sequence=seq)
    graph.add_edge("capL+", "coreA+", "100M")
    graph.add_edge("capM+", "coreB+", "100M")
    telomeric = {"capL-", "capM-", "capX+", "capY+"}
    ledger = {f"{name}{s}": _ledger_ev(f"{name}{s}" in telomeric) for name in seqs for s in "+-"}
    orphan_caps = {name: (f"{name}+", f"{name}-") for name in ("capX", "capY")}
    agp = []
    for obj, (cap5, core) in {"SUPER_1": ("capL", "coreA"), "SUPER_2": ("capM", "coreB")}.items():
        agp.append(AgpRecord(obj, 1, 3000, 1, "W", cap5, 1, 3000, "+"))
        agp.append(AgpRecord(obj, 3001, 3000 + len(seqs[core]), 2, "W", core, 1, len(seqs[core]), "+"))
    placements = [
        _placement("fam_A", "primary", record, "+", 0, 500, len(seqs[record]))
        for record in ("coreA", "coreB", "capX", "capY")
    ]
    ev_path = tmp_path / "evidence.json"
    ev_path.write_text(
        json.dumps(
            {
                "version": 1,
                "coordinate_system": "zero-based half-open on forward sequences",
                "graph_sha256": {"primary": "0" * 64},
                "families": [
                    {
                        "cluster_id": "fam_A",
                        "members": [
                            {"end_id": "m:3p", "molecule_id": "m", "read_end": "3p", "tract_start": 0, "tract_end": 200}
                        ],
                        "haplotype_patterns": [],
                    }
                ],
                "consensus_placements": placements,
            }
        )
    )
    evidence = load_end_evidence(ev_path)
    entries, _ = build_end_catalog(
        graph, ledger, agp, orphan_caps, core_coverage=60.0, paf_hits=paf_hits, end_evidence=evidence
    )
    payload = build_end_candidates(entries, agp, evidence, {}, graph=graph, ledger_map=ledger, core_coverage=60.0)
    statuses = {c["candidate_id"]: c["status"] for e in payload["ends"] for c in e["candidates"]}
    (family,) = payload["families"]
    return statuses, family


def test_a_family_shared_by_two_ends_is_reported_for_both_and_assigned_to_neither(tmp_path: Path):
    statuses, family = _two_chromosome_candidates(tmp_path)

    assert statuses == {
        "SUPER_1:3p>capX+": "ambiguous",
        "SUPER_1:3p>capY+": "ambiguous",
        "SUPER_2:3p>capX+": "ambiguous",
        "SUPER_2:3p>capY+": "ambiguous",
    }
    assert family["end_ids"] == ["SUPER_1:3p", "SUPER_2:3p"]
    assert family["distal_ports"] == ["capX+", "capY+"]
    assert family["assignment"] == "unassigned"
    assert family["assignment_by_end"] == {"SUPER_1:3p": None, "SUPER_2:3p": None}


def test_discriminating_molecules_assign_each_end_without_hiding_the_crossed_proposals(tmp_path: Path):
    hits = _spanning_reads("span_1", "coreA", "capX", 20000, 3000) + _spanning_reads(
        "span_2", "coreB", "capY", 18000, 3000
    )
    statuses, family = _two_chromosome_candidates(tmp_path, paf_hits=hits)

    assert statuses == {
        "SUPER_1:3p>capX+": "preferred",
        "SUPER_1:3p>capY+": "alternative",
        "SUPER_2:3p>capX+": "alternative",
        "SUPER_2:3p>capY+": "preferred",
    }
    assert family["assignment"] == "assigned"
    assert family["assignment_by_end"] == {"SUPER_1:3p": "SUPER_1:3p>capX+", "SUPER_2:3p": "SUPER_2:3p>capY+"}


def test_a_lone_candidate_on_an_end_sharing_unresolved_unitigs_is_not_unique_without_spanning_molecules():
    def end(category: EndCategory) -> EndCatalogEntry:
        return EndCatalogEntry(
            "SUPER_1",
            "3p",
            ("coreA+",),
            (),
            "coreA+",
            HorizonReason.SATELLITE,
            candidates=[CandidateEnding("capX+", ("satellite-kmer",))],
            category=category,
        )

    graph = BidirectedGraph()
    graph.add_segment("coreA", 20000, depth=60.0, sequence="A" * 20000)
    graph.add_segment("capX", 3000, depth=5.0, sequence="C" * 3000)
    ledger = {f"{name}{s}": _ledger_ev() for name in ("coreA", "capX") for s in "+-"}
    status = {
        category: build_end_candidates(
            [end(category)], [], None, {}, graph=graph, ledger_map=ledger, core_coverage=60.0
        )["ends"][0]["candidates"][0]
        for category in (EndCategory.BOUNDED, EndCategory.SHARED)
    }
    assert status[EndCategory.BOUNDED]["status"] == "unique"
    assert status[EndCategory.SHARED]["status"] == "ambiguous"
    # A sequence-similarity tag alone is not physical linkage, whatever the status.
    assert status[EndCategory.BOUNDED]["physical_support"] is False


def test_load_end_evidence_checks_the_raw_digest_when_a_raw_gfa_is_given(tmp_path: Path):
    primary, raw = tmp_path / "primary.gfa", tmp_path / "raw.gfa"
    primary.write_bytes(b"H\tVN:Z:1.0\n")
    raw.write_bytes(b"H\tVN:Z:1.0\nS\tr\t*\tLN:i:1\n")
    payload = _make_end_evidence_payload(hashlib.sha256(primary.read_bytes()).hexdigest())
    ev_path = tmp_path / "evidence.json"

    payload["graph_sha256"]["raw"] = hashlib.sha256(raw.read_bytes()).hexdigest()
    ev_path.write_text(json.dumps(payload))
    assert load_end_evidence(ev_path, primary_gfa=primary, raw_gfa=raw).version == 1

    payload["graph_sha256"]["raw"] = "0" * 64
    ev_path.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="Raw GFA SHA-256 mismatch"):
        load_end_evidence(ev_path, primary_gfa=primary, raw_gfa=raw)


def test_build_end_catalog_streams_paf_path_equivalently(tmp_path: Path):
    """Streaming paf_path in build_end_catalog matches materialized paf_hits while ignoring noise."""
    graph = BidirectedGraph()
    for name, length, depth in [("coreA", 20000, 60.0), ("capX", 3000, 60.0)]:
        graph.add_segment(name, length, sequence="A" * length, depth=depth)
    ledger = {
        "coreA-": SimpleNamespace(has_terminal_telomere=True, rdna_hit_count=0),
        "coreA+": SimpleNamespace(has_terminal_telomere=False, rdna_hit_count=0),
        "capX+": SimpleNamespace(has_terminal_telomere=True, rdna_hit_count=0),
        "capX-": SimpleNamespace(has_terminal_telomere=False, rdna_hit_count=0),
    }
    agp = [AgpRecord("SUPER_1", 1, 20000, 1, "W", "coreA", 1, 20000, "+")]
    orphan_caps = {"capX": ("capX+", "capX-")}
    hits = _spanning_reads("span_1", "coreA", "capX", 20000, 3000)

    paf_lines = [
        f"bg_{i}\t10000\t0\t5000\t+\tunrelated_{i % 20}\t50000\t0\t5000\t5000\t5000\t60\ttp:A:P" for i in range(200)
    ] + [
        f"{h.qname}\t{h.qlen}\t{h.qstart}\t{h.qend}\t{h.strand}\t{h.tname}\t"
        f"{h.tlen}\t{h.tstart}\t{h.tend}\t{h.nmatch}\t{h.alen}\t{h.mapq}\ttp:A:P"
        for h in hits
    ]
    paf_path = tmp_path / "ont.paf"
    paf_path.write_text("\n".join(paf_lines) + "\n")

    entries_mem, groups_mem = build_end_catalog(graph, ledger, agp, orphan_caps, core_coverage=60.0, paf_hits=hits)
    entries_stream, groups_stream = build_end_catalog(
        graph, ledger, agp, orphan_caps, core_coverage=60.0, paf_path=paf_path
    )
    assert entries_stream == entries_mem
    assert groups_stream == groups_mem


def test_candidate_records_carry_observed_attributes_and_no_verdict():
    rng = random.Random(3)
    graph = BidirectedGraph()
    graph.add_segment("coreA", 20000, depth=60.0, sequence=_random_seq(rng, 20000))
    graph.add_segment("capX", 3000, depth=5.0, sequence=_random_seq(rng, 3000))
    graph.add_segment("capT", 4000, depth=4.0, sequence=_random_seq(rng, 4000))
    graph.add_edge("coreA+", "capX+", "100M")
    ledger = {f"{name}{s}": _ledger_ev() for name in ("coreA", "capX", "capT") for s in "+-"}
    # capX- ends in a 210 bp tract 10 bp from its tip; capT+ ends in one at its tip.
    ledger["capX-"] = _ledger_ev(True, telomere_tract_bp=210, telomere_offset_bp=10, telomere_fwd_count=35)
    ledger["capT+"] = _ledger_ev(True, telomere_tract_bp=300, telomere_offset_bp=0, telomere_fwd_count=50)
    ledger["capX+"] = _ledger_ev(rdna_hit_count=2)

    open_end = EndCatalogEntry(
        "SUPER_1",
        "3p",
        ("coreA+",),
        (),
        "coreA+",
        HorizonReason.NO_TELOMERE,
        candidates=[CandidateEnding("capX-", ("graph", "reads:2"), molecule_ids=("r1", "r2"))],
        category=EndCategory.BOUNDED,
    )
    terminal_end = EndCatalogEntry("SUPER_2", "3p", ("capT+",), (), "capT+", None, category=EndCategory.TERMINAL)

    payload = build_end_candidates(
        [open_end, terminal_end], [], None, {}, graph=graph, ledger_map=ledger, core_coverage=60.0
    )
    open_json, terminal_json = payload["ends"]

    assert open_json["as_found"] | {"graph_links": None} == {
        "record": "coreA",
        "strand": "+",
        "length": 20000,
        "tract": None,
        "depth": 60.0,
        "depth_ratio": 1.0,
        "depth_class": "core",
        "graph_links": None,
        "labels": [],
        "reads_at_horizon": None,
    }
    assert open_json["as_found"]["graph_links"] == ["capX+"]

    (cand,) = open_json["candidates"]
    assert cand["record"]["record"] == "capX" and cand["record"]["strand"] == "-"
    # Minus strand: the tract's outward end is the forward record's start, offset from it by 10 bp.
    assert cand["record"]["tract"] == {
        "repeats": 35,
        "bp": 210,
        "offset_bp": 10,
        "start": 10,
        "end": 220,
        "terminal": True,
    }
    assert cand["record"]["depth_class"] == "germline_like"
    assert cand["record"]["depth_ratio"] == pytest.approx(5.0 / 60.0)
    assert cand["spanning_reads"] == 0 and cand["anchor_reads"] == 0

    # An end already terminated by a tract is listed too, with its record and no candidates.
    assert terminal_json["category"] == "terminal_tract"
    assert terminal_json["as_found"]["tract"] == {
        "repeats": 50,
        "bp": 300,
        "offset_bp": 0,
        "start": 3700,
        "end": 4000,
        "terminal": True,
    }
    assert terminal_json["candidates"] == []
    assert not {"capped", "complete", "resolved"} & {str(v) for e in payload["ends"] for v in e.values()}
