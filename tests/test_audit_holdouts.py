"""Holdout audit of chromosome-end calls (#94).

``tests/data/audit_end_calls.tsv`` records what the reviewed graph audits in ``docs/*_GRAPH_REFINEMENT.md``
(and the DF5120 recipe) say about each of the 12 ends of five Oscheius samples. For the four samples with
staged inputs, ``gfapdefinisher finish`` is run in-process and its own end catalog and telomere tracts are
compared with the audit:

(a) an end the audit leaves OPEN must not be reported as ending in a telomere tract;
(b) where the audit's cap is a named unitig, the end's as-found record or one of its candidates must be
    that record with the audit's strand (the tool lists candidates; it calls nothing capped);
(c) every reported telomere tract must be a substring of an input GFA record (no padding, no stitching).

Each currently failing assertion is an ``xfail(strict=True)`` so a fix flips it to a failure to be removed.
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path

import pytest

from gfapdefinisher.cli import main

pytestmark = pytest.mark.benchmark

REPO = Path(__file__).resolve().parent.parent
FIXTURE = Path(__file__).parent / "data" / "audit_end_calls.tsv"
BENCH = Path("data/benchmark")
CALLS = {"CAP", "PROVISIONAL", "OPEN", "RDNA_TERMINUS"}
SAMPLES = ["DF5120", "JU1382", "JU75", "PS1017", "PS2068"]
STAGED = ["DF5120", "JU1382", "PS1017", "PS2068"]
CHROMS = ["I", "II", "III", "IV", "V", "X"]


def load_audit() -> list[dict[str, str]]:
    with FIXTURE.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


AUDIT = load_audit()
AUDIT_BY_KEY = {(r["sample"], r["chrom"], r["end"]): r for r in AUDIT}

# Audit end -> (tool end_id, scaffold reversed relative to the audit's orientation).
# DF5120: the six SUPER scaffolds named by the cap unitigs in benchmarks/df5120_t2t.json (II, V and X are reversed).
# JU1382 and PS1017: finish scaffolds aligned (minimap2 -x asm20) to the review FASTA / frozen reference; an audit
# end is assigned to a scaffold end that lies within 80 kb of the chromosome tip. Audit ends with no such scaffold
# end are absent. PS2068: finish nominates no chromosome-scale scaffold, so the tool emits no end at all.
TOOL_ENDS: dict[str, dict[tuple[str, str], tuple[str, bool]]] = {
    "DF5120": {
        ("I", "5p"): ("SUPER_4:5p", False),
        ("I", "3p"): ("SUPER_4:3p", False),
        ("II", "5p"): ("SUPER_2:3p", True),
        ("II", "3p"): ("SUPER_2:5p", True),
        ("III", "5p"): ("SUPER_5:5p", False),
        ("III", "3p"): ("SUPER_5:3p", False),
        ("IV", "5p"): ("SUPER_3:5p", False),
        ("IV", "3p"): ("SUPER_3:3p", False),
        ("V", "5p"): ("SUPER_6:3p", True),
        ("V", "3p"): ("SUPER_6:5p", True),
        ("X", "5p"): ("SUPER_1:3p", True),
        ("X", "3p"): ("SUPER_1:5p", True),
    },
    "JU1382": {
        ("I", "5p"): ("SUPER_7:5p", False),
        ("I", "3p"): ("SUPER_2:3p", False),
        ("II", "5p"): ("SUPER_12:3p", True),
        ("II", "3p"): ("SUPER_11:3p", False),
        ("III", "5p"): ("SUPER_1:3p", True),
        ("III", "3p"): ("SUPER_1:5p", True),
        ("V", "5p"): ("SUPER_4:5p", False),
        ("V", "3p"): ("SUPER_9:3p", False),
        ("X", "5p"): ("SUPER_6:5p", False),
    },
    "PS1017": {
        ("I", "5p"): ("SUPER_9:3p", True),
        ("I", "3p"): ("SUPER_13:3p", False),
        ("II", "5p"): ("SUPER_4:5p", False),
        ("II", "3p"): ("SUPER_2:5p", True),
        ("III", "5p"): ("SUPER_3:5p", False),
        ("IV", "5p"): ("SUPER_6:5p", False),
        ("V", "5p"): ("SUPER_5:3p", True),
        ("V", "3p"): ("SUPER_16:3p", False),
        ("X", "5p"): ("SUPER_11:5p", False),
    },
    "PS2068": {},
}

# (check, sample, chrom, end) -> what the tool does today. Keep in step with the audit: strict xfails flip on a fix.
XFAIL: dict[tuple[str, str, str, str], str] = {
    ("a", "PS1017", "X", "5p"): (
        "X 5p (SUPER_11:5p) ends in a telomere tract 44.6 kb inside the frozen tip, which the audit leaves open"
    ),
}


# Audit caps beyond a core-unitig telomere are listed only through ONT alignments (read anchors and spanning reads);
# from the graph alone `finish` lists the somatic core unitig. Skip when the PAF is not staged.
NEEDS_ONT_PAF = {("DF5120", "IV", "3p"), ("DF5120", "V", "3p")}


def marks_for(check: str, sample: str, chrom: str, end: str):
    reason = XFAIL.get((check, sample, chrom, end))
    return [pytest.mark.xfail(strict=True, reason=f"#94: {reason}")] if reason else []


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def flip(strand: str) -> str:
    return "-" if strand == "+" else "+"


@cache
def _finish_dir(sample: str, root: Path) -> Path:
    data = BENCH / sample
    inputs = {
        "--gfa": data / "asm.p_utg.gfa.gz",
        "--tiara": data / "tiara_unitigs.txt",
        "--barrnap": data / "barrnap_rdna.gff",
    }
    paf = data / "ont_to_utgs.paf"
    if paf.exists():
        inputs["--ont-paf"] = paf
    if not all(p.exists() for p in inputs.values()):
        pytest.skip(f"{sample} benchmark inputs missing in {data}")
    out = root / sample
    args = ["finish", "--nominate-super", "--out-dir", str(out)]
    for flag, path in inputs.items():
        args += [flag, str(path)]
    assert main(args) == 0
    return out


@pytest.fixture(scope="session")
def finish_dir(tmp_path_factory):
    root = tmp_path_factory.mktemp("audit_holdouts")
    return lambda sample: _finish_dir(sample, root)


def read_catalog(out: Path) -> dict[str, dict[str, str]]:
    with (out / "end_catalog.tsv").open() as fh:
        return {r["end_id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def read_candidates(out: Path) -> dict[str, dict]:
    return {e["end_id"]: e for e in json.loads((out / "end_candidates.json").read_text())["ends"]}


def read_tracts(out: Path) -> dict[tuple[str, str], tuple[int, int]]:
    tracts = {}
    for line in (out / "telomeres.bed").read_text().splitlines():
        name, start, end, kind, *_ = line.split("\t")
        tracts[(name, kind.removeprefix("telomere_"))] = (int(start), int(end))
    return tracts


def tool_end(out: Path, sample: str, chrom: str, end: str):
    """Tool view of one audit end: (end_id, reversed, catalog row, tract span) or None when no scaffold end maps."""
    mapped = TOOL_ENDS[sample].get((chrom, end))
    if mapped is None:
        return None
    end_id, reversed_ = mapped
    scaffold, side = end_id.split(":")
    return end_id, reversed_, read_catalog(out)[end_id], read_tracts(out).get((scaffold, side))


def tool_tract(row: dict[str, str], tract) -> bool:
    """Whether the end is found ending in a telomere tract. It is an observation, not a cap call."""
    return row["category"] == "terminal_tract" or tract is not None


def tool_records(out: Path, end_id: str, reversed_: bool) -> set[tuple[str, str]]:
    """As-found record and candidate records of one end, as (unitig, strand) in the audit's orientation."""
    side = end_id.split(":")[1]
    end = read_candidates(out)[end_id]
    listed = {(r["record"], r["strand"]) for r in [end["as_found"], *(c["record"] for c in end["candidates"])]}
    oriented = set()
    for record, strand in listed:
        forward = strand if side == "3p" else flip(strand)
        oriented.add((record, flip(forward) if reversed_ else forward))
    return oriented


@cache
def input_haystack(sample: str) -> str:
    """Upper-case primary-graph segments and staged ONT reads, newline separated."""
    data = BENCH / sample
    parts = []
    with gzip.open(data / "asm.p_utg.gfa.gz", "rt") as fh:
        parts.extend(line.split("\t")[2].upper() for line in fh if line[0] == "S")
    reads = data / "ont_spanning_reads.fa.gz"
    if reads.exists():
        with gzip.open(reads, "rt") as fh:
            parts.extend(line.strip().upper() for line in fh if line[0] != ">")
    return "\n".join(parts)


def scaffold_slices(out: Path, spans: dict[str, list[tuple[int, int]]]) -> dict[tuple[str, int, int], str]:
    wanted = set(spans)
    seqs: dict[str, list[str]] = {}
    name = None
    with (out / "scaffolds.fasta").open() as fh:
        for line in fh:
            if line[0] == ">":
                name = line[1:].split()[0]
                if name in wanted:
                    seqs[name] = []
            elif name in seqs:
                seqs[name].append(line.strip())
    result = {}
    for name, chunks in seqs.items():
        seq = "".join(chunks).upper()
        for start, end in spans[name]:
            result[(name, start, end)] = seq[start:end]
    return result


def unsupported_tracts(out: Path, sample: str, only: set[tuple[str, str]] | None = None) -> list[str]:
    tracts = {k: v for k, v in read_tracts(out).items() if only is None or k in only}
    spans = defaultdict(list)
    for (name, _), (start, end) in tracts.items():
        spans[name].append((start, end))
    slices = scaffold_slices(out, spans)
    hay = input_haystack(sample)
    bad = []
    for (name, side), (start, end) in sorted(tracts.items()):
        tract = slices[(name, start, end)]
        if tract not in hay and revcomp(tract) not in hay:
            bad.append(f"{name}:{side}[{start}:{end}]")
    return bad


# ---- fixture integrity (no staged data needed) ----------------------------------------------------------------


def test_fixture_has_sixty_rows_covering_every_end():
    assert len(AUDIT) == 60
    assert {(r["sample"], r["chrom"], r["end"]) for r in AUDIT} == {
        (s, c, e) for s in SAMPLES for c in CHROMS for e in ("5p", "3p")
    }
    assert all(r["audit_call"] in CALLS for r in AUDIT)
    assert all(r["end"] in {"5p", "3p"} and r["cap_strand"] in {"", "+", "-"} for r in AUDIT)
    assert all(r["source"] for r in AUDIT)


def test_fixture_matches_documented_counts():
    counts = {s: Counter(r["audit_call"] for r in AUDIT if r["sample"] == s) for s in SAMPLES}
    assert counts["DF5120"] == {"CAP": 8, "PROVISIONAL": 3, "RDNA_TERMINUS": 1}  # 12 caps
    assert AUDIT_BY_KEY[("DF5120", "III", "5p")]["audit_call"] == "PROVISIONAL"
    assert {k[1] + k[2] for k, r in AUDIT_BY_KEY.items() if k[0] == "DF5120" and r["audit_call"] == "PROVISIONAL"} == {
        "III5p",
        "IV3p",
        "V3p",
    }
    assert counts["JU1382"] == {"CAP": 7, "PROVISIONAL": 1, "OPEN": 4}
    assert AUDIT_BY_KEY[("JU1382", "IV", "5p")]["audit_call"] == "PROVISIONAL"
    assert counts["PS1017"]["OPEN"] == 5 and counts["PS1017"]["CAP"] + counts["PS1017"]["RDNA_TERMINUS"] == 7
    assert counts["PS2068"]["OPEN"] == 1 and sum(counts["PS2068"].values()) - counts["PS2068"]["OPEN"] == 11
    assert AUDIT_BY_KEY[("PS2068", "III", "5p")]["audit_call"] == "OPEN"
    assert counts["JU75"]["OPEN"] == 0  # no staged GFA: fixture rows only


def test_fixture_sources_cite_existing_lines():
    for r in AUDIT:
        for cite in r["source"].split(";"):
            path, line = cite.rsplit(":", 1)
            assert int(line) <= len((REPO / path).read_text().splitlines()), (r["sample"], r["chrom"], r["end"], cite)


def test_df5120_fixture_caps_equal_the_recipe():
    import json

    recipe = json.loads((REPO / "benchmarks" / "df5120_t2t.json").read_text())
    for chrom in recipe["chromosomes"]:
        for end in ("5p", "3p"):
            cap = chrom[f"cap_{end}"]
            row = AUDIT_BY_KEY[("DF5120", chrom["name"], end)]
            assert (row["cap_record"], row["cap_strand"]) == (cap["record"], cap["strand"])


def test_fixture_cap_records_are_documented_for_non_open_ends_only():
    assert all(r["audit_call"] != "OPEN" for r in AUDIT if r["cap_record"])


# ---- JU75: no staged graph, nothing to run ---------------------------------------------------------------------


def test_ju75_has_twelve_ends_with_valid_calls():
    rows = [r for r in AUDIT if r["sample"] == "JU75"]
    assert len(rows) == 12
    assert {(r["chrom"], r["end"]) for r in rows} == {(c, e) for c in CHROMS for e in ("5p", "3p")}
    assert {r["audit_call"] for r in rows} <= CALLS


# ---- (a) OPEN ends are not claimed ------------------------------------------------------------------------------

OPEN_ROWS = [r for r in AUDIT if r["sample"] in STAGED and r["audit_call"] == "OPEN"]


@pytest.mark.parametrize(
    "row",
    [
        pytest.param(
            r, id=f"{r['sample']}-{r['chrom']}{r['end']}", marks=marks_for("a", r["sample"], r["chrom"], r["end"])
        )
        for r in OPEN_ROWS
    ],
)
def test_open_end_does_not_end_in_a_telomere_tract(finish_dir, row):
    out = finish_dir(row["sample"])
    found = tool_end(out, row["sample"], row["chrom"], row["end"])
    if found is None:  # no scaffold end reaches this tip, so the tool reports nothing
        return
    end_id, _, cat, tract = found
    assert not tool_tract(cat, tract), (
        f"{end_id} is {cat['category']}"
        + (f" with a telomere tract at {tract}" if tract else "")
        + f" but the audit leaves {row['chrom']} {row['end']} open"
    )


# ---- (b) the audit's cap is a listed record ---------------------------------------------------------------------

CAP_ROWS = [r for r in AUDIT if r["sample"] in STAGED and r["cap_record"].startswith("utg")]


@pytest.mark.parametrize(
    "row",
    [
        pytest.param(
            r, id=f"{r['sample']}-{r['chrom']}{r['end']}", marks=marks_for("b", r["sample"], r["chrom"], r["end"])
        )
        for r in CAP_ROWS
    ],
)
def test_audit_cap_is_a_listed_record_of_the_end(finish_dir, row):
    out = finish_dir(row["sample"])
    found = tool_end(out, row["sample"], row["chrom"], row["end"])
    if found is None:
        pytest.skip("no finish scaffold end reaches this tip")
    end_id, reversed_, cat, tract = found
    if (row["sample"], row["chrom"], row["end"]) in NEEDS_ONT_PAF and not (
        BENCH / row["sample"] / "ont_to_utgs.paf"
    ).exists():
        pytest.skip(
            f"{row['sample']} ONT alignments (ont_to_utgs.paf) not staged; the cap is reachable only through them"
        )
    if not tool_tract(cat, tract) and not read_candidates(out)[end_id]["candidates"]:
        pytest.skip(f"{end_id} has no tract and no candidate record")
    listed = tool_records(out, end_id, reversed_)
    records = {record for record, _ in listed}
    assert row["cap_record"] in records, f"{end_id} lists {sorted(records)}, the audit's cap is {row['cap_record']}"
    if row["cap_strand"]:
        assert (row["cap_record"], row["cap_strand"]) in listed, (
            f"{end_id} lists {row['cap_record']} on the wrong strand"
        )


# ---- (c) no synthetic telomere padding --------------------------------------------------------------------------

END_ROWS = [r for r in AUDIT if r["sample"] in STAGED]


@pytest.mark.parametrize(
    "row",
    [
        pytest.param(
            r, id=f"{r['sample']}-{r['chrom']}{r['end']}", marks=marks_for("c", r["sample"], r["chrom"], r["end"])
        )
        for r in END_ROWS
    ],
)
def test_cap_tract_is_input_sequence(finish_dir, row):
    out = finish_dir(row["sample"])
    found = tool_end(out, row["sample"], row["chrom"], row["end"])
    if found is None or found[3] is None:
        pytest.skip("the tool reports no telomere tract at this end")
    end_id = found[0]
    scaffold, side = end_id.split(":")
    bad = unsupported_tracts(out, row["sample"], {(scaffold, side)})
    assert not bad, f"cap tract {bad} is not a substring of any GFA record or staged read"


@pytest.mark.parametrize("sample", STAGED)
def test_every_reported_tract_is_input_sequence(finish_dir, sample):
    out = finish_dir(sample)
    bad = unsupported_tracts(out, sample)
    assert not bad, f"tracts absent from every GFA record and staged read: {bad}"
