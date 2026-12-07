#!/usr/bin/env python3
"""Run specification 002: checks across the prepare-annotation outputs (steps 3, 4, 6, 7).

usage: analyze.py WORK_DIR ANALYSIS_DIR [LEGACY_INTRONS_TSV]

Reads WORK_DIR/out/<run>/ for runs A to H. Writes small TSV and JSON files to ANALYSIS_DIR.
Only the standard library is used.
"""
from __future__ import annotations

import csv
import json
import re
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

RUNS = "ABCDEFGH"
PAIRS = (("B", "A"), ("C", "D"), ("E", "F"))  # (GTF run, GFF3 run)
N_EXAMPLES = 20
csv.field_size_limit(1 << 30)


def rows(path: Path):
    with open(path, newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)


def time_v(stderr: Path) -> dict:
    out = {}
    for line in stderr.read_text(errors="replace").splitlines():
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            out["wall"] = line.rsplit(" ", 1)[1]
        elif line.startswith("Maximum resident set size (kbytes):"):
            out["max_rss_kb"] = int(line.rsplit(" ", 1)[1])
        elif line.startswith("Exit status:"):
            out["time_exit_status"] = int(line.rsplit(" ", 1)[1])
        elif line.startswith("User time (seconds):"):
            out["user_s"] = float(line.rsplit(" ", 1)[1])
    return out


def per_run(work: Path, analysis: Path, run: str) -> dict:
    out = work / "out" / run
    result: dict = {"run": run}
    code = work / "out" / f"{run}.exitcode"
    result["exit_code"] = int(code.read_text().strip()) if code.exists() else None
    stderr = work / "out" / f"{run}.stderr"
    if stderr.exists():
        result.update(time_v(stderr))
    summary_path = out / f"{run}.summary.json"
    if not summary_path.exists():
        return result
    summary = json.loads(summary_path.read_text())
    result["summary"] = summary

    # Step 3: left-out records by reason, first 20 of each reason.
    skipped = out / f"{run}.skipped.tsv"
    reasons: Counter = Counter()
    examples = defaultdict(list)
    for row in rows(skipped):
        reasons[row["reason"]] += 1
        if len(examples[row["reason"]]) < N_EXAMPLES:
            examples[row["reason"]].append(row["record"])
    with open(analysis / f"{run}.skipped.counts.tsv", "w") as handle:
        handle.write("reason\tcount\n")
        for reason, count in reasons.most_common():
            handle.write(f"{reason}\t{count}\n")
    with open(analysis / f"{run}.skipped.examples.tsv", "w") as handle:
        handle.write("reason\trecord\n")
        for reason, _ in reasons.most_common():
            for record in examples[reason]:
                handle.write(f"{reason}\t{record}\n")
    result["skipped_rows"] = sum(reasons.values())
    result["skipped_by_reason"] = dict(reasons.most_common())
    result["skipped_bytes"] = skipped.stat().st_size
    if skipped.stat().st_size < 5_000_000:
        shutil.copyfile(skipped, analysis / f"{run}.skipped.tsv")

    # Step 4: FASTA index against the transcript table.
    lengths = {}
    multi = 0
    for row in rows(out / f"{run}.transcripts.tsv"):
        lengths[row["transcript_id"]] = int(row["length"])
        multi += int(row["n_exons"]) > 1
    fai = out / f"{run}.multiexon.fa.fai"
    step4 = {"transcripts_tsv_rows": len(lengths), "transcripts_tsv_multi_exon": multi}
    if fai.exists():
        records = 0
        mismatches = []
        missing = 0
        with open(fai) as handle:
            for line in handle:
                name, length = line.split("\t")[:2]
                records += 1
                if name not in lengths:
                    missing += 1
                    if len(mismatches) < N_EXAMPLES:
                        mismatches.append([name, int(length), None])
                elif lengths[name] != int(length):
                    if len(mismatches) < N_EXAMPLES:
                        mismatches.append([name, int(length), lengths[name]])
                    missing += 0
        n_mismatch = 0
        with open(fai) as handle:
            for line in handle:
                name, length = line.split("\t")[:2]
                n_mismatch += lengths.get(name) != int(length)
        step4.update(
            fasta_records=records,
            equals_summary_multi_exon=records == summary["multi_exon_transcripts"],
            length_mismatches=n_mismatch,
            fasta_names_not_in_table=missing,
            mismatch_examples=mismatches,
        )
    for name in ("faidx", "minimap2"):
        status = work / "out" / f"{run}.{name}.status"
        step4[f"{name}_status"] = status.read_text().strip() if status.exists() else None
    log = work / "out" / f"{run}.minimap2.log"
    step4["minimap2_log_tail"] = log.read_text().splitlines()[-3:] if log.exists() else None
    result["step4_5"] = step4

    # Short introns: distinct introns of 10 bp or shorter.
    short = {}
    for row in rows(out / f"{run}.junctions.tsv"):
        if int(row["intron_length"]) <= 10:
            key = (row["contig"], int(row["intron_start"]), int(row["intron_end"]), row["strand"])
            short.setdefault(key, (row["gene_id"], row["transcript_id"]))
    with open(analysis / f"{run}.short_introns.examples.tsv", "w") as handle:
        handle.write("contig\tintron_start\tintron_end\tstrand\tintron_length\tgene_id\ttranscript_id\n")
        for key in sorted(short)[:N_EXAMPLES]:
            handle.write("\t".join(map(str, (*key, key[2] - key[1] + 1, *short[key]))) + "\n")
    result["distinct_short_introns_in_junction_table"] = len(short)
    return result


def junction_table(path: Path):
    """Return (set of (contig, start, end, strand), transcript -> record)."""
    introns = set()
    transcripts: dict = {}
    for row in rows(path):
        key = (row["contig"], int(row["intron_start"]), int(row["intron_end"]), row["strand"])
        introns.add(key)
        record = transcripts.setdefault(
            row["transcript_id"],
            {"gene": row["gene_id"], "contig": row["contig"], "strand": row["strand"], "introns": []},
        )
        record["introns"].append((int(row["junction_index"]), key[1], key[2]))
    for record in transcripts.values():
        record["introns"] = tuple((s, e) for _, s, e in sorted(record["introns"]))
    return introns, transcripts


def write_examples(path: Path, header: str, items) -> None:
    with open(path, "w") as handle:
        handle.write(header + "\n")
        for item in items:
            handle.write("\t".join(map(str, item)) + "\n")


def strip_transcript(identifier: str) -> str:
    return re.sub(r"^(rna-|transcript:)", "", identifier)


def strip_gene(identifier: str) -> str:
    return re.sub(r"^(gene-|gene:)", "", identifier)


def compare_pair(work: Path, analysis: Path, gtf: str, gff: str) -> dict:
    tag = f"{gtf}_vs_{gff}"
    paths = {r: work / "out" / r / f"{r}.junctions.tsv" for r in (gtf, gff)}
    if not all(p.exists() for p in paths.values()):
        return {"pair": tag, "skipped": "a junction table is missing"}
    introns_gtf, tx_gtf = junction_table(paths[gtf])
    introns_gff, tx_gff_raw = junction_table(paths[gff])
    only_gtf = sorted(introns_gtf - introns_gff)
    only_gff = sorted(introns_gff - introns_gtf)
    header = "contig\tintron_start\tintron_end\tstrand"
    write_examples(analysis / f"step7.{tag}.introns_only_in_{gtf}.examples.tsv", header, only_gtf[:N_EXAMPLES])
    write_examples(analysis / f"step7.{tag}.introns_only_in_{gff}.examples.tsv", header, only_gff[:N_EXAMPLES])
    result = {
        "pair": tag,
        "gtf_run": gtf,
        "gff3_run": gff,
        f"distinct_introns_{gtf}": len(introns_gtf),
        f"distinct_introns_{gff}": len(introns_gff),
        "intersection": len(introns_gtf & introns_gff),
        f"only_in_{gtf}": len(only_gtf),
        f"only_in_{gff}": len(only_gff),
    }
    # Transcript by transcript, over every transcript in the two transcript tables.
    # Single-exon transcripts have an empty intron list.
    def all_transcripts(run: str, with_introns: dict) -> dict:
        table = {}
        for row in rows(work / "out" / run / f"{run}.transcripts.tsv"):
            table[row["transcript_id"]] = {
                "gene": row["gene_id"],
                "contig": row["contig"],
                "strand": row["strand"],
                "n_exons": int(row["n_exons"]),
                "structure": (row["contig"], row["strand"], row["exon_starts"], row["exon_ends"]),
                "introns": with_introns.get(row["transcript_id"], {}).get("introns", ()),
            }
        return table

    tx_gtf = all_transcripts(gtf, tx_gtf)
    tx_gff_raw = all_transcripts(gff, tx_gff_raw)
    tx_gff: dict = {}
    collisions = 0
    for identifier, record in tx_gff_raw.items():
        stripped = strip_transcript(identifier)
        collisions += stripped in tx_gff
        tx_gff[stripped] = dict(record, original=identifier)
    matched = sorted(set(tx_gtf) & set(tx_gff))
    result.update(
        {
            f"transcripts_{gtf}": len(tx_gtf),
            f"transcripts_{gff}": len(tx_gff_raw),
            f"multi_exon_transcripts_{gtf}": sum(t["n_exons"] > 1 for t in tx_gtf.values()),
            f"multi_exon_transcripts_{gff}": sum(t["n_exons"] > 1 for t in tx_gff_raw.values()),
            "gff3_id_collisions_after_stripping": collisions,
            "matched_transcripts": len(matched),
            "matched_multi_exon": sum(tx_gtf[t]["n_exons"] > 1 for t in matched),
            f"share_of_{gtf}_matched": len(matched) / len(tx_gtf) if tx_gtf else None,
            f"share_of_{gff}_matched": len(matched) / len(tx_gff_raw) if tx_gff_raw else None,
        }
    )
    unmatched_gtf = sorted(set(tx_gtf) - set(tx_gff))
    unmatched_gff = sorted(set(tx_gff) - set(tx_gtf))

    def id_class(identifier: str) -> str:
        if re.match(r"^unassigned_transcript_\d+$", identifier):
            return "unassigned_transcript_N"
        for prefix in ("gene-", "rna-", "id-", "transcript:", "gene:"):
            if identifier.startswith(prefix):
                return prefix + "*"
        return "other"

    unmatched_rows = [
        (gtf, t, tx_gtf[t]["gene"], tx_gtf[t]["contig"], tx_gtf[t]["strand"], tx_gtf[t]["n_exons"])
        for t in unmatched_gtf
    ] + [
        (gff, tx_gff[t]["original"], tx_gff[t]["gene"], tx_gff[t]["contig"], tx_gff[t]["strand"], tx_gff[t]["n_exons"])
        for t in unmatched_gff
    ]
    header_unmatched = "side\ttranscript_id\tgene_id\tcontig\tstrand\tn_exons"
    write_examples(
        analysis / f"step7.{tag}.unmatched_transcripts.examples.tsv",
        header_unmatched,
        unmatched_rows[: N_EXAMPLES] + unmatched_rows[len(unmatched_gtf) : len(unmatched_gtf) + N_EXAMPLES]
        if len(unmatched_gtf) > N_EXAMPLES
        else unmatched_rows[: len(unmatched_gtf) + N_EXAMPLES],
    )
    if len(unmatched_rows) <= 20000:
        write_examples(analysis / f"step7.{tag}.unmatched_transcripts.all.tsv", header_unmatched, unmatched_rows)
    result["unmatched_gtf_side"] = len(unmatched_gtf)
    result["unmatched_gff3_side"] = len(unmatched_gff)
    result["unmatched_gtf_side_multi_exon"] = sum(tx_gtf[t]["n_exons"] > 1 for t in unmatched_gtf)
    result["unmatched_gff3_side_multi_exon"] = sum(tx_gff[t]["n_exons"] > 1 for t in unmatched_gff)
    result["unmatched_gtf_side_by_id_class"] = dict(Counter(id_class(t) for t in unmatched_gtf))
    result["unmatched_gff3_side_by_id_class"] = dict(Counter(id_class(tx_gff[t]["original"]) for t in unmatched_gff))
    # Not part of the specification's matching rule: among the unmatched, how many have a partner
    # on the other side with the same gene, contig, strand and exon coordinates?
    by_structure = defaultdict(list)
    for t in unmatched_gff:
        by_structure[(strip_gene(tx_gff[t]["gene"]), tx_gff[t]["structure"])].append(t)
    partnered = sum((tx_gtf[t]["gene"], tx_gtf[t]["structure"]) in by_structure for t in unmatched_gtf)
    result["unmatched_gtf_side_with_same_gene_and_exons_on_gff3_side"] = partnered
    gtf_structures = {(tx_gtf[t]["gene"], tx_gtf[t]["structure"]) for t in unmatched_gtf}
    result["unmatched_gff3_side_with_same_gene_and_exons_on_gtf_side"] = sum(
        (strip_gene(tx_gff[t]["gene"]), tx_gff[t]["structure"]) in gtf_structures for t in unmatched_gff
    )
    disagree = defaultdict(list)
    counts: Counter = Counter()
    agree_all = 0
    for t in matched:
        a, b = tx_gtf[t], tx_gff[t]
        kinds = []
        if a["contig"] != b["contig"]:
            kinds.append("contig")
        if a["strand"] != b["strand"]:
            kinds.append("strand")
        if a["introns"] != b["introns"]:
            kinds.append("introns")
        if a["gene"] != strip_gene(b["gene"]):
            kinds.append("gene")
        if not kinds:
            agree_all += 1
        for kind in kinds:
            counts[kind] += 1
            if len(disagree[kind]) < N_EXAMPLES:
                if kind == "introns":
                    detail = (";".join(f"{s}-{e}" for s, e in a["introns"])[:300], ";".join(f"{s}-{e}" for s, e in b["introns"])[:300])
                else:
                    detail = (a[kind], b[kind])
                disagree[kind].append((kind, t, b["original"], *detail))
    result["matched_agree_on_all_four"] = agree_all
    result["matched_disagreements_by_kind"] = dict(counts)
    write_examples(
        analysis / f"step7.{tag}.transcript_disagreements.examples.tsv",
        f"kind\ttranscript_id\tgff3_transcript_id\tvalue_{gtf}\tvalue_{gff}",
        [item for kind in ("contig", "strand", "introns", "gene") for item in disagree[kind]],
    )
    return result


def legacy_comparison(work: Path, analysis: Path, legacy: Path | None) -> dict:
    if legacy is None or not legacy.exists():
        return {"skipped": f"legacy introns file not found: {legacy}"}
    legacy_introns: dict = {}
    legacy_rows = 0
    pattern = re.compile(r"^(.+):(\d+)-(\d+)$")
    unparsed = 0
    with open(legacy) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            legacy_rows += 1
            for field in fields[2:]:
                match = pattern.match(field)
                if not match:
                    unparsed += bool(field)
                    continue
                key = (match.group(1), int(match.group(2)), int(match.group(3)))
                legacy_introns.setdefault(key, (fields[0], fields[1]))
    new_introns: dict = {}
    for row in rows(work / "out" / "A" / "A.junctions.tsv"):
        key = (row["contig"], int(row["intron_start"]), int(row["intron_end"]))
        new_introns.setdefault(key, (row["gene_id"], row["transcript_id"], row["strand"]))
    only_legacy = sorted(set(legacy_introns) - set(new_introns))
    only_new = sorted(set(new_introns) - set(legacy_introns))
    write_examples(
        analysis / "step6.introns_only_in_legacy.tsv",
        "contig\tintron_start\tintron_end\tlegacy_gene\tlegacy_transcript",
        [(*k, *legacy_introns[k]) for k in only_legacy],
    )
    write_examples(
        analysis / "step6.introns_only_in_A.examples.tsv",
        "contig\tintron_start\tintron_end\tgene_id\ttranscript_id\tstrand",
        [(*k, *new_introns[k]) for k in only_new[:N_EXAMPLES]],
    )
    # Which transcripts carry the A-only introns: a view of what the legacy parser leaves out.
    prefixes = Counter(re.sub(r"^rna-", "", new_introns[k][1]).split("_")[0] for k in only_new)
    return {
        "legacy_file": str(legacy),
        "legacy_rows": legacy_rows,
        "legacy_unparsed_fields": unparsed,
        "legacy_distinct_introns": len(legacy_introns),
        "A_distinct_introns_ignoring_strand": len(new_introns),
        "intersection": len(set(legacy_introns) & set(new_introns)),
        "only_in_legacy": len(only_legacy),
        "only_in_A": len(only_new),
        "only_in_A_first_transcript_prefix": dict(prefixes.most_common()),
    }


def main() -> None:
    work, analysis = Path(sys.argv[1]), Path(sys.argv[2])
    legacy = Path(sys.argv[3]) if len(sys.argv) > 3 else None
    analysis.mkdir(parents=True, exist_ok=True)
    results = {"runs": {}, "step7": [], "step6": None}
    for run in RUNS:
        results["runs"][run] = per_run(work, analysis, run)
        print(run, "done", flush=True)
    results["step6"] = legacy_comparison(work, analysis, legacy)
    print("step 6 done", flush=True)
    for gtf, gff in PAIRS:
        results["step7"].append(compare_pair(work, analysis, gtf, gff))
        print(gtf, gff, "done", flush=True)
    (analysis / "results.json").write_text(json.dumps(results, indent=1) + "\n")


if __name__ == "__main__":
    main()
