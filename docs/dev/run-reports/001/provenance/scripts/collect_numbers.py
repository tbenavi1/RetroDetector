#!/usr/bin/env python3
"""Run specification 001, step 6: count the outputs of the legacy run.

Reads files under the run checkout and writes numbers.json and the per-candidate
consensus/needle table. Changes nothing under the checkout. Standard library only.
Usage: collect_numbers.py REPO OUTDIR
"""
import collections
import glob
import gzip
import json
import os
import re
import sys

repo, outdir = sys.argv[1], sys.argv[2]
os.chdir(repo)
N = {}

REF = "ncbi_dmel"
LONG = "A4xISO1_F1"
SHORT = "ISO1"
PRE = "junctover10.insertthresh10"
SUP = PRE + ".totalsupport10"
READ_SUPPORT = 10


def nlines(path, skip_prefix=None):
    n = 0
    with open(path, "rb") as fh:
        for line in fh:
            if skip_prefix is not None and line.startswith(skip_prefix):
                continue
            n += 1
    return n


# ---------------------------------------------------------------- reference tables
T = f"results/Transcriptome/{REF}/{REF}.transcriptome"
ref = {}
genes, transcripts = set(), set()
rows = 0
with open(T + ".coords.tsv") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        rows += 1
        genes.add(f[0])
        transcripts.add(f[1])
ref["coords.tsv"] = {"rows": rows, "distinct_transcripts": len(transcripts), "distinct_genes": len(genes)}
coords_transcripts = transcripts

genes, transcripts = set(), set()
rows = njunc = 0
junction_pairs = set()
with open(T + ".junctions.tsv") as fh:
    for line in fh:
        f = line.split()
        rows += 1
        genes.add(f[0])
        transcripts.add(f[1])
        njunc += len(f) - 2
        for j in f[2:]:
            junction_pairs.add((f[1], j))
ref["junctions.tsv"] = {
    "rows": rows,
    "distinct_transcripts": len(transcripts),
    "distinct_genes": len(genes),
    "junctions_total": njunc,
    "distinct_transcript_junction_pairs": len(junction_pairs),
    "transcripts_also_in_coords": len(transcripts & coords_transcripts),
}
rows = nintr = 0
distinct_introns = set()
with open(T + ".introns.tsv") as fh:
    for line in fh:
        f = line.split()
        rows += 1
        nintr += len(f) - 2
        distinct_introns.update(f[2:])
ref["introns.tsv"] = {"rows": rows, "introns_total": nintr, "distinct_intron_coordinates": len(distinct_introns)}
ref["intronlengths.tsv"] = {"rows": nlines(T + ".intronlengths.tsv")}
ref["transcriptome.fna.gz.fai"] = {"rows": nlines(T + ".fna.gz.fai")}
n = 0
with gzip.open(f"results/Transcriptome/{REF}/{REF}.multiexontranscriptome.fna.gz", "rb") as fh:
    for line in fh:
        if line.startswith(b">"):
            n += 1
ref["multiexontranscriptome.fna.gz"] = {"sequences": n}
N["reference_tables"] = ref

# ---------------------------------------------------------------- long reads
L = {}
sp = f"results/Spanned/{REF}/{LONG}/long/{REF}.{LONG}.{PRE}.longreads"
reads_by = collections.defaultdict(set)
gene_of = {}
rows = 0
with open(sp + ".spannedjunctions.tsv") as fh:
    for line in fh:
        g, t, j, r = line.split()
        rows += 1
        reads_by[(t, j)].add(r)
        gene_of[t] = g
supported = {k for k, v in reads_by.items() if len(v) >= READ_SUPPORT}
sup_reads = set()
for k in supported:
    sup_reads |= reads_by[k]
all_reads = set()
for v in reads_by.values():
    all_reads |= v
L["spannedjunctions.tsv"] = {
    "rows": rows,
    "distinct_transcript_junction_pairs": len(reads_by),
    "pairs_with_at_least_10_distinct_reads": len(supported),
    "transcripts_with_a_supported_junction": len({t for t, _ in supported}),
    "genes_with_a_supported_junction": len({gene_of[t] for t, _ in supported}),
    "distinct_reads_all": len(all_reads),
    "distinct_reads_on_supported_junctions": len(sup_reads),
}
del reads_by, all_reads
L["spannedjunctions.readnames.txt"] = {
    "rows": nlines(f"results/Spanned/{REF}/{LONG}/long/{REF}.{LONG}.{SUP}.longreads.spannedjunctions.readnames.txt")
}
L["spanningalignments.txt"] = {"rows": nlines(sp + ".spanningalignments.txt")}
L["spanningalignments.sam"] = {"records": nlines(sp + ".spanningalignments.sam", b"@")}
L["flankregions.tsv"] = {"rows": nlines(f"results/Flanks/{REF}/{LONG}/long/{REF}.{LONG}.{PRE}.longreads.flankregions.tsv")}

anchor = {}
for p in sorted(glob.glob(f"results/Anchor/{REF}/{LONG}/*.sam")):
    anchor[os.path.basename(p)] = {"records": nlines(p, b"@"), "bytes": os.path.getsize(p)}
L["anchor_sam_files"] = anchor

AS = {}
for p in sorted(glob.glob(f"results/AS/{REF}/{LONG}/*")):
    AS[os.path.basename(p)] = {"rows": nlines(p), "bytes": os.path.getsize(p)}
L["AS_files"] = AS

R = f"results/retrogenes/{REF}/{LONG}/long/{REF}.{LONG}.{SUP}"
res = {}
for suffix in (
    "retrogenes.final.results.tsv",
    "retrogenes.final.mainchrom.results.tsv",
    "retrogenes.duplicate.results.tsv",
    "retrogenes.lowconfidence.results.tsv",
    "retrogenes.chrommovement.results.tsv",
):
    p = f"{R}.{suffix}"
    with open(p) as fh:
        lines = fh.read().split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    tab9 = [x for x in lines if len(x.split("\t")) >= 9]
    res[suffix] = {
        "lines": len(lines),
        "lines_with_9_or_more_tab_fields": len(tab9),
        "distinct_genes_in_those": len({x.split("\t")[0] for x in tab9}),
        "bytes": os.path.getsize(p),
    }
p = f"results/retrogenes/{REF}/{LONG}/long/novel/{REF}.{LONG}.{SUP}.novel"
res["novel"] = {"lines": nlines(p), "bytes": os.path.getsize(p)}
p = f"results/final_outputs/{REF}/{LONG}/{LONG}.retrogene_consensus_sequences.fa"
nseq = nbases = 0
with open(p) as fh:
    for line in fh:
        if line.startswith(">"):
            nseq += 1
        else:
            nbases += len(line.strip())
res["retrogene_consensus_sequences.fa"] = {"sequences": nseq, "bases": nbases, "bytes": os.path.getsize(p)}
L["result_tables"] = res

# per-candidate consensus and needle states
diff = f"results/AS/{REF}/{LONG}/{REF}.{LONG}.{SUP}.genome.best.AS.diff"
cdir = f"results/retrogenes/{REF}/{LONG}/long/consensus/"
cpre = f"{cdir}{REF}.{LONG}.{SUP}.retrogene."
fa_states = collections.Counter()
nd_states = collections.Counter()
ident_re = re.compile(r"^# Identity:\s+(\d+)/(\d+)\s+\(\s*([0-9.]+)%\)")
expected = set()
table = ["row\tgeneid\tregion\tdirection\tsupporting_reads\tconsensus_fasta\tconsensus_bases\tconsensus_N\tneedle\tneedle_identity\tneedle_identity_pct"]
only_n = 0
with open(diff) as fh:
    for i, line in enumerate(fh, 1):
        geneid, transcript, region, direction, readnames = line.strip().split()
        key = geneid + "." + region.split(":")[0] + "." + region.split(":")[1]
        fa = cpre + key + ".consensus.fasta"
        nd = cpre + key + ".needle"
        expected.add(os.path.basename(fa))
        expected.add(os.path.basename(nd))
        bases = n_n = 0
        if not os.path.exists(fa):
            fs = "missing"
        else:
            seq = ""
            with open(fa) as f2:
                for l2 in f2:
                    if not l2.startswith(">"):
                        seq += l2.strip()
            bases = len(seq)
            n_n = seq.upper().count("N")
            fs = "has sequence" if bases > 0 else "header only or empty"
            if bases > 0 and n_n == bases:
                only_n += 1
        ident = pct = ""
        if not os.path.exists(nd):
            ns = "missing"
        elif os.path.getsize(nd) == 0:
            ns = "empty"
        else:
            ns = "present, no readable identity line"
            with open(nd, errors="replace") as f2:
                for l2 in f2:
                    m = ident_re.match(l2)
                    if m:
                        ns = "present, readable identity"
                        ident = f"{m.group(1)}/{m.group(2)}"
                        pct = m.group(3)
                        break
        fa_states[fs] += 1
        nd_states[ns] += 1
        table.append(
            f"{i}\t{geneid}\t{region}\t{direction}\t{len(readnames.split(','))}\t{fs}\t{bases}\t{n_n}\t{ns}\t{ident}\t{pct}"
        )
present = set(os.listdir(cdir))
L["consensus_needle_check"] = {
    "diff_rows": len(table) - 1,
    "distinct_expected_consensus_fasta_names": len({x for x in expected if x.endswith(".fasta")}),
    "consensus_fasta_states": dict(fa_states),
    "consensus_with_sequence_that_is_all_N": only_n,
    "needle_states": dict(nd_states),
    "files_in_consensus_dir": len(present),
    "files_in_consensus_dir_by_suffix": dict(collections.Counter(x.rsplit(".", 1)[-1] for x in present)),
    "files_in_consensus_dir_not_expected_from_diff": sorted(present - expected),
    "transcript_fasta_files_under_results_Consensus": len(glob.glob(f"results/Consensus/{REF}/{LONG}/long/*.transcript.fasta")),
    "distinct_geneids_in_diff": len({x.split("\t")[1] for x in table[1:]}),
}
with open(os.path.join(outdir, "consensus_needle_states.tsv"), "w") as fh:
    fh.write("\n".join(table) + "\n")
N["long_reads"] = L

# ---------------------------------------------------------------- short reads
S = {}
p = f"results/Spanned/{REF}/{SHORT}/short/{REF}.{SHORT}.{PRE}.shortreads.spannedjunctions.tsv"
by_class = collections.Counter()
alt = collections.Counter()
distinct_rows = set()
pairs = collections.defaultdict(set)
rows = 0
with open(p) as fh:
    for line in fh:
        g, t, j, r, cls, tlen = line.split()
        rows += 1
        by_class[cls] += 1
        alt["read name contains lcl| (alternate)" if "lcl|" in r else "read name without lcl|"] += 1
        distinct_rows.add(line)
        pairs[(t, j)].add(r)
S["spannedjunctions.tsv"] = {
    "rows": rows,
    "rows_by_evidence_class": dict(by_class),
    "rows_by_read_name_kind": dict(alt),
    "distinct_rows": len(distinct_rows),
    "distinct_rows_by_evidence_class": dict(collections.Counter(x.split()[4] for x in distinct_rows)),
    "distinct_transcript_junction_pairs": len(pairs),
    "pairs_with_at_least_10_distinct_reads": sum(1 for v in pairs.values() if len(v) >= READ_SUPPORT),
}
del distinct_rows, pairs
S["spanningalignments.sam"] = {
    "records": nlines(f"results/Spanned/{REF}/{SHORT}/short/{REF}.{SHORT}.{PRE}.shortreads.spanningalignments.sam", b"@")
}
S["overlapping.genes.tsv"] = {"rows": nlines(f"results/Spanned/{REF}/{SHORT}/short/{REF}.{SHORT}.shortreads.overlapping.genes.tsv")}
summ = {}
for p in sorted(glob.glob(f"results/Summary/{REF}/{SHORT}/short/*")):
    genes, transcripts = set(), set()
    rows = spanned = 0
    with open(p) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows += 1
            genes.add(f[0])
            transcripts.add(f[1])
            if p.endswith("numspannedjunctions.tsv"):
                spanned += int(f[3])
    d = {"rows": rows, "distinct_transcripts": len(transcripts), "distinct_genes": len(genes), "bytes": os.path.getsize(p)}
    if p.endswith("numspannedjunctions.tsv"):
        d["sum_of_spanned_junctions_column"] = spanned
    summ[os.path.basename(p)] = d
S["summary_files"] = summ
N["short_reads"] = S

with open(os.path.join(outdir, "numbers.json"), "w") as fh:
    json.dump(N, fh, indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
