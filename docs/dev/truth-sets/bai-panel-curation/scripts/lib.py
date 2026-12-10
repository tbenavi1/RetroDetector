"""Shared helpers for the curation scripts. No decision is taken here."""
import gzip
import os
import re
import sys
from collections import defaultdict, OrderedDict

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)                      # bai-panel-curation/
ROOT = os.path.dirname(OUT)                      # the curator's own folder
INPUTS = os.path.join(ROOT, "inputs")
WORK = os.path.join(ROOT, "work")
ENVBIN = os.path.join(WORK, "env", "bin")
ALN = os.path.join(OUT, "alignments")

PDF = os.path.join(INPUTS, "bai2007", "13059_2006_1493_MOESM1_ESM.pdf")
GENOME_GZ = os.path.join(INPUTS, "refseq", "GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz")
GTF_GZ = os.path.join(INPUTS, "refseq", "GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz")
FAA_GZ = os.path.join(INPUTS, "refseq", "GCF_000001215.4_Release_6_plus_ISO1_MT_protein.faa.gz")
FB_ANNOT = os.path.join(INPUTS, "flybase", "fbgn_annotation_ID_fb_2026_03.tsv.gz")
FB_SYN = os.path.join(INPUTS, "flybase", "fb_synonym_fb_2026_03.tsv.gz")
FB_MAP = os.path.join(INPUTS, "flybase", "gene_map_table_fb_2026_03.tsv.gz")

ARMS = {"NC_004354.4": "X", "NT_033779.5": "2L", "NT_033778.4": "2R", "NT_037436.4": "3L",
        "NT_033777.3": "3R", "NC_004353.4": "4", "NC_024512.1": "Y"}

DOT = "."


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = []
        for line in fh:
            if not line.strip():
                continue
            vals = line.rstrip("\n").split("\t")
            rows.append(OrderedDict(zip(header, vals)))
    return header, rows


def write_tsv(path, header, rows):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            vals = []
            for h in header:
                v = r.get(h, DOT)
                if v is None or v == "":
                    v = DOT
                if isinstance(v, (list, tuple)):
                    v = ",".join(str(x) for x in v) if v else DOT
                vals.append(str(v))
            fh.write("\t".join(vals) + "\n")
    sys.stderr.write("wrote %s (%d lines)\n" % (os.path.relpath(path, ROOT), len(rows)))


def read_fasta(path):
    seqs = OrderedDict()
    op = gzip.open if path.endswith(".gz") else open
    name = None
    buf = []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


_ATTR = re.compile(r'(\S+) "((?:[^"\\]|\\.)*)";')


def parse_attrs(s):
    d = defaultdict(list)
    for k, v in _ATTR.findall(s):
        d[k].append(v)
    return d


class Gene(object):
    def __init__(self, gene_id):
        self.gene_id = gene_id
        self.contig = self.strand = None
        self.start = self.end = None
        self.symbol = self.biotype = self.fbgn = DOT
        self.synonyms = []
        self.transcripts = OrderedDict()   # transcript_id -> Transcript


class Transcript(object):
    def __init__(self, tid, gene_id):
        self.transcript_id = tid
        self.gene_id = gene_id
        self.contig = self.strand = None
        self.exons = []      # (start, end), kept in transcript order after finish()
        self.cds = []        # (start, end, frame)
        self.protein_id = None
        self.biotype = DOT

    def finish(self):
        rev = self.strand == "-"
        self.exons.sort(key=lambda x: x[0], reverse=rev)
        self.cds.sort(key=lambda x: x[0], reverse=rev)

    def introns(self, segs):
        """Introns between consecutive segments (in transcript order), as (first_base, last_base)."""
        out = []
        for a, b in zip(segs[:-1], segs[1:]):
            if self.strand == "+":
                out.append((a[1] + 1, b[0] - 1))
            else:
                out.append((b[1] + 1, a[0] - 1))
        return out

    def cds_len(self):
        return sum(e - s + 1 for s, e, _ in self.cds)

    def cds_bases(self):
        """Genome position of every coding base, in transcript order (list of ints)."""
        out = []
        for s, e, _ in self.cds:
            if self.strand == "+":
                out.extend(range(s, e + 1))
            else:
                out.extend(range(e, s - 1, -1))
        return out


def load_gtf(path=GTF_GZ):
    genes = OrderedDict()
    tx = OrderedDict()
    prot2tx = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            feat = f[2]
            if feat not in ("gene", "transcript", "exon", "CDS"):
                continue
            a = parse_attrs(f[8])
            gid = a["gene_id"][0]
            s, e = int(f[3]), int(f[4])
            if feat == "gene":
                g = genes.get(gid)
                if g is None:
                    g = genes[gid] = Gene(gid)
                g.contig, g.strand, g.start, g.end = f[0], f[6], s, e
                g.symbol = a["gene"][0] if a["gene"] else DOT
                g.biotype = a["gene_biotype"][0] if a["gene_biotype"] else DOT
                fb = [x.split(":", 1)[1] for x in a["db_xref"] if x.startswith("FLYBASE:FBgn")]
                g.fbgn = fb[0] if fb else DOT
                g.synonyms = list(a["gene_synonym"])
                continue
            tid = a["transcript_id"][0]
            if not tid:
                continue
            g = genes.get(gid)
            if g is None:
                g = genes[gid] = Gene(gid)
            t = tx.get(tid)
            if t is None:
                t = tx[tid] = Transcript(tid, gid)
                t.contig, t.strand = f[0], f[6]
                g.transcripts[tid] = t
            if feat == "transcript":
                t.biotype = a["transcript_biotype"][0] if a["transcript_biotype"] else DOT
            elif feat == "exon":
                t.exons.append((s, e))
            elif feat == "CDS":
                t.cds.append((s, e, f[7]))
                pid = a["protein_id"][0] if a["protein_id"] else None
                if pid:
                    if t.protein_id not in (None, pid):
                        raise ValueError("two proteins in one transcript: %s" % tid)
                    t.protein_id = pid
                    prot2tx[pid] = tid
    for t in tx.values():
        t.finish()
    return genes, tx, prot2tx


def revcomp(s):
    comp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N",
            "a": "t", "c": "g", "g": "c", "t": "a", "n": "n"}
    return "".join(comp.get(c, "N") for c in reversed(s))


CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for _x in _b:
    for _y in _b:
        for _z in _b:
            CODON[_x + _y + _z] = _aa[_i]
            _i += 1


def translate(nt):
    nt = nt.upper()
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def load_genome():
    """The genome as a dict contig -> sequence (upper and lower case as in the file)."""
    return read_fasta(GENOME_GZ)


def fmt_segs(segs):
    """[(s,e),...] -> 's-e;s-e'"""
    return ";".join("%d-%d" % (s, e) for s, e in segs) if segs else DOT


def bases_to_segs(bases):
    """Sorted genome positions -> list of (start, end) runs."""
    b = sorted(bases)
    segs = []
    for x in b:
        if segs and x == segs[-1][1] + 1:
            segs[-1][1] = x
        else:
            segs.append([x, x])
    return [(s, e) for s, e in segs]
