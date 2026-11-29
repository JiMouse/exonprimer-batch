#!/usr/bin/env python3
"""
exonprimer_batch.py - ExonPrimer-style intronic PCR primer design for every
coding exon of a list of genes, with Excel and JSON (website) output.

Method (ExonPrimer, IHG Helmholtz Munich; safeguards as in EasyExonPrimer,
Wu & Munroe, Appl Bioinformatics 2006):
  * Exon structure: Ensembl REST, MANE Select transcript (falls back to the
    Ensembl canonical transcript, or a transcript you name in the gene list).
  * Each coding exon is a PCR target. Primers sit in the flanking sequence,
    at least --min-dist bp from the exon/intron boundary, within a
    --primer-region bp window beyond that.
  * PCR products are 200-500 bp by default (--product). Exons separated by
    a small intron are combined when they fit; exons too long for one
    product are split into overlapping fragments, each with its own pair.
  * Common SNPs (dbSNP 155 "Common", 1000 Genomes MAF >= 1%, UCSC) and
    repeats (RepeatMasker / Ensembl soft-masking) are masked before Primer3,
    in tiers: first no SNP and no repeat anywhere under the primers; then a
    repeat may touch the 5' part of a primer; then a SNP may sit outside the
    3'-terminal --snp-3prime bases. Every remaining SNP/repeat is reported.
  * High homology: targets in segmental duplications (UCSC genomicSuperDups)
    are flagged and their pairs compared with the duplicated copy; when every
    pair matches the copy, primers whose 3' end sits on a difference from it
    are searched for. When isPcr and the genome .2bit are given, every
    candidate pair is checked genome-wide by in-silico PCR; specific pairs
    are preferred and off-target products are reported.
  * Rescue: a target the ExonPrimer layout cannot serve is retried with a
    wider window, then with primers closer to the exon (--min-dist-floor),
    then split into two amplicons with one primer inside the exon. Always
    reported (layout column, warnings); --no-rescue turns it off.

Usage:
  python exonprimer_batch.py genes.txt -o primers.xlsx --json-dir site/data \
      [--ispcr tools/isPcr --genome-2bit tools/hg38.2bit]

genes.txt: one HGNC symbol per line; optionally a transcript ID after it
(e.g. "BRCA1  ENST00000357654") to override the MANE Select choice.
"""
from __future__ import annotations

import argparse
import bisect
import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import urlencode

import primer3
import requests

__version__ = "2.2.0"

SERVERS = {
    "GRCh38": "https://rest.ensembl.org",
    "GRCh37": "https://grch37.rest.ensembl.org",
}
UCSC_DB = {"GRCh38": "hg38", "GRCh37": "hg19"}
UCSC_API = "https://api.genome.ucsc.edu"
SNP_TRACK, RMSK_TRACK, SEGDUP_TRACK = "dbSnp155Common", "rmsk", "genomicSuperDups"
MANE_TRACK = "mane"
# Chromosomes the MANE track is fetched for, one request each.
CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
TIERS = {
    "clean": "no common SNP and no repeat under either primer",
    "repeat-5p": "a repeat overlaps the 5' part of a primer (3' end outside repeats)",
    "snp-5p": "a common SNP lies under a primer, outside its 3'-terminal bases",
}
LAYOUTS = {
    "standard": "primer 3' ends min_dist to min_dist + primer_region bp into the intron (ExonPrimer)",
    "wide": "rescue: 3' ends still at least min_dist bp into the intron, but beyond primer_region",
    "close": "rescue: a 3' end closer to the exon than min_dist (down to min_dist_floor); "
             "that splice site is read by one strand only",
    "split": "rescue: the exon cut into two overlapping amplicons, each with one primer inside the exon",
    "paralog": "a primer's 3'-terminal bases sit on a difference from the segmental-duplication copy",
}


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def tm_na(seq: str) -> float:
    """Nearest-neighbour Tm with monovalent salt only (no Mg2+, no dNTP).

    Not reported any more. It used to be a column, on the theory that it
    reconciled our Tm with a Na+-only web calculator, but it reconciles with
    none of them: they do not use our 50 nM oligo either (IDT defaults to
    250 nM, which is worth another 2 C), so the number matched no tool while
    reading lowest of the three - the one a careless reader anneals to, 5-6 C
    too cold. The two that survive each have an exact referent: the design Tm
    and tm_ucsc. This is kept because it is the cleanest probe of whether the
    salt settings really reach Primer3 - design under Na+-only conditions and
    the reported Tm must land on it (test_salt_conditions_reach_primer3).
    """
    return round(primer3.calc_tm(seq.upper(), mv_conc=50.0, dv_conc=0.0,
                                 dntp_conc=0.0, dna_conc=50.0), 1)


def tm_ucsc(seq: str) -> float:
    """The Tm UCSC in-silico PCR prints, reproduced exactly.

    hgPcr calls oligoTm(primer, 50.0, 50.0): the old Breslauer 1986 tables
    with the Schildkraut-Lifson salt term - the "formula by Rychlik, Spencer
    and Rhoads 1990" the page cites, i.e. Primer3's PRIMER_TM_FORMULA=0 /
    PRIMER_SALT_CORRECTIONS=0 - at 50 mM Na+, 50 nM oligo and NO magnesium.
    Everywhere else we use SantaLucia 1998 (primer3-py's default, and
    Primer3's since 2.0), which is the better-validated set and the one the
    design is optimised against. The two disagree by about 5-8 C on a 20-mer,
    sequence-dependently, so no constant offset converts one into the other -
    hence this column, so a UCSC cross-check does not look like a bug.

    Every concentration is passed explicitly, and the two zeros are the load-
    bearing part: changing only the method and leaving primer3-py's defaults
    (1.5 mM Mg2+, 0.6 mM dNTP) does NOT give UCSC's number, it gives UCSC's
    number plus 8.5566 C on every primer, exactly and sequence-independently
    -  16.6*log10((50 + 120*sqrt(1.5 - 0.6)) / 50)  - because the divalent
    conversion carries no sequence and Schildkraut's term is purely additive.
    Measured over 22,654 distinct primers of the current build, min = max =
    +8.557. test_ucsc_tm_matches_what_hgpcr_prints pins the real values.
    """
    return round(primer3.calc_tm(seq.upper(), mv_conc=50.0, dv_conc=0.0,
                                 dntp_conc=0.0, dna_conc=50.0,
                                 tm_method="breslauer",
                                 salt_corrections_method="schildkraut"), 1)


def ucsc_chrom(chrom: str) -> str:
    return "chrM" if chrom in ("MT", "M") else f"chr{chrom}"


class _Http:
    def __init__(self, cache_dir: str | None, delay: float, name: str):
        self.session = requests.Session()
        self.session.headers["User-Agent"] = f"exonprimer-batch/{__version__}"
        self.cache_dir = Path(cache_dir) / name if cache_dir else None
        if self.cache_dir:
            self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.delay = delay

    def post_json(self, path_or_url: str, body: dict, key: str, params=None):
        """POST with the same cache, retry and backoff as get_json."""
        url = path_or_url if path_or_url.startswith("http") else getattr(self, "base", "") + path_or_url
        return self._request("POST", url, key, params, json.dumps(body))

    def get_json(self, url: str, key: str, params=None, headers=None):
        return self._request("GET", url, key, params, None, headers)

    def _request(self, method: str, url: str, key: str, params=None, body=None, headers=None):
        cache = None
        if self.cache_dir:
            cache = self.cache_dir / (re.sub(r"[^A-Za-z0-9._-]+", "_", key)[:200] + ".json")
            if cache.exists():
                return json.loads(cache.read_text())
        for attempt in range(8):
            try:
                hdr = dict(headers or {})
                if body is not None:
                    hdr.setdefault("Content-Type", "application/json")
                    hdr.setdefault("Accept", "application/json")
                r = self.session.request(method, url, params=params, headers=hdr,
                                         data=body, timeout=600 if body else 120)
            except requests.RequestException:
                time.sleep(2 ** attempt)
                continue
            if r.status_code == 429:
                time.sleep(float(r.headers.get("Retry-After", 2 ** attempt)))
                continue
            if r.status_code in (500, 502, 503, 504):
                time.sleep(2 ** attempt)
                continue
            if r.status_code in (400, 404):
                try:
                    msg = r.json().get("error", r.text)
                except ValueError:
                    msg = r.text
                raise LookupError(msg)
            r.raise_for_status()
            data = r.json()
            if cache:
                cache.write_text(json.dumps(data))
            time.sleep(self.delay)
            return data
        raise RuntimeError(f"request failed repeatedly: {url}")


# --------------------------------------------------------------------------
# Ensembl (exon structure + soft-masked sequence)
# --------------------------------------------------------------------------
class Ensembl(_Http):
    def __init__(self, assembly: str = "GRCh38", cache_dir: str | None = None):
        super().__init__(cache_dir, 0.07, "ensembl")  # < 15 requests/s
        self.base = SERVERS[assembly]

    def _get(self, path, params=None):
        return self.get_json(self.base + path, path + "_" + urlencode(params or {}), params,
                             {"Content-Type": "application/json"})

    def gene(self, symbol):
        return self._get(f"/lookup/symbol/homo_sapiens/{symbol}", {"expand": 1, "mane": 1})

    def transcript(self, transcript_id):
        return self._get(f"/lookup/id/{transcript_id}", {"expand": 1, "mane": 1})

    def sequence(self, chrom, start, end, strand):
        return self._get(f"/sequence/region/human/{chrom}:{start}..{end}:{strand}", {"mask": "soft"})["seq"]

    def sequences(self, regions: list[str]) -> dict[str, str]:
        """Soft-masked sequence for several regions in one POST.

        Keyed by the `query` string Ensembl echoes for each result, so a
        reordered or short response can never silently misalign sequences
        with genes. At most 50 regions per request, which is Ensembl's limit.
        """
        if not regions:
            return {}
        data = self.post_json("/sequence/region/human", {"regions": regions},
                              "seqbatch_" + hashlib.sha1("|".join(regions).encode()).hexdigest(),
                              {"mask": "soft"})
        out = {}
        for item in data:
            q = item.get("query")
            if q and item.get("seq"):
                out[q] = item["seq"]
        return out


# --------------------------------------------------------------------------
# UCSC (common SNPs, RepeatMasker, segmental duplications)
# --------------------------------------------------------------------------
class UCSC(_Http):
    def __init__(self, assembly: str = "GRCh38", cache_dir: str | None = None, delay: float = 1.0):
        super().__init__(cache_dir, delay, "ucsc")
        self.db = UCSC_DB[assembly]

    def track(self, track: str, chrom: str, start: int, end: int) -> list[dict]:
        """Items of a track overlapping chrom:start-end (1-based inclusive)."""
        q = f"genome={self.db};track={track};chrom={chrom};start={start - 1};end={end};maxItemsOutput=-1"
        data = self.get_json(f"{UCSC_API}/getData/track?{q}", f"{self.db}_{track}_{chrom}_{start}_{end}")
        items = data.get(track, [])
        if isinstance(items, dict):  # some tracks return {chrom: [items]}
            items = [x for v in items.values() for x in v]
        return items

    def mane(self, chrom: str) -> list[dict]:
        """Every MANE transcript on a chromosome, in one request."""
        q = f"genome={self.db};track={MANE_TRACK};chrom={chrom};maxItemsOutput=-1"
        data = self.get_json(f"{UCSC_API}/getData/track?{q}", f"{self.db}_{MANE_TRACK}_{chrom}")
        items = data.get(MANE_TRACK, [])
        if isinstance(items, dict):
            items = [x for v in items.values() for x in v]
        return items

    def snps(self, chrom, start, end, min_maf: float) -> list[dict]:
        out = []
        for it in self.track(SNP_TRACK, chrom, start, end):
            maf = max_maf(it.get("minorAlleleFreq"))
            if maf is not None and maf < min_maf:
                continue
            s0, e0 = int(it["chromStart"]), int(it["chromEnd"])
            out.append({"rs": it.get("name", ""), "start": s0 + 1, "end": max(e0, s0 + 1),
                        "maf": None if maf is None else round(maf, 4),
                        "class": it.get("class", ""), "ref": it.get("ref", ""),
                        "alts": it.get("alts", "")})
        return out

    def repeats(self, chrom, start, end) -> list[dict]:
        return [{"start": int(it["genoStart"]) + 1, "end": int(it["genoEnd"]),
                 "name": it.get("repName", ""), "class": it.get("repClass", "")}
                for it in self.track(RMSK_TRACK, chrom, start, end)]

    def segdups(self, chrom, start, end) -> list[dict]:
        out = [{"start": int(it["chromStart"]) + 1, "end": int(it["chromEnd"]),
                "other": f'{it.get("otherChrom", "")}:{int(it.get("otherStart", 0)) + 1}-{it.get("otherEnd", "")}',
                "identity": round(100 * float(it.get("fracMatch", 0)), 1),
                # where the copy is, for the paralog comparison; "-" = inverted copy
                "other_chrom": str(it.get("otherChrom", "")),
                "other_start": int(it.get("otherStart", 0)) + 1, "other_end": int(it.get("otherEnd", 0) or 0),
                "strand": it.get("strand", "+") or "+"}
               for it in self.track(SEGDUP_TRACK, chrom, start, end)]
        return sorted(out, key=lambda d: (-d["identity"], d["other"], d["start"]))


def max_maf(v) -> float | None:
    """Highest minor-allele frequency across dbSNP frequency sources."""
    if v is None:
        return None
    if isinstance(v, (int, float)):
        vals = [float(v)]
    else:
        parts = v.split(",") if isinstance(v, str) else v
        vals = []
        for x in parts:
            try:
                vals.append(float(x))
            except (TypeError, ValueError):
                pass
    vals = [x for x in vals if 0 <= x <= 1]
    return max(vals) if vals else None


# --------------------------------------------------------------------------
# Data structures
# --------------------------------------------------------------------------
@dataclass
class Params:
    min_dist: int = 50
    primer_region: int = 150
    product_min: int = 200      # PCR product length range (bp)
    product_max: int = 500
    max_target: int = 0         # 0 = derived from product_max (see __post_init__)
    overlap: int = 50
    combine: bool = True
    target: str = "coding"
    tm_min: float = 57.0
    tm_opt: float = 60.0
    tm_max: float = 63.0
    size_min: int = 18
    size_opt: int = 20
    size_max: int = 27
    gc_min: float = 30.0
    gc_max: float = 70.0
    gc_clamp: int = 1
    max_tm_diff: float = 2.0    # |Tm(F) - Tm(R)| ceiling for a pair
    wt_tm_diff: float = 1.0     # how hard Primer3 prefers a matched pair
    # Thermodynamics. These were previously left to primer3-py's defaults,
    # which is why the reported Tm is a PCR-condition Tm: the 1.5 mM Mg2+ is
    # worth about 6 degrees on a 20-mer, so a calculator that models Na+
    # alone reads that much lower for the very same oligo.
    salt_mono: float = 50.0     # monovalent cations, mM
    salt_div: float = 1.5       # divalent cations (Mg2+), mM
    dntp: float = 0.6           # total dNTP, mM
    dna_conc: float = 50.0      # annealing oligo concentration, nM
    max_poly_x: int = 4
    num_return: int = 3
    relax: bool = True
    # safeguards
    snp_maf: float = 0.01       # SNPs at or above this MAF are avoided
    snp_3prime: int = 5         # never accept a SNP in this many 3'-terminal bases
    fallback: bool = True       # allow tiers repeat-5p / snp-5p when "clean" fails
    ispcr_max_size: int = 4000  # in-silico PCR: max product size considered
    # rescue layouts, tried only when the ExonPrimer layout finds nothing
    rescue: bool = True         # wide window, then primers closer to the exon, then exon split in two
    min_dist_floor: int = 20    # closest a primer 3' end may come to the exon in the "close" layout
    min_unique_3p: int = 12     # rescue layouts: unique (non-repeat) bases required at each 3' end
    read_margin: int = 40       # split layout: bases a Sanger read needs after a primer before it is reliable
    # segmental duplications: compare primers with the duplicated copy
    paralog: bool = True        # check pairs against the copy; search primers ending on a difference
    paralog_min_identity: float = 90.0  # only duplications at or above this identity are compared
    paralog_3prime: int = 2     # a mismatch this close to a 3' end is taken to stop the copy amplifying

    def __post_init__(self):
        # Largest target that still fits in product_max with primers at
        # min_dist plus a 20-bp margin on each side for primer placement.
        if not 0 < self.product_min <= self.product_max:
            raise ValueError("product range must be MIN <= MAX (bp)")
        if self.max_target <= 0:
            self.max_target = self.product_max - 2 * (self.min_dist + self.size_opt + 20)
        if self.max_target < 30 or self.max_target + 2 * (self.min_dist + self.size_min) > self.product_max:
            raise ValueError(f"max_target {self.max_target} bp cannot fit in a {self.product_max}-bp product "
                             f"with primers {self.min_dist} bp from the exon")
        if self.overlap >= self.max_target:
            raise ValueError("overlap must be smaller than max_target")
        if not 0 <= self.min_dist_floor <= self.min_dist:
            raise ValueError("min_dist_floor must be between 0 and min_dist")

    def primer3_global(self, relaxed: bool = False) -> dict:
        g = {
            "PRIMER_TASK": "generic", "PRIMER_PICK_LEFT_PRIMER": 1, "PRIMER_PICK_RIGHT_PRIMER": 1,
            "PRIMER_PICK_INTERNAL_OLIGO": 0,
            "PRIMER_OPT_SIZE": self.size_opt, "PRIMER_MIN_SIZE": self.size_min, "PRIMER_MAX_SIZE": self.size_max,
            "PRIMER_OPT_TM": self.tm_opt, "PRIMER_MIN_TM": self.tm_min, "PRIMER_MAX_TM": self.tm_max,
            "PRIMER_MIN_GC": self.gc_min, "PRIMER_MAX_GC": self.gc_max, "PRIMER_GC_CLAMP": self.gc_clamp,
            "PRIMER_PAIR_MAX_DIFF_TM": self.max_tm_diff, "PRIMER_MAX_POLY_X": self.max_poly_x,
            "PRIMER_MAX_NS_ACCEPTED": 0, "PRIMER_EXPLAIN_FLAG": 1,
            # Primer3's own default for this weight is 0, so without it a
            # matched pair is merely allowed, never preferred.
            "PRIMER_PAIR_WT_DIFF_TM": self.wt_tm_diff,
            "PRIMER_SALT_MONOVALENT": self.salt_mono, "PRIMER_SALT_DIVALENT": self.salt_div,
            "PRIMER_DNTP_CONC": self.dntp, "PRIMER_DNA_CONC": self.dna_conc,
        }
        if relaxed:
            g.update({
                "PRIMER_MIN_TM": self.tm_min - 3, "PRIMER_MAX_TM": self.tm_max + 3,
                "PRIMER_MIN_SIZE": max(16, self.size_min - 2), "PRIMER_MAX_SIZE": self.size_max + 3,
                "PRIMER_MIN_GC": max(15.0, self.gc_min - 10), "PRIMER_MAX_GC": min(85.0, self.gc_max + 10),
                "PRIMER_GC_CLAMP": 0, "PRIMER_PAIR_MAX_DIFF_TM": self.max_tm_diff + 1,
                "PRIMER_MAX_POLY_X": self.max_poly_x + 1,
            })
        return g


@dataclass
class Exon:
    number: int
    start: int
    end: int
    cds_start: int | None
    cds_end: int | None
    ensembl_id: str = ""

    @property
    def coding(self) -> bool:
        return self.cds_start is not None


@dataclass
class Target:
    exons: list[int]
    lo: int
    hi: int
    label: str = ""
    fragment: str = ""


@dataclass
class GeneModel:
    gene: str
    gene_id: str
    transcript_id: str
    transcript_version: str
    refseq: str
    selection: str
    chrom: str
    strand: int
    exons: list[Exon] = field(default_factory=list)
    region_start: int = 0
    region_end: int = 0
    seq: str = ""                                   # transcript-oriented, soft-masked
    snps: list[dict] = field(default_factory=list)  # genomic, from UCSC
    repeats: list[dict] = field(default_factory=list)
    segdups: list[dict] = field(default_factory=list)
    annotated: dict = field(default_factory=dict)   # which annotations were loaded
    rep: bytearray = field(default_factory=bytearray)      # local repeat mask
    snp_at: dict = field(default_factory=dict)             # local pos -> [snp]
    paralogs: dict = field(default_factory=dict)           # (t.lo, t.hi) -> [Paralog], see fetch_paralogs

    def to_local(self, g: int) -> int:
        return g - self.region_start if self.strand == 1 else self.region_end - g

    def to_genomic(self, i: int) -> int:
        return self.region_start + i if self.strand == 1 else self.region_end - i

    def local_span(self, a: int, b: int) -> tuple[int, int]:
        x, y = self.to_local(a), self.to_local(b)
        return (x, y) if x <= y else (y, x)

    def clip_span(self, a: int, b: int) -> tuple[int, int] | None:
        a, b = max(a, self.region_start), min(b, self.region_end)
        return self.local_span(a, b) if a <= b else None

    def build_masks(self):
        self.rep = bytearray(1 if c.islower() else 0 for c in self.seq)
        for r in self.repeats:
            sp = self.clip_span(r["start"], r["end"])
            if sp:
                self.rep[sp[0]:sp[1] + 1] = b"\x01" * (sp[1] - sp[0] + 1)
        self.snp_at = {}
        for s in self.snps:
            sp = self.clip_span(s["start"], s["end"])
            if sp:
                for i in range(sp[0], sp[1] + 1):
                    self.snp_at.setdefault(i, []).append(s)


# --------------------------------------------------------------------------
# Build the gene model
# --------------------------------------------------------------------------
def pick_transcript(gene: dict) -> tuple[dict, str]:
    txs = gene.get("Transcript", [])
    for t in txs:
        if not t.get("Translation"):
            continue
        for m in t.get("MANE", []) or []:
            if m.get("type") == "MANE_Select":
                return t, "MANE Select"
    for t in txs:
        if t.get("is_canonical") and t.get("Translation"):
            return t, "Ensembl canonical"
    coding = [t for t in txs if t.get("Translation")]
    if coding:
        return max(coding, key=lambda t: t["Translation"]["length"]), "longest CDS"
    raise LookupError("no protein-coding transcript")


class ManeTable:
    """MANE Select transcripts for the whole genome, from the UCSC `mane` track.

    One request per chromosome replaces one Ensembl /lookup/symbol per gene -
    24 requests instead of thousands, which is the difference between a build
    that takes hours and one that takes minutes. The track carries everything
    build_model needs: the versioned ENST, the RefSeq NM, the CDS bounds and
    the exon blocks.

    Checked against the 4,471 genes of the previous build: exons, transcript
    and CDS bounds all identical for 4,449 (99.51 %). The rest fall back to
    Ensembl, which is also where genes with no MANE transcript at all go, so
    the transcript actually used never changes silently.
    """

    def __init__(self, ucsc, log=print):
        self.by_symbol: dict[str, dict] = {}
        if ucsc is None:
            return
        for chrom in CHROMS:
            try:
                rows = ucsc.mane(f"chr{chrom}")
            except Exception as ex:
                log(f"warning: MANE track for chr{chrom} not loaded ({ex}); those genes use Ensembl")
                continue
            for r in rows:
                if r.get("maneStat") != "MANE Select":
                    continue
                sym = r.get("geneName2") or ""
                if sym:
                    self.by_symbol.setdefault(sym.upper(), r)
        log(f"MANE table: {len(self.by_symbol)} genes from {len(CHROMS)} UCSC requests")

    def model(self, symbol: str, pad: int) -> GeneModel | None:
        r = self.by_symbol.get(symbol.upper())
        if not r:
            return None
        strand = -1 if r.get("strand") == "-" else 1
        cds_lo, cds_hi = r["thickStart"] + 1, r["thickEnd"]       # 1-based inclusive
        if cds_hi < cds_lo:
            return None                                          # no CDS: let Ensembl decide
        st = r["chromStart"]
        sizes = [int(v) for v in str(r["blockSizes"]).rstrip(",").split(",") if v != ""]
        offs = [int(v) for v in str(r["chromStarts"]).rstrip(",").split(",") if v != ""]
        if not sizes or len(sizes) != len(offs):
            return None
        blocks = sorted(((st + o + 1, st + o + sz) for o, sz in zip(offs, sizes)),
                        reverse=(strand == -1))
        exons = []
        for i, (lo, hi) in enumerate(blocks, 1):
            cs, ce = max(lo, cds_lo), min(hi, cds_hi)
            exons.append(Exon(i, lo, hi, cs if cs <= ce else None, ce if cs <= ce else None))
        if not any(e.coding for e in exons):
            return None
        m = GeneModel(gene=symbol, gene_id=str(r.get("geneName", "")), transcript_id=str(r["name"]).split(".")[0],
                      transcript_version=str(r["name"]), refseq=str(r.get("ncbiId", "")),
                      selection="MANE Select", chrom=str(r["chrom"]).replace("chr", ""),
                      strand=strand, exons=exons)
        m.region_start = max(1, min(e.start for e in exons) - pad)
        m.region_end = max(e.end for e in exons) + pad
        return m


def fetch_sequences(ens, models: list[GeneModel], batch: int = 50, log=print):
    """Soft-masked sequence for many models in POST batches.

    Ensembl's per-request overhead dominates a GET per gene (14 s measured,
    independent of payload size), while POST /sequence/region takes 50 regions
    at once for 0.88 s per gene - the same server, the same mask=soft, and the
    sequences are byte-identical to the individual GETs. Results are matched
    by the `query` field they echo back, never by position.

    A model whose sequence does not come back keeps seq == "" and is reported
    by the caller, so a short read can never be mistaken for a short gene.
    """
    todo = [m for m in models if not m.seq]
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        regions = [f"{m.chrom}:{m.region_start}..{m.region_end}:{m.strand}" for m in chunk]
        try:
            got = ens.sequences(regions)
        except Exception as ex:
            log(f"warning: batch sequence fetch failed ({ex}); falling back to one request per gene")
            got = {}
            for m, q in zip(chunk, regions):
                try:
                    got[q] = ens.sequence(m.chrom, m.region_start, m.region_end, m.strand)
                except Exception as ex2:
                    log(f"    warning: {m.gene} sequence not loaded ({ex2})")
        for m, q in zip(chunk, regions):
            seq = got.get(q)
            if not seq:
                continue
            m.seq = seq
            if len(m.seq) != m.region_end - m.region_start + 1:
                m.region_end = m.region_start + len(m.seq) - 1
        log(f"  sequences {min(i + batch, len(todo))}/{len(todo)}")


def build_model(ens, symbol: str, transcript_id: str | None, pad: int,
                with_seq: bool = True) -> GeneModel:
    """Exon structure from Ensembl. With with_seq=False the sequence is left
    for fetch_sequences() to collect in batches."""
    gene = ens.gene(symbol)
    if transcript_id:
        tx = ens.transcript(transcript_id.split(".")[0])
        selection = "user"
        if not tx.get("Translation"):
            raise LookupError(f"{transcript_id} is not protein-coding")
    else:
        tx, selection = pick_transcript(gene)
    refseq = next((m.get("refseq_match", "") for m in tx.get("MANE", []) or []
                   if m.get("type") == "MANE_Select"), "")
    strand = tx["strand"]
    tl = tx["Translation"]
    exons = []
    for i, e in enumerate(sorted(tx["Exon"], key=lambda e: e["start"], reverse=(strand == -1)), 1):
        cs, ce = max(e["start"], tl["start"]), min(e["end"], tl["end"])
        exons.append(Exon(i, e["start"], e["end"], cs if cs <= ce else None, ce if cs <= ce else None, e.get("id", "")))
    m = GeneModel(gene=gene.get("display_name", symbol), gene_id=gene["id"], transcript_id=tx["id"],
                  transcript_version=f'{tx["id"]}.{tx.get("version", "")}'.rstrip("."), refseq=refseq,
                  selection=selection, chrom=str(tx["seq_region_name"]), strand=strand, exons=exons)
    m.region_start = max(1, min(e.start for e in exons) - pad)
    m.region_end = max(e.end for e in exons) + pad
    if with_seq:
        m.seq = ens.sequence(m.chrom, m.region_start, m.region_end, strand)
        if len(m.seq) != m.region_end - m.region_start + 1:
            m.region_end = m.region_start + len(m.seq) - 1
    return m


def annotate(m: GeneModel, ucsc, p: Params, log=print):
    """Load common SNPs, repeats and segmental duplications for the gene region."""
    chrom = ucsc_chrom(m.chrom)
    for kind, fn in (("snps", lambda: ucsc.snps(chrom, m.region_start, m.region_end, p.snp_maf)),
                     ("repeats", lambda: ucsc.repeats(chrom, m.region_start, m.region_end)),
                     ("segdups", lambda: ucsc.segdups(chrom, m.region_start, m.region_end))):
        if ucsc is None:
            m.annotated[kind] = False
            continue
        try:
            setattr(m, kind, fn())
            m.annotated[kind] = True
        except Exception as ex:
            m.annotated[kind] = False
            log(f"    warning: {m.gene} {kind} not loaded from UCSC ({ex})")
    m.build_masks()


# --------------------------------------------------------------------------
# Targets
# --------------------------------------------------------------------------
def make_targets(m: GeneModel, p: Params) -> list[Target]:
    base = []
    for e in m.exons:
        if e.coding:
            a, b = (e.cds_start, e.cds_end) if p.target == "coding" else (e.start, e.end)
            base.append(Target([e.number], *m.local_span(a, b)))
    merged: list[Target] = []
    for t in base:
        if p.combine and merged and (t.hi - merged[-1].lo + 1) <= p.max_target:
            merged[-1] = Target(merged[-1].exons + t.exons, merged[-1].lo, t.hi)
        else:
            merged.append(t)
    out = []
    for t in merged:
        label = str(t.exons[0]) if len(t.exons) == 1 else f"{t.exons[0]}-{t.exons[-1]}"
        length = t.hi - t.lo + 1
        if length <= p.max_target:
            out.append(Target(t.exons, t.lo, t.hi, label))
            continue
        n = math.ceil((length - p.overlap) / (p.max_target - p.overlap))
        frag = math.ceil((length + (n - 1) * p.overlap) / n)
        for k in range(n):
            lo = t.lo + k * (frag - p.overlap)
            hi = min(t.hi, lo + frag - 1) if k < n - 1 else t.hi
            letter = chr(ord("a") + k) if k < 26 else f"_{k + 1}"
            out.append(Target(t.exons, lo, hi, f"{label}{letter}", f"{k + 1}/{n}"))
    return out


# --------------------------------------------------------------------------
# Primer design for one target (tiered masking)
# --------------------------------------------------------------------------
def masked_template(m: GeneModel, w0: int, w1: int, tier: str) -> str:
    """Template for Primer3. 'N' = forbidden under a primer; lowercase =
    repeat (Primer3 rejects primers whose 3' end is lowercase)."""
    out = []
    for i in range(w0, w1 + 1):
        c = m.seq[i].upper()
        rep, snp = m.rep[i], i in m.snp_at
        if snp and tier in ("clean", "repeat-5p"):
            c = "N"
        elif rep:
            c = "N" if tier == "clean" else c.lower()
        out.append(c)
    return "".join(out)


def design_target(m: GeneModel, t: Target, p: Params) -> dict:
    """ExonPrimer layout first, exactly as before; the rescue layouts (wide
    window, then primers closer to the exon) only when it finds nothing.
    Splitting the exon in two is the last rescue and lives in design_gene,
    because it turns one target into two amplicons."""
    w0 = max(0, t.lo - p.min_dist - p.primer_region)
    w1 = min(len(m.seq) - 1, t.hi + p.min_dist + p.primer_region)
    left_len = (t.lo - p.min_dist) - w0
    right_start = (t.hi + p.min_dist + 1) - w0
    right_len = (w1 + 1) - (t.hi + p.min_dist + 1)
    result = {"pairs": [], "relaxed": False, "tier": "", "explain": "", "layout": "standard"}
    if left_len < p.size_min or right_len < p.size_min:
        result["explain"] = "not enough flanking sequence"
        return result
    ok = [[0, left_len, right_start, right_len]]
    min_prod = max(p.product_min, (t.hi - t.lo + 1) + 2 * p.min_dist)
    max_prod = min(p.product_max, w1 - w0 + 1)
    if min_prod > max_prod:
        result["explain"] = f"target too long for a {p.product_max}-bp product"
        return result
    n_cand = max(6, 2 * p.num_return)  # extra candidates for the specificity check
    tiers = list(TIERS) if p.fallback else ["clean"]
    for relaxed in ([False, True] if p.relax else [False]):
        for tier in tiers:
            g = p.primer3_global(relaxed)
            g["PRIMER_PRODUCT_SIZE_RANGE"] = [[min_prod, max_prod]]
            g["PRIMER_LOWERCASE_MASKING"] = 1
            g["PRIMER_NUM_RETURN"] = n_cand * (4 if tier == "snp-5p" else 1)
            res = primer3.design_primers(
                {"SEQUENCE_ID": f"{m.gene}_E{t.label}",
                 "SEQUENCE_TEMPLATE": masked_template(m, w0, w1, tier),
                 "SEQUENCE_PRIMER_PAIR_OK_REGION_LIST": ok}, g)
            pairs = [pair_record(m, t, res, i, w0) for i in range(res.get("PRIMER_PAIR_NUM_RETURNED", 0))]
            if tier == "snp-5p":  # no SNP in the 3'-terminal bases
                pairs = [b for b in pairs
                         if all(s["pos3"] > p.snp_3prime for s in b["f_snps"] + b["r_snps"])]
            if pairs:
                pairs = pairs[:n_cand]
                for k, b in enumerate(pairs, 1):
                    b["rank"] = k
                    b["layout"] = "standard"
                result.update(pairs=pairs, relaxed=relaxed, tier=tier)
                return result
            if tier == "clean" and not relaxed:
                result["explain"] = "; ".join(
                    f"{k.split('_')[1].lower()}: {res.get(k, '')}"
                    for k in ("PRIMER_LEFT_EXPLAIN", "PRIMER_RIGHT_EXPLAIN", "PRIMER_PAIR_EXPLAIN"))
    if not p.rescue:
        return result
    # rescue 1: same distance rule, window as wide as the product range allows
    # rescue 2: the 3' ends closer to the exon, 5 bp at a time, down to the floor
    steps = [("wide", p.min_dist)] + [("close", d) for d in range(p.min_dist - 5, p.min_dist_floor - 1, -5)]
    if steps[-1][1] != p.min_dist_floor and p.min_dist_floor < p.min_dist:
        steps.append(("close", p.min_dist_floor))
    for layout, d in steps:
        found = search_pairs(m, t, p, left=("flank", d), right=("flank", d))
        if found:
            pairs, relaxed, tier = found
            for b in pairs:
                b["layout"] = layout
            result.update(pairs=pairs, relaxed=relaxed, tier=tier, layout=layout)
            return result
    return result


# --------------------------------------------------------------------------
# Rescue layouts and paralog-specific primers
# --------------------------------------------------------------------------
def unique_3p(m: GeneModel, lo: int, hi: int, three_prime_hi: bool) -> int:
    """Non-repeat bases at the 3' end of a primer occupying local [lo, hi]."""
    n = 0
    for i in (range(hi, lo - 1, -1) if three_prime_hi else range(lo, hi + 1)):
        if m.rep[i]:
            break
        n += 1
    return n


def search_pairs(m: GeneModel, t: Target, p: Params, left: tuple, right: tuple,
                 force_left: int | None = None, force_right: int | None = None,
                 product_min: int | None = None, n_cand: int | None = None):
    """Primer3 with a free layout, over the masking tiers and relaxed settings.

    left / right say where each primer may sit, in local coordinates:
      ("flank", d)       3' end at least d bp outside the target, as far out as
                         the product range allows;
      ("span", a, b)     the whole primer inside local [a, b] (an inner primer
                         of a split exon).
    Every primer keeps at least min_unique_3p non-repeat bases at its 3' end.
    Returns (pairs, relaxed, tier) for the first combination that works, or None.
    """
    reach = p.product_max
    w0 = max(0, t.lo - reach)
    w1 = min(len(m.seq) - 1, t.hi + reach)
    if left[0] == "flank":
        l_lo, l_hi = w0, t.lo - left[1] - 1
    else:
        l_lo, l_hi = max(w0, left[1]), min(w1, left[2])
    if right[0] == "flank":
        r_lo, r_hi = t.hi + right[1] + 1, w1
    else:
        r_lo, r_hi = max(w0, right[1]), min(w1, right[2])
    if l_hi - l_lo + 1 < p.size_min or r_hi - r_lo + 1 < p.size_min:
        return None
    ok = [[l_lo - w0, l_hi - l_lo + 1, r_lo - w0, r_hi - r_lo + 1]]
    min_prod = product_min or p.product_min
    if min_prod > p.product_max:
        return None
    n_cand = n_cand or max(6, 2 * p.num_return)
    tiers = list(TIERS) if p.fallback else ["clean"]
    for relaxed in ([False, True] if p.relax else [False]):
        for tier in tiers:
            g = p.primer3_global(relaxed)
            g["PRIMER_PRODUCT_SIZE_RANGE"] = [[min_prod, p.product_max]]
            g["PRIMER_LOWERCASE_MASKING"] = 1
            g["PRIMER_NUM_RETURN"] = 5 * n_cand
            args = {"SEQUENCE_ID": f"{m.gene}_E{t.label}",
                    "SEQUENCE_TEMPLATE": masked_template(m, w0, w1, tier),
                    "SEQUENCE_PRIMER_PAIR_OK_REGION_LIST": ok}
            if force_left is not None:
                args["SEQUENCE_FORCE_LEFT_END"] = force_left - w0
            if force_right is not None:
                args["SEQUENCE_FORCE_RIGHT_END"] = force_right - w0
            res = primer3.design_primers(args, g)
            pairs = []
            for i in range(res.get("PRIMER_PAIR_NUM_RETURNED", 0)):
                ls, llen = res[f"PRIMER_LEFT_{i}"]
                rs, rlen = res[f"PRIMER_RIGHT_{i}"]
                f_lo, r_hi_ = w0 + ls, w0 + rs
                if min(unique_3p(m, f_lo, f_lo + llen - 1, True),
                       unique_3p(m, r_hi_ - rlen + 1, r_hi_, False)) < p.min_unique_3p:
                    continue
                b = pair_record(m, t, res, i, w0)
                if tier == "snp-5p" and any(s["pos3"] <= p.snp_3prime for s in b["f_snps"] + b["r_snps"]):
                    continue
                pairs.append(b)
                if len(pairs) == n_cand:
                    break
            if pairs:
                for k, b in enumerate(pairs, 1):
                    b["rank"] = k
                return pairs, relaxed, tier
    return None


def design_split(m: GeneModel, t: Target, p: Params) -> list[dict] | None:
    """Last rescue: two overlapping amplicons. Fragment 1 runs from an intronic
    primer (at least min_dist out) to a primer inside the exon, fragment 2 from
    a primer inside the exon to the other intron. Each inner primer, and the
    read_margin bases a Sanger read needs after it, lies in the other fragment.
    Returns [result1, result2] (design_target-shaped) or None."""
    length = t.hi - t.lo + 1
    if length < 2 * p.read_margin + p.size_min:
        return None
    n = 4 * max(6, 2 * p.num_return)
    first = search_pairs(m, t, p, left=("flank", p.min_dist), right=("span", t.lo + p.read_margin, t.hi), n_cand=n)
    second = search_pairs(m, t, p, left=("span", t.lo, t.hi - p.read_margin), right=("flank", p.min_dist), n_cand=n)
    if not first or not second:
        return None
    best = None
    for a in first[0]:
        a_lo, a_hi = local_amplicon(m, a)
        r_lo = a_hi - a["r_len"] + 1                       # 3' end of fragment 1's inner primer
        for b in second[0]:
            b_lo, _ = local_amplicon(m, b)
            f_hi = b_lo + b["f_len"] - 1                   # 3' end of fragment 2's inner primer
            if r_lo - f_hi < p.read_margin:
                continue
            score = a["penalty"] + b["penalty"]
            if best is None or score < best[0]:
                best = (score, a, b, r_lo, f_hi)
    if best is None:
        return None
    _, a, b, r_lo, f_hi = best
    out = []
    for frag, (pr, lo, hi, found) in enumerate(((a, t.lo, r_lo - 1, first), (b, f_hi + 1, t.hi, second)), 1):
        pr = dict(pr, rank=1, layout="split")
        out.append({"pairs": [pr], "relaxed": found[1], "tier": found[2], "explain": "", "layout": "split",
                    "lo": lo, "hi": hi})
    return out


def local_amplicon(m: GeneModel, b: dict) -> tuple[int, int]:
    """Local [lo, hi] of a pair's product (F 5' end to R 5' end)."""
    x, y = m.to_local(b["start"]), m.to_local(b["end"])
    return (x, y) if x <= y else (y, x)


class Paralog:
    """The duplicated copy of a target's neighbourhood, aligned to it.

    seq is the copy in the same orientation as the gene model, so position i
    of the gene window lines up with seq[i + diagonal]. The diagonal comes from
    exact 16-mers unique in both sequences, taken from the dominant diagonal so
    a stray match in a shared Alu cannot drag the alignment; between two seeds
    the nearer one is used, which follows small indels."""
    K = 16

    def __init__(self, m: GeneModel, locus: str, identity: float, seq: str, w_lo: int):
        self.locus, self.identity, self.seq = locus, identity, seq.upper()
        self.w_lo = w_lo
        self.seeds: list[tuple[int, int]] = []

    def align(self, m: GeneModel, a: int, b: int):
        g = m.seq[a:b + 1].upper()
        k = self.K

        def index(s):
            seen: dict[str, int] = {}
            for i in range(len(s) - k + 1):
                w = s[i:i + k]
                seen[w] = -1 if w in seen else i
            return seen

        gi, pi = index(g), index(self.seq)
        seeds = [(a + i, j - (a + i)) for w, i in gi.items() if i >= 0 and pi.get(w, -1) >= 0 for j in [pi[w]]]
        if len(seeds) < 3:
            self.seeds = []
            return self
        diags = sorted(d for _, d in seeds)
        main = diags[len(diags) // 2]
        self.seeds = sorted((i, d) for i, d in seeds if abs(d - main) <= 60)
        self._pos = [i for i, _ in self.seeds]
        return self

    @property
    def ok(self) -> bool:
        return len(self.seeds) >= 3

    def diag(self, i: int) -> int | None:
        k = bisect.bisect_left(self._pos, i)
        cand = [self.seeds[j] for j in (k - 1, k) if 0 <= j < len(self.seeds)]
        if not cand:
            return None
        pos, d = min(cand, key=lambda s: abs(s[0] - i))
        return d if abs(pos - i) <= 300 else None

    def base(self, i: int) -> str | None:
        d = self.diag(i)
        if d is None or not 0 <= i + d < len(self.seq):
            return None
        return self.seq[i + d]

    def mismatches(self, m: GeneModel, lo: int, hi: int, three_prime_hi: bool) -> list[int] | None:
        """Positions (1 = 3'-terminal base) where a primer on local [lo, hi]
        differs from the copy; None if the copy does not cover it."""
        d = self.diag(hi if three_prime_hi else lo)
        if d is None or lo + d < 0 or hi + d >= len(self.seq):
            return None
        out = []
        for i in range(lo, hi + 1):
            if m.seq[i].upper() != self.seq[i + d]:
                out.append(hi - i + 1 if three_prime_hi else i - lo + 1)
        return sorted(out)

    def differences(self, m: GeneModel, a: int, b: int, flank: int = 6) -> set[int]:
        """Single-base differences on local [a, b] with `flank` identical bases
        on each side at the same diagonal (so indel edges are not counted)."""
        out = set()
        for i in range(a, b + 1):
            d = self.diag(i)
            if d is None or i - flank + d < 0 or i + flank + d >= len(self.seq) or i - flank < 0 or i + flank >= len(m.seq):
                continue
            if m.seq[i].upper() == self.seq[i + d]:
                continue
            g = m.seq[i - flank:i + flank + 1].upper()
            c = self.seq[i - flank + d:i + flank + 1 + d]
            if g[:flank] == c[:flank] and g[flank + 1:] == c[flank + 1:]:
                out.add(i)
        return out


def paralog_window(m: GeneModel, t: Target, sd: dict, p: Params):
    """Ensembl region of the copy matching the target's neighbourhood, or None.
    Returns (region query string, local window lo, hi)."""
    chrom = sd.get("other_chrom", "").replace("chr", "")
    if chrom not in CHROMS or not sd.get("other_end"):
        return None
    reach = p.product_max + 50
    a, b = max(0, t.lo - reach), min(len(m.seq) - 1, t.hi + reach)
    g_mid = m.to_genomic((t.lo + t.hi) // 2)
    off = g_mid - sd["start"]
    inverted = sd.get("strand", "+") == "-"
    o_mid = sd["other_end"] - off if inverted else sd["other_start"] + off
    half = (b - a) // 2 + 2500                      # room for indels along the duplication
    lo, hi = max(1, o_mid - half), o_mid + half
    strand = -m.strand if inverted else m.strand
    return f"{chrom}:{lo}..{hi}:{strand}", a, b


def paralog_targets(m: GeneModel, p: Params):
    """(target, segdup, region, window lo, window hi) for every comparison worth making."""
    out = []
    for t in make_targets(m, p):
        g1, g2 = sorted((m.to_genomic(t.lo), m.to_genomic(t.hi)))
        sds = [s for s in m.segdups if s["start"] <= g2 and s["end"] >= g1
               and s["identity"] >= p.paralog_min_identity]
        for sd in sds[:3]:
            w = paralog_window(m, t, sd, p)
            if w:
                out.append((t, sd) + w)
    return out


def fetch_paralogs(ens, m: GeneModel, p: Params, batch: int = 50, log=print):
    """Load the duplicated copies the gene's targets overlap (one POST per 50).
    A copy that cannot be fetched or aligned is simply not compared; the
    segmental-duplication warning still stands."""
    m.paralogs = {}
    if not p.paralog or ens is None or not m.segdups:
        return
    todo = paralog_targets(m, p)
    regions = sorted({q for _, _, q, _, _ in todo})
    got = {}
    for i in range(0, len(regions), batch):
        chunk = regions[i:i + batch]
        try:
            got.update(ens.sequences(chunk))
        except Exception as ex:
            log(f"    warning: {m.gene} paralog sequence not loaded ({ex})")
    for t, sd, q, a, b in todo:
        if not got.get(q):
            continue
        pa = Paralog(m, sd["other"], sd["identity"], got[q], a).align(m, a, b)
        if pa.ok:
            m.paralogs.setdefault((t.lo, t.hi), []).append(pa)


def paralog_check(m: GeneModel, b: dict, paras: list, p: Params) -> dict:
    """Does the pair also match the copy? A mismatch within paralog_3prime
    bases of either 3' end counts as stopping the copy from amplifying."""
    a_lo, a_hi = local_amplicon(m, b)
    f = (a_lo, a_lo + b["f_len"] - 1)
    r = (a_hi - b["r_len"] + 1, a_hi)
    copies, specific = [], True
    for pa in paras:
        fm, rm = pa.mismatches(m, *f, True), pa.mismatches(m, *r, False)
        stops = any(x <= p.paralog_3prime for x in (fm or []) + (rm or [])) or fm is None or rm is None
        specific = specific and stops
        copies.append({"locus": pa.locus, "identity": pa.identity, "f_mm3": fm, "r_mm3": rm, "specific": stops})
    return {"checked": True, "specific": specific, "copies": copies}


def design_paralog_specific(m: GeneModel, t: Target, p: Params, paras: list) -> list[dict]:
    """Pairs with one primer whose 3' end sits on a base that differs in every
    duplicated copy. The partner keeps min_dist if it can, else comes down to
    min_dist_floor. Nearest differences are tried first."""
    reach = p.product_max
    a, b = max(0, t.lo - reach), min(len(m.seq) - 1, t.hi + reach)
    diff = None
    for pa in paras:
        d = pa.differences(m, a, b)
        diff = d if diff is None else diff & d
    diff = {i for i in (diff or ()) if not m.rep[i] and i not in m.snp_at}
    left = sorted((i for i in diff if i <= t.lo - p.min_dist_floor - 1), reverse=True)[:6]
    right = sorted(i for i in diff if i >= t.hi + p.min_dist_floor + 1)[:6]
    found = []
    for side, cands in (("F", left), ("R", right)):
        for i in cands:
            for d in dict.fromkeys((p.min_dist, p.min_dist_floor)):
                if side == "F":
                    r = search_pairs(m, t, p, left=("flank", t.lo - i - 1), right=("flank", d), force_left=i, n_cand=2)
                else:
                    r = search_pairs(m, t, p, left=("flank", d), right=("flank", i - t.hi - 1), force_right=i, n_cand=2)
                if r:
                    for x in r[0]:
                        x.update(layout="paralog", _relaxed=r[1], _tier=r[2])
                        found.append(x)
                    break
    found = [x for x in found if paralog_check(m, x, paras, p)["specific"]]
    # a pair keeping min_dist on both sides first, then the least penalised
    found.sort(key=lambda x: (min(x["f_dist"], x["r_dist"]) < p.min_dist, x["penalty"]))
    seen, out = set(), []
    for x in found:
        key = (x["f_seq"], x["r_seq"])
        if key not in seen:
            seen.add(key)
            out.append(x)
    return out[:max(6, 2 * p.num_return)]


def primer_features(m: GeneModel, lo: int, hi: int, three_prime_hi: bool) -> tuple[list, int, list]:
    """SNPs (with distance from the 3' end, 1 = terminal base), repeat-masked
    bases and repeat names under a primer occupying local [lo, hi]."""
    snps, seen = [], set()
    for i in range(lo, hi + 1):
        for s in m.snp_at.get(i, []):
            if s["rs"] in seen:
                continue
            seen.add(s["rs"])
            snps.append({"rs": s["rs"], "maf": s["maf"], "pos3": (hi - i + 1) if three_prime_hi else (i - lo + 1)})
    rep_bases = sum(m.rep[lo:hi + 1])
    names = []
    if rep_bases:
        g1, g2 = sorted((m.to_genomic(lo), m.to_genomic(hi)))
        names = sorted({f'{r["name"]} ({r["class"]})' for r in m.repeats if r["start"] <= g2 and r["end"] >= g1})
    return sorted(snps, key=lambda s: s["pos3"]), rep_bases, names


def pair_record(m: GeneModel, t: Target, res: dict, i: int, w0: int) -> dict:
    ls, llen = res[f"PRIMER_LEFT_{i}"]
    rs, rlen = res[f"PRIMER_RIGHT_{i}"]  # rs = 3'-most base of the right primer
    a_lo, a_hi = w0 + ls, w0 + rs
    g1, g2 = sorted((m.to_genomic(a_lo), m.to_genomic(a_hi)))
    exon_mask = bytearray(a_hi - a_lo + 1)
    for e in m.exons:
        lo, hi = m.local_span(e.start, e.end)
        for j in range(max(lo, a_lo), min(hi, a_hi) + 1):
            exon_mask[j - a_lo] = 1
    amp = "".join(c.upper() if exon_mask[j] else c.lower() for j, c in enumerate(m.seq[a_lo:a_hi + 1]))
    f_lo, f_hi = a_lo, a_lo + llen - 1
    r_lo, r_hi = a_hi - rlen + 1, a_hi
    f_snps, f_rep, f_rnames = primer_features(m, f_lo, f_hi, True)
    r_snps, r_rep, r_rnames = primer_features(m, r_lo, r_hi, False)
    return {
        "rank": i + 1,
        "f_seq": m.seq[f_lo:f_hi + 1].upper(),
        "r_seq": rc(m.seq[r_lo:r_hi + 1]).upper(),
        # Two Tm, each with an exact referent: this one is what the design was
        # selected on, under the conditions in the tube ...
        "f_tm": round(res[f"PRIMER_LEFT_{i}_TM"], 1), "r_tm": round(res[f"PRIMER_RIGHT_{i}_TM"], 1),
        # ... and this one is what UCSC in-silico PCR prints (see tm_ucsc).
        "f_tm_ucsc": tm_ucsc(m.seq[f_lo:f_hi + 1]), "r_tm_ucsc": tm_ucsc(rc(m.seq[r_lo:r_hi + 1])),
        "d_tm": round(abs(round(res[f"PRIMER_LEFT_{i}_TM"], 1) - round(res[f"PRIMER_RIGHT_{i}_TM"], 1)), 1),
        "f_gc": round(res[f"PRIMER_LEFT_{i}_GC_PERCENT"], 1), "r_gc": round(res[f"PRIMER_RIGHT_{i}_GC_PERCENT"], 1),
        "f_len": llen, "r_len": rlen,
        "product": res[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"],
        "penalty": round(res[f"PRIMER_PAIR_{i}_PENALTY"], 2),
        "f_dist": t.lo - f_hi - 1,
        "r_dist": r_lo - t.hi - 1,
        "chrom": m.chrom, "start": g1, "end": g2,
        "amplicon": amp,
        "f_snps": f_snps, "r_snps": r_snps,
        "f_repeat": f_rep, "r_repeat": r_rep, "repeat_names": sorted(set(f_rnames + r_rnames)),
        "ispcr": {"checked": False},
    }


# --------------------------------------------------------------------------
# Whole-gene driver
# --------------------------------------------------------------------------
def design_gene(m: GeneModel, p: Params, assembly: str) -> dict:
    amplicons, failures = [], []

    def record(t, r, label, fragment, lo, hi):
        tg1, tg2 = sorted((m.to_genomic(lo), m.to_genomic(hi)))
        sd = [s for s in m.segdups if s["start"] <= tg2 and s["end"] >= tg1]
        rec = {"label": label, "exons": t.exons, "fragment": fragment,
               "target_start": tg1, "target_end": tg2, "target_len": hi - lo + 1,
               "relaxed": r["relaxed"], "tier": r["tier"], "layout": r.get("layout", "standard"),
               "candidates": r["pairs"],
               "segdups": sorted({(s["other"], s["identity"]) for s in sd}, key=lambda x: -x[1])}
        rec["segdups"] = [{"other": o, "identity": i} for o, i in rec["segdups"]]
        return rec

    for t in make_targets(m, p):
        r = design_target(m, t, p)
        paras = m.paralogs.get((t.lo, t.hi)) if p.paralog else None
        if paras:
            for b in r["pairs"]:
                b["paralog"] = paralog_check(m, b, paras, p)
            if not any(b["paralog"]["specific"] for b in r["pairs"]):
                extra = design_paralog_specific(m, t, p, paras)
                if extra:
                    for b in extra:
                        b["paralog"] = paralog_check(m, b, paras, p)
                    best = extra[0]
                    r = dict(r, relaxed=best["_relaxed"], tier=best["_tier"], layout="paralog")
                    r["pairs"] = extra + r["pairs"]
                    for k, b in enumerate(r["pairs"], 1):
                        b["rank"] = k
                        b.pop("_relaxed", None)
                        b.pop("_tier", None)
        if not r["pairs"] and p.rescue and not t.fragment:
            split = design_split(m, t, p)
            if split:
                for k, part in enumerate(split, 1):
                    if paras:
                        for b in part["pairs"]:
                            b["paralog"] = paralog_check(m, b, paras, p)
                    amplicons.append(record(t, part, f"{t.label}{'ab'[k - 1]}", f"{k}/2",
                                            part["lo"], part["hi"]))
                continue
        rec = record(t, r, t.label, t.fragment, t.lo, t.hi)
        if r["pairs"]:
            amplicons.append(rec)
        else:
            rec["reason"] = r["explain"]
            failures.append(rec)
    g = {"gene": m.gene, "gene_id": m.gene_id, "transcript": m.transcript_version, "refseq": m.refseq,
         "selection": m.selection, "assembly": assembly, "chrom": m.chrom, "strand": m.strand,
         "exon_count": len(m.exons), "annotated": m.annotated,
         "exons": [{"n": e.number, "id": e.ensembl_id, "start": e.start, "end": e.end,
                    "cds_start": e.cds_start, "cds_end": e.cds_end, "coding": e.coding,
                    "len": e.end - e.start + 1} for e in m.exons],
         "amplicons": amplicons, "failures": failures}
    finalize_gene(g, p)
    return g


def finalize_gene(g: dict, p: Params):
    """Rank pairs (specific first), keep num_return, write status/warnings."""
    for a in g["amplicons"]:
        # specific first: no off-target in-silico PCR product, then (in a
        # segmental duplication) a pair that does not also match the copy
        cands = sorted(a["candidates"], key=lambda b: (bool(b["ispcr"].get("off_target")),
                                                        not b.get("paralog", {"specific": True})["specific"],
                                                        b["rank"]))
        a["pairs"] = [dict(b, rank=k) for k, b in enumerate(cands[:p.num_return], 1)]
        a["layout"] = a["pairs"][0].get("layout", a.get("layout", "standard"))
        a["warnings"] = amplicon_warnings(g, a, p)
        a["status"] = "OK" if not a["warnings"] else "CHECK"


def amplicon_warnings(g: dict, a: dict, p: Params | None = None) -> list[str]:
    b, w = a["pairs"][0], []
    min_dist = p.min_dist if p else Params.min_dist
    layout = b.get("layout", "standard")
    if layout == "split":
        w.append(f"Exon split in two amplicons (rescue, fragment {a['fragment']}): one primer sits inside the "
                 "exon; the other fragment reads the sequence under it")
    close = [f"{side} 3' end {dist} bp" for side, dist in (("F", b["f_dist"]), ("R", b["r_dist"]))
             if 0 <= dist < min_dist]
    if close:
        w.append(f"Primer closer to the exon than {min_dist} bp ({', '.join(close)}): "
                 "that splice site is read by one strand only")
    par = b.get("paralog")
    if par and par.get("checked"):
        for c in par["copies"]:
            if not c["specific"]:
                w.append(f"Primers match the duplicated copy {c['locus']} at their 3' ends: "
                         "it is likely co-amplified")
            else:
                ends = [f"{side} primer {mm[0]} nt from its 3' end" for side, mm in (("F", c["f_mm3"]), ("R", c["r_mm3"]))
                        if mm and mm[0] <= (p.paralog_3prime if p else Params.paralog_3prime)]
                if ends:
                    w.append(f"Specific to this copy, not {c['locus']}: mismatch with the copy at the "
                             + " and ".join(ends) + " - double peaks at the known differences mean co-amplification")
    for side in ("f", "r"):
        for s in b[f"{side}_snps"]:
            maf = f'MAF {s["maf"]:.2f}' if s["maf"] is not None else "common"
            w.append(f'{side.upper()} primer: SNP {s["rs"]} ({maf}) {s["pos3"]} nt from 3\' end')
        if b[f"{side}_repeat"]:
            w.append(f'{side.upper()} primer: {b[f"{side}_repeat"]} nt in repeat (5\' part)')
    if b["repeat_names"]:
        w.append("Repeats under primers: " + ", ".join(b["repeat_names"]))
    for s in a["segdups"][:3]:
        w.append(f'Target in segmental duplication: {s["identity"]}% identity with {s["other"]}')
    ip = b["ispcr"]
    if ip.get("checked"):
        if ip.get("off_target"):
            w.append(f'In-silico PCR: {len(ip["off_target"])} off-target product(s): ' + "; ".join(ip["off_target"][:3]))
        if not ip.get("on_target"):
            w.append("In-silico PCR: expected product not found")
    if a["relaxed"]:
        w.append("Relaxed Primer3 settings")
    for kind in ("snps", "repeats", "segdups"):
        if not g["annotated"].get(kind):
            w.append(f"{kind} not checked (UCSC annotation unavailable)")
    return w


# --------------------------------------------------------------------------
# Genome-wide specificity: UCSC isPcr
# --------------------------------------------------------------------------
def run_ispcr(results: list[dict], ispcr: str, genome: str, p: Params, log=print) -> bool:
    queries, where = [], {}
    for gi, g in enumerate(results):
        for ai, a in enumerate(g["amplicons"]):
            for pi, b in enumerate(a["candidates"]):
                pid = f"q{gi}_{ai}_{pi}"
                queries.append(f"{pid}\t{b['f_seq']}\t{b['r_seq']}")
                where[pid] = b
    if not queries:
        return True
    with tempfile.TemporaryDirectory() as td:
        q, out = Path(td) / "pairs.txt", Path(td) / "out.bed"
        q.write_text("\n".join(queries) + "\n")
        cmd = [ispcr, genome, str(q), str(out), "-out=bed", f"-maxSize={p.ispcr_max_size}",
               "-minPerfect=15", "-minGood=15"]
        log(f"Running in-silico PCR on {len(queries)} primer pairs ...")
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True)
        except (OSError, subprocess.CalledProcessError) as ex:
            log(f"warning: isPcr failed, specificity not checked ({getattr(ex, 'stderr', '') or ex})")
            return False
        apply_ispcr(where, out.read_text().splitlines(), results)
    return True


def apply_ispcr(where: dict, bed_lines: list[str], results: list[dict]):
    hits: dict[str, list] = {}
    for line in bed_lines:
        f = line.split("\t")
        if len(f) >= 4 and not line.startswith(("#", "track")):
            hits.setdefault(f[3], []).append((f[0], int(f[1]) + 1, int(f[2])))
    for pid, b in where.items():
        chrom = ucsc_chrom(b["chrom"])
        on, off = False, []
        for c, s, e in hits.get(pid, []):
            if c == chrom and s <= b["end"] and e >= b["start"]:
                on = True
            elif "_alt" not in c and "_fix" not in c:  # alt haplotypes duplicate the locus
                off.append(f"{c}:{s}-{e} ({e - s + 1} bp)")
        b["ispcr"] = {"checked": True, "on_target": on, "off_target": off}


# --------------------------------------------------------------------------
# Output helpers
# --------------------------------------------------------------------------
def ucsc_pcr_url(f: str, r: str, assembly: str) -> str:
    return "https://genome.ucsc.edu/cgi-bin/hgPcr?" + urlencode(
        {"db": UCSC_DB[assembly], "wp_target": "genome", "wp_f": f, "wp_r": r,
         "wp_size": 4000, "wp_perfect": 15, "wp_good": 15, "Submit": "submit"})


def snp_text(snps: list[dict]) -> str:
    return "; ".join(f'{s["rs"]} ({s["pos3"]} nt from 3\'' + (f', MAF {s["maf"]:.2f})' if s["maf"] is not None else ")")
                     for s in snps)


def ispcr_text(ip: dict) -> str:
    if not ip.get("checked"):
        return "not run"
    if ip.get("off_target"):
        return f'{1 + len(ip["off_target"]) if ip.get("on_target") else len(ip["off_target"])} products: ' + "; ".join(ip["off_target"])
    return "specific (1 product)" if ip.get("on_target") else "no product found"


def read_gene_list(path: str) -> list[tuple[str, str | None]]:
    out, seen = [], set()
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        parts = re.split(r"[\s,;]+", line)
        if parts[0].upper() not in seen:
            seen.add(parts[0].upper())
            out.append((parts[0], parts[1] if len(parts) > 1 else None))
    return out


# --------------------------------------------------------------------------
# Excel output
# --------------------------------------------------------------------------
def write_excel(results: list[dict], errors: list[dict], p: Params, path: str, assembly: str, ispcr_ran: bool):
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter

    wb = Workbook()
    font, mono = Font(name="Arial", size=10), Font(name="Consolas", size=10)
    bold = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    link = Font(name="Arial", size=10, color="0563C1", underline="single")
    head_fill = PatternFill("solid", start_color="1F4E5A")
    band = PatternFill("solid", start_color="EEF4F5")
    status_fill = {"OK": PatternFill("solid", start_color="D5EFD9"),
                   "CHECK": PatternFill("solid", start_color="FDEBC8"),
                   "FAIL": PatternFill("solid", start_color="F7D3D0")}
    thin = Border(bottom=Side(style="thin", color="C9D6D9"))

    def header(ws, cols, widths, freeze="C2"):
        ws.append(cols)
        for i, w in enumerate(widths, 1):
            c = ws.cell(row=1, column=i)
            c.font, c.fill = bold, head_fill
            c.alignment = Alignment(vertical="center", wrap_text=True)
            ws.column_dimensions[get_column_letter(i)].width = w
        ws.row_dimensions[1].height = 30
        ws.freeze_panes = freeze

    def style_rows(ws, mono_cols=(), link_cols=(), status_col=None, wrap_cols=()):
        prev, shade = None, False
        for row in ws.iter_rows(min_row=2):
            if row[0].value != prev:
                shade, prev = not shade, row[0].value
            for c in row:
                c.font = mono if c.column in mono_cols else font
                c.border = thin
                if shade:
                    c.fill = band
                if c.column in wrap_cols:
                    c.alignment = Alignment(wrap_text=True, vertical="top")
            for col in link_cols:
                c = row[col - 1]
                if c.value:
                    c.hyperlink, c.value, c.font = c.value, "in-silico PCR", link
            if status_col and row[status_col - 1].value in status_fill:
                row[status_col - 1].fill = status_fill[row[status_col - 1].value]

    ws = wb.active
    ws.title = "Primers"
    cols = ["Gene", "Exon", "Status", "Fragment", "Transcript", "RefSeq (MANE)",
            "Forward name", "Forward primer (5'→3')", "F len", "F Tm PCR (°C)", "F Tm UCSC (°C)", "F GC %",
            "Reverse name", "Reverse primer (5'→3')", "R len", "R Tm PCR (°C)", "R Tm UCSC (°C)", "R GC %",
            "ΔTm F-R (°C)",
            "Product (bp)", "F 3' to exon (bp)", "Exon to R 3' (bp)",
            "Chr", f"Amplicon start ({assembly})", f"Amplicon end ({assembly})", "Target (bp)",
            "Design tier", "Common SNPs under F", "Common SNPs under R", "Repeat bases F/R",
            "Segmental duplication", "In-silico PCR", "Warnings", "UCSC check"]
    header(ws, cols, [10, 7, 8, 8, 19, 15, 16, 30, 6, 11, 12, 7, 16, 30, 6, 11, 12, 7, 11,
                      9, 9, 9, 5, 13, 13, 8,
                      11, 26, 26, 9, 30, 30, 60, 13])
    for g in results:
        for a in g["amplicons"]:
            b = a["pairs"][0]
            name = f'{g["gene"]}_E{a["label"]}'
            ws.append([g["gene"], a["label"], a["status"], a["fragment"], g["transcript"], g["refseq"],
                       name + "F", b["f_seq"], b["f_len"], b["f_tm"], b["f_tm_ucsc"], b["f_gc"],
                       name + "R", b["r_seq"], b["r_len"], b["r_tm"], b["r_tm_ucsc"], b["r_gc"],
                       b["d_tm"],
                       b["product"], b["f_dist"], b["r_dist"], b["chrom"], b["start"], b["end"], a["target_len"],
                       a["tier"] + (" (relaxed)" if a["relaxed"] else "")
                       + (f' · {a["layout"]}' if a.get("layout", "standard") != "standard" else ""),
                       snp_text(b["f_snps"]), snp_text(b["r_snps"]),
                       f'{b["f_repeat"]}/{b["r_repeat"]}' if (b["f_repeat"] or b["r_repeat"]) else "",
                       "; ".join(f'{s["identity"]}% {s["other"]}' for s in a["segdups"][:3]),
                       ispcr_text(b["ispcr"]), "\n".join(a["warnings"]),
                       ucsc_pcr_url(b["f_seq"], b["r_seq"], assembly)])
        for f in g["failures"]:
            ws.append([g["gene"], f["label"], "FAIL", f["fragment"], g["transcript"], g["refseq"]]
                      + [""] * (len(cols) - 8) + ["No primer pair found. " + f.get("reason", ""), ""])
    style_rows(ws, mono_cols=(8, 14), link_cols=(len(cols),), status_col=3)
    ws.auto_filter.ref = ws.dimensions

    ws2 = wb.create_sheet("Alternatives")
    header(ws2, ["Gene", "Exon", "Rank", "Forward primer (5'→3')", "F Tm PCR (°C)", "F Tm UCSC (°C)",
                 "Reverse primer (5'→3')", "R Tm PCR (°C)", "R Tm UCSC (°C)", "ΔTm F-R (°C)",
                 "Product (bp)", "Penalty", "SNPs F", "SNPs R", "Repeat bases F/R",
                 "In-silico PCR", f"Amplicon start ({assembly})", f"Amplicon end ({assembly})"],
           [10, 7, 6, 30, 11, 12, 30, 11, 12, 11, 9, 8, 24, 24, 9, 28, 13, 13])
    for g in results:
        for a in g["amplicons"]:
            for b in a["pairs"]:
                ws2.append([g["gene"], a["label"], b["rank"], b["f_seq"], b["f_tm"], b["f_tm_ucsc"],
                            b["r_seq"], b["r_tm"], b["r_tm_ucsc"], b["d_tm"],
                            b["product"], b["penalty"], snp_text(b["f_snps"]), snp_text(b["r_snps"]),
                            f'{b["f_repeat"]}/{b["r_repeat"]}', ispcr_text(b["ispcr"]), b["start"], b["end"]])
    style_rows(ws2, mono_cols=(4, 7))
    ws2.auto_filter.ref = ws2.dimensions

    ws3 = wb.create_sheet("Amplicons")
    header(ws3, ["Gene", "Exon", "Product (bp)", "Amplicon sequence (exon UPPER, intron lower)"], [10, 7, 9, 120])
    for g in results:
        for a in g["amplicons"]:
            ws3.append([g["gene"], a["label"], a["pairs"][0]["product"], a["pairs"][0]["amplicon"]])
    style_rows(ws3, mono_cols=(4,))

    ws4 = wb.create_sheet("Genes")
    header(ws4, ["Gene", "Transcript", "RefSeq (MANE)", "Selection", "Chr", "Strand", "Exons (total)",
                 "Coding exons", "Amplicons", "OK", "To check", "Failed", "Common SNPs in region"],
           [10, 19, 15, 16, 5, 7, 9, 9, 9, 7, 8, 7, 10])
    for g in results:
        st = [a["status"] for a in g["amplicons"]]
        ws4.append([g["gene"], g["transcript"], g["refseq"], g["selection"], g["chrom"],
                    "+" if g["strand"] == 1 else "-", g["exon_count"], sum(e["coding"] for e in g["exons"]),
                    len(g["amplicons"]), st.count("OK"), st.count("CHECK"), len(g["failures"]),
                    g.get("n_snps", "") if g["annotated"].get("snps") else "not checked"])
    style_rows(ws4)

    ws5 = wb.create_sheet("Problems")
    header(ws5, ["Gene", "Exon", "Target (bp)", "Problem"], [10, 8, 9, 110])
    for g in results:
        for f in g["failures"]:
            ws5.append([g["gene"], f["label"], f["target_len"], "No primer pair found. " + f.get("reason", "")])
    for e in errors:
        ws5.append([e["gene"], "", "", e["error"]])
    style_rows(ws5)

    ws6 = wb.create_sheet("Parameters")
    header(ws6, ["Setting", "Value", "Meaning"], [26, 18, 95], freeze="A2")
    meaning = {
        "min_dist": "Minimal distance between primer 3' end and exon/intron boundary (bp)",
        "primer_region": "Width of the window, beyond min_dist, where primers may be placed (bp)",
        "product_min": "Minimal PCR product length (bp)",
        "product_max": "Maximal PCR product length (bp)",
        "max_target": "Targets larger than this are split into overlapping fragments, each with its own primer pair "
                      "(bp; derived from product_max - 2 x (min_dist + primer length + 20))",
        "overlap": "Overlap between fragments of a split exon (bp)",
        "combine": "Combine neighbouring exons into one amplicon when they fit in max_target",
        "target": "coding = coding part of each exon is the target; full = whole exon",
        "relax": "If no pair is found, retry with relaxed Tm/size/GC settings",
        "max_tm_diff": "Largest |Tm(F) - Tm(R)| accepted for a pair (degrees C)",
        "wt_tm_diff": "Primer3 penalty weight on that difference; its own default is 0, "
                      "so without this a matched pair is allowed but never preferred",
        "salt_mono": "Monovalent cations for the Tm calculation (mM)",
        "salt_div": "Divalent cations, Mg2+, for the Tm calculation (mM) - worth about 6 degrees "
                    "on a 20-mer, which is why a Na+-only calculator reads that much lower",
        "dntp": "Total dNTP concentration for the Tm calculation (mM)",
        "dna_conc": "Annealing oligo concentration for the Tm calculation (nM)",
        "snp_maf": f"SNPs from UCSC {SNP_TRACK} (1000 Genomes MAF >= 1%) at or above this MAF are avoided",
        "snp_3prime": "A SNP is never accepted within this many bases of a primer's 3' end",
        "fallback": "Allow tiers repeat-5p and snp-5p when no clean pair exists (always reported)",
        "ispcr_max_size": "In-silico PCR: largest product considered (bp)",
        "rescue": "When the ExonPrimer layout finds nothing: widen the window, then bring primers closer "
                  "to the exon, then split the exon in two (always reported, status Check except 'wide')",
        "min_dist_floor": "Closest a primer 3' end may come to the exon in the 'close' rescue (bp)",
        "min_unique_3p": "Rescue layouts: non-repeat bases required at each primer's 3' end",
        "read_margin": "Split rescue: bases a Sanger read needs after a primer before it is reliable",
        "paralog": "Compare pairs with the segmental-duplication copy; search primers whose 3' end sits on a difference",
        "paralog_min_identity": "Duplications at or above this identity are compared (%)",
        "paralog_3prime": "A mismatch with the copy within this many 3' bases is taken to stop it amplifying",
    }
    ws6.append(["Assembly", assembly, "Genome build used for coordinates (Ensembl REST)"])
    ws6.append(["Transcript choice", "MANE Select", "Falls back to Ensembl canonical; overridable in the gene list"])
    ws6.append(["Repeats", "masked", f"Ensembl soft-masking (RepeatMasker, TRF, Dust) + UCSC {RMSK_TRACK}"])
    ws6.append(["Homology", "flagged", f"UCSC {SEGDUP_TRACK} overlap; in-silico PCR " +
                ("run on all candidate pairs (isPcr)" if ispcr_ran else "NOT run - use the UCSC links")])
    for k, v in vars(p).items():
        ws6.append([k, str(v), meaning.get(k, "Primer3 setting")])
    for k, v in TIERS.items():
        ws6.append([f"Tier: {k}", "", v])
    for k, v in LAYOUTS.items():
        ws6.append([f"Layout: {k}", "", v])
    ws6.append(["Status OK", "", "Clean tier, normal settings, no segmental duplication, no off-target product"])
    ws6.append(["Generated", time.strftime("%Y-%m-%d %H:%M"),
                f"exonprimer_batch.py v{__version__}, primer3-py {primer3.__version__}"])
    style_rows(ws6)

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    wb.save(path)


def write_json(results, errors, p: Params, out_dir: str, assembly: str, ispcr_ran: bool):
    d = Path(out_dir)
    (d / "genes").mkdir(parents=True, exist_ok=True)
    index = []
    for g in results:
        slim = dict(g, amplicons=[{k: v for k, v in a.items() if k != "candidates"} for a in g["amplicons"]],
                    failures=[{k: v for k, v in f.items() if k != "candidates"} for f in g["failures"]])
        (d / "genes" / f'{g["gene"]}.json').write_text(json.dumps(slim, separators=(",", ":")))
        st =[a["status"] for a in g["amplicons"]]
        index.append({"gene": g["gene"], "transcript": g["transcript"], "refseq": g["refseq"],
                      "chrom": g["chrom"], "amplicons": len(st), "ok": st.count("OK"),
                      "check": st.count("CHECK"), "failures": len(g["failures"])})
    meta = {"assembly": assembly, "ucsc_db": UCSC_DB[assembly], "generated": time.strftime("%Y-%m-%d"),
            "version": __version__, "params": vars(p), "ispcr": ispcr_ran, "tiers": TIERS, "layouts": LAYOUTS,
            "genes": index, "errors": errors}
    (d / "index.json").write_text(json.dumps(meta, indent=1))


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main(argv=None, ensembl=None, ucsc=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("genes", help="text file with one gene symbol per line (optional transcript ID after it)")
    ap.add_argument("-o", "--out", default="exon_primers.xlsx", help="Excel output file")
    ap.add_argument("--json-dir", help="also write per-gene JSON for the website here")
    ap.add_argument("--assembly", choices=list(SERVERS), default="GRCh38")
    ap.add_argument("--cache", default=".cache", help="cache directory for web responses ('' to disable)")
    d = Params()
    g1 = ap.add_argument_group("ExonPrimer layout")
    g1.add_argument("--min-dist", type=int, default=d.min_dist)
    g1.add_argument("--primer-region", type=int, default=d.primer_region)
    g1.add_argument("--product", type=int, nargs=2, metavar=("MIN", "MAX"), default=[d.product_min, d.product_max],
                    help="PCR product length range in bp (default 200 500)")
    g1.add_argument("--max-target", type=int, default=0,
                    help="split targets above this size (default: derived from the product range)")
    g1.add_argument("--overlap", type=int, default=d.overlap)
    g1.add_argument("--no-combine", action="store_true", help="one amplicon per exon, never combine")
    g1.add_argument("--target", choices=["coding", "full"], default=d.target)
    g1.add_argument("--no-rescue", action="store_true",
                    help="never leave the ExonPrimer layout: no wider window, no closer primers, no exon split")
    g1.add_argument("--min-dist-floor", type=int, default=d.min_dist_floor,
                    help="rescue: closest a primer 3' end may come to the exon (default 20)")
    g2 = ap.add_argument_group("Primer3")
    g2.add_argument("--tm", type=float, nargs=3, metavar=("MIN", "OPT", "MAX"), default=[d.tm_min, d.tm_opt, d.tm_max])
    g2.add_argument("--size", type=int, nargs=3, metavar=("MIN", "OPT", "MAX"), default=[d.size_min, d.size_opt, d.size_max])
    g2.add_argument("--gc", type=float, nargs=2, metavar=("MIN", "MAX"), default=[d.gc_min, d.gc_max])
    g2.add_argument("--gc-clamp", type=int, default=d.gc_clamp)
    g2.add_argument("--alternatives", type=int, default=d.num_return, help="pairs to keep per amplicon")
    g2.add_argument("--no-relax", action="store_true")
    g2.add_argument("--max-tm-diff", type=float, default=d.max_tm_diff,
                    help="largest |Tm(F) - Tm(R)| accepted for a pair (default 2)")
    g2.add_argument("--wt-tm-diff", type=float, default=d.wt_tm_diff,
                    help="Primer3 weight on the pair Tm difference (default 1; Primer3's own default is 0)")
    g2.add_argument("--salt", type=float, nargs=4, metavar=("MONO_MM", "DIV_MM", "DNTP_MM", "DNA_NM"),
                    default=[d.salt_mono, d.salt_div, d.dntp, d.dna_conc],
                    help="Tm conditions: monovalent mM, divalent mM, dNTP mM, oligo nM "
                         "(default 50 1.5 0.6 50 - PCR conditions)")
    g3 = ap.add_argument_group("SNPs, repeats, homology")
    g3.add_argument("--snp-maf", type=float, default=d.snp_maf, help="avoid SNPs with MAF >= this (default 0.01)")
    g3.add_argument("--snp-3prime", type=int, default=d.snp_3prime, help="no SNP allowed in this many 3' bases")
    g3.add_argument("--strict", action="store_true", help="only accept primers with no SNP and no repeat at all")
    g3.add_argument("--no-ucsc", action="store_true", help="skip UCSC SNP/repeat/segdup annotation")
    g3.add_argument("--ucsc-delay", type=float, default=1.0,
                    help="seconds between UCSC API requests (UCSC asks for <= 1 hit/s)")
    g3.add_argument("--no-mane-track", action="store_true",
                    help="never use the UCSC MANE track; ask Ensembl per gene (slow)")
    g3.add_argument("--seq-batch", type=int, default=50,
                    help="regions per Ensembl POST sequence request (max 50)")
    g3.add_argument("--no-paralog", action="store_true",
                    help="do not compare primers with segmental-duplication copies")
    g3.add_argument("--ispcr", help="path to UCSC isPcr executable (genome-wide specificity check)")
    g3.add_argument("--genome-2bit", help="genome .2bit for isPcr (hg38.2bit / hg19.2bit)")
    g3.add_argument("--ispcr-max-size", type=int, default=d.ispcr_max_size)
    a = ap.parse_args(argv)

    try:
        p = Params(min_dist=a.min_dist, primer_region=a.primer_region, max_target=a.max_target,
                   overlap=a.overlap, product_min=a.product[0], product_max=a.product[1],
                   combine=not a.no_combine, target=a.target, tm_min=a.tm[0], tm_opt=a.tm[1], tm_max=a.tm[2],
                   size_min=a.size[0], size_opt=a.size[1], size_max=a.size[2], gc_min=a.gc[0], gc_max=a.gc[1],
                   gc_clamp=a.gc_clamp, num_return=a.alternatives, relax=not a.no_relax, snp_maf=a.snp_maf,
                   snp_3prime=a.snp_3prime, fallback=not a.strict, ispcr_max_size=a.ispcr_max_size,
                   max_tm_diff=a.max_tm_diff, wt_tm_diff=a.wt_tm_diff,
                   salt_mono=a.salt[0], salt_div=a.salt[1], dntp=a.salt[2], dna_conc=a.salt[3],
                   rescue=not a.no_rescue, min_dist_floor=a.min_dist_floor, paralog=not a.no_paralog)
    except ValueError as ex:
        ap.error(str(ex))
    if bool(a.ispcr) != bool(a.genome_2bit):
        ap.error("--ispcr and --genome-2bit go together")

    def log(msg):
        print(msg, file=sys.stderr, flush=True)

    ens = ensembl or Ensembl(a.assembly, a.cache or None)
    if ucsc is None and not a.no_ucsc:
        ucsc = UCSC(a.assembly, a.cache or None, a.ucsc_delay)
    pad = p.min_dist + p.primer_region + 100
    genes = read_gene_list(a.genes)
    results, errors = [], []

    # ---- phase 1: exon structures ---------------------------------------
    # The UCSC MANE track covers almost every gene in one request per
    # chromosome; Ensembl is asked only for the rest - genes with an explicit
    # transcript, genes with no MANE transcript, and anything the track could
    # not provide. Ensembl remains the authority, it is just no longer asked
    # the same question thousands of times.
    mane = ManeTable(None if (a.no_ucsc or a.no_mane_track) else ucsc, log)
    models, from_mane = [], 0
    for i, (sym, tx) in enumerate(genes, 1):
        try:
            m = None if tx else mane.model(sym, pad)
            if m is not None:
                from_mane += 1
            else:
                m = build_model(ens, sym, tx, pad, with_seq=False)
            models.append((sym, m))
        except Exception as ex:
            errors.append({"gene": sym, "error": f"{type(ex).__name__}: {ex}"})
            log(f"[{i}/{len(genes)}] {sym:<10} ERROR {ex}")
    log(f"Structures: {len(models)}/{len(genes)} ({from_mane} from the MANE track, "
        f"{len(models) - from_mane} from Ensembl)")

    # ---- phase 2: sequences, in batches ---------------------------------
    log(f"Fetching soft-masked sequence for {len(models)} genes ...")
    fetch_sequences(ens, [m for _, m in models], a.seq_batch, log)
    short = [(sym, m) for sym, m in models if not m.seq]
    for sym, _ in short:
        errors.append({"gene": sym, "error": "LookupError: no sequence returned by Ensembl"})
        log(f"{sym:<10} ERROR no sequence returned")
    models = [(sym, m) for sym, m in models if m.seq]

    # ---- phase 3: annotate and design -----------------------------------
    for i, (sym, m) in enumerate(models, 1):
        try:
            annotate(m, None if a.no_ucsc else ucsc, p, log)
            fetch_paralogs(ens, m, p, a.seq_batch, log)
            g = design_gene(m, p, a.assembly)
            g["n_snps"] = len(m.snps)
            results.append(g)
            st = [x["status"] for x in g["amplicons"]]
            log(f"[{i}/{len(models)}] {g['gene']:<10} {g['transcript']:<20} {len(st)} amplicons "
                f"({st.count('OK')} OK, {st.count('CHECK')} to check), {len(g['failures'])} failed")
        except Exception as ex:
            errors.append({"gene": sym, "error": f"{type(ex).__name__}: {ex}"})
            log(f"[{i}/{len(models)}] {sym:<10} ERROR {ex}")

    ispcr_ran = False
    if a.ispcr:
        ispcr_ran = run_ispcr(results, a.ispcr, a.genome_2bit, p, log)
        if ispcr_ran:
            for g in results:
                finalize_gene(g, p)

    write_excel(results, errors, p, a.out, a.assembly, ispcr_ran)
    if a.json_dir:
        write_json(results, errors, p, a.json_dir, a.assembly, ispcr_ran)
    amps = [x for g in results for x in g["amplicons"]]
    log(f"Done: {len(results)} genes, {len(amps)} amplicons "
        f"({sum(x['status'] == 'OK' for x in amps)} OK), "
        f"{sum(len(g['failures']) for g in results)} failed targets, {len(errors)} gene errors -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
