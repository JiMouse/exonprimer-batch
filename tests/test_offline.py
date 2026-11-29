"""Offline tests: synthetic genome, fake Ensembl / UCSC responses, fake isPcr.

Checks
  * primers match the genome at the reported coordinates on both strands,
    keep min_dist from the exon, and all coding bases are covered;
  * exon combining and splitting;
  * common SNPs are avoided, or tolerated only outside the 3'-terminal bases
    and reported;
  * repeats are avoided, or tolerated only in the 5' part and reported;
  * segmental duplications are flagged;
  * in-silico PCR off-target products demote a pair and are reported.

Run:  python tests/test_offline.py   (or python -m pytest tests/)
"""
import json
import os
import random
import stat
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import exonprimer_batch as epb  # noqa: E402

rc = epb.rc
random.seed(7)
CHROM = "".join(random.choice("ACGT") for _ in range(60000))
CHROM = CHROM[:9000] + CHROM[9000:9400].lower() + CHROM[9400:]  # a soft-masked repeat

# chr9 carries a 99% copy of chr1:17001-24000 (around PLUSGENE exon 5), with
# single-base differences at the chr1 positions in PSV; chr8 an inverted copy.
SD_START, SD_END = 17001, 24000
PSV = (19870, 19880, 20330, 20345)


def _copy(psv):
    s = list(CHROM[SD_START - 1:SD_END].upper())
    for g in psv:
        s[g - SD_START] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[g - SD_START]]
    return "".join(s)


GENOME = {"1": CHROM, "9": _copy(PSV), "8": rc(_copy(PSV)), "7": _copy(())}

GENES = {
    "PLUSGENE": dict(strand=1, exons=[(5000, 5300), (8000, 8120), (8300, 8420),
                                      (12000, 13400), (20000, 20600)], tl=(5150, 20250)),
    "MINUSGENE": dict(strand=-1, exons=[(30000, 30500), (33000, 33090),
                                        (36000, 37200), (40000, 40250)], tl=(30300, 40100)),
}


class FakeEnsembl:
    def __init__(self, *a, **k):
        pass

    def gene(self, sym):
        if sym not in GENES:
            raise LookupError(f"No valid lookup found for symbol {sym}")
        g = GENES[sym]
        return {"id": f"ENSG_{sym}", "display_name": sym, "Transcript": [{
            "id": f"ENST_{sym}", "version": 1, "strand": g["strand"], "seq_region_name": "1",
            "is_canonical": 1, "MANE": [{"type": "MANE_Select", "refseq_match": f"NM_{sym}.1"}],
            "Exon": [{"id": f"ENSE{i}", "start": s, "end": e} for i, (s, e) in enumerate(g["exons"])],
            "Translation": {"start": g["tl"][0], "end": g["tl"][1], "length": 999}}]}

    def sequence(self, chrom, start, end, strand):
        self.gets = getattr(self, "gets", 0) + 1
        s = GENOME[chrom][start - 1:end]
        return s if strand == 1 else rc(s)

    def sequences(self, regions):
        """The POST batch, keyed by the query string as Ensembl keys it."""
        self.posts = getattr(self, "posts", 0) + 1
        out = {}
        for q in regions:
            chrom, rest = q.split(":", 1)
            span, strand = rest.rsplit(":", 1)
            a, b = (int(x) for x in span.split(".."))
            out[q] = self.sequence(chrom, a, b, int(strand))
        self.gets -= len(regions)          # charge the batch, not the pieces
        return out


class FakeUCSC:
    def __init__(self, snps=(), repeats=(), segdups=()):
        self._s, self._r, self._d = list(snps), list(repeats), list(segdups)

    def snps(self, chrom, start, end, min_maf):
        return [s for s in self._s if s["end"] >= start and s["start"] <= end and (s["maf"] or 1) >= min_maf]

    def repeats(self, chrom, start, end):
        return self._r

    def segdups(self, chrom, start, end):
        return self._d

    def mane(self, chrom):
        """The UCSC MANE track, in the shape the real API serves it:
        0-based half-open blocks, CDS in thickStart/thickEnd."""
        if chrom != "chr1":
            return []
        rows = []
        for sym, g in GENES.items():
            ex = sorted(g["exons"])
            st = ex[0][0] - 1
            rows.append({
                "chrom": "chr1", "chromStart": st, "chromEnd": ex[-1][1],
                "name": f"ENST_{sym}.1", "geneName": f"ENSG_{sym}", "geneName2": sym,
                "ncbiId": f"NM_{sym}.1", "maneStat": "MANE Select",
                "strand": "+" if g["strand"] == 1 else "-",
                "thickStart": g["tl"][0] - 1, "thickEnd": g["tl"][1],
                "blockSizes": ",".join(str(e - s + 1) for s, e in ex) + ",",
                "chromStarts": ",".join(str(s - 1 - st) for s, _ in ex) + ",",
            })
        return rows


def snp(pos, maf=0.2, rs=None):
    return {"rs": rs or f"rs{pos}", "start": pos, "end": pos, "maf": maf, "class": "snv"}


def run(sym, p=None, ucsc=None):
    p = p or epb.Params()
    m = epb.build_model(FakeEnsembl(), sym, None, p.min_dist + p.primer_region + 100)
    epb.annotate(m, ucsc if ucsc is not None else FakeUCSC(), p, log=lambda *_: None)
    epb.fetch_paralogs(FakeEnsembl(), m, p, log=lambda *_: None)
    return m, epb.design_gene(m, p, "GRCh38")


def amp(g, label):
    return next(a for a in g["amplicons"] if a["label"] == label)


def genomic(a, b):
    return CHROM[a - 1:b].upper()


def check_gene(sym, p=None, ucsc=None):
    p = p or epb.Params()
    m, g = run(sym, p, ucsc)
    assert g["refseq"] == f"NM_{sym}.1" and g["selection"] == "MANE Select"
    assert not g["failures"], g["failures"]
    covered = set()
    for a in g["amplicons"]:
        for b in a["candidates"]:
            seq = genomic(b["start"], b["end"])
            if m.strand == -1:
                seq = rc(seq)
            assert len(seq) == b["product"]
            assert p.product_min <= b["product"] <= p.product_max, (sym, a["label"], b["product"])
            assert seq.startswith(b["f_seq"]) and seq.endswith(rc(b["r_seq"])), (sym, a["label"])
            assert b["amplicon"].upper() == seq
            assert p.min_dist <= b["f_dist"] <= p.min_dist + p.primer_region
            assert b["r_dist"] >= p.min_dist
            assert b["start"] <= a["target_start"] and b["end"] >= a["target_end"]
        covered.update(range(a["target_start"], a["target_end"] + 1))
    for e in g["exons"]:
        if e["coding"]:
            assert set(range(e["cds_start"], e["cds_end"] + 1)) <= covered, e
    return m, g


# ---------------------------------------------------------------- layout
def test_plus_strand():
    _, g = check_gene("PLUSGENE")
    labels = [a["label"] for a in g["amplicons"]]
    # exons 2-3 span 421 bp: more than max_target (370) -> one pair each
    assert labels[0] == "1" and "2" in labels and "3" in labels and "2-3" not in labels
    # 1401-bp exon -> 6 overlapping fragments, each with its own primer pair
    assert [l for l in labels if l.startswith("4")] == ["4a", "4b", "4c", "4d", "4e"]
    assert all(a["status"] == "OK" and a["tier"] == "clean" for a in g["amplicons"])


def test_minus_strand():
    _, g = check_gene("MINUSGENE")
    assert g["exons"][0]["start"] == 40000
    labels = [a["label"] for a in g["amplicons"]]
    assert labels[0] == "1" and labels[-1] == "4"


def test_no_combine_and_full_exon():
    _, g = check_gene("PLUSGENE", epb.Params(combine=False, target="full"))
    labels = [a["label"] for a in g["amplicons"]]
    assert "2" in labels and "3" in labels and "2-3" not in labels


def test_default_product_range_and_derived_target():
    p = epb.Params()
    assert (p.product_min, p.product_max, p.max_target) == (200, 550, 370)
    # small exon (exon 2 alone, 121 bp) still gives >= 200 bp
    _, g = check_gene("PLUSGENE", epb.Params(combine=False))
    assert amp(g, "2")["pairs"][0]["product"] >= 200


def test_custom_product_range():
    p = epb.Params(product_min=300, product_max=700)
    assert p.max_target == 520
    _, g = check_gene("PLUSGENE", p)
    assert [l for l in (a["label"] for a in g["amplicons"]) if l.startswith("4")] == ["4a", "4b", "4c"]
    assert "2-3" in [a["label"] for a in g["amplicons"]]  # now fits one product


def test_impossible_settings_rejected():
    for kw in (dict(product_max=200, max_target=300), dict(product_min=600, product_max=500)):
        try:
            epb.Params(**kw)
        except ValueError:
            continue
        raise AssertionError(kw)


# ---------------------------------------------------------------- SNPs
def test_snp_under_best_primer_is_avoided():
    for sym in GENES:
        _, g0 = run(sym)
        a0 = g0["amplicons"][-1]
        b0 = a0["pairs"][0]
        # put common SNPs under both best primers (3' end of F, middle of R)
        m0, _ = run(sym)
        f_hi = m0.to_genomic(m0.to_local(b0["start"] if m0.strand == 1 else b0["end"]) + b0["f_len"] - 1)
        r_mid = (b0["end"] - b0["r_len"] // 2) if m0.strand == 1 else (b0["start"] + b0["r_len"] // 2)
        uc = FakeUCSC(snps=[snp(f_hi), snp(r_mid)])
        _, g = check_gene(sym, ucsc=uc)
        a = amp(g, a0["label"])
        b = a["pairs"][0]
        assert a["tier"] == "clean" and a["status"] == "OK"
        assert not b["f_snps"] and not b["r_snps"]
        assert (b["f_seq"], b["r_seq"]) != (b0["f_seq"], b0["r_seq"])


def test_dense_snps_fall_back_to_5prime_only():
    m0, g0 = run("PLUSGENE")
    a0 = amp(g0, "5")
    # SNP every 8 bp across the whole left primer window of exon 5 (+ strand)
    w_start = a0["target_start"] - 50 - 150
    w_end = a0["target_start"] - 50
    uc = FakeUCSC(snps=[snp(x, 0.05) for x in range(w_start, w_end, 8)])
    _, g = check_gene("PLUSGENE", ucsc=uc)
    a = amp(g, "5")
    assert a["tier"] == "snp-5p" and a["status"] == "CHECK"
    for b in a["candidates"]:
        assert b["f_snps"] and all(s["pos3"] > 5 for s in b["f_snps"] + b["r_snps"])
    assert any("SNP rs" in w for w in a["warnings"])


def test_strict_mode_refuses_snps():
    m0, g0 = run("PLUSGENE")
    a0 = amp(g0, "5")
    w_start, w_end = a0["target_start"] - 200, a0["target_start"] - 50
    uc = FakeUCSC(snps=[snp(x, 0.05) for x in range(w_start, w_end, 8)])
    _, g = run("PLUSGENE", epb.Params(fallback=False, rescue=False), uc)
    assert any(f["label"] == "5" for f in g["failures"])
    # with the rescue layouts on, strict still means clean: the pair found
    # beyond the SNP-dense window has no SNP and no repeat under it
    _, g = run("PLUSGENE", epb.Params(fallback=False), uc)
    a = amp(g, "5")
    b = a["pairs"][0]
    assert a["tier"] == "clean" and a["layout"] == "wide" and a["status"] == "OK"
    assert not b["f_snps"] and not b["f_repeat"] and b["f_dist"] >= 200
    # in a 500-bp product there is no room past the window: the primer comes closer instead
    _, g = run("PLUSGENE", epb.Params(fallback=False, product_max=500), uc)
    a = amp(g, "5")
    b = a["pairs"][0]
    assert a["tier"] == "clean" and a["layout"] == "close" and a["status"] == "CHECK"
    assert not b["f_snps"] and not b["f_repeat"] and b["f_dist"] < 50
    assert any("closer to the exon" in w for w in a["warnings"])


def test_maf_threshold():
    m0, g0 = run("PLUSGENE")
    a0 = amp(g0, "5")
    w_start, w_end = a0["target_start"] - 200, a0["target_start"] - 50
    rare = FakeUCSC(snps=[snp(x, 0.02) for x in range(w_start, w_end, 8)])
    _, g = run("PLUSGENE", epb.Params(snp_maf=0.05), rare)  # 2% SNPs ignored at 5% cut-off
    assert amp(g, "5")["tier"] == "clean"


# ---------------------------------------------------------------- repeats
def test_repeat_partly_covering_window_is_avoided():
    m0, g0 = run("PLUSGENE")
    a0 = amp(g0, "5")
    b0 = a0["pairs"][0]
    rep = {"start": b0["start"] - 5, "end": b0["start"] + 40, "name": "AluSx", "class": "SINE"}
    _, g = check_gene("PLUSGENE", ucsc=FakeUCSC(repeats=[rep]))
    a = amp(g, "5")
    assert a["tier"] == "clean" and a["pairs"][0]["f_repeat"] == 0


def test_repeat_only_5prime_allowed_as_fallback():
    m0, g0 = run("PLUSGENE")
    a0 = amp(g0, "5")
    # repeat over the left window except its last 12 bp: a primer can only
    # sit with its 5' part in the repeat and its 3' end in unique sequence
    w_end = a0["target_start"] - 50 - 1
    rep = {"start": a0["target_start"] - 400, "end": w_end - 12, "name": "L1MC", "class": "LINE"}
    m, g = check_gene("PLUSGENE", ucsc=FakeUCSC(repeats=[rep]))
    a = amp(g, "5")
    assert a["tier"] == "repeat-5p" and a["status"] == "CHECK"
    for b in a["candidates"]:
        f_end = b["start"] + b["f_len"] - 1
        assert b["f_repeat"] > 0 and f_end > rep["end"]       # 3' end outside the repeat
    assert any("L1MC" in w for w in a["warnings"])


# ---------------------------------------------------------------- homology
def test_segdup_flag():
    sd = {"start": 19000, "end": 21000, "other": "chr9:1000-3000", "identity": 98.7}
    _, g = run("PLUSGENE", ucsc=FakeUCSC(segdups=[sd]))
    a = amp(g, "5")
    assert a["status"] == "CHECK" and any("98.7%" in w for w in a["warnings"])
    assert amp(g, "1")["status"] == "OK"


def test_ispcr_off_target_demotes_pair():
    p = epb.Params()
    _, g = run("PLUSGENE", p)
    results = [g]
    a = amp(g, "5")
    first = a["candidates"][0]
    # fake isPcr: every candidate gives its on-target product; the best
    # candidate of exon 5 also amplifies chr9
    lines = {}
    for ai, x in enumerate(g["amplicons"]):
        for pi, b in enumerate(x["candidates"]):
            pid = f"q0_{ai}_{pi}"
            lines[pid] = [f"chr1\t{b['start'] - 1}\t{b['end']}\t{pid}\t1000\t+"]
            if b is first:
                lines[pid] += [f"chr9\t5000\t5600\t{pid}\t950\t+", f"chr1_KI270706v1_alt\t1\t500\t{pid}\t900\t+"]
    with tempfile.TemporaryDirectory() as td:
        mp = Path(td) / "map.json"
        mp.write_text(json.dumps(lines))
        fake = Path(td) / "isPcr"
        fake.write_text(f"""#!{sys.executable}
import json, sys
m = json.load(open({str(mp)!r}))
q, out = sys.argv[2], sys.argv[3]
with open(out, "w") as fh:
    for line in open(q):
        for l in m.get(line.split()[0], []):
            fh.write(l + "\\n")
""")
        fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
        assert epb.run_ispcr(results, str(fake), "genome.2bit", p, log=lambda *_: None)
    epb.finalize_gene(g, p)
    a = amp(g, "5")
    assert a["pairs"][0]["f_seq"] != first["f_seq"] or a["pairs"][0]["r_seq"] != first["r_seq"]
    assert a["pairs"][0]["ispcr"] == {"checked": True, "on_target": True, "off_target": []}
    demoted = next(b for b in a["candidates"] if b is first)
    assert demoted["ispcr"]["off_target"] == ["chr9:5001-5600 (600 bp)"]  # alt contig ignored
    assert a["status"] == "OK"
    assert epb.ispcr_text(a["pairs"][0]["ispcr"]) == "specific (1 product)"


def test_ispcr_failure_is_reported_not_fatal():
    p = epb.Params()
    _, g = run("PLUSGENE", p)
    assert epb.run_ispcr([g], "/nonexistent/isPcr", "x.2bit", p, log=lambda *_: None) is False


# ---------------------------------------------------------------- outputs
def test_outputs(out=Path("test_output")):
    out.mkdir(exist_ok=True)
    p = epb.Params()
    uc = FakeUCSC(snps=[snp(x, 0.05) for x in range(19800, 19950, 8)],
                  segdups=[{"start": 36000, "end": 37300, "other": "chr5:10-1310", "identity": 99.1}])
    res = [run(s, p, uc)[1] for s in GENES]
    errs = [{"gene": "NOTAGENE", "error": "LookupError: No valid lookup found for symbol NOTAGENE"}]
    epb.write_excel(res, errs, p, str(out / "test_primers.xlsx"), "GRCh38", False)
    epb.write_json(res, errs, p, str(out / "data"), "GRCh38", False)
    from openpyxl import load_workbook
    wb = load_workbook(out / "test_primers.xlsx")
    assert wb.sheetnames == ["Primers", "Alternatives", "Amplicons", "Genes", "Problems", "Parameters"]
    assert wb["Primers"].max_row - 1 == sum(len(g["amplicons"]) + len(g["failures"]) for g in res)
    j = json.loads((out / "data" / "genes" / "PLUSGENE.json").read_text())
    assert "candidates" not in j["amplicons"][0]


def test_cli_end_to_end():
    with tempfile.TemporaryDirectory() as td:
        gl = Path(td) / "genes.txt"
        gl.write_text("PLUSGENE\nMINUSGENE\nNOTAGENE\n# comment\n")
        rc_ = epb.main([str(gl), "-o", f"{td}/site/x.xlsx", "--json-dir", f"{td}/site/data", "--cache", ""],
                       ensembl=FakeEnsembl(), ucsc=FakeUCSC())
        assert rc_ == 0 and Path(f"{td}/site/x.xlsx").exists()
        meta = json.loads(Path(f"{td}/site/data/index.json").read_text())
        assert [x["gene"] for x in meta["genes"]] == ["PLUSGENE", "MINUSGENE"]
        assert meta["errors"][0]["gene"] == "NOTAGENE"


def test_mane_track_matches_the_ensembl_model():
    """The fast path must produce the same model as asking Ensembl per gene.

    This is the whole safety argument for the MANE track: 24 requests instead
    of thousands, but only if the structures are identical. Against the real
    data they agreed for 4,449 of 4,471 genes; here the equivalence is pinned
    for both strands.
    """
    p = epb.Params()
    pad = p.min_dist + p.primer_region + 100
    mane = epb.ManeTable(FakeUCSC(), log=lambda *_: None)
    assert set(mane.by_symbol) == {"PLUSGENE", "MINUSGENE"}
    for sym in GENES:
        a = mane.model(sym, pad)
        b = epb.build_model(FakeEnsembl(), sym, None, pad, with_seq=False)
        assert a is not None, sym
        assert a.strand == b.strand and a.chrom == b.chrom, sym
        assert a.transcript_version == b.transcript_version and a.refseq == b.refseq, sym
        assert a.region_start == b.region_start and a.region_end == b.region_end, sym
        assert [(e.number, e.start, e.end, e.cds_start, e.cds_end) for e in a.exons] == \
               [(e.number, e.start, e.end, e.cds_start, e.cds_end) for e in b.exons], sym
    assert mane.model("NOTAGENE", pad) is None


def test_unknown_gene_falls_back_to_ensembl():
    """A gene absent from the track is asked of Ensembl, not skipped."""
    mane = epb.ManeTable(FakeUCSC(), log=lambda *_: None)
    mane.by_symbol.pop("PLUSGENE")
    with tempfile.TemporaryDirectory() as td:
        gl = Path(td) / "genes.txt"
        gl.write_text("PLUSGENE\nMINUSGENE\n")
        ens = FakeEnsembl()
        rc_ = epb.main([str(gl), "-o", f"{td}/x.xlsx", "--json-dir", f"{td}/data", "--cache", ""],
                       ensembl=ens, ucsc=FakeUCSC())
        meta = json.loads(Path(f"{td}/data/index.json").read_text())
    assert rc_ == 0 and [x["gene"] for x in meta["genes"]] == ["PLUSGENE", "MINUSGENE"]


def test_sequences_are_fetched_in_one_batch():
    """Many genes, one POST - and matched by query string, not by position."""
    p = epb.Params()
    pad = p.min_dist + p.primer_region + 100
    ens = FakeEnsembl()
    mane = epb.ManeTable(FakeUCSC(), log=lambda *_: None)
    models = [mane.model(sym, pad) for sym in GENES]
    epb.fetch_sequences(ens, models, batch=50, log=lambda *_: None)
    assert getattr(ens, "posts", 0) == 1, "one POST should cover both genes"
    for m in models:
        assert len(m.seq) == m.region_end - m.region_start + 1
        direct = ens.sequence(m.chrom, m.region_start, m.region_end, m.strand)
        assert m.seq == direct, f"{m.gene}: batch and single-region sequence differ"


def test_batch_failure_falls_back_to_single_requests():
    class Broken(FakeEnsembl):
        def sequences(self, regions):
            raise RuntimeError("batch endpoint down")
    p = epb.Params()
    pad = p.min_dist + p.primer_region + 100
    mane = epb.ManeTable(FakeUCSC(), log=lambda *_: None)
    models = [mane.model(sym, pad) for sym in GENES]
    epb.fetch_sequences(Broken(), models, batch=50, log=lambda *_: None)
    assert all(m.seq for m in models), "a dead batch endpoint must not lose the sequences"


def test_exactly_two_tm_are_published():
    """Two Tm, each with an exact referent: the design value under tube
    conditions, and the one UCSC prints. The Na+-only value was a third
    column until it turned out to match no tool at all - it is still
    computed (tm_na) but must not reach the output."""
    _, g = run("PLUSGENE")
    for a in g["amplicons"]:
        for b in a["pairs"]:
            assert {"f_tm", "r_tm", "f_tm_ucsc", "r_tm_ucsc"} <= set(b)
            assert not [k for k in b if "tm_na" in k], \
                f"the Na+-only Tm is not published any more: {sorted(b)}"
            assert b["d_tm"] == round(abs(b["f_tm"] - b["r_tm"]), 1)
            # Mg2+ is worth about 6 C, so the design Tm must sit well above
            # the Na+-only value of the very same oligo and tables.
            assert 4 < b["f_tm"] - epb.tm_na(b["f_seq"]) < 8, \
                f"the Mg2+ contribution should be about 6 C on {b['f_seq']}"


def test_ucsc_tm_matches_what_hgpcr_prints():
    """Checked against the UCSC in-silico PCR output for this POLG exon 3
    pair: hgPcr reported 59.3 C and 62.0 C, and says so with the Rychlik,
    Spencer and Rhoads 1990 formula (Primer3 PRIMER_TM_FORMULA=0)."""
    assert epb.tm_ucsc("CCACACCTGACCTGTAGCTG") == 59.3
    assert epb.tm_ucsc("GCAAAGGCAACAGAGACACG") == 62.0
    # The same oligos under the project's own (SantaLucia) tables.
    assert epb.tm_na("CCACACCTGACCTGTAGCTG") == 54.2
    assert epb.tm_na("GCAAAGGCAACAGAGACACG") == 54.4


def test_ucsc_tm_zeroes_the_divalents_not_just_the_tables():
    """The trap in reproducing hgPcr: switching calc_tm to the Breslauer
    tables while leaving primer3-py's default 1.5 mM Mg2+ / 0.6 mM dNTP in
    place does not give UCSC's number, it gives UCSC's number plus a flat
    8.5566 C - 16.6*log10((50 + 120*sqrt(1.5 - 0.6)) / 50). The offset is
    exact and sequence-independent (the divalent conversion carries no
    sequence, Schildkraut's term is additive), so it would shift the whole
    published column without any single value looking obviously wrong.
    This pins the zeros against a tidy-up that drops them."""
    import math
    import primer3
    offset = 16.6 * math.log10((50 + 120 * math.sqrt(1.5 - 0.6)) / 50)
    for seq in ("CCACACCTGACCTGTAGCTG", "GCAAAGGCAACAGAGACACG",
                "ACTGTGGCTCCCTCCTCTAC", "CATCTTTGGGGTAGGGCTGGAAC"):
        trap = primer3.calc_tm(seq, tm_method="breslauer",
                               salt_corrections_method="schildkraut")
        assert abs(trap - (epb.tm_ucsc(seq) + offset)) < 0.05, \
            f"{seq}: expected the default-salt call to sit {offset:.2f} C above tm_ucsc"


def test_pairs_are_matched_within_the_tm_ceiling():
    p = epb.Params()
    assert p.max_tm_diff == 2.0 and p.wt_tm_diff > 0
    _, g = run("PLUSGENE", p)
    for a in g["amplicons"]:
        if a["relaxed"]:
            continue
        for b in a["pairs"]:
            assert b["d_tm"] <= p.max_tm_diff + 1e-9, f'{a["label"]} rank {b["rank"]}: dTm {b["d_tm"]}'


def test_salt_conditions_reach_primer3_and_change_the_tm():
    hot = epb.Params()
    cold = epb.Params(salt_div=0.0, dntp=0.0)
    assert hot.primer3_global()["PRIMER_SALT_DIVALENT"] == 1.5
    assert cold.primer3_global()["PRIMER_SALT_DIVALENT"] == 0.0
    assert hot.primer3_global()["PRIMER_PAIR_WT_DIFF_TM"] == hot.wt_tm_diff
    # Designing under Na+-only conditions picks different primers - Primer3
    # optimises towards 60 C under whatever conditions it is given - so the
    # two runs cannot be compared primer by primer. What must hold is that
    # when the design conditions ARE Na+-only, the Tm Primer3 reports lands
    # exactly on tm_na, and that under PCR conditions it reads higher. This
    # is why tm_na survives the removal of its column: nothing else shows
    # that the salt settings are really reaching Primer3.
    _, a = run("PLUSGENE", hot)
    _, b = run("PLUSGENE", cold)
    for x in amp(b, "1")["pairs"]:
        assert x["f_tm"] == epb.tm_na(x["f_seq"]) and x["r_tm"] == epb.tm_na(x["r_seq"]), \
            f'Na+-only design should report the Na+-only Tm, got {x["f_tm"]}'
    for x in amp(a, "1")["pairs"]:
        assert x["f_tm"] > epb.tm_na(x["f_seq"]), "PCR conditions must read higher than Na+ alone"


def test_noncoding_mane_transcript_is_refused_clearly():
    """MANE tags non-coding transcripts as MANE_Select too - XIST, H19,
    RNU4-2, TERC, RMRP, SNORD118 are all MANE Select and all have no
    Translation. Picking one blindly made build_model die on
    KeyError: 'Translation' instead of saying what was wrong."""
    class NonCoding(FakeEnsembl):
        def gene(self, sym):
            g = super().gene(sym)
            for t in g["Transcript"]:
                t.pop("Translation")
            return g
    try:
        epb.build_model(NonCoding(), "PLUSGENE", None, 100, with_seq=False)
    except LookupError as ex:
        assert "protein-coding" in str(ex), ex
    except KeyError as ex:                       # the bug this pins down
        raise AssertionError(f"KeyError leaked instead of a readable error: {ex}")
    else:
        raise AssertionError("a gene with no coding transcript must be refused")


def test_segdups_are_reported_in_a_stable_order():
    """Only the first three duplicates are reported, and UCSC does not promise
    an order: a rebuild once rewrote 48 gene files whose segdup set was
    identical, purely because the list came back shuffled."""
    items = [{"chromStart": 10, "chromEnd": 20, "otherChrom": "chr2",
              "otherStart": 100, "otherEnd": 200, "fracMatch": 0.957},
             {"chromStart": 10, "chromEnd": 20, "otherChrom": "chr22",
              "otherStart": 300, "otherEnd": 400, "fracMatch": 0.957},
             {"chromStart": 10, "chromEnd": 20, "otherChrom": "chr16",
              "otherStart": 500, "otherEnd": 600, "fracMatch": 0.981}]

    class Shuffled(epb.UCSC):
        def __init__(self, order):
            self._order = order
        def track(self, track, chrom, start, end):
            return [items[i] for i in self._order]

    a = Shuffled([0, 1, 2]).segdups("chr1", 1, 100)
    b = Shuffled([2, 1, 0]).segdups("chr1", 1, 100)
    c = Shuffled([1, 0, 2]).segdups("chr1", 1, 100)
    assert a == b == c, "the same duplicates must be reported in the same order"
    assert a[0]["identity"] == 98.1, "highest identity first"
    assert [d["other"] for d in a[1:]] == ["chr22:301-400", "chr2:101-200"], \
        "ties broken by the locus string, not by UCSC's whim"


# ---------------------------------------------------------------- rescue layouts
def check_pair(m, b, p=None):
    """Primers match the genome at the reported coordinates, product in range."""
    p = p or epb.Params()
    seq = genomic(b["start"], b["end"])
    if m.strand == -1:
        seq = rc(seq)
    assert len(seq) == b["product"] and p.product_min <= b["product"] <= p.product_max
    assert seq.startswith(b["f_seq"]) and seq.endswith(rc(b["r_seq"]))
    assert b["amplicon"].upper() == seq


def test_wide_window_rescue():
    """Left window of exon 2 (3' end 50-200 bp out) entirely repeat: the pair
    moves past it, still >= min_dist, still within the product range, and
    the amplicon stays OK because nothing about it is degraded."""
    rep = {"start": 7780, "end": 7955, "name": "AluY", "class": "SINE"}
    _, g0 = run("PLUSGENE", epb.Params(rescue=False), FakeUCSC(repeats=[rep]))
    assert any(f["label"] == "2" for f in g0["failures"])
    m, g = run("PLUSGENE", ucsc=FakeUCSC(repeats=[rep]))
    a = amp(g, "2")
    b = a["pairs"][0]
    assert a["layout"] == "wide" and a["status"] == "OK", a["warnings"]
    assert b["f_dist"] > 200 and b["r_dist"] >= 50 and b["f_repeat"] == 0
    check_pair(m, b)


def test_close_rescue_keeps_the_floor_and_unique_3prime_ends():
    """Repeat from 46 bp out on the left of exon 2: only a primer closer than
    min_dist fits there. They stay >= min_dist_floor, keep min_unique_3p
    unique bases at the 3' end, and the amplicon is flagged."""
    reps = [{"start": 7400, "end": 7954, "name": "L1PA2", "class": "LINE"},
            {"start": 8166, "end": 8290, "name": "AluSx", "class": "SINE"}]
    p = epb.Params()
    m, g = run("PLUSGENE", p, FakeUCSC(repeats=reps))
    a = amp(g, "2")
    assert a["layout"] == "close" and a["status"] == "CHECK"
    assert any("closer to the exon" in w for w in a["warnings"])
    for b in a["candidates"]:
        check_pair(m, b)
        assert p.min_dist_floor <= b["f_dist"] < p.min_dist and b["r_dist"] >= p.min_dist_floor
        lo, hi = epb.local_amplicon(m, b)
        assert epb.unique_3p(m, lo, lo + b["f_len"] - 1, True) >= p.min_unique_3p
        assert epb.unique_3p(m, hi - b["r_len"] + 1, hi, False) >= p.min_unique_3p


def test_split_rescue():
    """210 bp of repeat on each side of exon 5's coding part: one amplicon
    would exceed 550 bp and no primer fits near the exon, so the exon is cut
    in two. Each fragment keeps its intronic primer >= min_dist out, its inner
    primer lies inside the exon, and each inner primer plus read_margin is read
    by the other fragment, so every coding base is covered."""
    reps = [{"start": 19790, "end": 19999, "name": "AluSz", "class": "SINE"},
            {"start": 20251, "end": 20460, "name": "AluSx", "class": "SINE"}]
    p = epb.Params()
    _, g0 = run("PLUSGENE", epb.Params(rescue=False), FakeUCSC(repeats=reps))
    assert any(f["label"] == "5" for f in g0["failures"])
    m, g = run("PLUSGENE", p, FakeUCSC(repeats=reps))
    a, b = amp(g, "5a"), amp(g, "5b")
    assert a["layout"] == b["layout"] == "split" and a["fragment"] == "1/2" and b["fragment"] == "2/2"
    assert a["status"] == b["status"] == "CHECK" and any("split" in w for w in a["warnings"])
    pa, pb = a["pairs"][0], b["pairs"][0]
    check_pair(m, pa)
    check_pair(m, pb)
    assert pa["f_dist"] >= p.min_dist and pa["r_dist"] < 0          # F intronic, R inside the exon
    assert pb["f_dist"] < 0 and pb["r_dist"] >= p.min_dist          # F inside the exon, R intronic
    r_inner = pa["end"] - pa["r_len"] + 1                            # + strand: first base of 5a's R
    f_inner = pb["start"] + pb["f_len"] - 1                          # last base of 5b's F
    assert r_inner - f_inner >= p.read_margin
    cds = set(range(20000, 20251))
    assert cds <= set(range(a["target_start"], a["target_end"] + 1)) | set(range(b["target_start"], b["target_end"] + 1))
    assert not any(f["label"] == "5" for f in g["failures"])


def _segdup(chrom, strand="+"):
    return {"start": SD_START, "end": SD_END, "other": f"chr{chrom}:1-{SD_END - SD_START + 1}", "identity": 99.0,
            "other_chrom": f"chr{chrom}", "other_start": 1, "other_end": SD_END - SD_START + 1, "strand": strand}


def test_identical_copy_is_reported_as_coamplified():
    _, g = run("PLUSGENE", ucsc=FakeUCSC(segdups=[_segdup("7")]))
    a = amp(g, "5")
    b = a["pairs"][0]
    assert b["paralog"]["checked"] and not b["paralog"]["specific"]
    assert b["paralog"]["copies"][0]["f_mm3"] == [] and b["paralog"]["copies"][0]["r_mm3"] == []
    assert a["layout"] == "standard"
    assert any("likely co-amplified" in w for w in a["warnings"])


def test_paralog_specific_primers_are_found_and_preferred():
    """The copy differs at four bases near exon 5. Every ExonPrimer pair
    matches the copy, so primers ending on a difference are searched for,
    put first, and the amplicon says which primer discriminates."""
    for chrom, strand in (("9", "+"), ("8", "-")):          # direct and inverted copy
        m, g = run("PLUSGENE", ucsc=FakeUCSC(segdups=[_segdup(chrom, strand)]))
        a = amp(g, "5")
        b = a["pairs"][0]
        check_pair(m, b)
        assert a["layout"] == "paralog" and b["paralog"]["specific"], (chrom, b["paralog"])
        f_end = b["start"] + b["f_len"] - 1
        r_end = b["end"] - b["r_len"] + 1
        assert f_end in PSV or r_end in PSV                   # a 3' end sits on a difference
        c = b["paralog"]["copies"][0]
        assert (c["f_mm3"] or [99])[0] == 1 or (c["r_mm3"] or [99])[0] == 1
        assert any("Specific to this copy" in w for w in a["warnings"])
        assert a["status"] == "CHECK"                          # still in a duplication
        # the ExonPrimer pairs are kept behind it as alternatives
        assert any(x.get("layout") == "standard" for x in a["candidates"])


def test_paralog_comparison_can_be_turned_off():
    _, g = run("PLUSGENE", epb.Params(paralog=False), FakeUCSC(segdups=[_segdup("9")]))
    a = amp(g, "5")
    assert a["layout"] == "standard" and "paralog" not in a["pairs"][0]


# ---------------------------------------------------------------- gene list refresh
def test_gene_list_refresh_keeps_header_and_overrides():
    """scripts/protein_coding_genes.py: MANE Select symbols only, the header
    and transcript overrides of the current list kept, unknown symbols
    dropped unless --keep-unknown."""
    import contextlib
    import gzip
    import importlib.util
    import io
    spec = importlib.util.spec_from_file_location(
        "protein_coding_genes", Path(__file__).resolve().parents[1] / "scripts" / "protein_coding_genes.py")
    pcg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pcg)
    summary = ("#NCBI_GeneID\tEnsembl_Gene\tHGNC_ID\tsymbol\tname\tRefSeq_nuc\tRefSeq_prot\t"
               "Ensembl_nuc\tEnsembl_prot\tMANE_status\n"
               "1\tE1\tH1\tBRCA1\tx\tNM_1\tNP_1\tENST1\tENSP1\tMANE Select\n"
               "2\tE2\tH2\tPOLG\tx\tNM_2\tNP_2\tENST2\tENSP2\tMANE Select\n"
               "2\tE2\tH2\tPOLG\tx\tNM_3\tNP_3\tENST3\tENSP3\tMANE Plus Clinical\n"
               "3\tE3\tH3\tTP53\tx\tNM_4\tNP_4\tENST4\tENSP4\tMANE Select\n")
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        gz = td / "MANE.GRCh38.v9.summary.txt.gz"
        gz.write_bytes(gzip.compress(summary.encode()))
        cur = td / "genes.txt"
        cur.write_text("# header line\n#\nBRCA1  ENST00000357654\nOLDSYMBOL\nPOLG\n")
        out = td / "new.txt"
        with contextlib.redirect_stdout(io.StringIO()):
            pcg.main(["--genes", str(cur), "--out", str(out), "--summary", str(gz)])
        assert out.read_text().splitlines() == ["# header line", "#", "BRCA1  ENST00000357654", "POLG", "TP53"]
        with contextlib.redirect_stdout(io.StringIO()):
            pcg.main(["--genes", str(cur), "--out", str(out), "--summary", str(gz), "--keep-unknown"])
        assert "OLDSYMBOL" in out.read_text().splitlines()


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
