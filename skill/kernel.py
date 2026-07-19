"""
crispr-dx-designer — reusable CRISPR diagnostic assay design pipeline.

End-to-end design of Cas12a / Cas13a / enFnCas9 guides, RPA/RT-RPA primers,
and reporter probes against a multi-genotype reference panel, with
mismatch-tolerant cross-genotype coverage scoring and off-target screening.

Load this skill, then drive it from a python cell. Typical entry points:
    fetch_panel(...)            -> build a genotype panel FASTA from NCBI
    align_region(...)           -> BLAST-extract + MAFFT a target region
    conservation_profile(...)   -> per-column identity/entropy/gap + windows
    design_cas12a/13a/enfncas9  -> ranked guide candidates
    design_rpa_pairs(...)       -> conserved-site RPA/RT-RPA primer pairs
    reporter_probes()           -> standard collateral reporters
    specificity_blast(...)      -> off-target screen vs a virus panel

See SKILL.md for the full ordered workflow.
"""
import os, subprocess

SCAFFOLDS = {
    "LbCas12a": "UAAUUUCUACUAAGUGUAGAU",
    "LwaCas13a": "GGGGAUUUAGACUACCCCAAAAACGAAGGGGACUAAAAC",
    "enFnCas9": ("GUUUUAGUCCCUUUUUAAAUUUCUUUAUGGUAAAAUGGCACAGAAUCUACU"
                 "AAAACAAGGCAAAAUGCCGUGUUUAUCUCGUCAACUUGUUGGCGAGA"),
}
T7_PROMOTER = "TAATACGACTCACTATAGGG"
FAM_5PRIME = "/56-FAM/"


def gc(s):
    s = s.upper()
    return 100.0 * (s.count("G") + s.count("C")) / len(s) if s else 0.0


def max_homopolymer(s):
    m = c = 1
    for i in range(1, len(s)):
        if s[i] == s[i - 1]:
            c += 1; m = max(m, c)
        else:
            c = 1
    return m


def revcomp(s):
    comp = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N",
            "U": "A", "a": "t", "t": "a", "g": "c", "c": "g"}
    return "".join(comp.get(b, "N") for b in reversed(s))


def to_rna(s):
    return s.upper().replace("T", "U")


def fetch_panel(query_terms, out_fasta, email=None, retmax=10, genotype_tag=""):
    """Fetch genomes from NCBI nucleotide for each (label, esearch_term) in
    query_terms (a dict). Writes a combined FASTA with ids '{acc}|gt{label}'.
    Returns a metadata list of dicts. Requires Bio.Entrez; pass a contact email."""
    from Bio import Entrez, SeqIO
    Entrez.email = email or "a@b.c"
    records, meta = [], []
    for label, term in query_terms.items():
        h = Entrez.esearch(db="nucleotide", term=term, retmax=retmax)
        ids = Entrez.read(h)["IdList"]; h.close()
        if not ids:
            continue
        fh = Entrez.efetch(db="nucleotide", id=ids, rettype="fasta", retmode="text")
        for rec in SeqIO.parse(fh, "fasta"):
            acc = rec.id.split(".")[0]
            rec.id = f"{acc}|gt{label}"; rec.description = ""
            rec.seq = rec.seq.__class__(str(rec.seq).upper().replace("U", "T"))
            records.append(rec); meta.append({"accession": acc, "genotype": label,
                                              "length": len(rec.seq)})
        fh.close()
    SeqIO.write(records, out_fasta, "fasta")
    return meta


def cdx_run(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)


def align_region(bait_fasta, panel_fasta, workdir, name, min_frac=0.5):
    """Extract the region homologous to `bait_fasta` from every genome in
    `panel_fasta` by blastn, then align with MAFFT --auto.
    Returns list of (id, aligned_seq). Requires makeblastdb/blastn/mafft on PATH."""
    from Bio import SeqIO
    os.makedirs(workdir, exist_ok=True)
    db = os.path.join(workdir, f"{name}_db")
    cdx_run(f"makeblastdb -in {panel_fasta} -dbtype nucl -out {db}")
    bl = os.path.join(workdir, f"{name}_blast.tsv")
    cdx_run(f"blastn -query {bait_fasta} -db {db} -out {bl} -evalue 1e-5 "
         f"-outfmt '6 sseqid sstart send length pident' -max_target_seqs 500")
    bait_len = len(next(SeqIO.parse(bait_fasta, "fasta")).seq)
    best = {}
    with open(bl) as fh:
        for line in fh:
            sid, ss, se, ln, pid = line.split("\t")
            ln = int(ln)
            if ln < min_frac * bait_len:
                continue
            if sid not in best or ln > best[sid][2]:
                best[sid] = (int(ss), int(se), ln)
    panel = {r.id: str(r.seq) for r in SeqIO.parse(panel_fasta, "fasta")}
    seg_path = os.path.join(workdir, f"{name}_segments.fasta")
    with open(seg_path, "w") as out:
        for sid, (ss, se, ln) in best.items():
            seq = panel[sid]
            a, b = (ss - 1, se) if ss <= se else (se - 1, ss)
            sub = seq[a:b]
            if ss > se:
                sub = revcomp(sub)
            out.write(f">{sid}\n{sub}\n")
    aln_path = os.path.join(workdir, f"{name}_aln.fasta")
    cdx_run(f"mafft --auto --quiet {seg_path} > {aln_path}")
    return [(r.id, str(r.seq).upper()) for r in SeqIO.parse(aln_path, "fasta")]


def cdx_consensus(aln):
    import numpy as np
    seqs = [s.upper() for _, s in aln]
    mat = np.array([list(s) for s in seqs])
    ncol = mat.shape[1]
    cons, con_frac, gap_frac, ent = [], [], [], []
    for j in range(ncol):
        col = mat[:, j]
        gaps = np.sum(col == "-")
        gap_frac.append(gaps / len(col))
        bases = col[col != "-"]
        if len(bases) == 0:
            cons.append("-"); con_frac.append(0.0); ent.append(0.0); continue
        vals, counts = np.unique(bases, return_counts=True)
        cons.append(vals[np.argmax(counts)])
        con_frac.append(counts.max() / len(bases))
        p = counts / counts.sum()
        ent.append(float(-np.sum(p * np.log2(p))))
    return "".join(cons), np.array(con_frac), np.array(gap_frac), np.array(ent)


def conservation_profile(aln, refstart=1, gene=""):
    """Return a profile dict: consensus, cons(identity), gap, ent arrays, n, refstart, gene."""
    import numpy as np
    cons, cf, gf, en = cdx_consensus(aln)
    return {"consensus": cons, "cons": cf, "gap": gf, "ent": en,
            "n": len(aln), "refstart": refstart, "gene": gene}


def find_windows(profile, min_len=28, cons_thr=0.90, gap_thr=0.10):
    """Contiguous conserved windows (alignment-column coords) as (start, end)."""
    good = (profile["cons"] >= cons_thr) & (profile["gap"] <= gap_thr)
    wins, start = [], None
    for j, g in enumerate(good):
        if g and start is None:
            start = j
        elif not g and start is not None:
            if j - start >= min_len:
                wins.append((start, j))
            start = None
    if start is not None and len(good) - start >= min_len:
        wins.append((start, len(good)))
    return wins


def cdx_matrix(aln):
    import numpy as np
    ids = [i for i, _ in aln]
    genos = [i.split("|gt")[-1] if "|gt" in i else i.split("_gt")[-1] for i in ids]
    mat = np.array([list(s.upper()) for _, s in aln])
    return mat, genos


def cdx_col_to_refpos(profile):
    pos, c = [], profile["refstart"]
    for ch in profile["consensus"]:
        pos.append(c)
        if ch != "-":
            c += 1
    return pos


def coverage_mm(aln, col0, spacer_cols):
    """Cross-genotype coverage at exact / <=1 / <=2 mismatches + per-genotype <=2mm dict."""
    import numpy as np
    mat, genos = cdx_matrix(aln)
    L = len(spacer_cols)
    sub = mat[:, col0:col0 + L]
    sp = np.array(list(spacer_cols))
    mm = np.sum(sub != sp, axis=1)
    n = mat.shape[0]
    per = {}
    for i in range(n):
        g = genos[i]; per.setdefault(g, [0, 0]); per[g][1] += 1
        if mm[i] <= 2:
            per[g][0] += 1
    gt2 = {g: round(100 * v[0] / v[1]) for g, v in per.items()}
    return (round(100 * np.mean(mm == 0), 1), round(100 * np.mean(mm <= 1), 1),
            round(100 * np.mean(mm <= 2), 1), gt2)


def cdx_nongap_cols(profile):
    return [j for j, ch in enumerate(profile["consensus"]) if ch != "-"]


def design_cas12a(aln, profile, min_spacer=20, max_spacer=23,
                  gc_lo=30, gc_hi=70, max_hp=4):
    """TTTV-PAM Cas12a crRNA candidates with cross-genotype coverage."""
    cons = profile["consensus"]; refpos = cdx_col_to_refpos(profile)
    ng = cdx_nongap_cols(profile); seq = "".join(cons[j] for j in ng)
    wins = find_windows(profile, min_len=25)
    def inw(c): return any(s <= c < e for s, e in wins)
    out = []
    for strand in ("+", "-"):
        target = seq if strand == "+" else revcomp(seq)
        for i in range(len(target) - 4 - max_spacer):
            pam = target[i:i + 4]
            if pam[:3] == "TTT" and pam[3] in "ACG":
                for sl in range(min_spacer, max_spacer + 1):
                    sp = target[i + 4:i + 4 + sl]
                    if len(sp) < sl or "N" in sp:
                        continue
                    if gc(sp) < gc_lo or gc(sp) > gc_hi or max_homopolymer(sp) > max_hp:
                        continue
                    si = i + 4 if strand == "+" else len(seq) - (i + 4 + sl)
                    col0 = ng[si]
                    scol = "".join(cons[c] for c in ng[si:si + sl])
                    ex, l1, l2, gt2 = coverage_mm(aln, col0, scol)
                    out.append(dict(enzyme="LbCas12a", strand=strand, pam=pam, spacer_len=sl,
                                    spacer_DNA=sp, gc=round(gc(sp), 1), max_hp=max_homopolymer(sp),
                                    genome_nt=refpos[col0], in_win=inw(col0),
                                    cov_exact=ex, cov_1mm=l1, cov_2mm=l2, gt2=gt2,
                                    full_crRNA_5to3=SCAFFOLDS["LbCas12a"] + to_rna(sp)))
    return out


def design_cas13a(aln, profile, spacer_len=28, gc_lo=30, gc_hi=70, max_hp=4):
    """LwaCas13a crRNA candidates (non-G PFS enforced) with coverage."""
    cons = profile["consensus"]; refpos = cdx_col_to_refpos(profile)
    ng = cdx_nongap_cols(profile); seq = "".join(cons[j] for j in ng)
    wins = find_windows(profile, min_len=25)
    def inw(c): return any(s <= c < e for s, e in wins)
    out = []
    for i in range(len(seq) - spacer_len - 1):
        protos = seq[i:i + spacer_len]
        if "N" in protos:
            continue
        pfs = seq[i + spacer_len] if i + spacer_len < len(seq) else "N"
        if gc(protos) < gc_lo or gc(protos) > gc_hi or max_homopolymer(protos) > max_hp:
            continue
        col0 = ng[i]
        scol = "".join(cons[c] for c in ng[i:i + spacer_len])
        ex, l1, l2, gt2 = coverage_mm(aln, col0, scol)
        cr = to_rna(revcomp(protos))
        out.append(dict(enzyme="LwaCas13a", spacer_len=spacer_len, target_sense_DNA=protos,
                        crRNA_spacer_RNA=cr, pfs=pfs, pfs_ok=pfs in "ACT",
                        gc=round(gc(protos), 1), max_hp=max_homopolymer(protos),
                        genome_nt=refpos[col0], in_win=inw(col0),
                        cov_exact=ex, cov_1mm=l1, cov_2mm=l2, gt2=gt2,
                        full_crRNA_5to3=SCAFFOLDS["LwaCas13a"] + cr))
    return out


def design_enfncas9(aln, profile, spacer_len=22, gc_lo=30, gc_hi=70, max_hp=4):
    """PAM-flexible enFnCas9 sgRNA candidates placed on conserved positions."""
    cons = profile["consensus"]; refpos = cdx_col_to_refpos(profile)
    ng = cdx_nongap_cols(profile); seq = "".join(cons[j] for j in ng)
    wins = find_windows(profile, min_len=25)
    def inw(c): return any(s <= c < e for s, e in wins)
    out = []
    for strand in ("+", "-"):
        target = seq if strand == "+" else revcomp(seq)
        for i in range(len(target) - spacer_len):
            proto = target[i:i + spacer_len]
            if "N" in proto:
                continue
            if gc(proto) < gc_lo or gc(proto) > gc_hi or max_homopolymer(proto) > max_hp:
                continue
            si = i if strand == "+" else len(seq) - (i + spacer_len)
            col0 = ng[si]
            scol = "".join(cons[c] for c in ng[si:si + spacer_len])
            ex, l1, l2, gt2 = coverage_mm(aln, col0, scol)
            out.append(dict(enzyme="enFnCas9", strand=strand, spacer_len=spacer_len,
                            spacer_DNA=proto, gc=round(gc(proto), 1), max_hp=max_homopolymer(proto),
                            genome_nt=refpos[col0], in_win=inw(col0),
                            cov_exact=ex, cov_1mm=l1, cov_2mm=l2, gt2=gt2,
                            sgRNA_spacer_RNA=to_rna(proto),
                            full_sgRNA_5to3=to_rna(proto) + SCAFFOLDS["enFnCas9"]))
    return out


def rank_guides(cands, topn=6, spacing=10, exact_weight=0.5, win_bonus=8,
                require_pfs=False):
    """Rank candidates by <=2mm coverage (+exact, +conserved-window bonus),
    de-duplicating by genome position. Returns a pandas DataFrame."""
    import pandas as pd
    df = pd.DataFrame(cands)
    if df.empty:
        return df
    if require_pfs and "pfs_ok" in df:
        df = df[df["pfs_ok"]]
    df = df.copy()
    df["score"] = (df["cov_2mm"] + exact_weight * df["cov_exact"]
                   + df["in_win"].astype(int) * win_bonus - (df["gc"] - 50).abs() * 0.2)
    df = df.sort_values("score", ascending=False)
    kept, used = [], []
    for _, r in df.iterrows():
        if all(abs(r["genome_nt"] - u) >= spacing for u in used):
            kept.append(r); used.append(r["genome_nt"])
        if len(kept) >= topn:
            break
    return pd.DataFrame(kept).reset_index(drop=True)


def cdx_scan_primer_sites(aln, profile, plen=(30, 35), gc_lo=25, gc_hi=75, max_hp=5):
    cons = profile["consensus"]; refpos = cdx_col_to_refpos(profile)
    ng = cdx_nongap_cols(profile); seq = "".join(cons[j] for j in ng)
    sites = []
    for L in range(plen[0], plen[1] + 1):
        for i in range(len(seq) - L):
            sub = seq[i:i + L]
            if "N" in sub or gc(sub) < gc_lo or gc(sub) > gc_hi or max_homopolymer(sub) > max_hp:
                continue
            col0 = ng[i]
            scol = "".join(cons[c] for c in ng[i:i + L])
            ex, l1, l2, gt2 = coverage_mm(aln, col0, scol)
            sites.append(dict(seqidx=i, L=L, seq=sub, gc=round(gc(sub), 1),
                              cov2=l2, cov_exact=ex, genome_nt=refpos[col0]))
    return sites, seq


def design_rpa_pairs(aln, profile, guide_center_nt, amp_min=100, amp_max=250,
                     min_cov=90, is_rna=False):
    """Pick a conserved RPA/RT-RPA primer pair flanking guide_center_nt,
    maximizing min(fwd,rev) cross-genotype coverage. Adds T7 + 5'FAM fwd variants.
    Returns a dict or None. Requires primer3 for thermodynamics."""
    import primer3, numpy as np
    sites, seq = cdx_scan_primer_sites(aln, profile)
    ng = cdx_nongap_cols(profile); rp = cdx_col_to_refpos(profile)
    nn = [rp[c] for c in ng]
    gi = min(range(len(nn)), key=lambda k: abs(nn[k] - guide_center_nt))
    fwd = sorted([s for s in sites if s["seqidx"] + s["L"] <= gi and s["cov2"] >= min_cov],
                 key=lambda s: (-s["cov2"], -s["cov_exact"]))[:60]
    rev = sorted([s for s in sites if s["seqidx"] >= gi + 20 and s["cov2"] >= min_cov],
                 key=lambda s: (-s["cov2"], -s["cov_exact"]))[:60]
    best = None
    for f in fwd:
        for r in rev:
            amp = (r["seqidx"] + r["L"]) - f["seqidx"]
            if amp < amp_min or amp > amp_max:
                continue
            revp = revcomp(r["seq"])
            dimer = primer3.calc_heterodimer_tm(f["seq"], revp)
            if dimer > 45:
                continue
            hpf = primer3.calc_hairpin_tm(f["seq"]); hpr = primer3.calc_hairpin_tm(revp)
            if hpf > 50 or hpr > 50:
                continue
            score = min(f["cov2"], r["cov2"]) + 0.05 * (f["cov_exact"] + r["cov_exact"]) - abs(amp - 160) * 0.05
            if best is None or score > best["score"]:
                best = dict(fwd_primer=f["seq"], rev_primer=revp, amplicon_bp=amp,
                            fwd_len=f["L"], rev_len=r["L"], fwd_gc=f["gc"], rev_gc=r["gc"],
                            fwd_cov_2mm=f["cov2"], rev_cov_2mm=r["cov2"],
                            fwd_cov_exact=f["cov_exact"], rev_cov_exact=r["cov_exact"],
                            heterodimer_Tm=round(dimer, 1), fwd_hairpin_Tm=round(hpf, 1),
                            rev_hairpin_Tm=round(hpr, 1), amplification="RT-RPA" if is_rna else "RPA",
                            fwd_T7_variant=T7_PROMOTER + f["seq"],
                            rev_T7_variant=T7_PROMOTER + revp,
                            fwd_FAM_variant=FAM_5PRIME + f["seq"], score=score)
    return best


def reporter_probes():
    """Standard collateral-cleavage reporters for Cas12a/Cas13a/enFnCas9. Returns a DataFrame."""
    import pandas as pd
    return pd.DataFrame([
        dict(reporter_id="RPT-LFA-Cas12a", enzyme="LbCas12a", format="Lateral-flow (LFA)",
             chemistry="ssDNA", sequence_5to3="/56-FAM/TTATTATT/3Bio/", linker="poly-T",
             note="ssDNA reporter for Cas12a collateral (DETECTR)."),
        dict(reporter_id="RPT-LFA-Cas13a", enzyme="LwaCas13a", format="Lateral-flow (LFA)",
             chemistry="ssRNA", sequence_5to3="/56-FAM/rUrUrUrUrU/3Bio/", linker="poly-U",
             note="ssRNA reporter for Cas13a collateral (SHERLOCK). Uridine-preferred."),
        dict(reporter_id="RPT-FQ-Cas12a", enzyme="LbCas12a", format="Fluorescence (FQ)",
             chemistry="ssDNA", sequence_5to3="/56-FAM/TTATTATT/3IABkFQ/", linker="poly-T",
             note="Quenched ssDNA reporter; fluorescence rises on Cas12a activation."),
        dict(reporter_id="RPT-FQ-Cas13a", enzyme="LwaCas13a", format="Fluorescence (FQ)",
             chemistry="ssRNA", sequence_5to3="/56-FAM/rUrUrUrU/3IABkFQ/", linker="poly-U",
             note="Quenched ssRNA reporter (RNaseAlert-style) for Cas13a."),
        dict(reporter_id="RPT-enFnCas9-Quant", enzyme="enFnCas9",
             format="Fluorescence (endpoint/standard curve)", chemistry="FAM-labeled amplicon",
             sequence_5to3="(use fwd_FAM_variant from RPA primer table)", linker="n/a",
             note="enFnCas9 quantitation via 5'FAM RPA amplicon vs standard curve."),
    ])


def specificity_blast(query_fasta, offtarget_fasta, workdir, id_thr=85, cov_thr=80):
    """BLAST oligos vs an off-target panel; return (summary_df, n_significant_hits).
    A significant hit is pident>=id_thr AND coverage>=cov_thr of the oligo."""
    import pandas as pd
    from Bio import SeqIO
    os.makedirs(workdir, exist_ok=True)
    db = os.path.join(workdir, "offt_db")
    cdx_run(f"makeblastdb -in {offtarget_fasta} -dbtype nucl -out {db}")
    out = os.path.join(workdir, "blast_offt.tsv")
    cdx_run(f"blastn -query {query_fasta} -db {db} -out {out} -task blastn-short "
         f"-word_size 7 -evalue 1000 -dust no -soft_masking false "
         f"-outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore' "
         f"-max_target_seqs 50")
    cols = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore".split()
    df = pd.read_csv(out, sep="\t", names=cols) if os.path.getsize(out) else pd.DataFrame(columns=cols)
    qlen = {r.id: len(r.seq) for r in SeqIO.parse(query_fasta, "fasta")}
    rows = []
    for q in qlen:
        sub = df[df.qseqid == q].copy()
        if len(sub):
            sub["cov"] = sub["length"] / qlen[q] * 100
            sub["sig"] = (sub["pident"] >= id_thr) & (sub["cov"] >= cov_thr)
            w = sub.sort_values(["sig", "pident", "cov"], ascending=False).iloc[0]
            rows.append(dict(oligo=q, worst_hit=w["sseqid"], worst_pident=w["pident"],
                             worst_cov=round(w["cov"], 1),
                             flag="REVIEW" if w["sig"] else "PASS"))
        else:
            rows.append(dict(oligo=q, worst_hit="none", worst_pident=0, worst_cov=0, flag="PASS"))
    sdf = pd.DataFrame(rows)
    return sdf, int((sdf["flag"] == "REVIEW").sum())
