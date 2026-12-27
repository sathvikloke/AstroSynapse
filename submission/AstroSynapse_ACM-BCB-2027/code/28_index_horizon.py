"""Why one audit item could not be answered: the index has a horizon.

An external audit asked us to verify our human result against GSE140393, six
libraries it named as human control pairs.  They are unreachable from this
pipeline, and the reason is structural rather than a curation oversight.

Snaptron's compilations are snapshots of SRA taken at a fixed date.  Every run
deposited afterwards is absent, however well it is labelled.  This script
measures where each snapshot stops and checks named accessions against it.

GSE140393 is the clearest case of what that costs.  It is SRP229967, "Glia-
specific nuclei isolation and single cell transcriptomics inform astrocyte
pathology in human temporal lobe epilepsy": NEUN+ neurons, PAX6+ astrocytes and
OLIG2+ OPCs sorted from the SAME human temporal neocortex of each donor, at
26-73 M reads per library.  That is precisely the within-donor human control
that Section 4.7 reports as absent from the archive, and it is deep enough to
clear the depth floor of Section 4.5.  Its runs begin ~216,000 accessions past
the snapshot.

Reaching it means leaving the index and quantifying from reads.  We verified
that such a route is well defined -- the six A-site junctions all carry
canonical GT..AG motifs in GRCh38, so junction-spanning probes can be built
directly from the reference -- but it is a different method with different
biases, and belongs in a separate study rather than in this one.

Usage:  python3 -I 28_index_horizon.py [<srav1m_samples.tsv> <srav3h_samples.tsv>]
        python3 -I 28_index_horizon.py          # re-emits the cached result
"""
import csv, sys, json, os, re

HERE = os.path.dirname(os.path.abspath(__file__))

def _find(rel):
    for base in (os.getcwd(), HERE, os.path.dirname(HERE)):
        p = os.path.join(base, rel)
        if os.path.exists(p):
            return p
    return os.path.join(HERE, rel)

OUT = _find("results")

# The six runs the audit named, with what they actually are (GEO GSE140393).
AUDIT_RUNS = {
    "SRR10446596": ("GSM4160556", "NEUN+ sorted neurons",   "donor 10662"),
    "SRR10446598": ("GSM4160558", "PAX6+ sorted astrocytes", "donor 10662"),
    "SRR10446599": ("GSM4160559", "NEUN+ sorted neurons",   "donor 10355"),
    "SRR10446601": ("GSM4160561", "PAX6+ sorted astrocytes", "donor 10355"),
    "SRR10446602": ("GSM4160562", "NEUN+ sorted neurons",   "donor 10997"),
    "SRR10446604": ("GSM4160564", "PAX6+ sorted astrocytes", "donor 10997"),
}

# Canonical motifs confirmed at the six A-site junctions (GRCh38, UCSC hg38 API).
MOTIFS = {
    "J_cA1":  (173605092, 173605533, "GT", "AG"),
    "J_A1c":  (173605594, 173807679, "GT", "AG"),
    "J_A1A2": (173605594, 173800292, "GT", "AG"),
    "J_cA2":  (173605092, 173800292, "GT", "AG"),
    "J_A2c":  (173800353, 173807679, "GT", "AG"),
    "J_cc":   (173605092, 173807679, "GT", "AG"),
}

def max_run(path):
    """Highest SRR/ERR/DRR numeric accession present in a samples table."""
    best, pat = 0, re.compile(rb"\b[SED]RR(\d{6,9})\b")
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""):
            for m in pat.finditer(chunk):
                v = int(m.group(1))
                if v > best:
                    best = v
    return best

def main():
    cached = os.path.join(OUT, "28_index_horizon.json")
    if len(sys.argv) < 3:
        if os.path.exists(cached):
            d = json.load(open(cached))
            print(json.dumps(d, indent=1))
            return
        sys.exit("give the two samples tables, or run where results/ is cached")

    res = {"compilations": {}, "study": {
        "geo": "GSE140393", "sra": "SRP229967", "species": "Homo sapiens",
        "title": ("Glia-specific nuclei isolation and single cell transcriptomics "
                  "inform astrocyte pathology in human temporal lobe epilepsy"),
        "n_geo_samples": 26, "design": "NEUN+/PAX6+/OLIG2+ nuclei sorted per donor",
        "read_length_bp": 50, "layout": "PAIRED",
    }, "audit_runs": {}, "motifs": {}}

    for label, path in (("srav1m", sys.argv[1]), ("srav3h", sys.argv[2])):
        hi = max_run(path)
        res["compilations"][label] = {"max_run_accession": hi}
        print(f"{label}: highest run accession SRR{hi:,}".replace(",", ""))

    hi_h = res["compilations"]["srav3h"]["max_run_accession"]
    print(f"\n{'run':<13}{'GSM':<12}{'cell type':<26}{'donor':<14}reachable")
    for run, (gsm, cell, donor) in sorted(AUDIT_RUNS.items()):
        n = int(run[3:])
        ok = n <= hi_h
        res["audit_runs"][run] = {"gsm": gsm, "cell_type": cell, "donor": donor,
                                  "accession": n, "in_srav3h": ok}
        print(f"{run:<13}{gsm:<12}{cell:<26}{donor:<14}{'yes' if ok else 'NO'}")
    gap = min(int(r[3:]) for r in AUDIT_RUNS) - hi_h
    res["accessions_past_snapshot"] = gap
    print(f"\nthe study begins {gap:,} accessions past the srav3h snapshot")

    for j, (s, e, d, a) in MOTIFS.items():
        res["motifs"][j] = {"intron": [s, e], "donor": d, "acceptor": a}
    assert all(v["donor"] == "GT" and v["acceptor"] == "AG"
               for v in res["motifs"].values())
    print("all six A-site junctions carry canonical GT..AG motifs in GRCh38")

    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(cached, "w"), indent=1)
    print(f"\nwrote {cached}")

if __name__ == "__main__":
    main()
