# Program 48: HyPhy validation of the step12 per-subgenus global dN/dS (Figure 5D).
# Run:  py.exe -3.12 48_step12_hyphy_validation.py                  (full run: builds NJ trees, runs HyPhy SLAC + MG94, writes both csvs)
#   or  py.exe -3.12 48_step12_hyphy_validation.py --write-inputs-only   (only writes the 11 NJ tree files and prints the exact HyPhy commands)
#   or  py.exe -3.12 48_step12_hyphy_validation.py --parse-only DIR      (no HyPhy needed: reads existing SLAC/MG94 .json files from DIR and writes the csvs; use this with Datamonkey downloads)
# Needs in the same folder: step12_codon_aln_<subgenus>.fasta (11 files, from step12b), step12_codon_columns_<subgenus>.csv (from step12b), step12_subgenus_summary.csv (from step12b; optional, only for the counting_dN_dS column)
# Needs packages: biopython.  NO other pip packages.
# Needs external program: HyPhy (command "hyphy"). This script does not install HyPhy and cannot run it from pip.
#   How to get HyPhy:
#     (a) Easiest on Windows: install WSL once, then inside WSL:  conda install -c bioconda hyphy   (or: micromamba install -c bioconda hyphy). Then run THIS script inside WSL with python3 in this same folder (Windows drives appear under /mnt/c/...).
#     (b) Native Windows HyPhy binary: availability varies by release; if you have hyphy.exe, pass it:  py.exe -3.12 48_step12_hyphy_validation.py --hyphy "C:\path\to\hyphy.exe"
#     (c) No install at all: upload each step12_codon_aln_<subgenus>.fasta to https://www.datamonkey.org/slac (it builds its own tree), download each result JSON, rename them <subgenus>.slac.json into one folder, then run this script with --parse-only THATFOLDER. (Datamonkey gives SLAC only; the MG94 columns will be blank.)
# Outputs: <subgenus>.nwk (11 NJ trees), <subgenus>.slac.json, <subgenus>.mg94.json, step12_hyphy_validation.csv, step12_hyphy_slac_sites_of_interest.csv
# Check (printed): a table of the 11 subgenera. The SLAC and MG94 columns must be far below 1 everywhere (at most about 0.15). On the 4 Dec 2026 reference run the values were: SLAC 0.035 to 0.152, MG94 0.023 to 0.115. Tegacovirus may differ slightly from the reference csv if your step12 alignment has n=30 (the reference used n=24); every other row should match the reference to the third decimal.
import json, os, re, shutil, subprocess, sys, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
SGS = ["Buldecovirus", "Duvinacovirus", "Embecovirus", "Igacovirus", "Merbecovirus", "Minunacovirus",
       "Nobecovirus", "Pedacovirus", "Sarbecovirus", "Setracovirus", "Tegacovirus"]
SITES = [41, 116, 117, 145]
FITMG94_URL = "https://raw.githubusercontent.com/veg/hyphy-analyses/master/FitMG94/FitMG94.bf"


def arg(flag, default=None):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else default


def readfa(p):
    d, name = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"):
            name = l[1:].split()[0]; d[name] = ""
        elif l:
            d[name] += l
    return d


def nj_tree(fasta, out_nwk):
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
    from Bio import Phylo
    nt = readfa(fasta); ids = list(nt); n = len(ids)
    dm = [[0] * (j + 1) for j in range(n)]
    for a in range(n):
        for b in range(a):
            x, y = nt[ids[a]], nt[ids[b]]
            dm[a][b] = sum(u != v for u, v in zip(x, y)) / len(x)
    t = DistanceTreeConstructor().nj(DistanceMatrix(ids, dm)); t.root_at_midpoint()
    Phylo.write(t, out_nwk, "newick")


def find_hyphy():
    h = arg("--hyphy") or shutil.which("hyphy") or shutil.which("HYPHYMP") or shutil.which("hyphy.exe")
    return h


def find_slac_bf(hyphy):
    c = arg("--slac-bf")
    if c: return c
    cands = []
    if hyphy:
        base = os.path.dirname(os.path.dirname(os.path.abspath(hyphy)))
        cands.append(os.path.join(base, "share", "hyphy", "TemplateBatchFiles", "SelectionAnalyses", "SLAC.bf"))
    cands += [os.path.join(HERE, "SLAC.bf")]
    for c in cands:
        if os.path.exists(c): return c
    return None


def libpath_from(slac_bf):
    # SLAC.bf sits in <libpath>/TemplateBatchFiles/SelectionAnalyses/SLAC.bf
    p = os.path.abspath(slac_bf)
    return os.path.dirname(os.path.dirname(os.path.dirname(p))) + os.sep


def get_fitmg94_bf():
    c = arg("--fitmg94-bf")
    if c: return c
    local = os.path.join(HERE, "FitMG94.bf")
    if os.path.exists(local): return local
    print("FitMG94.bf not found locally; downloading the official copy from github.com/veg/hyphy-analyses ...")
    urllib.request.urlretrieve(FITMG94_URL, local)
    print("  saved", local)
    return local


def run(cmd, logpath):
    with open(logpath, "w") as lf:
        r = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise SystemExit("HyPhy failed; see " + logpath + "\nCommand was: " + " ".join(cmd))


def parse_slac(jpath):
    d = json.load(open(jpath))
    omega = d["fits"]["Global MG94xREV"]["Rate Distributions"]["non-synonymous/synonymous rate ratio for *test*"][0][0]
    return omega, d


def parse_mg94(jpath):
    d = json.load(open(jpath))
    fit = d["fits"]["Standard MG94"]
    est = fit["Rate Distributions"]["non-synonymous/synonymous rate ratio"]
    ci = fit["Confidence Intervals"]["non-synonymous/synonymous rate ratio"]
    return round(est, 4), round(ci["LB"], 4), round(ci["UB"], 4)


def site_rows(d, sg):
    cols = {}
    cf = os.path.join(HERE, "step12_codon_columns_%s.csv" % sg)
    import csv as _csv
    for r in _csv.DictReader(open(cf)):
        cols[int(r["codon_in_alignment_file"])] = int(r["SARS2_Mpro_position"])
    rows = d["MLE"]["content"]["0"]["by-site"]["AVERAGED"]
    out = []
    for i, row in enumerate(rows):
        if cols.get(i + 1) in SITES:
            out.append((sg, cols[i + 1], int(row[2]), int(row[3]), round(row[7], 3), round(row[8], 4), round(row[9], 4)))
    return out


def main():
    if "--write-inputs-only" in sys.argv:
        for sg in SGS:
            f = os.path.join(HERE, "step12_codon_aln_%s.fasta" % sg)
            if os.path.exists(f):
                nj_tree(f, os.path.join(HERE, "%s.nwk" % sg)); print("wrote %s.nwk" % sg)
        print("\nNow run HyPhy SLAC on each pair (Linux/WSL/conda):")
        print('  hyphy LIBPATH=<env>/share/hyphy/ <env>/share/hyphy/TemplateBatchFiles/SelectionAnalyses/SLAC.bf --alignment step12_codon_aln_<subgenus>.fasta --tree <subgenus>.nwk --output <subgenus>.slac.json')
        print("or upload the .fasta files to https://www.datamonkey.org/slac and use --parse-only on the downloaded JSONs (rename them <subgenus>.slac.json).")
        return

    hyphy = None if "--parse-only" in sys.argv else find_hyphy()
    slac_bf = fitmg94_bf = libpath = None
    pdir = arg("--parse-only") or HERE
    if "--parse-only" not in sys.argv:
        if not hyphy:
            raise SystemExit("HyPhy not found. See the header of this script for the three ways to get it (WSL+conda / --hyphy / Datamonkey + --parse-only).")
        slac_bf = find_slac_bf(hyphy)
        if not slac_bf:
            raise SystemExit("SLAC.bf not found next to the hyphy binary; pass it with --slac-bf.")
        libpath = libpath_from(slac_bf)
        try:
            fitmg94_bf = get_fitmg94_bf()
        except Exception as e:
            print("WARNING: FitMG94.bf unavailable (%s); MG94 columns will be blank." % e)
        print("hyphy:", hyphy, "\nSLAC.bf:", slac_bf)

    import csv
    counting = {}
    sc = os.path.join(HERE, "step12_subgenus_summary.csv")
    if os.path.exists(sc):
        for r in csv.DictReader(open(sc)):
            counting[r["subgenus"]] = r["dN_dS_global"]

    val_rows, site_out = [], []
    for sg in SGS:
        sj = os.path.join(pdir, "%s.slac.json" % sg)
        mj = os.path.join(pdir, "%s.mg94.json" % sg)
        if "--parse-only" not in sys.argv:
            fa = os.path.join(HERE, "step12_codon_aln_%s.fasta" % sg)
            nwk = os.path.join(HERE, "%s.nwk" % sg)
            nj_tree(fa, nwk)
            run([hyphy, "LIBPATH=" + libpath, slac_bf, "--alignment", fa, "--tree", nwk, "--output", sj], os.path.join(HERE, sg + ".slac.log"))
            if fitmg94_bf:
                run([hyphy, "LIBPATH=" + libpath, fitmg94_bf, "--type", "global", "--alignment", fa, "--tree", nwk, "--output", mj], os.path.join(HERE, sg + ".mg94.log"))
        if not os.path.exists(sj):
            print("WARNING: %s missing, skipping %s" % (sj, sg)); continue
        omega, d = parse_slac(sj)
        est = lo = hi = ""
        if os.path.exists(mj):
            est, lo, hi = parse_mg94(mj)
        val_rows.append((sg, counting.get(sg, ""), round(omega, 4), est, lo, hi))
        try:
            site_out += site_rows(d, sg)
        except FileNotFoundError:
            print("WARNING: step12_codon_columns_%s.csv missing; site table incomplete for %s" % (sg, sg))

    with open(os.path.join(HERE, "step12_hyphy_validation.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["subgenus", "counting_dN_dS", "hyphy_slac_mg94xrev", "hyphy_fitmg94_global", "fitmg94_ci_lo", "fitmg94_ci_hi"])
        w.writerows(val_rows)
    with open(os.path.join(HERE, "step12_hyphy_slac_sites_of_interest.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["subgenus", "mpro_position", "S_changes", "N_changes", "dN_minus_dS", "slac_p_positive", "slac_p_negative"])
        w.writerows(site_out)

    print("\nsubgenus       counting   SLAC   MG94 (95% CI)")
    for sg, c, o, e, lo, hi in val_rows:
        ci = ("%.4f-%.4f" % (lo, hi)) if lo != "" else "-"
        print("%-14s %-10s %-7.4f %-7s %s" % (sg, c, o, ("%.4f" % e) if e != "" else "-", ci))
    slac_max = max(o for _, _, o, *_ in val_rows)
    print("\nmax SLAC value: %.4f (must be far below 1). Reference run 4 Dec 2026: SLAC 0.035-0.152, MG94 0.023-0.115." % slac_max)
    print("Tegacovirus row: reference used the n=24 alignment; with your n=30 alignment a small difference is expected, everything else should match the reference csvs.")
    print("wrote step12_hyphy_validation.csv and step12_hyphy_slac_sites_of_interest.csv")


main()
