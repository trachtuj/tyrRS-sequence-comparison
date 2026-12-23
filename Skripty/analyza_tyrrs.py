"""
Sekvenční porovnání tRNA syntetáz (TyrRS: E. coli, S. cerevisiae, H. sapiens)
=============================================================================

Jeden skript pro všechna porovnání použitá v protokolu:

  1. MSA        – párové identity, shoda dvou zarovnání (Clustal Omega × MAFFT),
                  poloha motivů třídy I a reziduí vázajících tyrosin
  2. Predikce   – načtení JPred4 (HTML výstup) a NetSurfP-3.0 (JSON výstup),
                  zastoupení H/E/C, shoda prediktorů, neuspořádané úseky
  3. DSSP       – referenční sekundární struktura z PDB (gemmi + PyDSSP),
                  namapovaná na sekvence z UniProtu (Biopython)
  4. Hodnocení  – Q3 predikcí vůči DSSP, mezidruhová konzervace sekundární
                  struktury promítnutá na zarovnání
  5. Obrázek    – pruhy sekundární struktury (DSSP / JPred / NetSurfP)
                  na zarovnání Clustal Omega

Struktura projektu (skript leží ve složce Skripty, ostatní cesty se odvozují od ní):

  Projekt/
  ├── Skripty/            analyza_tyrrs.py, Pipfile, Pipfile.lock
  ├── Data/               <UniProt>_EColi|Yeast|HSapiens.fasta, tyrtRNA_EColi|Yeast|HSapiens.cif
  └── Output/
      ├── MSA/            ClustalOmega_output.aln-fasta, MAFFT_output.aln-fasta
      ├── SecStrucPrediction/
      │   ├── JPred/JPred <Org>/JPred <Org>.html
      │   └── NetSurf/NetSurf <Org>/NetSurf <Org>.json
      └── Analyza/        (vytvoří skript: obrázek a textový výstup)

Instalace:   pipenv install            (ve složce Skripty)
Použití:     pipenv run python analyza_tyrrs.py

Testováno: Python 3.13, numpy 2.5, matplotlib 3.11, Biopython 1.89,
gemmi 0.7.5, pydssp 0.9.2.
"""
import itertools
import json
import re
from pathlib import Path

import numpy as np

# --------------------------------------------------------------------------
# Konfigurace: názvy souborů ve složce data/ a anotace z UniProtKB
# --------------------------------------------------------------------------
ORGS = ["ECOLI", "YEAST", "HUMAN"]
LABEL = {"ECOLI": "E. coli", "YEAST": "S. cerevisiae", "HUMAN": "H. sapiens"}
SUFFIX = {"ECOLI": "EColi", "YEAST": "Yeast", "HUMAN": "HSapiens"}   # přípona v názvech souborů
# identifikace sekvence v hlavičce FASTA zarovnání (stačí jedno z obou)
MSA_ID = {"ECOLI": ("SYY_ECOLI", "P0AGJ9"), "YEAST": ("SYYC_YEAST", "P36421"),
          "HUMAN": ("SYYC_HUMAN", "P54577")}
PDB_CHAIN = {"ECOLI": "A", "YEAST": "X", "HUMAN": "A"}               # 1VBN, 2DLC, 5THL

# Cesty: kořen projektu = nadřazená složka složky Skripty
PROJECT = Path(__file__).resolve().parent.parent
DATA = PROJECT / "Data"
OUTPUT = PROJECT / "Output"
FILES = {
    "clustal": OUTPUT / "MSA" / "ClustalOmega_output.aln-fasta",
    "mafft": OUTPUT / "MSA" / "MAFFT_output.aln-fasta",
    "jpred": {o: OUTPUT / "SecStrucPrediction" / "JPred" / f"JPred {SUFFIX[o]}" / f"JPred {SUFFIX[o]}.html"
              for o in ORGS},
    "netsurfp": {o: OUTPUT / "SecStrucPrediction" / "NetSurf" / f"NetSurf {SUFFIX[o]}" / f"NetSurf {SUFFIX[o]}.json"
                 for o in ORGS},
    "cif": {o: DATA / f"tyrtRNA_{SUFFIX[o]}.cif" for o in ORGS},
}
RESULTS = OUTPUT / "Analyza"          # sem se uloží obrázek a textový výstup

# Motivy a vazebná místa podle UniProtKB (číslování podle UniProt sekvence)
MOTIFS = {  # (začátek, konec) v sekvenci E. coli
    "HIGH": (42, 51),
    "KMSKS": (235, 239),
    "GGxDQ": (197, 201),
}
TYR_SITES = {"ECOLI": [37, 175, 179], "YEAST": [43, 170, 174, 177, 192],
             "HUMAN": [39, 166, 170, 173, 188]}

# β-vlákna Rossmannova foldu podle DSSP (UniProt číslování), pro vyznačení v obrázku
ROSSMANN = {
    "β1": {"ECOLI": (35, 40), "YEAST": (41, 46), "HUMAN": (37, 42)},
    "β2": {"ECOLI": (67, 72), "YEAST": (72, 77), "HUMAN": (68, 73)},
    "β3": {"ECOLI": (122, 124), "YEAST": (120, 123), "HUMAN": (115, 119)},
    "β4": {"ECOLI": (194, 198), "YEAST": (185, 189), "HUMAN": (181, 185)},
    "β5": {"ECOLI": (221, 225), "YEAST": (212, 216), "HUMAN": (208, 212)},
}
# C-koncové úseky mimo společné jádro, vyznačené v obrázku pod řádky organismu
FIG_DOMAINS = [("ECOLI", 357, 414, "doména S4"),
               ("YEAST", 348, 394, "neuspořádaný C-konec"),
               ("HUMAN", 364, 468, "doména EMAP-II")]

CORE_END_ECOLI = 340          # homologní jádro = rezidua 1–340 TyrRS z E. coli
JPRED_PX_PER_RESIDUE = 9      # šířka jednoho rezidua v SVG grafice JPred4

# Úseky pro hodnocení neuspořádanosti / C-koncových domén (UniProt číslování)
REGIONS = [("ECOLI", 357, 414, "doména S4"),
           ("YEAST", 348, 394, "C-konec (NLS)"),
           ("HUMAN", 339, 363, "linker"),
           ("HUMAN", 364, 468, "doména EMAP-II")]


# --------------------------------------------------------------------------
# Pomocné funkce
# --------------------------------------------------------------------------
def read_fasta_msa(path):
    """Načte zarovnání ve FASTA; vrací {ORG: zarovnaný řetězec}."""
    seqs, key = {}, None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line.startswith(">"):
            key = next((o for o, ids in MSA_ID.items() if any(i in line for i in ids)), None)
            if key:
                seqs[key] = ""
        elif key:
            seqs[key] += line
    return seqs


def read_uniprot_fasta(org):
    """Sekvence z UniProtu ve složce Data (soubor *_<Org>.fasta, např. P0AGJ9_EColi.fasta)."""
    hits = sorted(DATA.glob(f"*_{SUFFIX[org]}.fasta"))
    if not hits:
        raise FileNotFoundError(f"Ve složce {DATA} chybí FASTA soubor *_{SUFFIX[org]}.fasta")
    lines = hits[0].read_text(encoding="utf-8").splitlines()
    return "".join(l.strip() for l in lines if l and not l.startswith(">"))


def residue_to_column(aln):
    """{ORG: {číslo rezidua (od 1): index sloupce}}"""
    out = {}
    for org, s in aln.items():
        n, m = 0, {}
        for col, ch in enumerate(s):
            if ch != "-":
                n += 1
                m[n] = col
        out[org] = m
    return out


def aligned_pairs(aln):
    """Množina párů reziduí, která zarovnání klade do stejného sloupce."""
    counters = {o: 0 for o in aln}
    pairs = set()
    for col in range(len(next(iter(aln.values())))):
        present = {}
        for o in aln:
            if aln[o][col] != "-":
                counters[o] += 1
                present[o] = counters[o]
        for a, b in itertools.combinations(sorted(present), 2):
            pairs.add((a, present[a], b, present[b]))
    return pairs


def identity(s1, s2):
    """Identita = identické pozice / pozice bez mezery v obou sekvencích."""
    cols = [(a, b) for a, b in zip(s1, s2) if a != "-" and b != "-"]
    same = sum(a == b for a, b in cols)
    return 100 * same / len(cols), len(cols)


def project(aln_seq, per_residue):
    """Promítne řetězec stavů (1 znak / reziduum) na sloupce zarovnání."""
    out, k = [], 0
    for ch in aln_seq:
        if ch == "-":
            out.append(" ")
        else:
            out.append(per_residue[k])
            k += 1
    return out


def composition(ss):
    ss = [c for c in ss if c in "HE-"]
    return {k: 100 * ss.count(k) / len(ss) for k in "HE-"}


# --------------------------------------------------------------------------
# 1) Porovnání MSA
# --------------------------------------------------------------------------
def compare_msa():
    msas = {"Clustal Omega": read_fasta_msa(FILES["clustal"]),
            "MAFFT L-INS-i": read_fasta_msa(FILES["mafft"])}
    for name, aln in msas.items():
        missing = [o for o in ORGS if o not in aln]
        if missing:
            raise ValueError(f"{name}: v zarovnání chybí sekvence {missing} (kontroluj hlavičky FASTA)")
    print("\n=== 1) VÍCENÁSOBNÉ ZAROVNÁNÍ ===")
    for name, aln in msas.items():
        print(f"\n{name} (délka zarovnání {len(aln['ECOLI'])})")
        for a, b in itertools.combinations(ORGS, 2):
            pid, n = identity(aln[a], aln[b])
            print(f"  {LABEL[a]:>14} – {LABEL[b]:<14} identita {pid:5.1f} %  ({n} zarovnaných pozic)")

    # shoda zarovnání: kolik párů reziduí oba programy zarovnaly k sobě
    p1, p2 = (aligned_pairs(a) for a in msas.values())
    print("\nShoda Clustal Omega × MAFFT (páry reziduí zarovnané shodně):")
    for a, b in itertools.combinations(sorted(ORGS), 2):
        s1 = {p for p in p1 if p[0] == a and p[2] == b}
        s2 = {p for p in p2 if p[0] == a and p[2] == b}
        print(f"  {LABEL[a]:>14} – {LABEL[b]:<14} {len(s1 & s2)} / {len(s2)} "
              f"({100 * len(s1 & s2) / len(s2):.0f} %)")

    # motivy a rezidua vázající tyrosin
    for name, aln in msas.items():
        r2c = residue_to_column(aln)
        c2r = {o: {c: r for r, c in m.items()} for o, m in r2c.items()}
        print(f"\nMotivy – {name}:")
        for mot, (x, y) in MOTIFS.items():
            cols = [r2c["ECOLI"][i] for i in range(x, y + 1)]
            print(f"  {mot:<6}" + "  ".join(f"{LABEL[o]}: {''.join(aln[o][c] for c in cols)}" for o in ORGS))
        print("  Rezidua vázající Tyr (UniProt) – na co jsou zarovnána:")
        for o in ORGS:
            for r in TYR_SITES[o]:
                c = r2c[o][r]
                hits = [f"{LABEL[t]} {aln[t][c]}{c2r[t].get(c, '-')}" for t in ORGS if t != o]
                print(f"    {LABEL[o]} {aln[o][c]}{r}  ->  " + ", ".join(hits))
    return msas


# --------------------------------------------------------------------------
# 2) Načtení predikcí
# --------------------------------------------------------------------------
def read_jpred_html(path):
    """Z HTML výstupu JPred4 vytáhne sekvenci a řádek 'jnetpred'.

    JPred kreslí predikci jako SVG: červený obdélník (helix, třída st12)
    a zelený obdélník se šipkou (vlákno, třída st13) v řádku y=43.
    Pozice se převádí na rezidua podle šířky 9 px na reziduum.
    Pokud máš k dispozici textový výstup JPred (*.jnet), je spolehlivější
    vzít řádek 'jnetpred:' přímo z něj.
    """
    html = Path(path).read_text(encoding="utf-8")
    body = html.split('<div class="align">')[1]
    seq = "".join(re.findall(r"<text x=\d+ y=11 class=st4>([A-Z])</text>", body))
    ss = ["-"] * len(seq)
    px = JPRED_PX_PER_RESIDUE
    for x, w, cls in re.findall(r"<rect x=(\d+) y=43 width=(\d+) height=\d+ class=(st12|st13)", html):
        x, w = int(x), int(w)
        start = round((x - 4 if cls == "st12" else x) / px) + 1   # helix má zaoblené konce
        end = round((x + w + 4) / px)                              # vlákno má šipku 4 px
        for i in range(start, end + 1):
            ss[i - 1] = "H" if cls == "st12" else "E"
    return seq, "".join(ss)


def read_netsurfp_json(path):
    """NetSurfP-3.0 JSON: sekvence, Q3 (H/E/C) a neuspořádanost."""
    d = json.loads(Path(path).read_text(encoding="utf-8"))[0]
    return d["seq"], "".join(d["q3"]).replace("C", "-"), d["disorder"]


def predictions():
    pred = {}
    print("\n=== 2) PREDIKCE SEKUNDÁRNÍ STRUKTURY ===")
    for o in ORGS:
        uni = read_uniprot_fasta(o)
        s1, jp = read_jpred_html(FILES["jpred"][o])
        s2, ns, dis = read_netsurfp_json(FILES["netsurfp"][o])
        assert s1 == uni, f"{o}: sekvence ve výstupu JPred se liší od UniProt FASTA"
        assert s2 == uni, f"{o}: sekvence ve výstupu NetSurfP se liší od UniProt FASTA"
        pred[o] = {"seq": s1, "JPred": jp, "NetSurfP": ns, "disorder": dis}
        cj, cn = composition(jp), composition(ns)
        agree = 100 * sum(a == b for a, b in zip(jp, ns)) / len(jp)
        print(f"  {LABEL[o]:<14} {len(s1)} aa | JPred H/E/C {cj['H']:.0f}/{cj['E']:.0f}/{cj['-']:.0f} % | "
              f"NetSurfP H/E/C {cn['H']:.0f}/{cn['E']:.0f}/{cn['-']:.0f} % | shoda {agree:.1f} %")
    print("\nVybrané úseky (průměrná neuspořádanost NetSurfP; zastoupení H/E/C):")
    for o, x, y, name in REGIONS:
        d = pred[o]["disorder"][x - 1:y]
        cj, cn = composition(pred[o]["JPred"][x - 1:y]), composition(pred[o]["NetSurfP"][x - 1:y])
        print(f"  {LABEL[o]:<14} {x}–{y} {name:<16} disorder {np.mean(d):.2f} | "
              f"JPred {cj['H']:.0f}/{cj['E']:.0f}/{cj['-']:.0f} % | NetSurfP {cn['H']:.0f}/{cn['E']:.0f}/{cn['-']:.0f} %")
    return pred


# --------------------------------------------------------------------------
# 3) DSSP z experimentálních struktur
# --------------------------------------------------------------------------
def dssp_reference(pred):
    import gemmi
    import pydssp
    from Bio import Align

    aligner = Align.PairwiseAligner(mode="global", open_gap_score=-10,
                                    extend_gap_score=-0.5, end_gap_score=0)
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")

    ref = {}
    print("\n=== 3) DSSP (PyDSSP) ===")
    for o in ORGS:
        path, chain_id = FILES["cif"][o], PDB_CHAIN[o]
        fname = path.name
        st = gemmi.read_structure(str(path))
        coords, seq = [], ""
        for res in st[0][chain_id]:
            info = gemmi.find_tabulated_residue(res.name)
            if info is None or not info.is_amino_acid():
                continue                                    # ligandy, voda, nukleotidy
            try:
                coords.append([res[a][0].pos.tolist() for a in ("N", "CA", "C", "O")])
            except (IndexError, RuntimeError):
                continue                                    # neúplná páteř
            seq += info.one_letter_code.upper()
        ss = "".join(pydssp.assign(np.array(coords, dtype=float), out_type="c3"))

        full = pred[o]["seq"]                               # UniProt sekvence
        aln = aligner.align(full, seq)[0]
        r = ["?"] * len(full)                               # ? = nevymodelováno
        mism = 0
        for (s1, e1), (s2, e2) in zip(*aln.aligned):
            for i, j in zip(range(s1, e1), range(s2, e2)):
                r[i] = ss[j]
                mism += full[i] != seq[j]
        ref[o] = "".join(r)
        missing = [i + 1 for i, c in enumerate(ref[o]) if c == "?"]
        ranges = []
        for i in missing:
            if ranges and i == ranges[-1][1] + 1:
                ranges[-1][1] = i
            else:
                ranges.append([i, i])
        comp = composition(ref[o])
        print(f"  {LABEL[o]:<14} {fname} řetězec {chain_id}: {len(seq)} reziduí, záměn vůči UniProt {mism}, "
              f"H/E/C {comp['H']:.0f}/{comp['E']:.0f}/{comp['-']:.0f} %")
        print(f"  {'':<14} nevymodelováno: " + ", ".join(f"{a}–{b}" if a != b else f"{a}" for a, b in ranges))
    return ref


# --------------------------------------------------------------------------
# 4) Q3 a mezidruhová konzervace sekundární struktury
# --------------------------------------------------------------------------
def evaluate(pred, ref, aln, aln_name):
    print("\n=== 4) HODNOCENÍ ===")
    print("Q3 vůči DSSP (jen vymodelovaná rezidua):")
    for o in ORGS:
        idx = [i for i, c in enumerate(ref[o]) if c != "?"]
        line = f"  {LABEL[o]:<14} n={len(idx)}"
        for tool in ("JPred", "NetSurfP"):
            p = pred[o][tool]
            q3 = 100 * sum(p[i] == ref[o][i] for i in idx) / len(idx)
            rec_e = 100 * sum(p[i] == "E" == ref[o][i] for i in idx) / max(1, sum(ref[o][i] == "E" for i in idx))
            line += f" | {tool} Q3 {q3:.1f} % (záchyt vláken {rec_e:.0f} %)"
        print(line)

    core = residue_to_column(aln)["ECOLI"][CORE_END_ECOLI]
    print(f"\nKonzervace sekundární struktury v homologním jádru (sloupce 1–{core + 1} zarovnání {aln_name}):")
    sources = {"DSSP": lambda o: ref[o], "NetSurfP": lambda o: pred[o]["NetSurfP"],
               "JPred": lambda o: pred[o]["JPred"]}
    for name, get in sources.items():
        P = {o: project(aln[o], get(o)) for o in ORGS}
        parts = []
        for a, b in itertools.combinations(ORGS, 2):
            cols = [c for c in range(core + 1) if P[a][c] not in " ?" and P[b][c] not in " ?"]
            same = sum(P[a][c] == P[b][c] for c in cols)
            parts.append(f"{LABEL[a]}–{LABEL[b]} {100 * same / len(cols):.1f} %")
        print(f"  {name:<9} " + " | ".join(parts))


# --------------------------------------------------------------------------
# 5) Obrázek: pruhy sekundární struktury na zarovnání
# --------------------------------------------------------------------------
def plot_ss(pred, ref, aln, aln_name, out):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    colors = {"H": "#d62728", "E": "#1f77b4", "-": "#e6e6e6", " ": "white", "?": "#9e9e9e"}
    rows = []
    for o in ORGS:
        for tool in ("DSSP", "JPred", "NetSurfP"):
            per_res = ref[o] if tool == "DSSP" else pred[o][tool]
            rows.append((f"{LABEL[o]} – {tool}", project(aln[o], per_res)))
    ncol = len(aln["ECOLI"])

    fig, ax = plt.subplots(figsize=(16, 4.8))
    r2c_all = residue_to_column(aln)
    # β-vlákna Rossmannova foldu: světlé svislé pruhy přes všechny řádky
    for name, rr in ROSSMANN.items():
        cols = [r2c_all[o][i] for o, (x, y) in rr.items() for i in (x, y)]
        c0, c1 = min(cols), max(cols) + 1
        ax.axvspan(c0, c1, color="#1f77b4", alpha=0.12, lw=0)
        ax.text((c0 + c1) / 2, len(rows) + 0.9, name, ha="center", fontsize=9, color="#1f77b4", fontweight="bold")
    bottom_y = {}
    for r, (label, track) in enumerate(rows):
        y = len(rows) - 1 - r - (r // 3) * 0.9           # mezera mezi organismy
        bottom_y[ORGS[r // 3]] = y
        for col, ch in enumerate(track):
            ax.add_patch(plt.Rectangle((col, y), 1, 0.8, color=colors[ch], lw=0))
        ax.text(-5, y + 0.4, label, ha="right", va="center", fontsize=8)
    r2c = residue_to_column(aln)["ECOLI"]
    for mot, (x, y) in MOTIFS.items():
        c = r2c[x]
        ax.axvline(c, color="black", lw=0.6, ls=":")
        ax.text(c + 2, len(rows) + 0.2, mot, ha="left", fontsize=8)
    # C-koncové domény: čára pod řádky daného organismu
    for o, x, y, name in FIG_DOMAINS:
        c0, c1 = r2c_all[o][x], r2c_all[o][y] + 1
        yy = bottom_y[o] - 0.2
        ax.plot([c0, c1], [yy, yy], color="black", lw=1.2)
        ax.text((c0 + c1) / 2, yy - 0.45, name, ha="center", fontsize=8)
    # hranice společného jádra (E. coli 1–CORE_END_ECOLI)
    core = r2c[CORE_END_ECOLI]
    ax.axvline(core + 1, color="black", lw=1.4)
    ax.text(core + 3, len(rows) + 0.2, f"konec společného jádra (E. coli {CORE_END_ECOLI})",
            ha="left", fontsize=8, fontweight="bold")
    ax.set_xlim(0, ncol)
    ax.set_ylim(-2.6, len(rows) + 1.7)
    ax.set_yticks([])
    ax.set_xlabel(f"pozice v zarovnání {aln_name}")
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.legend(handles=[Patch(color=colors["H"], label="α-helix"), Patch(color=colors["E"], label="β-vlákno"),
                       Patch(color=colors["-"], label="ostatní"), Patch(color=colors["?"], label="nevymodelováno")],
              loc="upper right", ncol=4, fontsize=8, frameon=False, bbox_to_anchor=(1, 1.1))
    fig.tight_layout()
    path = Path(out) / "sekundarni_struktura_na_MSA.png"
    fig.savefig(path, dpi=200)
    print(f"\nObrázek uložen: {path}")


# --------------------------------------------------------------------------
class Tee:
    """Vypisuje současně do konzole i do souboru."""
    def __init__(self, *streams):
        self.streams = streams

    def write(self, text):
        for st in self.streams:
            st.write(text)

    def flush(self):
        for st in self.streams:
            st.flush()


def main():
    import sys
    # konzole ve Windows nemusí umět všechny znaky (např. β)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    RESULTS.mkdir(parents=True, exist_ok=True)
    with open(RESULTS / "vystup_analyzy.txt", "w", encoding="utf-8") as log:
        original = sys.stdout
        sys.stdout = Tee(original, log)
        try:
            print(f"Projekt: {PROJECT}")
            msas = compare_msa()
            pred = predictions()
            ref = dssp_reference(pred)
            # Pro promítnutí sekundární struktury se používá zarovnání Clustal Omega,
            # které správně zarovnává rezidua kapsy vázající tyrosin (viz krok 1).
            ref_aln = "Clustal Omega"
            evaluate(pred, ref, msas[ref_aln], ref_aln)
            plot_ss(pred, ref, msas[ref_aln], ref_aln, RESULTS)
            print(f"Textový výstup uložen: {RESULTS / 'vystup_analyzy.txt'}")
        finally:
            sys.stdout = original


if __name__ == "__main__":
    main()
