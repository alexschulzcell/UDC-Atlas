"""
additional_file_3.py -- Additional file 3 (supplementary tables) of the short report
-----------------------------------------------------------------------------
Purpose : Write the supplementary tables as one workbook. Reads result tables
          and config files only; computes nothing new.
Inputs  : <results>/06_donor_variation/06_01_persistent_donor_genes.csv
          <results>/05_dynamics/05_03_inducer_response_genes.csv
          <results>/06_donor_variation/06_03_leave_one_donor_out_{partition,persistence}.csv
          <results>/07_col2a1_igf1/07_05_single_donor_calls.csv
          <results>/07_col2a1_igf1/07_07_{fit,sigma_by_medium,validation,patient_tail,curves}.csv
          <results>/06_donor_variation/06_05_{bcv_summary,power}.csv
          config/gene_sets/inducer_response.yaml, config/params.yaml
Outputs : <results>/tables/additional_file_3.xlsx
Feeds   : Additional file 3 (sheets A-F)
Runtime : seconds
"""
import csv
import gzip
from pathlib import Path

import openpyxl
import yaml
from openpyxl.styles import Alignment, Font

REPO = Path(__file__).resolve().parents[1]
params = yaml.safe_load(open(REPO / "config" / "params.yaml", encoding="utf8"))
paths_raw = yaml.safe_load(open(REPO / "config" / "paths.yaml", encoding="utf8"))


def resolve(p):
    p = Path(p)
    return p if p.is_absolute() else (REPO / p).resolve()


RES = resolve(paths_raw["results"])
OUT = RES / "tables"
OUT.mkdir(parents=True, exist_ok=True)


def read_csv(p):
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def num(x, d=3):
    try:
        return round(float(x), d)
    except (TypeError, ValueError):
        return None


def flag(x):
    return str(x).upper() == "TRUE"


wb = openpyxl.Workbook()


def sheet(name, header, rows, widths=None, wrap=False):
    ws = wb.create_sheet(name)
    ws.append(header)
    for c in ws[1]:
        c.font = Font(bold=True)
    for r in rows:
        ws.append(r)
    ws.freeze_panes = "A2"
    for i, w in enumerate(widths or [], start=1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = w
    if wrap:
        for row in ws.iter_rows(min_row=2):
            for c in row:
                c.alignment = Alignment(wrap_text=True, vertical="top")
    return ws


# A: persistent donor genes
pg = read_csv(RES / "06_donor_variation" / "06_01_persistent_donor_genes.csv")
rows = [[r["gene"], r["top_donor"], num(r["frac_donor"]), num(r["frac_condition"]), num(r["frac_residual"]),
         num(r["mean_logcpm"], 2), flag(r["hvg"]), flag(r["responsive"]), flag(r["onoff"])] for r in pg]
rows.sort(key=lambda r: (r[1], -r[2]))
sheet("A persistent donor genes", ["gene", "top_donor", "variance_share_donor", "variance_share_medium",
      "variance_share_residual", "mean_log2_cpm", "most_variable_gene", "induction_responsive", "on_off_gene"],
      rows, [14, 10, 12, 12, 12, 12, 10, 12, 10])

# B: gene sets
ind = read_csv(RES / "05_dynamics" / "05_03_inducer_response_genes.csv")
sig = yaml.safe_load(open(REPO / "config" / "gene_sets" / "inducer_response.yaml", encoding="utf8"))["signatures"]
SETNAME = {"glucocorticoid_response": "Glucocorticoid response", "tgfb_response": "TGF-beta response",
           "bmp_response": "BMP response", "fibrous_matrix": "Fibrous-matrix proteoglycans"}
genes = {}
for r in ind:
    genes.setdefault(r["set"], []).append(r["gene"])
b = []
for k, name in SETNAME.items():
    g = list(dict.fromkeys(genes[k]))
    s = sig[k]["source"] if k in sig else \
        "Matrix proteoglycans of the induced response (project definition, not a published signature)"
    b.append(["Fig. 3c", name, len(g), " ".join(g), s])
lin = params["lineage_fidelity"]["lineages"]
b.append(["Fig. S3b", "Canonical chondrocyte genes", len(lin["chondro"]["markers"]), " ".join(lin["chondro"]["markers"]),
          "Canonical chondrocyte genes (SOX trio, cartilage matrix, hypertrophy); see Additional file 1"])
b.append(["Fig. S3b", "Canonical osteoblast genes", len(lin["osteo"]["markers"]), " ".join(lin["osteo"]["markers"]),
          "Canonical osteoblast genes; see Additional file 1"])
sheet("B gene sets", ["used_in", "gene_set", "n_genes", "genes", "source"], b, [10, 28, 8, 60, 90], wrap=True)

# C: inducer response per gene
MED = {"chondro": "chondrogenic", "osteo": "osteogenic"}
sheet("C inducer response", ["gene_set", "gene", "donor", "medium", "log2cpm_expansion", "log2fc_vs_expansion"],
      [[SETNAME[r["set"]], r["gene"], r["donor"], MED.get(r["medium"], r["medium"]), num(r["logcpm_expansion"]),
        num(r["log2fc"])] for r in ind], [28, 12, 8, 14, 18, 20])

# D: leave one donor out
GS = {"all_tested": "All expressed genes", "hvg_original": "Most variable genes",
      "hvg_reselected": "Most variable, reselected", "responsive": "Medium-responsive genes"}
part = read_csv(RES / "06_donor_variation" / "06_03_leave_one_donor_out_partition.csv")
pers = {(r["left_out"], r["gene_set"]): r
        for r in read_csv(RES / "06_donor_variation" / "06_03_leave_one_donor_out_persistence.csv")}
d = []
for r in part:
    p = pers[(r["left_out"], r["gene_set"])]
    d.append([r["left_out"], GS[r["gene_set"]], int(r["n_genes"]), num(r["median_frac_donor"]),
              num(r["median_frac_condition"]), num(r["donor_led"]), num(p["same_donor"]), num(p["other_donor"]),
              num(p["null_other"])])
sheet("D leave one donor out", ["donor_left_out", "gene_set", "n_genes", "median_variance_share_donor",
      "median_variance_share_medium", "share_donor_led", "persistence_r_same_donor", "r_other_donors",
      "r_other_donors_expected_by_centring"], d, [14, 26, 9, 16, 16, 14, 16, 14, 18])

# E: single-donor vs range calls
names = yaml.safe_load(open(REPO / "config" / "state_names.yaml", encoding="utf8"))["fates"]
sc = read_csv(RES / "07_col2a1_igf1" / "07_05_single_donor_calls.csv")
sheet("E patient calls", ["patient_sample", "state", "compared_with", "patient_share", "healthy_share",
      "called_different", "direction"],
      [[r["sample"], names.get(r["fate"], {}).get("short", r["fate"]),
        "range of D1-D4" if r["reference"] == "range" else r["reference"],
        num(r["frac"]), num(r["frac_ref"]), flag(r["different"]), r["direction"]] for r in sc],
      [18, 22, 16, 14, 14, 16, 10])

# F: how many healthy donors (donor model, simulation, gene-level power)
R7 = RES / "07_col2a1_igf1"
METRIC = {"fa_state": "false alarms per cell state (further healthy donor)",
          "fa_any": "comparisons with >= 1 false alarm (8 states)",
          "fa_two_same": "two healthy donors beyond in the same state and direction"}
RULEF = {"rule": "Fig. 4 rule (>= 5 points; n = 1 also >= 2-fold)", "strict": "any value outside the range",
         "pi": "95% prediction interval (logit scale)"}
f = []
for r in read_csv(R7 / "07_07_fit.csv"):
    if r["term"] == "sigma":
        f.append(["donor model", "donor SD on the log-ratio scale (D1-D4, transferred labels, chondrogenic)", None, None,
                  num(r["estimate"]), num(r["lo"]), num(r["hi"]), f"df {r['df']}; Bartlett p = {num(r['bartlett_p'], 2)}"])
for r in read_csv(R7 / "07_07_sigma_by_medium.csv"):
    f.append(["donor model", f"donor SD, {r['medium']} medium, {r['labels']} labels", None, None,
              num(r["sigma"]), num(r["lo"]), num(r["hi"]), f"{r['n_states']} states"])
for r in read_csv(R7 / "07_07_validation.csv"):
    f.append(["model check", "false alarms per state, observed (leave-out) vs simulated", int(r["k"]), RULEF[r["rule"]],
              num(r["simulated"]), num(r["sim_lo"]), num(r["sim_hi"]), f"observed {num(r['observed'])}"])
for r in read_csv(R7 / "07_07_patient_tail.csv"):
    f.append(["patients", f"simulated healthy donors with at least the DCN+ matrix share of {r['unit']}", None, None,
              num(r["share_healthy_at_least"], 4), num(r["lo"], 4), num(r["hi"], 4), f"patient share {num(r['frac'])}"])
for r in read_csv(R7 / "07_07_curves.csv"):
    m = r["metric"]
    if m.startswith("power_"):
        _, who, d = m.split("_")
        lab = f"simulated patient(s) detected, DCN+ matrix +{d} points ({'one patient' if who == 'one' else 'both of two patients'})"
    else:
        lab = METRIC[m]
    f.append(["simulation", lab, int(r["n"]), RULEF[r["rule"]], num(r["value"]), num(r["lo"]), num(r["hi"]), None])
bs = read_csv(RES / "06_donor_variation" / "06_05_bcv_summary.csv")
for r in bs:
    f.append(["gene level", f"common BCV, design {r['design']}", None, None, num(r["common_bcv"]), None, None,
              f"median gene-wise {num(r['median_tagwise'])}; {r['n_genes']} genes"])
for r in read_csv(RES / "06_donor_variation" / "06_05_power.csv"):
    f.append(["gene level", f"genes with 80% power, {r['fc']}-fold change, alpha {r['alpha']}", int(r["n"]),
              "donors per group", num(r["share_genes"]), None, None, f"median gene needs {num(r['median_n'], 1)}"])
sheet("F control numbers", ["block", "quantity", "n_donors", "rule", "estimate", "ci_low", "ci_high", "note"],
      f, [14, 70, 10, 40, 10, 10, 10, 34])

# README first
sd = params["col2a1_igf1"]["single_donor_comparison"]
readme = wb["Sheet"]
readme.title = "README"
for line in [
    ["Additional file 3: Supplementary tables"],
    [],
    ["Sheet", "Content"],
    ["A persistent donor genes", f"{len(pg):,} genes led by the donor (variance share >= 50%) with the same top donor "
     "in all three media and a mean CPM >= 8 (pseudobulk, 4 donors x 3 media). Variance shares from the balanced "
     "two-way partition."],
    ["B gene sets", "Gene sets of Fig. 3c (inducer response, fibrous matrix) and Fig. S3b (canonical lineage genes), "
     "with sources."],
    ["C inducer response", "Per gene, donor and induction medium: log2 CPM in expansion medium and log2 fold change "
     "vs expansion medium (pseudobulk). Backs Fig. 3c."],
    ["D leave one donor out", "Variance partition and persistence with all donors (none) and with each donor left "
     "out (Fig. 1d ticks, Fig. S2)."],
    ["E patient calls", f"COL2A1 patient samples vs single healthy donors and vs the four-donor range (difference "
     f">= {sd['min_pp']} percentage points and >= {sd['min_fold']}-fold against one donor; >= {sd['min_pp']} points "
     "outside the min-max range against four). Backs Fig. 4b, c and Fig. S4."],
    ["F control numbers", "How many healthy donors, given the donor variation of this atlas. Donor model "
     "(logistic-normal: state means, one donor SD on the log-ratio scale, fitted to D1-D4), its check against the "
     "observed leave-out false alarms, Monte Carlo estimates with 95% parametric-bootstrap intervals for 1-20 "
     "controls, and gene-level power from the donor BCV (pseudobulk, edgeR). Backs Fig. S5."],
    [],
    ["IDs", "D1-D4 healthy donors; P1, P2 COL2A1 patients. Media: expansion, chondrogenic, osteogenic."],
]:
    readme.append(line)
readme["A1"].font = Font(bold=True, size=12)
for c in readme[3]:
    c.font = Font(bold=True)
readme.column_dimensions["A"].width = 26
readme.column_dimensions["B"].width = 120
wb.save(OUT / "additional_file_3.xlsx")
print("wrote", OUT / "additional_file_3.xlsx")
