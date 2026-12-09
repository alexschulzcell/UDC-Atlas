"""
additional_file_3.py -- Additional file 3 (supplementary tables) of the short report
-----------------------------------------------------------------------------
Purpose : Write the supplementary tables as one workbook. Reads result tables
          and config files only; computes nothing new.
Inputs  : <results>/06_donor_variation/06_01_persistent_donor_genes.csv
          <results>/05_dynamics/05_03_inducer_response_genes.csv
          <results>/06_donor_variation/06_03_leave_one_donor_out_{partition,persistence}.csv
          <results>/07_col2a1_igf1/07_05_single_donor_calls.csv
          <results>/07_col2a1_igf1/07_06_false_alarm_{curve,comparisons}.csv, 07_06_beyond_range.csv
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

# F: false alarms among healthy donors
fc = read_csv(RES / "07_col2a1_igf1" / "07_06_false_alarm_curve.csv")
RULE = {"rule": "Fig. 4 rule (>= 5 points; k = 1 also >= 2-fold)", "range": ">= 5 points beyond the range",
        "strict": "any difference (strictly outside the range)"}
f = [["summary", "observed" if r["source"] == "empirical" else "expected, 2/(k+1)", int(r["k"]), RULE[r["rule"]],
      num(r["rate_state"]), num(r["rate_any"]), None if r["n_comparisons"] in ("", "NA") else int(r["n_comparisons"]),
      None, None, None, None, None, None]
     for r in fc]
for r in read_csv(RES / "07_col2a1_igf1" / "07_06_false_alarm_comparisons.csv"):
    f.append(["healthy vs k others", r["held_out"] + " vs " + r["subset"], int(r["k"]), None, None, None, None,
              names.get(r["fate"], {}).get("short", r["fate"]), num(r["frac"]), num(r["lo"]), num(r["hi"]),
              num(r["excess_pp"], 1), flag(r["call_rule"])])
for r in read_csv(RES / "07_col2a1_igf1" / "07_06_beyond_range.csv"):
    if r["kind"] == "patient":
        f.append(["patient vs all four", r["unit"] + " vs D1+D2+D3+D4", 4, None, None, None, None,
                  names.get(r["fate"], {}).get("short", r["fate"]), num(r["frac"]), num(r["lo"]), num(r["hi"]),
                  num(abs(float(r["signed_pp"])), 1), flag(r["call"])])
sheet("F false alarms", ["block", "comparison", "k_controls", "rule", "share_states_called", "share_comparisons_any_call",
      "n_comparisons", "state", "share", "range_min", "range_max", "points_beyond_range", "called_different"],
      f, [18, 26, 10, 40, 16, 18, 12, 22, 10, 10, 10, 14, 14])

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
    ["F false alarms", "A healthy donor compared with every subset of k = 1-3 other healthy donors, per cell state "
     "(transferred labels; same rules as for the patients). Every call is a false alarm. Summary rows give the "
     "share of states called and the share of comparisons with at least one call; expected values without "
     "tolerance are 2/(k+1). Patient rows give the distance beyond the four-donor range. Backs Fig. S5."],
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
