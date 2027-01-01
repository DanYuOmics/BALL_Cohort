#!/usr/bin/env python3
"""
Step 98 (code_nc112): Single-Purpose Read-Only Audit of Day 46 Dual MRD Definitions,
Denominators (Clinical_105 vs. Panel_87), Risk Strata (including NA), and KM Failure Rates.
"""

import os
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
SUB_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_subclone_summary.tsv")


def classify_modality(series):
    """Map raw MRD strings into explicit 'Positive', 'Negative', or 'Untested/Missing'."""
    s = series.astype("string").str.strip()
    out = pd.Series("Untested/Missing", index=s.index, dtype="object")
    out.loc[s.str.startswith("Positive", na=False)] = "Positive"
    out.loc[s.str.startswith("Negative", na=False)] = "Negative"
    return out


def km_cumulative_failure(time_arr, event_arr, eval_months=(24.0, 36.0, 48.0)):
    """Compute Kaplan-Meier cumulative failure probability 1 - S(t) and Greenwood 95% CI."""
    valid = np.isfinite(time_arr) & np.isfinite(event_arr)
    t = np.asarray(time_arr[valid], dtype=float)
    e = np.asarray(event_arr[valid], dtype=int)
    if len(t) == 0:
        return {m: "N/A" for m in eval_months}
    unique_event_times = np.sort(np.unique(t[e == 1]))
    res = {}
    for m in eval_months:
        s_curr = 1.0
        greenwood_sum = 0.0
        for tau in unique_event_times:
            if tau > m:
                break
            at_risk = float((t >= tau).sum())
            d_tau = float(((t == tau) & (e == 1)).sum())
            if at_risk > 0:
                s_curr *= (1.0 - d_tau / at_risk)
                if at_risk > d_tau:
                    greenwood_sum += d_tau / (at_risk * (at_risk - d_tau))
        fail_pct = 100.0 * (1.0 - s_curr)
        se_s = s_curr * np.sqrt(greenwood_sum)
        ci_low = max(0.0, 100.0 * (1.0 - min(1.0, s_curr + 1.96 * se_s)))
        ci_high = min(100.0, 100.0 * (1.0 - max(0.0, s_curr - 1.96 * se_s)))
        res[m] = f"{fail_pct:.1f}% ({ci_low:.1f}-{ci_high:.1f}%)"
    return res


def main():
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    assert len(clin) == 105 and clin["Patient_ID"].is_unique

    sub87 = pd.read_csv(SUB_TSV, sep="\t")
    panel_ids = set(sub87["Sample_ID"].astype(str).str.strip())
    assert len(panel_ids) == 87

    clin["In_Panel_87"] = np.where(clin["Patient_ID"].isin(panel_ids), "Panel_87 (n=87)", "No_Panel (n=18)")
    clin["Flow_Clean"] = classify_modality(clin["MRD_Flow"])
    clin["VDJ_Clean"] = classify_modality(clin["MRD_VDJ"])
    clin["EFS_Event"] = pd.to_numeric(clin["Event"], errors="coerce").fillna(0).astype(int)
    clin["EFS_Month_Num"] = pd.to_numeric(clin["EFS_Month"], errors="coerce")
    clin["Outcome_Class"] = np.where(
        clin["EFS_Event"] == 0,
        "Continuous_CR",
        np.where(clin["Relapse_Status"].astype(str).str.strip() == "Relapsed", "True_Relapse", "NonRelapse_Mortality"),
    )

    # Definition A (Any-Available Rule):
    #   - Dual_MRD_Pos: Flow == Positive OR VDJ == Positive
    #   - Dual_MRD_Neg: No Positive AND at least one modality is Negative
    #   - Both_Untested: Both Flow and VDJ are Untested/Missing
    clin["Dual_MRD_DefA_AnyAvail"] = np.where(
        (clin["Flow_Clean"] == "Positive") | (clin["VDJ_Clean"] == "Positive"),
        "Dual_MRD_Pos",
        np.where(
            (clin["Flow_Clean"] == "Negative") | (clin["VDJ_Clean"] == "Negative"),
            "Dual_MRD_Neg",
            "Both_Untested",
        ),
    )

    # Definition B (Strict Dual-Tested Negative Rule):
    #   - Dual_MRD_Pos: Flow == Positive OR VDJ == Positive
    #   - Strict_Both_Neg: BOTH Flow == Negative AND VDJ == Negative
    #   - SingleMod_Neg_OtherUntested: One Negative and the other Untested/Missing
    clin["Dual_MRD_DefB_Strict"] = np.where(
        (clin["Flow_Clean"] == "Positive") | (clin["VDJ_Clean"] == "Positive"),
        "Dual_MRD_Pos",
        np.where(
            (clin["Flow_Clean"] == "Negative") & (clin["VDJ_Clean"] == "Negative"),
            "Strict_Both_Neg",
            np.where(
                (clin["Flow_Clean"] == "Negative") | (clin["VDJ_Clean"] == "Negative"),
                "SingleMod_Neg_OtherUntested",
                "Both_Untested",
            ),
        ),
    )

    print("=========================================================================")
    print("1. FLOW x VDJ MODALITY CROSSTAB IN FULL COHORT (n = 105)")
    print("=========================================================================")
    print(pd.crosstab(clin["Flow_Clean"], clin["VDJ_Clean"], margins=True, margins_name="Total_105"))

    print("\n=========================================================================")
    print("2. FLOW x VDJ MODALITY CROSSTAB IN PANEL_87 SUBCOHORT (n = 87)")
    print("=========================================================================")
    p87 = clin[clin["Patient_ID"].isin(panel_ids)]
    print(pd.crosstab(p87["Flow_Clean"], p87["VDJ_Clean"], margins=True, margins_name="Total_87"))

    print("\n=========================================================================")
    print("3. RECONCILIATION OF n=73 vs n=93 DENOMINATORS (Def A vs Def B)")
    print("=========================================================================")
    print("[By Cohort Subset - Definition A (Any-Available Neg)]:")
    print(pd.crosstab(clin["In_Panel_87"], clin["Dual_MRD_DefA_AnyAvail"], margins=True))
    print("\n[By Cohort Subset - Definition B (Strict Both-Tested Neg)]:")
    print(pd.crosstab(clin["In_Panel_87"], clin["Dual_MRD_DefB_Strict"], margins=True))

    print("\n=========================================================================")
    print("4. ALL 13 EFS EVENTS ACROSS MODALITY & COHORT DEFINITIONS")
    print("=========================================================================")
    ev13 = clin[clin["EFS_Event"] == 1][
        [
            "Patient_ID", "In_Panel_87", "Clinical_Risk_Group", "Flow_Clean", "VDJ_Clean",
            "Dual_MRD_DefA_AnyAvail", "Dual_MRD_DefB_Strict", "Outcome_Class", "EFS_Month_Num", "Blina_Used", "HSCT"
        ]
    ].sort_values(by=["Dual_MRD_DefA_AnyAvail", "Outcome_Class", "EFS_Month_Num"])
    print(ev13.to_string(index=False))

    print("\n=========================================================================")
    print("5. FULL BREAKDOWN OF DUAL MRD-NEGATIVE (Def A, n=93) BY CLINICAL RISK GROUP (dropna=False)")
    print("=========================================================================")
    mrd_neg93 = clin[clin["Dual_MRD_DefA_AnyAvail"] == "Dual_MRD_Neg"].copy()
    mrd_neg93["Risk_Clean"] = mrd_neg93["Clinical_Risk_Group"].fillna("Missing/NA").astype(str).str.strip()

    rows_r = []
    for r_lbl, gdf in mrd_neg93.groupby("Risk_Clean", dropna=False):
        n_tot = len(gdf)
        n_efs = int(gdf["EFS_Event"].sum())
        n_rel = int((gdf["Outcome_Class"] == "True_Relapse").sum())
        n_nrm = int((gdf["Outcome_Class"] == "NonRelapse_Mortality").sum())
        km_efs = km_cumulative_failure(gdf["EFS_Month_Num"].values, gdf["EFS_Event"].values, (24.0, 36.0, 48.0))
        km_rel = km_cumulative_failure(gdf["EFS_Month_Num"].values, (gdf["Outcome_Class"] == "True_Relapse").astype(int).values, (24.0, 36.0, 48.0))
        rows_r.append({
            "Clinical_Risk_Group": r_lbl,
            "Dual_MRD_Neg_N": n_tot,
            "In_Panel87_N": int((gdf["In_Panel_87"] == "Panel_87 (n=87)").sum()),
            "Strict_Both_Neg_N": int((gdf["Dual_MRD_DefB_Strict"] == "Strict_Both_Neg").sum()),
            "Crude_EFS_Events": f"{n_efs}/{n_tot} ({100*n_efs/n_tot:.1f}%)",
            "Crude_True_Relapse": f"{n_rel}/{n_tot} ({100*n_rel/n_tot:.1f}%)",
            "Crude_NRM": f"{n_nrm}/{n_tot} ({100*n_nrm/n_tot:.1f}%)",
            "KM_36m_EFS_Fail": km_efs[36.0],
            "KM_48m_EFS_Fail": km_efs[48.0],
            "KM_48m_Relapse_Fail": km_rel[48.0],
        })
    print(pd.DataFrame(rows_r).to_string(index=False))

    # Inspect the missing/NA Clinical_Risk_Group patients if any exist
    na_risk = mrd_neg93[mrd_neg93["Risk_Clean"] == "Missing/NA"]
    if len(na_risk) > 0:
        print(f"\n[Inspect Missing/NA Clinical_Risk_Group Patients in Dual MRD- (n={len(na_risk)})]:")
        risk_cols = [c for c in clin.columns if "risk" in c.lower() or "subtype" in c.lower() or "wbc" in c.lower() or "age" in c.lower()]
        print(na_risk[["Patient_ID", "In_Panel_87", "Outcome_Class", "EFS_Month_Num"] + risk_cols[:6]].to_string(index=False))


if __name__ == "__main__":
    main()
