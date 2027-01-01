#!/usr/bin/env python3
"""
Detailed audit of TARGET Phase 2 cohort restricted to the 242 panel genes (Panel_242):
- Compares SNV_Negative (no somatic mutation in Panel_242) vs SNV_Positive (>=1 somatic mutation in Panel_242)
  among sequenced TARGET patients with valid EFS time.
- Reports EFS & Relapse counts, follow-up (overall & censored), 12/24/36-month KM EFS,
  Log-rank P, univariate Cox HR (95% CI), and clinical/MRD/subtype context.
"""

import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats, optimize

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
TGT_DIR = os.path.join(BASE_DIR, "all_phase2_target_2018_pub")
REF_XLSX = os.path.join(BASE_DIR, "Panel_and_WES_Target_Region_Reference.xlsx")
OUT_DIR = os.path.join(BASE_DIR, "tpm", "target_snv_neg_efs_check")
OUT_TSV = os.path.join(OUT_DIR, "TARGET_Panel242_Restricted_EFS_Detail.tsv")


def read_cbio_table(path):
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln.rstrip("\n") for ln in f if not ln.startswith("#")]
    df = pd.read_csv(pd.io.common.StringIO("\n".join(lines)), sep="\t", dtype=str)
    while len(df) > 0 and str(df.iloc[0, 0]).strip() in {"STRING", "NUMBER", "1", "9"}:
        df = df.iloc[1:].reset_index(drop=True)
    return df


def km_landmarks(t_arr, e_arr, landmarks=(12.0, 24.0, 36.0)):
    t = np.asarray(t_arr, dtype=float)
    e = np.asarray(e_arr, dtype=int)
    uniq_t = np.sort(np.unique(t[e == 1]))
    s_cur = 1.0
    var_sum = 0.0
    recs = [(0.0, 1.0, 1.0, 1.0)]
    for tau in uniq_t:
        nr = float((t >= tau).sum())
        de = float(((t == tau) & (e == 1)).sum())
        if nr > 0 and de > 0:
            s_cur *= (1.0 - de / nr)
            if nr > de:
                var_sum += de / (nr * (nr - de))
            se_log = np.sqrt(var_sum) if s_cur > 0 else 0.0
            if 0 < s_cur < 1 and se_log > 0:
                se_ll = se_log / abs(np.log(s_cur))
                ll_est = np.log(-np.log(s_cur))
                lo = float(np.exp(-np.exp(ll_est + 1.96 * se_ll)))
                hi = float(np.exp(-np.exp(ll_est - 1.96 * se_ll)))
            else:
                lo, hi = s_cur, s_cur
            recs.append((float(tau), float(s_cur), lo, hi))
    out = {}
    max_t = float(np.max(t))
    for lm in landmarks:
        if lm > max_t:
            out[lm] = "Beyond_max_fu"
        else:
            elig = [r for r in recs if r[0] <= lm]
            _, sv, lv, hv = elig[-1]
            out[lm] = f"{100.0*sv:.1f}% ({100.0*lv:.1f}-{100.0*hv:.1f}%)"
    return out


def logrank_two_sample(t_arr, e_arr, grp_arr):
    t = np.asarray(t_arr, dtype=float)
    e = np.asarray(e_arr, dtype=int)
    g = np.asarray(grp_arr, dtype=int)
    O1 = E1 = V1 = 0.0
    for tau in np.unique(t[e == 1]):
        ar = t >= tau
        nk = float(ar.sum())
        if nk <= 1:
            continue
        dk = float(((t == tau) & (e == 1)).sum())
        n1k = float((ar & (g == 1)).sum())
        d1k = float(((t == tau) & (e == 1) & (g == 1)).sum())
        O1 += d1k
        E1 += dk * (n1k / nk)
        V1 += (dk * (nk - dk) * n1k * (nk - n1k)) / (nk ** 2 * (nk - 1.0))
    if V1 <= 0:
        return np.nan, np.nan
    chi2 = ((O1 - E1) ** 2) / V1
    return float(chi2), float(stats.chi2.sf(chi2, df=1))


def cox_binary_exact(t_arr, e_arr, g_arr):
    t = np.asarray(t_arr, dtype=float)
    e = np.asarray(e_arr, dtype=int)
    g = np.asarray(g_arr, dtype=float)
    ord_i = np.argsort(t)
    ts, es, gs = t[ord_i], e[ord_i], g[ord_i]
    ev_times = np.unique(ts[es == 1])

    def neg_ll(b_vec):
        b = float(b_vec[0])
        lin = np.clip(b * gs, -15.0, 15.0)
        el = np.exp(lin)
        ll = 0.0
        for tau in ev_times:
            rk = ts >= tau
            dk = int(((ts == tau) & (es == 1)).sum())
            ll += float(np.sum(lin[(ts == tau) & (es == 1)])) - dk * np.log(max(float(np.sum(el[rk])), 1e-15))
        return -ll

    opt = optimize.minimize(neg_ll, [0.0], method="BFGS")
    bh = float(opt.x[0])
    el = np.exp(np.clip(bh * gs, -15.0, 15.0))
    info = 0.0
    for tau in ev_times:
        dk = int(((ts == tau) & (es == 1)).sum())
        rk = ts >= tau
        w = el[rk]
        xr = gs[rk]
        s0 = float(np.sum(w))
        if s0 > 0:
            s1 = float(np.sum(w * xr))
            s2 = float(np.sum(w * (xr ** 2)))
            info += dk * (s2 / s0 - (s1 / s0) ** 2)
    se = 1.0 / np.sqrt(info)
    hr = float(np.exp(bh))
    lo = float(np.exp(bh - 1.96 * se))
    hi = float(np.exp(bh + 1.96 * se))
    pw = float(2.0 * stats.norm.sf(abs(bh / se)))
    return hr, f"[{lo:.3f}, {hi:.3f}]", pw


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    pat_df = read_cbio_table(os.path.join(TGT_DIR, "data_clinical_patient.txt"))
    smp_df = read_cbio_table(os.path.join(TGT_DIR, "data_clinical_sample.txt"))
    mut_df = read_cbio_table(os.path.join(TGT_DIR, "data_mutations.txt"))

    pat_df["PATIENT_ID"] = pat_df["PATIENT_ID"].astype(str).str.strip()
    smp_df["PATIENT_ID"] = smp_df["PATIENT_ID"].astype(str).str.strip()
    smp_df["SAMPLE_ID"] = smp_df["SAMPLE_ID"].astype(str).str.strip()
    mut_df["Tumor_Sample_Barcode"] = mut_df["Tumor_Sample_Barcode"].astype(str).str.strip()

    seq_list_fp = os.path.join(TGT_DIR, "case_lists", "cases_sequenced.txt")
    seq_samples = set()
    if os.path.exists(seq_list_fp):
        with open(seq_list_fp) as f:
            for ln in f:
                if ln.startswith("case_list_ids:"):
                    seq_samples = {x.strip() for x in ln.split(":", 1)[1].split() if x.strip()}

    smp_to_pat = dict(zip(smp_df["SAMPLE_ID"], smp_df["PATIENT_ID"]))
    mut_df["PATIENT_ID"] = mut_df["Tumor_Sample_Barcode"].map(smp_to_pat).fillna(
        mut_df["Tumor_Sample_Barcode"].apply(lambda x: "-".join(x.split("-")[:3]) if len(x.split("-")) >= 3 else x)
    )
    mut_df["GENE_UP"] = mut_df["Hugo_Symbol"].astype(str).str.strip().str.upper()

    if seq_samples:
        seq_pats = set(smp_df.loc[smp_df["SAMPLE_ID"].isin(seq_samples), "PATIENT_ID"])
        if not seq_pats:
            seq_pats = {("-".join(s.split("-")[:3]) if len(s.split("-")) >= 3 else s) for s in seq_samples}
    else:
        seq_pats = set(smp_df["PATIENT_ID"])

    ref_s1 = pd.read_excel(REF_XLSX, sheet_name="1_Panel_242_Gene_List", header=2)
    g_col = next((c for c in ref_s1.columns if "gene" in c.lower()), None)
    panel_genes = {str(x).strip().upper() for x in ref_s1[g_col].dropna()}

    p242_mut = mut_df[mut_df["PATIENT_ID"].isin(seq_pats) & mut_df["GENE_UP"].isin(panel_genes)].copy()
    mut_cnt_p242 = p242_mut.groupby("PATIENT_ID").size().rename("Panel242_Mut_Count")
    top_genes_p242 = p242_mut["GENE_UP"].value_counts().head(12).to_dict()

    df = pat_df.copy()
    df["DAYS_TO_EVENT_NUM"] = pd.to_numeric(df["DAYS_TO_EVENT"], errors="coerce")
    df["EFS_MONTHS"] = df["DAYS_TO_EVENT_NUM"] / 30.4375
    fe = df["FIRST_EVENT"].fillna("").astype(str).str.strip()
    fe_low = fe.str.lower()
    df["EFS_EVENT"] = np.where(
        (fe == "") | (fe_low.isin(["na", "nan", "censored", "none", "no event", "alive"])),
        0,
        1,
    )
    df["IS_RELAPSE"] = (fe_low == "relapse").astype(int)

    df = df[df["PATIENT_ID"].isin(seq_pats) & df["DAYS_TO_EVENT_NUM"].notna() & (df["DAYS_TO_EVENT_NUM"] > 0)].copy()
    df = df.merge(mut_cnt_p242, left_on="PATIENT_ID", right_index=True, how="left")
    df["Panel242_Mut_Count"] = df["Panel242_Mut_Count"].fillna(0).astype(int)
    df["SNV_Neg_P242"] = (df["Panel242_Mut_Count"] == 0).astype(int)

    smp_meta = smp_df.groupby("PATIENT_ID").agg(
        Subtypes=("MOLECULAR_SUBTYPE", lambda s: ",".join(sorted({str(x).strip() for x in s if pd.notna(x) and str(x).strip() != ""}))),
        Sample_Types=("SAMPLE_ID", lambda s: ",".join(sorted({x.split("-")[-1] if "-" in str(x) else str(x) for x in s}))),
    ).reset_index()
    df = df.merge(smp_meta, on="PATIENT_ID", how="left")

    print("=== PANEL_242 RESTRICTED MUTATION SUMMARY (IN SEQUENCED EFS COHORT) ===")
    print(f"Total Panel_242 mutations in sequenced EFS patients (N={len(df)}): {int(df['Panel242_Mut_Count'].sum())} across {int((df['Panel242_Mut_Count']>0).sum())} patients")
    print(f"Top mutated Panel_242 genes in TARGET sequenced cohort: {top_genes_p242}")
    print(f"Variant_Classification counts in Panel_242: {p242_mut['Variant_Classification'].fillna('NA').value_counts().head(8).to_dict() if 'Variant_Classification' in p242_mut.columns else 'NA'}")

    rows = []
    for gv, glbl in [(1, "Panel242_SNV_Neg"), (0, "Panel242_SNV_Pos")]:
        sub = df[df["SNV_Neg_P242"] == gv]
        cens = sub[sub["EFS_EVENT"] == 0]
        lm = km_landmarks(sub["EFS_MONTHS"], sub["EFS_EVENT"])
        wbc_v = pd.to_numeric(sub["WBC"], errors="coerce").dropna()
        mrd29_v = pd.to_numeric(sub["MRD_PERCENT_DAY_29"], errors="coerce").dropna()
        mrd43_v = pd.to_numeric(sub["MRD_PERCENT_DAY_43"], errors="coerce").dropna()

        print(f"\n[{glbl}] n={len(sub)}, EFS events={int(sub['EFS_EVENT'].sum())} ({100.0*sub['EFS_EVENT'].mean():.1f}%), Relapses={int(sub['IS_RELAPSE'].sum())}")
        print(f"  Overall EFS time med [IQR]  : {sub['EFS_MONTHS'].median():.2f} [{sub['EFS_MONTHS'].quantile(0.25):.2f}-{sub['EFS_MONTHS'].quantile(0.75):.2f}] mo")
        print(f"  Censored fu time med [IQR]  : {cens['EFS_MONTHS'].median():.2f} [{cens['EFS_MONTHS'].quantile(0.25):.2f}-{cens['EFS_MONTHS'].quantile(0.75):.2f}] mo (n={len(cens)})")
        print(f"  KM EFS (12 / 24 / 36 mo)    : 12m={lm[12.0]} | 24m={lm[24.0]} | 36m={lm[36.0]}")
        print(f"  WBC med [IQR] (n={len(wbc_v)})     : {wbc_v.median():.2f} [{wbc_v.quantile(0.25):.2f}-{wbc_v.quantile(0.75):.2f}]")
        print(f"  MRD Day 29 >0 (n={len(mrd29_v)})  : {int((mrd29_v>0).sum())}/{len(mrd29_v)} ({100.0*(mrd29_v>0).mean() if len(mrd29_v)>0 else np.nan:.1f}%) | MRD Day 43 non-NA: n={len(mrd43_v)} (>0: {int((mrd43_v>0).sum())})")
        print(f"  Subtypes top                : {sub['Subtypes'].fillna('NA').value_counts().head(5).to_dict()}")

        rows.append({
            "Group": glbl,
            "N": len(sub),
            "EFS_Events": int(sub["EFS_EVENT"].sum()),
            "EFS_Event_Pct": round(100.0 * float(sub["EFS_EVENT"].mean()), 1),
            "Relapses": int(sub["IS_RELAPSE"].sum()),
            "Med_EFS_Mo": round(float(sub["EFS_MONTHS"].median()), 2),
            "Med_Censored_Fu_Mo": round(float(cens["EFS_MONTHS"].median()), 2),
            "KM_12m": lm[12.0],
            "KM_24m": lm[24.0],
            "KM_36m": lm[36.0],
            "WBC_Med": round(float(wbc_v.median()), 2) if len(wbc_v) > 0 else np.nan,
            "Day29_MRD_Pos_Rate": f"{int((mrd29_v>0).sum())}/{len(mrd29_v)}",
            "Day43_MRD_NonNA": len(mrd43_v),
        })

    chi2, p_lr = logrank_two_sample(df["EFS_MONTHS"], df["EFS_EVENT"], df["SNV_Neg_P242"])
    hr, ci_s, pw = cox_binary_exact(df["EFS_MONTHS"], df["EFS_EVENT"], df["SNV_Neg_P242"])
    print(f"\n=== PANEL_242 RESTRICTED SURVIVAL TEST (N={len(df)}, Events={int(df['EFS_EVENT'].sum())}) ===")
    print(f"  Log-rank chi2={chi2:.4f}, P={p_lr:.4f} | Cox HR={hr:.3f} (95% CI: {ci_s}), Wald P={pw:.4f}")

    pd.DataFrame(rows).to_csv(OUT_TSV, sep="\t", index=False)
    print(f"\nSaved -> {OUT_TSV}")


if __name__ == "__main__":
    main()
