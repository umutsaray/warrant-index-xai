"""Phase 22 secondary comparison on the stored 27-feature v1 panel."""
import numpy as np
import pandas as pd
from PHASE22_ANALYSIS import ROOT, baselines, matched

rows = []
for model, stem, cert, label in [
    ("CoxPH", "cox", "coxph", "CoxPH-v2"),
    ("RSF", "rsf", "rsf", "RSF"),
    ("DeepSurv", "deepsurv", "deepsurv", "DeepSurv"),
]:
    with np.load(ROOT/f"results/phase72_{stem}/attributions_n50.npz") as z:
        features = z["features"].astype(str)
        if stem == "cox":
            active = z["active_features"].astype(str)
            source = z["source_phi"][:, :, pd.Index(features).get_indexer(active)]
            features = active
        else:
            source = z["candidate"][0]
    assert source.shape[0] == 50 and len(features) == 27
    reps = np.abs(source).mean(axis=1)
    m = reps.mean(axis=0)
    sm = np.median(m[m>0])
    _, _, base = baselines(reps,m,sm)
    a = pd.read_csv(ROOT/f"results/phase72_{cert}_certification/feature_certification.csv").set_index("feature").loc[features]
    s = pd.read_csv(ROOT/"results/phase17/PHASE17_ADIM3_V2_CERT_PRIMARY.csv")
    s = s[s.model==label].set_index("feature").loc[features]
    for wi, table, cols in [
        ("WI5-abs",a,("point_WI_ge_0_8","certified_BH_alpha_0_05","certified_BY_alpha_0_05")),
        ("WI6-scaled",s,("point_adequate6","certified_BH","certified_BY")),
    ]:
        for decision,col in zip(("point","BH","BY"),cols):
            w = table[col].to_numpy()
            for name,b in {**base,"B-es":matched(m,int(table[cols[1]].sum()))}.items():
                union = (w|b).sum()
                rows.append(dict(model=model,source_queries=source.shape[1],scale_s_m=sm,WI_rule=wi,
                                 decision=decision,baseline=name,WI_count=w.sum(),baseline_count=b.sum(),
                                 intersection=(w&b).sum(),only_WI=(w&~b).sum(),only_baseline=(b&~w).sum(),
                                 Jaccard=(w&b).sum()/union if union else np.nan))
pd.DataFrame(rows).to_csv(ROOT/"PHASE22_V1_REPLICA.csv",index=False)
