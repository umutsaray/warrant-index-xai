"""Phase 22 point reconstruction from stored attribution arrays."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent
V3 = ROOT / "phase21_reviewer1/v3"
LOCAL = ROOT / "results/phase21_v3"
COMP = ["F", "S", "U", "G_claim", "R"]
METRICS = ["point_adequate", "certified_BH", "certified_BY"]
MODELS = {"CoxPH-v3": ("cox", (7, 4, 4)), "RSF-v3": ("rsf", (30, 14, 14)),
          "DeepSurv-v3": ("deepsurv", (0, 0, 0))}

spec = importlib.util.spec_from_file_location("phase22_shared", ROOT / "experiments/12_rsf_certification.py")
shared = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shared)
pilot = shared.load_module("08_certification_pilot.py", "phase22_pilot")


def points(phi, ref, a, b, u, eta):
    imp = np.abs(phi).mean(axis=2)
    f = 1 - np.minimum(1, np.abs((phi - ref) / a)) ** 2
    lo, hi = pilot.importance_ci(phi, shared.CALIBRATION["alpha_U"])
    s = pilot.pair_losses(phi, np.arange(65), a)
    r = pilot.order_pair_losses(imp, np.arange(65), eta)
    g_m = 1 - np.minimum(1, np.abs((imp[1] - imp[0]).mean(axis=0)) / b)
    ordered = np.sort(phi.mean(axis=1), axis=1)
    g_s = 1 - np.minimum(1, np.abs(ordered[1] - ordered[0]) / a).mean(axis=0)
    return np.column_stack([
        f.mean(axis=(1, 2)).min(axis=0),
        (1 - s.sum(axis=(-2, -1)) / (50 * 49)).min(axis=0),
        (1 - np.minimum(1, (hi-lo)/u)).mean(axis=1).min(axis=0),
        np.minimum(g_m, g_s),
        (1 - r.sum(axis=(-2, -1)) / (50 * 49)).min(axis=0),
    ])


def validate():
    saved = pd.read_csv(V3 / "secondary_fourcell_features.csv")
    measured = pd.read_csv(ROOT / "phase21_reviewer1/PHASE21_ADIM7_04_CERTIFIED_FEATURES.csv")
    for model, (stem, counts) in MODELS.items():
        with np.load(LOCAL / f"{stem}_attributions_n50.npz") as data:
            phi, ref, features = data["candidate"], data["reference"], data["features"].astype(str)
        assert phi.shape == ref.shape == (2, 50, 12, 65) and len(set(features)) == 65
        reps = np.abs(phi[0]).mean(axis=1)
        m = reps.mean(axis=0)
        sm = np.median(m[m > 0])
        q = np.abs(phi[0]).max(axis=(0, 1))
        official = pd.read_csv(V3 / f"{model.lower().replace('-', '_')}_feature_certification.csv").set_index("feature").loc[features]
        abs_points = points(phi, ref, **{k: shared.CALIBRATION[k] for k in ("a", "b", "u", "eta")})
        scaled_points = points(phi, ref, sm, sm, 6*sm, sm)
        n = np.minimum(1, np.abs(phi).mean(axis=2)/(.25*sm)).mean(axis=1).min(axis=0)
        np.testing.assert_allclose(abs_points, official[COMP], atol=1e-12, rtol=0, err_msg=model)
        assert tuple(official[METRICS].sum()) == counts
        known = measured[measured.model == model].set_index("feature")
        mm = pd.Series(m, index=features).loc[known.index]
        np.testing.assert_allclose(mm, known.M_j, atol=1e-12, rtol=0, err_msg=model)
        print(model, "M_j checked", len(known), "max difference", max(abs(mm-known.M_j), default=0))
        cells = {}
        for tolerance, base in [("absolute_v1", abs_points), ("scaled_v2_k1_rho1", scaled_points)]:
            for index in ("WI5", "WI6"):
                cell = saved[(saved.model == model) & (saved.tolerance == tolerance) & (saved["index"] == index)].set_index("feature").loc[features]
                vals = base if index == "WI5" else np.column_stack([base,n])
                wi = vals.min(axis=1)
                np.testing.assert_allclose(wi, cell.WI, atol=1e-12, rtol=0, err_msg=f"{model} {tolerance} {index}")
                np.testing.assert_allclose(sm, cell.scale_s_m, atol=1e-12, rtol=0)
                np.testing.assert_array_equal(wi >= .8, cell.point_adequate)
                binding = cell.bottleneck.eq("N")
                np.testing.assert_allclose(n[binding], cell.WI[binding], atol=1e-12, rtol=0)
                cells[tolerance,index] = (cell, base)
        yield model, features, reps, m, sm, q, n, cells



def baselines(reps, m, sm):
    rank = np.argsort(np.argsort(-reps, axis=1, kind="stable"), axis=1, kind="stable")
    k = {i: (rank < i).mean(axis=0) for i in (5,10,20)}
    sd = reps.std(axis=0, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        snr = m / sd
    large = m >= sm
    rules = {"B0": large, **{f"B1_K{i}": large & (v >= .8) for i,v in k.items()},
             "B2": large & (snr >= 3)}
    return k, snr, rules


def matched(m, count):
    return np.argsort(np.argsort(-m, kind="stable"), kind="stable") < count


def main():
    counts, overlaps, only_wi, only_base, ranks = [], [], [], [], []
    for model, features, reps, m, sm, q, n, cells in list(validate()):
        k, snr, rules = baselines(reps, m, sm)
        counts.extend(dict(model=model, rule=name, point=mask.sum()) for name,mask in rules.items())
        rules = {name: rules[name] for name in ("B1_K10","B2")}
        info = pd.DataFrame(dict(feature=features, block=np.where(np.char.startswith(features,"rna_"),"RNA","clinical"),
                                 m_j=m, scale_s_m=sm, K5=k[5], K10=k[10], K20=k[20], SNR=snr, Q_j=q, N=n))
        info["block_m_rank"] = info.groupby("block").m_j.rank(ascending=False,method="first").astype(int)
        absolute, abs_points = cells["absolute_v1","WI5"]
        for tolerance,index,label in [("absolute_v1","WI5","WI5-abs"),("scaled_v2_k1_rho1","WI5","WI5-scaled"),
                                      ("scaled_v2_k1_rho1","WI6","WI6-scaled")]:
            cell, point = cells[tolerance,index]
            counts.append(dict(model=model,rule=label,**dict(zip(("point","BH","BY"),cell[METRICS].sum()))))
            detail = info.assign(**dict(zip(COMP,point.T)), WI=cell.WI.to_numpy(), binding=cell.bottleneck.to_numpy())
            for metric,decision in zip(METRICS,("point","BH","BY")):
                w = cell[metric].to_numpy()
                for baseline,b in {**rules,"B-es":matched(m,int(cell.certified_BH.sum()))}.items():
                    key = dict(model=model,WI_rule=label,decision=decision,baseline=baseline)
                    union = (w|b).sum()
                    overlaps.append(dict(**key,intersection=(w&b).sum(),only_WI=(w&~b).sum(),
                                         only_baseline=(b&~w).sum(),Jaccard=(w&b).sum()/union if union else np.nan,
                                         WI_unexercised=(w&(q==0)).sum(),
                                         baseline_omits_WI_unexercised=(w&~b&(q==0)).sum()))
                    for mask, records in [(w&~b,only_wi),(b&~w,only_base)]:
                        for j in np.flatnonzero(mask):
                            row = dict(**key,**detail.iloc[j].to_dict())
                            if records is only_wi:
                                misses = []
                                if baseline == "B-es":
                                    misses.append("outside magnitude top-k")
                                else:
                                    if m[j]<sm: misses.append("m_j < s_m")
                                    if baseline=="B1_K10" and k[10][j]<.8: misses.append("K10 < 0.8")
                                    if baseline=="B2" and not snr[j]>=3: misses.append("SNR < 3 or undefined")
                                row.update(WI_reason="point WI >= 0.8" if decision=="point" else f"{decision} q <= 0.05",
                                           baseline_reason="; ".join(misses), absolute_point_pass=absolute.point_adequate.iloc[j])
                            records.append(row)
        wi6 = cells["scaled_v2_k1_rho1","WI6"][0].WI
        pairs = {"WI_m":(absolute.WI,m),"WI6_m":(wi6,m),"WI_R":(absolute.WI,abs_points[:,4]),
                 **{f"WI_K{i}":(absolute.WI,v) for i,v in k.items()}}
        ranks.extend(dict(model=model,pair=name,spearman=spearmanr(*pair).statistic) for name,pair in pairs.items())
    for name,records in [("BASELINE_COUNTS",counts),("OVERLAP",overlaps),("ONLY_WI",only_wi),
                         ("ONLY_BASELINE",only_base),("RANK_AGREEMENT",ranks)]:
        pd.DataFrame(records).to_csv(ROOT/f"PHASE22_{name}.csv",index=False)


if __name__ == "__main__":
    main()
