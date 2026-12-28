"""Audit committed descriptive outputs without acquiring any EEG recordings.

Recompute participant/paired summaries from published intermediate tables,
verify cohort, source manifest and selection parity, and check CWT support
with a synthetic trace. Does not reproduce raw preprocessing or certify QC.
"""
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd

from eegstudy.config import CHANNELS, CONDITIONS
from eegstudy.epochwise_wavelets import cwt_epoch
from summarize_epochwise_psd import (
    KEYS as PSD_KEYS, METRICS as PSD_METRICS, add_matched_subset,
    band_summary,
)
from summarize_epochwise_shannon import (
    KEYS as ENT_KEYS, METRICS as ENT_METRICS, matched_subset,
    summaries as entropy_summaries, historical_compare,
)
from summarize_epochwise_wavelets import DKEY, CKEY, BASE, summaries as wave_summaries


def compare(actual, expected, key, *, rtol=2e-8, atol=2e-8):
    """CSV exports round to 9–10 significant digits; compare on explicit keys."""
    for table in (actual, expected):
        if table.duplicated(key).any():
            raise ValueError(f"Duplicate rows on {key}")
    def ordered(table):
        return table.sort_values(key).reset_index(drop=True).sort_index(axis=1)
    pd.testing.assert_frame_equal(
        ordered(actual), ordered(expected), check_dtype=False,
        check_exact=False, rtol=rtol, atol=atol,
    )


def verify(root):
    if not __debug__:
        raise RuntimeError("Run this audit without Python optimization (-O)")
    root = Path(root)
    results = root / "results"
    def load(folder, name):
        return pd.read_csv(results / folder / (name + ".csv"), dtype={"subject": str})
    folders = ("epochwise_psd", "epochwise_shannon", "epochwise_wavelets")
    p, h, w = folders
    feasibility = load("awake_context", "epochwise_spectral_feasibility")
    expected = feasibility[
        (feasibility.reference == "frozen_previous") & feasibility.all_conditions_available
    ]
    selections = load(p, "selection_audit")
    key = BASE + ["epoch_rank"]
    for f in (h, w):
        compare(load(f, "selection_audit"), selections, key)
    expected_groups = set(map(tuple, expected[BASE[:3]].to_numpy()))
    assert len(selections)==258
    assert set(map(tuple, selections[BASE[:3]].drop_duplicates().to_numpy())) == expected_groups
    for group, z in selections.groupby(BASE):
        assert len(z) == group[2] and z.guarded.all()
        assert set(z.epoch_rank) == set(range(1, group[2] + 1))
        assert (np.diff(z.sort_values("epoch_rank").start_s) >= 5).all()
        if group[1] == "buffer_outside_awake":
            assert z.strict.all()
            if group[3] != "SED":
                assert not z.training_overlap.any()
    main = selections[(selections.policy == "expanded") & (selections.epoch_budget == 4)]
    strict = selections[(selections.policy == "buffer_outside_awake") & (selections.epoch_budget == 4)]
    assert main.subject.nunique() == 6 and strict.subject.nunique() == 5

    manifest = pd.read_csv(root / "data/source_manifest.csv", dtype={"subject": str})
    assert len(manifest) == 90 and not manifest.path.duplicated().any()
    assert manifest.sha256.str.fullmatch("[0-9a-f]{64}").all()
    v = load(p, "verification")
    for f in (h, w):
        compare(load(f, "verification"), v, ["file"])
    assert len(v) == 54 and v.verified.all()
    ref = manifest[manifest.subject.isin(main.subject)].rename(columns={"path": "file"})
    ref["file"] = ref.file.map(lambda path: Path(path).name)
    compare(v[["subject", "condition", "file", "size_bytes", "sha256"]],
            ref[["subject", "condition", "file", "size_bytes", "sha256"]], ["file"])

    psd = load(p, "subject_channel_band_power")
    # The full-precision original validation uses tighter tolerances than CSV.
    assert not psd.duplicated(PSD_KEYS + ["channel"]).any()
    assert set(map(tuple, psd[BASE[:3]].drop_duplicates().to_numpy())) == expected_groups
    assert (psd[PSD_METRICS] >= 0).all().all() and np.isfinite(psd[PSD_METRICS]).all().all()
    assert set(psd.window_s)=={2.,5.}
    for _, z in psd.groupby(PSD_KEYS):
        assert set(z.channel) == set(CHANNELS) and len(z) == len(CHANNELS)
    bands = ("delta", "theta", "alpha", "gap_12_13", "beta")
    np.testing.assert_allclose(psd[[b+"_pct" for b in bands]].sum(axis=1), 100, atol=2e-6)
    np.testing.assert_allclose(psd[[b+"_uv2" for b in bands]].sum(axis=1), psd.broadband_uv2, rtol=2e-8)
    for band in bands:
        np.testing.assert_allclose(psd[band+"_pct"], 100*psd[band+"_uv2"]/psd.broadband_uv2, rtol=2e-8)
    part = add_matched_subset(psd.groupby(PSD_KEYS, as_index=False)[PSD_METRICS].mean())
    compare(part, load(p, "subject_band_power"), PSD_KEYS)
    group, paired, _ = band_summary(part)
    compare(group, load(p, "band_summary"), ["policy","epoch_budget","window_s","condition","band"])
    compare(paired, load(p, "paired_change_summary"), ["policy","epoch_budget","window_s","band","contrast"], atol=2e-6)
    for f in (h, w):
        parity = load(f, "psd_signal_parity")
        assert len(parity) == 270 and parity.match.all()
        np.testing.assert_allclose(parity.reconstructed_uv2, parity.published_uv2, rtol=1e-8, atol=1e-8)
        actual = parity[BASE + ["channel", "published_uv2"]].rename(columns={"published_uv2":"broadband_uv2"})
        compare(actual, psd[psd.window_s==5][BASE + ["channel","broadband_uv2"]], BASE + ["channel"])

    ent = load(h, "subject_channel_entropy")
    assert not ent.duplicated(ENT_KEYS + ["channel"]).any()
    assert (ent.sample_count == ent.epoch_budget*1250).all()
    assert (ent.pooled_bits <= np.log2(ent.bins)+1e-8).all()
    assert (ent[["pooled_bits","mean_epoch_bits","heterogeneity_bits"]] >= -1e-8).all().all()
    np.testing.assert_allclose(ent.pooled_bits-ent.mean_epoch_bits,ent.heterogeneity_bits,atol=2e-8)
    assert set(map(tuple, ent[BASE[:3]].drop_duplicates().to_numpy())) == expected_groups
    assert set(ent["mode"])=={"amplitude","standardized"} and set(ent.bins)=={50,100,200}
    for _, z in ent.groupby(ENT_KEYS):
        assert set(z.channel) == set(CHANNELS) and len(z) == len(CHANNELS)
    ep = matched_subset(ent.groupby(ENT_KEYS, as_index=False)[ENT_METRICS].mean())
    compare(ep,load(h,"subject_entropy"),ENT_KEYS)
    eg, epa, _ = entropy_summaries(ep)
    compare(eg,load(h,"condition_summary"),ENT_KEYS[1:])
    compare(epa,load(h,"paired_change_summary"),["policy","epoch_budget","mode","bins","contrast"])
    hj, hs = historical_compare(ep,load("historical","amplitude_entropy"))
    compare(hj,load(h,"historical_comparison_by_subject"),["subject","policy","condition"])
    compare(hs,load(h,"historical_comparison_summary"),["policy","estimator"])

    d = load(w,"subject_dwt")
    assert np.isfinite(d[["full_rms_uv","core_rms_uv"]]).all().all()
    assert (d[["full_rms_uv","core_rms_uv"]] > 0).all().all()
    for level,n in ((5,878),(6,494)):
        z=d[d.level==level]
        assert (z.core_samples==n).all()
        for component,g in z.groupby("component"):
            j=int(component[1:]); hi=250/2**j
            assert np.allclose(g.low_hz,0 if component.startswith("A") else hi/2)
            assert np.allclose(g.high_hz,hi/2 if component.startswith("A") else hi)
    dg, dp = wave_summaries(d,DKEY,["full_rms_uv","core_rms_uv"])
    compare(dg,load(w,"dwt_group_summary"),["policy","epoch_budget","condition"]+DKEY)
    compare(dp,load(w,"dwt_paired_summary"),["policy","epoch_budget","contrast"]+DKEY)
    anchor=load(w,"cwt_anchor_subject")
    assert anchor.supported.all() and (anchor.intensity_uv2>0).all()
    cg,cp=wave_summaries(anchor,CKEY,["intensity_uv2"],log_ratio=True)
    compare(cg,load(w,"cwt_anchor_summary"),["policy","epoch_budget","condition"]+CKEY)
    compare(cp,load(w,"cwt_paired_summary"),["policy","epoch_budget","contrast"]+CKEY)

    f,s,rows=cwt_epoch(np.sin(2*np.pi*10*np.arange(1250)/250))
    support=pd.DataFrame([
       dict(envelope_k=k,frequency_hz=f[i],scale=s[i],core_samples=r["core_samples"][i],
            core_cycles=r["core_cycles"][i],supported=r["supported"][i],
            full_time_bins=int(np.isfinite(r["time_mean"][i]).sum()))
       for k,r in rows.items() for i in range(len(f))
    ])
    compare(support,load(w,"frequency_support"),["envelope_k","frequency_hz"])
    curves=load(w,"cwt_curves_4epoch")
    archived=load(w,"frequency_support")
    supported=archived[archived.supported][["envelope_k","frequency_hz"]]
    for _, z in curves.groupby(["policy","condition"]):
        compare(z[["envelope_k","frequency_hz"]], supported, ["envelope_k","frequency_hz"])
    assert (curves.intensity_uv2_q25 <= curves.intensity_uv2_median).all()
    assert (curves.intensity_uv2_median <= curves.intensity_uv2_q75).all()
    reconstruct=load(w,"reconstruction_summary")
    assert reconstruct.n_transformed_electrode_epochs.sum() == 1490
    assert (reconstruct.max_error_uv <= 1e-8).all()
    ledger=load("historical/reconciliation","discrepancies")
    stats=json.loads((results/"historical/reconciliation/summary.json").read_text())
    assert len(ledger)==stats["discrepancies"]==44 and stats["compared"]==600

    print("PASS: frozen cohort, 258 selected epoch rows, 54-file manifest ledger, 270 PSD parity comparisons per downstream analysis;")
    print("PASS: PSD, Shannon, DWT and CWT anchor participant summaries, paired statistics, synthetic CWT support, historical discrepancy ledger.")
    print("Scope: published table consistency only; raw signals, per-electrode wavelets and individual PSD curves require a separate source rerun.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1])
    verify(parser.parse_args().root)
