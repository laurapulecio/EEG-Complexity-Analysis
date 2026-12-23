"""Export only compact QC summaries from the exploratory electrode/reference review."""
import argparse
import json
from pathlib import Path

import pandas as pd

from eegstudy.config import CONDITIONS
from cohort_qc_extension import EXTENSION


def aggregate(evidence, refit, baseline, out):
    out.mkdir(parents=True, exist_ok=False)
    base = pd.read_csv(baseline / "interval_sensitivity.csv", dtype={"subject": str})
    base_qc = pd.read_csv(baseline / "condition_qc.csv", dtype={"subject": str})
    summaries, channels, intervals, qc, held = [], [], [], [], []
    for sub in EXTENSION:
        folder = evidence / f"sub-{sub}"
        review = json.loads((folder / "review.json").read_text())
        result = json.loads((refit / "status" / f"sub-{sub}" / "status.json").read_text())
        if result["status"].startswith("error"):
            raise ValueError(f"Incomplete review for {sub}")
        df = pd.read_csv(folder / "channel_condition_evidence.csv", dtype={"subject": str})
        channels.append(df)
        fit = refit / "ols" / f"sub-{sub}"
        rec = refit / "residual" / f"sub-{sub}"
        base20 = base[(base.subject == sub) & (base.method == "ols") & (base.duration_s == 20)].iloc[0]
        summary = dict(subject=sub, prior_reference_excluded=";".join(review["original_reference_exclusions"]),
                       extra_sensitivity_excluded=";".join(review["proposed_sensitivity_exclusions"]),
                       target_review_holds=";".join(review["target_holds"]),
                       refit_status=result["status"],
                       both_folds_testable=result.get("both_folds_testable"),
                       heldout_rows=result.get("heldout_rows"),
                       baseline_20s_common=base20.common_start_status,
                       baseline_20s_independent=base20.independent_status)
        if (fit / "sensitivity_intervals.csv").exists():
            d = pd.read_csv(fit / "sensitivity_intervals.csv", dtype={"subject": str})
            intervals.append(d)
            summary["refit_20s_common"] = bool(d[(d.policy == "recomputed_guard") & (d.duration_s == 20)].common_start_available.iloc[0])
            summary["refit_20s_independent"] = bool(d[(d.policy == "recomputed_guard") & (d.duration_s == 20)].independent_available.iloc[0])
            dec = pd.read_csv(fit / "epoch_decisions.csv")
        else:
            summary["refit_20s_common"] = summary["refit_20s_independent"] = "not_run"
            dec = None
        summaries.append(summary)
        if (rec / "epoch_review.csv").exists():
            epochs = pd.read_csv(rec / "epoch_review.csv", keep_default_na=False)
            for cond in CONDITIONS:
                r = epochs[epochs.condition == cond]
                b = base_qc[(base_qc.subject == sub) & (base_qc.condition == cond)].iloc[0]
                q = dict(subject=sub, condition=cond,
                         baseline_initial_150_pass=int(b.full_ols_150_pass_epochs),
                         refit_initial_150_pass=int((r.max_scalp_ptp_uv <= 150).sum()),
                         baseline_guarded_epochs=b.revised_ols_guarded_ok,
                         refit_guarded_epochs=None if dec is None else int(dec[dec.condition == cond].guarded_ok.sum()),
                         refit_base_ok_epochs=result["base_ok_counts"][cond],
                         refit_technical_ok=int(r.technical_ok.sum()),
                         refit_hf_advisory=int((r.hf_advisory_channels != "").sum()),
                         refit_jump_advisory=int((r.jump_advisory_channels != "").sum()))
                qc.append(q)
        if (rec / "balanced_heldout.csv").exists():
            # Retain condition/fold diagnostics, never signal values or fitted coefficients.
            h = pd.read_csv(rec / "balanced_heldout.csv", dtype={"subject": str})
            held.append(h.drop(columns=["train_epochs", "test_epochs"]))
    pd.DataFrame(summaries).to_csv(out / "candidate_summary.csv", index=False)
    pd.concat(channels, ignore_index=True).to_csv(out / "channel_condition_evidence.csv", index=False)
    pd.concat(intervals, ignore_index=True).to_csv(out / "refit_interval_summary.csv", index=False)
    pd.DataFrame(qc).to_csv(out / "refit_condition_qc.csv", index=False)
    pd.concat(held, ignore_index=True).to_csv(out / "heldout_summary.csv", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--evidence-root", type=Path, required=True)
    p.add_argument("--refit-root", type=Path, required=True)
    p.add_argument("--baseline-summary", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    aggregate(a.evidence_root, a.refit_root, a.baseline_summary, a.out)
