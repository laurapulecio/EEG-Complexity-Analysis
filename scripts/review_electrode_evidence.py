"""Native-rate and spatial corroboration of recurrent suspect non-target electrodes.

This gate uses no feature results. It creates review candidates, not approved
bad channels. Raw figures remain local. New exclusions are tested separately.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import mne
from eegstudy.config import CONDITIONS,CHANNELS,SUBJECTS
from eegstudy.io import find_recording,validate_triplet
from eegstudy.reference import recorded_average_reference
from eegstudy.artifact_qc import raw_technical_screen
from eegstudy.electrode_evidence import nearest_active, local_amplitude, isolated_jump,recurrent_evidence

EPOCH=5
PILOT=("1010","1033","1046")
EXTENSION=tuple(s for s in SUBJECTS if s not in PILOT)
MIN_EPOCHS=3

def write(path,rows):
    if rows:pd.DataFrame(rows).to_csv(path,index=False)
    else:pd.DataFrame(columns=["subject","condition","channel"]).to_csv(path,index=False)

def audit_subject(sub,root,pilot,out):
    out.mkdir(parents=True,exist_ok=False)
    val=pilot/"validation"/f"sub-{sub}";pre=pilot/"pre-ica"/f"sub-{sub}"
    meta=json.loads((val/"run.json").read_text())
    with np.load(pre/"pre_ica.npz",allow_pickle=False) as a,np.load(val/"full_scalp_segments.npz",allow_pickle=False) as b:
        names=list(map(str,a["channels"]));active=np.array([n not in meta["reference_excluded"] for n in names])
        src={c:recorded_average_reference(a[f"eeg_{c}"],active) for c in CONDITIONS}
        post={c:b[f"recorded_average_eog_{c}"] for c in CONDITIONS}
    coords=mne.channels.make_standard_montage("standard_1005").get_positions()["ch_pos"]
    near=nearest_active(np.array([coords[n] for n in names]),active)
    nsc=len(names);ids=np.flatnonzero(active).tolist()
    rows=[];flag_rows=[];plots=[]
    for c in CONDITIONS:
        path=find_recording(root,sub,c);validate_triplet(path)
        raw=mne.io.read_raw_brainvision(str(path),preload=False,verbose="ERROR")
        native_fs=raw.info["sfreq"];picks=names+["VEOG","HEOG"];steps_i=round(EPOCH*native_fs);offset=round(meta["segment_starts_s"][c]*native_fs)
        active_native=ids+[nsc,nsc+1]
        for ep in range(12):
            u=raw.get_data(picks=picks,start=offset+ep*steps_i,stop=offset+(ep+1)*steps_i)
            if u.shape!=(len(picks),steps_i):raise ValueError("Unexpected native-rate epoch")
            ref=recorded_average_reference(u[:nsc],active)
            q=raw_technical_screen(u,native_fs)
            d=np.abs(np.diff(u,axis=1))*1e6
            pre_epoch=src[c][:,ep*1250:(ep+1)*1250];post_epoch=post[c][:,ep*1250:(ep+1)*1250]
            for i in range(nsc):
                basic=dict(subject=sub,condition=c,epoch=ep,channel=names[i],target=names[i] in CHANNELS,
                    previous_reference_excluded=not bool(active[i]),raw_ptp_uv=float(q["raw_ptp_uv"][i]),
                    raw_step_uv=float(q["max_step_uv"][i]),plateau_s=float(q["plateau_s"][i]),
                    raw_technical=bool(q["technical_flag"][i]),pre_local=False,post_local=False,native_local=False,
                    isolated_jump=False,jump_advisory=bool(q["jump_advisory"][i]))
                if not active[i]:
                    rows.append(basic);continue
                nb=near[i]
                # Start from the pre/post fixed spatial criteria; corroborate only
                # possible local-amplitude epochs in the independent native trace.
                p=local_amplitude(pre_epoch,i,nb);v=local_amplitude(post_epoch,i,nb)
                basic.update(pre_local=p["flag"],post_local=v["flag"],pre_ptp_uv=p["ptp_uv"],post_ptp_uv=v["ptp_uv"],
                             pre_local_ratio=p["ratio"],post_local_ratio=v["ratio"],post_neighbor_r=v["median_abs_r"])
                if p["flag"] or v["flag"]:
                    a=local_amplitude(ref,i,nb)
                    basic.update(native_local=a["flag"],native_local_ratio=a["ratio"],native_neighbor_r=a["median_abs_r"])
                if q["jump_advisory"][i]:
                    j=isolated_jump(d,i,nb,active_native,native_fs)
                    basic.update(isolated_jump=j["isolated_advisory"],jump_other_channels=j["other_coincident_channels"],
                                 jump_neighbor_ratio=j["neighbor_step_ratio"],jump_time_s=ep*5+j["sample_index"]/native_fs)
                    if j["isolated_advisory"]:
                        k=j["sample_index"];delta=round(.05*native_fs);l=max(0,k-delta);r=min(steps_i,k+delta)
                        plots.append((names[i],c,"jump",float(j["peak_step_uv"]),ep,(np.arange(l,r)-k)/native_fs,
                                      (u[[i]+nb+[nsc,nsc+1],l:r]*1e6).copy(),[names[i]]+[names[z] for z in nb]+["VEOG","HEOG"]))
                if p["flag"] and v["flag"] and basic["native_local"]:
                    # Plot raw rereferenced 5s at a stride for local visual check, with
                    # peak and context retained numerically in the ledger.
                    plots.append((names[i],c,"local",float(v["ptp_uv"]),ep,np.arange(steps_i)[::20]/native_fs,
                                  (ref[[i]+nb,::20]*1e6).copy(),[names[i]]+[names[z] for z in nb]))
                rows.append(basic)
            for i in (nsc,nsc+1):
                if q["jump_advisory"][i] or q["technical_flag"][i]:
                    flag_rows.append(dict(subject=sub,condition=c,epoch=ep,channel=picks[i],
                                         raw_step_uv=float(q["max_step_uv"][i]),raw_technical=bool(q["technical_flag"][i])))
        print(f"{sub} {c}: native and spatial evidence complete",flush=True)
    df=pd.DataFrame(rows);ledger=[];candidates=set();held_targets=set()
    for (c,ch),g in df.groupby(["condition","channel"],sort=True):
        rr=recurrent_evidence(g.to_dict("records"),MIN_EPOCHS)
        prior=bool(g.previous_reference_excluded.iloc[0])
        local=rr["local_overlap_epochs"]>=MIN_EPOCHS
        jump=rr["isolated_jump_epochs"]>=MIN_EPOCHS
        if not (prior or local or jump or g.jump_advisory.any() or g.post_local.any() or g.pre_local.any()):continue
        actionable=not prior and (local or jump)
        target=ch in CHANNELS
        if actionable:
            (held_targets if target else candidates).add(ch)
        ledger.append(dict(subject=sub,condition=c,channel=ch,prior_excluded=prior,target=target,
            native_technical_epochs=int(g.raw_technical.sum()),native_min_ptp_uv=float(g.raw_ptp_uv.min()),native_max_ptp_uv=float(g.raw_ptp_uv.max()),
            max_raw_step_uv=float(g.raw_step_uv.max()),jump_advisory_epochs=int(g.jump_advisory.sum()),
            isolated_jump_epochs=rr["isolated_jump_epochs"],pre_local_epochs=int(g.pre_local.sum()),
            post_local_epochs=int(g.post_local.sum()),triple_local_epochs=rr["local_overlap_epochs"],
            proposed_sensitivity=bool(actionable and not target),target_review_hold=bool(actionable and target),
            evidence="raw technical/low variance" if prior else "recurrent localized amplitude and/or isolated jumps" if actionable else "advisory; not recurrently corroborated"))
    write(out/"channel_condition_evidence.csv",ledger);df.to_csv(out/"epoch_evidence.csv",index=False)
    write(out/"auxiliary_flags.csv",flag_rows)
    # At most one largest example of each evidence type per reviewed electrode/condition.
    chosen={}
    for p in plots:
        key=p[:3]
        if p[0] not in candidates|held_targets:continue
        if key not in chosen or p[3]>chosen[key][3]:chosen[key]=p
    if chosen:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        for k,p in enumerate(chosen.values()):
            ch,c,kind,mag,ep,t,x,labels=p
            fig,axs=plt.subplots(len(x),1,figsize=(9,1.25*len(x)),sharex=True)
            for ax,y,label in zip(axs,x,labels):
                ax.plot(t,y,lw=.85);ax.set_ylabel(label,rotation=0,labelpad=24);ax.grid(alpha=.2)
                # No artificial clipping; each channel's actual peak-to-peak shown.
                ax.set_title(f"p2p {np.ptp(y):.1f} µV",fontsize=8,loc="right")
            axs[-1].set_xlabel("s relative to jump" if kind=="jump" else "s in 5 s epoch")
            fig.suptitle(f"{sub} {c} {ep*5}–{ep*5+5}s: {ch} | {kind} evidence (local review only)")
            fig.tight_layout();fig.savefig(out/f"evidence_{k:02d}_{c}_{ch}_{kind}.png",dpi=125);plt.close(fig)
    result=dict(subject=sub,original_reference_exclusions=meta["reference_excluded"],
        proposed_sensitivity_exclusions=sorted(candidates),target_holds=sorted(held_targets),
        rule=">=3 same-condition epochs of triple raw/pre-OLS/post-OLS local amplitude OR >=3 isolated native jump epochs; no target exclusion",
        status="review evidence; not approved channel diagnoses; no feature results used")
    (out/"review.json").write_text(json.dumps(result,indent=2))
    print(json.dumps(result),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--pilot-root",type=Path,required=True);p.add_argument("--subjects",nargs="+",choices=EXTENSION,required=True)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    for s in a.subjects:audit_subject(s,a.data_root,a.pilot_root,a.out/f"sub-{s}")
