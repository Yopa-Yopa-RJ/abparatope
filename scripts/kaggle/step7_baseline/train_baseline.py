from __future__ import annotations
import csv, hashlib, json, math, os, platform, random, sys, time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn
from sklearn.metrics import (average_precision_score, roc_auc_score,
    matthews_corrcoef, balanced_accuracy_score, precision_score, recall_score,
    f1_score, confusion_matrix)

SEED = 20261228
TARGET = "contact_5_0A"
FEATURES = [
    "aa_center_code", "aa_m2_code", "aa_m1_code", "aa_p1_code", "aa_p2_code",
    "chain_role_code", "imgt_region_code", "imgt_position_int",
    "imgt_position_known", "relative_position", "has_insertion"
]
AA_COLS = ["aa_center_code", "aa_m2_code", "aa_m1_code", "aa_p1_code", "aa_p2_code"]
ROLE_COL = "chain_role_code"
REGION_COL = "imgt_region_code"
NUM_COLS = ["imgt_position_int", "imgt_position_known", "relative_position", "has_insertion"]
TARGETS = ["contact_4_5A", "contact_5_0A", "contact_5_5A"]
META_COLS = ["INSTANCE", "official_ab_ag_split", "model_partition", "chain_id",
             "residue_ordinal_in_chain", "auth_seq_id_IMGT", "insertion_code",
             "amino_acid", "imgt_region"]
BATCH_SIZE = 16384
MAX_EPOCHS = 12
PATIENCE = 3
LEARNING_RATE = 1.0e-3
WEIGHT_DECAY = 1.0e-5


def set_seed(seed: int) -> None:
    random.seed(seed); np.random.seed(seed); torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.benchmark = True


def find_input_file(name: str) -> Path:
    """Find a Kaggle-mounted table even when the dataset archive renamed it.

    The verified Kaggle archive currently exposes the three feature tables as
    plain CSV files with names such as train_residue_features.csv,
    validation_residue_features.csv.gz.repair.tmp, and
    test_residue_features.csv.gz.partial.  Search by the stable table stem,
    not only by the original local .csv.gz filename.
    """
    roots = [Path("/kaggle/input")]
    exact_hits = []
    related_hits = []
    is_feature_table = name.endswith(".csv.gz") and name.endswith("_residue_features.csv.gz")
    stem = name[:-len(".csv.gz")] if is_feature_table else None
    for root in roots:
        if not root.exists():
            continue
        for path in root.rglob("*"):
            if not path.is_file():
                continue
            if path.name == name:
                exact_hits.append(path)
            elif stem is not None and path.name.startswith(stem + ".csv"):
                related_hits.append(path)
    if len(exact_hits) == 1:
        return exact_hits[0]
    if len(exact_hits) > 1:
        raise RuntimeError(f"More than one exact {name} found: {exact_hits}")
    if stem is not None and len(related_hits) == 1:
        return related_hits[0]
    if stem is not None and len(related_hits) > 1:
        raise RuntimeError(
            f"Ambiguous Kaggle files for {name}; matching files: {related_hits}. "
            "Keep one verified dataset source attached to this kernel."
        )
    raise FileNotFoundError(
        f"Cannot find {name} (or a verified CSV variant for stem {stem!r}) "
        "under /kaggle/input"
    )


def detect_csv_compression(path: Path):
    """Detect gzip from file magic, not from a misleading Kaggle filename."""
    with path.open("rb") as f:
        signature = f.read(2)
    return "gzip" if signature == b"\x1f\x8b" else None


def sha256(path: Path) -> str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def load_partition(path: Path, require_targets: bool = True):
    usecols = FEATURES + (TARGETS if require_targets else []) + META_COLS
    compression = detect_csv_compression(path)
    print(f"[INPUT_FORMAT] {path}: {'gzip' if compression == 'gzip' else 'plain CSV'}", flush=True)
    df = pd.read_csv(path, compression=compression, usecols=lambda c: c in set(usecols))
    missing = [c for c in usecols if c not in df.columns]
    if missing:
        raise ValueError(f"{path.name}: missing columns {missing}")
    if df.empty:
        raise ValueError(f"{path.name}: empty table")
    xcat_cols = AA_COLS + [ROLE_COL, REGION_COL]
    cat_arrays=[]
    for col in xcat_cols:
        vals=pd.to_numeric(df[col], errors="coerce")
        if vals.isna().any():
            raise ValueError(f"{path.name}: missing/non-numeric categorical values in {col}")
        arr=vals.to_numpy(dtype=np.int64, copy=True)
        if arr.min() < 0:
            raise ValueError(f"{path.name}: negative category code in {col}")
        cat_arrays.append(arr)
    xcat=np.stack(cat_arrays, axis=1)
    num_arrays=[]
    for col in NUM_COLS:
        vals=pd.to_numeric(df[col], errors="coerce").fillna(0.0)
        arr=vals.to_numpy(dtype=np.float32, copy=True)
        if not np.isfinite(arr).all():
            raise ValueError(f"{path.name}: non-finite numeric values in {col}")
        num_arrays.append(arr)
    xnum=np.stack(num_arrays, axis=1)
    # IMGT integer positions are scaled to a bounded range. The known flag
    # distinguishes true position zero/fill values from unparseable positions.
    xnum[:,0] = np.clip(xnum[:,0], 0.0, 200.0) / 200.0
    if require_targets:
        y=pd.to_numeric(df[TARGET], errors="coerce").to_numpy(dtype=np.float32)
        if not np.isfinite(y).all() or not np.isin(y, [0.0,1.0]).all():
            raise ValueError(f"{path.name}: target {TARGET} is not binary")
    else:
        y=None
    # Validate that the source-level metadata matches the prepared partition.
    expected_model = "test" if path.name.startswith("test_") else ("validation" if path.name.startswith("validation_") else "train")
    if set(df["model_partition"].astype(str).unique()) != {expected_model}:
        raise ValueError(f"{path.name}: wrong model_partition values: {df['model_partition'].value_counts().to_dict()}")
    expected_official = "test" if expected_model == "test" else "train"
    if set(df["official_ab_ag_split"].astype(str).unique()) != {expected_official}:
        raise ValueError(f"{path.name}: wrong official split values")
    return df, xcat, xnum, y


class SequenceContextMLP(nn.Module):
    def __init__(self, aa_vocab: int, role_vocab: int, region_vocab: int):
        super().__init__()
        self.aa_embedding=nn.Embedding(max(aa_vocab,2), 8)
        self.role_embedding=nn.Embedding(max(role_vocab,2), 3)
        self.region_embedding=nn.Embedding(max(region_vocab,2), 4)
        input_dim=5*8+3+4+len(NUM_COLS)
        self.network=nn.Sequential(
            nn.Linear(input_dim,128), nn.ReLU(), nn.Dropout(0.20),
            nn.Linear(128,64), nn.ReLU(), nn.Dropout(0.15),
            nn.Linear(64,1)
        )
    def forward(self, xcat, xnum):
        aa=[self.aa_embedding(xcat[:,i]) for i in range(5)]
        role=self.role_embedding(xcat[:,5])
        region=self.region_embedding(xcat[:,6])
        return self.network(torch.cat(aa+[role,region,xnum],dim=1)).squeeze(1)


def to_device(xcat, xnum, y, device):
    a=torch.as_tensor(xcat, dtype=torch.long, device=device)
    b=torch.as_tensor(xnum, dtype=torch.float32, device=device)
    c=None if y is None else torch.as_tensor(y, dtype=torch.float32, device=device)
    return a,b,c


@torch.no_grad()
def predict(model, xcat, xnum, batch=65536):
    model.eval(); out=[]
    for start in range(0, len(xcat), batch):
        out.append(torch.sigmoid(model(xcat[start:start+batch],xnum[start:start+batch])).float().cpu().numpy())
    return np.concatenate(out)


def metric_block(y, p, threshold):
    pred=(p>=threshold).astype(np.int8)
    tn,fp,fn,tp=confusion_matrix(y,pred,labels=[0,1]).ravel()
    return {
        "threshold":float(threshold),
        "average_precision_pr_auc":float(average_precision_score(y,p)),
        "roc_auc":float(roc_auc_score(y,p)),
        "mcc":float(matthews_corrcoef(y,pred)),
        "balanced_accuracy":float(balanced_accuracy_score(y,pred)),
        "precision":float(precision_score(y,pred,zero_division=0)),
        "recall_sensitivity":float(recall_score(y,pred,zero_division=0)),
        "f1":float(f1_score(y,pred,zero_division=0)),
        "tn":int(tn),"fp":int(fp),"fn":int(fn),"tp":int(tp)
    }


def best_mcc_threshold(y, p):
    # Threshold is selected only on validation predictions.
    best=(-float('inf'),0.5)
    for threshold in np.linspace(0.05,0.95,181):
        pred=(p>=threshold).astype(np.int8)
        score=float(matthews_corrcoef(y,pred))
        if score > best[0]: best=(score,float(threshold))
    return best[1]


def save_predictions(path: Path, df: pd.DataFrame, y: np.ndarray, p: np.ndarray, threshold05: float, selected: float):
    out=df[META_COLS].copy()
    out["true_contact_5_0A"]=y.astype(np.int8)
    out["predicted_probability_5_0A"]=p.astype(np.float32)
    out["predicted_contact_threshold_0_5"]=(p>=0.5).astype(np.int8)
    out["predicted_contact_validation_mcc_threshold"]=(p>=selected).astype(np.int8)
    out.to_csv(path,index=False,compression="gzip")


def main():
    if not torch.cuda.is_available():
        raise RuntimeError("GPU is not available. This training job is configured to require a Kaggle GPU; CPU fallback is disabled.")
    set_seed(SEED)
    device=torch.device("cuda:0")
    print("="*72)
    print("AbParatope Step 7 — sequence-context MLP baseline")
    print("="*72)
    print("Python:",platform.python_version())
    print("PyTorch:",torch.__version__)
    print("GPU:",torch.cuda.get_device_name(0))
    print("CUDA:",torch.version.cuda)
    print("Target:",TARGET)
    print("Input features:",FEATURES)
    print("Device:",device)

    names={
      "train":"train_residue_features.csv.gz",
      "validation":"validation_residue_features.csv.gz",
      "test":"test_residue_features.csv.gz"
    }
    paths={k:find_input_file(v) for k,v in names.items()}
    manifest_path=find_input_file("complex_partition_manifest.csv")
    for k,p in paths.items():
        print(f"[INPUT] {k}: {p} ({p.stat().st_size:,} bytes; sha256={sha256(p)})")

    train_df, tr_cat_np, tr_num_np, ytr_np=load_partition(paths['train'])
    val_df, va_cat_np, va_num_np, yva_np=load_partition(paths['validation'])
    test_df, te_cat_np, te_num_np, yte_np=load_partition(paths['test'])
    print("[PASS] loaded rows:", {"train":len(ytr_np),"validation":len(yva_np),"test":len(yte_np)})

    # Verify exact complex membership and group separation against the audited
    # partition manifest, not merely aggregate row counts.
    manifest=pd.read_csv(manifest_path,dtype=str).fillna("")
    required_manifest={"INSTANCE","ab_ag_cluster","model_partition","official_ab_ag_split"}
    if not required_manifest.issubset(manifest.columns):
        raise ValueError(f"Complex partition manifest missing columns: {sorted(required_manifest-set(manifest.columns))}")
    if manifest["INSTANCE"].duplicated().any():
        raise ValueError("Duplicate INSTANCE values in complex partition manifest")
    if (manifest[["INSTANCE","ab_ag_cluster","model_partition"]].astype(str)=="").any().any():
        raise ValueError("Blank INSTANCE/group/partition value in complex manifest")
    if (manifest.groupby("ab_ag_cluster")["model_partition"].nunique()>1).any():
        raise ValueError("An ab_ag_cluster appears in more than one model partition")
    frames={"train":train_df,"validation":val_df,"test":test_df}
    for part,frame in frames.items():
        observed=set(frame["INSTANCE"].astype(str).unique())
        expected=set(manifest.loc[manifest.model_partition==part,"INSTANCE"].astype(str))
        if observed != expected:
            raise RuntimeError(f"{part}: INSTANCE set disagrees with complex manifest; missing={len(expected-observed)}, extra={len(observed-expected)}")
    print("[PASS] every partition's exact complex set matches complex_partition_manifest.csv")
    if len(set(train_df.INSTANCE)&set(val_df.INSTANCE)) or len(set(train_df.INSTANCE)&set(test_df.INSTANCE)) or len(set(val_df.INSTANCE)&set(test_df.INSTANCE)):
        raise RuntimeError("Complex overlap detected across partitions")

    # Derive categorical vocab sizes using training data only, then verify every
    # validation/test code is within the training vocabulary.
    vocab_sizes=[]
    for j,col in enumerate(AA_COLS+[ROLE_COL,REGION_COL]):
        vmax=int(tr_cat_np[:,j].max())
        vmin=int(tr_cat_np[:,j].min())
        if vmin<0: raise ValueError(f"Negative category index in {col}")
        for split,arr in [('validation',va_cat_np),('test',te_cat_np)]:
            if int(arr[:,j].max())>vmax:
                raise ValueError(f"Unseen category index in {col} for {split}: max={arr[:,j].max()}, train_max={vmax}")
        vocab_sizes.append(vmax+1)
    aa_vocab=max(vocab_sizes[:5])
    role_vocab=vocab_sizes[5]
    region_vocab=vocab_sizes[6]
    print("[INFO] category vocabularies:",{"amino_acid":aa_vocab,"chain_role":role_vocab,"imgt_region":region_vocab})

    # Materialize compact tensors directly on the remote GPU. Data volume is
    # small relative to available Kaggle GPU memory; fail safely if not.
    tr_cat,tr_num,tr_y=to_device(tr_cat_np,tr_num_np,ytr_np,device)
    va_cat,va_num,va_y=to_device(va_cat_np,va_num_np,yva_np,device)
    te_cat,te_num,te_y=to_device(te_cat_np,te_num_np,yte_np,device)
    del tr_cat_np,tr_num_np,va_cat_np,va_num_np,te_cat_np,te_num_np

    positives=int((tr_y>0.5).sum().item()); negatives=int(len(tr_y)-positives)
    if positives == 0: raise RuntimeError("No positive training examples")
    pos_weight=torch.tensor([negatives/positives],dtype=torch.float32,device=device)
    print(f"[INFO] train class counts: positive={positives:,}; negative={negatives:,}; pos_weight={negatives/positives:.5f}")

    model=SequenceContextMLP(aa_vocab,role_vocab,region_vocab).to(device)
    optimizer=torch.optim.AdamW(model.parameters(),lr=LEARNING_RATE,weight_decay=WEIGHT_DECAY)
    criterion=nn.BCEWithLogitsLoss(pos_weight=pos_weight)
    outdir=Path('/kaggle/working/abparatope_step7_outputs')
    outdir.mkdir(parents=True,exist_ok=True)
    best_ap=-1.0; best_epoch=0; wait=0; history=[]
    best_path=outdir/'baseline_mlp_contact5A_best.pt'

    for epoch in range(1,MAX_EPOCHS+1):
        model.train(); permutation=torch.randperm(len(tr_y),device=device)
        total_loss=0.0; n_seen=0
        for start in range(0,len(permutation),BATCH_SIZE):
            idx=permutation[start:start+BATCH_SIZE]
            optimizer.zero_grad(set_to_none=True)
            logits=model(tr_cat[idx],tr_num[idx])
            loss=criterion(logits,tr_y[idx])
            if not torch.isfinite(loss): raise RuntimeError(f"Non-finite training loss at epoch {epoch}")
            loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(),max_norm=5.0)
            optimizer.step()
            total_loss += float(loss.detach().item())*len(idx); n_seen += len(idx)
        val_prob=predict(model,va_cat,va_num)
        val_ap=float(average_precision_score(yva_np,val_prob))
        val_auc=float(roc_auc_score(yva_np,val_prob))
        row={"epoch":epoch,"train_weighted_bce":total_loss/n_seen,"validation_pr_auc":val_ap,"validation_roc_auc":val_auc}
        history.append(row)
        print(f"[EPOCH {epoch:02d}] train_weighted_bce={row['train_weighted_bce']:.6f} val_PR_AUC={val_ap:.6f} val_ROC_AUC={val_auc:.6f}",flush=True)
        if val_ap > best_ap + 1e-6:
            best_ap=val_ap; best_epoch=epoch; wait=0
            torch.save({"model_state_dict":model.state_dict(),"aa_vocab":aa_vocab,"role_vocab":role_vocab,
                        "region_vocab":region_vocab,"features":FEATURES,"target":TARGET,
                        "seed":SEED,"epoch":epoch},best_path)
        else:
            wait+=1
            if wait>=PATIENCE:
                print(f"[INFO] early stopping after {PATIENCE} non-improving epochs")
                break

    checkpoint=torch.load(best_path,map_location=device,weights_only=False)
    model.load_state_dict(checkpoint['model_state_dict'])
    val_prob=predict(model,va_cat,va_num)
    test_prob=predict(model,te_cat,te_num)
    selected_threshold=best_mcc_threshold(yva_np,val_prob)
    val_metrics_05=metric_block(yva_np,val_prob,0.5)
    val_metrics_selected=metric_block(yva_np,val_prob,selected_threshold)
    # Test is evaluated once using the threshold selected from validation only.
    test_metrics_05=metric_block(yte_np,test_prob,0.5)
    test_metrics_selected=metric_block(yte_np,test_prob,selected_threshold)

    save_predictions(outdir/'validation_predictions.csv.gz',val_df,yva_np,val_prob,0.5,selected_threshold)
    save_predictions(outdir/'test_predictions.csv.gz',test_df,yte_np,test_prob,0.5,selected_threshold)
    pd.DataFrame(history).to_csv(outdir/'training_history.csv',index=False)
    metrics={
      "status":"COMPLETE",
      "model":"sequence_context_embedding_mlp",
      "target":TARGET,
      "input_features":FEATURES,
      "targets_not_used_as_inputs":["contact_4_5A","contact_5_0A","contact_5_5A"],
      "partitions":{"train_rows":len(ytr_np),"validation_rows":len(yva_np),"test_rows":len(yte_np),
                    "train_complexes":int(train_df.INSTANCE.nunique()),"validation_complexes":int(val_df.INSTANCE.nunique()),
                    "test_complexes":int(test_df.INSTANCE.nunique())},
      "training":{"seed":SEED,"batch_size":BATCH_SIZE,"max_epochs":MAX_EPOCHS,"best_epoch":best_epoch,
                   "epochs_run":len(history),"learning_rate":LEARNING_RATE,"weight_decay":WEIGHT_DECAY,
                   "positive_train":positives,"negative_train":negatives,"positive_weight":negatives/positives,
                   "early_stopping_metric":"validation average precision (PR-AUC)","best_validation_pr_auc":best_ap},
      "threshold_policy":{"selected_on":"validation only","selection_metric":"MCC","threshold":selected_threshold,
                           "test_threshold_tuning_performed":False},
      "validation_metrics_at_0_5":val_metrics_05,
      "validation_metrics_at_selected_threshold":val_metrics_selected,
      "official_test_metrics_at_0_5":test_metrics_05,
      "official_test_metrics_at_validation_selected_threshold":test_metrics_selected,
      "environment":{"python":platform.python_version(),"pytorch":torch.__version__,"cuda":torch.version.cuda,
                     "gpu":torch.cuda.get_device_name(0)},
      "input_sha256":{**{k:sha256(p) for k,p in paths.items()},"complex_partition_manifest":sha256(manifest_path)},
      "test_used_for_model_selection":False,
      "notes":["Sequence-only baseline; no antigen distance, contact target, complex ID, or antigen structural feature is used as input.",
               "The validation partition is connected-component grouped.",
               "The official test set was not used for early stopping, checkpoint choice, or threshold selection."]
    }
    (outdir/'baseline_metrics.json').write_text(json.dumps(metrics,indent=2)+'\n')
    print("[PASS] best checkpoint:",best_path)
    print("[PASS] validation-selected threshold:",f"{selected_threshold:.4f}")
    print("[RESULT] validation PR-AUC:",f"{val_metrics_selected['average_precision_pr_auc']:.6f}")
    print("[RESULT] test PR-AUC:",f"{test_metrics_selected['average_precision_pr_auc']:.6f}")
    print("[RESULT] test MCC at validation-selected threshold:",f"{test_metrics_selected['mcc']:.6f}")
    print("[PASS] remote baseline training finished; output directory:",outdir)
    print("[OUTPUT]",sorted(p.name for p in outdir.iterdir()))

if __name__ == '__main__':
    main()
