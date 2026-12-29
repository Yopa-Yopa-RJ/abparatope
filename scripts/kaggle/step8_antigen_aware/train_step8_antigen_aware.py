#!/usr/bin/env python3
"""AbParatope Step 8: antibody-residue prediction conditioned on antigen sequence."""
from __future__ import annotations
import os, json, gzip, math, random, hashlib, time
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from torch import nn
from torch.utils.data import Dataset, DataLoader
from sklearn.metrics import (average_precision_score, roc_auc_score,
    matthews_corrcoef, precision_score, recall_score, f1_score,
    balanced_accuracy_score, confusion_matrix, brier_score_loss, log_loss)

OWNER = "YOUR_KAGGLE_USERNAME"
DATASET_SLUG = "abparatope-step8-antigen-aware-inputs-v1"
INPUT_ROOT = Path(f"/kaggle/input/datasets/{OWNER}/{DATASET_SLUG}")
OUT = Path("/kaggle/working/abparatope_step8_outputs")
OUT.mkdir(parents=True, exist_ok=True)
SEED = 20261229
MAX_EPOCHS = 8
PATIENCE = 3
BATCH_SIZE = 8
LR = 5e-4
WEIGHT_DECAY = 1e-4
TARGET = "contact_5_0A"
FEATURES = ["aa_center_code", "aa_m2_code", "aa_m1_code", "aa_p1_code", "aa_p2_code",
            "chain_role_code", "imgt_region_code", "imgt_position_int",
            "imgt_position_known", "relative_position", "has_insertion"]
META_COLS = ["INSTANCE", "chain_id", "residue_ordinal_in_chain", "auth_seq_id_IMGT",
             "insertion_code", "amino_acid", "imgt_region", "official_ab_ag_split", "model_partition"]
AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_ID = {aa: i + 1 for i, aa in enumerate(AA_ORDER)}
AA_UNKNOWN = 21
AG_PROTEIN = 22
AG_PEPTIDE = 23
AG_CHAIN_SEP = 24
AG_VOCAB = 25


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def find_one(name: str) -> Path:
    hits = list(INPUT_ROOT.rglob(name))
    if len(hits) != 1:
        raise RuntimeError(f"Expected exactly one {name} under {INPUT_ROOT}; found {len(hits)}: {hits[:5]}")
    return hits[0]


def tokenize_antigen(chains_json: str) -> list[int]:
    chains = json.loads(chains_json)
    ids: list[int] = []
    for i, item in enumerate(chains):
        if i:
            ids.append(AG_CHAIN_SEP)
        typ = str(item["type"]).upper()
        ids.append(AG_PROTEIN if typ == "PROTEIN" else AG_PEPTIDE)
        seq = str(item["sequence"]).upper()
        ids.extend(AA_TO_ID.get(a, AA_UNKNOWN) for a in seq)
    if not ids:
        raise ValueError("Empty antigen token sequence")
    return ids


def load_antigen_map() -> dict[str, list[int]]:
    # Kaggle may unpack uploaded .csv.gz files and expose them as .csv.
    # Accept either representation, but require exactly one matching file.
    names = (
        "antigen_sequences_by_complex.csv.gz",
        "antigen_sequences_by_complex.csv",
    )
    hits = []
    for name in names:
        hits.extend(INPUT_ROOT.rglob(name))
    if len(hits) != 1:
        raise RuntimeError(
            "Expected exactly one antigen sequence table "
            f"({', '.join(names)}) under {INPUT_ROOT}; found {len(hits)}: {hits[:5]}"
        )
    path = hits[0]
    # Infer compression from the actual filename: .gz is compressed; .csv is plain.
    df = pd.read_csv(
        path,
        compression="infer",
        dtype={"INSTANCE": str, "antigen_chains_json": str},
    )
    required = {"INSTANCE", "antigen_chains_json"}
    missing = required - set(df.columns)
    if missing:
        raise RuntimeError(
            f"Antigen sequence table is missing required columns {sorted(missing)}; "
            f"found {list(df.columns)}"
        )
    if df.empty:
        raise RuntimeError("Antigen sequence table is empty")
    if df["INSTANCE"].isna().any() or (df["INSTANCE"].astype(str).str.len() == 0).any():
        raise RuntimeError("Antigen sequence table contains blank INSTANCE values")
    if df["antigen_chains_json"].isna().any():
        raise RuntimeError("Antigen sequence table contains blank antigen_chains_json values")
    if df["INSTANCE"].duplicated().any():
        raise RuntimeError("Duplicate INSTANCE in antigen sequence manifest")
    result = {
        str(r.INSTANCE): tokenize_antigen(r.antigen_chains_json)
        for r in df.itertuples(index=False)
    }
    if len(result) != len(df):
        raise RuntimeError(
            f"Antigen sequence map size mismatch: mapped {len(result)}, table rows {len(df)}"
        )
    print(f"[INPUT] antigen sequences: {len(result):,} complexes; sha256={sha256_file(path)}")
    print(f"[INPUT] antigen sequence table format: {path.name}")
    return result


class ChainExamples(Dataset):
    def __init__(self, partition: str, antigen_map: dict[str, list[int]]):
        path = find_one(f"{partition}_residue_features.csv")
        usecols = META_COLS + FEATURES + [TARGET]
        dtypes = {c: "string" for c in ["INSTANCE", "chain_id", "insertion_code", "amino_acid", "imgt_region", "official_ab_ag_split", "model_partition"]}
        df = pd.read_csv(path, usecols=usecols, dtype=dtypes, low_memory=False)
        expected_partition = partition
        wrong = int((df["model_partition"].astype(str) != expected_partition).sum())
        if wrong:
            raise RuntimeError(f"{partition}: {wrong} rows have wrong model_partition")
        missing = sorted(set(df["INSTANCE"].astype(str)) - set(antigen_map))
        if missing:
            raise RuntimeError(f"{partition}: {len(missing)} complexes lack antigen sequences; examples={missing[:5]}")
        records = []
        for (instance, chain_id), g in df.groupby(["INSTANCE", "chain_id"], sort=False, observed=True):
            g = g.sort_values("residue_ordinal_in_chain", kind="stable")
            x = g[FEATURES].to_numpy(dtype=np.float32, copy=True)
            if not np.isfinite(x).all():
                raise RuntimeError(f"Non-finite input features in {instance}/{chain_id}")
            if (x[:, :7] < 0).any():
                raise RuntimeError(f"Negative categorical code in {instance}/{chain_id}")
            y = g[TARGET].to_numpy(dtype=np.float32, copy=True)
            if not np.isin(y, [0.0, 1.0]).all():
                raise RuntimeError(f"Non-binary labels in {instance}/{chain_id}")
            role_values = np.unique(x[:, 5].astype(np.int64))
            if len(role_values) != 1:
                raise RuntimeError(f"Conflicting chain role codes in {instance}/{chain_id}")
            metadata = g[["INSTANCE", "chain_id", "residue_ordinal_in_chain", "auth_seq_id_IMGT",
                          "insertion_code", "amino_acid", "imgt_region"]].copy()
            records.append({"x": x, "y": y, "ag": antigen_map[str(instance)], "meta": metadata,
                            "instance": str(instance), "chain_id": str(chain_id)})
        self.records = records
        self.partition = partition
        self.rows = int(len(df))
        self.complexes = int(df["INSTANCE"].nunique())
        self.positive = int(df[TARGET].sum())
        print(f"[PASS] {partition}: rows={self.rows:,}; complexes={self.complexes:,}; antibody chains={len(records):,}; positives={self.positive:,}")

    def __len__(self): return len(self.records)
    def __getitem__(self, idx): return self.records[idx]


def make_collate(aa_pad: int, role_pad: int, region_pad: int):
    def collate(batch):
        b = len(batch)
        max_ab = max(len(z["y"]) for z in batch)
        max_ag = max(len(z["ag"]) for z in batch)
        aa = torch.full((b, max_ab, 5), aa_pad, dtype=torch.long)
        role = torch.full((b, max_ab), role_pad, dtype=torch.long)
        region = torch.full((b, max_ab), region_pad, dtype=torch.long)
        numeric = torch.zeros((b, max_ab, 4), dtype=torch.float32)
        y = torch.zeros((b, max_ab), dtype=torch.float32)
        ab_mask = torch.zeros((b, max_ab), dtype=torch.bool)
        ag = torch.zeros((b, max_ag), dtype=torch.long)
        ag_lengths = []
        for i, z in enumerate(batch):
            x = z["x"]
            n = len(x)
            aa[i, :n] = torch.as_tensor(x[:, :5].astype(np.int64))
            role[i, :n] = torch.as_tensor(x[:, 5].astype(np.int64))
            region[i, :n] = torch.as_tensor(x[:, 6].astype(np.int64))
            numeric[i, :n, 0] = torch.as_tensor(np.clip(x[:, 7] / 150.0, 0.0, 1.0))
            numeric[i, :n, 1] = torch.as_tensor(np.clip(x[:, 8], 0.0, 1.0))
            numeric[i, :n, 2] = torch.as_tensor(np.clip(x[:, 9], 0.0, 1.0))
            numeric[i, :n, 3] = torch.as_tensor(np.clip(x[:, 10], 0.0, 1.0))
            y[i, :n] = torch.as_tensor(z["y"])
            ab_mask[i, :n] = True
            ag[i, :len(z["ag"])] = torch.as_tensor(z["ag"], dtype=torch.long)
            ag_lengths.append(len(z["ag"]))
        return {"aa": aa, "role": role, "region": region, "numeric": numeric, "y": y,
                "ab_mask": ab_mask, "ag": ag, "ag_lengths": torch.tensor(ag_lengths, dtype=torch.long),
                "records": batch}
    return collate


class AntigenAwareNet(nn.Module):
    def __init__(self, n_aa: int, n_role: int, n_region: int, hidden: int = 96):
        super().__init__()
        self.aa_pad, self.role_pad, self.region_pad = n_aa, n_role, n_region
        self.aa_emb = nn.Embedding(n_aa + 1, 16, padding_idx=n_aa)
        self.role_emb = nn.Embedding(n_role + 1, 4, padding_idx=n_role)
        self.region_emb = nn.Embedding(n_region + 1, 8, padding_idx=n_region)
        self.numeric_proj = nn.Sequential(nn.Linear(4, 16), nn.GELU(), nn.Linear(16, 16))
        self.ab_proj = nn.Sequential(nn.Linear(5 * 16 + 4 + 8 + 16, hidden), nn.GELU(), nn.LayerNorm(hidden))
        ab_layer = nn.TransformerEncoderLayer(d_model=hidden, nhead=4, dim_feedforward=hidden * 2,
                                               dropout=0.10, batch_first=True, activation="gelu", norm_first=True)
        self.ab_encoder = nn.TransformerEncoder(ab_layer, num_layers=2, enable_nested_tensor=False)
        self.ag_emb = nn.Embedding(AG_VOCAB, hidden, padding_idx=0)
        self.ag_conv1 = nn.Conv1d(hidden, hidden, kernel_size=5, stride=2, padding=2)
        self.ag_conv2 = nn.Conv1d(hidden, hidden, kernel_size=5, stride=2, padding=2)
        self.ag_norm = nn.LayerNorm(hidden)
        self.cross_attn = nn.MultiheadAttention(hidden, num_heads=4, dropout=0.10, batch_first=True)
        self.cross_norm = nn.LayerNorm(hidden)
        self.ff = nn.Sequential(nn.Linear(hidden, hidden * 2), nn.GELU(), nn.Dropout(0.10), nn.Linear(hidden * 2, hidden))
        self.ff_norm = nn.LayerNorm(hidden)
        self.out = nn.Linear(hidden, 1)

    def forward(self, aa, role, region, numeric, ag, ab_mask, ag_lengths):
        b, lab, _ = aa.shape
        e = self.aa_emb(aa).reshape(b, lab, -1)
        h = torch.cat([e, self.role_emb(role), self.region_emb(region), self.numeric_proj(numeric)], dim=-1)
        h = self.ab_proj(h)
        h = self.ab_encoder(h, src_key_padding_mask=~ab_mask)
        a = self.ag_emb(ag).transpose(1, 2)
        a = torch.nn.functional.gelu(self.ag_conv1(a))
        a = torch.nn.functional.gelu(self.ag_conv2(a)).transpose(1, 2)
        l1 = torch.div(ag_lengths + 1, 2, rounding_mode="floor")
        l2 = torch.div(l1 + 1, 2, rounding_mode="floor")
        ag_mask = torch.arange(a.shape[1], device=a.device)[None, :] < l2[:, None]
        a = self.ag_norm(a)
        cross, _ = self.cross_attn(h, a, a, key_padding_mask=~ag_mask, need_weights=False)
        h = self.cross_norm(h + cross)
        h = self.ff_norm(h + self.ff(h))
        logits = self.out(h).squeeze(-1)
        return logits.masked_fill(~ab_mask, 0.0)


def compute_metrics(y: np.ndarray, p: np.ndarray, threshold: float) -> dict:
    yh = (p >= threshold).astype(np.int32)
    tn, fp, fn, tp = confusion_matrix(y, yh, labels=[0, 1]).ravel().tolist()
    result = {
        "threshold": float(threshold),
        "average_precision_pr_auc": float(average_precision_score(y, p)),
        "roc_auc": float(roc_auc_score(y, p)) if len(np.unique(y)) == 2 else None,
        "precision": float(precision_score(y, yh, zero_division=0)),
        "recall_sensitivity": float(recall_score(y, yh, zero_division=0)),
        "specificity": float(tn / (tn + fp)) if tn + fp else None,
        "f1": float(f1_score(y, yh, zero_division=0)),
        "mcc": float(matthews_corrcoef(y, yh)) if len(np.unique(yh)) > 1 else 0.0,
        "balanced_accuracy": float(balanced_accuracy_score(y, yh)),
        "tn": int(tn), "fp": int(fp), "fn": int(fn), "tp": int(tp),
        "brier_score": float(brier_score_loss(y, p)),
        "log_loss": float(log_loss(y, np.clip(p, 1e-7, 1 - 1e-7), labels=[0, 1]))
    }
    return result


@torch.no_grad()
def predict(model, loader, device):
    model.eval()
    all_y, all_p, all_rows = [], [], []
    for batch in loader:
        aa = batch["aa"].to(device); role = batch["role"].to(device); region = batch["region"].to(device)
        numeric = batch["numeric"].to(device); ag = batch["ag"].to(device)
        ab_mask = batch["ab_mask"].to(device); ag_lengths = batch["ag_lengths"].to(device)
        logits = model(aa, role, region, numeric, ag, ab_mask, ag_lengths)
        probs = torch.sigmoid(logits).cpu().numpy()
        mask = batch["ab_mask"].numpy()
        ys = batch["y"].numpy()
        for i, rec in enumerate(batch["records"]):
            n = len(rec["y"])
            all_y.append(ys[i, :n].astype(np.int32))
            all_p.append(probs[i, :n].astype(np.float32))
            m = rec["meta"].copy()
            m["true_contact_5_0A"] = rec["y"].astype(np.int32)
            m["predicted_probability_5_0A"] = probs[i, :n].astype(np.float32)
            all_rows.append(m)
    y = np.concatenate(all_y)
    p = np.concatenate(all_p)
    rows = pd.concat(all_rows, ignore_index=True)
    return y, p, rows


def select_mcc_threshold(y, p):
    candidates = np.linspace(0.05, 0.95, 181)
    scored = [(float(matthews_corrcoef(y, (p >= t).astype(np.int32))), float(t)) for t in candidates]
    scored.sort(key=lambda z: (z[0], -abs(z[1] - 0.5)), reverse=True)
    return scored[0][1], scored[0][0]


def main():
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA GPU not available. This Step 8 kernel must run on a Kaggle GPU; refusing CPU fallback.")
    torch.manual_seed(SEED); np.random.seed(SEED); random.seed(SEED)
    torch.set_num_threads(2)
    device = torch.device("cuda:0")
    print("=" * 76)
    print("AbParatope Step 8 — antigen-aware sequence cross-attention")
    print("=" * 76)
    print(f"Python={os.sys.version.split()[0]} | PyTorch={torch.__version__} | GPU={torch.cuda.get_device_name(0)}")
    print(f"Target={TARGET}; model inputs=11 antibody residue features + paired antigen sequence")
    antigen_map = load_antigen_map()
    train_ds = ChainExamples("train", antigen_map)
    val_ds = ChainExamples("validation", antigen_map)
    test_ds = ChainExamples("test", antigen_map)
    max_aa = 0; max_role = 0; max_region = 0
    for rec in train_ds.records:
        x = rec["x"]
        max_aa = max(max_aa, int(x[:, :5].max()))
        max_role = max(max_role, int(x[:, 5].max()))
        max_region = max(max_region, int(x[:, 6].max()))
    aa_pad, role_pad, region_pad = max_aa + 1, max_role + 1, max_region + 1
    collate = make_collate(aa_pad, role_pad, region_pad)
    train_loader = DataLoader(train_ds, batch_size=BATCH_SIZE, shuffle=True, collate_fn=collate, num_workers=0, pin_memory=True)
    val_loader = DataLoader(val_ds, batch_size=BATCH_SIZE, shuffle=False, collate_fn=collate, num_workers=0, pin_memory=True)
    test_loader = DataLoader(test_ds, batch_size=BATCH_SIZE, shuffle=False, collate_fn=collate, num_workers=0, pin_memory=True)
    pos = train_ds.positive; total = train_ds.rows; neg = total - pos
    pos_weight = torch.tensor([neg / max(pos, 1)], dtype=torch.float32, device=device)
    model = AntigenAwareNet(aa_pad, role_pad, region_pad).to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_weight, reduction="none")
    print(f"[INFO] train antibody chains={len(train_ds):,}; validation chains={len(val_ds):,}; test chains={len(test_ds):,}")
    print(f"[INFO] train residues: positive={pos:,}; negative={neg:,}; pos_weight={float(pos_weight.item()):.5f}")
    print(f"[INFO] antigen sequence max token length={max(len(x) for x in antigen_map.values()):,}; GPU memory={torch.cuda.get_device_properties(0).total_memory/1024**3:.2f} GiB")
    history = []; best_ap = -1.0; best_epoch = 0; stale = 0; best_state = None
    start = time.time()
    for epoch in range(1, MAX_EPOCHS + 1):
        model.train(); loss_sum = 0.0; residue_count = 0
        for batch in train_loader:
            aa = batch["aa"].to(device, non_blocking=True); role = batch["role"].to(device, non_blocking=True)
            region = batch["region"].to(device, non_blocking=True); numeric = batch["numeric"].to(device, non_blocking=True)
            ag = batch["ag"].to(device, non_blocking=True); ab_mask = batch["ab_mask"].to(device, non_blocking=True)
            ag_lengths = batch["ag_lengths"].to(device, non_blocking=True); y = batch["y"].to(device, non_blocking=True)
            optimizer.zero_grad(set_to_none=True)
            logits = model(aa, role, region, numeric, ag, ab_mask, ag_lengths)
            losses = loss_fn(logits, y)
            loss = (losses * ab_mask.float()).sum() / ab_mask.sum().clamp_min(1)
            if not torch.isfinite(loss): raise RuntimeError("Non-finite training loss")
            loss.backward(); torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0); optimizer.step()
            n = int(ab_mask.sum().item()); loss_sum += float(loss.item()) * n; residue_count += n
        vy, vp, _ = predict(model, val_loader, device)
        val_ap = float(average_precision_score(vy, vp)); val_roc = float(roc_auc_score(vy, vp))
        train_loss = loss_sum / max(residue_count, 1)
        history.append({"epoch": epoch, "train_weighted_bce": train_loss, "validation_pr_auc": val_ap, "validation_roc_auc": val_roc})
        print(f"[EPOCH {epoch:02d}] train_weighted_bce={train_loss:.6f} val_PR_AUC={val_ap:.6f} val_ROC_AUC={val_roc:.6f}", flush=True)
        if val_ap > best_ap + 1e-6:
            best_ap = val_ap; best_epoch = epoch; stale = 0
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            torch.save({"model_state": best_state, "n_aa": aa_pad, "n_role": role_pad, "n_region": region_pad,
                        "features": FEATURES, "target": TARGET, "seed": SEED}, OUT / "antigen_aware_cross_attention_best.pt")
        else:
            stale += 1
            if stale >= PATIENCE:
                print(f"[INFO] Early stopping after {PATIENCE} non-improving epochs")
                break
    if best_state is None: raise RuntimeError("No valid best checkpoint was produced")
    model.load_state_dict(best_state); model.to(device)
    vy, vp, vrows = predict(model, val_loader, device)
    threshold, val_mcc = select_mcc_threshold(vy, vp)
    ty, tp, trows = predict(model, test_loader, device)
    val05 = compute_metrics(vy, vp, 0.5); val_sel = compute_metrics(vy, vp, threshold)
    test05 = compute_metrics(ty, tp, 0.5); test_sel = compute_metrics(ty, tp, threshold)
    vrows["predicted_contact_threshold_0_5"] = (vp >= 0.5).astype(np.int8)
    vrows["predicted_contact_validation_mcc_threshold"] = (vp >= threshold).astype(np.int8)
    trows["predicted_contact_threshold_0_5"] = (tp >= 0.5).astype(np.int8)
    trows["predicted_contact_validation_mcc_threshold"] = (tp >= threshold).astype(np.int8)
    vrows.to_csv(OUT / "validation_predictions.csv.gz", index=False, compression="gzip")
    trows.to_csv(OUT / "test_predictions.csv.gz", index=False, compression="gzip")
    pd.DataFrame(history).to_csv(OUT / "training_history.csv", index=False)
    baseline_path = INPUT_ROOT / "baseline_metrics.json"
    baseline_compare = None
    if baseline_path.exists():
        baseline = json.loads(baseline_path.read_text())
        bm = baseline.get("official_test_metrics_at_validation_selected_threshold", {})
        baseline_compare = {"baseline_test_pr_auc": bm.get("average_precision_pr_auc"),
                            "antigen_aware_test_pr_auc": test_sel["average_precision_pr_auc"],
                            "delta_test_pr_auc": (test_sel["average_precision_pr_auc"] - bm["average_precision_pr_auc"]) if bm.get("average_precision_pr_auc") is not None else None,
                            "baseline_test_mcc": bm.get("mcc"), "antigen_aware_test_mcc": test_sel["mcc"],
                            "delta_test_mcc": (test_sel["mcc"] - bm["mcc"]) if bm.get("mcc") is not None else None}
    metrics = {
        "status": "COMPLETE", "model": "antibody_antigen_sequence_cross_attention_cnn",
        "target": TARGET, "antigen_sequence_source": "abag_split.csv:agresolvedseqs",
        "antigen_chain_types_used": ["PROTEIN", "PEPTIDE"],
        "antigen_multichain_policy": "all selected protein/peptide chains are represented separately with chain-type and separator tokens",
        "input_features": FEATURES, "targets_not_used_as_inputs": ["contact_4_5A", "contact_5_0A", "contact_5_5A"],
        "partitions": {"train_rows": train_ds.rows, "validation_rows": val_ds.rows, "test_rows": test_ds.rows,
                       "train_complexes": train_ds.complexes, "validation_complexes": val_ds.complexes, "test_complexes": test_ds.complexes,
                       "train_antibody_chains": len(train_ds), "validation_antibody_chains": len(val_ds), "test_antibody_chains": len(test_ds)},
        "training": {"seed": SEED, "batch_size": BATCH_SIZE, "max_epochs": MAX_EPOCHS, "epochs_run": len(history),
                     "best_epoch": best_epoch, "learning_rate": LR, "weight_decay": WEIGHT_DECAY,
                     "positive_train": pos, "negative_train": neg, "positive_weight": float(pos_weight.item()),
                     "early_stopping_metric": "validation average precision (PR-AUC)", "best_validation_pr_auc": best_ap,
                     "hidden_dimension": 96, "antigen_encoder": "two stride-2 1D convolution layers", "cross_attention_heads": 4},
        "threshold_policy": {"selected_on": "validation only", "selection_metric": "MCC", "threshold": threshold,
                             "test_threshold_tuning_performed": False},
        "validation_metrics_at_0_5": val05, "validation_metrics_at_selected_threshold": val_sel,
        "official_test_metrics_at_0_5": test05, "official_test_metrics_at_validation_selected_threshold": test_sel,
        "sequence_only_baseline_comparison": baseline_compare,
        "environment": {"python": os.sys.version.split()[0], "pytorch": torch.__version__, "cuda": torch.version.cuda,
                        "gpu": torch.cuda.get_device_name(0)},
        "test_used_for_model_selection": False, "training_seconds": round(time.time() - start, 2),
        "notes": ["Antigen sequences are derived only from the corresponding SAbDAb2 agresolvedseqs slots for selected PROTEIN/PEPTIDE chains.",
                  "All selected protein/peptide antigen chains are included, with explicit chain boundary/type tokens.",
                  "The same Step 6 grouped train/validation/test partitions are used as the sequence-only baseline.",
                  "Official test labels are not used for early stopping, checkpoint selection, or threshold selection."]}
    (OUT / "antigen_aware_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print("[PASS] Best antigen-aware checkpoint:", OUT / "antigen_aware_cross_attention_best.pt")
    print(f"[RESULT] validation PR-AUC={val_sel['average_precision_pr_auc']:.6f}; MCC={val_sel['mcc']:.6f}; threshold={threshold:.3f}")
    print(f"[RESULT] official test PR-AUC={test_sel['average_precision_pr_auc']:.6f}; ROC-AUC={test_sel['roc_auc']:.6f}; MCC={test_sel['mcc']:.6f}")
    print("[RESULT] sequence-only baseline comparison:", baseline_compare)
    print("[PASS] Step 8 antigen-aware training completed; outputs:", sorted(p.name for p in OUT.iterdir()))

if __name__ == "__main__":
    main()
