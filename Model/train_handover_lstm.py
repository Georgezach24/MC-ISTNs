"""
Model/train_handover_lstm.py

Σε κάθε σημείο απόφασης της κατάστασης 2 (η συνθήκη A3 ισχύει, το TTT τρέχει,
TR 36.839 §5.2.1.3) προβλέπει αν η προσπάθεια handover θα αποτύχει αν ο σταθμός
περιμένει το TTT (LSTM, Hochreiter & Schmidhuber 1997). Αν ναι, ο σταθμός δίνει
την εντολή HO τώρα (handover execution timing, TR 37.817 §5.3.2.5· Too Late
Handover, §5.3.1· πρόβλεψη αποτυχίας HO με ML: Manalastas et al., CCNC 2023).

Ετικέτα (μόνο για την εκπαίδευση): αποτυχία HO κατά TR 36.839 Ορισμός 3, δηλαδή
RLF στην κατάσταση 2, εντολή HO με τον T310 να τρέχει, ή στόχος κάτω από Qout
(Outcome "FAIL_*" του handover_probes.mat). Αρνητικά: επιτυχές HO ή ακύρωση της
συνθήκης A3. Σε λειτουργία το μοντέλο βλέπει μόνο ό,τι γνωρίζει ο gNB τη στιγμή
της απόφασης: την ακολουθία των φιλτραρισμένων μετρήσεων των 2 s πριν
(Aggarwal et al.) και τα στατικά χαρακτηριστικά.

Δεδομένα: handover_probes.mat μιας συνεχούς εκτέλεσης χωρίς μοντέλο (σπόρος ≠ 42),
διαμόρφωση MultiConn (σημεία απόφασης του MN). Διαχωρισμός ανά χρήστη (GroupKFold).
Κατώφλι: μέγιστο F1 στις out-of-fold προβλέψεις (Lipton, Elkan & Narayanaswamy 2014).
Έξοδοι: Model/results_handover_lstm/ (handover_lstm.mat, metrics.json, *.png)

Χρήση:
    python train_handover_lstm.py --probes Dataset/handover_probes.mat
"""

import argparse
import datetime
import hashlib
import json
import sys
from pathlib import Path

if sys.stdout.encoding and sys.stdout.encoding.lower() != "utf-8":
    sys.stdout.reconfigure(encoding="utf-8")

import matplotlib
import numpy as np
import pandas as pd
import scipy
import scipy.io
import sklearn
import torch
from torch import nn

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    confusion_matrix,
    precision_recall_curve,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupKFold, GroupShuffleSplit

ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = Path(__file__).resolve().parent / "results_handover_lstm"

# Μία διαμόρφωση: πολυσυνδεσιμότητα (handovers του MN).
TRAIN_POLICIES = ("MultiConn",)

# Ακολουθίες (ίδια σειρά με το logHandoverEvents.m): παλαιότερο -> τρέχον βήμα.
SEQ_FIELDS = ["SeqSinrFrom", "SeqSinrTo", "SeqElevFrom", "SeqElevTo"]
# Στατικά χαρακτηριστικά τη στιγμή της απόφασης (ίδια σειρά με το handoverFeatures.m + FromSat/ToSat).
STATIC = [
    "NumUsers", "ReturnToPrev", "StayFrom_s",
    "DistFrom_m", "DistTo_m",
    "LoadFrom", "LoadTo", "UsersOnFrom", "UsersOnTo",
    "FromSat", "ToSat",
]
OUTCOME_COLUMNS = {"Outcome", "StayTo_s", "NextNode", "NextCause", "Censored",
                   "TimeToRunEnd_s", "PingPong"}
assert not (set(STATIC) & OUTCOME_COLUMNS), "leakage: an outcome column is used as an input"

HIDDEN_GRID = [16, 32, 64]   # μέγεθος κρυφής κατάστασης, επιλογή με CV
DENSE = 32
LR = 1e-3                    # Adam (Kingma & Ba 2015), προεπιλεγμένος ρυθμός
BATCH = 256
MAX_EPOCHS = 60
PATIENCE = 6                 # πρόωρη διακοπή στο AP επικύρωσης
CV_FOLDS = 3
TEST_SIZE = 0.25
SELF_TEST_SAMPLES = 2000
RANDOM_STATE = 42


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_events(path: Path):
    m = scipy.io.loadmat(path, squeeze_me=False, chars_as_strings=True)
    meta = {k[len("Meta_"):]: np.squeeze(m[k]) for k in m if k.startswith("Meta_")}
    n = int(np.asarray(m["Step"]).size)
    cols, seqs = {}, {}
    for k, v in m.items():
        if k.startswith("__") or k.startswith("Meta_"):
            continue
        if k in SEQ_FIELDS:
            seqs[k] = np.asarray(v, dtype=float).reshape(n, -1)
            continue
        v = np.asarray(v)
        if v.dtype == object:
            v = np.array([str(np.squeeze(x)) if np.size(x) else "" for x in v.ravel()])
        else:
            v = v.ravel()
        cols[k] = v
    df = pd.DataFrame(cols)
    df["Seed"] = int(meta["rngSeed"])
    df["Group"] = df["Seed"].astype(str) + "-" + df["UserID"].astype(int).astype(str)
    return df, seqs, meta


def label(df: pd.DataFrame) -> np.ndarray:
    """1 = αποτυχία HO (TR 36.839 Ορ. 3): FAIL_RLF, FAIL_T310, FAIL_TARGET."""
    return df["Outcome"].str.startswith("FAIL").to_numpy().astype(int)


class Scaler:
    """Τυποποίηση με μέση τιμή/τυπική απόκλιση της εκπαίδευσης· NaN -> 0 με δείκτη διαθεσιμότητας."""

    def fit(self, seq, stat):
        self.seq_mu = np.nanmean(seq, axis=(0, 1))
        self.seq_sd = np.nanstd(seq, axis=(0, 1))
        self.seq_sd[~(self.seq_sd > 0)] = 1.0
        self.seq_mu[~np.isfinite(self.seq_mu)] = 0.0
        self.st_mu = np.nanmean(stat, axis=0)
        self.st_sd = np.nanstd(stat, axis=0)
        self.st_sd[~(self.st_sd > 0)] = 1.0
        self.st_mu[~np.isfinite(self.st_mu)] = 0.0
        return self

    def transform(self, seq, stat):
        s = (seq - self.seq_mu) / self.seq_sd
        avail = np.isfinite(s).astype(float)
        s = np.where(np.isfinite(s), s, 0.0)
        x = (stat - self.st_mu) / self.st_sd
        x = np.where(np.isfinite(x), x, 0.0)
        return np.concatenate([s, avail], axis=2).astype(np.float32), x.astype(np.float32)


class HandoverFailLSTM(nn.Module):
    def __init__(self, n_seq, n_stat, hidden):
        super().__init__()
        self.lstm = nn.LSTM(n_seq, hidden, batch_first=True)
        self.fc1 = nn.Linear(hidden + n_stat, DENSE)
        self.fc2 = nn.Linear(DENSE, 1)

    def forward(self, seq, stat):
        _, (h, _) = self.lstm(seq)
        z = torch.relu(self.fc1(torch.cat([h[-1], stat], dim=1)))
        return self.fc2(z).squeeze(1)


def predict(model, seq, stat):
    model.eval()
    with torch.no_grad():
        out = []
        for i in range(0, len(seq), 4096):
            out.append(torch.sigmoid(model(torch.from_numpy(seq[i:i + 4096]),
                                           torch.from_numpy(stat[i:i + 4096]))).numpy())
    return np.concatenate(out).astype(float)


def fit(seq, stat, y, hidden, seq_va=None, stat_va=None, y_va=None, epochs=None):
    """Adam + BCE· με σύνολο επικύρωσης: πρόωρη διακοπή στο AP. Επιστρέφει μοντέλο και εποχές."""
    torch.manual_seed(RANDOM_STATE)
    model = HandoverFailLSTM(seq.shape[2], stat.shape[1], hidden)
    opt = torch.optim.Adam(model.parameters(), lr=LR)
    loss_fn = nn.BCEWithLogitsLoss()
    S, X, Y = torch.from_numpy(seq), torch.from_numpy(stat), torch.from_numpy(y.astype(np.float32))
    gen = torch.Generator().manual_seed(RANDOM_STATE)
    best_ap, best_state, best_ep, bad = -1.0, None, 0, 0
    n_ep = epochs if epochs is not None else MAX_EPOCHS
    for ep in range(1, n_ep + 1):
        model.train()
        perm = torch.randperm(len(Y), generator=gen)
        for i in range(0, len(Y), BATCH):
            b = perm[i:i + BATCH]
            opt.zero_grad()
            loss_fn(model(S[b], X[b]), Y[b]).backward()
            opt.step()
        if seq_va is None:
            continue
        ap = average_precision_score(y_va, predict(model, seq_va, stat_va))
        if ap > best_ap + 1e-6:
            best_ap, best_ep, bad = ap, ep, 0
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    if best_state is not None:
        model.load_state_dict(best_state)
        return model, best_ep, best_ap
    return model, n_ep, None


def oof_predictions(seq, stat, y, groups, hidden):
    """Out-of-fold πιθανότητες και εποχές (GroupKFold ανά χρήστη)."""
    oof = np.zeros(len(y))
    eps, aps = [], []
    for tr, va in GroupKFold(n_splits=CV_FOLDS).split(seq, y, groups):
        sc = Scaler().fit(seq[tr], stat[tr])
        s_tr, x_tr = sc.transform(seq[tr], stat[tr])
        s_va, x_va = sc.transform(seq[va], stat[va])
        model, ep, ap = fit(s_tr, x_tr, y[tr], hidden, s_va, x_va, y[va])
        oof[va] = predict(model, s_va, x_va)
        eps.append(ep)
        aps.append(ap)
    return oof, eps, aps


def export(model, sc, hidden):
    """Βάρη για το PROD/handoverLstmPredict.m (σειρά πυλών PyTorch: i, f, g, o)."""
    sd = {k: v.detach().numpy().astype(np.float64) for k, v in model.state_dict().items()}
    return {
        "Wih": sd["lstm.weight_ih_l0"], "Whh": sd["lstm.weight_hh_l0"],
        "Bih": sd["lstm.bias_ih_l0"], "Bhh": sd["lstm.bias_hh_l0"],
        "W1": sd["fc1.weight"], "B1": sd["fc1.bias"], "W2": sd["fc2.weight"], "B2": sd["fc2.bias"],
        "SeqMu": sc.seq_mu, "SeqSd": sc.seq_sd, "StatMu": sc.st_mu, "StatSd": sc.st_sd,
        "Hidden": float(hidden),
    }


BLUE, ORANGE, NEUTRAL, TEXT = "#2a78d6", "#eb6834", "#8a8984", "#1f1f1f"
CM = 1 / 2.54
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "legend.fontsize": 8, "legend.frameon": False, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": "#cccccc",
    "grid.linewidth": 0.5, "savefig.dpi": 300, "savefig.facecolor": "white",
})


def plot_pr(y, p, ap, threshold, path):
    prec, rec, _ = precision_recall_curve(y, p)
    fig, ax = plt.subplots(figsize=(11 * CM, 9 * CM))
    ax.plot(rec, prec, lw=1.5, color=BLUE, label=f"LSTM (AP = {ap:.3f})")
    ax.axhline(y.mean(), color=NEUTRAL, ls=":", lw=1.2,
               label=f"No-skill classifier (failure prevalence {100*y.mean():.2f}%)")
    pt_p = precision_score(y, p > threshold, zero_division=0)
    pt_r = recall_score(y, p > threshold)
    ax.plot(pt_r, pt_p, "o", color=ORANGE, ms=6, label=f"Operating point, threshold {threshold:.3f}")
    ax.set_xlabel("Recall (share of failing attempts handed over early)")
    ax.set_ylabel("Precision (share of early handovers that would have failed)")
    ax.set_title("Handover failure prediction on held-out UEs", fontweight="bold")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--probes", nargs="+", type=Path, required=True)
    ap_.add_argument("--out", type=Path, default=RESULTS_DIR)
    args = ap_.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    frames, seq_parts, prov = [], [], []
    for p in args.probes:
        df, seqs, meta = load_events(p)
        if int(meta["rngSeed"]) == 42:
            sys.exit(f"{p}: the evaluation seed (42) must not be used for training.")
        if df["Outcome"].str.endswith("_EARLY").any():
            sys.exit(f"{p}: run with an ML model; training needs a run without one.")
        frames.append(df)
        seq_parts.append(np.stack([seqs[f] for f in SEQ_FIELDS], axis=2))
        prov.append({"path": str(p), "sha256": file_sha256(p), "rngSeed": int(meta["rngSeed"]),
                     "events": int(len(df))})
    df = pd.concat(frames, ignore_index=True)
    seq = np.concatenate(seq_parts, axis=0)

    keep = df["Policy"].isin(TRAIN_POLICIES).to_numpy().copy()
    df["FromSat"] = df["FromNode"].str.startswith("SAT").astype(float)
    df["ToSat"] = df["ToNode"].str.startswith("SAT").astype(float)
    df["ReturnToPrev"] = df["ReturnToPrev"].astype(float)
    keep &= (df["Outcome"] != "OPEN").to_numpy()   # χωρίς έκβαση ως το τέλος της εκτέλεσης
    df, seq = df[keep].reset_index(drop=True), seq[keep]
    y = label(df)
    stat = df[STATIC].to_numpy(dtype=float)
    groups = df["Group"].to_numpy()
    print(f"Decision points ({', '.join(TRAIN_POLICIES)}): {len(df)} from {df['Group'].nunique()} UEs, "
          f"failures {y.sum()} ({100*y.mean():.2f}%) | sequence {seq.shape[1]} steps x {seq.shape[2]}")
    print("  outcomes: " + ", ".join(f"{k} {v}" for k, v in df["Outcome"].value_counts().items()))

    gss = GroupShuffleSplit(n_splits=1, test_size=TEST_SIZE, random_state=RANDOM_STATE)
    tr, te = next(gss.split(seq, y, groups))
    print(f"Training: {len(tr)} ({len(set(groups[tr]))} UEs, {y[tr].sum()} failures) | "
          f"test: {len(te)} ({len(set(groups[te]))} UEs, {y[te].sum()} failures)")

    print(f"Selecting the hidden size ({CV_FOLDS}-fold group CV by UE):")
    cv = {}
    for h in HIDDEN_GRID:
        oof, eps, aps = oof_predictions(seq[tr], stat[tr], y[tr], groups[tr], h)
        cv[h] = {"oof_ap": float(average_precision_score(y[tr], oof)), "epochs": eps,
                 "fold_ap": [float(a) for a in aps], "oof": oof}
        print(f"  hidden={h:3d}: out-of-fold AP = {cv[h]['oof_ap']:.4f} (epochs {eps})")
    hidden = max(cv, key=lambda k: cv[k]["oof_ap"])
    oof = cv[hidden]["oof"]
    prec, rec, thr = precision_recall_curve(y[tr], oof)
    f1 = 2 * prec[:-1] * rec[:-1] / np.maximum(prec[:-1] + rec[:-1], 1e-12)
    i = int(np.argmax(f1))
    threshold = float(thr[i])
    epochs = int(round(np.mean(cv[hidden]["epochs"])))
    print(f"  -> hidden = {hidden}, epochs = {epochs}, threshold = {threshold:.4f} "
          f"(F1 {f1[i]:.3f}, precision {prec[i]:.3f}, recall {rec[i]:.3f})")

    sc = Scaler().fit(seq[tr], stat[tr])
    s_tr, x_tr = sc.transform(seq[tr], stat[tr])
    s_te, x_te = sc.transform(seq[te], stat[te])
    model, _, _ = fit(s_tr, x_tr, y[tr], hidden, epochs=epochs)
    p = predict(model, s_te, x_te)
    yte = y[te]
    yhat = (p > threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(yte, yhat, labels=[0, 1]).ravel()
    metrics_test = {
        "n": int(len(yte)), "positives": int(yte.sum()),
        "roc_auc": float(roc_auc_score(yte, p)),
        "average_precision": float(average_precision_score(yte, p)),
        "brier": float(brier_score_loss(yte, p)),
        "threshold": threshold,
        "precision": float(precision_score(yte, yhat, zero_division=0)),
        "recall": float(recall_score(yte, yhat)),
        "confusion": {"tn": int(tn), "fp": int(fp), "fn": int(fn), "tp": int(tp)},
        "early_fraction": float(yhat.mean()),
    }
    print(json.dumps(metrics_test, indent=2))
    plot_pr(yte, p, metrics_test["average_precision"], threshold, args.out / "precision_recall.png")

    # Τελικό μοντέλο σε όλα τα δεδομένα εκπαίδευσης+ελέγχου; όχι: κρατάμε το μοντέλο της εκπαίδευσης,
    # ώστε οι μετρικές ελέγχου να αφορούν ακριβώς το μοντέλο που χρησιμοποιεί η προσομοίωση.
    rng = np.random.default_rng(RANDOM_STATE)
    pos = np.flatnonzero(yte == 1)
    negAll = np.flatnonzero(yte == 0)
    neg = rng.choice(negAll, size=min(len(negAll), max(0, SELF_TEST_SAMPLES - len(pos))), replace=False)
    sel = np.concatenate([pos, neg])[:SELF_TEST_SAMPLES]
    out = export(model, sc, hidden)
    out.update({
        "SeqFields": np.array(SEQ_FIELDS, dtype=object), "StaticNames": np.array(STATIC, dtype=object),
        "Threshold_p": threshold,
        "TestSeq": seq[te][sel], "TestStat": stat[te][sel], "TestP": p[sel],
    })
    scipy.io.savemat(args.out / "handover_lstm.mat", out, do_compression=True)
    info = {
        "created": datetime.datetime.now().isoformat(timespec="seconds"),
        "versions": {"python": sys.version.split()[0], "torch": torch.__version__,
                     "numpy": np.__version__, "scipy": scipy.__version__, "sklearn": sklearn.__version__},
        "data": {"files": prov, "policies": list(TRAIN_POLICIES),
                 "label": "HO failure, TR 36.839 Def. 3 (FAIL_RLF, FAIL_T310, FAIL_TARGET)",
                 "outcomes": {k: int(v) for k, v in df["Outcome"].value_counts().items()},
                 "probes": int(len(df)), "positives": int(y.sum())},
        "model": {"type": "LSTM (Hochreiter & Schmidhuber 1997) + dense head", "hidden": hidden,
                  "dense": DENSE, "optimizer": "Adam (Kingma & Ba 2015)", "lr": LR, "batch": BATCH,
                  "epochs": epochs, "seq_fields": SEQ_FIELDS, "static": STATIC},
        "cv": {str(h): {k: v for k, v in d.items() if k != "oof"} for h, d in cv.items()},
        "threshold": {"rule": "max F1, out-of-fold (training UEs)", "threshold": threshold,
                      "f1": float(f1[i]), "precision": float(prec[i]), "recall": float(rec[i])},
        "test": metrics_test,
    }
    with open(args.out / "metrics.json", "w", encoding="utf-8") as f:
        json.dump(info, f, indent=2, ensure_ascii=False)
    print(f"Model -> {args.out / 'handover_lstm.mat'}")


if __name__ == "__main__":
    main()
