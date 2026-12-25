# -*- coding: utf-8 -*-
# ========== 05: Nested CV Random Forest Classification (index-parsed pert_id) ==========
# pert_id parsed from train_x.index via regex BRD-[A-Z0-9]+.
# Outer & inner CV use StratifiedGroupKFold(groups=pert_id).
# Feature selection / RF tuning / final full model / test ranking logic unchanged.
# Output: ./nested_cv_grouped/
import os
import warnings
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from collections import Counter
from itertools import product
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import (auc, precision_recall_curve, roc_auc_score, accuracy_score,
                             balanced_accuracy_score, matthews_corrcoef, brier_score_loss,
                             f1_score, precision_score, recall_score, confusion_matrix)
from sklearn.calibration import calibration_curve

warnings.filterwarnings('ignore')
plt.rcParams['font.sans-serif'] = ['Arial']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['font.family'] = 'Arial'

SEED = 42
N_OUTER = 5
N_INNER = 4
TOP_K = 20
PROB_THRESHOLD = 0.5
IC50_THRESHOLD = 1.6

ROOT = "*"
save_root = os.path.join(ROOT, 'nested_cv')
os.makedirs(save_root, exist_ok=True)

# ===================== 1. Load + parse pert_id from index =====================
print("==== Step 1: Load data, parse pert_id from index, binarize LN_IC50 ====")
train = pd.read_csv(os.path.join(ROOT, "train.csv"), index_col=0)
test = pd.read_csv(os.path.join(ROOT, "test.csv"), index_col=0)

train_y_org = train['LN_IC50']
train_x = train.iloc[:, :-1]
test_x = test

BRD_PAT = re.compile(r'(BRD-[A-Z0-9]+)')

def parse_pert_ids(index):
    ids = []
    for idx in index.astype(str):
        m = BRD_PAT.search(idx)
        ids.append(m.group(1) if m else None)
    return ids

parsed = parse_pert_ids(train_x.index)
n_total = len(parsed)
n_parsed = sum(x is not None for x in parsed)
parse_ratio = n_parsed / n_total if n_total else 0.0
print(f"[INFO] Parsed BRD IDs from index: {n_parsed}/{n_total} ({parse_ratio:.1%})")

if parse_ratio < 0.95:
    bad = [str(i) for i, x in zip(train_x.index, parsed) if x is None][:5]
    raise ValueError(f"Only {parse_ratio:.1%} of index entries contain BRD ID; "
                     f"grouped CV unreliable. Unparsed examples: {bad}")

pert_ids = np.array([x if x is not None else f"UNPARSED::{i}"
                     for i, x in zip(train_x.index, parsed)], dtype=str)

# Reviewer-facing mapping
pd.DataFrame({
    'Sample_Name': train_x.index.astype(str),
    'pert_id': pert_ids,
    'LN_IC50': train_y_org.values
}).to_excel(os.path.join(save_root, 'Train_Sample_pert_id_map.xlsx'), index=False)

train_y = np.where(train_y_org < IC50_THRESHOLD, 1, 0)
n_pos = int(train_y.sum())
prevalence = n_pos / n_total
n_unique_pert = len(np.unique(pert_ids))

# Group size / consistency diagnostics
grp = pd.DataFrame({'pert_id': pert_ids, 'y': train_y}).groupby('pert_id')['y'].agg(['size', 'nunique'])
n_multi = int((grp['size'] > 1).sum())
n_inconsistent = int((grp['nunique'] > 1).sum())
print(f"[INFO] Unique pert_id: {n_unique_pert} | multi-signature groups: {n_multi} | "
      f"inconsistent-label groups: {n_inconsistent}")
print(f"Train set: {n_total} samples | high (1): {n_pos} | low (0): {n_total - n_pos} | "
      f"prevalence={prevalence:.4f}")
if n_inconsistent > 0:
    print("[WARN] Some pert_id groups have inconsistent binary labels; check GDSC matching.")
print("=" * 80)

# ===================== 2. Grid =====================
PARAM_GRID = {
    "n_estimators": [10, 15, 20, 25, 30, 35, 40, 45, 50],
    "max_depth": [4, 6],
    "min_samples_leaf": [6],
    "min_samples_split": [2],
    "max_features": ["sqrt"],
    "class_weight": ["balanced"],
}
ALL_COMBOS = [dict(zip(PARAM_GRID.keys(), v)) for v in product(*PARAM_GRID.values())]
print(f"Hyperparameter combinations = {len(ALL_COMBOS)}")

def make_rf(combo, seed):
    return Pipeline([
        ('scaler', StandardScaler()),
        ('rf', RandomForestClassifier(**combo, random_state=seed, n_jobs=1, verbose=0))
    ])

def select_top_genes(X_tr, y_cont, k=TOP_K):
    y_cont = pd.Series(np.asarray(y_cont), index=X_tr.index)
    corrs = []
    for gene in X_tr.columns:
        c = X_tr[gene].corr(y_cont)
        corrs.append(0.0 if np.isnan(c) else abs(c))
    corr_df = pd.DataFrame({'gene': X_tr.columns, 'abs_corr': corrs})
    corr_df = corr_df.sort_values(by='abs_corr', ascending=False)
    return corr_df['gene'].head(k).tolist()

# ===================== 4. Inner grouped CV =====================
def tune_and_fit(X_tr, y_cont, groups_tr, seed):
    y_cont = np.asarray(y_cont)
    y_tr = np.where(y_cont < IC50_THRESHOLD, 1, 0)
    inner = StratifiedGroupKFold(n_splits=N_INNER, shuffle=True, random_state=seed)
    best_score, best_params = -1.0, None
    for combo in ALL_COMBOS:
        scores = []
        for itr, ival in inner.split(X_tr, y_tr, groups=groups_tr):
            if len(np.unique(y_tr[ival])) < 2:
                continue
            genes = select_top_genes(X_tr.iloc[itr], y_cont[itr])
            m = make_rf(combo, seed)
            m.fit(X_tr.iloc[itr][genes], y_tr[itr])
            p = m.predict_proba(X_tr.iloc[ival][genes])[:, 1]
            scores.append(roc_auc_score(y_tr[ival], p))
        s = float(np.mean(scores)) if scores else -1.0
        if s > best_score:
            best_score, best_params = s, combo
    if best_params is None:
        best_params = ALL_COMBOS[0]
    genes = select_top_genes(X_tr, y_cont)
    model = make_rf(best_params, seed)
    model.fit(X_tr[genes], y_tr)
    return model, genes, best_params, round(best_score, 4)

# ===================== 5. Nested grouped CV =====================
def nested_cv_pipeline(X, y_cont, groups, seed):
    y_cont = np.asarray(y_cont)
    y = np.where(y_cont < IC50_THRESHOLD, 1, 0)
    outer = StratifiedGroupKFold(n_splits=N_OUTER, shuffle=True, random_state=seed)
    oof_prob = np.full(len(y), np.nan)
    oof_fold = np.zeros(len(y), dtype=int)
    fold_genes, fold_params, fold_splits = {}, [], []

    for k, (tr_idx, te_idx) in enumerate(outer.split(X, y, groups=groups), 1):
        model, genes, params, inner_roc = tune_and_fit(
            X.iloc[tr_idx], y_cont[tr_idx], groups[tr_idx], seed + k
        )
        oof_prob[te_idx] = model.predict_proba(X.iloc[te_idx][genes])[:, 1]
        oof_fold[te_idx] = k
        fold_genes[f'Fold{k}'] = genes
        fold_splits.append({
            'Fold': k, 'N_train': len(tr_idx), 'N_test': len(te_idx),
            'Test_pert_ids': ', '.join(sorted(set(groups[te_idx])))
        })
        rec = {'Fold': k}
        rec.update({f'{kk}': vv for kk, vv in params.items()})
        rec['Inner_CV_ROC_AUC'] = inner_roc
        rec['Selected_Genes'] = ', '.join(genes)
        fold_params.append(rec)

    if np.isnan(oof_prob).any():
        print(f"[WARN] {np.isnan(oof_prob).sum()} NaN OOF probs; filling with prevalence.")
        oof_prob[np.isnan(oof_prob)] = prevalence

    oof_label = (oof_prob >= PROB_THRESHOLD).astype(int)
    metrics = compute_metrics(y, oof_prob, oof_label)
    return (metrics, oof_prob, oof_fold, fold_genes,
            pd.DataFrame(fold_params), pd.DataFrame(fold_splits))

def compute_metrics(y_true, prob, label):
    m = {}
    m['ROC_AUC'] = roc_auc_score(y_true, prob)
    precision, recall, _ = precision_recall_curve(y_true, prob)
    m['PRAUC'] = auc(recall, precision)
    m['Accuracy'] = accuracy_score(y_true, label)
    m['Balanced_Accuracy'] = balanced_accuracy_score(y_true, label)
    m['MCC'] = matthews_corrcoef(y_true, label)
    m['Brier_Score'] = brier_score_loss(y_true, prob)
    for pos_label, cname in [(1, 'Positive'), (0, 'Negative')]:
        m[f'{cname}_Precision'] = precision_score(y_true, label, pos_label=pos_label, zero_division=0)
        m[f'{cname}_Recall'] = recall_score(y_true, label, pos_label=pos_label, zero_division=0)
        m[f'{cname}_F1'] = f1_score(y_true, label, pos_label=pos_label, zero_division=0)
    return m

# ===================== 7. Main =====================
print("\n==== Step 2: Grouped nested CV ====")
(obs_metrics, oof_prob, oof_fold, fold_genes,
 fold_params_df, fold_splits_df) = nested_cv_pipeline(train_x, train_y_org.values, pert_ids, SEED)

# Explicit check: no pert_id appears in more than one outer fold
cross = pd.DataFrame({'pert_id': pert_ids, 'fold': oof_fold}).groupby('pert_id')['fold'].nunique()
n_cross = int((cross > 1).sum())
print(f"[CHECK] pert_ids spanning >1 outer fold: {n_cross} (expected 0)")
if n_cross > 0:
    print("[WARN] Some pert_id span multiple outer folds; inspect OuterFold_Splits_pert_id.xlsx")

oof_label = (oof_prob >= PROB_THRESHOLD).astype(int)
cm = confusion_matrix(train_y, oof_label, labels=[0, 1])
pd.DataFrame(cm, index=['True_Neg(0)', 'True_Pos(1)'],
             columns=['Pred_Neg(0)', 'Pred_Pos(1)']).to_excel(
    os.path.join(save_root, 'OOF_Confusion_Matrix.xlsx'))

pd.DataFrame({
    'Sample_Name': train_x.index.astype(str),
    'pert_id': pert_ids,
    'True_Label': train_y,
    'OOF_Prob_High_Cytotoxicity': np.round(oof_prob, 4),
    'OOF_Pred_Label': oof_label,
    'Outer_Fold': oof_fold
}).to_excel(os.path.join(save_root, 'NestedCV_OOF_Predictions.xlsx'), index=False)

fold_params_df.to_excel(os.path.join(save_root, 'OuterFold_BestParams_and_Genes.xlsx'), index=False)
fold_splits_df.to_excel(os.path.join(save_root, 'OuterFold_Splits_pert_id.xlsx'), index=False)

# ===================== 8. Gene frequency =====================
gene_freq = Counter()
for genes in fold_genes.values():
    gene_freq.update(genes)
freq_df = pd.DataFrame(sorted(gene_freq.items(), key=lambda x: -x[1]),
                       columns=['Gene', 'Selection_Frequency'])
freq_df['Frequency_Ratio'] = freq_df['Selection_Frequency'] / N_OUTER
freq_df['In_All_Folds'] = freq_df['Selection_Frequency'] == N_OUTER
freq_df.to_excel(os.path.join(save_root, 'Gene_Selection_Frequency.xlsx'), index=False)
n_stable = int((freq_df['Selection_Frequency'] == N_OUTER).sum())
print(f"20-gene stability: {n_stable}/{TOP_K} consistent across all folds")

# ===================== 9. Calibration =====================
eps = 1e-6
oof_logit = np.log(np.clip(oof_prob, eps, 1 - eps) / (1 - np.clip(oof_prob, eps, 1 - eps)))
calib_lr = LogisticRegression(penalty=None, solver='lbfgs', max_iter=1000)
calib_lr.fit(oof_logit.reshape(-1, 1), train_y)
calib_intercept = float(calib_lr.intercept_[0])
calib_slope = float(calib_lr.coef_[0][0])

prob_true, prob_pred = calibration_curve(train_y, oof_prob, n_bins=5, strategy='uniform')
plt.figure(figsize=(5, 5), dpi=300)
plt.plot([0, 1], [0, 1], linestyle='--', lw=2, color='gray', label='Perfect calibration')
plt.plot(prob_pred, prob_true, marker='o', lw=2, color='red', label='Grouped Nested CV (OOF)')
plt.xlim([-0.01, 1.01]); plt.ylim([-0.01, 1.01])
plt.xlabel('Predicted probability', fontsize=12, fontweight='bold')
plt.ylabel('Observed proportion', fontsize=12, fontweight='bold')
plt.title('Calibration Curve (Grouped Nested CV OOF)', fontsize=13, fontweight='bold', pad=15)
plt.legend(loc='upper left', fontsize=10)
plt.grid(alpha=0.3)
plt.savefig(os.path.join(save_root, 'OOF-Calibration-Curve.pdf'), bbox_inches='tight')
plt.close()

pd.DataFrame({'Bin_Mean_Predicted_Prob': prob_pred,
              'Bin_Observed_Positive_Rate': prob_true}).to_excel(
    os.path.join(save_root, 'Calibration_Data.xlsx'), index=False)
pd.DataFrame({
    'Metric': ['Brier_Score', 'Calibration_Intercept(ideal=0)', 'Calibration_Slope(ideal=1)'],
    'Value': [round(obs_metrics['Brier_Score'], 4),
              round(calib_intercept, 4), round(calib_slope, 4)]
}).to_excel(os.path.join(save_root, 'Calibration_Summary.xlsx'), index=False)

# ===================== 10. Final full model -> test =====================
model_full, genes_full, params_full, inner_roc_full = tune_and_fit(
    train_x, train_y_org.values, pert_ids, SEED
)
test_proba = model_full.predict_proba(test_x[genes_full])[:, 1]
test_label = model_full.predict(test_x[genes_full])
test_rank_df = pd.DataFrame({
    'Sample_Name': test_x.index.astype(str),
    'High_Cytotoxicity_Prob': np.round(test_proba, 4),
    'Pred_Label': test_label,
    'Pred_Result': ['High_Cytotoxicity' if x == 1 else 'Low_Cytotoxicity' for x in test_label]
})
test_rank_df = test_rank_df.sort_values(by='High_Cytotoxicity_Prob', ascending=False).reset_index(drop=True)
test_rank_df['Rank'] = range(1, len(test_rank_df) + 1)
test_rank_df.to_excel(os.path.join(save_root, 'TestSet-Rank-Results.xlsx'), index=False)

final_best_params_df = pd.DataFrame([params_full])
final_best_params_df.insert(0, 'Model', 'Final_Full_Train')
final_best_params_df['Inner_CV_ROC_AUC'] = inner_roc_full
final_best_params_df['Selected_Genes'] = ', '.join(genes_full)
final_best_params_df.to_excel(
    os.path.join(save_root, 'FinalFullTrain_BestParams_and_Genes.xlsx'), index=False)
pd.DataFrame([params_full]).to_excel(
    os.path.join(save_root, 'FinalFullTrain_BestParams.xlsx'), index=False)

pd.DataFrame([{'Metric': k, 'Observed': round(v, 4)}
              for k, v in obs_metrics.items()]).to_excel(
    os.path.join(save_root, 'NestedCV_Observed_Metrics.xlsx'), index=False)

print("\nGrouped nested CV completed. Output:", save_root)