# -*- coding: utf-8 -*-
# ========== 05: Nested CV Random Forest Classification [based on script 04] ==========
# Core design:
#   1) Nested CV (5-fold outer evaluation + 4-fold inner for both TOP20 feature selection
#      and hyperparameter tuning, fully leakage-free)
#   2) Save the 20 genes selected in each outer fold, report selection frequency,
#      and assess the stability of the 20-gene signature
#   3) Primary metric: ROC-AUC (random baseline = 0.5); also report PR-AUC, balanced accuracy, MCC
#   4) Output the out-of-fold (OOF) confusion matrix from nested CV
#   5) Report per-class precision / recall / F1 for both positive and negative classes
#   6) Calibration curve + Brier score + calibration intercept/slope
#      (calibration check when probabilities are used for ranking)
# Output directory: ./05_nested_cv_ROC/
import os
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from collections import Counter
from itertools import product
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import (average_precision_score, roc_auc_score, accuracy_score,
                             balanced_accuracy_score, matthews_corrcoef, brier_score_loss,
                             f1_score, precision_score, recall_score, confusion_matrix)
from sklearn.calibration import calibration_curve

warnings.filterwarnings('ignore')


plt.rcParams['font.sans-serif'] = ['Arial']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['font.family'] = 'Arial'

# ===================== Global configuration =====================
SEED = 42                       # Random seed for outer CV and full-data modeling
N_OUTER = 5                     # Number of outer folds
N_INNER = 4                     # Number of inner folds (hyperparameter + feature selection)
TOP_K = 20                      # Number of features selected each time (20-gene signature)
PROB_THRESHOLD = 0.5            # OOF class decision threshold
IC50_THRESHOLD = 1.6            # LN_IC50 binary threshold: < 1.6 -> high cytotoxicity (1), else (0)

# Working directory
ROOT = "*"
save_root = os.path.join(ROOT, 'nested_cv')
if not os.path.exists(save_root):
    os.makedirs(save_root)

# ===================== 1. Load data + LN_IC50 binarization =====================
print("==== Step 1: Load data and binarize LN_IC50 with threshold 1.6 ====")
train = pd.read_csv(os.path.join(ROOT, "train.csv"), index_col=0)
test = pd.read_csv(os.path.join(ROOT, "test.csv"), index_col=0)
train_x = train.iloc[:, :-1]
train_y_org = train['LN_IC50']
test_x = test

# Binarization rule: LN_IC50 < 1.6 -> high cytotoxicity (1), otherwise low cytotoxicity (0)
train_y = np.where(train_y_org < IC50_THRESHOLD, 1, 0)
n_pos = int(train_y.sum())
n_total = len(train_y)
prevalence = n_pos / n_total
print(f"Train set: {n_total} samples | high cytotoxicity (1): {n_pos} | low cytotoxicity (0): {n_total - n_pos}")
print(f"Prevalence = {n_pos}/{n_total} = {prevalence:.4f}")
print(f"Random ROC-AUC baseline = 0.5, random PR-AUC baseline = {prevalence:.4f}")
print("=" * 80)

# ===================== 2. Hyperparameter grid (for inner CV search) =====================
PARAM_GRID = {
    'n_estimators': [5, 10, 15, 20, 25,30, 35,40,45,50],
    'max_depth': [4, 6],
    'max_features': ['sqrt'],
    'min_samples_split': [2,4,6,8],
    'min_samples_leaf': [4,6],
    'class_weight': ['balanced'],
}
ALL_COMBOS = [dict(zip(PARAM_GRID.keys(), v)) for v in product(*PARAM_GRID.values())]
print(f"Number of hyperparameter combinations for inner CV = {len(ALL_COMBOS)}")


# ===================== 2.5 Wrapper: RF pipeline with feature standardization =====================
def make_rf(combo, seed):
    return Pipeline([
        ('scaler', StandardScaler()),
        ('rf', RandomForestClassifier(**combo, random_state=seed, n_jobs=1, verbose=0))
    ])


# ===================== 3. Wrapper: TOP-K gene selection by correlation (inside training subset, leakage-free) =====================
def select_top_genes(X_tr, y_cont, k=TOP_K):
    """Select top-k genes by absolute correlation with LN_IC50 (continuous).
    Computed only on the provided training subset to avoid leakage."""
    y_cont = pd.Series(np.asarray(y_cont), index=X_tr.index)
    corrs = []
    for gene in X_tr.columns:
        c = X_tr[gene].corr(y_cont)
        corrs.append(0.0 if np.isnan(c) else abs(c))
    corr_df = pd.DataFrame({'gene': X_tr.columns, 'abs_corr': corrs})
    corr_df = corr_df.sort_values(by='abs_corr', ascending=False)
    return corr_df['gene'].head(k).tolist()


# ===================== 4. Wrapper: inner-CV hyperparameter tuning + final fit on outer-train =====================
def tune_and_fit(X_tr, y_cont, seed):
    """Inner N_INNER-fold CV (re-selecting TOP20 genes each time, using continuous LN_IC50)
    to choose the best hyperparameters; then select features on the full outer-train set
    and fit the final model.
    Returns (model, gene_list, best_params, best_inner_roc)."""
    inner = StratifiedKFold(n_splits=N_INNER, shuffle=True, random_state=seed)
    best_score, best_params = -1.0, None
    y_cont = np.asarray(y_cont)
    y_tr = np.where(y_cont < IC50_THRESHOLD, 1, 0)
    for combo in ALL_COMBOS:
        scores = []
        for itr, ival in inner.split(X_tr, y_tr):
            genes = select_top_genes(X_tr.iloc[itr], y_cont[itr])
            m = make_rf(combo, seed)
            m.fit(X_tr.iloc[itr][genes], y_tr[itr])
            p = m.predict_proba(X_tr.iloc[ival][genes])[:, 1]
            scores.append(roc_auc_score(y_tr[ival], p))
        s = float(np.mean(scores))
        if s > best_score:
            best_score, best_params = s, combo
    # Final feature selection on the full outer-train set
    genes = select_top_genes(X_tr, y_cont)
    model = make_rf(best_params, seed)
    model.fit(X_tr[genes], np.asarray(y_tr))
    return model, genes, best_params, round(best_score, 4)


# ===================== 5. Wrapper: full nested CV pipeline =====================
def nested_cv_pipeline(X, y_cont, seed):
    """5-fold nested CV. Returns: metrics dict, OOF probabilities, outer-fold id per sample,
    selected genes per fold, best hyperparameters per fold."""
    y_cont = np.asarray(y_cont)
    y = np.where(y_cont < IC50_THRESHOLD, 1, 0)
    outer = StratifiedKFold(n_splits=N_OUTER, shuffle=True, random_state=seed)
    oof_prob = np.zeros(len(y))
    oof_fold = np.zeros(len(y), dtype=int)
    fold_genes = {}
    fold_params = []

    for k, (tr_idx, te_idx) in enumerate(outer.split(X, y), 1):
        model, genes, params, inner_roc = tune_and_fit(
            X.iloc[tr_idx], y_cont[tr_idx], seed + k
        )
        oof_prob[te_idx] = model.predict_proba(X.iloc[te_idx][genes])[:, 1]
        oof_fold[te_idx] = k
        fold_genes[f'Fold{k}'] = genes

        rec = {'Fold': k}
        rec.update({f'{kk}': vv for kk, vv in params.items()})
        rec['Inner_CV_ROC_AUC'] = inner_roc
        rec['Selected_Genes'] = ', '.join(genes)
        fold_params.append(rec)

    oof_label = (oof_prob >= PROB_THRESHOLD).astype(int)
    metrics = compute_metrics(y, oof_prob, oof_label)
    return metrics, oof_prob, oof_fold, fold_genes, pd.DataFrame(fold_params)


# ===================== 6. Wrapper: all evaluation metrics =====================
def compute_metrics(y_true, prob, label):
    m = {}
    m['ROC_AUC'] = roc_auc_score(y_true, prob)
    m['PR_AUC'] = average_precision_score(y_true, prob)
    m['Accuracy'] = accuracy_score(y_true, label)
    m['Balanced_Accuracy'] = balanced_accuracy_score(y_true, label)
    m['MCC'] = matthews_corrcoef(y_true, label)
    m['Brier_Score'] = brier_score_loss(y_true, prob)
    for pos_label, cname in [(1, 'Positive'), (0, 'Negative')]:
        m[f'{cname}_Precision'] = precision_score(y_true, label, pos_label=pos_label, zero_division=0)
        m[f'{cname}_Recall'] = recall_score(y_true, label, pos_label=pos_label, zero_division=0)
        m[f'{cname}_F1'] = f1_score(y_true, label, pos_label=pos_label, zero_division=0)
    return m


# ===================== 7. Real labels: main nested CV results =====================
print("\n==== Step 2: Nested CV main results (outer 5-fold x inner 4-fold, ROC-AUC as primary) ====")
(obs_metrics, oof_prob, oof_fold, fold_genes,
 fold_params_df) = nested_cv_pipeline(train_x, train_y_org.values, SEED)

oof_label = (oof_prob >= PROB_THRESHOLD).astype(int)

# ---- OOF confusion matrix ----
cm = confusion_matrix(train_y, oof_label, labels=[0, 1])
cm_df = pd.DataFrame(cm, index=['True_Neg(0)', 'True_Pos(1)'], columns=['Pred_Neg(0)', 'Pred_Pos(1)'])
cm_df.to_excel(os.path.join(save_root, 'OOF_Confusion_Matrix.xlsx'))

# ---- Per-sample OOF results ----
oof_df = pd.DataFrame({
    'Sample_Name': train_x.index,
    'True_Label': train_y,
    'OOF_Prob_High_Cytotoxicity': np.round(oof_prob, 4),
    'OOF_Pred_Label': oof_label,
    'Outer_Fold': oof_fold
})
oof_df.to_excel(os.path.join(save_root, 'NestedCV_OOF_Predictions.xlsx'), index=False)

# ---- Selected 20 genes + best hyperparameters per outer fold ----
fold_params_df.to_excel(os.path.join(save_root, 'OuterFold_BestParams_and_Genes.xlsx'), index=False)

# ---- Gene selection frequency + 20-gene signature stability ----
print("\n==== Step 3: 20-gene signature stability (selection frequency across outer folds) ====")
gene_freq = Counter()
for genes in fold_genes.values():
    gene_freq.update(genes)
freq_df = pd.DataFrame(sorted(gene_freq.items(), key=lambda x: -x[1]), columns=['Gene', 'Selection_Frequency'])
freq_df['Frequency_Ratio'] = freq_df['Selection_Frequency'] / N_OUTER
freq_df['In_All_Folds'] = freq_df['Selection_Frequency'] == N_OUTER
freq_df.to_excel(os.path.join(save_root, 'Gene_Selection_Frequency.xlsx'), index=False)

n_stable = (freq_df['Selection_Frequency'] == N_OUTER).sum()
if n_stable >= TOP_K:
    print(f"20-gene signature stability: fully stable ({n_stable}/{TOP_K} genes consistent across all folds)")
elif n_stable >= TOP_K * 0.6:
    print(f"20-gene signature stability: largely stable ({n_stable}/{TOP_K} genes consistent across all folds)")
else:
    print(f"20-gene signature stability: limited (only {n_stable}/{TOP_K} genes consistent across all folds)")

# ===================== 8. Calibration curve + Brier score + calibration intercept/slope =====================
print("\n==== Step 4: Calibration analysis (OOF probabilities) ====")
eps = 1e-6
oof_logit = np.log(np.clip(oof_prob, eps, 1 - eps) / (1 - np.clip(oof_prob, eps, 1 - eps)))
calib_lr = LogisticRegression(penalty=None, solver='lbfgs', max_iter=1000)
calib_lr.fit(oof_logit.reshape(-1, 1), train_y)
calib_intercept = float(calib_lr.intercept_[0])
calib_slope = float(calib_lr.coef_[0][0])

prob_true, prob_pred = calibration_curve(train_y, oof_prob, n_bins=5, strategy='uniform')
plt.figure(figsize=(5, 5), dpi=300)
plt.plot([0, 1], [0, 1], linestyle='--', lw=2, color='gray', label='Perfect calibration')
plt.plot(prob_pred, prob_true, marker='o', lw=2, color='red', label='Nested CV (OOF)')
plt.xlim([-0.01, 1.01]); plt.ylim([-0.01, 1.01])
plt.xlabel('Predicted probability', fontsize=12, fontweight='bold')
plt.ylabel('Observed proportion', fontsize=12, fontweight='bold')
plt.title('Calibration Curve (Nested CV OOF)', fontsize=13, fontweight='bold', pad=15)
plt.legend(loc='upper left', fontsize=10)
plt.grid(alpha=0.3)
plt.savefig(os.path.join(save_root, 'OOF-Calibration-Curve.pdf'), bbox_inches='tight')
plt.close()

calib_df = pd.DataFrame({'Bin_Mean_Predicted_Prob': prob_pred, 'Bin_Observed_Positive_Rate': prob_true})
calib_df.to_excel(os.path.join(save_root, 'Calibration_Data.xlsx'), index=False)
pd.DataFrame({
    'Metric': ['Brier_Score', 'Calibration_Intercept(ideal=0)', 'Calibration_Slope(ideal=1)'],
    'Value': [round(obs_metrics['Brier_Score'], 4), round(calib_intercept, 4), round(calib_slope, 4)]
}).to_excel(os.path.join(save_root, 'Calibration_Summary.xlsx'), index=False)

# ===================== 9. Final model on full training set -> test set prediction =====================
print("\n==== Step 5: Final model on full training set -> test set prediction ====")
model_full, genes_full, params_full, inner_roc_full = tune_and_fit(train_x, train_y_org.values, SEED)

test_proba = model_full.predict_proba(test_x[genes_full])[:, 1]
test_label = model_full.predict(test_x[genes_full])
test_rank_df = pd.DataFrame({
    'Sample_Name': test_x.index,
    'High_Cytotoxicity_Prob': np.round(test_proba, 4),
    'Pred_Label': test_label,
    'Pred_Result': ['High_Cytotoxicity' if x == 1 else 'Low_Cytotoxicity' for x in test_label]
})
test_rank_df = test_rank_df.sort_values(by='High_Cytotoxicity_Prob', ascending=False).reset_index(drop=True)
test_rank_df['Rank'] = range(1, len(test_rank_df) + 1)
test_rank_df.to_excel(os.path.join(save_root, 'TestSet-Rank-Results.xlsx'), index=False)

# ===================== 9.1 Save final full-training best hyperparameters =====================
print("\n==== Step 9.1: Save final full-training best hyperparameters ====")

final_best_params_df = pd.DataFrame([params_full])
final_best_params_df.insert(0, 'Model', 'Final_Full_Train')
final_best_params_df['Inner_CV_ROC_AUC'] = inner_roc_full
final_best_params_df['Selected_Genes'] = ', '.join(genes_full)

final_best_params_df.to_excel(
    os.path.join(save_root, 'FinalFullTrain_BestParams_and_Genes.xlsx'),
    index=False
)

pd.DataFrame([params_full]).to_excel(
    os.path.join(save_root, 'FinalFullTrain_BestParams.xlsx'),
    index=False
)

print("Final full-training best hyperparameters saved to:")
print(os.path.join(save_root, 'FinalFullTrain_BestParams_and_Genes.xlsx'))
print(os.path.join(save_root, 'FinalFullTrain_BestParams.xlsx'))

# ===================== 10. Export summary metrics table =====================
summary_rows = [{'Metric': k, 'Observed': round(v, 4)} for k, v in obs_metrics.items()]
summary_df = pd.DataFrame(summary_rows)
summary_df.to_excel(os.path.join(save_root, 'NestedCV_Observed_Metrics.xlsx'), index=False)

print("\n" + "=" * 80)
print("Nested CV analysis completed. Output directory: 05_nested_cv_ROC/")
print("=" * 80)