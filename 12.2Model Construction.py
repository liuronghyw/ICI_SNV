# 12.2 Model Construction
# 2026-01-04
# Wang Haoyi

# ---------- 0_Multi_DataProcess ------
import os
import pandas as pd
from itertools import combinations

working_dir = "E:/RFile/GtPro_2025/6.model/2.pan_cancer"
output_root = os.path.join(working_dir, "4.multi")

modalities = {
    "SNP": {
        "train": os.path.join(working_dir, "1.snp", "data", "train_feature_count.csv"),
        "test":  os.path.join(working_dir, "1.snp", "data", "test_feature_count.csv"),
        "All": os.path.join(working_dir, "1.snp", "data", "Feature_count.csv"),
        "biomarker": os.path.join(working_dir, "1.snp", "xMarkFinder", "Train_candidate_biomarker.csv"),
    },
    "Species": {
        "train": os.path.join(working_dir, "2.species", "data", "train_feature_count.csv"),
        "test":  os.path.join(working_dir, "2.species", "data", "test_feature_count.csv"),
        "All": os.path.join(working_dir, "2.species", "data", "Feature_count.csv"),
        "biomarker": os.path.join(working_dir, "2.species", "xMarkFinder", "Train_candidate_biomarker.csv"),
    },
    "Genes": {
        "train": os.path.join(working_dir, "3.genes", "data", "train_feature_count.csv"),
        "test":  os.path.join(working_dir, "3.genes", "data", "test_feature_count.csv"),
        "All": os.path.join(working_dir, "3.genes", "data", "Feature_count.csv"),
        "biomarker": os.path.join(working_dir, "3.genes", "xMarkFinder", "Train_candidate_biomarker.csv"),
    },
}

train_meta_path = os.path.join(working_dir, "3.genes", "data", "train_metadata.csv")
test_meta_path  = os.path.join(working_dir, "3.genes", "data", "test_metadata.csv")
metadata_path = os.path.join(working_dir, "3.genes", "data", "metadata.csv")

train_meta = pd.read_csv(train_meta_path)
test_meta  = pd.read_csv(test_meta_path)
metadata = pd.read_csv(metadata_path)

features_train = {k: pd.read_csv(v["train"]) for k, v in modalities.items()}
features_test  = {k: pd.read_csv(v["test"])  for k, v in modalities.items()}
features_all   = {k: pd.read_csv(v["All"])   for k, v in modalities.items()}
features_biomarker = {k: pd.read_csv(v["biomarker"]) for k, v in modalities.items()}

for fdict in (features_train, features_test, features_all, features_biomarker):
    for k, df in fdict.items():
        df.rename(columns={df.columns[0]: "SampleID"}, inplace=True)

keys = list(modalities.keys())
all_sets = [combo for r in range(2, len(keys)+1) for combo in combinations(keys, r)]

for combo in all_sets:
    name = "+".join(combo)
    print(f"Processing combination: {name}")

    merged_train = features_train[combo[0]]
    for key in combo[1:]:
        merged_train = pd.merge(merged_train, features_train[key], on="SampleID", how="inner")

    merged_test = features_test[combo[0]]
    for key in combo[1:]:
        merged_test = pd.merge(merged_test, features_test[key], on="SampleID", how="inner")

    merged_all = features_all[combo[0]]
    for key in combo[1:]:
        merged_all = pd.merge(merged_all, features_all[key], on="SampleID", how="inner")

    merged_biomarker = features_biomarker[combo[0]]
    for key in combo[1:]:
        merged_biomarker = pd.merge(merged_biomarker, features_biomarker[key], on="SampleID", how="inner")

    aligned_train_meta = train_meta[train_meta["SAMPLE"].isin(merged_train["SampleID"])]
    aligned_train_meta = aligned_train_meta.set_index("SAMPLE").loc[merged_train["SampleID"]].reset_index()

    aligned_test_meta = test_meta[test_meta["SAMPLE"].isin(merged_test["SampleID"])]
    aligned_test_meta = aligned_test_meta.set_index("SAMPLE").loc[merged_test["SampleID"]].reset_index()

    out_dir = os.path.join(output_root, "data", name)
    os.makedirs(out_dir, exist_ok=True)

    merged_train.to_csv(os.path.join(out_dir, "train_feature_count.csv"), index=False)
    aligned_train_meta.to_csv(os.path.join(out_dir, "train_metadata.csv"), index=False)
    merged_test.to_csv(os.path.join(out_dir, "test_feature_count.csv"), index=False)
    aligned_test_meta.to_csv(os.path.join(out_dir, "test_metadata.csv"), index=False)
    metadata.to_csv(os.path.join(out_dir, "metadata.csv"), index=False)
    merged_all.to_csv(os.path.join(out_dir, "Feature_count.csv"), index=False)
    merged_biomarker.to_csv(os.path.join(out_dir, "Train_candidate_biomarker.csv"), index=False)

print("All combinations processed successfully")

# ---------- 1_SNP_Datafilter ------
import polars as pl
import os

with open("6.model/4.pan_cancer/1.snp/pan_cancer_snp_id.txt") as f:
    SNP_id = [line.strip() for line in f if line.strip()]

for dataset in ["PRJNA397906", "PRJNA762360", "PRJNA770295", "PRJEB43119", "PRJEB22863_RCC", "PRJEB22863_NSCLC"]:
    cols = pl.read_csv(
        f"4.rawData/3.snp_data/{dataset}.csv",
        n_rows=0
    ).columns

    first_col = cols[0]
    cols_to_read = [first_col] + [c for c in SNP_id if c in cols[1:]]
    print(dataset, "Columns to read:", len(cols_to_read))

    df = pl.read_csv(
        f"4.rawData/3.snp_data/{dataset}.csv",
        columns=cols_to_read
    )

    print(dataset, df.shape)
    os.makedirs("4.rawData/3.snp_data/filted", exist_ok=True)
    df.write_csv(f"4.rawData/3.snp_data/filted/{dataset}_0.005.csv")
    print(dataset, "Saved")

merged_df = None
for i in range(1, 13):
    cols = pl.read_csv(
        f"4.rawData/3.snp_data/PRJNA1023797_split/PRJNA1023797_{i}.csv",
        n_rows=0
    ).columns

    first_col = cols[0]
    cols_to_read = [first_col] + [c for c in SNP_id if c in cols[1:]]
    print(i, "Columns to read:", len(cols_to_read))

    df = pl.read_csv(
        f"4.rawData/3.snp_data/PRJNA1023797_split/PRJNA1023797_{i}.csv",
        columns=cols_to_read
    )
    df.write_csv(f"4.rawData/3.snp_data/PRJNA1023797_0.005/PRJNA1023797_{i}.csv")
    
    if merged_df is None:
        merged_df = df
    else:
        merged_df = merged_df.join(df, on=first_col, how="inner")

    print(i, "Merged shape:", merged_df.shape)

out_file = "4.rawData/3.snp_data/filted/PRJNA1023797_0.005.csv"
merged_df.write_csv(out_file)
print("Final file saved:", out_file)

# ---------- 2_Classifier_selection ------
#!/usr/bin/env python3

import numpy as np
import pandas as pd
import warnings
warnings.filterwarnings("ignore")
from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.metrics import roc_curve, auc, recall_score, precision_score, precision_recall_curve, f1_score, accuracy_score, roc_auc_score, matthews_corrcoef
import argparse

parser = argparse.ArgumentParser(description="Classifier Selection")
parser.add_argument('--Workplace', '-W', help='Input and output workplace')
parser.add_argument('--metadata', '-m', help='Input file: metadata')
parser.add_argument('--profile', '-p', help='Input file: microbial profile')
parser.add_argument('--exposure', '-e', help='The experiment group of interest')
parser.add_argument('--group', '-g', help='Column name of experimental group in metadata')
parser.add_argument('--seed', '-s', help='Random seed')
parser.add_argument('--output', '-o', help='Output file prefix: classifier selection result')
args = parser.parse_args()

metadata = pd.read_table(args.Workplace + args.metadata, sep=',', index_col=0)
data = pd.read_table(args.Workplace + args.profile, sep=',', index_col=0)
data = data.loc[metadata.index, :]
data_group = np.array([1 if i == str(args.exposure) else 0 for i in metadata[str(args.group)]])
RANDOM_SEED = int(args.seed)

class MachineLearning:
    def __init__(self):
        self.Method = {
            'Logisticl1': LogisticRegression(penalty='l1', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'Logisticl2': LogisticRegression(penalty='l2', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'DecisionTree': DecisionTreeClassifier(class_weight='balanced', random_state=RANDOM_SEED),
            'RandomForest': RandomForestClassifier(oob_score=True, class_weight='balanced', random_state=RANDOM_SEED),
            'GradientBoost': GradientBoostingClassifier(random_state=RANDOM_SEED),
            'KNeighbors': KNeighborsClassifier(n_neighbors=3),
            'SVC': SVC(class_weight='balanced', random_state=RANDOM_SEED, probability=True)
        }

    def scoring(self, clf, x, y):
        proba = clf.predict_proba(x)[:, 1]
        pred = clf.predict(x)
        TP = ((pred == 1) & (y == 1)).sum()
        FP = ((pred == 1) & (y == 0)).sum()
        TN = ((pred == 0) & (y == 0)).sum()
        FN = ((pred == 0) & (y == 1)).sum()
        spe = TN / float(FP + TN)
        sen = recall_score(y, pred)
        precision, recall, _ = precision_recall_curve(y, proba)
        aupr = auc(recall, precision)
        precision = precision_score(y, pred)
        accuracy = accuracy_score(y, pred)
        auroc = roc_auc_score(y, proba)
        f1 = f1_score(y, pred)
        mcc = matthews_corrcoef(y, pred)
        return [sen, spe, precision, accuracy, f1, auroc, aupr, mcc]

    def try_Classifiers(self, X, Y):
        results = []
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=RANDOM_SEED)
        for method, clf in self.Method.items():
            self_scores = []
            cross_scores = []
            for train_index, test_index in skf.split(X, Y):
                X_train, X_test = X[train_index], X[test_index]
                Y_train, Y_test = Y[train_index], Y[test_index]
                clf.fit(X_train, Y_train)
                self_scores.append(self.scoring(clf, X_train, Y_train))
                cross_scores.append(self.scoring(clf, X_test, Y_test))
            self_scores = list(pd.DataFrame(self_scores).mean())
            cross_scores = list(pd.DataFrame(cross_scores).mean())
            row = [method]
            row.extend(self_scores)
            row.extend(cross_scores)
            results.append(row)
        select_results = pd.DataFrame(results, columns=[
            'classifier', 'self_sensitivity', 'self_specifity', 'self_precision',
            'self_accuracy', 'self_f1', 'self_auroc', 'self_aupr', 'self_mcc',
            'cross_sensitivity', 'cross_specifity', 'cross_precision',
            'cross_accuracy', 'cross_f1', 'cross_auroc', 'cross_aupr', 'cross_mcc'
        ])
        return select_results

ML = MachineLearning()
result = ML.try_Classifiers(data.values, data_group)
result = result[['classifier', 'cross_auroc', 'cross_mcc', 'cross_aupr', 'cross_accuracy',
                 'cross_precision', 'cross_specifity', 'cross_sensitivity', 'cross_f1']]
result.to_csv(args.Workplace + args.output + "_classifier_selection.csv", sep=',')
print("FINISH")

# ---------- 3_Feature_effectiveness_evaluation ------
#!/usr/bin/env python3

import pandas as pd
import numpy as np
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.metrics import roc_curve, auc
from numpy import interp
import argparse

parser = argparse.ArgumentParser(description="Feature effectiveness evaluation")
parser.add_argument('--Workplace', '-W', help='Input and output workplace')
parser.add_argument('--metadata', '-m', help='Input file: metadata')
parser.add_argument('--profile', '-p', help='Input file: microbial profile')
parser.add_argument('--exposure', '-e', help='The experiment group of interest')
parser.add_argument('--group', '-g', help='Column name of experimental group in metadata')
parser.add_argument('--cohort', '-b', help='Batch column name')
parser.add_argument('--classifier', '-c', help='Selected classifier')
parser.add_argument('--seed', '-s', help='Random seed')
parser.add_argument('--threshold', '-t', help='AUC threshold')
parser.add_argument('--output', '-o', help='Output file prefix: feature effectiveness evaluation result')
args = parser.parse_args()

metadata = pd.read_table(args.Workplace + args.metadata, sep=',', index_col=0)
feat_diff = pd.read_table(args.Workplace + args.profile, sep=',', index_col=0)
data_group = np.array([1 if i == str(args.exposure) else 0 for i in metadata[str(args.group)]])
data_cohort = metadata[args.cohort]
RANDOM_SEED = int(args.seed)
opt_clf = args.classifier
auc_threshold = float(args.threshold)

class MachineLearning:
    def __init__(self):
        self.Method = {
            'LRl1': LogisticRegression(penalty='l1', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'LRl2': LogisticRegression(penalty='l2', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'DT': DecisionTreeClassifier(class_weight='balanced', random_state=RANDOM_SEED),
            'RF': RandomForestClassifier(oob_score=True, class_weight='balanced', random_state=RANDOM_SEED),
            'GB': GradientBoostingClassifier(random_state=RANDOM_SEED),
            'KNN': KNeighborsClassifier(n_neighbors=3),
            'SVC': SVC(class_weight='balanced', random_state=RANDOM_SEED, probability=True)
        }

    def crossvalidation_auc(self, data, data_group, data_cohort):
        aucs = []
        tprs = []
        mean_fpr = np.linspace(0, 1, 100)
        clf = self.Method[opt_clf]

        n_groups = len(set(data_cohort))

        if n_groups >= 2:
            n_splits = min(5, n_groups)
            splitor = GroupKFold(n_splits=n_splits).split(data, data_group, data_cohort)
        else:
            n_splits = min(5, len(data_group))
            if n_splits < 2:
                raise ValueError("Insufficient samples for cross-validation")
            splitor = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=RANDOM_SEED).split(data, data_group)

        for train_index, test_index in splitor:
            y_train, y_test = data_group[train_index], data_group[test_index]
            X_train, X_test = np.array(data)[train_index], np.array(data)[test_index]
            probas = clf.fit(X_train, y_train).predict_proba(X_test)
            fpr, tpr, _ = roc_curve(y_test, probas[:, 1])
            roc_auc = auc(fpr, tpr)
            aucs.append(roc_auc)
            tprs.append(interp(mean_fpr, fpr, tpr))
            tprs[-1][0] = 0.0

        mean_tpr = np.mean(tprs, axis=0)
        mean_tpr[-1] = 1.0
        mean_auc = auc(mean_fpr, mean_tpr)
        return mean_auc

    def get_feature_auc(self, data, data_group, data_cohort):
        feature_auc = pd.DataFrame(columns=['auc'], index=list(data.columns))
        for i in list(data.columns):
            feature_auc.loc[i, :] = self.crossvalidation_auc(pd.DataFrame(data.loc[:, i]), data_group, data_cohort)
        feature_auc = feature_auc.sort_values('auc', ascending=False)
        return feature_auc

ML = MachineLearning()
feature_auc = ML.get_feature_auc(feat_diff, data_group, data_cohort)
effective_feature = feat_diff.loc[:, feature_auc[feature_auc['auc'] > auc_threshold].index]

feature_auc.to_csv(args.Workplace + args.output + "_feature_auc.csv", sep=',')
effective_feature.to_csv(args.Workplace + args.output + '_effective_feature.csv', sep=',')
print("FINISH")

# ---------- 4_Collinear_feature_exclusion ------
#!/usr/bin/env python3

import pandas as pd
import numpy as np
import argparse

parser = argparse.ArgumentParser(description="Collinear feature exclusion")
parser.add_argument('--Workplace', '-W', help='Input and output workplace')
parser.add_argument('--profile', '-p', help='Input file: microbial profile')
parser.add_argument('--threshold', '-t', help='Correlation threshold')
parser.add_argument('--output', '-o', help='Output file prefix: collinear feature exclusion result')
args = parser.parse_args()

data = pd.read_table(args.Workplace + args.profile, sep=',', index_col=0)
corr_threshold = float(args.threshold)

def feature_correlation(data, corr_threshold):
    corrdf = data.corr(method='spearman')
    corrdf[corrdf == 1] = 0
    i = 0
    while i < len(corrdf.index):
        corrdf = corrdf[abs(corrdf.iloc[i, :]) < corr_threshold]
        corrdf = corrdf.loc[:, (corrdf.index)]
        i += 1
    self_effective_feature = data.loc[:, corrdf.index]
    return corrdf, self_effective_feature

corrdf, self_effective_feature = feature_correlation(data, corr_threshold)
corrdf.to_csv(args.Workplace + args.output + "_feature_correlation.csv", sep=',')
self_effective_feature.to_csv(args.Workplace + args.output + "_uncorrelated_effective_feature.csv", sep=',')
print("FINISH")

# ---------- 5_Recursive_feature_elimination ------
#!/usr/bin/env python3

import pandas as pd
import numpy as np
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.metrics import roc_curve, auc
from sklearn.inspection import permutation_importance
from numpy import interp
import copy
import argparse

parser = argparse.ArgumentParser(description="Recursive feature elimination")
parser.add_argument('--Workplace', '-W', help='Input and output workplace')
parser.add_argument('--metadata', '-m', help='Input file: metadata')
parser.add_argument('--profile', '-p', help='Input file: microbial profile')
parser.add_argument('--exposure', '-e', help='The experiment group of interest')
parser.add_argument('--group', '-g', help='Column name of experimental group in metadata')
parser.add_argument('--classifier', '-c', help='Selected classifier')
parser.add_argument('--seed', '-s', help='Random seed')
parser.add_argument('--output', '-o', help='Output file prefix: recursive feature elimination result')
args = parser.parse_args()

metadata = pd.read_table(args.Workplace + args.metadata, sep=',', index_col=0)
data = pd.read_table(args.Workplace + args.profile, sep=',', index_col=0)
data_group = np.array([1 if i == str(args.exposure) else 0 for i in metadata[str(args.group)]])
RANDOM_SEED = int(args.seed)
opt_clf = args.classifier

class MachineLearning:
    def __init__(self):
        self.Method = {
            'LRl1': LogisticRegression(penalty='l1', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'LRl2': LogisticRegression(penalty='l2', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'DT': DecisionTreeClassifier(class_weight='balanced', random_state=RANDOM_SEED),
            'RF': RandomForestClassifier(oob_score=True, class_weight='balanced', random_state=RANDOM_SEED),
            'GB': GradientBoostingClassifier(random_state=RANDOM_SEED),
            'KNN': KNeighborsClassifier(n_neighbors=3),
            'SVC': SVC(class_weight='balanced', random_state=RANDOM_SEED, probability=True)
        }

    def crossvalidation_auc(self, data, data_group, data_cohort):
        aucs = []
        tprs = []
        mean_fpr = np.linspace(0, 1, 100)
        i = 0
        clf = self.Method[opt_clf]
        if len(data_cohort) > 0:
            splitor = GroupKFold(n_splits=len(set(data_cohort))).split(data, data_group, data_cohort)
        else:
            splitor = StratifiedKFold(n_splits=3, shuffle=True, random_state=RANDOM_SEED).split(data, data_group)

        for train_index, test_index in splitor:
            y_train, y_test = data_group[train_index], data_group[test_index]
            X_train, X_test = np.array(data)[train_index], np.array(data)[test_index]
            probas = clf.fit(X_train, y_train).predict_proba(X_test)
            fpr, tpr, thresholds = roc_curve(y_test, probas[:, 1])
            roc_auc = auc(fpr, tpr)
            aucs.append(roc_auc)
            tprs.append(interp(mean_fpr, fpr, tpr))
            tprs[-1][0] = 0.0
            i += 1
        mean_tpr = np.mean(tprs, axis=0)
        mean_tpr[-1] = 1.0
        mean_auc = auc(mean_fpr, mean_tpr)
        return mean_auc

    def feature_imps(self, data, data_group):
        clf = self.Method[opt_clf].fit(data.values, data_group)
        result = permutation_importance(clf, data.values, data_group, n_repeats=10, random_state=RANDOM_SEED)
        perm_sorted_idx = result.importances_mean.argsort()
        return result, perm_sorted_idx

    def RFE2(self, data, data_group):
        select = list(data.columns)
        best_auc = 0
        best_feature = []
        while len(select) > 1:
            aucs = []
            for i in select:
                temp = copy.deepcopy(select)
                temp.remove(i)
                auc = self.crossvalidation_auc(data.loc[:, temp], data_group, [])
                aucs.append([temp, auc])
            select, auc = sorted(aucs, key=lambda x: x[1], reverse=True)[0]
            if auc >= best_auc:
                best_auc = auc
                best_feature = select
            print('Feature number:', len(select), 'Best_AUC:', round(best_auc, 3), round(auc, 3))
        return best_auc, best_feature

ML = MachineLearning()
_, optimal_biomarkers = ML.RFE2(data, data_group)
data.loc[:, optimal_biomarkers].to_csv(args.Workplace + args.output + "_candidate_biomarker.csv", sep=',')
print("FINISH")

# ---------- 6_Hyperparameter_tuning ------
#!/usr/bin/env python3

import numpy as np
import pandas as pd
import warnings
warnings.filterwarnings("ignore")
from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.metrics import roc_curve, auc, recall_score, precision_score, precision_recall_curve, f1_score, accuracy_score, roc_auc_score, matthews_corrcoef
from bayes_opt import BayesianOptimization
from scipy import interp
import matplotlib.pyplot as plt
import argparse

parser = argparse.ArgumentParser(description="Hyperparameter tuning and model construction")
parser.add_argument('--Workplace', '-W', help='Input and output workplace')
parser.add_argument('--metadata', '-m', help='Input file: metadata')
parser.add_argument('--profile', '-p', help='Input file: microbial profile')
parser.add_argument('--exposure', '-e', help='The experiment group of interest')
parser.add_argument('--group', '-g', help='Column name of experimental group in metadata')
parser.add_argument('--classifier', '-c', help='Selected classifier')
parser.add_argument('--seed', '-s', help='Random seed')
parser.add_argument('--output', '-o', help='Output file prefix: hyperparameter tuning and model construction result')
args = parser.parse_args()

metadata = pd.read_table(args.Workplace + args.metadata, sep=',', index_col=0)
opt_biomarker = pd.read_table(args.Workplace + args.profile, sep=',', index_col=0)
data_group = np.array([1 if i == str(args.exposure) else 0 for i in metadata[str(args.group)]])
RANDOM_SEED = int(args.seed)
opt_clf = args.classifier

class MachineLearning:
    def __init__(self):
        self.Method = {
            'LRl1': LogisticRegression(penalty='l1', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'LRl2': LogisticRegression(penalty='l2', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'DT': DecisionTreeClassifier(class_weight='balanced', random_state=RANDOM_SEED),
            'RF': RandomForestClassifier(max_samples=0.5, oob_score=True, max_features='sqrt',
                                        class_weight='balanced', random_state=RANDOM_SEED, min_samples_leaf=2),
            'GB': GradientBoostingClassifier(random_state=RANDOM_SEED),
            'KNN': KNeighborsClassifier(n_neighbors=3),
            'SVC': SVC(class_weight='balanced', random_state=RANDOM_SEED, probability=True)
        }

    def tune_parameter_cv(self, data, data_group, k_fold, **params):
        aucs = []
        tprs = []
        mean_fpr = np.linspace(0, 1, 100)
        i = 0
        splitor = StratifiedKFold(n_splits=k_fold, shuffle=True, random_state=RANDOM_SEED)
        clf = self.Method[opt_clf].set_params(**params)

        for train_index, test_index in splitor.split(data, data_group):
            y_train, y_test = data_group[train_index], data_group[test_index]
            X_train, X_test = np.array(data)[train_index], np.array(data)[test_index]
            probas = clf.fit(X_train, y_train).predict_proba(X_test)
            fpr, tpr, thresholds = roc_curve(y_test, probas[:, 1])
            roc_auc = auc(fpr, tpr)
            aucs.append(roc_auc)
            tprs.append(interp(mean_fpr, fpr, tpr))
            tprs[-1][0] = 0.0
            i += 1
        mean_tpr = np.mean(tprs, axis=0)
        mean_tpr[-1] = 1.0
        mean_auc = auc(mean_fpr, mean_tpr)
        return mean_auc

    def bayesian_optimise_rf(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=5):
        def rf_crossval(n_estimators, max_features, max_depth, max_samples, min_samples_leaf, min_samples_split):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                n_estimators=int(n_estimators),
                max_samples=max(min(max_samples, 0.999), 1e-3),
                max_features=max(min(max_features, 0.999), 1e-3),
                max_depth=int(max_depth),
                min_samples_leaf=int(min_samples_leaf),
                bootstrap=True,
                min_samples_split=int(min_samples_split),
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=rf_crossval,
            pbounds={
                "n_estimators": (100, 500),
                "max_features": (0.05, 0.9),
                "max_samples": (0.2, 0.9),
                "max_depth": (1, 3),
                "min_samples_leaf": (2, 10),
                "min_samples_split": (10, 30)
            }
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        tune_result = optimizer.max
        for param in ["n_estimators", "min_samples_leaf", "min_samples_split", "max_depth"]:
            tune_result['params'][param] = int(tune_result['params'][param])
        return tune_result

    def bayesian_optimise_l1(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=5):
        def l1_crossval(tol, C):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                tol=max(min(tol, 0.1), 1e-3),
                C=max(min(C, 0.999), 1e-3)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=l1_crossval,
            pbounds={
                "tol": (0.00000001, 0.1),
                "C": (0, 0.1)
            }
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        return optimizer.max

    def bayesian_optimise_l2(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=10):
        def l2_crossval(tol, C):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                tol=max(min(tol, 0.1), 1e-3),
                C=max(min(C, 0.999), 1e-8)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=l2_crossval,
            pbounds={
                "tol": (0.00000001, 0.01),
                "C": (1e-6, 0.0001)
            },
            allow_duplicate_points=True
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        return optimizer.max

    def bayesian_optimise_dt(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=5):
        def dt_crossval(min_samples_leaf, max_depth, min_samples_split):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                min_samples_leaf=max(min(min_samples_leaf, 0.999), 1e-3),
                min_samples_split=max(min(min_samples_split, 0.999), 1e-3),
                max_depth=int(max_depth)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=dt_crossval,
            pbounds={
                "min_samples_split": (0.1, 0.999),
                "min_samples_leaf": (0, 0.5),
                "max_depth": (1, 5)
            }
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        return optimizer.max

    def bayesian_optimise_gb(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=5):
        def gb_crossval(n_estimators, learning_rate, subsample, max_depth, max_features):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                n_estimators=int(n_estimators),
                learning_rate=max(min(learning_rate, 0.999), 1e-3),
                subsample=max(min(subsample, 0.999), 1e-3),
                max_depth=int(max_depth),
                max_features=max(min(max_features, 0.999), 1e-3),
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=gb_crossval,
            pbounds={
                "n_estimators": (10, 200),
                "learning_rate": (0.0001, 0.01),
                "subsample": (0.4, 1),
                "max_depth": (1, 5),
                "max_features": (0.1, 0.9)
            }
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        tune_result = optimizer.max
        tune_result['params']['n_estimators'] = int(tune_result['params']['n_estimators'])
        return tune_result

    def bayesian_optimise_svc(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=5):
        def svc_crossval(C):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                C=max(min(C, 0.999), 1e-3)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=svc_crossval,
            pbounds={
                "C": (0, 0.999)
            },
            allow_duplicate_points=True
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        return optimizer.max

    def bayesian_optimise_kn(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=5):
        def kn_crossval(n_neighbors):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                n_neighbors=int(n_neighbors)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=kn_crossval,
            pbounds={
                "n_neighbors": (1, 6)
            }
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        tune_result = optimizer.max
        tune_result['params']['n_neighbors'] = int(tune_result['params']['n_neighbors'])
        return tune_result

    def model_construction(self, data, data_group, params, k_fold):
        aucs = []
        tprs = []
        mean_fpr = np.linspace(0, 1, 100)
        plot_data = []
        i = 0
        sens = []
        spes = []
        pres = []
        f1s = []
        accus = []
        mccs = []
        auprs = []
        splitor = StratifiedKFold(n_splits=k_fold, shuffle=True, random_state=RANDOM_SEED)
        clf = self.Method[opt_clf].set_params(**params)

        for train_index, test_index in splitor.split(data, data_group):
            y_train, y_test = data_group[train_index], data_group[test_index]
            X_train, X_test = np.array(data)[train_index], np.array(data)[test_index]
            clf.fit(X_train, y_train)
            probas = clf.predict_proba(X_test)
            pred = clf.predict(X_test)
            sen = recall_score(y_test, pred)
            sens.append(sen)
            TP = ((pred == 1) & (y_test == 1)).sum()
            FP = ((pred == 1) & (y_test == 0)).sum()
            TN = ((pred == 0) & (y_test == 0)).sum()
            FN = ((pred == 0) & (y_test == 1)).sum()
            spe = TN / float(FP + TN)
            spes.append(spe)
            precision, recall, _ = precision_recall_curve(y_test, pred)
            aupr = auc(recall, precision)
            auprs.append(aupr)
            pre = precision_score(y_test, pred)
            pres.append(pre)
            f1 = f1_score(y_test, pred)
            f1s.append(f1)
            fpr, tpr, thresholds = roc_curve(y_test, probas[:, 1])
            roc_auc = auc(fpr, tpr)
            spes.append(spe)
            aucs.append(roc_auc)
            mcc = matthews_corrcoef(y_test, pred)
            mccs.append(mcc)
            accu = accuracy_score(y_test, pred)
            accus.append(accu)
            tprs.append(interp(mean_fpr, fpr, tpr))
            tprs[-1][0] = 0.0
            plot_data.append([fpr, tpr, 'ROC Fold %d(AUC = %0.2f)' % (i + 1, roc_auc)])
            i += 1
        mean_tpr = np.mean(tprs, axis=0)
        mean_tpr[-1] = 1.0
        mean_auc = auc(mean_fpr, mean_tpr)
        mean_spe = np.mean(spes)
        mean_sen = np.mean(sens)
        mean_pre = np.mean(pres)
        mean_f1 = np.mean(f1s)
        mean_accu = np.mean(accus)
        mean_aupr = np.mean(auprs)
        mean_mcc = np.mean(mccs)
        return clf, mean_auc, mean_aupr, mean_mcc, mean_spe, mean_sen, mean_pre, mean_f1, mean_accu, (plot_data, mean_fpr, mean_tpr, tprs, aucs, np.std(aucs))

    def plot_auc(self, model_result):
        lines, mean_fpr, mean_tpr, tprs, aucs, std_auc = model_result[9]
        mean_auc = model_result[1]
        font1 = {'weight': 'normal', 'size': 12}
        font2 = {'weight': 'normal', 'size': 16}
        plt.figure(1, (6, 5.5), dpi=300)
        fig, ax = plt.subplots(figsize=(6, 5.5))
        for fpr, tpr, label in lines:
            plt.plot(fpr, tpr, lw=1, alpha=0.3)
        plt.plot([0, 1], [0, 1], ls='--', lw=2, color='r')
        plt.plot(mean_fpr, mean_tpr, color='b', lw=2.5, label='Mean ROC(AUC=%0.2f $\pm$ %0.2f)' % (mean_auc, std_auc))
        std_tpr = np.std(tprs, axis=0)
        tprs_upper = np.minimum(mean_tpr + std_tpr, 1)
        tprs_lower = np.maximum(mean_tpr - std_tpr, 0)
        plt.fill_between(mean_fpr, tprs_lower, tprs_upper, color='grey', alpha=.2, label=r'$\pm$ 1 std. dev.')
        plt.xlabel('False Positive Rate', fontsize=13)
        plt.ylabel('True Positive Rate', fontsize=13)
        plt.legend(loc='lower right', prop=font1)
        plt.xlim([-0.05, 1.05])
        plt.ylim([-0.05, 1.05])
        plt.xlabel('False Positive Rate', font2)
        plt.ylabel('True Positive Rate', font2)
        plt.yticks(size=13)
        plt.xticks(size=13)
        return plt

ML = MachineLearning()
dict_tune = {
    'LRl1': ML.bayesian_optimise_l1,
    'LRl2': ML.bayesian_optimise_l2,
    'DT': ML.bayesian_optimise_dt,
    'RF': ML.bayesian_optimise_rf,
    'GB': ML.bayesian_optimise_gb,
    'KNN': ML.bayesian_optimise_kn,
    'SVC': ML.bayesian_optimise_svc
}

tune_result = dict_tune[opt_clf](opt_biomarker, data_group, ML.tune_parameter_cv, k_fold=5)
print("Optimal hyperparameter set:", tune_result['params'])
with open(args.Workplace + args.output + "_" + args.classifier + "_best_param.csv", 'w') as file:
    for k, v in tune_result['params'].items():
        file.write(str(k) + ' ' + str(v) + '\n')

model_result = ML.model_construction(opt_biomarker, data_group, tune_result['params'], k_fold=5)
model_cv_value = pd.DataFrame(model_result[1:9], columns=['Value'],
                               index=['AUC', 'AUPR', 'MCC', 'Specificity', 'Sensitivity', 'Precision', 'F1', 'Accuracy'])
model_cv_value.to_csv(args.Workplace + args.output + "_" + args.classifier + "_optimal_cross_validation.csv", sep=',')
print(model_cv_value)

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42
auc_fig = ML.plot_auc(model_result)
auc_fig.title("ROC curve of the best model", fontsize=20, fontweight='bold', pad=20)
auc_fig.savefig(args.Workplace + args.output + "_" + args.classifier + "_cross_validation_auc.pdf", bbox_inches='tight')
auc_fig.savefig(args.Workplace + args.output + "_" + args.classifier + "_cross_validation_auc.svg", bbox_inches='tight', format='svg')
print("FINISH")

# ---------- 7_Validation ------
#!/usr/bin/env python3

import numpy as np
import pandas as pd
import warnings
warnings.filterwarnings("ignore")
from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.metrics import roc_curve, auc, recall_score, precision_score, precision_recall_curve, f1_score, accuracy_score, roc_auc_score, matthews_corrcoef
from bayes_opt import BayesianOptimization
from scipy import interp
import seaborn as sns
import matplotlib.pyplot as plt
import argparse

parser = argparse.ArgumentParser(description="Internal validation")
parser.add_argument('--Workplace', '-W', help='Input and output workplace')
parser.add_argument('--metadata', '-m', help='Input file: metadata')
parser.add_argument('--profile', '-p', help='Input file: microbial profile')
parser.add_argument('--exposure', '-e', help='The experiment group of interest')
parser.add_argument('--group', '-g', help='Column name of experimental group in metadata')
parser.add_argument('--batch', '-b', help='Column name of batch')
parser.add_argument('--classifier', '-c', help='Selected classifier')
parser.add_argument('--seed', '-s', help='Random seed')
parser.add_argument('--output', '-o', help='Output file prefix: Internal validation result')
args = parser.parse_args()

metadata = pd.read_table(args.Workplace + args.metadata, sep=',', index_col=0)
opt_biomarker = pd.read_table(args.Workplace + args.profile, sep=',', index_col=0)
data_group = np.array([1 if i == str(args.exposure) else 0 for i in metadata[str(args.group)]])
RANDOM_SEED = int(args.seed)
opt_clf = args.classifier

class MachineLearning:
    def __init__(self):
        self.Method = {
            'LRl1': LogisticRegression(penalty='l1', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'LRl2': LogisticRegression(penalty='l2', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'DT': DecisionTreeClassifier(class_weight='balanced', random_state=RANDOM_SEED),
            'RF': RandomForestClassifier(oob_score=True, class_weight='balanced', random_state=RANDOM_SEED),
            'GB': GradientBoostingClassifier(random_state=RANDOM_SEED),
            'KNN': KNeighborsClassifier(n_neighbors=3),
            'SVC': SVC(class_weight='balanced', random_state=RANDOM_SEED, probability=True)
        }

    def tune_parameter_cv(self, data, data_group, k_fold, **params):
        aucs = []
        tprs = []
        mean_fpr = np.linspace(0, 1, 100)
        i = 0
        splitor = StratifiedKFold(n_splits=k_fold, shuffle=True, random_state=RANDOM_SEED)
        clf = self.Method[opt_clf].set_params(**params)

        for train_index, test_index in splitor.split(data, data_group):
            y_train, y_test = data_group[train_index], data_group[test_index]
            X_train, X_test = np.array(data)[train_index], np.array(data)[test_index]
            probas = clf.fit(X_train, y_train).predict_proba(X_test)
            fpr, tpr, thresholds = roc_curve(y_test, probas[:, 1])
            roc_auc = auc(fpr, tpr)
            aucs.append(roc_auc)
            tprs.append(interp(mean_fpr, fpr, tpr))
            tprs[-1][0] = 0.0
            i += 1
        mean_tpr = np.mean(tprs, axis=0)
        mean_tpr[-1] = 1.0
        mean_auc = auc(mean_fpr, mean_tpr)
        return mean_auc

    def bayesian_optimise_rf(self, X, y, clf_kfold, k_fold, n_iter=50, init_points=5):
        def rf_crossval(n_estimators, max_features, max_depth, max_samples):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                n_estimators=int(n_estimators),
                max_samples=max(min(max_samples, 0.999), 1e-3),
                max_features=max(min(max_features, 0.999), 1e-3),
                max_depth=int(max_depth),
                bootstrap=True
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=rf_crossval,
            pbounds={
                "n_estimators": (10, 500),
                "max_features": (0.1, 0.999),
                "max_samples": (0.1, 0.999),
                "max_depth": (1, 5)
            }
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        tune_result = optimizer.max
        tune_result['params']['n_estimators'] = int(tune_result['params']['n_estimators'])
        return tune_result

    def bayesian_optimise_l1(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=5):
        def l1_crossval(tol, C):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                tol=max(min(tol, 0.1), 1e-3),
                C=max(min(C, 0.999), 1e-3)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=l1_crossval,
            pbounds={
                "tol": (0.00000001, 0.1),
                "C": (0, 0.999)
            }
        )
        optimizer.set_gp_params(allow_duplicate_points=True)
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        return optimizer.max

    def bayesian_optimise_l2(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=5):
        def l2_crossval(tol, C):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                tol=max(min(tol, 0.1), 1e-3),
                C=max(min(C, 0.999), 1e-3)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            allow_duplicate_points=True,
            f=l2_crossval,
            pbounds={
                "tol": (1e-8, 0.1),
                "C": (1e-8, 0.999)
            }
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        return optimizer.max

    def bayesian_optimise_dt(self, X, y, clf_kfold, k_fold, n_iter=50, init_points=5):
        def dt_crossval(min_samples_leaf, max_depth, min_samples_split):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                min_samples_leaf=max(min(min_samples_leaf, 0.999), 1e-3),
                min_samples_split=max(min(min_samples_split, 0.999), 1e-3),
                max_depth=int(max_depth)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=dt_crossval,
            pbounds={
                "min_samples_split": (0.1, 0.999),
                "min_samples_leaf": (0.00001, 0.5),
                "max_depth": (1, 5)
            }
        )
        optimizer.set_gp_params(allow_duplicate_points=True)
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        return optimizer.max

    def bayesian_optimise_gb(self, X, y, clf_kfold, k_fold, n_iter=50, init_points=5):
        def gb_crossval(n_estimators, learning_rate, subsample, max_depth, max_features):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                n_estimators=int(n_estimators),
                learning_rate=max(min(learning_rate, 0.999), 1e-3),
                subsample=max(min(subsample, 0.999), 1e-3),
                max_depth=int(max_depth),
                max_features=max(min(subsample, 0.999), 1e-3)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=gb_crossval,
            pbounds={
                "n_estimators": (10, 500),
                "learning_rate": (0, 1),
                "subsample": (0.4, 1),
                "max_depth": (1, 5),
                "max_features": (0.1, 0.999)
            }
        )
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        tune_result = optimizer.max
        tune_result['params']['n_estimators'] = int(tune_result['params']['n_estimators'])
        return tune_result

    def bayesian_optimise_svc(self, X, y, clf_kfold, k_fold, n_iter=100, init_points=5):
        def svc_crossval(C):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                C=max(min(C, 0.999), 1e-3)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=svc_crossval,
            pbounds={
                "C": (0, 0.999)
            }
        )
        optimizer.set_gp_params(allow_duplicate_points=True)
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        return optimizer.max

    def bayesian_optimise_kn(self, X, y, clf_kfold, k_fold, n_iter=50, init_points=5):
        def kn_crossval(n_neighbors):
            return clf_kfold(
                data=X,
                data_group=y,
                k_fold=k_fold,
                n_neighbors=int(n_neighbors)
            )

        optimizer = BayesianOptimization(
            random_state=RANDOM_SEED,
            f=kn_crossval,
            pbounds={
                "n_neighbors": (1, 6)
            }
        )
        optimizer.set_gp_params(allow_duplicate_points=True)
        optimizer.maximize(n_iter=n_iter, init_points=init_points)
        print("Final result:", optimizer.max)
        tune_result = optimizer.max
        tune_result['params']['n_neighbors'] = int(tune_result['params']['n_neighbors'])
        return tune_result

    def model_construction(self, data, data_group, params, k_fold):
        aucs = []
        tprs = []
        mean_fpr = np.linspace(0, 1, 100)
        plot_data = []
        i = 0
        sens = []
        spes = []
        pres = []
        f1s = []
        accus = []
        mccs = []
        auprs = []
        splitor = StratifiedKFold(n_splits=k_fold, shuffle=True, random_state=RANDOM_SEED)
        clf = self.Method[opt_clf].set_params(**params)

        for train_index, test_index in splitor.split(data, data_group):
            y_train, y_test = data_group[train_index], data_group[test_index]
            X_train, X_test = np.array(data)[train_index], np.array(data)[test_index]
            clf.fit(X_train, y_train)
            probas = clf.predict_proba(X_test)
            pred = clf.predict(X_test)
            sen = recall_score(y_test, pred)
            sens.append(sen)
            TP = ((pred == 1) & (y_test == 1)).sum()
            FP = ((pred == 1) & (y_test == 0)).sum()
            TN = ((pred == 0) & (y_test == 0)).sum()
            FN = ((pred == 0) & (y_test == 1)).sum()
            spe = TN / float(FP + TN)
            spes.append(spe)
            precision, recall, _ = precision_recall_curve(y_test, pred)
            aupr = auc(recall, precision)
            auprs.append(aupr)
            pre = precision_score(y_test, pred)
            pres.append(pre)
            f1 = f1_score(y_test, pred)
            f1s.append(f1)
            fpr, tpr, thresholds = roc_curve(y_test, probas[:, 1])
            roc_auc = auc(fpr, tpr)
            spes.append(spe)
            mcc = matthews_corrcoef(y_test, pred)
            mccs.append(mcc)
            aucs.append(roc_auc)
            accu = accuracy_score(y_test, pred)
            accus.append(accu)
            tprs.append(interp(mean_fpr, fpr, tpr))
            tprs[-1][0] = 0.0
            plot_data.append([fpr, tpr, 'ROC Fold %d(AUC = %0.2f)' % (i + 1, roc_auc)])
            i += 1
        mean_tpr = np.mean(tprs, axis=0)
        mean_tpr[-1] = 1.0
        mean_auc = auc(mean_fpr, mean_tpr)
        mean_spe = np.mean(spes)
        mean_sen = np.mean(sens)
        mean_pre = np.mean(pres)
        mean_f1 = np.mean(f1s)
        mean_accu = np.mean(accus)
        mean_aupr = np.mean(auprs)
        mean_mcc = np.mean(mccs)
        return clf, mean_auc, mean_aupr, mean_mcc, mean_spe, mean_sen, mean_pre, mean_f1, mean_accu, (plot_data, mean_fpr, mean_tpr, tprs, aucs, np.std(aucs))

    def internal_eval(self, X_train, X_test, y_train, y_test, params):
        clf = self.Method[opt_clf].set_params(**params).fit(X_train, y_train)
        pred = clf.predict(X_test)
        probas = clf.predict_proba(X_test)
        fpr, tpr, thresholds = roc_curve(y_test, probas[:, 1])
        roc_auc = auc(fpr, tpr)
        sen = recall_score(y_test, pred)
        precision, recall, _ = precision_recall_curve(y_test, pred)
        aupr = auc(recall, precision)
        mcc = matthews_corrcoef(y_test, pred)
        TP = ((pred == 1) & (y_test == 1)).sum()
        FP = ((pred == 1) & (y_test == 0)).sum()
        TN = ((pred == 0) & (y_test == 0)).sum()
        spe = TN / float(FP + TN) if (FP + TN) > 0 else 0
        pre = precision_score(y_test, pred)
        f1 = f1_score(y_test, pred)
        accu = accuracy_score(y_test, pred)
        return roc_auc, aupr, mcc, spe, sen, pre, f1, accu

    def cohort_validation(self, cohorts, metric):
        evals = pd.DataFrame(columns=cohorts, index=cohorts)
        for i in cohorts:
            for j in cohorts:
                evals.loc[i, j] = self.internal_eval(eval("Cohort" + i), eval("Cohort" + j),
                                                     eval("Group" + i), eval("Group" + j),
                                                     eval("best_param" + i))[metric]
        for i in cohorts:
            evals.loc[i, i] = self.model_construction(eval("Cohort" + i), eval("Group" + i),
                                                      eval("best_param" + i), k_fold=5)[metric + 1]
        evals.loc['Average'] = evals.mean()
        evals = evals.append(pd.Series(name='LOCO'))
        for i in cohorts:
            evals.loc["LOCO", i] = self.internal_eval(eval("LOCO" + i), eval("Cohort" + i),
                                                      eval("LOCO_Group" + i), eval("Group" + i),
                                                      eval("LOCO_best_param" + i))[metric]
            evals['Average'] = evals.mean(axis=1)
        return evals

ML = MachineLearning()
cohorts = set(metadata[str(args.batch)])
datasets = locals()
for i in cohorts:
    datasets["Cohort" + str(i)] = opt_biomarker.loc[metadata[metadata[str(args.batch)] == i].index, :]
    datasets["Group" + str(i)] = np.array([1 if i == str(args.exposure) else 0 for i in metadata[metadata[str(args.batch)] == i][str(args.group)]])
    datasets["LOCO" + str(i)] = opt_biomarker.loc[metadata[metadata[str(args.batch)] != i].index, :]
    datasets['LOCO_Group' + str(i)] = np.array([1 if i == str(args.exposure) else 0 for i in metadata[metadata[str(args.batch)] != i][str(args.group)]])

dict_tune = {
    'LRl1': ML.bayesian_optimise_l1,
    'LRl2': ML.bayesian_optimise_l2,
    'DT': ML.bayesian_optimise_dt,
    'RF': ML.bayesian_optimise_rf,
    'GB': ML.bayesian_optimise_gb,
    'KNN': ML.bayesian_optimise_kn,
    'SVC': ML.bayesian_optimise_svc
}

params = locals()
for i in cohorts:
    tune_result = dict_tune[opt_clf](eval("Cohort" + i), eval("Group" + i), ML.tune_parameter_cv, k_fold=5)
    params["best_param" + str(i)] = tune_result['params']
    tune_result = dict_tune[opt_clf](eval("LOCO" + i), eval("LOCO_Group" + i), ML.tune_parameter_cv, k_fold=5)
    params["LOCO_best_param" + str(i)] = tune_result['params']

def validation_plot(plot_heatmap, metric):
    max_plot = np.array(plot_heatmap.max()).max()
    min_plot = np.array(plot_heatmap.min()).min()
    annot_kws = {"size": 20, "weight": "normal", "color": "black"}
    sns.set(font_scale=1.5)
    grid_kws = {"height_ratios": (lc, 1, 1), "width_ratios": (lc, 1)}
    f, axs = plt.subplots(3, 2, gridspec_kw=grid_kws)
    f.suptitle("Internal validation " + metric, fontsize=20, fontweight='bold', y=1.05)
    sns.heatmap(plot_heatmap.iloc[0:lc, 0:lc], cmap="YlGnBu", annot=True, ax=axs[0, 0],
                vmin=min_plot, vmax=max_plot, cbar=False, fmt='.2', annot_kws=annot_kws)
    axs[0, 0].xaxis.set_ticks_position('top')
    sns.heatmap(pd.DataFrame(plot_heatmap.loc['LOCO', cohorts]).T, cmap="YlGnBu", annot=True,
                ax=axs[2, 0], vmin=min_plot, vmax=max_plot, cbar=False, xticklabels=False,
                fmt='.2', annot_kws=annot_kws)
    axs[2, 0].set_yticklabels(["LOCO"], rotation='horizontal')
    sns.heatmap(pd.DataFrame(plot_heatmap.iloc[lc, 0:lc]).T, cmap="YlGnBu", annot=True,
                ax=axs[1, 0], vmin=min_plot, vmax=max_plot, cbar=False, xticklabels=False,
                fmt='.2', annot_kws=annot_kws)
    axs[1, 0].set_yticklabels(["Average"], rotation='horizontal')
    sns.heatmap(pd.DataFrame(plot_heatmap.iloc[0:lc, lc]), cmap="YlGnBu", annot=True,
                ax=axs[0, 1], vmin=min_plot, vmax=max_plot, cbar=False, yticklabels=False,
                fmt='.2', annot_kws=annot_kws)
    axs[0, 1].xaxis.set_ticks_position('top')
    sns.heatmap(pd.DataFrame(plot_heatmap.loc['Average', 'Average'], index=["Average"],
                             columns=["Average"]), cmap="YlGnBu", annot=True, ax=axs[1, 1],
                vmin=min_plot, vmax=max_plot, cbar=False, xticklabels=False, yticklabels=False,
                fmt='.2', annot_kws=annot_kws)
    sns.heatmap(pd.DataFrame(plot_heatmap.loc['LOCO', 'Average'], index=["LODO"],
                             columns=["Average"]), cmap="YlGnBu", annot=True, ax=axs[2, 1],
                vmin=min_plot, vmax=max_plot, cbar=False, xticklabels=False, yticklabels=False,
                fmt='.2', annot_kws=annot_kws)
    plt.subplots_adjust(wspace=.05, hspace=.1)
    return plt

metrics = ['AUC', 'AUPR', 'MCC', 'Specificity', 'Sensitivity', 'Precision', 'F1', 'Accuracy']
lc = len(cohorts)
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42
for i in range(8):
    evals = ML.cohort_validation(cohorts, i)
    evals.to_csv(args.Workplace + args.output + "_" + args.classifier + '_validation_' + metrics[i] + '.csv', sep=',')
    plot_heatmap = pd.DataFrame(evals, dtype='float')
    fig = validation_plot(plot_heatmap, metrics[i])
    plt.gcf().set_size_inches(14, 10)
    fig.savefig(args.Workplace + args.output + "_" + args.classifier + '_validation_' + metrics[i] + '.pdf', bbox_inches='tight')
    fig.savefig(args.Workplace + args.output + "_" + args.classifier + '_validation_' + metrics[i] + '.svg', bbox_inches='tight', format='svg')
print("FINISH")

# ---------- 8_Test ------
#!/usr/bin/env python3
import pandas as pd
import numpy as np
from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.metrics import roc_curve, auc, recall_score, precision_score, precision_recall_curve, f1_score, accuracy_score, roc_auc_score, matthews_corrcoef
from numpy import interp
import matplotlib.pyplot as plt
import argparse

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42

parser = argparse.ArgumentParser(description="External test result & plot")
parser.add_argument('--Workplace', '-W', help='Input and output workplace')
parser.add_argument('--metadata', '-m', help='Training set metadata')
parser.add_argument('--profile', '-p', help='Training set microbial profile')
parser.add_argument('--external_metadata', '-a', help='Test set metadata')
parser.add_argument('--external_profile', '-x', help='Test set microbial profile')
parser.add_argument('--exposure', '-e', help='The experiment group of interest')
parser.add_argument('--group', '-g', help='Column name of experimental group in metadata')
parser.add_argument('--classifier', '-c', help='Selected classifier')
parser.add_argument('--hyperparameter', '-r', help='Tuned hyperparameters')
parser.add_argument('--seed', '-s', help='Random seed')
parser.add_argument('--output', '-o', help='Output file prefix: External test result & plot')
args = parser.parse_args()

metadata = pd.read_table(args.Workplace + args.metadata, sep=',', index_col=0)
opt_biomarker = pd.read_table(args.Workplace + args.profile, sep=',', index_col=0)
data_group = np.array([1 if i == str(args.exposure) else 0 for i in metadata[str(args.group)]])

ex_metadata = pd.read_table(args.Workplace + args.external_metadata, sep=',', index_col=0)
ex_data = pd.read_table(args.Workplace + args.external_profile, sep=',', index_col=0)
ex_data_group = np.array([1 if i == str(args.exposure) else 0 for i in ex_metadata[str(args.group)]])
ex_data = pd.DataFrame(ex_data, columns=opt_biomarker.columns)
ex_data = ex_data.fillna(0)

RANDOM_SEED = int(args.seed)
opt_clf = args.classifier

params = {}
with open(args.Workplace + args.hyperparameter, 'r') as file:
    for line in file.readlines():
        line = line.strip()
        k = line.split(' ')[0]
        v = line.split(' ')[1]
        params[k] = v

best_param = [{k: int(v) if v.isdigit() else float(v) if v else None for k, v in d.items()} for d in [params]][0]

class MachineLearning:
    def __init__(self):
        self.Method = {
            'LRl1': LogisticRegression(penalty='l1', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'LRl2': LogisticRegression(penalty='l2', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'DT': DecisionTreeClassifier(class_weight='balanced', random_state=RANDOM_SEED),
            'RF': RandomForestClassifier(oob_score=True, class_weight='balanced', random_state=RANDOM_SEED),
            'GB': GradientBoostingClassifier(random_state=RANDOM_SEED),
            'KNN': KNeighborsClassifier(n_neighbors=3),
            'SVC': SVC(class_weight='balanced', random_state=RANDOM_SEED, probability=True)
        }

    def test_model(self, data, data_group, ex_data, ex_data_group, params):
        clf = self.Method[opt_clf].set_params(**params).fit(opt_biomarker, data_group)
        probas = clf.predict_proba(ex_data)
        pred = clf.predict(ex_data)
        sen = recall_score(ex_data_group, pred)
        precision, recall, _ = precision_recall_curve(ex_data_group, pred)
        aupr = auc(recall, precision)
        mcc = matthews_corrcoef(ex_data_group, pred)
        TP = ((pred == 1) & (ex_data_group == 1)).sum()
        FP = ((pred == 1) & (ex_data_group == 0)).sum()
        TN = ((pred == 0) & (ex_data_group == 0)).sum()
        FN = ((pred == 0) & (ex_data_group == 1)).sum()
        spe = TN / float(FP + TN)
        pre = precision_score(ex_data_group, pred)
        f1 = f1_score(ex_data_group, pred)
        fpr, tpr, thresholds = roc_curve(ex_data_group, probas[:, 1])
        roc_auc = auc(fpr, tpr)
        accu = accuracy_score(ex_data_group, pred)
        return clf, roc_auc, aupr, mcc, spe, sen, pre, f1, accu, fpr, tpr

    def plot_auc(self, fpr, tpr, auc):
        font1 = {'weight': 'normal', 'size': 12}
        font2 = {'weight': 'normal', 'size': 16}
        plt.figure(1, (6, 5.5), dpi=300)
        fig, ax = plt.subplots(figsize=(6, 5.5))
        plt.plot([0, 1], [0, 1], ls='--', lw=2, color='r')
        plt.plot(fpr, tpr, color='b', lw=2.5, label='AUC=%0.2f' % (roc_auc))
        plt.xlabel('False Positive Rate', fontsize=13)
        plt.ylabel('True Positive Rate', fontsize=13)
        plt.legend(loc='lower right', prop=font1)
        plt.xlim([-0.05, 1.05])
        plt.ylim([-0.05, 1.05])
        plt.xlabel('False Positive Rate', font2)
        plt.ylabel('True Positive Rate', font2)
        plt.yticks(size=13)
        plt.xticks(size=13)
        return plt

ML = MachineLearning()
_, roc_auc, aupr, mcc, spe, sen, pre, f1, accu, fpr, tpr = ML.test_model(opt_biomarker, data_group, ex_data, ex_data_group, best_param)
test_result = pd.DataFrame([roc_auc, aupr, mcc, spe, sen, pre, f1, accu],
                           columns=['Value'],
                           index=['AUC', 'AUPR', 'MCC', 'Specificity', 'Sensitivity', 'Precision', 'F1 Score', 'Accuracy'])
test_result.to_csv(args.Workplace + args.output + "_" + args.classifier + "_test_result.csv", sep=',')

print(roc_auc)
auc_fig = ML.plot_auc(fpr, tpr, roc_auc)
auc_fig.title("ROC curve of external test", fontsize=20, fontweight='bold', pad=20)
auc_fig.savefig(args.Workplace + args.output + "_" + args.classifier + "_test_auc.pdf", bbox_inches='tight')
auc_fig.savefig(args.Workplace + args.output + "_" + args.classifier + "_test_auc.svg", bbox_inches='tight', format='svg')
print("FINISH")

# ---------- 9_Test_split ------
#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.metrics import roc_curve, auc, recall_score, precision_score, precision_recall_curve, f1_score, accuracy_score, matthews_corrcoef
from numpy import interp
import argparse

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42

parser = argparse.ArgumentParser(description="External test result & plot")
parser.add_argument('--Workplace', '-W', help='Input/output workplace')
parser.add_argument('--metadata', '-m', help='Training set metadata CSV')
parser.add_argument('--profile', '-p', help='Training set biomarker profile')
parser.add_argument('--external_metadata', '-a', help='Test set metadata CSV')
parser.add_argument('--external_profile', '-x', help='Test set profile')
parser.add_argument('--exposure', '-e', help='Group value of interest')
parser.add_argument('--group', '-g', help='Column name of group in metadata')
parser.add_argument('--classifier', '-c', help='Selected classifier')
parser.add_argument('--hyperparameter', '-r', help='File of tuned hyperparameters')
parser.add_argument('--seed', '-s', help='Random seed', type=int, default=0)
parser.add_argument('--output', '-o', help='Output file prefix')
parser.add_argument('--cohort', '-b', help='Column name of cohort in external metadata')
args = parser.parse_args()

metadata = pd.read_table(args.Workplace + args.metadata, sep=',', index_col=0)
opt_biomarker = pd.read_table(args.Workplace + args.profile, sep=',', index_col=0)
data_group = np.array([1 if i == str(args.exposure) else 0 for i in metadata[str(args.group)]])

ex_metadata = pd.read_table(args.Workplace + args.external_metadata, sep=',', index_col=0)
ex_data_raw = pd.read_table(args.Workplace + args.external_profile, sep=',', index_col=0)
ex_data = ex_data_raw.reindex(columns=opt_biomarker.columns).fillna(0)
ex_group = np.array([1 if i == str(args.exposure) else 0 for i in ex_metadata[str(args.group)]])
ex_cohort = ex_metadata[args.cohort] if args.cohort else pd.Series(['All'] * len(ex_metadata), index=ex_metadata.index)

RANDOM_SEED = args.seed
opt_clf = args.classifier

params = {}
with open(args.Workplace + args.hyperparameter, 'r') as file:
    for line in file:
        if not line.strip():
            continue
        key, val = line.strip().split(' ', 1)
        params[key] = val

best_param = {k: int(v) if v.isdigit() else float(v) if v.replace('.', '', 1).isdigit() else v
              for k, v in params.items() if v != ''}

class MachineLearning:
    def __init__(self):
        self.Method = {
            'LRl1': LogisticRegression(penalty='l1', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'LRl2': LogisticRegression(penalty='l2', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
            'DT': DecisionTreeClassifier(class_weight='balanced', random_state=RANDOM_SEED),
            'RF': RandomForestClassifier(oob_score=True, class_weight='balanced', random_state=RANDOM_SEED),
            'GB': GradientBoostingClassifier(random_state=RANDOM_SEED),
            'KNN': KNeighborsClassifier(n_neighbors=3),
            'SVC': SVC(class_weight='balanced', random_state=RANDOM_SEED, probability=True)
        }

    def test_model(self, X_train, y_train, X_test, y_test, params):
        clf = self.Method[opt_clf].set_params(**params)
        clf.fit(X_train, y_train)
        probas = clf.predict_proba(X_test)
        pred = clf.predict(X_test)
        sen = recall_score(y_test, pred)
        precision, recall, _ = precision_recall_curve(y_test, probas[:, 1])
        aupr = auc(recall, precision)
        mcc = matthews_corrcoef(y_test, pred)
        TP = ((pred == 1) & (y_test == 1)).sum()
        FP = ((pred == 1) & (y_test == 0)).sum()
        TN = ((pred == 0) & (y_test == 0)).sum()
        spe = TN / float(FP + TN) if (FP + TN) > 0 else 0
        pre = precision_score(y_test, pred)
        f1 = f1_score(y_test, pred)
        fpr, tpr, _ = roc_curve(y_test, probas[:, 1])
        roc_auc = auc(fpr, tpr)
        accu = accuracy_score(y_test, pred)
        return clf, roc_auc, aupr, mcc, spe, sen, pre, f1, accu, fpr, tpr

    @staticmethod
    def plot_auc(fpr, tpr, roc_auc, out_pdf, out_svg):
        plt.figure(figsize=(6, 5.5), dpi=300)
        plt.plot([0, 1], [0, 1], ls='--', lw=2, color='r')
        plt.plot(fpr, tpr, color='b', lw=2.5, label=f'AUC={roc_auc:.2f}')
        plt.xlabel('False Positive Rate', fontsize=13)
        plt.ylabel('True Positive Rate', fontsize=13)
        plt.legend(loc='lower right', fontsize=12)
        plt.xlim([-0.05, 1.05])
        plt.ylim([-0.05, 1.05])
        plt.xticks(size=13)
        plt.yticks(size=13)
        plt.title("ROC curve of external test", fontsize=16, fontweight='bold')
        plt.tight_layout()
        plt.savefig(out_pdf, bbox_inches='tight')
        plt.savefig(out_svg, bbox_inches='tight', format='svg')
        plt.close()

ML = MachineLearning()
_, roc_auc, aupr, mcc, spe, sen, pre, f1, accu, fpr, tpr = ML.test_model(opt_biomarker, data_group, ex_data, ex_group, best_param)

overall_df = pd.DataFrame(
    [[roc_auc, aupr, mcc, spe, sen, pre, f1, accu]],
    columns=['AUC', 'AUPR', 'MCC', 'Specificity', 'Sensitivity', 'Precision', 'F1', 'Accuracy'],
    index=['All']
)

cohort_results = []
for coh, idx in ex_cohort.groupby(ex_cohort).groups.items():
    X_sub = ex_data.loc[idx]
    y_sub = ex_group[ex_data.index.get_indexer(idx)]
    _, roc_auc, aupr, mcc, spe, sen, pre, f1, accu, _, _ = ML.test_model(opt_biomarker, data_group, X_sub, y_sub, best_param)
    cohort_results.append([coh, roc_auc, aupr, mcc, spe, sen, pre, f1, accu])

if cohort_results:
    cohort_df = pd.DataFrame(
        cohort_results,
        columns=['Cohort', 'AUC', 'AUPR', 'MCC', 'Specificity', 'Sensitivity', 'Precision', 'F1', 'Accuracy']
    )
final_df = pd.concat([overall_df, cohort_df], axis=0)
final_df.to_csv(args.Workplace + args.output + f"_{opt_clf}_results.csv", index=False)

ML.plot_auc(fpr, tpr, roc_auc,
            args.Workplace + args.output + f"_{opt_clf}_test_auc.pdf",
            args.Workplace + args.output + f"_{opt_clf}_test_auc.svg")
print("FINISH")

# ---------- 10_Biomarker_importance ------
#!/usr/bin/env python3

import numpy as np
import pandas as pd
import warnings
warnings.filterwarnings("ignore")
import re
from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.metrics import roc_curve, auc, recall_score, precision_score, f1_score, accuracy_score, roc_auc_score
from sklearn.inspection import permutation_importance
from scipy import interp
import seaborn as sns
import scipy.stats as stats
import matplotlib.pyplot as plt
import argparse

parser = argparse.ArgumentParser(description="Biomarker importance")
parser.add_argument('--Workplace', '-W', help='Input and output workplace')
parser.add_argument('--metadata', '-m', help='Input file: metadata')
parser.add_argument('--profile', '-p', help='Input file: microbial profile')
parser.add_argument('--exposure', '-e', help='The experiment group of interest')
parser.add_argument('--group', '-g', help='Column name of experimental group in metadata')
parser.add_argument('--cohort', '-b', help='Batch column name')
parser.add_argument('--classifier', '-c', help='Selected classifier')
parser.add_argument('--hyperparameter', '-r', help='Tuned hyperparameters')
parser.add_argument('--number', '-n', help='Number for biomarker abundance visualization')
parser.add_argument('--seed', '-s', help='Random seed')
parser.add_argument('--output', '-o', help='Output file prefix: marker importance result')
args = parser.parse_args()

metadata = pd.read_table(args.Workplace + args.metadata, sep=',', index_col=0)
opt_biomarker = pd.read_table(args.Workplace + args.profile, sep=',', index_col=0)
data_group = np.array([1 if i == str(args.exposure) else 0 for i in metadata[str(args.group)]])
RANDOM_SEED = int(args.seed)
number = int(args.number)
opt_clf = args.classifier

params = {}
with open(args.Workplace + args.hyperparameter, 'r') as file:
    for line in file.readlines():
        line = line.strip()
        k = line.split(' ')[0]
        v = line.split(' ')[1]
        params[k] = v

import ast

def safe_convert(value):
    if isinstance(value, str):
        try:
            num = ast.literal_eval(value)
            if isinstance(num, float) and num.is_integer():
                return int(num)
            else:
                return num
        except (ValueError, SyntaxError):
            return value
    else:
        return value

best_param = [{k: safe_convert(v) for k, v in d.items()} for d in [params]][0]

dict_classifiers = {
    'LRl1': LogisticRegression(penalty='l1', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
    'LRl2': LogisticRegression(penalty='l2', random_state=RANDOM_SEED, solver='liblinear', class_weight='balanced'),
    'DT': DecisionTreeClassifier(class_weight='balanced', random_state=RANDOM_SEED),
    'RF': RandomForestClassifier(oob_score=True, class_weight='balanced', random_state=RANDOM_SEED),
    'GB': GradientBoostingClassifier(random_state=RANDOM_SEED),
    'KNN': KNeighborsClassifier(n_neighbors=3),
    'SVC': SVC(class_weight='balanced', random_state=RANDOM_SEED, probability=True)
}

def feature_imps(param, data, y_data):
    clf = dict_classifiers[opt_clf].set_params(**param).fit(data.values, y_data)
    result = permutation_importance(clf, data.values, y_data, n_repeats=10, random_state=RANDOM_SEED)
    perm_sorted_idx = result.importances_mean.argsort()
    return result, perm_sorted_idx

result, _ = feature_imps(best_param, opt_biomarker, data_group)
feature_perm_imp = pd.DataFrame.from_dict(result, orient='index', columns=opt_biomarker.columns)
feature_perm_imp.to_csv(args.Workplace + args.output + "_" + args.classifier + "_biomarker_importance.csv", sep=',')

def plot_feature_imps(plot):
    perm_sorted_idx = plot['importances_mean'].argsort()
    result = pd.DataFrame(index=plot.index, columns=range(1, 11))
    for i in range(len(plot.index)):
        for j in range(10):
            result.iloc[i, j] = re.split(r"[ ]+", plot['importances'][i][1:-1])[j]
    result = result.replace(r'^\s*$', np.nan, regex=True).astype('float')
    fig, ax = plt.subplots()
    ax.boxplot(result.iloc[perm_sorted_idx].T, vert=False)
    ax.set_title('Permutation feature importance')
    ax.set_yticklabels(result.index[perm_sorted_idx])
    return plt

plot = pd.read_table(args.Workplace + args.output + "_" + args.classifier + "_biomarker_importance.csv", sep=',', index_col=0).T
feature_plot = plot_feature_imps(plot)
plt.gcf().set_size_inches(16, 12)
feature_plot.title("Biomarker permutation importance", fontsize=20, fontweight='bold', pad=20)
feature_plot.savefig(args.Workplace + args.output + "_" + args.classifier + '_biomarker_importance.pdf', bbox_inches='tight')
feature_plot.savefig(args.Workplace + args.output + "_" + args.classifier + '_biomarker_importance.svg', bbox_inches='tight', format='svg')

feature_importances = feature_perm_imp
top_features = feature_importances.T['importances_mean'].sort_values(ascending=False).head(number).index
metadata = metadata.loc[opt_biomarker.index]

def add_significance_marker(ax, x1, x2, y, h, text, color='black'):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=1.5, c=color)
    ax.text((x1 + x2) * 0.5, y + h, text, ha='center', va='bottom', color=color, fontsize=12)

for feature in top_features:
    feature_data = pd.DataFrame({
        'Abundance': opt_biomarker[feature],
        'Cohort': metadata[args.cohort],
        'Group': metadata[args.group]
    }).reset_index(drop=True)
    plt.figure(figsize=(12, 8))
    ax = sns.boxplot(x='Cohort', y='Abundance', hue='Group', data=feature_data)
    cohorts = feature_data['Cohort'].unique()
    groups = feature_data['Group'].unique()
    for i, cohort in enumerate(cohorts):
        group_data = [feature_data[(feature_data['Cohort'] == cohort) & (feature_data['Group'] == group)]['Abundance'] for group in groups]
        if len(group_data[0]) > 0 and len(group_data[1]) > 0:
            stat, p_value = stats.ranksums(group_data[0], group_data[1])
            star = '*' if p_value < 0.05 else 'ns'
            add_significance_marker(ax, i - 0.2, i + 0.2, feature_data['Abundance'].max() * 1.05,
                                    0.02 * feature_data['Abundance'].max(), star)
    plt.savefig(f"{args.Workplace}{args.output}_{args.classifier}_feature_{feature}_boxplot.pdf", bbox_inches='tight')
    plt.savefig(f"{args.Workplace}{args.output}_{args.classifier}_feature_{feature}_boxplot.svg", format='svg', bbox_inches='tight')
    plt.close()

print("FINISH")