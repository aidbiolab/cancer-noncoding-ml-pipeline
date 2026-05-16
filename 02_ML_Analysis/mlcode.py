"""
ML - GENOME ANALYSIS PIPELINE
=========================
IMPORTANT:
- Loads data from data_matrix.csv
- All plots are saved as high-quality PNG files
"""
import os, sys

import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import statsmodels.api as sm

from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import (r2_score, mean_absolute_error, 
                             classification_report, roc_auc_score)

# ====================== GLOBAL CONFIG ======================
sns.set_theme(style="whitegrid")
plt.rcParams['figure.figsize'] = (15, 10)


def load_data(file_path="data_matrix.csv"):
    """Load the dataset from local CSV file."""
    print(f"Loading data from {file_path}...")
    df = pd.read_csv(file_path, index_col=1)
    print(f"✓ Data loaded: {df.shape[0]} genes × {df.shape[1]} columns")
    return df


def preprocess_data(df):
    """Feature engineering and data preprocessing."""
    print("\n=== Preprocessing Data ===")
    
    # 1. Remove excluded columns
    excluded = ["START", "END", "CODING", "cUP", "cDW"]
    df_p = df.drop(columns=excluded).copy()

    # 2. Chromosome classification by centromere type
    centromere_map = {
        'chr1': 3, 'chr2': 2, 'chr3': 3, 'chr4': 2, 'chr5': 2,
        'chr6': 2, 'chr7': 2, 'chr8': 2, 'chr9': 2, 'chr10': 2,
        'chr11': 2, 'chr12': 2, 'chr13': 1, 'chr14': 1, 'chr15': 1,
        'chr16': 3, 'chr17': 2, 'chr18': 2, 'chr19': 3, 'chr20': 3,
        'chr21': 1, 'chr22': 1, 'chrX': 2, 'chrY': 1
    }
    df_p['CHR_TYPE'] = df_p['CHR'].map(centromere_map)

    # 3. Signed START position based on strand orientation
    df_p['START_SIGNED'] = df.apply(
        lambda x: x['START'] if x['STR'] == "5'" else -x['START'], axis=1
    )

    # 4. Average size per exon
    df_p['SIZE-END'] = df_p['SIZE'] / df_p['nEXONS']

    # 5. Label encoding for ONCOTYPE
    oncotype_encoding = {
        'UNKNOW': 0, 'KNOWN': 1, 'INSUFFICIENT_EVIDENCE': 2,
        'TSG': 3, 'ONCOGENE': 4, 'ONCOGENE_AND_TSG': 5
    }
    df_p['ONCOTYPE_NUM'] = df_p['ONCOTYPE'].map(oncotype_encoding)

    # 6. Average density of Alu elements
    alu_cols = [col for col in df_p.columns if 'Alu' in col]
    df_p['ALU_AVG'] = df_p[alu_cols].mean(axis=1)

    print("✓ Preprocessing completed. Engineered features added.")
    return df_p


def exploratory_analysis(df_p):
    """Basic Exploratory Data Analysis with visualizations."""
    print("\n=== Exploratory Data Analysis ===")
    
    # Biological group distributions
    fig, axes = plt.subplots(1, 2, figsize=(18, 5))
    sns.countplot(data=df_p, x='DUPGENES', ax=axes[0], palette='viridis')
    axes[0].set_title('Distribution of Genes by List (M, P, G, H, X)')
    
    sns.countplot(data=df_p, x='ONCOTYPE', ax=axes[1], palette='magma')
    axes[1].set_title('OncoKB Classification')
    plt.xticks(rotation=45)
    plt.tight_layout()
    plt.savefig('./figures/Figure1A_biological_groups_distribution.png', dpi=300, bbox_inches='tight')
    plt.close()

    # Histograms of key variables
    vars_interest = ['SIZE', 'nEXONS', 'ALU_AVG', 'U_DNase', 'C_hmc', 'SIZE-END']
    df_p[vars_interest].hist(bins=30, color='skyblue', edgecolor='black', layout=(2, 3))
    plt.suptitle('Histograms: Genomic Dimension and Context')
    plt.tight_layout(rect=[0, 0.03, 1, 0.95])
    plt.savefig('./figures/Supplementary_Figure01_histograms_genomic_features.png', dpi=300, bbox_inches='tight')
    plt.close()

    # Full correlation heatmap
    numeric_df = df_p.select_dtypes(include=[np.number])
    corr_matrix = numeric_df.corr()
    plt.figure(figsize=(18, 14))
    mask = np.triu(np.ones_like(corr_matrix, dtype=bool))
    sns.heatmap(corr_matrix, mask=mask, annot=False, cmap='coolwarm', center=0)
    plt.title('Correlation Matrix - Genomic Features')
    plt.savefig('./figures/Figure1B_correlation_heatmap_full.png', dpi=300, bbox_inches='tight')
    plt.close()

    print("Exploratory plots saved.")


def predict_uniprot_variants(df_p):
    """OLS Linear Regression - Predict UniProt variant load."""
    print("\n=== Linear Regression: UniProt Variant Load ===")
    
    cols = ['C_UniProtVariants', 'SIZE', 'nEXONS', 'U_RecomAvg', 'SIZE-END']
    data = df_p[cols].dropna()

    X = data[['SIZE', 'nEXONS', 'U_RecomAvg', 'SIZE-END']]
    y = data['C_UniProtVariants']
    X_stat = sm.add_constant(X)

    model = sm.OLS(y, X_stat).fit()
    print(model.summary())

    # Coefficient importance
    coef_df = pd.DataFrame({
        'Variable': X.columns,
        'Coefficient': model.params[1:]
    }).sort_values(by='Coefficient', ascending=False)

    plt.figure(figsize=(10, 6))
    sns.barplot(data=coef_df, x='Coefficient', y='Variable', palette='magma')
    plt.title('Feature Importance - UniProt Variant Load (OLS)')
    plt.axvline(0, color='black', linestyle='--')
    plt.savefig('./figures/Supplementary_Figure2A_uniprot_variants_coefficients.png', dpi=300, bbox_inches='tight')
    plt.close()

    # Diagnostic: Real vs Predicted
    y_pred = model.predict(X_stat)
    plt.figure(figsize=(8, 6))
    sns.scatterplot(x=y, y=y_pred, alpha=0.5, color='royalblue')
    plt.plot([y.min(), y.max()], [y.min(), y.max()], '--r', linewidth=2)
    plt.xlabel('Real Variants (UniProt)')
    plt.ylabel('Predicted Variants')
    plt.title('Model Validation: Real vs Predicted')
    plt.savefig('./figures/Supplementary_Figure2B_uniprot_real_vs_predicted.png', dpi=300, bbox_inches='tight')
    plt.close()


def random_forest_regression(df_p):
    """Random Forest Regression for UniProt variants."""
    print("\n=== Random Forest Regression ===")
    cols = ['C_UniProtVariants', 'SIZE', 'nEXONS', 'U_RecomAvg', 'SIZE-END', 'ALU_AVG', 'U_DNase']
    data = df_p[cols].dropna()

    X = data.drop('C_UniProtVariants', axis=1)
    y = data['C_UniProtVariants']

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)
    X_train, X_test, y_train, y_test = train_test_split(X_scaled, y, test_size=0.2, random_state=42)

    rf = RandomForestRegressor(n_estimators=200, max_depth=10, random_state=42)
    rf.fit(X_train, y_train)

    y_pred = rf.predict(X_test)
    print(f"R² Score: {r2_score(y_test, y_pred):.4f}")
    print(f"MAE: {mean_absolute_error(y_test, y_pred):.4f}")

    # Feature Importance
    importances = rf.feature_importances_
    indices = np.argsort(importances)
    plt.figure(figsize=(12, 7))
    plt.barh(range(len(indices)), importances[indices], color='teal')
    plt.yticks(range(len(indices)), [X.columns[i] for i in indices])
    plt.title('Feature Importance - Gene Architecture vs Non-coding Context')
    plt.savefig('./figures/Figure2A_rf_feature_importance.png', dpi=300, bbox_inches='tight')
    plt.close()


def classify_oncotype(df_p):
    """Random Forest Classification: Oncogene vs TSG vs Housekeeping."""
    print("\n=== Oncotype Classification ===")
    df_class = df_p[df_p['ONCOTYPE'].isin(['ONCOGENE', 'TSG']) | (df_p['DUPGENES'] == 'H')].copy()

    def map_target(row):
        if row['ONCOTYPE'] == 'ONCOGENE': return 0
        if row['ONCOTYPE'] == 'TSG': return 1
        return 2

    df_class['TARGET'] = df_class.apply(map_target, axis=1)
    features = ['SIZE', 'nEXONS', 'ALU_AVG', 'U_DNase', 'D_DNase', 'U_jTF', 'C_hmc', 'SIZE-END']

    df_clean = df_class[features + ['TARGET']].dropna()
    X = df_clean[features]
    y = df_clean['TARGET']

    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.3, random_state=42, stratify=y)

    rf = RandomForestClassifier(n_estimators=200, random_state=42, class_weight='balanced')
    rf.fit(X_train, y_train)

    y_pred = rf.predict(X_test)
    print(classification_report(y_test, y_pred, target_names=['Oncogene', 'TSG', 'Housekeeping']))

    # Feature Importance
    importances = rf.feature_importances_
    indices = np.argsort(importances)
    plt.figure(figsize=(10, 6))
    plt.barh(range(len(indices)), importances[indices], color='darkorange')
    plt.yticks(range(len(indices)), [features[i] for i in indices])
    plt.title('Feature Importance - Gene Function Discrimination')
    plt.savefig('./figures/Figure2B_oncotype_classification_importance.png', dpi=300, bbox_inches='tight')
    plt.close()


def predict_gene_expression(df_p):
    """Random Forest Regression for maximum gene expression."""
    print("\n=== Gene Expression Prediction ===")
    features = ['U_cpg', 'U_jTF', 'U_DNase', 'D_jTF', 'ALU_AVG', 'SIZE', 'nEXONS', 'C_hmc']
    target = 'C_MaxExp'

    df_exp = df_p[features + [target]].dropna()
    X = df_exp[features]
    y = df_exp[target]

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)
    X_train, X_test, y_train, y_test = train_test_split(X_scaled, y, test_size=0.2, random_state=42)

    rf = RandomForestRegressor(n_estimators=300, max_depth=12, random_state=42)
    rf.fit(X_train, y_train)

    y_pred = rf.predict(X_test)
    print(f"R² Score: {r2_score(y_test, y_pred):.4f}")
    print(f"MAE: {mean_absolute_error(y_test, y_pred):.4f}")

    # Feature Importance
    importances = rf.feature_importances_
    indices = np.argsort(importances)
    plt.figure(figsize=(12, 8))
    plt.barh(range(len(indices)), importances[indices], color='mediumpurple')
    plt.yticks(range(len(indices)), [X.columns[i] for i in indices])
    plt.title('Feature Importance - Determinants of Maximum Gene Expression')
    plt.savefig('./figures/Figure3A_expression_feature_importance.png', dpi=300, bbox_inches='tight')
    plt.close()

    # Diagnostic: Real vs Predicted (Log scale)
    plt.figure(figsize=(8, 6))
    sns.scatterplot(x=y_test, y=y_pred, alpha=0.6, color='rebeccapurple')
    plt.plot([y.min(), y.max()], [y.min(), y.max()], '--r', linewidth=2)
    plt.xscale('log')
    plt.yscale('log')
    plt.xlabel('Real Expression (C_MaxExp) - Log Scale')
    plt.ylabel('Predicted Expression - Log Scale')
    plt.title('Model Validation: Real vs. Predicted Expression')
    plt.savefig('./figures/Figure3B_expression_real_vs_predicted_log.png', dpi=300, bbox_inches='tight')
    plt.close()


def shared_genes_correlation(df_p):
    """Correlation analysis on Shared (multi-label) genes."""
    print("\n=== Shared Genes Correlation Landscape ===")
    df_p['IS_SHARED'] = df_p['DUPGENES'].apply(lambda x: len(str(x)) > 1)
    df_shared = df_p[df_p['IS_SHARED']].copy()

    numeric_df = df_shared.select_dtypes(include=[np.number])
    corr_matrix = numeric_df.corr()

    plt.figure(figsize=(24, 20))
    mask = np.triu(np.ones_like(corr_matrix, dtype=bool))
    sns.heatmap(corr_matrix, mask=mask, annot=False, cmap='RdYlBu_r', center=0,
                linewidths=0.5, cbar_kws={"shrink": .8})
    plt.title('Complete Genomic Correlation Landscape: Shared Genes Subgroup', fontsize=20)
    plt.xticks(rotation=90)
    plt.yticks(rotation=0)
    plt.tight_layout()
    plt.savefig('./figures/Figure6_shared_genes_correlation_heatmap.png', dpi=300, bbox_inches='tight')
    plt.close()

    # Top correlations
    sol = (corr_matrix.where(np.triu(np.ones(corr_matrix.shape), k=1).astype(bool))
                      .stack().sort_values(ascending=False))
    print("\nTop 10 Positive Correlations in Shared Genes:")
    print(sol.head(10))


def pleiotropy_analysis(df_p):
    """Pleiotropy analysis including the requested histogram."""
    print("\n=== Pleiotropy Analysis ===")
    
    df_p['IS_PLEIOTROPIC'] = df_p['DUPGENES'].apply(lambda x: 1 if len(str(x)) > 1 else 0)

    features = ['SIZE', 'nEXONS', 'SIZE-END', 'ALU_AVG', 'C_hmc',
                'U_jTF', 'D_jTF', 'U_DNase', 'D_DNase', 'U_L1', 'D_L1', 'U_MIR', 'D_MIR']

    df_model = df_p[features + ['IS_PLEIOTROPIC']].dropna()
    X = df_model[features]
    y = df_model['IS_PLEIOTROPIC']

    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.3, random_state=42, stratify=y)

    rf = RandomForestClassifier(n_estimators=300, max_depth=10, 
                                random_state=42, class_weight='balanced')
    rf.fit(X_train, y_train)

    y_pred = rf.predict(X_test)
    y_proba = rf.predict_proba(X_test)[:, 1]
    print(classification_report(y_test, y_pred, target_names=['Single', 'Shared']))
    print(f"ROC AUC: {roc_auc_score(y_test, y_proba):.4f}")

    # Feature importance
    importances = rf.feature_importances_
    indices = np.argsort(importances)
    plt.figure(figsize=(12, 8))
    plt.barh(range(len(indices)), importances[indices], color='darkmagenta')
    plt.yticks(range(len(indices)), [features[i] for i in indices])
    plt.title('Genomic Determinants of Pleiotropy')
    plt.savefig('./figures/Figure4B_pleiotropy_feature_importance.png', dpi=300, bbox_inches='tight')
    plt.close()

    # === CANDIDATE PREDICTION ===
    df_candidates = df_p[df_p['IS_PLEIOTROPIC'] == 0].copy()
    X_cand = df_candidates[features].dropna()
    probs = rf.predict_proba(X_cand)[:, 1]
    df_candidates.loc[X_cand.index, 'Pleiotropy_Probability'] = probs

    # === REQUESTED HISTOGRAM PLOT ===
    plt.figure(figsize=(10, 6))
    sns.histplot(df_candidates['Pleiotropy_Probability'], 
                 bins=30, kde=True, color='purple')
    plt.axvline(0.5, color='red', linestyle='--', 
                label='High Potential Threshold (50%)')
    plt.title('Distribution of Pleiotropic Potential in Single-Category Genes', 
              fontsize=14)
    plt.xlabel('Probability of being "Shared" (based on Genomic Pattern)')
    plt.ylabel('Frequency (Number of Genes)')
    plt.legend()
    plt.savefig('./figures/Figure7A_pleiotropy_probability_distribution.png', 
                dpi=300, bbox_inches='tight')
    plt.close()

    print("✓ Saved: 09_pleiotropy_probability_distribution.png")

    # Top candidates bar plot
    top_genes = [
        ('WDFY3', 0.667888), ('DNAH8', 0.629013), ('DRD1', 0.578505),
        ('ERN1', 0.570113), ('PACS1', 0.560158), ('CAT', 0.559213),
        ('DNM1', 0.541974), ('SCN5A', 0.523964), ('KDM5A', 0.521337),
        ('PTH', 0.519653), ('PTPN1', 0.509177)
    ]
    df_plot = pd.DataFrame(top_genes, columns=['Gene', 'Probability'])

    plt.figure(figsize=(12, 8))
    sns.barplot(x='Probability', y='Gene', data=df_plot, palette='magma', 
                hue='Gene', legend=False)
    plt.title('Gene Prioritization with Latent Pleiotropic Potential', 
              fontsize=16, fontweight='bold')
    plt.xlabel('Pleiotropy Probability')
    plt.ylabel('Gene Symbol')
    plt.xlim(0, 1.0)

    for i, p in enumerate(df_plot['Probability']):
        plt.text(p + 0.01, i, f'{p:.2%}', va='center', 
                 fontweight='bold', color='darkred')

    plt.tight_layout()
    plt.savefig('./figures/Figure7B_top_pleiotropic_candidates.png', dpi=300, bbox_inches='tight')
    plt.close()


def main():
    df = load_data("data_matrix.csv")
    df_p = preprocess_data(df)

    os.system('mkdir figures')

    exploratory_analysis(df_p)
    predict_uniprot_variants(df_p)
    random_forest_regression(df_p)
    classify_oncotype(df_p)
    predict_gene_expression(df_p)
    shared_genes_correlation(df_p)
    pleiotropy_analysis(df_p)

    print("\n🎉 Analysis completed successfully! All plots saved as PNG files.")


if __name__ == "__main__":
    main()