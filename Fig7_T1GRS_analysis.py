# Load python modules

## Data management
import numpy as np
import pandas as pd
import gzip
from io import StringIO
from anndata import AnnData
import string
import random
import hdbscan

## ML stuff
import catboost as cb
import shap

## analysis packages
import scanpy as sc
import umap
import sklearn
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
import scipy.stats as stats
from statsmodels.stats.multitest import multipletests

## plotting/other
import random
import matplotlib.pyplot as plt
import os
import argparse
from matplotlib.colors import ListedColormap

# Set a random seed
random.seed(4816152342)
random_state = 423

def read_vcf(file_path):
    with open(file_path, 'r') as f:
        lines = [line.strip() for line in f if not line.startswith('##')]
    file_content = StringIO('\n'.join(lines))
    df = pd.read_csv(file_content, sep='\t')
    return df

def prep_t1grs_data(df, r3_variants, r2_snps, allele_order):
    R3_Variants_to_keep = pd.read_csv(r3_variants, sep='\t', names=['#CHROM', 'POS', 'ID', 'REF', 'ALT'])
    vcf_filt = pd.merge(df, R3_Variants_to_keep, on=['#CHROM', 'POS', 'ID', 'REF', 'ALT'])
    vcf_filt.rename(columns={'ID': 'rsid'}, inplace=True)
    
    R2_snps_allele_order = pd.read_csv(r2_snps, sep='\t')
    R2_snps = R2_snps_allele_order[['ID', 'rsid']]
    vcf_filt_R2 = pd.merge(R2_snps, vcf_filt, on=['rsid'])
    
    T1df = vcf_filt_R2.copy(deep=True)
    T1df.index = T1df["ID"]
    T1df = T1df.drop(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "rsid"], axis=1)
    T1df.columns = [x.split("_", 1)[1] for x in T1df.columns]
    T1df = np.transpose(T1df)
    
    cols2map_all = [x for x in T1df.columns if 'chr' in x or 'rs' in x or '_' in x]
    for col in cols2map_all:
        T1df[col] = T1df[col].map({"0|0": 0, "0|1": 1, "1|0": 1, "1|1": 2, "0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2})
    
    allele_order = pd.read_csv(allele_order, sep=' ', names=['ID', 'REF_true', 'ALT_true'])
    merged_allele_order = pd.merge(allele_order, vcf_filt_R2, on=['ID'])
    merged_allele_order_flip = merged_allele_order.loc[~(merged_allele_order['ALT_true'] == merged_allele_order['ALT'])]
    cols_to_flip = merged_allele_order_flip.ID.to_list()
    for column in cols_to_flip:
        T1df[column] = T1df[column].map({0: 2, 1: 1, 2: 0})
    
    return T1df

def run_catboost_model(df, catboost_model, columns):
    catboost_classifier = cb.CatBoostClassifier()
    catboost_classifier.load_model(catboost_model)
    data_columns = list(pd.read_csv(columns, sep='\t', header=None, index_col=0)[1])
    cb_data = df[data_columns]
    cb_test = list(catboost_classifier.predict_proba(cb_data)[:, 1])
    return cb_test

def calculate_percentiles(probabilities, percentiles_path, column_name):
    percentiles_data = pd.read_csv(percentiles_path, sep='\t')
    percentiles = []
    for value in probabilities:
        percentile = percentiles_data.loc[(percentiles_data.iloc[:, 0] - value).abs().idxmin()][1]
        percentiles.append(percentile)
    return percentiles


# Function for SHAP analysis
def calculate_shap_interaction_values(df, catboost):
    # Create explainer object and extract SHAP interaction values for input data
    explainer = shap.TreeExplainer(catboost)
    shap_interaction_values = explainer.shap_interaction_values(df)
    # Get number of subjects and features
    n_subjects, n_features, _ = shap_interaction_values.shape
    # Get feature names
    feature_names = df.columns.to_list()
   
    # Extract upper triangle indices
    # I opted to include "main effects" here (i.e. a SNP interacting with itself)
    # Effectively this is just an additive test and not a multiplicative one
    # If we want to exclude these, run "np.triu_indices(n_features, k=1)"
    triu_indices = np.triu_indices(n_features)
    
    # Flatten 3D interaction matrix into a 2D subject-x-interaction table
    flattened_interactions = shap_interaction_values[:, triu_indices[0], triu_indices[1]]
    
    # Create feature names for your 19,701 interaction pairs
    interaction_names = [f"{feature_names[i]}_X_{feature_names[j]}" for i, j in zip(triu_indices[0], triu_indices[1])]
    
    # Get subject IDs
    subject_ids = df.index.to_list()
    
    # Create dataframe
    shap_int_df = pd.DataFrame(data=flattened_interactions, index=subject_ids, columns=interaction_names)
    
    return shap_int_df


def calculate_shap_values(df, catboost):
    # Create explainer object and extract SHAP interaction values for input data
    explainer = shap.TreeExplainer(catboost)
    shap_values = explainer.shap_values(df)
    # Get subject IDs
    subject_ids = df.index.to_list()
    # Get feature names
    feature_names = df.columns.to_list()
    # Create dataframe
    shap_df = pd.DataFrame(data=shap_values, index=subject_ids, columns=feature_names)
    return shap_df

# Complexity score function
def calculate_complexity_score(df):
    complexity = pd.DataFrame(np.sum(abs(df), axis=1))
    complexity = complexity.rename(columns={0: "complexity_score"})
    complexity['decile_rank'] = pd.qcut(complexity["complexity_score"], 10, labels=False)
    complexity['decile_interval'] = pd.qcut(complexity["complexity_score"], 10)
    return complexity


# PCA, kNN, UMAP
def dimension_reduction(anndata, n_pcs = 175, n_neighbors = 120, min_dist = 0.25):
    # scale data
    sc.pp.scale(anndata)
    # PCA
    sc.tl.pca(anndata, n_comps = n_pcs)
    # kNN
    sc.pp.neighbors(anndata, n_neighbors = n_neighbors, n_pcs = n_pcs)
    # UMAP
    sc.tl.umap(anndata, min_dist = min_dist)
    return anndata

def metadata_umap(df, meta_df, out_figbasename, variable_list):
    for v in variable_list:
        df.obs.index = df.obs.index.astype(str)
        meta_df.index = meta_df.index.astype(str)
        df.obs[v] = df.obs.index.map(meta_df[v])
        umap_filename = out_figbasename +  "_UMAP_" + str(v) + ".pdf"
        sc.pl.umap(df, color=[v], size=50, show=False).figure.savefig(umap_filename, bbox_inches="tight")

def merge_dataframes(df1, df2, variable, method="inner"):
    df1[variable] = df1[variable].astype(str)
    df2[variable] = df2[variable].astype(str)
    df3 = df1.merge(df2, on=variable, how=method)
    return df3


def main(args):
    print("Reading in T1GRS-formatted genotyping data...")
    vcf_df = read_vcf(args.inVCF)
    T1df = prep_t1grs_data(vcf_df, args.r3_variants, args.r2_snps, args.allele_order)
    print("Preparing CatBoost models...")
    ALL_test = run_catboost_model(T1df, args.catboost_model, args.columns_file)
    HLA_test = run_catboost_model(T1df, args.catboost_hla, args.hla_columns_file)
    nonHLA_test = run_catboost_model(T1df, args.catboost_nonhla, args.nonhla_columns_file)
    
    T1D_IDs = T1df.index.to_list()
    all_lists = [T1D_IDs, ALL_test, HLA_test, nonHLA_test]
    T1GRS_probabilities = pd.DataFrame(all_lists).T
    T1GRS_probabilities.columns = ['ID', 'T1GRS_ALL', 'T1GRS_MHC', 'T1GRS_nonMHC']
    
    print("Calculating T1GRS probabilities...")
    T1GRS_probabilities['Probability ALL percentile'] = calculate_percentiles(T1GRS_probabilities['T1GRS_ALL'].to_list(), args.total_percs, 'Probability_Total_num')
    T1GRS_probabilities['Probability MHC percentile'] = calculate_percentiles(T1GRS_probabilities['T1GRS_MHC'].to_list(), args.mhc_percs, 'Probability_MHC_num')
    T1GRS_probabilities['Probability nonMHC percentile'] = calculate_percentiles(T1GRS_probabilities['T1GRS_nonMHC'].to_list(), args.nonmhc_percs, 'Probability_nonMHC_num')
    
    T1GRS_probabilities.to_csv(args.output_prefix + "_T1GRS_scores_and_probabilities.csv", index=False)


    # (1) Prepare data
    ## Load data and CatBoost model
    print("Loading CatBoost model for further analysis...")
    catboost = cb.CatBoostClassifier()
    catboost.load_model(args.catboost_model)
    ALL_columns = list(pd.read_csv(args.columns_file, sep='\t', header=None, index_col=0)[1])
    feature_names = ALL_columns
    T1D_ALL = T1df[ALL_columns]
    
    # (2) Calculate SHAP values
    print("Calculating SHAP values...")
    shap_feat_df = calculate_shap_values(T1D_ALL, catboost)
    
    # (4) Calculate complexity score
    print("Calculating complexity scores...")
    complexity_scores_feat = calculate_complexity_score(shap_feat_df)
    complexity_scores_feat["donorID"] = complexity_scores_feat.index
   
    # (10) Create individual-level summaries
    
    print("Writing output...")
    complexity_scores_feat.to_csv(args.output_prefix + "_feature_complexity_by_subject.csv", index=False)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Process input and output file paths.')
    
    # T1GRS arguments
    parser.add_argument('--t1grs-vcf', dest="inVCF", required=True, help='Path to the T1GRS-formatted VCF file')
    parser.add_argument('--r3-variants-path', dest="r3_variants", required=True, help='Path to the R3 variants file')
    parser.add_argument('--r2-snps-path', dest="r2_snps", required=True, help='Path to the R2 SNPs file')
    parser.add_argument('--allele-order-path', dest="allele_order", required=True, help='Path to the allele order file')
    parser.add_argument('--catboost-all-model-path', dest="catboost_model", required=True, help='Path to the CatBoost ALL model file')
    parser.add_argument('--catboost-nohla-model-path', dest="catboost_nonhla", required=True, help='Path to the CatBoost NOHLA model file')
    parser.add_argument('--catboost-hlaonly-model-path', dest="catboost_hla", required=True, help='Path to the CatBoost HLAONLY model file')
    parser.add_argument('--all-columns-path', dest="columns_file", required=True, help='Path to the ALL columns file')
    parser.add_argument('--hla-columns-path', dest="hla_columns_file", required=True, help='Path to the HLA columns file')
    parser.add_argument('--nonhla-columns-path', dest="nonhla_columns_file", required=True, help='Path to the nonHLA columns file')
    parser.add_argument('--total-percentiles-path', dest="total_percs", required=True, help='Path to the total percentiles file')
    parser.add_argument('--mhc-percentiles-path', dest="mhc_percs", required=True, help='Path to the MHC percentiles file')
    parser.add_argument('--nonmhc-percentiles-path', dest="nonmhc_percs", required=True, help='Path to the nonMHC percentiles file')
    parser.add_argument('--output-prefix', dest="output_prefix", required=True, help='Output file prefix')
   
    args = parser.parse_args()
    print("Launching T1GRS...")
    main(args)
    print("Done!")


