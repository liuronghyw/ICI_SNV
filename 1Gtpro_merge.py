# GTpro merge
# 2026-01-04
# Wang Haoyi

# -------- 01_annotation --------
import os
import pandas as pd
import argparse
import numpy as np


def merge_and_qc_gtpro(folder, output_file):
    # list all tsv files
    all_files = [f for f in os.listdir(folder) if f.endswith('.tsv')]
    sample_count = len(all_files)
    data_frames = []
    dtype = {'species': str, 'ref_count': np.int16, 'alt_count': np.int16, 'global_pos': np.int64}

    # read each file and add a sample column
    for file in all_files:
        path = os.path.join(folder, file)
        try:
            try:
                # try to read file with specified dtypes
                df = pd.read_csv(path, sep='\t', dtype=dtype)
            except ValueError as e:
                print(f"Error reading file: {path}")
                print(f"Error message: {e}")
                continue
            data_frames.append(df)
        except pd.errors.EmptyDataError:
            print(f"Warning: file {file} is empty or invalid, skipped.")
            continue

    if not data_frames:
        raise ValueError("No valid TSV files found in the input folder")

    # concatenate all sample data
    merged = pd.concat(data_frames, ignore_index=True)

    # mark presence of SNP in a sample (ref_count + alt_count > 0)
    merged['present'] = (merged['ref_count'] + merged['alt_count']) > 0

    # count non-missing samples per SNP
    presence = merged.groupby(
        ['species', 'global_pos', 'contig', 'local_pos', 'ref_allele', 'alt_allele']
    )['present'].sum().reset_index(name='non_missing_samples')

    # sum ref_count and alt_count per SNP
    grouped_counts = merged.groupby(
        ['species', 'global_pos', 'contig', 'local_pos', 'ref_allele', 'alt_allele'],
        as_index=False
    )[['ref_count', 'alt_count']].sum()

    # merge presence and counts
    qc_merged = pd.merge(grouped_counts, presence, on=[
        'species', 'global_pos', 'contig', 'local_pos', 'ref_allele', 'alt_allele'
    ])

    # compute missing rate and filter SNPs with missing rate > 0.9
    qc_merged['missing_rate'] = 1 - (qc_merged['non_missing_samples'] / sample_count)
    qc_filtered = qc_merged[qc_merged['missing_rate'] <= 0.9].copy()

    # compute variant frequency and MAF
    total = qc_filtered['ref_count'] + qc_filtered['alt_count']
    qc_filtered['variant_frequency'] = qc_filtered['alt_count'] / total
    qc_filtered['maf'] = np.minimum(
        qc_filtered['variant_frequency'],
        1 - qc_filtered['variant_frequency']
    )

    # filter MAF < 0.05
    qc_filtered = qc_filtered[qc_filtered['maf'] >= 0.05]

    # count SNPs per species
    snp_counts = qc_filtered.groupby('species').size().reset_index(name='snp_count')

    # species with SNP count < 1000
    species_lower_1000 = snp_counts[snp_counts['snp_count'] < 1000]['species']

    # flag species with <1000 SNPs
    qc_filtered['in_low_snp_species'] = qc_filtered['species'].isin(species_lower_1000)

    # save results; adjust columns if needed
    columns_to_save = [
        'species', 'global_pos', 'contig', 'local_pos',
        'ref_allele', 'alt_allele', 'ref_count', 'alt_count',
        'variant_frequency', 'maf', 'missing_rate', 'in_low_snp_species'
    ]
    qc_filtered[columns_to_save].to_csv(output_file, sep=',', index=False)
    print(f"Merge and QC completed. Output file: {output_file}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Merge and QC GT-Pro SNP files.')
    parser.add_argument('input_folder', type=str, help='Path to input folder containing TSV files')
    parser.add_argument('output_path', type=str, help='Path for the merged QC output CSV file')

    args = parser.parse_args()

    merge_and_qc_gtpro(args.input_folder, args.output_path)



# -------- 02_CoverM_merge --------
import os
import pandas as pd

CoverM_path = "/public/home/xiangya/liurong/SNP_ICI/1_raw_data/2_abun_cohorts"

# iterate over each subdirectory under CoverM_path
for subdir in os.listdir(CoverM_path):
    subdir_path = os.path.join(CoverM_path, subdir)

    if os.path.isdir(subdir_path):
        all_samples = []

        for file in os.listdir(subdir_path):
            file_path = os.path.join(subdir_path, file)

            if os.path.isfile(file_path) and file.endswith("_coverm.tsv"):
                data = pd.read_csv(file_path, sep='\t')
                data = data.iloc[:, [0, 2]]
                file_name = os.path.split(file)[1]
                sample_name = file_name.split('.')[0]
                data.columns = ["Genome", sample_name]
                all_samples.append(data)

        if all_samples:
            merged_data = all_samples[0]
            for sample_data in all_samples[1:]:
                merged_data = pd.merge(merged_data, sample_data, on="Genome", how="outer")

            output_file = os.path.join("/public/home/xiangya/liurong/SNP_ICI/2_GT_Pro_process/CoverM", f"{subdir}_merged_coverm.csv")
            merged_data.to_csv(output_file, sep=',', index=False)
            print(f"Merged file saved: {output_file}")




# -------- 03_Gtpro_merge --------
import os
import pandas as pd
import argparse


def load_annotation(annotation_file):
    ann = pd.read_csv(annotation_file, dtype={'species': str})
    ann['snp_id'] = ann.apply(lambda row: f"{row['species']}|{row['global_pos']}|{row['ref_allele']}|{row['alt_allele']}", axis=1)
    return ann[['species', 'global_pos', 'ref_allele', 'alt_allele', 'snp_id']]


def process_sample_file(file_path, snp_annotation):
    df = pd.read_csv(file_path, sep='\t', dtype={'species': str})
    df['snp_id'] = df.apply(lambda row: f"{row['species']}|{row['global_pos']}|{row['ref_allele']}|{row['alt_allele']}", axis=1)
    df = df[df['snp_id'].isin(snp_annotation['snp_id'])].copy()
    df['freq'] = df.apply(
        lambda row: row['alt_count'] / (row['ref_count'] + row['alt_count']) if (row['ref_count'] + row['alt_count']) > 0 else None,
        axis=1
    )
    return df.set_index('snp_id')['freq']


def build_matrix(input_folder, annotation_file, output_path):
    """Build sample x SNP frequency matrix."""
    snp_ann = load_annotation(annotation_file)
    snp_ids = snp_ann['snp_id'].tolist()

    matrix = pd.DataFrame(index=snp_ids, dtype='float32')

    processed_samples = 0
    for file in os.listdir(input_folder):
        if not file.endswith('.tsv'):
            continue

        sample_name = os.path.splitext(file)[0].split('.')[0]
        file_path = os.path.join(input_folder, file)

        try:
            freq_series = process_sample_file(file_path, snp_ann)
            matrix[sample_name] = freq_series
            processed_samples += 1
        except Exception as e:
            print(f"Warning: skipping file {file} (error: {str(e)})")
            continue

    matrix = matrix.T
    os.makedirs(os.path.dirname(output_path) or '.', exist_ok=True)
    matrix.to_csv(output_path, na_rep='NaN', sep=',')

    print(f"Completed: {processed_samples} samples | Matrix shape: {matrix.shape}")
    return matrix


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Build sample x SNP frequency matrix')
    parser.add_argument('input_folder', type=str, help='Folder containing per-sample TSV files')
    parser.add_argument('annotation_file', type=str, help='SNP annotation file (species, global_pos, ref_allele, alt_allele)')
    parser.add_argument('output_path', type=str, help='Output CSV matrix path')
    args = parser.parse_args()

    build_matrix(args.input_folder, args.annotation_file, args.output_path)



