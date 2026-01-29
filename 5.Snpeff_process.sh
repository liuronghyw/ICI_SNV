# 5.Snpeff_process
# 2026-01-04
# Author: Wang Haoyi

#---------1.annotation------------
base_dir="snpeff/gt_pro_reference"
tsv_file="/snp_candidate_species.tsv"
output_vcf="out4.vcf"

ids=$(awk -F',' '{print $1}' "$tsv_file")

for id in $ids; do
    species_dir="$base_dir/$id"
    input_vcf="$species_dir/snp4.vcf"
    annotated_vcf="$species_dir/$output_vcf"
    cd $species_dir
    if [[ ! -f "$input_vcf" ]]; then
        echo "  Skipping $id: $input_vcf not found"
        continue
    fi

    echo "Annotating species $id ..."
    
    snpEff "$id" "$input_vcf" > "$annotated_vcf"
    
    if [[ $? -eq 0 ]]; then
        echo " $id annotation completed: $annotated_vcf"
    else
        echo " $id annotation failed"
    fi
done


#-----------2.built_database----------
source ~/.conda/envs/snpeff/bin/activate snpeff

snpeff_dir="snpeff"
output_dir="$snpeff_dir/gt_pro_reference"
tsv_file="snpeff/meta_os_pfs_response/meta_os_pfs_reponse_species.csv"
config_file=".conda/envs/snpeff/share/snpeff-5.2-1/snpEff.config"

cd "$snpeff_dir"

mapfile -t ids < <(awk -F',' '{print $1}' "$tsv_file")

for id in "${ids[@]}"; do
    gbk_file="$output_dir/$id/prokka_output/${id}.gbk"
    db_dir=".conda/envs/snpeff/share/snpeff-5.2-1/data/$id"

    if [[ -f "$gbk_file" ]]; then
        echo "[INFO] Processing $id..."

        mkdir -p "$db_dir"
        cp "$gbk_file" "$db_dir/genes.gbk"

        if ! grep -q "^$id.genome" "$config_file"; then
            echo "$id.genome : $id" >> "$config_file"
        fi

        snpEff build -genbank -v "$id"
    else
        echo "[WARN] GBK file not found: $gbk_file, skipping"
    fi
done


#-----------3.calculate_contig_counts----------
dir1="snpeff/gt_pro_reference"
dir2="snpeff/geneSequence"
tsv_file="snpeff/species_taxonomy_ext.tsv"

printf "%-10s\t%-10s\t%-10s\n" "SpeciesID" "gt_pro" "uhgg_catalog" 
echo "--------------------------------------------------"

ids=$(awk -F'\t' '{print $2}' "$tsv_file")

for id in $ids; do
    genome_file1="$dir1/$id/reference.fna"
    genome_file2="$dir2/$id/MGYG-HGUT-${id:1:5}.fna"
    
    count1=0
    count2=0
    
    if [[ -f "$genome_file1" ]]; then
        count1=$(grep -c "^>" "$genome_file1" 2>/dev/null)
    fi
    
    if [[ -f "$genome_file2" ]]; then
        count2=$(grep -c "^>" "$genome_file2" 2>/dev/null)
    fi
    
    printf "%-10s\t%-10s\t%-10s\n" "$id" "$count1" "$count2" 
    
    if [[ ! -f "$genome_file1" && ! -f "$genome_file2" ]]; then
        echo "Warning: Genome files for species $id not found in both directories"
    fi
done


#-----------4.contig_extract----------
tsv2="snpeff/candidate_biomarker/snp_candidate_split.csv"
tsv1="snpeff/variants_main.covered.hq.snp_dict.tsv"
output="snpeff/candidate_biomarker/snp_candidate_species_contig.tsv"

awk -F',' '{print $1 "\t" $2}' "$tsv2" > tsv2_keys.tmp

awk -F'\t' 'NR==FNR {keys[$1 "\t" $2]; next} ($1 "\t" $2) in keys' tsv2_keys.tmp "$tsv1" > "$output"

rm tsv2_keys.tmp

echo "Processing completed. Results saved to $output"


#-----------5.contig_id_extraction----------
snpeff_dir="snpeff"
output_dir="$snpeff_dir/gt_pro_reference"
tsv_file="$snpeff_dir/species_in_snp.tsv"
contig_list_file="$snpeff_dir/species_contig.tsv"

: > "$contig_list_file"

mapfile -t ids < <(awk -F'\t' '{print $1}' "$tsv_file")

echo "[INFO] Starting contig information extraction..."

for id in "${ids[@]}"; do
    fna_file="$output_dir/$id/prokka_output/${id}.fna"

    if [[ -f "$fna_file" ]]; then
        grep '^>' "$fna_file" | sed 's/^>//; s/ .*//' | while read contig; do
            echo -e "${id}\t${contig}" >> "$contig_list_file"
        done
    else
        echo "[WARN] FNA file not found: $fna_file, skipping"
    fi
done

echo "[INFO] Contig information extraction completed. Saved to: $contig_list_file"


#-----------6.download_genomes----------
base_url="https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v1.0/uhgg_catalogue"
output_dir="snpeff/geneSequence"
tsv_file="snpeff/geneSequence/species_taxonomy_ext.tsv"

ids=$(awk -F'\t' '{print $2}' "$tsv_file")

for id in $ids; do
    mkdir -p "$output_dir/$id/"
    url="${base_url}/MGYG-HGUT-${id:1:3}/MGYG-HGUT-${id:1:5}/genome/MGYG-HGUT-${id:1:5}.fna"
    wget -P "$output_dir/$id/" "$url"
done


#-----------7.gbk_fix_contig_names----------
input_file="snpeff/os_pfs_RCC/os_pfs_RCC_species_contig.tsv"
base_dir=".conda/envs/snpeff/share/snpeff-5.2-1/data"

awk '{print $1 "\t" $3}' "$input_file" | sort -u | while read species contig; do
    gbk_file="$base_dir/$species/genes.gbk"
    temp_file="${gbk_file}.tmp"

    if [[ ! -f "$gbk_file" ]]; then
        echo "❗ File not found: $gbk_file"
        continue
    fi

    awk -v contig="$contig" '
    BEGIN { done=0 }
    {
        if ($1 == "LOCUS" && done == 0 && match($0, contig)) {
            sub(contig, contig " ", $0)
            print "✔ Processed contig: " contig > "/dev/stderr"
            done=1
        }
        print
    }' "$gbk_file" > "$temp_file"

    mv "$temp_file" "$gbk_file"
done


#-----------8.gbk_month_format_fix----------
base_dir="snpeff/gt_pro_reference"
cd "${base_dir}"

for gbk_file in */prokka_output/*.gbk; do
    if [ -f "$gbk_file" ]; then
        echo "Processing file: $gbk_file"
        sed -i 's/9月/sep/g' "$gbk_file"
    fi
done

echo "All GBK files processed!"


#-----------9.contig_renaming_global----------
base_dir="snpeff/gt_pro_reference"
global_mapping="snpeff/contig_mapping_global.csv"

echo -e "SampleID,OldName,NewName" > "$global_mapping"

global_count=0

for fna_file in $(find "$base_dir" -type f -name "reference.fna"); do
    dir_path=$(dirname "$fna_file")
    sample_id=$(basename "$dir_path")
    output_fna="${dir_path}/reference2.fna"

    : > "$output_fna"

    while IFS= read -r line; do
        if [[ "$line" =~ ^\> ]]; then
            ((global_count++))
            old_name="$line"
            new_name=">contig${global_count}"

            echo -e "${sample_id},${old_name},${new_name}" >> "$global_mapping"

            echo "$new_name" >> "$output_fna"
        else
            echo "$line" >> "$output_fna"
        fi
    done < "$fna_file"
    echo ">>> Completed sample: $sample_id"
done

echo "✅ All files processed! Global mapping table saved to: $global_mapping"


#-----------10.merge_vcf_files----------
base_dir="snpeff/gt_pro_reference"
tsv_file="snpeff/candidate_biomarker/snp_candidate_species.tsv"
output_vcf="snpeff/candidate_biomarker/merged_snp.vcf"

echo -e "##fileformat=VCFv4.2\n##source=CustomSNPs\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" > "$output_vcf"

ids=$(awk -F'\t' '{print $1}' "$tsv_file" | paste -sd' ')

for id in $ids; do
    vcf_file="$base_dir/$id/out4.vcf"
    if [[ -f "$vcf_file" ]]; then
        echo "[INFO] Merging $vcf_file"
        grep -v '^#' "$vcf_file" >> "$output_vcf"
    else
        echo "[WARN] Missing $vcf_file, skipping"
    fi
done

echo "✅ Merge completed: $output_vcf"


#-----------11.prokka_annotation----------
source .conda/envs/prokka/bin/activate prokka

output_dir="snpeff/gt_pro_reference"
tsv_file="snpeff/meta_os_pfs_response/meta_os_pfs_reponse_species.csv"

ids=$(awk -F'\t' '{print $1}' "$tsv_file")

for id in $ids; do
    genome_file="$output_dir/$id/reference2.fna"

    if [[ -d "$output_dir/$id/prokka_output" ]]; then
        rm -r "$output_dir/$id/prokka_output"
        echo "Removed $id/prokka_output"
    fi
    echo "Starting annotation for $id"
    prokka --outdir "$output_dir/$id/prokka_output" --prefix "$id"  --cpus 48 "$genome_file"
done


#-----------12.replace_contig_names----------
MAPPING_FILE="snpeff/meta_os_pfs_response/contig_mapping_global.tsv"
VCF_FILE="snpeff/candidate_biomarker/snp_candidate_species_contig.tsv"
OUTPUT_FILE="snpeff/candidate_biomarker/replace_species_contig.tsv"

declare -A name_mapping

while IFS=$'\t' read -r sample_id old_name new_name; do
    clean_old=$(echo "$old_name" | sed 's/^>//' | tr -d '[:space:]')
    clean_new=$(echo "$new_name" | sed 's/^>//' | tr -d '[:space:]')
    
    name_mapping["$clean_old"]="$clean_new"
done < "$MAPPING_FILE"

while IFS=$'\t' read -r -a fields; do
    if [[ ${#fields[@]} -ge 3 ]]; then
        old_id="${fields[2]}"
        clean_old_id=$old_id
        
        if [[ -n "${name_mapping["$clean_old_id"]}" ]]; then
            fields[2]="${name_mapping["$clean_old_id"]}"
        fi
        
        printf "%s," "${fields[@]}"
        printf "\n"
    else
        echo "$line"
    fi
done < "$VCF_FILE" > "$OUTPUT_FILE"

echo "Replacement completed! Results saved to $OUTPUT_FILE"


#-----------13.vcf_build_from_snps----------
input="snpeff/candidate_biomarker/replace_species_contig.csv"
csv_file="snpeff/candidate_biomarker/snp_candidate_species.tsv"
base_dir="snpeff/gt_pro_reference"

vcf_header="##fileformat=VCFv4.2
##2025.11.10
##meta_os_pfs_response
##source=CustomSNPs
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"

ids=$(awk -F$',' '{print $1}' "$csv_file")

tmp_snp="tmp_snp.tsv"
cp "$input" "$tmp_snp"

for id in $ids; do
    out_dir="$base_dir/$id"
    out_vcf="$out_dir/snp4.vcf"

    mkdir -p "$out_dir"

    echo -e "$vcf_header" > "$out_vcf"

    awk -v species="$id" '
        BEGIN {  FS = ","; OFS = "\t"  }
        $1 == species {
            printf "%s\t%s\t%s\t%s\t%s\t.\t.\t.\n", $3, $4+1,$2,$5, $6
        }
    ' "$tmp_snp" >> "$out_vcf"
    echo "$id complete"
done