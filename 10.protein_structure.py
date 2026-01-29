# protein_structure
# 2026-01-04
# Wang Haoyi


#!/usr/bin/env python3
import sys
import argparse
import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Seq import MutableSeq


def detect_encoding(file_path):
    """Detect file encoding"""
    try:
        import chardet
        with open(file_path, 'rb') as f:
            raw_data = f.read()
            result = chardet.detect(raw_data)
            return result['encoding']
    except ImportError:
        encodings = ['utf-8', 'latin-1', 'cp1252', 'iso-8859-1']
        for encoding in encodings:
            try:
                with open(file_path, 'r', encoding=encoding) as f:
                    f.read()
                return encoding
            except UnicodeDecodeError:
                continue
        return 'latin-1'


def parse_snp_line(line):
    """
    Parse SNP line:
    - "100199|414796|C|T"
    - "contig pos ref alt" (tab/space separated, pos is 1-based)
    """
    line = line.strip()
    if not line or line.startswith("#"):
        return None
    if "|" in line:
        parts = line.split("|")
    else:
        parts = line.split()
    if len(parts) < 4:
        raise ValueError("SNP line must have four columns: id|pos|ref|alt or contig pos ref alt")
    snp_id = parts[0]
    pos = int(parts[1])
    ref = parts[2].upper()
    alt = parts[3].upper()
    return (snp_id, pos, ref, alt)


def find_feature_containing_pos(record, pos):
    """Find CDS Feature containing the SNP"""
    for feat in record.features:
        if feat.type != "CDS":
            continue
        start = int(feat.location.start)
        end = int(feat.location.end)
        if (pos - 1) >= start and (pos - 1) < end:
            return feat
    return None


from Bio.Seq import Seq, MutableSeq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import CompoundLocation, FeatureLocation
from typing import Dict

def _genome_pos_to_cds_index(feat, pos):
    """
    Map genome coordinate pos (1-based) to index (0-based) in the extracted CDS.
    Supports FeatureLocation and CompoundLocation.
    Returns cds_index (int), raises ValueError if pos is not within any subpart.
    """
    g = pos - 1
    parts = feat.location.parts if isinstance(feat.location, CompoundLocation) else [feat.location]
    total_len = 0
    for p in parts:
        total_len += int(p.end) - int(p.start)
    offset = 0
    found = False
    cds_index = None
    for p in parts:
        pstart = int(p.start)
        pend = int(p.end)
        if pstart <= g < pend:
            idx_in_part = g - pstart
            cds_index = offset + idx_in_part
            found = True
            break
        offset += (pend - pstart)
    if not found:
        raise ValueError(f"Genome position {pos} is not within any exon of the CDS.")
    if feat.location.strand == -1:
        cds_index = total_len - 1 - cds_index
    return cds_index

def apply_snp_and_translate(record, feat, pos, alt_base) -> dict:
    """
    Apply SNP (pos, alt_base) on the record and return codon/amino acid change information.
    Process:
      1. Replace SNP on the forward strand of the genome
      2. Extract CDS region
      3. If CDS is on the reverse strand, take reverse_complement to get translation direction
      4. Translate to get original and mutated protein sequences
    """
    from Bio.Seq import Seq, MutableSeq

    if not (isinstance(alt_base, str) and len(alt_base) == 1):
        raise ValueError("alt_base must be a single character")
    alt_base = alt_base.upper()

    codon_start = int(feat.qualifiers.get("codon_start", ["1"])[0])
    transl_table = int(feat.qualifiers.get("transl_table", ["11"])[0])
    strand = feat.location.strand

    mutable_seq = MutableSeq(str(record.seq))
    print(f"Replacing {mutable_seq[pos - 1]} with {alt_base}...")
    mutable_seq[pos - 1] = alt_base
    mutated_record_seq = Seq(str(mutable_seq))

    orig_cds = feat.extract(record.seq)
    mutated_cds = feat.extract(mutated_record_seq)

    start = int(feat.location.start)
    end = int(feat.location.end)
    if strand == 1:
        cds_index = pos - 1 - start
    elif strand == -1:
        cds_index = end - 1 - (pos - 1)
    else:
        raise ValueError("Unknown strand")

    if cds_index < 0 or cds_index >= len(orig_cds):
        raise ValueError("CDS index out of range")

    fs = codon_start - 1
    adj = cds_index - fs
    codon_number = adj // 3
    pos_in_codon = adj % 3
    codon_start_idx = fs + codon_number * 3

    orig_codon = orig_cds[codon_start_idx: codon_start_idx + 3]
    mut_codon = mutated_cds[codon_start_idx: codon_start_idx + 3]
    aa_before = orig_codon.translate(table=transl_table)
    aa_after = mut_codon.translate(table=transl_table)
    aa_before_full = orig_cds[fs:].translate(table=transl_table)
    aa_after_full = mutated_cds[fs:].translate(table=transl_table)

    if str(aa_before) == str(aa_after):
        mut_type = "synonymous"
    elif str(aa_after) == "*":
        mut_type = "nonsense"
    else:
        mut_type = "missense"

    return {
        "pos": pos,
        "alt_base": alt_base,
        "strand": strand,
        "codon_start": codon_start,
        "codon_number_1based": codon_number + 1,
        "pos_in_codon_1based": pos_in_codon + 1,
        "orig_codon": str(orig_codon),
        "mut_codon": str(mut_codon),
        "aa_before": str(aa_before),
        "aa_after": str(aa_after),
        "aa_change": f"{aa_before}->{aa_after}",
        "mut_type": mut_type,
        "aa_seq_before_full": str(aa_before_full),
        "aa_seq_after_full": str(aa_after_full),
        "mutated_record_seq": mutated_record_seq
    }



def main():
    parser = argparse.ArgumentParser(description="Perform genomic substitution with SNP using gbk file and obtain mutated protein")
    parser.add_argument("--gbk", required=True, help="Reference GenBank file")
    parser.add_argument("--snp", required=True, help="Single SNP or SNP file path")
    parser.add_argument("--contig", default=None, help="Specify contig (if gbk contains multiple records)")
    parser.add_argument("--out_prefix", default="snp_out", help="Output prefix")
    parser.add_argument("--encoding", default="auto", help="File encoding (default: auto detect)")
    args = parser.parse_args()

    # --- 1. Read gbk ---
    if args.encoding == "auto":
        encoding = detect_encoding(args.gbk)
    else:
        encoding = args.encoding
    print(f"Using encoding: {encoding} to read file", file=sys.stderr)

    try:
        with open(args.gbk, 'r', encoding=encoding) as handle:
            records = list(SeqIO.parse(handle, "genbank"))
    except UnicodeDecodeError as e:
        print(f"Encoding {encoding} failed: {e}", file=sys.stderr)
        with open(args.gbk, 'r', encoding='latin-1') as handle:
            records = list(SeqIO.parse(handle, "genbank"))

    if not records:
        print("Unable to read records from gbk", file=sys.stderr)
        sys.exit(1)

    # --- 2. Select record ---
    if args.contig:
        rec = next((r for r in records if r.id == args.contig or r.name == args.contig or args.contig in r.description), None)
        if rec is None:
            print(f"Unable to find specified contig: {args.contig}", file=sys.stderr)
            sys.exit(1)
    else:
        if len(records) > 1:
            print("Warning: gbk contains multiple records, using the first by default.", file=sys.stderr)
        rec = records[0]

    # --- 3. SNP input ---
    snp_lines = []
    if os.path.isfile(args.snp):
        try:
            with open(args.snp, 'r', encoding='utf-8') as fh:
                for L in fh:
                    p = parse_snp_line(L)
                    if p:
                        snp_lines.append(p)
        except UnicodeDecodeError:
            with open(args.snp, 'r', encoding='latin-1') as fh:
                for L in fh:
                    p = parse_snp_line(L)
                    if p:
                        snp_lines.append(p)
    else:
        p = parse_snp_line(args.snp)
        if p:
            snp_lines.append(p)

    if not snp_lines:
        print("No valid SNP data found", file=sys.stderr)
        sys.exit(1)

    # --- 4. Process each SNP ---
    for snp_id, pos, ref, alt in snp_lines:
        print(f"=== SNP: {snp_id} {pos} {ref} -> {alt}")
        genomic_base = rec.seq[pos - 1].upper()
        print("Reference base:", genomic_base)
        if genomic_base != ref.upper():
            print(f"Warning: Provided reference base {ref} does not match gbk ({genomic_base})", file=sys.stderr)

        feat = find_feature_containing_pos(rec, pos)
        if not feat:
            print("This site is not in a CDS, only replacing the genomic sequence.")
            new_seq_mut = MutableSeq(str(rec.seq))
            new_seq_mut[pos - 1] = alt
            new_rec = SeqRecord(Seq(str(new_seq_mut)), id=rec.id,
                                description=f"{rec.description} mutated {snp_id}_{pos}_{ref}>{alt}")
            new_rec.annotations["molecule_type"] = "DNA"
            out_fasta = f"{args.out_prefix}_{snp_id}_{pos}.fasta"
            SeqIO.write(new_rec, out_fasta, "fasta")
            print("Output:", out_fasta)
            continue

        try:
            result = apply_snp_and_translate(rec, feat, pos, alt)
            print("Gene:", {k: v for k, v in feat.qualifiers.items() if k in ("gene", "locus_tag", "product")})
            print("CDS strand:", feat.location.strand)
            print("Codon number:", result["codon_number_1based"])
            print("Position within codon:", result["pos_in_codon_1based"])
            print("Original codon:", result["orig_codon"], "->", result["aa_before"])
            print("Mutated codon:", result["mut_codon"], "->", result["aa_after"])

            mutation_type = "synonymous mutation" if result["aa_before"] == result["aa_after"] else f"missense mutation {result['aa_before']}->{result['aa_after']}"
            print("Result:", mutation_type)

            aa_change = f"p.{result['aa_before']}{result['codon_number_1based']}{result['aa_after']}"

            fa_name_orig = f"{args.out_prefix}_{snp_id}_{pos}_original_protein.faa"
            prot_rec_orig = SeqRecord(
                Seq(result["aa_seq_before_full"]),
                id=f"{snp_id}_{pos}_original",
                description=f"original protein {rec.id} {aa_change} {ref}>{alt}"
            )
            prot_rec_orig.annotations["molecule_type"] = "protein"
            SeqIO.write(prot_rec_orig, fa_name_orig, "fasta")

            fa_name_mut = f"{args.out_prefix}_{snp_id}_{pos}_mutated_protein.faa"
            prot_rec_mut = SeqRecord(
                Seq(result["aa_seq_after_full"]),
                id=f"{snp_id}_{pos}_mutated",
                description=f"mutated protein {rec.id} {aa_change} {ref}>{alt}"
            )
            prot_rec_mut.annotations["molecule_type"] = "protein"
            SeqIO.write(prot_rec_mut, fa_name_mut, "fasta")

            print(f"Output protein sequences:\n  Original: {fa_name_orig}\n  Mutated: {fa_name_mut}")

            mutated_record = SeqRecord(result["mutated_record_seq"], id=rec.id,
                                       description=f"{rec.description} mutated {snp_id}_{pos}_{ref}>{alt}")
            mutated_record.annotations["molecule_type"] = "DNA"
            gbk_out = f"{args.out_prefix}_{snp_id}_{pos}_mutated.gbk"
            SeqIO.write(mutated_record, gbk_out, "genbank")
            print("Output mutated GenBank:", gbk_out)

        except Exception as e:
            print(f"Error processing SNP {snp_id}: {e}", file=sys.stderr)
            continue



if __name__ == "__main__":
    main()

# Example usage:
# python snp.py --gbk prokka_output/102545.gbk --snp "102545|3326|G|C" --contig contig68372