"""
Task 03: End-to-End Bioinformatics Analysis Pipeline
Runs a 4-step sequence analysis pipeline on a FASTA file and keeps all intermediate outputs.
Usage: python run_pipeline.py
"""

import csv
from pathlib import Path

# =============================================================================
# PIPELINE PARAMETERS (All configurable settings in one place)
# =============================================================================
INPUT_FASTA = Path("data/hbb.fasta")
OUTPUT_DIR = Path("results")

MIN_SEQUENCE_LENGTH = 50       # Minimum valid sequence length (bp)
MIN_ORF_LENGTH = 90            # Minimum ORF length in nucleotides (30 amino acids)
START_CODON = "ATG"
STOP_CODONS = {"TAA", "TAG", "TGA"}

# Standard Genetic Code (DNA codons -> Amino Acids)
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# =============================================================================
# STEP 1: READ & CLEAN FASTA SEQUENCE
# =============================================================================
def step1_clean_fasta(input_path: Path, output_path: Path) -> Path:
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    header = ">unknown_sequence"
    seq_lines = []

    with input_path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line
            else:
                # Keep only standard nucleotide characters (convert U -> T if RNA)
                cleaned = line.upper().replace("U", "T")
                cleaned = "".join(base for base in cleaned if base in "ATGCN")
                seq_lines.append(cleaned)

    sequence = "".join(seq_lines)
    if len(sequence) < MIN_SEQUENCE_LENGTH:
        raise ValueError(
            f"Sequence length ({len(sequence)} bp) is below minimum threshold ({MIN_SEQUENCE_LENGTH} bp)."
        )

    with output_path.open("w", encoding="utf-8") as out:
        out.write(f"{header}\n")
        for i in range(0, len(sequence), 60):
            out.write(sequence[i : i + 60] + "\n")

    print(f"[Step 1] Cleaned FASTA saved to {output_path} ({len(sequence)} bp)")
    return output_path


# =============================================================================
# STEP 2: COMPUTE BASE COMPOSITION & GC CONTENT
# =============================================================================
def step2_compute_metrics(cleaned_fasta: Path, output_csv: Path) -> Path:
    header = ""
    seq_parts = []
    with cleaned_fasta.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                header = line[1:].strip()
            else:
                seq_parts.append(line)

    seq = "".join(seq_parts)
    length = len(seq)
    counts = {base: seq.count(base) for base in ["A", "T", "G", "C", "N"]}
    gc_percent = round(((counts["G"] + counts["C"]) / length) * 100, 2) if length else 0.0
    at_percent = round(((counts["A"] + counts["T"]) / length) * 100, 2) if length else 0.0

    with output_csv.open("w", newline="", encoding="utf-8") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(["Sequence_Header", "Length_bp", "A", "T", "G", "C", "N", "GC_Percent", "AT_Percent"])
        writer.writerow([header, length, counts["A"], counts["T"], counts["G"], counts["C"], counts["N"], gc_percent, at_percent])

    print(f"[Step 2] Sequence metrics saved to {output_csv} (GC: {gc_percent}%)")
    return output_csv


# =============================================================================
# STEP 3: FIND LONGEST ORF & TRANSLATE TO PROTEIN
# =============================================================================
def step3_find_orf_and_translate(cleaned_fasta: Path, output_protein_fasta: Path) -> Path:
    header = ""
    seq_parts = []
    with cleaned_fasta.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                header = line[1:].strip()
            else:
                seq_parts.append(line)

    seq = "".join(seq_parts)
    longest_orf = ""
    orf_start = -1

    # Scan all 3 forward reading frames
    for frame in range(3):
        i = frame
        while i <= len(seq) - 3:
            codon = seq[i : i + 3]
            if codon == START_CODON:
                for j in range(i + 3, len(seq) - 2, 3):
                    stop = seq[j : j + 3]
                    if stop in STOP_CODONS:
                        candidate = seq[i : j + 3]
                        if len(candidate) > len(longest_orf):
                            longest_orf = candidate
                            orf_start = i + 1  # 1-based coordinate
                        break
            i += 3

    if len(longest_orf) < MIN_ORF_LENGTH:
        protein = "NO_ORF_FOUND_ABOVE_THRESHOLD"
    else:
        protein = "".join(
            CODON_TABLE.get(longest_orf[k : k + 3], "X")
            for k in range(0, len(longest_orf) - 2, 3)
        ).rstrip("*")

    with output_protein_fasta.open("w", encoding="utf-8") as out:
        out.write(f">{header} | longest_ORF_start={orf_start} | length_aa={len(protein)}\n")
        for i in range(0, len(protein), 60):
            out.write(protein[i : i + 60] + "\n")

    print(f"[Step 3] Translated protein saved to {output_protein_fasta} ({len(protein)} aa)")
    return output_protein_fasta


# =============================================================================
# STEP 4: GENERATE FINAL SUMMARY REPORT
# =============================================================================
def step4_generate_report(metrics_csv: Path, protein_fasta: Path, report_path: Path) -> Path:
    with metrics_csv.open("r", encoding="utf-8") as f:
        metrics = next(csv.DictReader(f))

    protein_lines = [line.strip() for line in protein_fasta.open("r", encoding="utf-8") if line.strip()]
    protein_header = protein_lines[0][1:] if protein_lines else "N/A"
    protein_seq = "".join(protein_lines[1:]) if len(protein_lines) > 1 else "N/A"

    report_text = f"""============================================================
BIOINFORMATICS PIPELINE SUMMARY REPORT
============================================================
Input File       : {INPUT_FASTA}
Sequence Header  : {metrics['Sequence_Header']}
Sequence Length  : {metrics['Length_bp']} bp
Base Counts      : A={metrics['A']}, T={metrics['T']}, G={metrics['G']}, C={metrics['C']}, N={metrics['N']}
GC Content       : {metrics['GC_Percent']}%
AT Content       : {metrics['AT_Percent']}%

ORF & Translation
-----------------
Protein Header   : {protein_header}
Protein Length   : {len(protein_seq)} amino acids
Protein Preview  : {protein_seq[:60]}...

Intermediate Files Retained
---------------------------
1. {OUTPUT_DIR / 'step1_cleaned.fasta'}
2. {OUTPUT_DIR / 'step2_metrics.csv'}
3. {OUTPUT_DIR / 'step3_translated_protein.fasta'}
4. {report_path}
============================================================
"""
    report_path.write_text(report_text, encoding="utf-8")
    print(f"[Step 4] Final summary report saved to {report_path}")
    return report_path


# =============================================================================
# MAIN PIPELINE RUNNER
# =============================================================================
def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    print("Starting end-to-end bioinformatics pipeline...")

    step1_out = step1_clean_fasta(INPUT_FASTA, OUTPUT_DIR / "step1_cleaned.fasta")
    step2_out = step2_compute_metrics(step1_out, OUTPUT_DIR / "step2_metrics.csv")
    step3_out = step3_find_orf_and_translate(step1_out, OUTPUT_DIR / "step3_translated_protein.fasta")
    step4_generate_report(step2_out, step3_out, OUTPUT_DIR / "step4_final_report.txt")

    print("Pipeline completed successfully.")


if __name__ == "__main__":
    main()
