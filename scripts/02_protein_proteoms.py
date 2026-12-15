from Bio import SeqIO
from pathlib import Path
import csv

PROJECT_DIR = Path(__file__).resolve().parents[1]

RAW_DIR = PROJECT_DIR / "data/raw/proteins"
OUTPUT_DIR = PROJECT_DIR / "data/processed/proteomes"
REPORT_DIR = PROJECT_DIR / "results/validation"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
REPORT_DIR.mkdir(parents=True, exist_ok=True)

VALID_AA = set("ACDEFGHIKLMNPQRSTVWYBXZJUO")

report = []

for fasta_file in sorted(RAW_DIR.glob("*.faa")):

    records = list(SeqIO.parse(fasta_file, "fasta"))

    duplicate_ids = []
    invalid_records = []
    empty_records = []

    seen_ids = set()
    sequence_set = set()

    output_records = []

    for record in records:

        if record.id in seen_ids:
            duplicate_ids.append(record.id)

        seen_ids.add(record.id)

        sequence = str(record.seq).upper()

        # Remove a terminal stop symbol for protein analysis.
        if sequence.endswith("*"):
            sequence = sequence[:-1]

        if not sequence:
            empty_records.append(record.id)
            continue

        invalid_chars = set(sequence) - VALID_AA

        if invalid_chars:
            invalid_records.append(
                f"{record.id}: {''.join(sorted(invalid_chars))}"
            )
            continue

        # Preserve original identifiers and descriptions.
        record.seq = record.seq.__class__(sequence)

        output_records.append(record)
        sequence_set.add(sequence)

    # Stop rather than silently passing questionable data onward.
    status = "PASS"

    if not records or duplicate_ids or invalid_records or empty_records:
        status = "FAIL"

    if status == "PASS":

        output_file = OUTPUT_DIR / fasta_file.name

        SeqIO.write(
            output_records,
            output_file,
            "fasta"
        )

    report.append({
        "Species": fasta_file.stem,
        "Protein_records": len(records),
        "Valid_records": len(output_records),
        "Duplicate_IDs": len(duplicate_ids),
        "Invalid_records": len(invalid_records),
        "Empty_records": len(empty_records),
        "Unique_sequences": len(sequence_set),
        "Status": status
    })

    print(f"{fasta_file.name}: {status}")

report_file = REPORT_DIR / "validation_report.csv"

with open(report_file, "w", newline="") as file:

    writer = csv.DictWriter(
        file,
        fieldnames=report[0].keys()
    )

    writer.writeheader()
    writer.writerows(report)

print("\nValidation report saved:", report_file)

if any(item["Status"] == "FAIL" for item in report):
    raise SystemExit("Validation failed. Correct the affected FASTA files.")