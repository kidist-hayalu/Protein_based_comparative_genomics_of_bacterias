import argparse, csv, re, sys
from collections import Counter
from pathlib import Path
from Bio import SeqIO

PROJECT_DIR = Path(__file__).resolve().parent.parent
MANIFEST = (PROJECT_DIR / "data" / "metadata" / "dataset_manifest.csv")
RAW_DIR = PROJECT_DIR / "data" / "raw" / "proteins"
PROCESSED_DIR = (PROJECT_DIR / "data" / "processed" / "proteomes")
REPORT_DIR = PROJECT_DIR / "results" / "validation"
EXPECTED_SPECIES_COUNT = 10
VALID_AA = set("ACDEFGHIKLMNPQRSTVWYBXZJUO")

ASSEMBLY_PATTERN = re.compile(r"^GC[AF]_\d+\.\d+$")

errors = []
warnings = []
report = []


def error(message):
    errors.append(message)
    print(f"[ERROR] {message}")

def warning(message):
    warnings.append(message)
    print(f"[WARNING] {message}")

def success(message):
    print(f"[OK] {message}")

def validate_manifest():
    print("\nVALIDATING DATASET MANIFEST")

    if not MANIFEST.exists():
        error(f"Manifest not found: {MANIFEST}")
        return []

    try:
        with MANIFEST.open(
            "r", newline="", encoding="utf-8-sig"
        ) as file:
            reader = csv.DictReader(file)
            rows = list(reader)
            columns = reader.fieldnames or []

    except Exception as exc:
        error(f"Could not read manifest: {exc}")
        return []

    required_columns = {
        "species",
        "strain",
        "phylum",
        "assembly_accession"
    }

    missing_columns = required_columns - set(columns)

    if missing_columns:
        error(
            f"Missing manifest columns: {sorted(missing_columns)}"
        )
        return []

    if len(rows) != EXPECTED_SPECIES_COUNT:
        error(
            f"Expected {EXPECTED_SPECIES_COUNT} species, "
            f"found {len(rows)} rows."
        )
    else:
        success(f"Found {len(rows)} manifest records.")

    species_names = [
        row["species"].strip().lower()
        for row in rows
    ]

    duplicates = [
        name for name, count in Counter(species_names).items()
        if count > 1
    ]

    if duplicates:
        error(f"Duplicate species entries: {duplicates}")

    for index, row in enumerate(rows, start=2):

        species = row["species"].strip()
        strain = row["strain"].strip()
        phylum = row["phylum"].strip()
        accession = row["assembly_accession"].strip()

        if not all([species, strain, phylum, accession]):
            error(
                f"Manifest row {index} contains an empty field."
            )
            continue

        if accession.upper() in {
            "TO_BE_VERIFIED",
            "NA",
            "NONE",
            "UNKNOWN"
        }:
            error(
                f"{species}: assembly accession is not verified."
            )

        elif not ASSEMBLY_PATTERN.fullmatch(accession):
            error(
                f"{species}: invalid NCBI assembly accession "
                f"format: {accession}"
            )

        report.append({
            "species": species,
            "strain": strain,
            "phylum": phylum,
            "assembly_accession": accession
        })

    if not errors:
        success("Manifest validation passed.")

    return report

def validate_fasta_file(species, fasta_path):

    print(f"\nChecking: {species}")

    if not fasta_path.exists():
        error(f"{species}: FASTA file is missing.")
        return None

    if fasta_path.stat().st_size == 0:
        error(f"{species}: FASTA file is empty.")
        return None

    protein_count = 0
    invalid_records = 0
    duplicate_ids = []
    duplicate_sequences = 0

    seen_ids = set()
    seen_sequences = set()

    total_residues = 0

    try:
        for record in SeqIO.parse(fasta_path, "fasta"):

            protein_count += 1

            protein_id = record.id
            sequence = str(record.seq).upper()

            if not protein_id:
                error(f"{species}: empty protein identifier.")
                invalid_records += 1
                continue

            if protein_id in seen_ids:
                duplicate_ids.append(protein_id)

            seen_ids.add(protein_id)

            if not sequence:
                error(
                    f"{species}: empty sequence: {protein_id}"
                )
                invalid_records += 1
                continue
            if sequence.endswith("*"):
                sequence = sequence[:-1]
            if "*" in sequence:
                error(
                    f"{species}: internal stop symbol in "
                    f"{protein_id}"
                )
                invalid_records += 1

            invalid_symbols = set(sequence) - VALID_AA

            if invalid_symbols:
                error(
                    f"{species}: invalid symbols "
                    f"{sorted(invalid_symbols)} in {protein_id}"
                )
                invalid_records += 1

            if sequence in seen_sequences:
                duplicate_sequences += 1

            seen_sequences.add(sequence)

            total_residues += len(sequence)

    except Exception as exc:
        error(f"{species}: FASTA parsing failed: {exc}")
        return None

    if protein_count == 0:
        error(f"{species}: no protein records found.")
        return None

    if duplicate_ids:
        error(
            f"{species}: {len(duplicate_ids)} duplicate "
            "protein identifiers found."
        )

    if duplicate_sequences:
        warning(
            f"{species}: {duplicate_sequences} duplicate "
            "protein sequences found under different IDs."
        )

    if invalid_records == 0 and not duplicate_ids:
        success(
            f"{species}: {protein_count} protein records "
            f"validated."
        )

    return {
        "species": species,
        "fasta_file": str(fasta_path),
        "protein_count": protein_count,
        "total_residues": total_residues,
        "duplicate_sequences": duplicate_sequences,
        "invalid_records": invalid_records
    }


def validate_proteome_directory(manifest, directory):
    print("\n2. VALIDATING PROTEOME FILES")

    if not directory.exists():
        error(f"Proteome directory does not exist: {directory}")
        return []

    results = []

    expected_files = set()

    for entry in manifest:

        species = entry["species"]
        filename = species.lower().replace(" ", "_") + ".faa"

        expected_files.add(filename)

        fasta_path = directory / filename

        result = validate_fasta_file(species, fasta_path)

        if result:
            results.append(result)

    actual_files = {
        path.name
        for path in directory.glob("*.faa")
    }

    unexpected_files = actual_files - expected_files

    if unexpected_files:
        warning(
            "Unexpected FASTA files found: "
            + ", ".join(sorted(unexpected_files))
        )

    missing_files = expected_files - actual_files

    if missing_files:
        error(
            "Missing expected FASTA files: "
            + ", ".join(sorted(missing_files))
        )

    return results


def save_report(stage, results):

    REPORT_DIR.mkdir(parents=True, exist_ok=True)

    output_file = REPORT_DIR / f"input_check_{stage}.csv"

    fields = [
        "species",
        "fasta_file",
        "protein_count",
        "total_residues",
        "duplicate_sequences",
        "invalid_records"
    ]

    with output_file.open(
        "w", newline="", encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(results)

    print(f"\nReport saved: {output_file}")

def main():

    parser = argparse.ArgumentParser(
        description="Validate pipeline input data."
    )

    parser.add_argument(
        "--stage",
        choices=["manifest", "raw", "processed"],
        default="manifest",
        help="Which input stage to validate."
    )

    args = parser.parse_args()

    print("INPUT VALIDATION")
    manifest = validate_manifest()

    if errors:
        print("\nManifest validation failed.")
        sys.exit(1)

    if args.stage == "manifest":
        print("\nManifest checks completed.")

    elif args.stage == "raw":

        results = validate_proteome_directory(
            manifest, RAW_DIR
        )
        save_report("raw", results)

    elif args.stage == "processed":

        results = validate_proteome_directory(
            manifest, PROCESSED_DIR
        )
        save_report("processed", results)

    print("VALIDATION SUMMARY")
    print(f"Errors:   {len(errors)}")
    print(f"Warnings: {len(warnings)}")

    if errors:
        print("\nINPUT VALIDATION FAILED.")
        sys.exit(1)

    print("\nINPUT VALIDATION PASSED.")


if __name__ == "__main__":
    main()
