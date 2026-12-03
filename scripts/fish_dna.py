from pathlib import Path
import csv

from Bio import SeqIO
from Bio.Align import PairwiseAligner

ROOT = Path(__file__).resolve().parents[1]

LENGTHS = [100, 200, 300, 500]

MIN_IDENTITY = 98.0
MIN_COVERAGE = 95.0
MIN_MARGIN = 1.0


def read_fasta(path):
    records = []

    for record in SeqIO.parse(path, "fasta"):
        accession, species = record.description.split("|", 1)
        species = species.strip()
        sequence = str(record.seq).upper()

        if not sequence or set(sequence) - set("ACGT"):
            raise ValueError("Invalid DNA: " + accession)

        records.append({
            "accession": accession,
            "species": species,
            "sequence": sequence
        })

    if not records:
        raise ValueError("No sequences found in " + str(path))

    return records


def make_aligner():
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1

    aligner.end_deletion_score = 0

    return aligner


def compare(query, reference, aligner):
    alignment = aligner.align(reference, query)[0]

    aligned_reference = str(alignment[0])
    aligned_query = str(alignment[1])

    first = next(
        i for i, base in enumerate(aligned_query) if base != "-"
    )
    last = len(aligned_query.rstrip("-"))

    matches = 0
    paired_bases = 0

    for i in range(first, last):
        reference_base = aligned_reference[i]
        query_base = aligned_query[i]

        if reference_base != "-" and query_base != "-":
            paired_bases += 1

            if reference_base == query_base:
                matches += 1

    identity = 100 * matches / (last - first)
    coverage = 100 * paired_bases / len(query)

    return {
        "score": float(alignment.score),
        "identity": identity,
        "coverage": coverage
    }


def identify(query, references, aligner):
    if not query or set(query) - set("ACGT"):
        raise ValueError("Query must contain only A, C, G, and T.")

    if not references:
        raise ValueError("Reference collection is empty.")

    best_by_species = {}

    for reference in references:
        hit = compare(query, reference["sequence"], aligner)

        hit["species"] = reference["species"]
        hit["accession"] = reference["accession"]

        previous = best_by_species.get(hit["species"])

        if previous is None or hit["score"] > previous["score"]:
            best_by_species[hit["species"]] = hit

    ranked = sorted(
        best_by_species.values(),
        key=lambda hit: (-hit["score"], hit["species"])
    )

    best = ranked[0]
    runner = ranked[1] if len(ranked) > 1 else None

    margin = 0.0

    if runner is not None:
        margin = (
            100 * (best["score"] - runner["score"]) / (2 * len(query))
        )

    reasons = []

    if best["identity"] < MIN_IDENTITY:
        reasons.append("low_identity")

    if best["coverage"] < MIN_COVERAGE:
        reasons.append("low_coverage")

    if runner is None:
        reasons.append("only_one_reference_species")
    elif margin < MIN_MARGIN:
        reasons.append("similar_species_scores")

    status = "uncertain" if reasons else "accepted"

    return {
        "predicted_species": (
            best["species"] if status == "accepted" else "uncertain"
        ),
        "nearest_species": best["species"],
        "reference_accession": best["accession"],
        "identity": round(best["identity"], 6),
        "coverage": round(best["coverage"], 6),
        "margin": round(margin, 6),
        "status": status,
        "reason": ";".join(reasons) if reasons else "passes_rule"
    }


def main():
    references = read_fasta(ROOT / "data" / "reference.fasta")
    tests = read_fasta(ROOT / "data" / "test.fasta")

    reference_ids = {r["accession"] for r in references}
    test_ids = {r["accession"] for r in tests}

    if reference_ids & test_ids:
        raise ValueError("Reference and test accessions overlap.")

    reference_sequences = {r["sequence"] for r in references}
    test_sequences = {r["sequence"] for r in tests}

    if reference_sequences & test_sequences:
        raise ValueError("Reference and test sequences overlap.")

    aligner = make_aligner()

    # Check 1: checks if all five full species names were loaded
    species_names = set()

    for reference in references:
        species_names.add(reference["species"])

    assert species_names == {
        "Thunnus albacares",
        "Thunnus obesus",
        "Thunnus alalunga",
        "Thunnus thynnus",
        "Katsuwonus pelamis"
    }, "Species names were not read correctly."

    print("Check 1 passed: all five species names loaded.")

    # Check 2: checks if identical DNA has 100% identity and coverage
    sequence = references[0]["sequence"]
    comparison = compare(sequence, sequence, aligner)

    assert comparison["identity"] == 100, "Exact identity check failed."
    assert comparison["coverage"] == 100, "Exact coverage check failed."

    print("Check 2 passed: identical DNA matches completely.")

    # Check 3: checks if identical matches to two species are uncertain
    example_references = [
        {
            "accession": "example1",
            "species": "Species A",
            "sequence": "ACGTACGTACGT"
        },
        {
            "accession": "example2",
            "species": "Species B",
            "sequence": "ACGTACGTACGT"
        }
    ]

    result = identify(
        "ACGTACGTACGT",
        example_references,
        aligner
    )

    assert result["status"] == "uncertain", "Ambiguity check failed."

    print("Check 3 passed: identical species matches are uncertain.")

    rows = []

    for test in tests:
        for length in LENGTHS:
            if len(test["sequence"]) < length:
                raise ValueError("Test sequence is too short.")

            start = (len(test["sequence"]) - length) // 2
            query = test["sequence"][start:start + length]

            for condition in ["present", "missing"]:
                pool = references

                if condition == "missing":
                    pool = [
                        reference for reference in references
                        if reference["species"] != test["species"]
                    ]

                result = identify(query, pool, aligner)

                if result["status"] == "uncertain":
                    outcome = "uncertain"
                elif result["predicted_species"] == test["species"]:
                    outcome = "correct"
                else:
                    outcome = "incorrect"

                rows.append({
                    "test_accession": test["accession"],
                    "true_species": test["species"],
                    "length": length,
                    "condition": condition,
                    **result,
                    "outcome": outcome
                })

    output = ROOT / "results"
    output.mkdir(exist_ok=True)

    with (output / "matches.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Saved {len(rows)} trials to results/matches.csv")


if __name__ == "__main__":
    main()