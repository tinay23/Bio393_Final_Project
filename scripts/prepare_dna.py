from pathlib import Path
from io import StringIO
import csv
import time

from Bio import Entrez, SeqIO
from Bio.Align import PairwiseAligner

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

Entrez.email = "vasquezy3@southernct.edu"

SPECIES = {
    "Thunnus albacares": [
        "PX362982.1", "PX362988.1", "PX362989.1",
        "PX362995.1", "PX362997.1",
        "PX362961.1", "PX362998.1", "PX363002.1"
    ],
    "Thunnus obesus": [
        "GU451783.1", "GU451787.1", "HQ611138.1",
        "JN644304.1", "KU168631.1",
        "KY372226.1", "LN908916.1", "MN893173.1"
    ],
    "Thunnus alalunga": [
        "EU752221.1", "EU752222.1", "EU752223.1",
        "FJ605767.1", "FJ605798.1",
        "FJ605808.1", "GQ414571.1", "JN007753.1"
    ],
    "Thunnus thynnus": [
        "KT003909.1", "KT003910.1", "KT003913.1",
        "KT003921.1", "KT074144.1",
        "KU168658.1", "MW714736.1", "MW714740.1"
    ],
    "Katsuwonus pelamis": [
        "HM389552.1", "HM389553.1", "HM389654.1",
        "HM389656.1", "HM389659.1",
        "HM389663.1", "HM389665.1", "HM389723.1"
    ]
}


def download_records():
    records = {}

    for species, accessions in SPECIES.items():
        path = DATA / (species.replace(" ", "_") + "_selected.gb")

        if path.exists():
            text = path.read_text()
        else:
            if Entrez.email == "YOUR_EMAIL_HERE":
                raise ValueError("Replace YOUR_EMAIL_HERE with your email.")

            print("Downloading:", species)

            with Entrez.efetch(
                db="nuccore",
                id=",".join(accessions),
                rettype="gb",
                retmode="text"
            ) as handle:
                text = handle.read()

            downloaded = list(SeqIO.parse(StringIO(text), "genbank"))

            if {r.id for r in downloaded} != set(accessions):
                raise ValueError("Incomplete download for " + species)

            path.write_text(text)
            time.sleep(0.4)

        for record in SeqIO.parse(StringIO(text), "genbank"):
            records[record.id] = record

    return records


def normalize_sequence(record, anchor, aligner):
    forward = str(record.seq).upper()
    reverse = str(record.seq.reverse_complement()).upper()

    if not forward or set(forward) - set("ACGT"):
        raise ValueError("Invalid DNA: " + record.id)

    sequence = forward

    if aligner.score(anchor, reverse) > aligner.score(anchor, forward):
        sequence = reverse

    alignment = aligner.align(anchor, sequence)[0]

    # Map sequence bases onto positions in the anchor.
    mapped = {}

    for anchor_block, sequence_block in zip(
        alignment.aligned[0], alignment.aligned[1]
    ):
        anchor_start, anchor_end = anchor_block
        sequence_start, sequence_end = sequence_block

        for offset in range(int(anchor_end - anchor_start)):
            position = int(anchor_start) + offset
            mapped[position] = sequence[int(sequence_start) + offset]

    start = (len(anchor) - 500) // 2

    if any(position not in mapped for position in range(start, start + 500)):
        raise ValueError("Incomplete common region: " + record.id)

    # Reject insertions within the retained region.
    for i in range(alignment.coordinates.shape[1] - 1):
        a1, a2 = alignment.coordinates[0, i:i + 2]
        s1, s2 = alignment.coordinates[1, i:i + 2]

        if a1 == a2 and s2 > s1 and start < a1 < start + 500:
            raise ValueError("Insertion in common region: " + record.id)

    return "".join(mapped[position] for position in range(start, start + 500))


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "figures").mkdir(exist_ok=True)

    records = download_records()
    anchor = str(records["EU752221.1"].seq).upper()

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    aligner.end_gap_score = 0

    rows = []

    for species, accessions in SPECIES.items():
        for index, accession in enumerate(accessions):
            record = records[accession]

            if record.annotations.get("organism") != species:
                raise ValueError("Species label mismatch: " + accession)

            sequence = normalize_sequence(record, anchor, aligner)

            rows.append({
                "accession": accession,
                "species": species,
                "split": "reference" if index < 5 else "test",
                "sequence": sequence,
                "source_url": "https://www.ncbi.nlm.nih.gov/nuccore/" + accession
            })

    reference_sequences = {
        row["sequence"] for row in rows if row["split"] == "reference"
    }

    test_sequences = {
        row["sequence"] for row in rows if row["split"] == "test"
    }

    if reference_sequences & test_sequences:
        raise ValueError("Identical sequences overlap between reference and test.")

    for split in ["reference", "test"]:
        with (DATA / (split + ".fasta")).open("w") as handle:
            for row in rows:
                if row["split"] == split:
                    handle.write(
                        f'>{row["accession"]}|{row["species"]}\n'
                        f'{row["sequence"]}\n'
                    )

    with (DATA / "metadata.csv").open("w", newline="") as handle:
        fields = ["accession", "species", "split", "source_url"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()

        for row in rows:
            writer.writerow({field: row[field] for field in fields})

    print("Prepared 25 reference sequences and 15 test sequences.")

if __name__ == "__main__":
    main()