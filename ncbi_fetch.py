import argparse

from Bio import Entrez, SeqIO


def fetch_sequences(email: str, ids: list[str], out_file: str):
    Entrez.email = email
    with Entrez.efetch(db="nucleotide", id=ids, rettype="fasta", retmode="text") as handle:
        records = list(SeqIO.parse(handle, "fasta"))

    with open(out_file, "w", encoding="utf-8") as f:
        SeqIO.write(records, f, "fasta")

    print(f"Fetched {len(records)} sequences -> {out_file}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Fetch gene sequences from NCBI")
    parser.add_argument("--email", required=True, help="Email for NCBI Entrez")
    parser.add_argument("--ids", required=True, help="Comma-separated accession IDs")
    parser.add_argument("--out", default="genes.fasta", help="Output FASTA file")
    args = parser.parse_args()

    fetch_sequences(args.email, [x.strip() for x in args.ids.split(",") if x.strip()], args.out)
