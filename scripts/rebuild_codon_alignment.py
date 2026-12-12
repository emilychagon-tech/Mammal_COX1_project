import sys

from Bio import SeqIO

output_format = sys.argv[1]
proteins = SeqIO.parse("results/alignment/COX1_aligned.faa", "fasta")
coding = SeqIO.to_dict(SeqIO.parse("data/COX1_cds.fasta", "fasta"))

rows = {}
for protein in proteins:
    sequence = str(coding[protein.id].seq).upper()
    codons = iter(sequence[i:i + 3] for i in range(0, len(sequence), 3))
    rows[protein.id] = ["---" if residue == "-" else next(codons) for residue in protein.seq]

positions = []
for i, column in enumerate(zip(*rows.values())):
    if "---" not in column and "TGA" not in column:
        positions.append(i)

if output_format == "paml":
    print(f"  {len(rows)}   {3 * len(positions)}")
for taxon, row in rows.items():
    print(f">{taxon}" if output_format == "fasta" else taxon)
    sequence = "".join(row[i] for i in positions)
    for i in range(0, len(sequence), 60):
        print(sequence[i:i + 60])