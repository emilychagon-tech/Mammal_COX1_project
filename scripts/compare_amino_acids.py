import csv
import sys

from Bio import SeqIO

with open("data/metadata.csv", newline="") as file:
    groups = {row["Species"]: row["Group"] for row in csv.DictReader(file)}

alignment = SeqIO.to_dict(SeqIO.parse("results/alignment/COX1_aligned.faa", "fasta"))
terrestrial = [str(alignment[taxon].seq) for taxon in groups if groups[taxon] == "Terrestrial"]
diving = [str(alignment[taxon].seq) for taxon in groups if groups[taxon] == "Diving"]

writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(["Position", "Terrestrial", "Diving"])

terrestrial_columns = zip(*terrestrial)
diving_columns = zip(*diving)
for position, (land, marine) in enumerate(zip(terrestrial_columns, diving_columns), 1):
    if len(set(land)) == len(set(marine)) == 1:
        if land[0] != marine[0] and land[0] not in "-X?" and marine[0] not in "-X?":
            writer.writerow([position, land[0], marine[0]])