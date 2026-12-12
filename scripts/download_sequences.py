from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
import os
import time
import csv

Entrez.email = os.environ["NCBI_EMAIL"]

species = {
    "Physeter_macrocephalus": "Diving",
    "Orcinus_orca": "Diving",
    "Tursiops_truncatus": "Diving",
    "Balaenoptera_musculus": "Diving",
    "Megaptera_novaeangliae": "Diving",
    "Mirounga_leonina": "Diving",
    "Leptonychotes_weddellii": "Diving",
    "Phoca_vitulina": "Diving",
    "Zalophus_californianus": "Diving",
    "Odobenus_rosmarus": "Diving",
    "Bos_taurus": "Terrestrial",
    "Ovis_aries": "Terrestrial",
    "Capra_hircus": "Terrestrial",
    "Sus_scrofa": "Terrestrial",
    "Camelus_dromedarius": "Terrestrial",
    "Canis_lupus": "Terrestrial",
    "Ursus_arctos": "Terrestrial",
    "Ailuropoda_melanoleuca": "Terrestrial",
    "Felis_catus": "Terrestrial",
    "Mustela_putorius": "Terrestrial"
}

cds_records = []
protein_records = []
metadata = []

for name, group in species.items():

    organism = name.replace("_", " ")
    print("Downloading:", organism)

    query = (
        f'"{organism}"[Organism] AND '
        'mitochondrion[Title] AND '
        'complete genome[Title] AND '
        'refseq[Filter]'
    )

    with Entrez.esearch(
        db="nuccore", term=query, retmax=5
    ) as handle:
        ids = Entrez.read(handle)["IdList"]

    time.sleep(0.5)

    if not ids:
        print("NOT FOUND:", name)
        continue

    with Entrez.efetch(
        db="nuccore",
        id=ids[0],
        rettype="gb",
        retmode="text"
    ) as handle:
        record = SeqIO.read(handle, "genbank")

    time.sleep(0.5)

    for feature in record.features:

        if feature.type != "CDS":
            continue

        gene = feature.qualifiers.get(
            "gene", [""]
        )[0].upper()

        product = feature.qualifiers.get(
            "product", [""]
        )[0].lower()

        if gene in ["COX1", "COI", "MT-CO1", "CO1"] or (
            "cytochrome c oxidase subunit i" == product
        ) or product == "cytochrome c oxidase subunit 1":

            sequence = feature.extract(record.seq)

            start = int(feature.qualifiers.get(
                "codon_start", ["1"]
            )[0]) - 1

            sequence = sequence[start:]
            sequence = sequence[:len(sequence)//3*3]

            protein = sequence.translate(table=2)

            if protein.endswith("*"):
                protein = protein[:-1]
                sequence = sequence[:-3]

            if "*" in protein or "X" in protein:
                print("INVALID SEQUENCE:", name)
                break

            cds_records.append(
                SeqRecord(sequence, id=name, description="")
            )

            protein_records.append(
                SeqRecord(protein, id=name, description="")
            )

            metadata.append([
                name, group, record.id, len(sequence)
            ])

            print("SUCCESS:", name, record.id)
            break
    else:
        print("COX1 NOT FOUND:", name)

SeqIO.write(
    cds_records, "data/COX1_cds.fasta", "fasta"
)

SeqIO.write(
    protein_records, "data/COX1_protein.fasta", "fasta"
)

with open("data/metadata.csv", "w") as file:
    writer = csv.writer(file)
    writer.writerow([
        "Species", "Group", "Accession", "CDS_length"
    ])
    writer.writerows(metadata)

print("Total sequences downloaded:", len(cds_records))
