import csv

from Bio import Phylo

tree = Phylo.read("results/iqtree/COX1_rooted.nwk", "newick")
with open("data/metadata.csv", newline="") as file:
    diving = {row["Species"] for row in csv.DictReader(file) if row["Group"] == "Diving"}


def make_newick(clade, labeled):
    if clade.is_terminal():
        text = clade.name
    else:
        children = [make_newick(child, labeled) for child in clade.clades]
        text = "(" + ",".join(children) + ")"

    if labeled and clade is not tree.root:
        descendants = {tip.name for tip in clade.get_terminals()}
        if descendants <= diving:
            text += " #1"
    return text


for filename, labeled in [("species_tree.nwk", False), ("labeled_tree.nwk", True)]:
    with open("data/" + filename, "w") as file:
        file.write(f"{len(tree.get_terminals())} 1\n")
        file.write(make_newick(tree.root, labeled) + ";\n")