from Bio import Phylo

tree = Phylo.read("results/iqtree/COX1.treefile", "newick")
tree.root_with_outgroup("Camelus_dromedarius")
Phylo.write(
    tree,
    "results/iqtree/COX1_rooted.nwk",
    "newick",
    format_branch_length="%1.8g",
    format_confidence="%1.8g",
)