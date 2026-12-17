from pathlib import Path
from Bio import Phylo
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parents[1]

ORTHOLOGY_DIR = PROJECT_DIR / "results/orthology"
OUTPUT_DIR = PROJECT_DIR / "results/phylogeny"
FIGURE_DIR = PROJECT_DIR / "results/figures"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
FIGURE_DIR.mkdir(parents=True, exist_ok=True)

# Find the rooted species tree first.
tree_files = list(
    ORTHOLOGY_DIR.rglob("SpeciesTree_rooted.txt")
)

# Fall back to the unrooted tree if necessary.
if not tree_files:
    tree_files = list(
        ORTHOLOGY_DIR.rglob("SpeciesTree_unrooted.txt")
    )

if not tree_files:
    raise FileNotFoundError(
        "No OrthoFinder species tree was found."
    )

tree_file = tree_files[-1]

tree = Phylo.read(str(tree_file), "newick")

print("Tree file:", tree_file)
print("Number of species:", len(tree.get_terminals()))

print("\nSpecies in the tree:")

for terminal in tree.get_terminals():
    print(terminal.name)

# Save a copy in the project's phylogeny folder.
Phylo.write(
    tree,
    OUTPUT_DIR / "species_tree.nwk",
    "newick"
)

# Visualize.
plt.figure(figsize=(12, 8))

Phylo.draw(
    tree,
    do_show=False
)

plt.title("Phylogenetic Relationships of the Ten Bacterial Species")

plt.savefig(
    FIGURE_DIR / "species_phylogenetic_tree.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\nPhylogenetic tree saved.")