library(ape)
library(phangorn)
library(Biostrings)
library(DECIPHER)
library(TreeDist)

files <- list.files(path = "sequences", pattern = "*.fasta", full.names = TRUE)
first <- DNAStringSet()

for (file in files) {
  seqs <- readDNAStringSet(file, nrec = 1)
  names(seqs) <- gsub("\\.fasta$", "", basename(file))
  names(seqs) <- gsub(" ", "_", names(seqs))
  first <- c(first, seqs)
}

# Alignment
aligned_seqs <- AlignSeqs(first)

# Calculate distances
phy_dat <- as.phyDat(aligned_seqs, type = "DNA")
dist_matrix <- dist.ml(phy_dat)

# ML Tree
nj_tree <- nj(dist_matrix)
nj_tree$tip.label <- names(phy_dat)
ml_tree <- pml(nj_tree, data = phy_dat)
ml_tree_fit <- optim.pml(ml_tree, model = "GTR", optNni = TRUE)
ml_fitted_tree <- ml_tree_fit$tree
plot(ml_fitted_tree, main = "ML 16S rRNA Tree")

# Loading timetree
timetree <- ape::read.tree("timetree.nwk")
plot(timetree, main = "Timetree")

# Shared phylogenetic info
shared <- SharedPhylogeneticInfo(ml_fitted_tree, timetree)
print(shared)
VisualizeMatching(ClusteringInfoDistance, ml_fitted_tree, timetree)
VisualizeMatching(RobinsonFouldsMatching, ml_fitted_tree, timetree)
