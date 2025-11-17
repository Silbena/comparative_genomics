library(ape)
library(TreeDist)
library(ggplot2)

phylogeny <- read.tree("phylogeny.nwk")
consensus <- read.tree("consensus.nwk")

print(RobinsonFoulds(phylogeny, consensus))

png("consensus.png", width = 400, height = 400)
plot(consensus)
dev.off()

png("rf.png", width = 600, height = 300)
VisualizeMatching(RobinsonFouldsMatching, phylogeny, consensus)
dev.off()
