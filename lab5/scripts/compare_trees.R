library(ape)
library(TreeDist)
library(ggplot2)

ml <- read.tree("trees/ml.nwk")
nj <- read.tree("trees/nj_tree.nwk")
mp <- read.tree("trees/mp.nwk")
timetree <- read.tree("trees/timetree.nwk")

trees <- list(ml, nj, mp, timetree)

print(TreeDistance(trees, trees))
print(SharedPhylogeneticInfo(trees, trees))

png("trees/ml_timetree.png", width = 1400, height = 1400)
VisualizeMatching(RobinsonFouldsMatching, ml, timetree)
dev.off()

png("trees/nj_timetree.png", width = 1400, height = 1400)
VisualizeMatching(RobinsonFouldsMatching, nj, timetree)
dev.off()

png("trees/mp_timetree.png", width = 1400, height = 1400)
VisualizeMatching(RobinsonFouldsMatching, mp, timetree)
dev.off()
