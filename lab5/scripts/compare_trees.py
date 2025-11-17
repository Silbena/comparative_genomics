from Bio import Phylo


def compare_batch(trees: list) -> list:

    rf_distances = [str(tree) for tree in trees]

    for tree1 in trees:
        tree_dists = []
        
        for tree2 in trees:
            dist = Phylo.PhyloXML.RobinsonFoulds().get_distance(tree1, tree2)
            tree_dists.append(dist)
        
        rf_distances.append(tree_dists)
    
    return rf_distances


def print_matrix(matrix: list):

    for row in matrix:
        print(row, '\n')


def main():
    ml = Phylo.read('trees/ml.nwk', 'newick')
    nj = Phylo.read('trees/nj_tree.nwk', 'newick')
    mp = Phylo.read('trees/mp.nwk', 'newick')
    timetree = Phylo.read('trees/timetree.nwk', 'newick')

    trees = [ml, nj, mp, timetree] 

    rf_distances = compare_batch(trees)    
    print_matrix(rf_distances)       

if __name__ == '__main__':
    main()
