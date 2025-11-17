from os import path
from Bio import Phylo

def create_mapping(names_file: str, old_sep: str, new_sep) -> dict:
    assert path.splitext(names_file)[1] == '.txt'

    mapping = {}

    with open(names_file, 'r') as f:

        for line in f:
            if 'replaced' in line:
                original, substitutive = line.split(' (replaced with ')
                original = original.replace(old_sep, new_sep)
                substitutive = substitutive.strip(')\n').replace(old_sep, new_sep)

                mapping[substitutive] = original

    return mapping


def replace_names(tree_file: str, mapping: str):
    assert path.splitext(tree_file)[1] == '.nwk'

    tree = Phylo.read(tree_file, 'newick')
    counter = 0

    for clade in tree.find_clades():
        if clade.name in mapping:
            clade.name = mapping[clade.name]
            counter += 1

    print(f'{counter} species names in {tree_file} were replaced.')


def main():
    names_mapping = create_mapping('name_replacements.txt', ' ', '_')
    replace_names('trees/timetree.nwk', names_mapping)
    

if __name__ == '__main__':
    main()
