import os
import shutil
import subprocess
import dendropy


def parse_fasta(filepath: str, nr_sequences: int) -> dict:
    assert nr_sequences > 0

    seq_dict = {}
    header = ''
    seq_buff = ''

    with open(filepath, 'r') as f:

        for line in f:
            line = line.strip()

            if line.startswith('>'):
                if seq_buff:
                    seq_dict[header] = seq_buff
                    seq_buff = ''

                header = line[:5]

            else:
                seq_buff += line

            if len(seq_dict) >= nr_sequences:
                break

        if header and seq_buff:
            seq_dict[header] = seq_buff
            seq_buff = ''

    return seq_dict


def dict_to_fasta(seq_dict: dict, file: str):

    with open(file, 'w') as f:
        for key in seq_dict.keys():
            f.write(f'{key}\n{seq_dict[key]}\n')


def parse_names(in_folder: str, nr_sequnces: int) -> str:

    out_folder = 'parsed_' + in_folder

    if os.path.exists(out_folder) and os.path.isdir(out_folder):
        shutil.rmtree(out_folder)

    os.makedirs(out_folder)

    for in_file in os.listdir(in_folder):
        in_path = os.path.join(in_folder, in_file)

        out_file = 'parsed_' + in_file
        out_path = os.path.join(out_folder, out_file)

        seq_dict = parse_fasta(in_path, nr_sequnces)
        dict_to_fasta(seq_dict, out_path)

    return out_folder

        
def align(in_folder: str):

    out_folder = 'alignments'

    os.makedirs(out_folder)

    for in_file in os.listdir(in_folder):
        in_path = os.path.join(in_folder, in_file)

        out_file = 'aligned_' + in_file
        out_path = os.path.join(out_folder, out_file)

        align = ['mafft', in_path]

        with open(out_path, 'w') as alignment:
            subprocess.run(align, stdout = alignment)

    return out_folder


def construct_ml_trees(ali_folder: str) -> str:
    tree_folder = 'ml_trees'

    os.makedirs(tree_folder)

    for ali_file in os.listdir(ali_folder):
        ali_path = os.path.join('..', ali_folder, ali_file)

        tree_file = os.path.splitext(ali_file.removeprefix('aligned_parsed_'))[0]
        tree_path = os.path.join(tree_folder, tree_file)

        make_tree = ['raxmlHPC', '-s', ali_path, '-n', tree_file, '-m', 'PROTGAMMABLOSUM62X', '-p', '132']

        subprocess.run(make_tree, cwd = tree_folder)

    return tree_folder


def construct_consensus_tree(folder: str) -> str:

    trees = dendropy.TreeList()

    for file in os.listdir(folder):

        if file.startswith('RAxML_result'):
            file_path = os.path.join(folder, file)
            trees.read(path = file_path, schema = 'newick')

    consensus_tree = trees.consensus(min_freq = 0.3)
    consensus_tree.write(path = 'consensus.nwk', schema = 'newick')
        

def main():
    # parsed_names_folder = parse_names('genolevures_uniquefamilies', 9)
    # ali_folder = align(parsed_names_folder)
    # ali_folder = 'alignments'
    # tree_folder = construct_ml_trees(ali_folder)
    tree_folder = 'ml_trees'
    construct_consensus_tree(tree_folder)

if __name__ == '__main__':
    main()
