def parse_header(header: str) -> str:
    species = header.split('=')[1].rstrip(' OX')
    species = species.replace(' ', '_')

    return species


def parse_pdb_fasta(filepath: str, nr_sequences: int) -> dict:
    assert nr_sequences > 0

    seq_dict = {}
    header = ''
    seq_buff = ''

    with open(filepath, 'r') as f:

        for line in f:
            if line.startswith('>'):
                if seq_buff:
                    seq_dict[header] = seq_buff
                    seq_buff = ''

                header = parse_header(line)

            else:
                seq_buff += line.strip()

            if len(seq_dict) >= nr_sequences:
                break

    return seq_dict


def dict_to_fasta(seq_dict: dict, file: str):

    with open(file, 'w') as f:
        for key in seq_dict.keys():
            f.write(f'>{key}\n{seq_dict[key]}\n')


def dict_to_names_txt(seq_dict: dict, file: str):

    with open(file, 'w') as f:
        for key in seq_dict.keys():
            f.write(f'{key}\n')


def main():
    seq_dict = parse_pdb_fasta('sequences/uniprotkb_protein_name_hemoglobin_subun_2024_11_06.fasta', 101)
    dict_to_fasta(seq_dict, 'sequences/101_alpha_hem.fasta')
    dict_to_names_txt(seq_dict, 'sequences/101_species_names.txt')


if __name__ == '__main__':
    main()
    