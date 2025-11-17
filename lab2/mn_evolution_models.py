import math
import plotly.express as px
import numpy as np

def pJC(a_seq: str, b_seq: str, time: float) -> float:

    assert len(a_seq) == len(b_seq)

    probability = 1
    alpha = 1

    for i in range(len(a_seq)):
        if a_seq[i] == '-' or b_seq[i] == '-':
            continue

        elif a_seq[i] == b_seq[i]:
            probability *= 1/4 + 3/4 * math.exp(-4 * alpha * time)
        else:
            probability *= 1/4 - 1/4 * math.exp(-4 * alpha * time)

    return probability


def draw_transformation(a_seq: str, b_seq: str, start: float, end: float):
    probabilities = []
    times = np.linspace(start, end, 1000)

    for t in times:
        prob = pJC(a_seq, b_seq, t)
        probabilities.append(prob)

    fig = px.line(x = times,
                  y = probabilities,
                  title = 'Probability of X to Y sequence transformation',
                  labels = {'x':'Time',
                            'y':'Probability'})
    
    fig.update_yaxes(tickformat='.1e')
    fig.update_layout(font = dict(size = 18),
                      showlegend = False)
    
    fig.show()


def optT(a_seq: str, b_seq: str) -> float:

    assert len(a_seq) == len(b_seq)

    alpha = 1
    same = 0
    different = 0

    for i in range(len(a_seq)):
        if a_seq[i] == '-' or b_seq[i] == '-':
            continue

        elif a_seq[i] == b_seq[i]:
            same += 1
        else:
            different += 1

    all = same + different 

    if all == 0:
        raise ValueError('Provideded sequences contain no substitutions. Can not assess optimal transformation time with Jukes-Cantor 69 model.')

    elif 3 * same - different < 0:
        raise ValueError('More than 75% of nucleotides in given sequences differ. Can not assess optimal transformation time with Jukes-Cantor 69 model.')
    else:
        optimal_time =  - math.log((3 * same - different) / (3 * (all))) / (4 * alpha)

    return optimal_time


def parse_fasta(filepath: str) -> tuple[list, list]:
    headers = []
    sequences = []
    sequence_buffer = ''

    with open(filepath, 'r') as f:
        for line in f:

            if line.startswith('>'):
                headers.append(line.strip())
                if sequence_buffer:
                    sequences.append(sequence_buffer)
                    sequence_buffer = ''

            else:
                sequence_buffer += line.strip()

        if sequence_buffer:
            sequences.append(sequence_buffer)

    return headers, sequences

def print_matrix(matrix: list):
    for row in matrix:
        row = [f'{element:.2f}'  if element != 0 else f'0' for element in row]
        print('\t'.join(row))

    print('\n')


def simmatrix(filepath: str) -> list:
    _, sequences = parse_fasta(filepath)
    matrix = []

    for a_seq in sequences:
        row = []

        for b_seq in sequences:
            try:
                time = round(optT(a_seq, b_seq), 2)
            except:
                time = float('inf')

            row.append(time)

        matrix.append(row) 

    return matrix


def main():
    a = 'ACT-AA'
    b = 'AGGG-A'
    time = 10

    print(f'Probability of sequence transformation: {pJC(a, b, time)}\n')

    x = 'ACCATAACGA-TGCATCGGA-GACACAAACACGGGGAAACGAGA'
    y = 'ACCAT--CGC-TCCTTAGGAG---ACAATCTCTGGGAACAGGA-'

    draw_transformation(x, y, 0, 1)
    print(f'Optimal time for X to Y sequence transformation: {optT(x, y)}\n')

    file = 'example.fasta'
    matrix = simmatrix(file)

    if matrix:

        print(f'Optimal times for transformations of sequences from {file}:')
        print_matrix(matrix)
        

if __name__ == '__main__':
    main()
