import numpy as np
import plotly.express as px
import random
import math

def euclidean(freqs: dict) -> dict:
    stationary = np.full(4, 0.25)
    nr_nts = len(freqs['A'])
    distances = []

    for i in range(nr_nts):
        timepoint = np.array([value[i] for value in freqs.values()])
        dist = np.sqrt(np.sum((timepoint - stationary) ** 2))
        distances.append(dist)

    return distances

def simulate_jc69(sequence: str, steps: int) -> dict:
    
    alpha = 1
    const = 5
    time = const / steps
    same_prob = 1/4 + 3/4 * math.exp(-4 * alpha * time)
    
    sequence = list(sequence.upper())
    nr_nts = len(sequence)

    diff_nts = {'A': ['C', 'T', 'G'],
                'C': ['A', 'T', 'G'],
                'T': ['A', 'C', 'G'],
                'G': ['A', 'C', 'T']}

    freqs = {'A': [], 'T': [], 'C': [], 'G':[]}

    for _ in range(steps):
        new_sequence = []
        count = {'A': 0, 'T': 0, 'C': 0, 'G': 0}

        for nt in sequence:
            if random.random() > same_prob:
                nt = random.choice(diff_nts[nt])

            new_sequence.append(nt)
            count[nt]+= 1

        sequence = new_sequence
        
        for nt in count.keys():
            freqs[nt].append(count[nt]/nr_nts)

    return freqs, time


def plot_distances(distances: np.array, time: float):
    plateau = 1 / time

    fig = px.line(distances,
                  title = f'Distance to stationary distribution in JC69 simulation (time = {time})',
                  labels = {'index' : 'Step',
                            'value' : 'Euclidean distance'})
    
    fig.update_layout(showlegend = False,
                      font = dict(size = 16),
                      shapes=[
                          dict(type='line',
                               x0=plateau, x1=plateau,
                               y0=0, y1=1,
                               line=dict(color="red", width=1, dash="dash"))
                               ])
    
    fig.write_html(f'jc69_{time}_time.html')


def main():
    random.seed(42)
    sequence = 1000 * 'a'
    steps = 100

    freqs, time = simulate_jc69(sequence, steps)
    distances = euclidean(freqs)
    plot_distances(distances, time)


if __name__ == '__main__':
    main()
