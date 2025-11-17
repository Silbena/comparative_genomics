import os
from urllib import request
import gzip
import plotly.express as px

def unzip_fasta(filename: str):

    base, ext = os.path.splitext(filename)

    if ext == '.gz':
        try:
            with gzip.open(filename, 'rb') as zipped:
                with open(base, 'wb') as unzipped:
                    unzipped.write(zipped.read())
            
            os.remove(filename)

            print('Unzipped:', filename)

        except:
            print('Couldn\'t unzipp', filename)

    return base


def download_file(url: str) -> str:
    filename = os.path.basename(url)

    try: 
        request.urlretrieve(url, filename)
        print('Downloaded:', filename)

    except:
        print('Couldn\'t download:', filename)

    filename = unzip_fasta(filename)

    return filename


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


def gc_content(g: int, c: int, window_size: int) -> float:
    return (g + c) / window_size


def gc_skew(g: int, c: int) -> float:

    if g + c != 0:
        return (g - c) / (g + c)
    else:
        return 0


def gc_stats(sequence: str, window_size: int, step: int) -> tuple[int, int]:
    
    sequence = sequence.lower()
    contents = []
    skews = []

    for window_start in range(0, len(sequence) + 1 - window_size, step):
        window = sequence[window_start : window_start + window_size]

        g = window.count('g')
        c = window.count('c')  

        contents.append(gc_content(g, c, window_size))
        skews.append(gc_skew(g, c))

    return contents, skews


def gc_content_plot(contents: list, step: int, species: str):
    fig = px.line(x = range(0, step*(len(contents)), step),
                  y = contents,
                  title = 'GC content in' + species,
                  labels = {
                      'x' : 'Sequence position [bp]',
                      'y' : 'GC content'
                  })
    fig.update_layout(font = dict(size = 18),
                      showlegend = False)
    fig.write_html('gc_content_plot.html')  


def gc_skew_plot(skews: list, step: int, species: str):
    fig = px.line(x = range(0, step*(len(skews)), step),
                  y = skews,
                  title = 'GC skew in' + species,
                  labels = {
                      'x' : 'Sequence position [bp]',
                      'y' : 'GC skew'    
                  })
    fig.update_layout(font = dict(size = 18),
                      showlegend = False)
    fig.write_html('gc_skew_plot.html')


def main():

    file = download_file('https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz')
    _, sequences = parse_fasta(file)
    sequence = sequences[0]
    species = 'E.coli K12 strain MG1655'

    window_size = 10000
    step = 50

    contents, skews = gc_stats(sequence, window_size, step)

    gc_content_plot(contents, step, species)
    gc_skew_plot(skews, step, species)


if __name__ == '__main__':
    main()
