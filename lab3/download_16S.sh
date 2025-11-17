#!/bin/bash

names="species_names.txt"

mkdir -p sequences

mapfile -t species_list < "$names"

for species in "${species_list[@]}"; do
    file="sequences/${species// /_}.fasta"
    
    esearch -db nucleotide -query "$species [Organism] AND 16S [Title] NOT partial [Title] NOT similar [Title]"| \
    efetch -format fasta > "$file"
    
    if [ -s "$file" ]; then
        echo "Downloaded 16S rRNA for $species"
    else
        echo "No 16S rRNA for $species."
        rm -f "$file"
    fi
done

