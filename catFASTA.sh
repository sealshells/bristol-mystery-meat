#!/bin/bash


output="all_sequences.fasta"


rm -f "$output"


for file in sequences_by_outlet/outlet_*/*.fasta

do

  header=$(grep '^>' "$file") 

  org_name=$(echo "$header" | sed 's/.*organism=//' | sed 's/\].*$//')

  sequence=$(grep -v '^>' "$file" | tr -d '\n')

  echo "$org_name: ${#sequence} amino acids"

  echo "$header" >> "$output"

	echo "$sequence" >> "$output"

 done



echo "All sequences combined into $output"  

