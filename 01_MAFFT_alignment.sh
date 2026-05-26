mafft --auto --adjustdirection /Users/stengerpierre-louis/Desktop/GENOSCREEN-Projet13413-21052026/04_All_sequences_aligned/all_COI_oryctes.fasta > /Users/stengerpierre-louis/Desktop/GENOSCREEN-Projet13413-21052026/04_All_sequences_aligned/all_COI_aligned.fasta


# pour enlever les colonnes avec trop de gaps 
trimal -in /Users/stengerpierre-louis/Desktop/GENOSCREEN-Projet13413-21052026/04_All_sequences_aligned/all_COI_aligned.fasta \
       -out /Users/stengerpierre-louis/Desktop/GENOSCREEN-Projet13413-21052026/04_All_sequences_aligned/all_COI_aligned_trimmed.fasta \
       -gt 0.8 \
       -fasta