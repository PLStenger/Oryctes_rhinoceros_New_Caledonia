#!/usr/bin/env python3
from Bio import SeqIO

# === PARAMÈTRES À ADAPTER ===
input_fasta = "/Users/stengerpierre-louis/Desktop/GENOSCREEN-Projet13413-21052026/04_All_sequences_aligned/all_COI_aligned_trimmed.fasta"
output_nexus = "/Users/stengerpierre-louis/Desktop/GENOSCREEN-Projet13413-21052026/05_Pop_art/oryctes_popart.nex"

# === DÉFINIR LES GROUPES (localité pour chaque séquence) ===
# Format : "partie du nom" -> "Localite"
groups = {
    "NC-OR-001": "Lifou",
    "NC-OR-002": "Lifou",
    "NC-OR-003": "Lifou",
    "NC-OR-004": "Grande_Terre",
    "NC-OR-005": "Lifou",
    "NC-OR-006": "Lifou",
    "NC-OR-007": "Lifou",
    "NC-OR-008": "Lifou",
    # Marshall sequences - groupes biogéographiques
    "KY313828": "Malaysia",
    "KY313829": "PNG",
    "KY313830": "PNG",
    "KY313831": "PNG",
    "KY313832": "PNG",
    "KY313833": "Malaysia",
    "KY313834": "India",
    "KY313835": "Malaysia",
    "KY313836": "Samoa",
    "KY313837": "India",
    "KY313838": "Indonesia",
    "KY313839": "Palau",
    "KY313840": "Palau",
    "KY313841": "Indonesia",
    "KY313842": "Palau",
    "KY313843": "PNG",
    "KY313844": "Solomon_Islands",
    "KY313845": "Philippines",
    "KY313846": "Guam",
    "KY313847": "Hawaii",
    "KY313848": "PNG",
    "KY313849": "Diego_Garcia",
    "KY313850": "Fiji",
    "KY313851": "Fiji",
    "KY313852": "Am_Samoa",
    "KY313853": "Fiji",
    "KY313854": "Samoa",
    "KY313855": "India",
    "KY313856": "Malaysia",
    "KY313857": "Malaysia",
    "KY313858": "Palau",
    "KM445796": "Outgroup",
}

# Toutes les localités uniques (ordonnées)
all_localites = sorted(set(groups.values()))

# Lire les séquences
records = list(SeqIO.parse(input_fasta, "fasta"))

# Nettoyer les noms (retirer le préfixe _R_ si présent)
for rec in records:
    rec.id = rec.id.replace("_R_", "").replace("Oryctes_rhinoceros_", "").replace("Oryctes_nasicornis_", "Outgroup_")

# Associer chaque séquence à sa localité
def get_localite(seq_id):
    for key, loc in groups.items():
        if key in seq_id:
            return loc
    return "Unknown"

# Écrire le fichier NEXUS
with open(output_nexus, "w") as f:
    # En-tête
    f.write("#NEXUS\n\n")
    
    # Bloc DATA
    ntax = len(records)
    nchar = len(records[0].seq)
    f.write("Begin DATA;\n")
    f.write(f"Dimensions ntax={ntax} nchar={nchar};\n")
    f.write("Format datatype=DNA missing=N gap=-;\n")
    f.write("Matrix\n")
    for rec in records:
        f.write(f"{rec.id:<55} {str(rec.seq)}\n")
    f.write(";\nEnd;\n\n")
    
    # Bloc TRAITS (effectifs par localité)
    ntraits = len(all_localites)
    f.write("Begin Traits;\n")
    f.write(f"Dimensions NTraits={ntraits};\n")
    f.write("format labels=yes missing=? separator=Comma;\n")
    f.write(f"TraitLabels {' '.join(all_localites)};\n")
    f.write("Matrix\n")
    for rec in records:
        loc = get_localite(rec.id)
        # 1 pour la localité de la séquence, 0 pour les autres
        traits = [str(1 if l == loc else 0) for l in all_localites]
        f.write(f"{rec.id:<55} {','.join(traits)}\n")
    f.write(";\nEnd;\n")

print(f"✅ Fichier PopART créé : {output_nexus}")
print(f"   {ntax} séquences, {nchar} sites, {ntraits} localités")
print(f"   Localités : {', '.join(all_localites)}")
