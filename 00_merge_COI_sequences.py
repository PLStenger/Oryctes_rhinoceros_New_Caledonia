#!/usr/bin/env python3
"""
merge_COI_sequences.py
======================
Assemblage des séquences COI brin-forward (HCO) et brin-reverse (LCO)
issues du séquençage Sanger (Genoscreen) pour Oryctes rhinoceros.

Usage:
    python3 merge_COI_sequences.py --input_dir /chemin/vers/dossier_sequences \
                                   --output    mes_sequences_COI.fasta

Dépendances: biopython >= 1.79
    pip install biopython

Structure attendue (nommage Genoscreen) :
    1-HCO_A06_048.seq  (ou .ab1)
    1-LCO_A12_096.seq  (ou .ab1)
    2-HCO_B06_046.seq
    2-LCO_B12_094.seq  ...
Le préfixe numérique (1-, 2-, ...) est l'identifiant d'échantillon.

Logique :
    1. Lecture .seq (FASTA) ou .ab1 (chromatogramme ABI — préféré)
    2. Trim des N terminaux
    3. Reverse-complément du brin LCO
    4. Alignement par paires (Smith-Waterman) HCO vs RC(LCO)
    5. Consensus position par position (IUPAC si désaccord)
    6. Export FASTA avec ID = NC-OR-XXX
"""

import os
import re
import sys
import argparse
from pathlib import Path
from collections import defaultdict

from Bio import SeqIO, pairwise2
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# ── Table IUPAC pour résoudre les désaccords base par base ───────────────────
IUPAC = {
    frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GC"): "S",
    frozenset("AT"): "W", frozenset("GT"): "K", frozenset("AC"): "M",
    frozenset("CGT"): "B", frozenset("AGT"): "D", frozenset("ACT"): "H",
    frozenset("ACG"): "V", frozenset("ACGT"): "N",
}

def iupac_consensus(b1, b2):
    b1, b2 = b1.upper(), b2.upper()
    if b1 == b2:
        return b1
    if b1 in ("N", "-") and b2 not in ("N", "-"):
        return b2
    if b2 in ("N", "-") and b1 not in ("N", "-"):
        return b1
    if b1 in ("N", "-") and b2 in ("N", "-"):
        return "N"
    return IUPAC.get(frozenset([b1, b2]), "N")

def trim_n_ends(seq_str, min_quality_length=50):
    """Retire les blocs de N en 5' et 3' de façon agressive."""
    # Trim agressif des N en 5'
    seq_str = re.sub(r"^N{5,}", "", seq_str, flags=re.IGNORECASE)
    # Trim agressif des N en 3'
    seq_str = re.sub(r"N{5,}$", "", seq_str, flags=re.IGNORECASE)
    return seq_str

def read_seq_file(filepath):
    """Lit .ab1 (ABI) ou .seq (FASTA). Préfère .ab1 pour la qualité."""
    filepath = Path(filepath)
    if filepath.suffix.lower() == ".ab1":
        return SeqIO.read(str(filepath), "abi")
    else:
        return SeqIO.read(str(filepath), "fasta")

def build_consensus(hco_str, lco_rc_str):
    """
    Aligne HCO et RC(LCO) en Smith-Waterman local.
    Retourne (consensus, score_alignement).
    """
    s1 = hco_str.upper()
    s2 = lco_rc_str.upper()

    alignments = pairwise2.align.localms(
        s1, s2,
        2,    # match
        -1,   # mismatch
        -2,   # gap open
        -0.5, # gap extend
        one_alignment_only=True
    )

    if not alignments:
        print("    ⚠  Aucun alignement trouvé — concaténation simple utilisée.")
        return s1, 0.0

    aln_s1, aln_s2, score, begin, end = alignments[0]

    consensus = []
    for c1, c2 in zip(aln_s1, aln_s2):
        if c1 == "-" and c2 == "-":
            continue
        elif c1 == "-":
            consensus.append(c2)
        elif c2 == "-":
            consensus.append(c1)
        else:
            consensus.append(iupac_consensus(c1, c2))

    return "".join(consensus), score

def find_seq_files(input_dir):
    """
    Scanne le dossier et retourne un dict {sample_id: {"HCO": path, "LCO": path}}.
    Priorité .ab1 sur .seq.
    """
    input_dir = Path(input_dir)
    samples = defaultdict(dict)
    pattern = re.compile(r"^(\d+)-(HCO|LCO)_", re.IGNORECASE)

    for f in sorted(input_dir.iterdir()):
        if f.suffix.lower() not in (".seq", ".ab1"):
            continue
        m = pattern.match(f.name)
        if not m:
            continue
        sid = m.group(1)
        ptype = m.group(2).upper()
        existing = samples[sid].get(ptype)
        if existing is None or (f.suffix.lower() == ".ab1" and existing.suffix.lower() != ".ab1"):
            samples[sid][ptype] = f

    return dict(sorted(samples.items(), key=lambda x: int(x[0])))

def process_sample(sid, hco_path, lco_path):
    """Lit, trim, RC, aligne, construit le consensus pour un échantillon."""
    print(f"\n[Echantillon {sid}]")
    print(f"  HCO : {hco_path.name}")
    print(f"  LCO : {lco_path.name}")

    try:
        hco_rec = read_seq_file(hco_path)
        lco_rec = read_seq_file(lco_path)
    except Exception as e:
        print(f"  ERREUR de lecture : {e}")
        return None

    hco_t = trim_n_ends(str(hco_rec.seq))
    lco_t = trim_n_ends(str(lco_rec.seq))

    print(f"  HCO apres trim : {len(hco_t)} bp")
    print(f"  LCO apres trim : {len(lco_t)} bp")

    if len(hco_t) < 100 or len(lco_t) < 100:
        print(f"  ATTENTION : sequence trop courte, echantillon ignore.")
        return None

    lco_rc = str(Seq(lco_t).reverse_complement())
    print(f"  RC(LCO)        : {len(lco_rc)} bp")

    consensus_raw, score = build_consensus(hco_t, lco_rc)
    consensus_final = trim_n_ends(consensus_raw)
    print(f"  Consensus      : {len(consensus_final)} bp  (score SW : {score:.0f})")

    if len(consensus_final) < 300:
        print(f"  ATTENTION : consensus court ({len(consensus_final)} bp) — verifier les traces.")

    record = SeqRecord(
        Seq(consensus_final),
        id=f"NC-OR-{int(sid):03d}",
        description=f"Oryctes_rhinoceros|COI|assembled|{hco_path.name}+{lco_path.name}",
    )
    return record

def main():
    parser = argparse.ArgumentParser(
        description="Merge HCO + LCO Sanger reads -> COI consensus FASTA (Oryctes rhinoceros)"
    )
    parser.add_argument("--input_dir", "-i", required=True,
                        help="Dossier contenant les .seq ou .ab1 de Genoscreen")
    parser.add_argument("--output", "-o", default="mes_sequences_COI.fasta",
                        help="Fichier FASTA de sortie (defaut: mes_sequences_COI.fasta)")
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    if not input_dir.exists():
        print(f"ERREUR : dossier introuvable : {input_dir}")
        sys.exit(1)

    print("=" * 60)
    print("  merge_COI_sequences.py — Oryctes rhinoceros COI")
    print(f"  Dossier source : {input_dir}")
    print(f"  Fichier sortie : {args.output}")
    print("=" * 60)

    samples = find_seq_files(input_dir)
    print(f"\n{len(samples)} echantillon(s) detecte(s) : {list(samples.keys())}")

    results = []
    warnings = []

    for sid, files in samples.items():
        if "HCO" not in files or "LCO" not in files:
            msg = f"  MANQUANT : echantillon {sid} — HCO={files.get('HCO','absent')}  LCO={files.get('LCO','absent')}"
            print(msg)
            warnings.append(msg)
            continue

        record = process_sample(sid, files["HCO"], files["LCO"])
        if record:
            results.append(record)

    if not results:
        print("\nAucune sequence valide produite. Verifiez vos fichiers.")
        sys.exit(1)

    SeqIO.write(results, args.output, "fasta")

    print("\n" + "=" * 60)
    print(f"  RESULTATS")
    print(f"  {len(results)} sequence(s) ecrite(s) dans : {args.output}")
    if warnings:
        print(f"  {len(warnings)} avertissement(s) :")
        for w in warnings:
            print(f"    {w}")
    print("=" * 60)
    print("\nEtapes suivantes :")
    print("  1. Verifiez le fichier FASTA produit dans un editeur de texte")
    print("  2. Telechargez les sequences Marshall 2017 (KY313828-KY313858) :")
    print("     efetch -db nuccore -id KY313828,KY313829,[...],KY313858 -format fasta > marshall2017_COI.fasta")
    print("  3. Concatenez : cat", args.output, "marshall2017_COI.fasta > all_COI_oryctes.fasta")
    print("  4. Alignez avec MUSCLE : muscle -in all_COI_oryctes.fasta -out all_COI_aligned.fasta")
    print("  5. Phylogenie : iqtree2 -s all_COI_aligned.fasta -m GTR+G -bb 1000")

if __name__ == "__main__":
    main()
