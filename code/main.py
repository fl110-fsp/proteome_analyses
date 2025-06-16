# main.py
"""
Comprehensive Python pipeline for human proteome analysis.

This script performs the following steps:
1. Downloads all human protein sequences from UniProt.
2. Cleans and deduplicates the proteome, keeping the longest sequence per gene.
3. Annotates proteins with gene symbol, Entrez ID, and description.
4. Computes overall charge and isoelectric point (pI) for each protein.
5. (Optional) Annotates with subcellular location and protein class.
6. Visualizes charge and pI distributions.
7. Identifies unique n-mers per protein.
8. Analyzes global and all-vs-all sequence similarity.
9. Quantifies k-mer uniqueness and minimal unique peptide length.
10. Characterizes charge landscapes with sliding-window analysis.
11. Provides utilities for k-mer and protein charge/volume traces and visualization.

Output files include annotated protein tables, k-mer uniqueness summaries, distance matrices, and charge landscape summaries.

@author Diogo M. Camacho (translated to Python)
@date 2025-06-04
"""

# --------------- Setup ----------------
import os
import requests
import pandas as pd
import numpy as np
from Bio import SeqIO
from tqdm import tqdm
import matplotlib.pyplot as plt
import seaborn as sns
from concurrent.futures import ProcessPoolExecutor, as_completed
import mygene
from modlamp.descriptors import GlobalDescriptor
from collections import defaultdict, Counter
from scipy.spatial.distance import pdist, squareform
import random
# Additional imports for annotation and sequence analysis will be added as needed

# --------------- 1. Download Human Proteome ----------------
FASTA_URL = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=organism_id:9606"
FASTA_FILE = "human_proteome.fasta"

if not os.path.exists(FASTA_FILE):
    print("Downloading human proteome...")
    r = requests.get(FASTA_URL, stream=True)
    with open(FASTA_FILE, 'wb') as f:
        for chunk in r.iter_content(chunk_size=8192):
            f.write(chunk)
else:
    print("FASTA file already exists.")

# Parse FASTA
records = list(SeqIO.parse(FASTA_FILE, "fasta"))
print(f"Total records in FASTA: {len(records)}")

# Remove unwanted entries
unwanted = ["fragment", "readthrough", "ORF", "open reading frame"]
def is_unwanted(header):
    header_lower = header.lower()
    return any(x in header_lower for x in unwanted)

filtered_records = [rec for rec in records if not is_unwanted(rec.description)]
print(f"Records after filtering: {len(filtered_records)}")

# Extract UniProt accession, gene symbol, description
def parse_header(header):
    # Example: sp|Q9Y6K9|AAAS_HUMAN ALADIN OS=Homo sapiens OX=9606 GN=AAAS PE=1 SV=1
    parts = header.split("|")
    uniprot_id = parts[1] if len(parts) > 1 else None
    desc = parts[2] if len(parts) > 2 else header
    gene_symbol = header.split("GN=")[1].split()[0] if "GN=" in header else None
    # Description: text after the third | up to OS=
    desc_main = desc.split(" OS=")[0] if " OS=" in desc else desc
    return uniprot_id, gene_symbol, desc_main

rows = [
    dict(header=rec.description, sequence=str(rec.seq), length=len(rec.seq),
         uniprot_id=parse_header(rec.description)[0],
         gene_symbol=parse_header(rec.description)[1],
         description=parse_header(rec.description)[2])
    for rec in filtered_records
]
df_proteome = pd.DataFrame(rows)

# Deduplicate: keep only the longest sequence per gene_symbol (or uniprot_id if gene_symbol is missing)
def get_grouping(row):
    return row["gene_symbol"] if pd.notnull(row["gene_symbol"]) and row["gene_symbol"] != "" else row["uniprot_id"]

df_proteome["grouping"] = df_proteome.apply(get_grouping, axis=1)
df_proteome = df_proteome.sort_values("length", ascending=False).drop_duplicates("grouping", keep="first").drop(columns=["grouping"]).reset_index(drop=True)
print(f"Records after deduplication: {len(df_proteome)}")

# Annotate with Entrez ID and official gene symbol using mygene
mg = mygene.MyGeneInfo()

# Query in batches for speed
batch_size = 1000
uniprot_ids = df_proteome['uniprot_id'].tolist()
annotations = []
for i in range(0, len(uniprot_ids), batch_size):
    batch = uniprot_ids[i:i+batch_size]
    res = mg.querymany(batch, scopes='uniprot', fields='entrezgene,symbol', species='human', as_dataframe=True)
    annotations.append(res)
anno_df = pd.concat(annotations).reset_index().rename(columns={'query': 'uniprot_id'})
df_proteome = df_proteome.merge(anno_df[['uniprot_id', 'entrezgene', 'symbol']], on='uniprot_id', how='left')
df_proteome = df_proteome.rename(columns={'entrezgene': 'entrez_id', 'symbol': 'official_symbol'})

# --------------- 2. Compute Charge & pI ----------------
def calc_charge_pi(seq):
    desc = GlobalDescriptor([seq])
    desc.charge(pH=7.4)
    desc.isoelectric_point()
    return desc.descriptor[0][0], desc.descriptor[0][1]

with ProcessPoolExecutor() as pool:
    results = list(tqdm(pool.map(calc_charge_pi, df_proteome['sequence']), total=len(df_proteome), desc='Charge/pI'))
df_proteome['net_charge'], df_proteome['pI'] = zip(*results)

# --------------- 3. Annotate with Location & Class (Optional) ----------------
# TODO: Optionally fetch subcellular location, function, and domain annotations from UniProt or other APIs

# --------------- 4. Visualizations ----------------
# Plot the distribution of isoelectric points (pI)
plt.figure(figsize=(8, 5))
sns.histplot(df_proteome['pI'].dropna(), bins=np.arange(0, 14, 0.5), kde=False)
plt.title('Isoelectric Point Distribution of Human Proteome')
plt.xlabel('pI')
plt.ylabel('Protein Count')
plt.tight_layout()
plt.savefig('isoelectric_point_distribution.png')
plt.close()

# Plot the distribution of net charge
plt.figure(figsize=(8, 5))
sns.histplot(df_proteome['net_charge'].dropna(), bins=50, kde=False)
plt.title('Net Charge at pH 7.4 Distribution of Human Proteome')
plt.xlabel('Net Charge')
plt.ylabel('Protein Count')
plt.tight_layout()
plt.savefig('net_charge_distribution.png')
plt.close()

# --------------- 5. Unique k-mer per Protein (n = 5:30) ----------------
def get_kmers(seq, k):
    n = len(seq)
    return [seq[i:i+k] for i in range(n - k + 1)] if n >= k else []

def count_kmers_batch(seqs, k):
    all_kmers = []
    for seq in seqs:
        all_kmers.extend(get_kmers(seq, k))
    return Counter(all_kmers)

print('Building global k-mer tables (5-30)...')
kmers_global = {}
with ProcessPoolExecutor() as pool:
    results = list(pool.map(lambda k: (k, count_kmers_batch(df_proteome['sequence'], k)), range(5, 31)))
for k, counter in results:
    kmers_global[k] = counter

def find_shortest_unique_kmer(seq):
    for k in range(5, 31):
        kmers = get_kmers(seq, k)
        for kmer in kmers:
            if kmers_global[k][kmer] == 1:
                return kmer, k
    return None, None
with ProcessPoolExecutor() as pool:
    unique_kmer_results = list(tqdm(pool.map(find_shortest_unique_kmer, df_proteome['sequence']), total=len(df_proteome), desc='Unique k-mers'))
df_proteome['unique_kmer'], df_proteome['k_len'] = zip(*unique_kmer_results)

# --------------- 6. All-vs-All Sequence Similarity ----------------
def jaccard_with_length_penalty(a, b, k=5, alpha=1):
    sa = set(get_kmers(a, k))
    sb = set(get_kmers(b, k))
    if not sa and not sb:
        j = 1.0
    else:
        j = 1 - len(sa & sb) / len(sa | sb)
    len_penalty = abs(len(a) - len(b)) / max(len(a), len(b))
    return j + alpha * len_penalty

# Random subset of 200 proteins
sample_idx = random.sample(range(len(df_proteome)), min(200, len(df_proteome)))
seqs_sub = df_proteome.iloc[sample_idx]['sequence'].tolist()
accessions_sub = df_proteome.iloc[sample_idx]['uniprot_id'].tolist()

# Compute distance matrix
print('Computing all-vs-all Jaccard distance matrix (subset)...')
dist_array = squareform(pdist(seqs_sub, lambda u, v: jaccard_with_length_penalty(u, v, k=5, alpha=1)))
dist_matrix = pd.DataFrame(dist_array, index=accessions_sub, columns=accessions_sub)

# --------------- 7. k-mer Uniqueness Counts (k = 1:20) ----------------
print('Counting unique k-mers for k=1:20...')
def kmer_uniqueness_stats(k):
    all_kmers = []
    for seq in df_proteome['sequence']:
        all_kmers.extend(get_kmers(seq, k))
    kmer_counts = Counter(all_kmers)
    total_kmers = sum([max(0, len(seq) - k + 1) for seq in df_proteome['sequence']])
    distinct = len(kmer_counts)
    unique_count = sum(1 for v in kmer_counts.values() if v == 1)
    return {'k': k, 'total_kmers': total_kmers, 'distinct': distinct, 'unique_count': unique_count}
with ProcessPoolExecutor() as pool:
    uniqueness_summary = list(pool.map(kmer_uniqueness_stats, range(1, 21)))
uniqueness_summary_df = pd.DataFrame(uniqueness_summary)

# --------------- 8. Unique k-mer Counts per Protein ----------------
def count_unique_kmers(seq, k):
    if k is None or k < 1:
        return 0
    kmers = get_kmers(seq, k)
    return sum(1 for kmer in kmers if kmers_global[k][kmer] == 1)
with ProcessPoolExecutor() as pool:
    n_unique_kmers = list(tqdm(pool.map(lambda args: count_unique_kmers(*args), zip(df_proteome['sequence'], df_proteome['k_len'])), total=len(df_proteome), desc='Counting unique k-mers per protein'))
df_proteome['n_unique_kmers'] = n_unique_kmers

# --------------- 9. Charge Landscape Analysis ----------------
def sliding_charge(seq, w=50, pH=7.4):
    n = len(seq)
    if n < w:
        return []
    charges = []
    for i in range(n - w + 1):
        window = seq[i:i+w]
        desc = GlobalDescriptor([window])
        desc.charge(pH=pH)
        charges.append(desc.descriptor[0][0])
    return charges

# Proteins with near-neutral net charge
near_neutral = df_proteome[df_proteome['net_charge'].abs() < 1]
charge_windows = []
for idx, row in tqdm(near_neutral.iterrows(), total=near_neutral.shape[0], desc='Sliding window charge'):
    charges = sliding_charge(row['sequence'], w=50, pH=7.4)
    if charges:
        charge_windows.append({
            'uniprot_id': row['uniprot_id'],
            'max_pos': max(charges),
            'max_neg': min(charges)
        })
    else:
        charge_windows.append({
            'uniprot_id': row['uniprot_id'],
            'max_pos': None,
            'max_neg': None
        })
charge_windows_df = pd.DataFrame(charge_windows)

# --------------- Save Outputs ----------------
df_proteome.to_csv('protein_charge_pi_annotations.csv', index=False)
df_proteome[['uniprot_id', 'unique_kmer', 'k_len']].to_csv('protein_unique_kmers.csv', index=False)
df_proteome[['uniprot_id', 'n_unique_kmers']].to_csv('protein_unique_kmer_counts.csv', index=False)
dist_matrix.to_csv('subset_distance_matrix.csv')
uniqueness_summary_df.to_csv('kmer_uniqueness_summary.csv', index=False)
charge_windows_df.to_csv('charge_landscape_summary.csv', index=False)

# --------------- Utility: Charge and Side Chain Trace for k-mers ----------------
# Side chain volumes (Å^3), from Wikipedia
AA_SIDECHAIN_VOLUME = {
    "A": 67, "C": 86, "D": 91, "E": 109, "F": 135, "G": 48,
    "H": 118, "I": 124, "K": 135, "L": 124, "M": 124, "N": 96, "P": 90,
    "Q": 114, "R": 148, "S": 73, "T": 93, "V": 105, "W": 163, "Y": 141
}

# pKa values for side chains
AA_PKA = {
    "C": 8.55, "D": 3.67, "E": 4.25, "H": 6.54, "K": 10.40, "R": 12.30, "Y": 9.84
}

def aa_charge(aa, pH=7.4):
    if aa in ["D", "E"]:
        return -1 / (1 + 10**(pH - AA_PKA.get(aa, 0)))
    elif aa in ["K", "R", "H"]:
        return 1 / (1 + 10**(AA_PKA.get(aa, 0) - pH))
    elif aa in ["C", "Y"]:
        return -1 / (1 + 10**(pH - AA_PKA.get(aa, 0)))
    else:
        return 0

def kmer_charge_trace(kmer, pH=7.4):
    return [aa_charge(aa, pH) for aa in kmer]

def kmer_sidechain_trace(kmer):
    return [AA_SIDECHAIN_VOLUME.get(aa, np.nan) for aa in kmer]

def tibble_kmer_trace(kmer, pH=7.4):
    aa_seq = list(kmer)
    return pd.DataFrame({
        'position': range(1, len(aa_seq)+1),
        'aa': aa_seq,
        'charge': [aa_charge(aa, pH) for aa in aa_seq],
        'sidechain_volume': [AA_SIDECHAIN_VOLUME.get(aa, np.nan) for aa in aa_seq]
    })

# --------------- Utility: Sliding k-mer Trace for Protein Sequence ----------------
def protein_kmer_traces(symbol, protein_seq, k=5, pH=7.4):
    n = len(protein_seq)
    traces = []
    for i in range(n - k + 1):
        kmer = protein_seq[i:i+k]
        df = tibble_kmer_trace(kmer, pH=pH)
        df['window_start'] = i+1
        df['window_end'] = i+k
        traces.append(df)
    if traces:
        result = pd.concat(traces, ignore_index=True)
        result['gene_symbol'] = symbol
        return result
    else:
        return pd.DataFrame() 