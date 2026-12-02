# %% [markdown]
# > **Superseded (2026-12-02, task T4).** GSE333645 now goes through the repository pipeline from the ENA FASTQ files: see `results/GSE333645/SUMMARY.md` (`pipeline/run_study.sh`, `pipeline/describe_study.py`, `pipeline/readthrough.py`). The earlier audit's hcp3 counts (R2 reads, proper pairs, MAPQ ≥ 10, sense/antisense) are reproduced exactly in all six samples, and hcp2/hcp3 sense/antisense counts with all reads vs MAPQ ≥ 10 are in `results/GSE333645/hcp2_hcp3.tsv`. Not redone by the pipeline: the sequence identity and read-window uniqueness checks (items 1–2 below) and the AS = XS tie rate (item 3). Run this notebook only if those are needed.

# %% [markdown]
# # hcp2 / hcp3 ayrışma testi — GSE333645
#
# **Soru.** Hcp2 (K2, PP_4082) ve Hcp3 (K3, PP_2615) protein düzeyinde %99.4 özdeş ve ikisi de 516 bp. Kısa okumalar bu iki lokus arasında ayrışabiliyor mu? Ayrışmıyorsa K2/K3 hcp karşılaştırmaları ve hcp3'ün "antisense baskın" sonucu yeniden yorumlanmalı.
#
# **Ne ölçülüyor**
# 1. İki genin ve ±300 bp kanatlarının nükleotid özdeşliği; farklı bazların konumları.
# 2. Okuma uzunluğundaki (50–150 bp) pencerelerin genomda tek olup olmadığı.
# 3. Altı BAM'de iki lokusu örten R2 okumalarının MAPQ dağılımı ve eşit skorlu alternatif hizalama oranı (AS = XS), iplik kırılımıyla.
# 4. Kontroller: hcp1 (K1, Hcp3'e ~%20 özdeş), icmH (K3 komşusu), tssL2 (K2 komşusu). Bunlar tekil çıkmalı.
#
# **Karar kuralı.** İki hcp lokusu için, altı örnek toplamında MAPQ ≥ 10 okuma oranı ≥ %80 ise *ayrışıyor*, %50–80 ise *kısmen*, < %50 ise *ayrışmıyor*. Gen ifadesi sense okumalarda olduğu için karar sense okumalar için ayrıca verilir. Eşikler Ayarlar hücresinde.
#
# **Önce doğrulama.** Not defteri eski strand denetiminin hcp3 sayılarını (ör. Gluconate rep1: 42 antisense / 1 sense) aynı filtrelerle yeniden üretir. Tutmazsa sonuçlara güvenmeyin.
#
# **Girdiler:** Drive'da `GSE333645_BigWig_Batch1` (strand_audit_* BAM'leri, referans FASTA, GFF). Bulunamayan referans/GFF NCBI'den indirilir.
# **Çıktılar:** `GSE333645_BigWig_Batch1/hcp2_hcp3_mappability/` içinde tablolar, grafik ve özet.
#
# Yeni hizalama yok, yalnız mevcut BAM'ler okunur. Süre: birkaç dakika.

# %% [markdown]
# ## 1. Kurulum

# %%
import sys, os, subprocess, importlib

IN_COLAB = 'google.colab' in sys.modules

def ensure(pip_name, module_name):
    try:
        importlib.import_module(module_name)
    except ImportError:
        subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', pip_name], check=True)

for pip_name, module_name in [('pysam', 'pysam'), ('biopython', 'Bio'), ('matplotlib', 'matplotlib')]:
    ensure(pip_name, module_name)

if IN_COLAB:
    from google.colab import drive
    drive.mount('/content/drive')

import re, gzip, json, datetime, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
import pysam
import Bio
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
import matplotlib
import matplotlib.pyplot as plt

try:
    display
except NameError:          # outside Jupyter
    display = print

pd.set_option('display.width', 200)
pd.set_option('display.max_columns', 30)
print('pysam', pysam.__version__, '| biopython', Bio.__version__, '| pandas', pd.__version__,
      '| matplotlib', matplotlib.__version__, '| python', sys.version.split()[0])

# %% [markdown]
# ## 2. Ayarlar
# Klasör yolu farklıysa yalnız `BASE` satırını değiştirin.

# %%
BASE = Path(os.environ.get('HCP_BASE', '/content/drive/MyDrive/GSE333645_BigWig_Batch1'))
OUT = BASE / 'hcp2_hcp3_mappability'

SAMPLES = {   # SRR -> (condition, replicate)
    'SRR38883650': ('Gluconate', 1), 'SRR38883649': ('Gluconate', 2),
    'SRR38883648': ('RBDO', 1),      'SRR38883647': ('RBDO', 2),
    'SRR38883646': ('R3HB', 1),      'SRR38883645': ('R3HB', 2),
}
TARGETS = {   # legacy locus tag -> label
    'PP_2615': 'hcp3 (K3)',
    'PP_4082': 'hcp2 (K2)',
    'PP_3089': 'hcp1 (K1, control)',
    'PP_2616': 'icmH (K3 neighbour, control)',
    'PP_4081': 'tssL2 (K2 neighbour, control)',
}
PAIR = ('PP_2615', 'PP_4082')         # the two loci under test
CONTROLS = ('PP_3089', 'PP_2616', 'PP_4081')
EXPECTED_COORDS = {'PP_2615': (2991554, 2992069, '-'), 'PP_4082': (4610523, 4611038, None)}

FLANK = 300                 # bp each side, for flank identity and the coverage plot
MAPQ_UNIQUE = 10            # same threshold as the BigWigs and the strand audit
KMER_SIZES = [50, 75, 100, 150]
SEPARATES, PARTIAL = 0.80, 0.50   # decision thresholds on the MAPQ>=10 fraction

# Strand audit (R2, properly paired, primary, QC-pass, non-duplicate, MAPQ>=10): hcp3 (sense, antisense)
EXPECTED_HCP3 = {
    'SRR38883650': (1, 42),  'SRR38883649': (4, 59),
    'SRR38883648': (5, 127), 'SRR38883647': (4, 121),
    'SRR38883646': (0, 56),  'SRR38883645': (0, 92),
}

NCBI_FASTA = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
              '?db=nuccore&id=NC_002947.4&rettype=fasta&retmode=text')
NCBI_GFF = ('https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/007/565/'
            'GCF_000007565.2_ASM756v2/GCF_000007565.2_ASM756v2_genomic.gff.gz')

assert BASE.exists(), f'Folder not found: {BASE} — fix BASE above.'
OUT.mkdir(parents=True, exist_ok=True)
print('BASE:', BASE)
print('OUT :', OUT)

# %% [markdown]
# ## 3. Dosyaları bul
# Aynı SRR iki yerde varsa `strand_audit_*` klasöründeki BAM seçilir. İndeksi olmayan BAM indekslenir.

# %%
def rglob_any(base, patterns):
    hits = []
    for pat in patterns:
        hits.extend(p for p in base.rglob(pat) if OUT not in p.parents)
    return sorted(set(hits))

bams = {}
for p in rglob_any(BASE, ['*.sorted.bam']):
    srr = p.name.split('.')[0]
    if srr not in SAMPLES:
        continue
    prev = bams.get(srr)
    if prev is None or ('strand_audit' in str(p) and 'strand_audit' not in str(prev)):
        bams[srr] = p

missing = [s for s in SAMPLES if s not in bams]
for srr, p in bams.items():
    if not (Path(str(p) + '.bai').exists() or p.with_suffix('.bai').exists()):
        print('Indexing', p.name)
        pysam.index(str(p))
    print(f'{srr} {SAMPLES[srr][0]:9} rep{SAMPLES[srr][1]}  {p.relative_to(BASE)}')
if missing:
    print('\nWARNING — BAM not found for:', ', '.join(missing), '(these samples are skipped)')
assert bams, 'No BAM found. Check BASE.'

def first_header(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        return f.readline()

fasta = next((p for p in rglob_any(BASE, ['*.fa', '*.fasta', '*.fna', '*.fa.gz', '*.fna.gz'])
              if 'NC_002947' in first_header(p)), None)
if fasta is None:
    fasta = OUT / 'reference' / 'NC_002947.4.fna'
    fasta.parent.mkdir(exist_ok=True)
    if not fasta.exists():
        print('Reference not found in BASE; downloading from NCBI')
        urllib.request.urlretrieve(NCBI_FASTA, fasta)

def has_targets(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        return any('old_locus_tag=PP_2615' in line for line in f)

gff = next((p for p in rglob_any(BASE, ['*.gff', '*.gff3', '*.gff.gz', '*.gff3.gz']) if has_targets(p)), None)
if gff is None:
    gff = OUT / 'reference' / 'GCF_000007565.2_genomic.gff.gz'
    gff.parent.mkdir(exist_ok=True)
    if not gff.exists():
        print('GFF with old_locus_tag not found in BASE; downloading from NCBI')
        urllib.request.urlretrieve(NCBI_GFF, gff)
print('\nFASTA:', fasta)
print('GFF  :', gff)

# %% [markdown]
# ## 4. Hedef genler (GFF'den)
# Koordinatlar ve iplikler GFF'den okunur; hiçbiri elle girilmez.

# %%
def read_gff_genes(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    rows = []
    with opener(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 9 or c[2] != 'gene':
                continue
            attrs = dict(kv.split('=', 1) for kv in c[8].split(';') if '=' in kv)
            old = attrs.get('old_locus_tag', '').replace('%2C', ',')
            rows.append(dict(seqid=c[0], start=int(c[3]), end=int(c[4]), strand=c[6],
                             locus_tag=attrs.get('locus_tag'), name=attrs.get('Name'),
                             old_tags=[t.strip() for t in old.split(',') if t.strip()]))
    return pd.DataFrame(rows)

genes = read_gff_genes(gff)
records = []
for old, label in TARGETS.items():
    hit = genes[genes.old_tags.apply(lambda tags: old in tags)]
    assert len(hit) == 1, f'{old}: {len(hit)} matches in GFF'
    g = hit.iloc[0]
    records.append(dict(old_tag=old, label=label, locus_tag=g.locus_tag, seqid=g.seqid,
                        start=g.start, end=g.end, strand=g.strand, length=g.end - g.start + 1))
loci = pd.DataFrame(records).set_index('old_tag')
display(loci)

for old, (s, e, st) in EXPECTED_COORDS.items():
    row = loci.loc[old]
    if (row.start, row.end) != (s, e) or (st and row.strand != st):
        print(f'WARNING {old}: GFF gives {row.start}-{row.end} ({row.strand}), expected {s}-{e} ({st or "?"})')

with pysam.AlignmentFile(str(next(iter(bams.values())))) as b:
    bam_contigs = list(b.references)
CONTIG = loci.seqid.iloc[0]
assert CONTIG in bam_contigs, f'GFF contig {CONTIG} not in BAM contigs {bam_contigs}'

# %% [markdown]
# ## 5. Dizi özdeşliği
# Genler kendi sense yönlerinde karşılaştırılır (− iplikteki genin ters tamamlayıcısı alınır). Kanatlar da ayrı ayrı: kopyalama genin dışına taşıyorsa, sınırı aşan okumalar da ayrışmaz.

# %%
genome_rec = next(SeqIO.parse(str(fasta), 'fasta'))
G = str(genome_rec.seq).upper()
RCG = str(Seq(G).reverse_complement())
print('Genome:', genome_rec.id, f'{len(G):,} bp')

def revcomp(s):
    return str(Seq(s).reverse_complement())

def region_sense(old, part='gene', flank=FLANK):
    r = loci.loc[old]
    s0, e = r.start - 1, r.end                    # 0-based half-open gene
    if part == 'up':     # 5' flank in the gene's own orientation
        s0, e = (s0 - flank, s0) if r.strand == '+' else (e, e + flank)
    elif part == 'down': # 3' flank
        s0, e = (e, e + flank) if r.strand == '+' else (s0 - flank, s0)
    seq = G[s0:e]
    return seq if r.strand == '+' else revcomp(seq)

aligner = PairwiseAligner()
aligner.mode = 'global'
aligner.match_score, aligner.mismatch_score = 2, -3
aligner.open_gap_score, aligner.extend_gap_score = -5, -2

def gapped_rows(aln, a, b):
    ca, cb = aln.coordinates
    ga, gb = [], []
    for k in range(ca.shape[0] - 1):
        da, db = ca[k + 1] - ca[k], cb[k + 1] - cb[k]
        if da and db:
            ga.append(a[ca[k]:ca[k + 1]]); gb.append(b[cb[k]:cb[k + 1]])
        elif da:
            ga.append(a[ca[k]:ca[k + 1]]); gb.append('-' * da)
        else:
            ga.append('-' * db); gb.append(b[cb[k]:cb[k + 1]])
    return ''.join(ga), ''.join(gb)

def compare(a, b):
    ga, gb = gapped_rows(aligner.align(a, b)[0], a, b)
    same = [x == y and x != '-' for x, y in zip(ga, gb)]
    pos_a = pos_b = 0
    diffs, run, best = [], 0, 0
    for x, y, s in zip(ga, gb, same):
        if x != '-': pos_a += 1
        if y != '-': pos_b += 1
        if s:
            run += 1; best = max(best, run)
        else:
            run = 0
            diffs.append(dict(pos_a=pos_a if x != '-' else None, base_a=x,
                              pos_b=pos_b if y != '-' else None, base_b=y))
    return dict(columns=len(ga), identical=sum(same), identity=sum(same) / len(ga),
                differences=len(diffs), longest_identical_run=best), diffs

identity_rows, gene_diffs = [], []
for part in ('up', 'gene', 'down'):
    a, b = region_sense(PAIR[0], part), region_sense(PAIR[1], part)
    stats, diffs = compare(a, b)
    identity_rows.append(dict(region={'up': "5' flank", 'gene': 'gene body', 'down': "3' flank"}[part],
                              length_a=len(a), length_b=len(b), **stats))
    if part == 'gene':
        gene_diffs = diffs
identity = pd.DataFrame(identity_rows)
diff_table = pd.DataFrame(gene_diffs).rename(columns={
    'pos_a': f'pos_{PAIR[0]}', 'base_a': f'base_{PAIR[0]}', 'pos_b': f'pos_{PAIR[1]}', 'base_b': f'base_{PAIR[1]}'})
print(f'{TARGETS[PAIR[0]]} vs {TARGETS[PAIR[1]]}, sense orientation:')
display(identity.round(4))
print(f'\nDifferences inside the gene body ({len(diff_table)}), positions are 1-based from each start codon:')
display(diff_table)

# %% [markdown]
# ## 6. Pencere tekilliği
# Gen içindeki her k-bp pencere için: bu dizi genomda (iki iplikte) başka bir yerde birebir var mı? Bu bir **alt sınır**: tek bir uyumsuzluk içeren okumalar da Bowtie2'de düşük MAPQ alabilir. Asıl cevap 7. adımdaki BAM ölçümü.

# %%
SEED = 16   # one genome scan indexes the 16-mers that start each target window; windows are then verified exactly

seeds = set()
for old in TARGETS:
    r = loci.loc[old]
    seeds.update(G[i:i + SEED] for i in range(r.start - 1, r.end - SEED + 1))
seed_hits = {s: [] for s in seeds}
for strand_seq in (G, RCG):
    for i in range(len(strand_seq) - SEED + 1):
        s = strand_seq[i:i + SEED]
        if s in seed_hits:
            seed_hits[s].append((strand_seq is RCG, i))
print('Seed index built for', len(seeds), 'seeds')

def window_uniqueness(old, k):
    r = loci.loc[old]
    s0, e = r.start - 1, r.end
    n = unique = 0
    for i in range(s0, e - k + 1):
        w = G[i:i + k]
        hits = sum((RCG if rc else G)[p:p + k] == w for rc, p in seed_hits[w[:SEED]])
        n += 1
        unique += hits == 1   # the window itself is the only occurrence on either strand
    return n, unique

kmer_rows = []
for old in TARGETS:
    for k in KMER_SIZES:
        n, u = window_uniqueness(old, k)
        kmer_rows.append(dict(old_tag=old, label=TARGETS[old], k=k, windows=n, unique=u,
                              unique_fraction=round(u / n, 3) if n else np.nan))
    print('done', old)
kmer = pd.DataFrame(kmer_rows)
display(kmer.pivot(index='label', columns='k', values='unique_fraction'))

# %% [markdown]
# ## 7. BAM'lerden okuma düzeyi ölçüm
# Eski denetimle aynı tanım: yalnız R2, primary, QC-geçmiş, duplicate olmayan okumalar. RF kütüphanede R2 genle aynı iplikteyse **sense**. Burada MAPQ filtresi **uygulanmaz**; her okumanın MAPQ'su, AS/XS skorları ve gen sınırını aşıp aşmadığı kaydedilir.

# %%
def mapq_class(q):
    return '0-1' if q <= 1 else ('2-9' if q < MAPQ_UNIQUE else f'>={MAPQ_UNIQUE}')

def collect(srr, path, old):
    r = loci.loc[old]
    s0, e = r.start - 1, r.end
    rows, lengths = [], []
    with pysam.AlignmentFile(str(path)) as bam:
        for a in bam.fetch(CONTIG, s0, e):
            if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_qcfail or a.is_duplicate:
                continue
            if not a.is_read2:
                continue
            read_strand = '-' if a.is_reverse else '+'
            AS = a.get_tag('AS') if a.has_tag('AS') else None
            XS = a.get_tag('XS') if a.has_tag('XS') else None
            rows.append(dict(
                srr=srr, condition=SAMPLES[srr][0], rep=SAMPLES[srr][1], old_tag=old, label=TARGETS[old],
                orientation='sense' if read_strand == r.strand else 'antisense',
                mapq=a.mapping_quality, mapq_class=mapq_class(a.mapping_quality),
                proper_pair=a.is_proper_pair, AS=AS, XS=XS,
                has_alt=XS is not None, tie=(XS is not None and AS == XS),
                crosses_boundary=a.reference_start < s0 or a.reference_end > e))
            lengths.append(a.query_length)
    return rows, lengths

all_rows, read_lengths = [], []
for srr, path in bams.items():
    for old in TARGETS:
        rows, lengths = collect(srr, path, old)
        all_rows += rows
        read_lengths += lengths
    print('read', srr)
reads = pd.DataFrame(all_rows)
lens = pd.Series(read_lengths)
print(f'\nR2 reads collected: {len(reads):,} | read length median {lens.median():.0f} bp '
      f'(5th–95th pct {lens.quantile(.05):.0f}–{lens.quantile(.95):.0f})')

# %% [markdown]
# ### 7a. Doğrulama: eski hcp3 sayıları yeniden üretiliyor mu?

# %%
chk = (reads[(reads.old_tag == 'PP_2615') & reads.proper_pair & (reads.mapq >= MAPQ_UNIQUE)]
       .groupby(['srr', 'orientation']).size().unstack(fill_value=0)
       .reindex(columns=['sense', 'antisense'], fill_value=0))
check_rows = []
for srr in bams:
    exp = EXPECTED_HCP3.get(srr)
    got = tuple(int(chk.loc[srr, c]) if srr in chk.index else 0 for c in ('sense', 'antisense'))
    check_rows.append(dict(srr=srr, condition=SAMPLES[srr][0], rep=SAMPLES[srr][1],
                           expected_sense=exp[0] if exp else None, got_sense=got[0],
                           expected_antisense=exp[1] if exp else None, got_antisense=got[1],
                           match=bool(exp) and got == exp))
check = pd.DataFrame(check_rows)
display(check)
REPRODUCED = bool(check.match.all())
print('Audit reproduced for all samples.' if REPRODUCED else
      'WARNING: audit counts NOT reproduced — check BAM paths and filters before trusting the results below.')

# %% [markdown]
# ### 7b. Lokus başına MAPQ dağılımı

# %%
def summarise(df, keys):
    g = df.groupby(keys)
    out = pd.DataFrame({
        'reads': g.size(),
        'mapq_0_1': g.apply(lambda x: (x.mapq <= 1).sum()),
        'mapq_2_9': g.apply(lambda x: ((x.mapq > 1) & (x.mapq < MAPQ_UNIQUE)).sum()),
        'mapq_ge10': g.apply(lambda x: (x.mapq >= MAPQ_UNIQUE).sum()),
        'tie_AS_eq_XS': g.apply(lambda x: x.tie.sum()),
        'crosses_boundary': g.apply(lambda x: x.crosses_boundary.sum()),
    })
    out['frac_mapq_ge10'] = (out.mapq_ge10 / out.reads).round(3)
    out['frac_tie'] = (out.tie_AS_eq_XS / out.reads).round(3)
    return out

by_locus = summarise(reads, ['label'])
by_locus_strand = summarise(reads, ['label', 'orientation'])
by_sample = summarise(reads, ['label', 'condition', 'rep', 'orientation'])
print('Pooled over samples:')
display(by_locus)
print('\nBy orientation:')
display(by_locus_strand)

# %% [markdown]
# ## 8. Kaplama profili
# İki hcp lokusu ve kanatları, altı örnek toplamı. Mavi: MAPQ ≥ 10; turuncu: MAPQ < 10. Gri bant gen gövdesi, alttaki çizgiler iki gen arasındaki farklı bazlar. Okuma ayrışmıyorsa turuncu, farklı bazların olmadığı yerlerde yoğunlaşır.

# %%
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
C_UNIQ, C_LOW = '#257de0', '#f47230'   # categorical slots 1 and 2

def coverage_profile(old):
    r = loci.loc[old]
    s0, e = r.start - 1 - FLANK, r.end + FLANK
    width = e - s0
    prof = {(o, c): np.zeros(width) for o in ('sense', 'antisense') for c in ('uniq', 'low')}
    for srr, path in bams.items():
        with pysam.AlignmentFile(str(path)) as bam:
            for a in bam.fetch(CONTIG, max(s0, 0), e):
                if (a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_qcfail
                        or a.is_duplicate or not a.is_read2):
                    continue
                o = 'sense' if ('-' if a.is_reverse else '+') == r.strand else 'antisense'
                c = 'uniq' if a.mapping_quality >= MAPQ_UNIQUE else 'low'
                for bs, be in a.get_blocks():
                    lo, hi = max(bs, s0), min(be, e)
                    if hi > lo:
                        prof[(o, c)][lo - s0:hi - s0] += 1
    # x = position in the gene's sense orientation, 1 = first base of the start codon
    x = np.arange(width) - FLANK + 1
    if r.strand == '-':
        prof = {k: v[::-1] for k, v in prof.items()}
    return x, prof, r.length

fig, axes = plt.subplots(2, 2, figsize=(12, 6.4), sharex=True)
diff_pos = {PAIR[0]: diff_table[f'pos_{PAIR[0]}'].dropna().astype(int).tolist(),
            PAIR[1]: diff_table[f'pos_{PAIR[1]}'].dropna().astype(int).tolist()}
for row, old in enumerate(PAIR):
    x, prof, glen = coverage_profile(old)
    ymax = max(v.max() for v in prof.values()) or 1
    for col, o in enumerate(('sense', 'antisense')):
        ax = axes[row, col]
        ax.axvspan(1, glen, color='#f2f2f2', lw=0, zorder=0)
        ax.plot(x, prof[(o, 'uniq')], color=C_UNIQ, lw=2, label=f'MAPQ ≥ {MAPQ_UNIQUE}', zorder=3)
        ax.plot(x, prof[(o, 'low')], color=C_LOW, lw=2, label=f'MAPQ < {MAPQ_UNIQUE}', zorder=2)
        for p in diff_pos[old]:
            ax.plot([p, p], [-0.06 * ymax, -0.01 * ymax], color=INK2, lw=1, zorder=4)
        ax.set_ylim(-0.08 * ymax, ymax * 1.08)
        ax.set_title(f'{TARGETS[old]} — {o}', loc='left', fontsize=10, color=INK)
        ax.grid(axis='y', color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        for s in ('left', 'bottom'):
            ax.spines[s].set_color('#bdbdbd')
        ax.tick_params(colors=INK2, labelsize=8)
        if col == 0:
            ax.set_ylabel('R2 coverage (6 samples)', color=INK2, fontsize=9)
        if row == 1:
            ax.set_xlabel('position from start codon, sense orientation (bp)', color=INK2, fontsize=9)
axes[0, 0].legend(frameon=False, fontsize=9, loc='upper left', labelcolor=INK)
fig.suptitle('hcp3 vs hcp2: where reads lose MAPQ (grey band = gene body, ticks = differing bases)',
             x=0.01, ha='left', fontsize=11, color=INK)
fig.tight_layout()
plot_path = OUT / 'hcp2_hcp3_coverage_by_mapq.png'
fig.savefig(plot_path, dpi=150)
plt.show()

# %% [markdown]
# ## 9. Karar ve kayıt

# %%
def verdict(frac):
    if pd.isna(frac):
        return 'NO READS'
    return 'SEPARATES' if frac >= SEPARATES else ('PARTIAL' if frac >= PARTIAL else 'DOES NOT SEPARATE')

pair_fracs = {old: by_locus.loc[TARGETS[old], 'frac_mapq_ge10'] if TARGETS[old] in by_locus.index else np.nan
              for old in PAIR}
ctrl_fracs = {old: by_locus.loc[TARGETS[old], 'frac_mapq_ge10'] if TARGETS[old] in by_locus.index else np.nan
              for old in CONTROLS}
worst_pair = min(pair_fracs.values())
overall = verdict(worst_pair)

lines = [f'hcp2/hcp3 discrimination test — GSE333645, {datetime.date.today().isoformat()}',
         f'Samples: {len(bams)}/6 | audit reproduced: {REPRODUCED}',
         f'Gene-body identity (sense): {identity.loc[1, "identity"]:.4f} '
         f'({identity.loc[1, "differences"]} differing columns, longest identical run '
         f'{identity.loc[1, "longest_identical_run"]} bp)',
         f"5' flank identity {identity.loc[0, 'identity']:.3f}, 3' flank identity {identity.loc[2, 'identity']:.3f}"]
for old, f in pair_fracs.items():
    lines.append(f'{TARGETS[old]}: MAPQ>={MAPQ_UNIQUE} fraction {f:.3f} -> {verdict(f)}')
    key = (TARGETS[old], 'sense')
    if key in by_locus_strand.index:
        s_row = by_locus_strand.loc[key]
        lines.append(f'    sense reads only: {int(s_row.reads)} reads, MAPQ>={MAPQ_UNIQUE} fraction '
                     f'{s_row.frac_mapq_ge10:.3f} -> {verdict(s_row.frac_mapq_ge10)}')
for old, f in ctrl_fracs.items():
    lines.append(f'{TARGETS[old]}: MAPQ>={MAPQ_UNIQUE} fraction {f:.3f}')
lines.append(f'OVERALL: {overall}')

if any(f < SEPARATES for f in ctrl_fracs.values() if not pd.isna(f)):
    lines.append('NOTE: a control locus is also below the threshold — low MAPQ is not hcp-specific; '
                 'inspect the library before blaming the paralogs.')

# Does the MAPQ filter hide sense reads at hcp3? (bears on the "antisense-dominant" reading)
h3 = by_locus_strand.loc[TARGETS['PP_2615']] if TARGETS['PP_2615'] in by_locus_strand.index.get_level_values(0) else None
if h3 is not None and {'sense', 'antisense'} <= set(h3.index):
    s, a = h3.loc['sense'], h3.loc['antisense']
    lines.append(f'hcp3 sense:antisense — all MAPQ {int(s.reads)}:{int(a.reads)}, '
                 f'MAPQ>={MAPQ_UNIQUE} {int(s.mapq_ge10)}:{int(a.mapq_ge10)}')
    if s.reads >= 10 and s.frac_mapq_ge10 < a.frac_mapq_ge10 - 0.3:
        lines.append('WARNING: the MAPQ filter removes sense reads at hcp3 far more than antisense reads; '
                     'the antisense dominance seen in the audit may be partly a filtering effect.')

summary = '\n'.join(lines)
print(summary)

reads[reads.old_tag.isin(PAIR)].to_csv(OUT / 'per_read_hcp2_hcp3.tsv', sep='\t', index=False)
by_locus.to_csv(OUT / 'summary_by_locus.tsv', sep='\t')
by_locus_strand.to_csv(OUT / 'summary_by_locus_orientation.tsv', sep='\t')
by_sample.to_csv(OUT / 'summary_by_sample.tsv', sep='\t')
identity.to_csv(OUT / 'sequence_identity.tsv', sep='\t', index=False)
diff_table.to_csv(OUT / 'differing_positions.tsv', sep='\t', index=False)
kmer.to_csv(OUT / 'kmer_uniqueness.tsv', sep='\t', index=False)
check.to_csv(OUT / 'audit_reproduction.tsv', sep='\t', index=False)
(OUT / 'summary.txt').write_text(summary + '\n', encoding='utf-8')
(OUT / 'run_manifest.json').write_text(json.dumps(dict(
    date=datetime.datetime.now().isoformat(timespec='seconds'),
    bams={k: str(v) for k, v in bams.items()}, fasta=str(fasta), gff=str(gff),
    mapq_unique=MAPQ_UNIQUE, flank=FLANK, thresholds=[SEPARATES, PARTIAL],
    versions=dict(pysam=pysam.__version__, biopython=Bio.__version__, pandas=pd.__version__,
                  python=sys.version.split()[0])), indent=2), encoding='utf-8')
print('\nSaved to', OUT)
for p in sorted(OUT.glob('*')):
    if p.is_file():
        print(f'  {p.name}  ({p.stat().st_size / 1024:.1f} KB)')
