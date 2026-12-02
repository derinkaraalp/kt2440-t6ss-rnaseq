# KT2440 T6SS — K2/K3 ifade analizi

*Pseudomonas putida* KT2440'ın K2 ve K3 T6SS kümelerinin halka açık RNA-seq verilerinde nasıl
ifade edildiğini inceleyen çalışma (Sevilla Erasmus stajının devamı). Projenin tam özeti ve
çalışma kuralları `CLAUDE.md`'de; sıradaki iş `docs/TASKS.md`'de.

## Claude Code ortamı (bir kez ayarlanır)

claude.ai/code'da oturumun kullandığı ortamın (environment) ayarlarında:

1. **Network access:** *Limited* kalsın, *Allow package managers* işaretli olsun.
   *Allowed domains* kutusuna şu üç satırı ekle (ENA'dan FASTQ, NCBI'dan genom indirmek için):
   ```
   ftp.sra.ebi.ac.uk
   www.ebi.ac.uk
   ftp.ncbi.nlm.nih.gov
   ```
2. **Environment variables** (uzun hizalama komutlarının yarıda kesilmemesi için):
   ```
   BASH_DEFAULT_TIMEOUT_MS=2400000
   BASH_MAX_TIMEOUT_MS=3600000
   ```

Araçlar (bowtie2, samtools, featureCounts, fastp, PyDESeq2) her oturumda
`setup/cloud_setup.sh` ile birkaç dakikada kurulur; Claude bunu kendisi çalıştırır.

## Bir görevi başlatmak

claude.ai/code'da bu depoyu seçip şunu yaz:

> CLAUDE.md ve docs/TASKS.md'yi oku, aktif görevi yap. Bitince sonuçları commit'le ve bana
> Türkçe özetle.

## Klasörler

| Klasör | İçerik |
|---|---|
| `config/` | Örnek listeleri; 59 T6SS geni ve önceki sonuçlar (`t6ss_targets.tsv`) |
| `pipeline/` | İndirme → fastp → Bowtie2 → featureCounts → PyDESeq2 → özet |
| `results/` | Sonuç tabloları ve `SUMMARY.md` (FASTQ/BAM depoya girmez) |
| `notebooks/` | Colab'da çalışan not defterleri (Drive'daki BAM'lerle) |
| `tests/` | Sentetik veriyle uçtan uca test: `bash tests/run_test.sh` |

## Colab not defteri

`notebooks/hcp2_hcp3_mappability_GSE333645.ipynb`, GSE333645 BAM'leri Drive'da olduğu için
Colab'da çalıştırılır. Çıktıları (`summary.txt`, PNG) `results/GSE333645/` altına eklenir.
