"""Download the public dataset used in this project.

Dataset: GEO series GSE183904, "Single-cell atlas of lineage states, tumor
microenvironment and subtype specific expression programs in gastric cancer"
(Kumar V, Ramnarayanan K, Sundar R, et al. Cancer Discovery 2022;12(3):670-691,
PMID 34642171). 10x Genomics single-cell RNA-seq, raw UMI counts, one CSV per sample
(genes in rows, cells in columns).

This project uses the six patients who have both a primary tumor sample and a
matched normal sample with at least 2,000 cells each (12 samples). The
patient-to-sample table is in the GEO series summary and repeated in SAMPLES below.

The script also downloads the NCBI RefSeq gene annotation for the human genome
(GRCh38.p14, about 57 MB). Step 6 uses it to place genes along the chromosomes.

Run from the repository root:  python data/download_data.py
"""
import hashlib
import tarfile
import urllib.request
from pathlib import Path

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183904/suppl/GSE183904_RAW.tar"
MD5 = "1fd111830d5099e97c3e60a041602374"
TAR = Path("data/GSE183904_RAW.tar")
OUT = Path("data/raw")

GTF_URL = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/"
           "GCF_000001405.40_GRCh38.p14_genomic.gtf.gz")
GTF_MD5 = "2731786ddd3c6ab9d9b535971db9538e"
GTF = Path("data/GRCh38_refseq_genes.gtf.gz")

# patient: (primary tumor sample, matched normal sample)
SAMPLES = {
    "NGCII518": ("sample2", "sample1"),
    "NGCII520": ("sample5", "sample4"),
    "NGCII521": ("sample7", "sample6"),
    "NGCII512": ("sample26", "sample25"),
    "NGCII514": ("sample24", "sample23"),
    "NGCII525": ("sample10", "sample9"),
}


def main():
    if not TAR.exists():
        print(f"downloading {URL} (about 330 MB)")
        urllib.request.urlretrieve(URL, TAR)
    md5 = hashlib.md5(TAR.read_bytes()).hexdigest()
    assert md5 == MD5, f"unexpected file contents: md5 {md5}"

    wanted = {s for pair in SAMPLES.values() for s in pair}
    OUT.mkdir(parents=True, exist_ok=True)
    with tarfile.open(TAR) as tar:
        for member in tar.getmembers():
            sample = member.name.split("_")[1].split(".")[0]      # GSM5573467_sample2.csv.gz -> sample2
            if sample in wanted:
                member.name = f"{sample}.csv.gz"
                tar.extract(member, OUT)
    print(f"extracted {len(list(OUT.glob('*.csv.gz')))} samples to {OUT}/")

    if not GTF.exists():
        print(f"downloading {GTF_URL} (about 57 MB)")
        urllib.request.urlretrieve(GTF_URL, GTF)
    md5 = hashlib.md5(GTF.read_bytes()).hexdigest()
    assert md5 == GTF_MD5, f"unexpected gene annotation file: md5 {md5}"
    print(f"gene annotation ready at {GTF}")


if __name__ == "__main__":
    main()
