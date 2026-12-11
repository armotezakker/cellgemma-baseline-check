"""Download the public inputs. Usage: python scripts/download.py vcc norman extras"""
import pathlib
import sys
import urllib.request

RAW = pathlib.Path(__file__).resolve().parents[1] / "data" / "raw"
VCC = "https://storage.googleapis.com/arc-institute-virtual-cell-atlas/virtual-cell-challenge/2025"
NORMAN = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl"
CG = "https://huggingface.co/google/cellgemma-e4b/resolve/main"
FILES = {
    "vcc": [(f"{VCC}/test/adata_Test.h5ad", "vcc"), (f"{VCC}/train/adata_Training.h5ad", "vcc")],
    "norman": [(f"{NORMAN}/GSE133344_filtered_{f}.gz", "norman")
               for f in ("matrix.mtx", "barcodes.tsv", "genes.tsv", "cell_identities.csv")],
    "extras": [(f"{CG}/kg_sentences.json", ""), (f"{CG}/decoders/vcc/mean_delta_global.json", "vcc_decoder"),
               (f"{CG}/decoders/norman/mean_delta_global.json", "norman_decoder"),
               ("https://huggingface.co/ingenix/cellgemma-reproduction/resolve/main/splits/cellgemma_splits.json",
                "estimated_splits")],
}

for name in sys.argv[1:]:
    for url, folder in FILES[name]:
        out = RAW / folder / url.rsplit("/", 1)[1]
        out.parent.mkdir(parents=True, exist_ok=True)
        if out.exists():
            print("have", out)
            continue
        print("get", url)
        tmp = out.with_suffix(out.suffix + ".part")
        urllib.request.urlretrieve(url, tmp)
        tmp.rename(out)
