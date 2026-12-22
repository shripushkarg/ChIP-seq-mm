#!/usr/bin/env python
"""Simulate a tiny genome with known binding sites, and check the peaks.

  make_toy_data.py DIR          write reference, reads, config and truth.bed
  make_toy_data.py DIR --check  compare the called peaks in DIR/results with truth.bed
"""
import argparse
import gzip
import random
from pathlib import Path

ASSAY = "chip"  # chip: single-end with input; cutnrun: paired with IgG; atac: paired, no control
CONTIGS = {"chr1": 300000, "chr2": 200000, "chrM": 5000}
READ = 50
COMP = str.maketrans("ACGT", "TGCA")


def layout():
    if ASSAY == "chip":
        return {"IP_rep1": "CTL_rep1", "CTL_rep1": "", "IP_rep2": "CTL_rep2", "CTL_rep2": ""}
    if ASSAY == "cutnrun":
        return {"target_rep1": "IgG", "target_rep2": "IgG", "IgG": ""}
    return {"atac_rep1": None, "atac_rep2": None}


def make(out):
    rng = random.Random(5)
    out.mkdir(parents=True, exist_ok=True)
    ref = {c: "".join(rng.choices("ACGT", k=n)) for c, n in CONTIGS.items()}
    (out / "genome.fa").write_text("".join(f">{c}\n{s}\n" for c, s in ref.items()))
    nuclear = [c for c in CONTIGS if c != "chrM"]
    peaks = [(c, p) for c in nuclear for p in range(10000, CONTIGS[c] - 10000, 12500)]
    (out / "truth.bed").write_text("".join(f"{c}\t{p - 100}\t{p + 100}\n" for c, p in peaks))
    gtf = []
    for i, (c, p) in enumerate(peaks):
        tag = f'gene_id "G{i}"; transcript_id "G{i}.1"; gene_name "Gene{i}";'
        for kind in ("gene", "transcript", "exon"):
            gtf.append(f"{c}\ttoy\t{kind}\t{p + 1}\t{p + 2000}\t.\t+\t.\t{tag}")
    (out / "genes.gtf").write_text("\n".join(gtf) + "\n")

    paired = ASSAY != "chip"
    background, per_peak = (15000, 150) if ASSAY == "chip" else (15000, 120)
    rows = []
    for name, control in layout().items():
        is_control = control == ""
        frags = []
        for _ in range(background):
            c = rng.choices(list(CONTIGS), weights=[300, 200, 20])[0]
            size = rng.randint(120, 260)
            frags.append((c, rng.randrange(CONTIGS[c] - size), size))
        if not is_control:
            for c, p in peaks:
                for _ in range(per_peak):
                    size = rng.randint(60, 200) if paired else rng.randint(150, 250)
                    frags.append((c, int(rng.gauss(p, 40)) - size // 2, size))
        rng.shuffle(frags)
        files = [out / f"{name}_R{i}.fastq.gz" for i in ((1, 2) if paired else (1,))]
        handles = [gzip.open(f, "wt") for f in files]
        for n, (c, s, size) in enumerate(frags):
            seq = ref[c][s:s + size]
            ends = [seq[:READ], seq[-READ:].translate(COMP)[::-1]]
            if rng.random() < 0.5:
                ends.reverse()
            for h, read in zip(handles, ends):
                h.write(f"@{name}{n}\n{read}\n+\n{'I' * READ}\n")
        for h in handles:
            h.close()
        rows.append(",".join([name, *map(str, files)] + ([] if control is None else [control])))
    header = {"chip": "sample,fastq,control", "cutnrun": "sample,R1,R2,control", "atac": "sample,R1,R2"}[ASSAY]
    (out / "samples.csv").write_text(header + "\n" + "\n".join(rows) + "\n")
    (out / "blacklist.bed").write_text(f"{peaks[0][0]}\t{peaks[0][1] - 1000}\t{peaks[0][1] + 1000}\n")
    (out / "config.yaml").write_text(f"""samples: {out}/samples.csv
outdir: {out}/results
genome: {{fasta: {out}/genome.fa, gtf: {out}/genes.gtf, effective_size: 500000}}
mito_contig: chrM
blacklist: {out}/blacklist.bed
qvalue: 0.01
min_replicates: 2
fragment_length: 200
correlation_bin: 1000
motifs: false
""")


def check(out):
    read = lambda f: [(c, int(s), int(e)) for c, s, e in (l.split("\t")[:3] for l in f.read_text().splitlines())]
    truth = read(out / "truth.bed")
    names = [n for n, c in layout().items() if c] if ASSAY == "cutnrun" else ["reproducible"]
    hit = lambda a, b: a[0] == b[0] and a[1] < b[2] and b[1] < a[2]
    for name in names:
        called = read(out / "results/peaks" / (f"{name}.narrowPeak" if ASSAY == "cutnrun" else f"{name}.bed"))
        assert not any(hit(p, truth[0]) for p in called), "blacklisted peak was not removed"
        found = sum(any(hit(t, p) for p in called) for t in truth[1:])
        false = sum(not any(hit(t, p) for t in truth) for p in called)
        print(f"{name}: {found}/{len(truth) - 1} true sites, {false} false peaks, blacklisted site removed")
        assert found >= 0.95 * (len(truth) - 1) and false <= 2


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dir", type=Path)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    (check if a.check else make)(a.dir.resolve())
