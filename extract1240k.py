"""Extract 1240k panel genotypes from a CRAM file (hg19/GRCh37 or hg38)."""
import collections
import gzip
import os
import queue
import random
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import tkinter as tk
import urllib.request
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath"
# GRCh37 (1000 Genomes) and hg19 (UCSC) share coordinates, but chromosome 3 differs
B37_URL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/"
           "phase2_reference_assembly_sequence/hs37d5.fa.gz")
B37_CHR3_M5 = "fdfd811849cc2fadebc929bb925902e5"
CHR1 = {249250621: "hg19", 248956422: "hg38"}
CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]
SNP_CODES = {"23": "X", "24": "Y"}
COMP = str.maketrans("ACGT", "TGCA")
MIN_DP = 3  # below this depth the genotype is treated as missing
CACHE = Path(os.environ.get("LOCALAPPDATA", Path.home())) / "Extract1240k"
MT_NAMES = ("MT", "chrM", "chrMT", "M")
MT_LENGTH = 16569  # rCRS, the numbering used by 23andMe
Y_PAR = ((10001, 2649520), (59034050, 59363566))
NOWIN = getattr(subprocess, "CREATE_NO_WINDOW", 0)


def tool(name):
    base = Path(getattr(sys, "_MEIPASS", Path(__file__).parent))
    local = base / "bin" / (name + ".exe")
    found = str(local) if local.exists() else shutil.which(name)
    if not found:
        raise RuntimeError(f"Missing program: {name}")
    return found


def run(args):
    r = subprocess.run(args, capture_output=True, text=True, errors="replace",
                       creationflags=NOWIN)
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return r.stdout


def download(url, dest, log):
    if dest.exists():
        return dest
    log(f"Downloading {dest.name} (first time only, this may take a while)...")
    part = dest.with_name(dest.name + ".part")
    urllib.request.urlretrieve(url, part)
    part.replace(dest)
    return dest


def read_header(cram):
    lengths, md5 = {}, {}
    for line in run([tool("htsfile"), "-h", cram]).splitlines():
        if line.startswith("@SQ"):
            f = dict(x.split(":", 1) for x in line.split("\t")[1:])
            lengths[f["SN"]] = int(f["LN"])
            md5[f["SN"]] = f.get("M5", "").lower()
    pref = "chr" if "chr1" in lengths else ""
    build = CHR1.get(lengths.get(pref + "1"))
    if not build:
        raise RuntimeError("Unrecognised reference genome (neither hg19 nor hg38).")
    b37 = md5.get(pref + "3") == B37_CHR3_M5
    return build, pref, lengths, b37


def get_reference(build, pref, b37, mt, log):
    """FASTA with chromosomes 1-22, X, Y and MT, named as in the CRAM."""
    source = "hs37d5" if b37 else build
    fasta = CACHE / f"{source}_{pref or 'nochr'}_{mt or 'noMT'}.fa"
    if fasta.exists():
        return fasta
    url = B37_URL if b37 else f"{UCSC}/{build}/bigZips/{build}.fa.gz"
    gz = download(url, CACHE / f"{source}.fa.gz", log)
    log("Preparing the reference genome...")
    wanted = {("" if b37 else "chr") + c: pref + c for c in CHROMS}
    if mt:
        wanted["MT" if b37 else "chrM"] = mt
    part = fasta.with_name(fasta.name + ".part")
    keep = False
    with gzip.open(gz, "rt") as src, open(part, "w", newline="\n") as out:
        for line in src:
            if line.startswith(">"):
                name = line[1:].split()[0]
                keep = name in wanted
                if keep:
                    out.write(f">{wanted[name]}\n")
            elif keep:
                out.write(line)
    part.replace(fasta)
    return fasta


def read_fasta(path):
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    yield name, "".join(chunks)
                name, chunks = line[1:].strip(), []
            else:
                chunks.append(line.strip())
    if name:
        yield name, "".join(chunks)


def read_snps(path):
    snps = []
    with open(path) as f:
        for line in f:
            x = line.split()
            if not x:
                continue
            if len(x) < 6:
                raise RuntimeError("The .snp file must have 6 columns.")
            snps.append((x[0], SNP_CODES.get(x[1], x[1]), x[2], int(x[3]),
                         x[4].upper(), x[5].upper()))
    return snps


def map_positions(snps, build, pref, log):
    """For each SNP: (chromosome, position, reverse_strand) or None."""
    lift = None
    if build == "hg38":
        from pyliftover import LiftOver
        chain = download(f"{UCSC}/hg19/liftOver/hg19ToHg38.over.chain.gz",
                         CACHE / "hg19ToHg38.over.chain.gz", log)
        log("Converting positions from hg19 to hg38...")
        lift = LiftOver(str(chain))
    result = []
    for _, chrom, _, pos, _, _ in snps:
        item = None
        if chrom in CHROMS:
            if lift is None:
                item = (pref + chrom, pos, False)
            else:
                hit = lift.convert_coordinate("chr" + chrom, pos - 1)
                if hit and hit[0][0] == "chr" + chrom:
                    item = (pref + chrom, hit[0][1] + 1, hit[0][2] == "-")
        result.append(item)
    return result


def pileup_bases(column, ref):
    """Bases in a samtools mpileup column (without indels and markers)."""
    column = re.sub(r"\^.|\$", "", column)
    bases, i = [], 0
    while i < len(column):
        c = column[i]
        if c in "+-":
            n = re.match(r"\d+", column[i + 1:]).group()
            i += 1 + len(n) + int(n)
            continue
        if c in ".,":
            bases.append(ref)
        elif c.upper() in "ACGT":
            bases.append(c.upper())
        i += 1
    return bases


def call_haploid(cram, fasta, chrom, sites, tmp, rng):
    """One random read per site: yields (position, two identical letters)."""
    bed = Path(tmp) / "sites.bed"
    with open(bed, "w", newline="\n") as f:
        for pos in sorted(sites):
            f.write(f"{chrom}\t{pos - 1}\t{pos}\n")
    out = Path(tmp) / "pileup.txt"
    run([tool("samtools"), "mpileup", "-B", "-q", "30", "-Q", "30", "-r", chrom,
         "-l", str(bed), "-f", str(fasta), "-o", str(out), cram])
    with open(out) as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            pos = int(x[1])
            if pos not in sites:
                continue
            _, a1, a2, ref, _ = sites[pos]
            bases = [b for b in pileup_bases(x[4], ref) if b in (a1, a2)]
            if bases:
                yield pos, rng.choice(bases) * 2


def consensus(cram, fasta, chrom, ref_seq, tmp):
    """Every covered position of a haploid chromosome: yields (position, base).

    The most frequent base wins; ties are left out.
    """
    with open(Path(tmp) / "consensus.err", "w+") as err:
        p = subprocess.Popen(
            [tool("samtools"), "mpileup", "-B", "-q", "30", "-Q", "30", "-r", chrom,
             "-f", str(fasta), cram],
            stdout=subprocess.PIPE, stderr=err, text=True, creationflags=NOWIN)
        for line in p.stdout:
            x = line.rstrip("\n").split("\t")
            pos = int(x[1])
            ref = ref_seq[pos - 1].upper()
            top = collections.Counter(pileup_bases(x[4], ref)).most_common(2)
            if top and (len(top) == 1 or top[0][1] > top[1][1]):
                yield pos, top[0][0]
        if p.wait():
            err.seek(0)
            raise RuntimeError(err.read()[-1500:])


def y_rows(cram, fasta, chrom, ref_seq, tmp, build, ids, log):
    """Full Y chromosome in GRCh37 positions, without the PAR regions."""
    lift = None
    if build == "hg38":
        from pyliftover import LiftOver
        chain = download(f"{UCSC}/hg38/liftOver/hg38ToHg19.over.chain.gz",
                         CACHE / "hg38ToHg19.over.chain.gz", log)
        lift = LiftOver(str(chain))
    for pos, base in consensus(cram, fasta, chrom, ref_seq, tmp):
        if lift:
            hit = lift.convert_coordinate("chrY", pos - 1)
            if not hit or hit[0][0] != "chrY":
                continue
            pos = hit[0][1] + 1
            if hit[0][2] == "-":
                base = base.translate(COMP)
        if any(start <= pos <= end for start, end in Y_PAR):
            continue
        yield ids.get(pos, f"i_Y_{pos}"), "Y", pos, base


def extract(cram, snp_file, log, haploid=True, full=True):
    CACHE.mkdir(parents=True, exist_ok=True)
    if not (Path(cram + ".crai").exists() or Path(cram).with_suffix(".crai").exists()):
        log("Creating the .crai index (this may take several minutes)...")
        part = cram + ".crai.part"
        run([tool("samtools"), "index", "-o", part, cram])
        os.replace(part, cram + ".crai")

    build, pref, contigs, b37 = read_header(cram)
    log(f"The CRAM is aligned to {'GRCh37' if b37 else build}.")
    snps = read_snps(snp_file)
    mapped = map_positions(snps, build, pref, log)
    mt = next((n for n in MT_NAMES if n in contigs), None)
    fasta = get_reference(build, pref, b37, mt, log)

    wanted = {}
    for i, m in enumerate(mapped):
        if m:
            wanted.setdefault(m[0], []).append(i)

    letters = ["--"] * len(snps)
    rng = random.Random(1240)  # same file, same result

    with tempfile.TemporaryDirectory() as tmp:
        for chrom, seq in read_fasta(fasta):
            if chrom not in wanted or chrom not in contigs:
                continue
            log(f"Chromosome {chrom}...")
            sites = {}
            for i in wanted[chrom]:
                _, pos, flip = mapped[i]
                a1, a2 = snps[i][4], snps[i][5]
                if flip:
                    a1, a2 = a1.translate(COMP), a2.translate(COMP)
                ref = seq[pos - 1:pos].upper()
                if ref in (a1, a2):
                    sites[pos] = (i, a1, a2, ref, a2 if ref == a1 else a1)
            if not sites:
                continue

            if haploid:
                for pos, pair in call_haploid(cram, fasta, chrom, sites, tmp, rng):
                    i = sites[pos][0]
                    letters[i] = pair.translate(COMP) if mapped[i][2] else pair
                continue

            tsv = Path(tmp) / "sites.tsv"
            with open(tsv, "w", newline="\n") as f:
                for pos in sorted(sites):
                    _, _, _, ref, alt = sites[pos]
                    f.write(f"{chrom}\t{pos}\t{ref},{alt}\n")
            run([tool("bgzip"), "-f", str(tsv)])
            tsv_gz = str(tsv) + ".gz"
            run([tool("tabix"), "-f", "-s1", "-b2", "-e2", tsv_gz])

            bcf = tool("bcftools")
            cmds = [
                [bcf, "mpileup", "-f", str(fasta), "-r", chrom, "-T", tsv_gz,
                 "-q", "30", "-Q", "20", "-a", "FORMAT/DP", "-Ou", cram],
                [bcf, "call", "-m", "-C", "alleles", "-T", tsv_gz, "-Ou"],
                [bcf, "query", "-f", "%POS[\t%TGT\t%DP]\n"],
            ]
            procs, errors = [], []
            prev = None
            for n, cmd in enumerate(cmds):
                err = open(Path(tmp) / f"err{n}.txt", "w+")
                errors.append(err)
                p = subprocess.Popen(cmd, stdin=prev, stdout=subprocess.PIPE,
                                     stderr=err, creationflags=NOWIN)
                if prev:
                    prev.close()
                prev = p.stdout
                procs.append(p)

            for raw in prev:
                fields = raw.decode().rstrip().split("\t")
                if len(fields) < 3 or int(fields[0]) not in sites:
                    continue
                i, a1, a2, _, _ = sites[int(fields[0])]
                gt = fields[1].replace("|", "/").split("/")
                dp = int(fields[2]) if fields[2].isdigit() else 0
                if dp < MIN_DP or len(gt) != 2 or any(g not in (a1, a2) for g in gt):
                    continue
                pair = "".join(gt)
                letters[i] = pair.translate(COMP) if mapped[i][2] else pair

            failed = [p.wait() for p in procs]
            message = ""
            for err in errors:
                err.seek(0)
                message += err.read()[-700:]
                err.close()
            if any(failed):
                raise RuntimeError(message)

    sex_sites = [i for i, s in enumerate(snps) if s[1] == "Y"]
    auto = [i for i, s in enumerate(snps) if s[1] not in ("X", "Y")]

    def called(indices):
        return sum(letters[i] != "--" for i in indices) / max(len(indices), 1)

    # compared with the autosomes, so it also works at low coverage
    male = called(sex_sites) > 0.1 * called(auto)

    rows = []
    for s, g in zip(snps, letters):
        rsid, chrom, pos = s[0], s[1], s[3]
        if g == "--" or (chrom == "Y" and (full or not male)):
            continue
        # in males, X (outside the PAR regions) and Y have a single letter
        par = chrom == "X" and (60001 <= pos <= 2699520
                                or 154931044 <= pos <= 155260560)
        if male and chrom in ("X", "Y") and not par:
            if g[0] != g[1]:
                continue
            g = g[0]
        else:
            g = "".join(sorted(g))
        rows.append((CHROMS.index(chrom), pos, rsid, chrom, g))
    if not rows and not full:
        raise RuntimeError("No genotypes extracted: check your files.")

    out = Path(cram).with_name(Path(cram).stem
                                + ("_23andMe_pseudohaploid.txt" if haploid else "_23andMe.txt"))
    with open(out, "w", newline="\r\n") as f:
        f.write("# 23andMe format file, GRCh37/hg19 positions, + strand\n")
        if haploid:
            f.write("# Pseudo-haploid genotypes: one random read per SNP\n")
        f.write("# rsid\tchromosome\tposition\tgenotype\n")
        for _, pos, rsid, chrom, g in sorted(rows):
            f.write(f"{rsid}\t{chrom}\t{pos}\t{g}\n")
        total = len(rows)
        if full:
            total += write_full(f, cram, fasta, build, pref, contigs, mt,
                                snps, male, log)
    log(f"Done: {total:,} lines written. File saved: {out}")


def write_full(f, cram, fasta, build, pref, contigs, mt, snps, male, log):
    """Append the whole Y (males only) and the whole mtDNA to the output."""
    y = pref + "Y"
    counts = {"Y": 0, "MT": 0}
    ids = {s[3]: s[0] for s in snps if s[1] == "Y"}
    use_y = male and y in contigs
    use_mt = mt is not None and contigs[mt] == MT_LENGTH
    if not male:
        log("No Y chromosome detected: Y-DNA not added.")
    if not use_mt:
        log("mtDNA not added: the CRAM does not use the rCRS reference (16569 bp).")
    with tempfile.TemporaryDirectory() as tmp:
        seqs = {n: q for n, q in read_fasta(fasta)
                if (use_y and n == y) or (use_mt and n == mt)}
        if use_mt and len(seqs.get(mt, "")) != MT_LENGTH:
            use_mt = False
            log("mtDNA not added: the downloaded reference has a different mtDNA.")
        if use_y:
            log("Reading the whole Y chromosome (this takes a while)...")
            for rsid, chrom, pos, g in y_rows(cram, fasta, y, seqs[y], tmp,
                                              build, ids, log):
                f.write(f"{rsid}\t{chrom}\t{pos}\t{g}\n")
                counts["Y"] += 1
        if use_mt:
            log("Reading the whole mtDNA...")
            for pos, base in consensus(cram, fasta, mt, seqs[mt], tmp):
                f.write(f"i_MT_{pos}\tMT\t{pos}\t{base}\n")
                counts["MT"] += 1
    log(f"Y positions: {counts['Y']:,}; mtDNA positions: {counts['MT']:,} "
        f"of {MT_LENGTH:,}.")
    return counts["Y"] + counts["MT"]


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Extract 1240k from CRAM - version 7")
        self.resizable(False, False)
        self.messages = queue.Queue()
        self.cram = tk.StringVar()
        self.snp = tk.StringVar()
        self.row(0, ".cram file", self.cram, "*.cram")
        self.row(1, ".snp file", self.snp, "*.snp")
        self.haploid = tk.BooleanVar(value=True)
        ttk.Checkbutton(self, text="Pseudo-haploid (recommended below 10x)",
                        variable=self.haploid).grid(row=2, column=0, columnspan=2,
                                                    padx=8, sticky="w")
        self.full = tk.BooleanVar(value=True)
        ttk.Checkbutton(self, text="Add full Y-DNA and mtDNA (large file)",
                        variable=self.full).grid(row=3, column=0, columnspan=2,
                                                 padx=8, sticky="w")
        self.button = ttk.Button(self, text="Extract", command=self.start)
        self.button.grid(row=2, column=2, pady=6)
        self.bar = ttk.Progressbar(self, mode="indeterminate")
        self.bar.grid(row=4, column=0, columnspan=3, sticky="ew", padx=8)
        self.box = tk.Text(self, width=80, height=12, state="disabled")
        self.box.grid(row=5, column=0, columnspan=3, padx=8, pady=8)
        self.after(200, self.poll)

    def row(self, n, label, var, pattern):
        ttk.Label(self, text=label).grid(row=n, column=0, padx=8, pady=4, sticky="w")
        ttk.Entry(self, textvariable=var, width=65).grid(row=n, column=1)

        def browse():
            path = filedialog.askopenfilename(filetypes=[(pattern, pattern)])
            if path:
                var.set(path)

        ttk.Button(self, text="Browse", command=browse).grid(row=n, column=2, padx=8)

    def start(self):
        cram, snp = self.cram.get(), self.snp.get()
        if not (os.path.isfile(cram) and os.path.isfile(snp)):
            messagebox.showerror("Error", "Select the .cram file and the .snp file.")
            return
        self.button.config(state="disabled")
        self.bar.start()

        haploid = self.haploid.get()
        full = self.full.get()

        def work():
            try:
                extract(cram, snp, lambda m: self.messages.put(("log", m)), haploid, full)
                self.messages.put(("end", "Extraction complete."))
            except Exception as e:
                self.messages.put(("error", str(e)))

        threading.Thread(target=work, daemon=True).start()

    def poll(self):
        while not self.messages.empty():
            kind, text = self.messages.get()
            self.box.config(state="normal")
            self.box.insert("end", text + "\n")
            self.box.see("end")
            self.box.config(state="disabled")
            if kind != "log":
                self.bar.stop()
                self.button.config(state="normal")
                show = messagebox.showinfo if kind == "end" else messagebox.showerror
                show("Extract 1240k", text)
        self.after(200, self.poll)


if __name__ == "__main__":
    import truststore
    truststore.inject_into_ssl()  # verify certificates the way Windows does
    App().mainloop()
