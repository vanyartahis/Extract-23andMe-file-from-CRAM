# Extract1240k

Extracts the 1240k SNP panel from a CRAM file and saves it as a 23andMe-format text file.

## What you need
- Windows (64-bit)
- Your `.cram` file
- `1240k.snp` (6 columns, hg19 positions) (can be found here: https://dataverse.harvard.edu/file.xhtml?fileId=13994514&version=14.0)
- An internet connection on the first run, and several GB of free disk space

You can either **download the ready-made .exe** (option A) or **build it yourself** (option B).

## Option A: download and run (recommended)
1. Download `Extract1240k.exe` from the **Releases** section of this repository.
2. Create a folder and put `Extract1240k.exe` and `1240k.snp` in it. You can put your `.cram` (and `.crai`, if you have one) there too.
3. Follow the steps in **Use**.

## Option B: build the .exe yourself
1. Create a GitHub repository and upload `extract1240k.py` to its root.
2. Choose **Add file > Create new file**, name it `.github/workflows/build.yml`, paste the contents of `build.yml` and commit.
3. Open **Actions > Build exe > Run workflow**.
4. Wait for the green check mark, then open that run.
5. Under **Artifacts**, download `Extract1240k` and unzip it.
6. Put `Extract1240k.exe` in a folder with `1240k.snp`, then follow the steps in **Use**.

## Use
1. Open `Extract1240k.exe`.
2. Click **Browse** to select your `.cram` file, then your `1240k.snp` file.
3. Leave **Pseudo-haploid** ticked for low coverage (below 10x).
4. Leave **Add full Y-DNA and mtDNA** ticked to include them.
5. Click **Extract** and wait. The result is saved in the same folder as the `.cram`.

- The first run downloads the reference genome, which may take a while.
- A missing `.crai` index is created automatically; the CRAM must be coordinate-sorted and its folder writable.
- Supported references: GRCh37, hg19, hg38.

## Output
- `*_23andMe_pseudohaploid.txt`: one random read per SNP, so every genotype looks homozygous.
- `*_23andMe.txt` (box unticked): diploid calls, at least 3 reads per SNP. Unreliable for heterozygotes at low coverage.
- SNPs with no call are omitted. Sex is estimated from Y coverage.
- With **Add full Y-DNA and mtDNA** ticked, every covered position of the Y chromosome (males only, PAR excluded) and of the mtDNA is added, including positions matching the reference. The most frequent base is used; ties and uncovered positions are omitted. Custom IDs start with `i_`.
- The full Y can add millions of lines. Many upload sites may reject such a large file; untick the box for them.
- At low coverage many Y positions rest on a single read and can contain errors.
- mtDNA is added only if the CRAM uses the rCRS reference (16569 bp), as GRCh37 (hs37d5) and hg38 do.
- qpAdm / ADMIXTOOLS need EIGENSTRAT or PLINK files, which this program does not produce.

## Troubleshooting
| Problem | What to do |
|---|---|
| Chrome blocks the download | Press Ctrl+J and choose to keep the file, only if it comes from your own build or from someone you trust. |
| Windows warns about an unknown app | The .exe is unsigned. Choose **More info > Run anyway**, only if you trust its source. |
| `CERTIFICATE_VERIFY_FAILED` | Try another network; an antivirus or proxy may be interfering. |
| `MD5 checksum reference mismatch` | The CRAM was made with a different reference variant than the supported ones. |
| Indexing fails | Check that the CRAM is coordinate-sorted and the folder is writable. |

## Privacy
Your genetic data is processed locally and is not uploaded. The program only downloads reference files. Never commit CRAM or genotype files to GitHub.

## Limitations
- T2T references are not supported.
- Reference files are stored in `%LOCALAPPDATA%\Extract1240k`; you can delete that folder to free space.

Not suitable for medical or health interpretation.
