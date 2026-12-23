# Downloading the three inputs

Run these **on the cluster**, on a login node, which has internet access. That
avoids `scp`-ing a 25 MB alignment. One command per file.

Pick a directory and set it once. The default follows the lab's storage layout;
set `GCNYC` in the environment first to put it somewhere else.

```bash
GCNYC="${GCNYC:-/n/holylfs05/LABS/grad_lab/Users/$USER/gcnyc_params}"
```

```bash
mkdir -p "$GCNYC/inputs"
```

## 1. Reference genome, from NCBI

```bash
curl -sS --fail -A "substitution-param-estimation/1.0" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_011035.1&rettype=fasta&retmode=text" -o "$GCNYC/inputs/reference_NC_011035.1.fasta"
```

## 2. SNP alignment, from GC_NYC

```bash
curl -sS --fail -L "https://raw.githubusercontent.com/gradlab/GC_NYC/master/data/gubbins/2019-01-23_nyc_metadataComplete.filtered_polymorphic_sites.fasta" -o "$GCNYC/inputs/2019-01-23_nyc_metadataComplete.filtered_polymorphic_sites.fasta"
```

## 3. Published tree, from GC_NYC

```bash
curl -sS --fail -L "https://raw.githubusercontent.com/gradlab/GC_NYC/master/data/gubbins/2019-01-23_nyc_metadataComplete.final_tree.tre" -o "$GCNYC/inputs/2019-01-23_nyc_metadataComplete.final_tree.tre"
```

## 4. Verify

```bash
shasum -a 256 "$GCNYC/inputs/reference_NC_011035.1.fasta" "$GCNYC/inputs/2019-01-23_nyc_metadataComplete.filtered_polymorphic_sites.fasta" "$GCNYC/inputs/2019-01-23_nyc_metadataComplete.final_tree.tre"
```

The first 32 characters of each must match. These were recorded 2026-12-20 from
a verified download, and the driver script checks them again before it runs:

| file | bytes | sha256 (first 32) |
|---|---|---|
| `reference_NC_011035.1.fasta` | 2,263,977 | `601f9e894c6b6b078b6e06a3a980b9d8` |
| `...filtered_polymorphic_sites.fasta` | 24,735,672 | `f5166311d1c0f33686e3eeaa227c467d` |
| `...final_tree.tre` | 28,641 | `04a09c3c981cf755b3c0127f9cee49cd` |

If a hash does not match, stop. It means the upstream file changed, or the
download was truncated. Do not proceed with a file that fails this check.

---

## What these files are

- **`reference_NC_011035.1.fasta`** — *N. gonorrhoeae* NCCP11945 chromosome,
  2,232,025 bp. The mapping reference named in the Mortimer et al. methods.
  Used only to count genome-wide A/C/G/T.
- **`...filtered_polymorphic_sites.fasta`** — 897 taxa x 27,112 sites, the
  post-Gubbins nonrecombinant SNP alignment. 897 and 27,112 both match the
  paper's methods exactly, which is how we know it is the alignment behind the
  published phylogeny.
- **`...final_tree.tre`** — the matching topology, held fixed during the fit.

## The constant-site counts, already computed

Running `count_constant_sites.py` on these two files locally on 2026-12-20 gave:

```
reference length : 2,232,025        A 524,969  C 578,577  G 590,256  T 538,223
variable columns : 27,112           A   3,914  C   9,777  G   9,478  T   3,943
constant sites   : 2,204,913        A 521,055  C 568,800  G 580,778  T 534,280
```

So `-fconst 521055,568800,580778,534280`. The driver recomputes this rather
than hardcoding it, so the number in the manifest always matches the files
actually used. It takes about 2.5 seconds.

GC content comes out at 52.4%, which is right for *N. gonorrhoeae* — a cheap
sanity check that the reference downloaded correctly.
