# Contributing

Two people own this repository and both have write access. The rules below keep
the history readable and make it obvious who did what.

## One-time setup per machine

```bash
git clone git@github.com:MiaoShengdi/cross-axis-MR.git
cd cross-axis-MR

git config user.name  "Yang Liu"                    # or your own name
git config user.email "202530191299@hunnu.edu.cn"    # must match your GitHub account
```

Use the email verified on your GitHub account. An unverified email still records
the commit, but GitHub will not link it to your profile.

## Everyday loop

Work on a branch, open a pull request, let the other person glance at it. Even a
one-line fix goes through a branch: it keeps `main` runnable at all times.

```bash
git switch -c fix/coloc-window     # branch name: type/short-description
# ... edit, run the affected script ...
git add R/05_coloc.R
git commit -m "05: clamp the window on the regional median position"
git push -u origin fix/coloc-window
```

Then open the pull request on GitHub and ask the other maintainer for a review.
Squash-merge, and delete the branch.

## What belongs in a commit

- **Code only.** `02_results/`, `03_figures/`, `data/raw/` and the filtered
  outcome files are git-ignored. Results travel with the manuscript, not with the
  repository.
- **No absolute paths.** Scripts resolve everything from `getwd()`; a commit that
  hard-codes `E:/...` will be rejected in review.
- **No credentials.** GWAS access tokens, API keys and `.Renviron` never go in.
- **One change per commit.** A commit that fixes a bug and re-styles a file is
  two commits.

## Before you push

1. `Rscript tests/smoke.R` — checks the shared estimators and the phenotype
   definitions. It takes a second and catches most merge damage.
2. If you touched a script numbered above 03, re-run that script and the one
   after it; the pipeline is strictly sequential.
3. If you changed a number that appears in the manuscript, re-run
   `R/11_number_ledger.R` and update the text from the ledger, not the other way
   round.

## Style

Base R plus `data.table`, two-space indent, `<-` for assignment, one script per
step, and a header block naming the input and output files. Comments explain why
a choice was made; the code already says what it does.

Variable names: `b`/`se` for log-odds effects, `OR` for odds ratios, `pheno` for
the FinnGen endpoint code, `axis` for the organ grouping, `id.exposure` for the
taxon entry (211 entries, 197 unique names — the difference matters and is
documented in `data/README.md`).

## Reporting a problem

Open an issue with the script name, the R version from
`02_results/session_info.txt`, and the first lines of the error. If the problem is
in the manuscript rather than the code, mail the corresponding author instead.
