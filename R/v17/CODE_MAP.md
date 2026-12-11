# v17 revision scripts

This folder documents the scripts used for the third-round revision (v17, 12 December 2026). They are the exact scripts used in the working manuscript tree, not a standalone pipeline. Paths are resolved relative to the project root (`cross_axis_MR`), which is two levels above this folder.

## What each script does

- `make_fig3_full.py` — rebuilds Figure 3 from `02_results/matrix_Z.csv`: the 4 × 4 axis-correlation heat map, 10,000 axis-label permutations, nested-pair correlation strata, the 11 endpoint-set D estimates with bootstrap intervals, and the within-minus-between panel. Writes `200_revision_round9/Figure3_rebuilt.png` at 300 dpi.
- `fix_fig4c2.py` — replaces the Figure 4C subtitle with “PP.H4 at p12 = 1e-5; BF43 in Table S11” and embeds the revised figure into the English v17 DOCX.
- `update_supp.py` — builds `Supplementary_Tables_S1-S13_v17.xlsx`: adds `id.exposure` to S2, the 12-spectrum/seven-pair and 13-label/six-pair models to S5, fixes the S6 threshold label, adds the corrected BF43 column and S11b, completes S12 to 24/24, and updates S0.
- `update_strobe.py` — updates the STROBE-MR checklist to v17 (items 9b, 10a, 11, 12a/b, 13, 14, 15, 16, 17).
- `build_response.py` — builds the Chinese point-by-point response to the third-round comments.
- `build_v17_en.py`, `build_v17_cn.py` — assemble the English and Chinese v17 DOCX files from the v15 DOCX by paragraph replacement and figure-blob replacement. These require the manuscript files under `BRR_v15_投稿版/` and write to `BRR_v17_第三轮修订版/`.
- `trim_v17.py` — compresses the English main text to 3,960 words (Sections 1–5, figure legends excluded) by replacing the longest methods/results/discussion paragraphs without changing numbers.
- `fix_auth3.py`, `fix_count2.py`, `fix_ci.py` — final layout fixes: rebuild the four author-contribution lines in the Frontiers order, synchronise the word count in the English/Chinese/response files, and align the 16-phenotype upper confidence limit with Figure 3D.
- `repl_fig3.py` — replaces the Figure 3 image part (`rId10`) in both v17 DOCX files with the regenerated 300-dpi PNG.
- `boot_d2.py` — recomputes the all-endpoint D and its 5,000-replicate taxon bootstrap interval from `02_results/matrix_Z.csv`; used to align the text CI (0.057–0.132) with Figure 3D.
- `fix_pb.py`, `restore70.py` — small post-assembly fixes: remove page breaks and restore the reverse-MR paragraph after a paragraph-clearing bug.

## Reproducibility notes

- Figure 3 is reproducible from `02_results/matrix_Z.csv`; no external download is needed.
- The BF43 correction uses the (Q − 1) term: `BF43 = (PP.H4/PP.H3) / [p12/(p1*p2*(Q-1))]`.
- The random-variant baseline uses 1,500 variants with MAF 5–95%, ≥100 kb spacing, MHC excluded, complete FinnGen summary statistics for all 18 endpoints, 5,000 SNP bootstrap resamples and 10,000 axis-label permutations.
- `update_supp.py` and `update_strobe.py` expect the v15 source files in `BRR_v15_投稿版/`; they do not modify those source files.
