# Release checklist

This repository is released in **two stages**. The reason is specific to this project: the
replication pipeline runs on public data and is documented well enough that someone could point
it at another city's records and have results in an afternoon. That is excellent for
credibility and a real liability for priority while the paper is under review.

---

## Stage 1 — now (private repo, or public with figures only)

**Private is the default and the safe choice while the paper is under double-blind review.**

A public GitHub repository carrying your name, containing figures that match the submitted
manuscript, is a de-anonymization route — the same issue as the companion paper. If you do make
this repo public before the first decision:

- [ ] do **not** include the manuscript text
- [ ] do **not** use the exact submitted title in the repo description
- [ ] figures and tables alone are much harder to search on than prose

Contents at this stage:

- [x] `README.md`
- [x] `CITATION.cff`
- [x] `LICENSE`
- [x] `.gitignore`
- [x] `figures/`
- [ ] `tables/` — copy the CSVs from your `outputs_v12/tables/` run
- [x] `docs/data-provenance.md`

**Held back:** the notebook, `make_figs.py`, LaTeX source, the diagnostic addenda.

---

## Stage 2 — on journal acceptance

ILR Review's data policy expects material to be available six months after publication. By
acceptance your priority is locked, so there is no longer a reason to hold anything back.

- [ ] Push the full replication notebook
- [ ] Push `make_figs.py` and the figure-generation pipeline
- [ ] Push the LaTeX source of the accepted version
- [ ] Push the diagnostic addenda
- [ ] Update `README.md`: replace "Under review" with the full journal citation
- [ ] Update `CITATION.cff`: change `preferred-citation` from `report` to `article`, add
      journal name, volume, issue, pages, DOI
- [ ] Fill in your ORCID in `CITATION.cff` (uncomment the line)
- [ ] Flip the repository to **public**
- [ ] Tag a release: `git tag -a v1.0-published -m "Version accepted at [journal]" && git push --tags`
- [ ] **Mint a Zenodo DOI** (see below)
- [ ] Add the Zenodo DOI badge to `README.md`
- [ ] Add the GitHub link to your SSRN abstract page
- [ ] Add the GitHub and Zenodo links to your CV

---

## Minting a Zenodo DOI

A Zenodo DOI makes the repository citable in its own right, and it survives the repository
being deleted or renamed. Data editors at economics journals increasingly expect one.

1. Go to **zenodo.org** and sign in **with GitHub**
2. Go to your Zenodo profile → **GitHub** tab
3. Find `anchored-at-the-floor` in the list and flip the toggle to **ON**
   (the repo must already be public for it to appear)
4. Back on GitHub: **Releases → Create a new release**
   - Tag: `v1.0-published`
   - Title: `Accepted version`
   - Publish
5. Zenodo picks up the release automatically within a few minutes and mints a DOI
6. Copy the DOI badge markdown from Zenodo into the top of `README.md`

Zenodo reads `CITATION.cff` for the metadata, so the author name, affiliation, title and
license are filled in for you — which is why that file is worth getting right now.

---

## Ongoing hygiene

- [ ] Never commit `*.parquet`, `tlc_raw/`, `clean_cache/` — the `.gitignore` handles this,
      but check `git status` before your first push
- [ ] Commit the notebook **with its outputs**. Normally one strips outputs, but here the
      outputs are the evidence that the pipeline ran on 413 million trips
- [ ] Repository should stay well under 100 MB. If it approaches that, something large got
      committed by mistake — check with `git count-objects -vH`
