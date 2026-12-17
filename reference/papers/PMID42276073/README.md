# Paper records for PMID 42276073 (PMC13267859)

Anerillas et al., *Molecular Cell* 2026. This folder holds the bibliographic records and the download
receipt (`receipt.tsv`: URL, HTTP status, bytes, SHA-256, UTC time) for every request that was made,
including the ones that failed.

The full text is **not** redistributed here. The free copy in PMC is an author manuscript without an open
licence, so `PMC13267859.efetch.xml` and the plain-text conversion `PMC13267859.text.md` are left out of the
repository. To recreate them, run:

```sh
bash code/02b_fetch_paper_pmc.sh
```

and compare the SHA-256 of `PMC13267859.efetch.xml` with the value recorded in `receipt.tsv`.
`validation/v4_validate_paper_quotes.py` uses the local XML when it is present and skips that step otherwise.
