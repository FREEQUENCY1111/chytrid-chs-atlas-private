# Coordinate mapping summary

- Authoritative atlas IPG rows: **0** (`atlas.sqlite/ipg_mappings`).
- Gap-recovery inputs used: **2** local `Synchytrium endobioticum` genome+GFF pairs from prior workspaces, explicitly treated as non-authoritative.
- Candidates mapped with annotation-backed `protein_id` matches: **16/16**.
- Exact translated CDS match back to the authoritative protein sequence: **15/16**.
- Primary target rule: Primary target rule: exact protein_id match in local Synchytrium GFF, exact translated CDS match to the atlas protein preferred; ties would break by longest CDS span, then lexicographic genome accession.
