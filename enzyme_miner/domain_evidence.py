"""Local Pfam signatures and annotated domains for functional review."""

from .long_sequence import valid_protein_sequence


def annotated_domains(protein):
    """Keep database links distinct from coordinate-level annotations."""
    return [
        {"source": "UniProtKB", "type": row["type"], "description": row.get("description"),
         "location": row.get("location"), "evidence": row.get("evidences", [])}
        for row in protein.get("features", [])
        if row.get("type") in {"Domain", "Region"} and row.get("description")
        and (row["type"] == "Domain" or "catalytic" in row["description"].casefold())
    ]


def scan_pfam(candidates, profile_paths):
    """Scan full sequences against supplied Pfam profiles at their gathering thresholds."""
    import pyhmmer

    alphabet = pyhmmer.easel.Alphabet.amino()
    profiles = []
    for path in profile_paths:
        with pyhmmer.plan7.HMMFile(path) as handle:
            profiles.extend(handle)
    if not profiles:
        raise ValueError("No Pfam HMM profiles supplied")
    sequences = []
    for accession, sequence in candidates.items():
        if not valid_protein_sequence(sequence):
            raise ValueError(f"Invalid protein sequence for {accession}")
        sequences.append(pyhmmer.easel.TextSequence(name=accession.encode("utf-8"), sequence=sequence).digitize(alphabet))
    grouped = {}
    for query, hits in zip(candidates, pyhmmer.hmmer.hmmscan(sequences, profiles, cpus=1, bit_cutoffs="gathering"), strict=True):
        grouped[query] = [
            {"source": "Pfam/HMMER", "profile": str(hit.accession, "ascii") if isinstance(hit.accession, bytes) else hit.accession,
             "start": domain.alignment.target_from, "end": domain.alignment.target_to,
             "profile_start": domain.alignment.hmm_from, "profile_end": domain.alignment.hmm_to,
             "profile_coverage": (domain.alignment.hmm_to - domain.alignment.hmm_from + 1) / domain.alignment.hmm_length,
             "protein_coverage": (domain.alignment.target_to - domain.alignment.target_from + 1)
                                 / domain.alignment.target_length,
             "bitscore": domain.score, "independent_evalue": domain.i_evalue}
            for hit in hits if hit.included for domain in hit.domains if domain.included
        ]
    return grouped
