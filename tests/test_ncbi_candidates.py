"""Offline simulations for mixed-catalogue retrieval."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.parse import parse_qs, urlsplit

from enzyme_miner.ncbi_candidates import cds_records, collect_ncbi, fasta_records, search_routes, verify_query_translation
from enzyme_miner.pipeline import retrieve
from enzyme_miner.seeds import accession_job
from enzyme_miner.sources import digest, write_json


STEP = {"id": "reaction", "role": "core", "rhea": [58148], "ec": ["3.1.1.113"]}
SEQUENCE = "ACDEFGHIKLMNPQRSTVWY" * 3
VARIANT = "M" + SEQUENCE[1:]
OTHER = "V" + SEQUENCE[1:]


def uniprot_row(accession, name, sequence=SEQUENCE):
    return {"primaryAccession": accession, "entryType": "UniProtKB unreviewed (TrEMBL)",
            "sequence": {"value": sequence}, "organism": {"scientificName": "Bacillus sp."},
            "proteinDescription": {"recommendedName": {"fullName": {"value": name}}}}


def ncbi_row(sequence, channels, links=()):
    return {"sequence": sequence, "channels": channels, "links": list(links), "name": "hypothetical protein",
            "organism": "Bacillus sp.", "archive_provider": "protein"}


def write_snapshot(path, value):
    write_json(path, value)
    write_json(path.with_name(path.name + ".meta.json"), {"sha256": digest(path)})


class NCBICandidateTests(unittest.TestCase):
    def test_provider_can_remove_only_independently_verified_zero_clauses(self):
        suffix = " NOT txid10239[Organism:exp]"
        query = '("ethyl acetate"[Title] OR "acetate esterase"[Title])' + suffix
        result = {"querytranslation": '"acetate esterase"[Title]' + suffix, "count": "3"}
        accepted = verify_query_translation(query, result, lambda clause: 0 if "ethyl acetate" in clause else 1)
        self.assertTrue(accepted["query_translation_verified"])
        self.assertEqual(accepted["zero_match_clauses"], ['"ethyl acetate"[Title]'])
        rejected = verify_query_translation(query, result, lambda clause: 1)
        self.assertFalse(rejected["query_translation_verified"])
        altered = {**result, "querytranslation": '"acetate esterase"[All Fields]' + suffix}
        self.assertFalse(verify_query_translation(query, altered, lambda clause: 0)["query_translation_verified"])

    def test_seed_name_queries_include_unreviewed_and_synonyms(self):
        _, (_, (url,), _) = accession_job("ethyl acetate hydrolase")
        query, = parse_qs(urlsplit(url).query)["query"]
        self.assertNotIn("reviewed", query)
        self.assertIn('protein_name:"acetate esterase"', query)
        self.assertIn("ec:3.1.1.113", query)
        self.assertIn("cc_function:", query)
        self.assertIn('"ethyl acetate"[All Fields]', search_routes(STEP)["reaction"])

    def test_mapped_historical_variant_and_independent_candidate_survive_dedup(self):
        parent = uniprot_row("Q8KQK1", "hypothetical protein")
        link = {"uniprot": "Q8KQK1", "protein": "ABC12345.1", "status": "different_sequence",
                "sequence_origin": "NCBI Protein"}
        checkpoint = {
            "channels": {"name": {"complete": True}}, "search_complete": True, "mappings": [link],
            "candidates": {"ABC12345.1": ncbi_row(VARIANT, [], [link]),
                           "ABC12345.2": ncbi_row(SEQUENCE, ["name"]),
                           "WP_123456.1": ncbi_row(OTHER, ["ec"])},
        }
        with tempfile.TemporaryDirectory() as folder, patch("enzyme_miner.pipeline.RAW", Path(folder)):
            write_snapshot(Path(folder) / "fixture_reaction_catalogue.json",
                           {"results": [parent], "retrieval": {"complete": True, "total": 1}})
            write_snapshot(Path(folder) / "fixture_reaction_ncbi_retrieval.json", checkpoint)
            rows, receipt = retrieve("fixture", STEP, {}, .95, "")
        by_sequence = {row["sequence"]: row for row in rows}
        self.assertEqual(len(rows), 3)
        self.assertFalse(by_sequence[SEQUENCE]["reviewed"])
        self.assertEqual(by_sequence[SEQUENCE]["accession"], "Q8KQK1")
        self.assertIn("ABC12345.2", by_sequence[SEQUENCE]["exact_sequence_accessions"])
        self.assertNotIn("ABC12345.1", by_sequence[SEQUENCE]["exact_sequence_accessions"])
        self.assertEqual(by_sequence[VARIANT]["retrieval_evidence"][0]["ncbi_mappings"], [link])
        self.assertEqual(by_sequence[OTHER]["name"], "hypothetical protein")
        self.assertEqual(receipt["ncbi_unique_sequences_added"], 2)

    def test_resolves_links_with_canonical_sequence_and_records_failures(self):
        entry = uniprot_row("Q8KQK1", "esterase")
        entry["uniProtKBCrossReferences"] = [
            {"database": "EMBL", "id": "KR107000", "properties": [{"key": "ProteinId", "value": "ABC12345.1"}]},
            {"database": "RefSeq", "id": "WP_123456.1"},
            {"database": "RefSeq", "id": "WP_000001.1", "properties": [{"key": "NucleotideSequenceId", "value": "NC_123456.1"}]},
        ]
        def search(_query, _cache, **kwargs):
            return {}, {"complete": True}
        with tempfile.TemporaryDirectory() as folder, patch(
            "enzyme_miner.ncbi_candidates.search_proteins", side_effect=search
        ), patch(
            "enzyme_miner.ncbi_candidates.accession_batches",
            return_value=({"ABC12345.1": ncbi_row(VARIANT, [])},
                          {"WP_123456.1": {"reason": "requested_protein_version_not_returned"}}),
        ) as protein_lookup, patch(
            "enzyme_miner.ncbi_candidates.nucleotide_batches",
            return_value=({"KR107000.1": [{"accession": "ABC12345.1", "translation": VARIANT}],
                           "NC_123456.1": [{"accession": "WP_000001.1", "translation": SEQUENCE,
                                           "name": "uncharacterized", "organism": "Bacillus sp."}]}, {})
        ), patch("enzyme_miner.ncbi_candidates.archive_links", return_value=({}, {})):
            result = collect_ncbi(STEP, "", [entry], Path(folder))
        self.assertEqual(protein_lookup.call_args.args[0], {"ABC12345.1", "WP_123456.1", "WP_000001.1"})
        rows = {row["requested_protein"]: row for row in result["mappings"]}
        self.assertEqual(rows["ABC12345.1"]["status"], "different_sequence")
        self.assertEqual(rows["ABC12345.1"]["cds_comparison"], "same_translation")
        self.assertEqual(rows["WP_000001.1"]["sequence_origin"], "GenBank CDS translation")
        self.assertEqual(rows["WP_123456.1"]["status"], "protein_and_cds_unavailable")
        self.assertNotIn("WP_123456.1", result["candidates"])

    def test_fasta_and_genbank_preserve_verifiable_identifiers(self):
        fasta = b">sp|Q8KQK1.1|ESTZ test\nMAP*\n>pdb|1ABC|B Chain B\nMAP\n>ref|WP_123456.1| hypothetical protein [Bacillus]\nMAP\n"
        self.assertEqual(set(fasta_records(fasta)), {"Q8KQK1.1", "1ABC_B", "WP_123456.1"})
        xml = b"""<GBSet><GBSeq><GBSeq_accession-version>KR100001.1</GBSeq_accession-version>
        <GBSeq_feature-table><GBFeature><GBFeature_key>CDS</GBFeature_key>
        <GBFeature_quals><GBQualifier><GBQualifier_name>protein_id</GBQualifier_name>
        <GBQualifier_value>ABC12345.1</GBQualifier_value></GBQualifier>
        <GBQualifier><GBQualifier_name>translation</GBQualifier_name><GBQualifier_value>MAP</GBQualifier_value></GBQualifier>
        </GBFeature_quals></GBFeature></GBSeq_feature-table></GBSeq></GBSet>"""
        self.assertEqual(cds_records(xml)["KR100001.1"][0]["translation"], "MAP")
