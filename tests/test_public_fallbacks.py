import hashlib
from http.client import IncompleteRead
import unittest
from unittest.mock import MagicMock, Mock, patch
from urllib.error import HTTPError, URLError

from enzyme_miner.activity import pubchem_reactant
from enzyme_miner.compatibility.inputs import pull_interactive
from enzyme_miner.multichannel import plan_agent_target, frozen_annotation_retrieval
from enzyme_miner.online_proteins import merge_reaction_candidates
from enzyme_miner.reactions import match_catalog
from enzyme_miner.sources import QUERY_ONLY
from enzyme_miner.structures import StructureSearch


class PublicFallbackTests(unittest.TestCase):
    def test_direct_retry_does_not_reuse_the_proxy_tunnel(self):
        url = "https://alphafold.ebi.ac.uk/api/prediction/P10249"
        proxy = "http://proxy.example:3128"
        for error in (URLError("proxy timed out"), HTTPError(url, 403, "proxy error", {}, None), IncompleteRead(b"{}")):
            def failed_through_proxy(request, **kwargs):
                request.set_proxy("proxy.example:3128", "http")
                raise error

            proxy_opener = Mock(open=Mock(side_effect=failed_through_proxy))
            direct_opener = MagicMock()
            direct_opener.open.return_value.__enter__.return_value.read.return_value = b"[]"
            with (self.subTest(error=error),
                  patch("enzyme_miner.compatibility.inputs.direct_routes", {}),
                  patch("enzyme_miner.compatibility.inputs.https_proxy", return_value=proxy),
                  patch("enzyme_miner.compatibility.inputs.build_opener", side_effect=[proxy_opener, direct_opener])):
                self.assertEqual(pull_interactive(url, "application/json")[0], b"[]")
                request = direct_opener.open.call_args.args[0]
                self.assertEqual(request.host, "alphafold.ebi.ac.uk")
                self.assertIsNone(request._tunnel_host)

    def test_a_new_rhea_direction_uses_the_provider_mapping_and_orients_participants(self):
        master, forward, reverse, both = (900001, 900004, 900008, 900010)
        catalogue = {master: ("acetate = acetyl phosphate", "EC:2.7.2.1",
                              [(1, {"acetate", "chebi:30089"})],
                              [(1, {"acetyl phosphate", "chebi:22191"})])}
        remote = {"master": master, "directions": (forward, reverse, both), "ec": ["2.7.2.1"],
                  "source": "Rhea query"}
        _, (step,), _ = match_catalog("acetyl phosphate -> acetate", "online", catalog=catalogue,
                                      direction_lookup=lambda number: remote)
        self.assertEqual(step["rhea_direction_id"], reverse)
        self.assertEqual(step["opposite_rhea_id"], forward)
        self.assertEqual(step["rhea_participants"][0], [{"count": 1, "chebi": 22191, "name": "acetyl phosphate"}])

    def test_chemistry_missing_from_the_index_can_resume_the_normal_retrieval_plan(self):
        plan = ("rhea_11353", [{"rhea": [11352], "rhea_url": "https://www.rhea-db.org/rhea/11353",
                               "ec": ["2.7.2.1"], "equation": "acetate => acetyl phosphate"}], "rhea_match")
        reaction = {"record": {"rhea": 11353, "master": 11352, "opposite": 11354, "bidirectional": 11355,
                               "direction": "LR"}, "hydrolysis_orientation_applied": False,
                    "reaction_smiles": "CC(=O)[O-]>>CC(=O)OP(=O)([O-])[O-]",
                    "source_reaction_smiles": "CC(=O)[O-]>>CC(=O)OP(=O)([O-])[O-]",
                    "structure_source": "rhea_chebi_query"}
        with (patch("enzyme_miner.drfp_index.resolve_query", side_effect=ValueError),
              patch("enzyme_miner.drfp_catalogue.resolve_catalogued_query", return_value=None),
              patch("enzyme_miner.online_reactions.reaction_structure", return_value=reaction) as lookup):
            _, target = plan_agent_target("RHEA:11353", "", {"reactions": []}, {},
                                          {"targets": {}, "protein_library_query": "unused"}, lambda _: plan,
                                          strict=True, reaction_lookup_online=True)
        lookup.assert_called_once_with(plan[1][0])
        self.assertEqual(target["blocked_channels"], {})
        self.assertEqual(target["index_query"], reaction["reaction_smiles"])

    def test_online_annotation_is_merged_without_changing_the_frozen_library(self):
        step = {"rhea": [11352], "ec": ["2.7.2.1"]}
        library = {"proteins": {}}
        sequence = "ACDE"
        checksum = hashlib.sha256(sequence.encode()).hexdigest()
        row = {"accession": "P01234", "sequence": sequence, "sequence_sha256": checksum, "reviewed": False,
               "exact_reaction_annotation": True, "evidence": "C", "pubmed": [],
               "retrieval_evidence": [{"scope": "live_reaction_query"}]}
        with (patch("enzyme_miner.multichannel.annotation_index", return_value={}),
              patch("enzyme_miner.multichannel.annotation_links", return_value=[])):
            result = frozen_annotation_retrieval(
                {"annotation_plan": ("reaction", [step], "rhea_match"), "annotation_species": ""},
                library, {"sha256": "fixture"}, None, public_lookup=lambda: ([row], {"status": "complete"}))
        self.assertEqual(result["candidates"][0]["sequence"], sequence)
        self.assertEqual(result["candidates"][0]["sequence_id"], checksum)
        self.assertEqual(result["interactive_sequences_outside_frozen_library"], 1)
        self.assertEqual(library["proteins"], {})

    def test_dedup_retains_accessions_and_preserves_different_versions(self):
        local = {"sequence": "ACDE", "accession": "P01234", "retrieval_evidence": []}
        equivalent = {"sequence": "ACDE", "accession": "WP_000000001.1", "retrieval_evidence": [{"source": "NCBI"}]}
        different = {"sequence": "ACDF", "accession": "P01234", "sequence_version": 2,
                     "sequence_sha256": "unused", "retrieval_evidence": [{"source": "UniProt"}]}
        rows = merge_reaction_candidates([local], [equivalent, different])
        self.assertEqual(rows[0]["exact_sequence_accessions"], [equivalent["accession"]])
        self.assertEqual(rows[1]["accession"], "P01234.2")
        self.assertNotEqual(rows[0]["sequence"], rows[1]["sequence"])

    def test_pubchem_fallback_reads_only_one_public_response(self):
        response = b'{"PropertyTable":{"Properties":[{"CID":176,"Title":"Acetic acid","SMILES":"CC(=O)O"}]}}'
        with (patch("enzyme_miner.activity.verified_snapshot", return_value=None),
              patch("enzyme_miner.compatibility.inputs.pull_interactive", return_value=(response, {})) as public,
              patch("enzyme_miner.activity.fetch") as download):
            result = pubchem_reactant("acetic acid", QUERY_ONLY)
        self.assertEqual(result["pubchem_cid"], 176)
        public.assert_called_once()
        download.assert_not_called()

    def test_structure_lookup_rechecks_new_sequences_and_previous_local_only_misses(self):
        search = StructureSearch(QUERY_ONLY)
        protein = {"accession": "P01234", "sequence": "ACDE"}
        with patch("enzyme_miner.structures.find_coordinates", return_value=None) as lookup:
            search.find([protein], local_only=True)
            search.find([protein])
            search.find([protein])
            search.find([{**protein, "sequence": "ACDF"}])
        self.assertEqual([call.args[1] for call in lookup.call_args_list], [False, QUERY_ONLY, QUERY_ONLY])
        self.assertEqual(lookup.call_args.args[0]["sequence"], "ACDF")
