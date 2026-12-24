import gzip
import json
import unittest
from io import BytesIO
from unittest.mock import patch
from zipfile import ZipFile

from enzyme_miner.literature_review import experimental_variant_sites, public_supplements
from enzyme_miner.mining_evaluation import integrated_rank, prediction_rows, save_reference_predictions, screen_candidates
from enzyme_miner.online_proteins import reference_examples, verify_reference_entry
from enzyme_miner.residues import mcsa_reference_accessions, mcsa_sites, prepare_sites
from enzyme_miner.site_comparison import chinese_site_evidence, compare_site_pair
from enzyme_miner.sources import QUERY_ONLY
from enzyme_miner.structures import Coordinates, EXPERIMENTAL_PDB, find_coordinates, pdbe_residue_mapping, sifts_chain


SEED = {"accession": "P01234", "name": "Reference enzyme", "sequence": "ACDEFGHIKLMN",
        "evidence": "A", "pubmed": ["123"], "pfam": ["PF00001"]}


class ReferenceScreeningTests(unittest.TestCase):
    def test_manual_site_comparison_reports_both_residues_and_local_geometry(self):
        reference = {"sequence": "ACDE"}
        candidate = {"sequence": "AKDE"}
        ref_model = Coordinates(tuple((name, (0,0,0), 90) for name in ("ALA", "CYS", "ASP", "GLU")), {}, (1,2,3,4))
        cand_model = Coordinates(tuple((name, (0,0,0), 90) for name in ("ALA", "LYS", "ASP", "GLU")), {}, (1,2,3,4))
        sites = [{"position": 2, "reference": "C"}]
        for distance_marks, expected in (("::::", "局部重合"), (".:..", "已对齐，邻近支撑不足"),
                                         ("....", "已对齐，局部距离偏大")):
            with self.subTest(distance_marks=distance_marks), patch(
                "enzyme_miner.site_comparison.compare_pair",
                return_value={"alignment_columns": ("ACDE", distance_marks, "AKDE")},
            ):
                item, = compare_site_pair("fixture", reference, candidate, ref_model, cand_model, sites)
                self.assertEqual((item["candidate_position"], item["candidate_residue"], item["status"]),
                                 (2, "K", expected))
        item, = compare_site_pair("fixture", reference, candidate, ref_model, None, sites)
        self.assertIn("结构坐标", item["status"])
        self.assertEqual(chinese_site_evidence({"position": 156, "reference": "E", "reported_residue": "K",
                                                "evidence": "UniProt 收录的位点实验。Loss of activity."}),
                         "第 156 位由谷氨酸换成赖氨酸后，实验记录活性丧失。")

    def test_structure_similarity_breaks_ties_after_reaction_evidence_and_performance(self):
        close = {"eligible": True, "tm_score": 0.85, "tm_reference": 0.85, "tm_candidate": 0.85,
                 "reference_input_fraction": 1.0, "candidate_input_fraction": 1.0}
        rows = [
            {"sequence_id": "weak", "accession": "weak", "evidence": "C",
             "performance": {"kcat": 2, "tm": 50, "solubility": 0.5}, "structure_alignment": close},
            {"sequence_id": "better", "accession": "better", "evidence": "C",
             "performance": {"kcat": 4, "tm": 50, "solubility": 0.5}},
            {"sequence_id": "tied", "accession": "tied", "evidence": "C",
             "performance": {"kcat": 4, "tm": 50, "solubility": 0.5}, "structure_alignment": close},
            {"sequence_id": "verified", "accession": "verified", "evidence": "A",
             "performance": {"kcat": 1, "tm": 50, "solubility": 0.5}},
        ]
        for row in rows:
            row["channels"] = ["annotation"] if row["evidence"] == "A" else ["ezhit"]
        result = integrated_rank(rows, {"ranking": []}, {"kcat": 2}, {})
        self.assertEqual([item["accession"] for item in result["ranking"]], ["verified", "tied", "better", "weak"])
        self.assertEqual([item["structure_similarity"] for item in result["ranking"]], [None, 0.85, None, 0.85])

    def test_example_predictions_survive_loading_separate_reference_copies(self):
        sequence_id = "exact-sequence"
        example = {**SEED, "sequence_id": sequence_id}
        submitted = json.loads(json.dumps([example, {**example, "sequence_id": "different-sequence"}]))
        values = {"kcat": 1.0, "tm": 50.0, "solubility": 0.8}
        evidence = {key: {"origin": "exploratory_baseline"} for key in values}

        def predict(rows, _weights, **_options):
            self.assertEqual([row["sequence_id"] for row in rows], [sequence_id])
            rows[0].update(performance=dict(values), performance_evidence=evidence,
                           prediction_status=dict.fromkeys(values, "predicted"))
            return {}

        with patch("enzyme_miner.mining_evaluation.predict_baselines", side_effect=predict):
            prediction_rows([], [example], {"smiles": "C>>O"}, None)
        for basis in ("provided", "database"):
            mining = {"reference_selection": {"basis": basis}}
            if basis == "provided":
                mining["submitted_reference_review"] = {"examples": submitted}
            save_reference_predictions(mining, [example])
            self.assertEqual(mining["reference_selection"]["proteins"][0]["performance"], values)
            self.assertEqual(mining["reference_selection"]["proteins"][0]["performance_evidence"], evidence)
        self.assertEqual(submitted[0]["performance"], values)
        self.assertNotIn("performance", submitted[1])

    def test_reference_selection_keeps_distinct_experimental_families(self):
        same = {**SEED, "accession": "P01235", "sequence": "ACDEFGHIKLMQ"}
        other = {**same, "accession": "P01236", "sequence": "ACDEFGHIKLMP", "pfam": ["PF00002"]}
        annotation = {**other, "accession": "P01237", "evidence": "B", "pfam": ["PF00003"]}
        self.assertEqual([row["accession"] for row in reference_examples([annotation, other, same, SEED])],
                         ["P01234", "P01236"])
        with patch("enzyme_miner.online_proteins.reference_entry", return_value=same):
            result = verify_reference_entry(SEED)
        self.assertEqual(result["reference_sequence_check"]["status"], "sequence_version_mismatch")
        self.assertEqual(result["sequence"], SEED["sequence"])

    def test_imports_only_explicit_single_variant_outcomes_into_site_rules(self):
        text = ("The P01234 D3A mutant abolished catalytic activity converting glucose to glucuronate. "
                "The P01234 E4A and F5A double mutant abolished catalytic activity. "
                "The P01234 G6A variant may reduce activity. The P01234 A4G mutant abolished catalytic activity.")
        sites = list(experimental_variant_sites(text, SEED, source="公开全文",
                                               sides=([{"glucose"}], [{"glucuronate"}])))
        self.assertEqual([(row["position"], row["mode"]) for row in sites], [(3, "retain")])
        paper = {"accession": "P01234", "status": "verified", "pmid": "123", "verified_sites": sites}
        step = {"rhea": [], "equation": "substrate -> product", "seed_records": [SEED]}
        with patch("enzyme_miner.residues.literature_search", return_value={"status": "ok", "papers": []}), \
                patch("enzyme_miner.residues.verify_papers", return_value=[paper]):
            prepared = prepare_sites(step, ("kcat",), False)
        self.assertEqual(prepared["references"][0]["sites"][0]["pmid"], "123")

    def test_mcsa_requires_reference_and_same_directed_reaction(self):
        step = {"rhea_direction_id": 1, "ec": ["1.1.1.1"],
                "rhea_participants": [[{"chebi": 1, "count": 1}], [{"chebi": 2, "count": 2}]]}
        reaction = {"compounds": [{"type": "reactant", "chebi_id": "1", "count": 1},
                                  {"type": "product", "chebi_id": "2", "count": 2}]}
        entry = {"mcsa_id": 5, "reference_uniprot_id": "P01234", "is_reference_uniprot_id": True,
                 "reaction": reaction, "residues": [{"residue_sequences": [
                     {"uniprot_id": "P01234", "is_reference": True, "resid": 3, "code": "Asp"},
                     {"uniprot_id": "P01234", "is_reference": False, "resid": 4, "code": "Glu"},
                 ]}]}
        with patch("enzyme_miner.residues.online_literature_text", return_value=json.dumps({"results": [entry]})):
            forward = mcsa_sites(SEED, step, QUERY_ONLY)
            reverse = mcsa_sites(SEED, {**step, "rhea_participants": step["rhea_participants"][::-1]}, QUERY_ONLY)
            references = mcsa_reference_accessions(step, QUERY_ONLY)
        self.assertEqual([(site["position"], site["mode"]) for site in forward], [(3, "prioritize")])
        self.assertEqual(reverse, [])
        self.assertEqual(references, ["P01234"])

    def test_literature_does_not_compare_or_filter_candidates_before_manual_selection(self):
        site = {"position": 3, "reference": "D", "mode": "retain"}
        literature = {"references": [{"accession": "P01234", "metric": "kcat", "sites": [site]}]}
        candidates = [{"accession": f"P0100{i}", "sequence_id": str(i), "length": 12,
                       "sequence": "ACAEFGHIKLMN", "channels": ["annotation"],
                       "source_records": {"annotation": [{"evidence": evidence, "exact_reaction_annotation": True}]}}
                      for i, evidence in enumerate(("B", "A"))]

        def structure_check(rows, refs, *, cached_only, fill_missing):
            self.assertTrue(cached_only)
            self.assertTrue(fill_missing)
            self.assertEqual(refs[0]["accession"], "P01234")
            for row in rows:
                self.assertNotIn("residue_screen", row)
                row["structure_status"] = "eligible"
            return {"status": "ok"}

        with patch("enzyme_miner.mining_evaluation.StructureSearch.score", side_effect=structure_check):
            retained, result = screen_candidates(candidates, [SEED], {}, ("kcat",), literature=literature)
        self.assertEqual([row["evidence"] for row in retained], ["B", "A"])
        self.assertEqual(result["sequence_site_comparisons"], 0)
        self.assertEqual(result["excluded"], [])

    def test_step_workflow_manual_mode_does_not_pass_sites_into_seed_screening(self):
        from enzyme_miner.pipeline import run

        step = {"id": "fixture", "role": "enzyme", "equation": "glucose -> glucose-6-phosphate", "label": "Fixture",
                "seed_records": [SEED], "rhea": [41732], "literature_site_screen": {"references": []}}
        with (patch("enzyme_miner.pipeline.step_source", return_value=("fixture", step)),
              patch("enzyme_miner.pipeline.retrieve", return_value=([], {})),
              patch("enzyme_miner.pipeline.mine_with_seeds", return_value=([], 0, None)) as mine,
              patch("enzyme_miner.pipeline.mapped_ec", return_value={})):
            result = run(step["equation"], resolved=("fixture", [step], "explicit_chain"), manual_site_review=True)
        self.assertIsNone(mine.call_args.args[5])
        self.assertIn("literature_site_screen", result["steps"][0])

    def test_sifts_maps_author_numbers_to_reference_positions(self):
        xml = '<entry xmlns="urn:sifts" dbAccessionId="1abc"><entity><segment><listResidue>' + "".join(
            f'<residue><crossRefDb dbSource="PDB" dbAccessionId="1abc" dbChainId="B" dbResNum="{50 + n}"/>'
            f'<crossRefDb dbSource="UniProt" dbAccessionId="P01234" dbResNum="{n}" dbResName="{aa}"/></residue>'
            for n, aa in enumerate("ACDE", 1)
        ) + '</listResidue></segment></entity></entry>'
        pdbe_residue_mapping.cache_clear()
        self.addCleanup(pdbe_residue_mapping.cache_clear)
        with patch("enzyme_miner.structures.public_payload", return_value=(gzip.compress(xml.encode()), "verified")):
            mappings, source = pdbe_residue_mapping("1ABC", QUERY_ONLY)
        chains = {"B": {str(n): (aa, (0, 0, 0), 20) for n, aa in enumerate(("ALA", "CYS", "ASP", "GLU"), 51)}}
        model = sifts_chain(chains, "ACDE", {}, ["P01234"], mappings, source)
        self.assertEqual(model.positions, (1, 2, 3, 4))
        self.assertEqual(model.source["residue_mapping"]["uniprot"], "P01234")

    def test_public_experimental_coordinates_override_cached_prediction(self):
        predicted = Coordinates((), {"type": "AlphaFold DB 预测结构"}, ())
        experimental = Coordinates((), {"type": EXPERIMENTAL_PDB}, ())
        with patch("enzyme_miner.structures.pdb_model", side_effect=[None, experimental]), \
                patch("enzyme_miner.structures.alphafold_model", return_value=predicted):
            result = find_coordinates({**SEED, "pdb": ["1ABC"]}, QUERY_ONLY)
        self.assertEqual(result.source["type"], EXPERIMENTAL_PDB)

    def test_supplement_archive_reads_text_and_ignores_images(self):
        buffer = BytesIO()
        with ZipFile(buffer, "w") as archive:
            archive.writestr("assays.tsv", "variant\tactivity\nD3A\t0")
            archive.writestr("figure.png", b"image")
        public_supplements.cache_clear()
        self.addCleanup(public_supplements.cache_clear)
        with patch("enzyme_miner.compatibility.inputs.pull_interactive", return_value=(buffer.getvalue(), {})) as pull:
            entries = public_supplements("PMC1234")
        self.assertEqual(entries, (("assays.tsv", "variant\tactivity\nD3A\t0"),))
        self.assertEqual(pull.call_args.kwargs["max_bytes"], 10_000_000)
