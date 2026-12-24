import json
import unittest
from io import BytesIO
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
from urllib.error import HTTPError

from enzyme_miner.af3 import cached_prediction, predict_missing
from enzyme_miner.esmfold import predict as predict_esmfold
from enzyme_miner.review import METRICS, rank_group
from enzyme_miner.sources import QUERY_ONLY
from enzyme_miner.structures import (
    AMINO_ACIDS, Coordinates, StructureSearch, alphafold_model, compare_fragments, compare_pair, coordinate_mapping, find_coordinates,
    full_length_structure_score, match_chain, parse_detailed_alignment, read_cif_chains, swiss_coordinates,
)
from enzyme_miner.swiss import Project, coordinates_url, project_models
from enzyme_miner.template_model import Template, reconstruct_region


class StructureTests(unittest.TestCase):
    def test_structure_similarity_rescales_the_two_tm_scores_independently(self):
        alignment = {"tm_reference": 0.8, "tm_candidate": 0.9,
                     "reference_input_fraction": 0.9, "candidate_input_fraction": 0.5,
                     "reference_coverage": 0.45, "candidate_coverage": 0.45}
        self.assertAlmostEqual(full_length_structure_score(alignment), 0.45)
        # This fixture's best local TM-score does not describe its full sequence.
        archived = {"tm_reference": 0.2184, "tm_candidate": 0.3494, "partial": True,
                    "reference_structure": {"coordinate_coverage": 162 / 165},
                    "candidate_structure": {"coordinate_coverage": 77 / 164, "confidence_filtered_fragment": True}}
        self.assertAlmostEqual(full_length_structure_score(archived), 0.3494 * 77 / 164)
        self.assertIsNone(full_length_structure_score({**archived, "template_dependent": True}))
        self.assertIsNone(full_length_structure_score(None))

    def test_structure_lookup_distinguishes_low_confidence_from_database_misses(self):
        protein = {"accession": "P27550", "sequence": "A" * 64}
        filename = "AF-P27550-F1-model_v6.pdb"
        entry = {"uniprotSequence": protein["sequence"], "entryId": "AF-P27550-F1",
                 "pdbUrl": f"https://alphafold.ebi.ac.uk/files/{filename}"}
        pdb = "\n".join(f"ATOM  {i:5d}  CA  ALA A{i:4d}    {i:8.3f}  11.000  10.000  1.00 67.56           C"
                        for i in range(1, 65)).encode()

        def query(url, _accept):
            if "mappings" in url:
                raise HTTPError(url, 404, "not found", None, BytesIO())
            return (pdb if url.endswith(".pdb") else json.dumps([entry]).encode()), {}

        attempts = []
        with (TemporaryDirectory() as temp, patch("enzyme_miner.structures.RAW", Path(temp)),
              patch("enzyme_miner.structures.cached_prediction", return_value=None),
              patch("enzyme_miner.compatibility.inputs.pull_interactive", side_effect=query)):
            self.assertIsNone(find_coordinates(protein, QUERY_ONLY, reference_sources={}, attempts=attempts))
        self.assertEqual([(row["source"], row["status"]) for row in attempts],
                         [("PDBe", "no_records"), ("AlphaFold DB", "low_confidence"), ("AlphaFold 3 缓存", "not_cached"),
                          ("本地模板模型", "not_cached")])
        self.assertEqual((attempts[1]["usable_residues"], attempts[1]["sequence_length"], attempts[1]["max_plddt"]),
                         (0, 64, 67.56))

    def test_exact_match_does_not_relabel_a_nearby_experimental_chain(self):
        sequence = "".join(Random(7).choices("ACDEFGHIKLMNPQRSTVWY", k=80))
        names = {symbol: name for name, symbol in AMINO_ACIDS.items() if name not in {"MSE", "KCX"}}
        mutated = sequence[:34] + ("A" if sequence[34] != "A" else "G") + sequence[35:]
        residues = {index: (names[symbol], (index, 0, 0), 1) for index, symbol in enumerate(mutated, 1)}
        self.assertIsNotNone(match_chain({"A": residues}, sequence, {}, False))
        diagnosis = {}
        self.assertIsNone(match_chain({"A": residues}, sequence, {}, False, require_exact=True, diagnosis=diagnosis))
        self.assertEqual(diagnosis["status"], "sequence_mismatch")

    def test_alphafold_lookup_reports_unavailable_source_separately_from_missing_record(self):
        with TemporaryDirectory() as temp, patch("enzyme_miner.structures.RAW", Path(temp)):
            for error, expected in [(OSError("timeout"), "source_unavailable"),
                                    (HTTPError("https://example.com", 404, "missing", None, BytesIO()), "no_records")]:
                diagnosis = {}
                with patch("enzyme_miner.compatibility.inputs.pull_interactive", side_effect=error):
                    self.assertIsNone(alphafold_model("P27550", "A", QUERY_ONLY, diagnosis=diagnosis))
                self.assertEqual(diagnosis["status"], expected)

    def test_online_model_checks_sequence_and_keeps_structure_responses_in_memory(self):
        name = "AF-P27550-F1-model_v6.pdb"
        api = json.dumps([{"uniprotSequence": "A", "entryId": "AF-P27550-F1",
                           "pdbUrl": f"https://alphafold.ebi.ac.uk/files/{name}"}]).encode()
        pdb = b"ATOM      1  CA  ALA A   1      12.000  11.000  10.000  1.00 90.00           C\n"
        with TemporaryDirectory() as directory, patch("enzyme_miner.structures.RAW", Path(directory)), \
                patch("enzyme_miner.structures.fetch") as download, \
                patch("enzyme_miner.compatibility.inputs.pull", side_effect=[(api, {}), (pdb, {}), (api, {})]) as query:
            model = alphafold_model("P27550", "A", QUERY_ONLY)
            self.assertEqual(model.positions, (1,))
            self.assertIsNone(alphafold_model("P27550", "C", QUERY_ONLY))
            self.assertEqual(list(Path(directory).iterdir()), [])
        self.assertEqual(query.call_count, 3)
        download.assert_not_called()

    def test_alphafold_keeps_confident_coordinates_when_full_coverage_fails(self):
        chain = {str(index + 1): ("ALA", (float(index), 0.0, 0.0), 85 if index < 60 else 42)
                 for index in range(100)}
        sequence = "A" * 100
        self.assertIsNone(match_chain({"A": chain}, sequence, {}, predicted=True))
        fragment = match_chain({"A": chain}, sequence, {}, predicted=True, allow_partial=True)
        self.assertEqual(fragment.positions, tuple(range(1, 61)))
        self.assertEqual(fragment.source["coordinate_coverage"], 0.6)
        self.assertTrue(fragment.source["partial"])

    def test_esmfold_checks_length_and_reuses_recorded_coordinates(self):
        coordinates = b"ATOM      1  CA  ALA A   1      12.000  11.000  10.000  1.00 90.00           C\n"
        with TemporaryDirectory() as directory, patch("enzyme_miner.esmfold.RAW", Path(directory)), \
                patch("enzyme_miner.esmfold.build_opener",
                      return_value=SimpleNamespace(open=lambda request, timeout: BytesIO(coordinates))) as server:
            self.assertEqual(predict_esmfold("A" * 401, sync=True), (None, "too_long"))
            predicted, status = predict_esmfold("ACDE", sync=True)
            self.assertEqual(status, "available")
            self.assertEqual(predicted[0].read_bytes(), coordinates)
            self.assertEqual(predict_esmfold("ACDE", sync=False)[0], predicted)
            server.assert_called_once()

    def test_reference_checks_pdbe_before_predicted_structures(self):
        reference = {"sequence": "ACDE", "accession": "P00330", "pdb": []}
        discovery = {}
        experimental = object()
        with patch("enzyme_miner.structures.pdbe_structures", return_value=(["4W6Z"], "ok")) as pdbe, \
                patch("enzyme_miner.structures.pdb_model", return_value=experimental) as pdb, \
                patch("enzyme_miner.structures.alphafold_model") as alphafold:
            self.assertIs(find_coordinates(reference, True, reference_sources=discovery), experimental)
        pdbe.assert_called_once_with("P00330", True)
        pdb.assert_called_once_with("4W6Z", "ACDE", True)
        alphafold.assert_not_called()
        self.assertEqual(discovery, {"pdb_cross_references": "no_records", "pdbe": "matched"})

    def test_candidate_checks_pdb_cross_references_beyond_first_three(self):
        candidate = {"sequence": "ACDE", "accession": "P00330", "pdb": ["1ABC", "2ABC", "3ABC", "4ABC"]}
        experimental = object()
        with patch("enzyme_miner.structures.pdb_model", side_effect=[None, None, None, experimental]) as pdb, \
                patch("enzyme_miner.structures.alphafold_model") as alphafold:
            self.assertIs(find_coordinates(candidate, False), experimental)
        self.assertEqual([call.args[0] for call in pdb.call_args_list], candidate["pdb"])
        alphafold.assert_not_called()

    def test_swiss_model_submits_all_sequences_before_polling_and_reuses_completed_jobs(self):
        models = [{"coordinates_url": "/models/example.pdb", "qmean_disco_global": 0.8}]
        sequences = ["ACDE", "FGHI", "ACDE"]

        def respond(path, token, data=None):
            reply = {"project_id": data["target_sequences"][0]} if data else {"status": "COMPLETED", "models": models}
            return json.dumps(reply)

        with TemporaryDirectory() as temp, patch("enzyme_miner.swiss.RAW", Path(temp)), \
                patch.dict("os.environ", {"ENZYME_MINER_SWISSMODEL_TOKEN": "test-token"}), \
                patch("enzyme_miner.swiss.authenticated_request", side_effect=respond) as request:
            online = project_models(sequences, sync=True)
            offline = project_models(sequences, sync=False)
            self.assertEqual(online, offline)
            self.assertEqual({key: row.models for key, row in online.items()}, {key: tuple(models) for key in sequences})
            self.assertEqual([call.args[0] for call in request.call_args_list[:2]], ["/automodel", "/automodel"])
            self.assertEqual(request.call_count, 4)
        self.assertIsNone(coordinates_url("https://example.com/coordinates.pdb"))

    def test_swiss_model_resumes_pending_job_without_resubmission(self):
        replies = [{"project_id": "example"}, {"status": "RUNNING"}, {"status": "COMPLETED", "models": []}]
        with TemporaryDirectory() as temp, patch("enzyme_miner.swiss.RAW", Path(temp)), \
                patch.dict("os.environ", {"ENZYME_MINER_SWISSMODEL_TOKEN": "test-token"}), \
                patch("enzyme_miner.swiss.POLL_WINDOW", 0), \
                patch("enzyme_miner.swiss.authenticated_request",
                      side_effect=[json.dumps(reply) for reply in replies]) as request:
            self.assertEqual(project_models(["ACDE"], True)["ACDE"].status, "pending")
            self.assertEqual(project_models(["ACDE"], False)["ACDE"].status, "pending")
            self.assertEqual(project_models(["ACDE"], True)["ACDE"].status, "completed")
            self.assertEqual([call.args[0] for call in request.call_args_list],
                             ["/automodel", "/project/example/models/summary/", "/project/example/models/summary/"])

    def test_structure_acquisition_continues_without_aligner_or_reference(self):
        candidates = [{"accession": "P00330", "sequence": "ACDE", "evidence": "C"},
                      {"accession": "P06150", "sequence": "FGHI", "evidence": "C"}]
        with TemporaryDirectory() as temp, patch("enzyme_miner.structures.aligner_path", return_value=None), \
                patch("enzyme_miner.structures.find_coordinates", return_value=None), \
                patch("enzyme_miner.structures.predict_missing", return_value="not_configured"), \
                patch("enzyme_miner.structures.af3_coordinates", return_value=None), \
                patch("enzyme_miner.structures.swiss_repository", return_value=None), \
                patch("enzyme_miner.structures.esmfold.predict", return_value=(None, "not_cached")), \
                patch("enzyme_miner.structures.public_file", return_value=None), \
                patch("enzyme_miner.structures.project_models") as submit, \
                patch("enzyme_miner.structures.authenticated_coordinates") as retrieve:
            path = Path(temp) / "model.cif"
            path.write_text(
                "data_model\nloop_\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n"
                "_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n"
                "_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.B_iso_or_equiv\n"
                "CA ALA A 1 1 0 0 1\nCA CYS A 2 2 0 0 1\nCA ASP A 3 3 0 0 1\nCA GLU A 4 4 0 0 1\n#\n",
                encoding="ascii",
            )
            retrieve.return_value = path, {"sha256": "test"}
            submit.return_value = {
                "ACDE": Project(path, "completed", "job", (
                    {"modelcif_url": "/models/example.cif", "qmean_disco_global": 0.82},
                )),
                "FGHI": Project(path, "pending", "other"),
            }
            result = StructureSearch(sync=True).score(candidates, [])
            self.assertEqual(set(submit.call_args.args[0]), {"ACDE", "FGHI"})
        self.assertEqual(result["status"], "aligner_unavailable")
        self.assertEqual(result["candidates_with_coordinates"], 1)
        self.assertEqual(result["structure_gaps"], [{
            "accession": "P06150", "status": "pending",
            "fallbacks": {"esmfold": "not_cached", "template": "no_template"},
        }])
        self.assertEqual(candidates[0]["structure_status"], "not_aligned")
        self.assertEqual(candidates[0]["coordinate_source"]["file"], "model.cif")

    def test_structure_has_priority_and_requires_full_length_coverage(self):
        candidate = {"accession": "structural", "evidence": "C", "exact_reaction_annotation": False}
        validated = {"accession": "validated", "evidence": "A", "exact_reaction_annotation": True}
        response = SimpleNamespace(stdout="#Header\nref\tcandidate\t0.92\t0.90\t1.22\t0.3\t0.3\t0.3\t90\t92\t86\n")
        with patch("enzyme_miner.structures.subprocess.run", return_value=response):
            candidate["structure_alignment"] = compare_pair("USalign", "ref.pdb", "candidate.pdb", 100, 100)
            self.assertEqual(rank_group([validated, candidate], dict.fromkeys(METRICS, 0.2))[0]["accession"], "structural")
            candidate["structure_alignment"]["shared_template"] = True
            self.assertEqual(rank_group([validated, candidate], dict.fromkeys(METRICS, 0.2))[0]["accession"], "validated")
            candidate["structure_alignment"]["shared_template"] = False
            candidate["structure_alignment"]["template_dependent"] = True
            rebuilt = rank_group([candidate], dict.fromkeys(METRICS, 0.2))[0]
            self.assertIsNone(rebuilt["scores"]["structure"])
            candidate["structure_alignment"] = compare_pair("USalign", "ref.pdb", "candidate.pdb", 100, 140)
            self.assertEqual(rank_group([candidate, validated], dict.fromkeys(METRICS, 0.2))[0]["accession"], "validated")

    def test_swiss_retains_verified_fragment_in_target_numbering(self):
        fragment = "A" * 60
        sequence = "C" * 100 + fragment + "D" * 80
        atoms = {"A": {i: ("ALA", (float(i), 0, 0), 1) for i in range(60)}}
        entry = {"coordinates": "/models/fragment.pdb", "qmean_disco_global": 0.8, "from": 101, "to": 160}
        with patch("enzyme_miner.structures.public_file", return_value=(Path("fragment.pdb"), {"sha256": "verified"})), \
                patch("enzyme_miner.structures.read_pdb_chains", return_value=atoms):
            model = swiss_coordinates([entry], sequence, False, "Swiss", None)
            self.assertEqual(model.positions, tuple(range(101, 161)))
            self.assertTrue(model.source["partial"])
            self.assertEqual(model.source["coordinate_coverage"], 0.25)
            self.assertIsNone(swiss_coordinates([{**entry, "from": 1, "to": 60}], sequence, False, "Swiss", None))

    def test_fragment_alignment_uses_corresponding_residues_and_excludes_global_score(self):
        reference = Coordinates((("ALA", (0, 0, 0), 1),) * 71, {"partial": True}, tuple(range(10, 81)))
        candidate = Coordinates((("ALA", (0, 0, 0), 1),) * 66, {"partial": True}, tuple(range(25, 91)))
        with TemporaryDirectory() as temp, patch("enzyme_miner.structures.compare_pair", return_value={"eligible": True}) as run:
            alignment, paired_ref, paired_cand = compare_fragments(
                "USalign", Path(temp) / "pair", reference, candidate, "A" * 100, "A" * 100, detailed=False,
            )
            self.assertEqual(paired_ref.positions, tuple(range(25, 81)))
            self.assertEqual(paired_cand.positions, paired_ref.positions)
            self.assertEqual(run.call_args.args[3:], (100, 100))
            self.assertEqual(run.call_args.kwargs["fixed_alignment"].read_text().splitlines()[1], "A" * 56)
        self.assertEqual(alignment, {"eligible": False, "partial": True})

    def test_region_model_uses_a_contiguous_verified_span(self):
        sequence = "ACDEFGHIKLMNPQRSTVWY"
        template = Template(sequence, {}, dict.fromkeys((3, 4, 5, 6, 7, 8, 9, 12, 13, 14, 15)))
        with patch("enzyme_miner.template_model.reconstruct_with_template",
                   return_value=((Path("region.pdb"), {"sha256": "verified"}), "available")) as rebuild:
            saved, status = reconstruct_region(sequence, [template], "python", 4)
        self.assertEqual(status, "available")
        self.assertEqual(saved[2:], (3, 9))
        self.assertEqual(rebuild.call_args.args[0], sequence[2:9])
        self.assertEqual(rebuild.call_args.args[2], dict(enumerate(range(3, 10), 1)))
        self.assertTrue(rebuild.call_args.kwargs["regional"])

    def test_prediction_ignores_low_confidence_and_checks_sequence(self):
        atoms = {"A": {
            1: ("ALA", (1, 0, 0), 99), 2: ("CYS", (2, 0, 0), 35),
            3: ("ASP", (3, 0, 0), 91), 4: ("GLU", (4, 0, 0), 89),
        }}
        model = match_chain(atoms, "ACDE", {}, predicted=True)
        self.assertEqual(model.source["coordinate_coverage"], 0.75)
        self.assertEqual(model.positions, (1, 3, 4))
        self.assertIsNone(match_chain(atoms, "AGDE", {}, predicted=True))

    def test_detailed_alignment_maps_to_original_sequence_numbering(self):
        reference = match_chain({"A": {
            1: ("ALA", (1, 0, 0), 99), 2: ("ASP", (3, 0, 0), 91), 3: ("GLU", (4, 0, 0), 89),
        }}, "ACDE", {}, predicted=False)
        candidate = match_chain({"A": {
            1: ("CYS", (0, 0, 0), 99), 2: ("ALA", (1, 0, 0), 99),
            3: ("ASP", (3, 0, 0), 99), 4: ("GLU", (4, 0, 0), 99),
        }}, "CADE", {}, predicted=True)
        output = (
            "Aligned length= 3, RMSD=   1.30, Seq_ID=n_identical/n_aligned= 1.0\n"
            "TM-score= 0.95 (normalized by length of Structure_1)\n"
            "TM-score= 0.91 (normalized by length of Structure_2)\n"
            '(":" denotes residue pairs of d < 5.0 Angstrom, "." denotes other aligned residues)\n'
            "-ADE\n :.:\nCADE\n"
        )
        alignment = parse_detailed_alignment(output, 4, 4)
        self.assertEqual(alignment["tm_score"], 0.91)
        self.assertEqual(coordinate_mapping(alignment["alignment_columns"], reference, candidate), {
            1: {"candidate_position": 2, "close": True},
            3: {"candidate_position": 3, "close": False},
            4: {"candidate_position": 4, "close": True},
        })

    def test_af3_runner_prepares_and_reuses_verified_output(self):
        with TemporaryDirectory() as temp:
            base = Path(temp)
            cache, weights, databases = base / "cache", base / "weights", base / "databases"
            weights.mkdir()
            databases.mkdir()
            (weights / "af3.bin.zst").touch()

            def fake_docker(command, **kwargs):
                for part in command:
                    if part.endswith(":/root/af_input:ro"):
                        input_dir = Path(part.removesuffix(":/root/af_input:ro"))
                    if part.endswith(":/root/af_output"):
                        output_dir = Path(part.removesuffix(":/root/af_output"))
                job = next(input_dir.glob("*.json"))
                self.assertIn('"dialect": "alphafold3"', job.read_text(encoding="utf-8"))
                output = output_dir / job.stem
                output.mkdir()
                (output / f"{job.stem}_model.cif").write_text(
                    "data_model\nloop_\n_atom_site.group_PDB\n_atom_site.label_atom_id\n"
                    "_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n"
                    "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
                    "_atom_site.B_iso_or_equiv\n  ATOM CA ALA A 1 0 0 0 96\n#\n",
                    encoding="utf-8",
                )
                return SimpleNamespace(returncode=0)

            with patch("enzyme_miner.af3.AF3_CACHE", cache), patch("enzyme_miner.af3.shutil.which", return_value="docker"), \
                    patch.dict("os.environ", {"ENZYME_MINER_AF3_MODELS": str(weights),
                                              "ENZYME_MINER_AF3_DATABASES": str(databases)}), \
                    patch("enzyme_miner.af3.subprocess.run", side_effect=fake_docker) as run:
                self.assertEqual(predict_missing(["A"]), "predicted")
                model, _ = cached_prediction("A")
                self.assertEqual(read_cif_chains(model)["A"]["1"], ("ALA", (0, 0, 0), 96))
                self.assertEqual(predict_missing(["A"]), "cached")
                run.assert_called_once()
