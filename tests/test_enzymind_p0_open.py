import csv
from hashlib import sha256
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from enzyme_miner.enzymind_p0 import IDENTITIES, launch_native, resource_signature
from enzyme_miner.enzymind_p0_report import (candidate_family, decision_coverage, decision_rows, family_counts,
                                             reference_family_groups, reference_family_relation, rows_csv)
from enzyme_miner.enzymind_runtime import ModelProvider, RuntimeExperts, make_request, make_response
from enzyme_miner.mcsa_reactions import SOURCE, resolve_verified_hydrolysis
from enzyme_miner.multichannel import reaction_expression
from enzyme_miner.sources import digest, write_json
from tools.cci_job import JobStopped, process_remote


class OpenP0Tests(unittest.TestCase):
    def test_cancelled_native_tracker_only_signals_the_selected_job(self):
        with TemporaryDirectory() as work, patch("tools.cci_job.workbench_stop_requested", return_value=True), \
                patch("tools.cci_job.ssh") as ssh:
            local = Path(work)
            with self.assertRaises(JobStopped):
                process_remote("cci", "/jobs/this-job", local, "output", local / "output", local / "monitor.html",
                               resume=True, native_stop=True)
            ssh.assert_called_once_with("cci", "cd /jobs/this-job && touch stop_native")

    def test_native_receipt_is_reused_and_new_resources_retry_only_missing(self):
        samples = [{"sequence_id": sha256(seq.encode()).hexdigest(), "sequence": seq} for seq in ("MAK", "MPK")]
        first, second = (row["sequence_id"] for row in samples)
        profile = {"feature_revision": "a"}
        reaction = {"smiles": "CC.O>>CCO", "substrate_smiles": "CC"}
        queries = []

        def prepare(request, config, folder, **kwargs):
            path = folder / "cci_job.json"
            write_json(path, {"p0_resource_signature": resource_signature(config)})
            write_json(folder / "request.json", request)
            return path

        def run(path, **kwargs):
            request = json.loads((path.parent / "request.json").read_text(encoding="utf-8"))
            keys = {row["sequence_id"] for row in request["candidates"]}
            queries.append(keys)
            accepted = {first: 0.0} if len(queries) == 1 else {second: 2.0}
            answer = path.parent / "result/response.json"
            write_json(answer, make_response(request, accepted, source="live", failures=dict.fromkeys(keys - accepted.keys(), "no_feature")))
            write_json(answer.parent / "receipt.json", {"request_id": request["request_id"], "response_sha256": digest(answer)})

        with TemporaryDirectory() as work, patch("enzyme_miner.enzymind_p0.prepare_native_job", side_effect=prepare), \
                patch("enzyme_miner.enzymind_p0.launch_job", side_effect=run):
            provider = ModelProvider(IDENTITIES["CatPred"], lambda request: launch_native(request, profile, Path(work)))
            for actual, cached in ((1, 0), (0, 1), (1, 1)):
                if cached and actual:
                    profile["features_revision_of_available_archive"] = "new"
                state = RuntimeExperts(reaction, samples, {"CatPred": provider})
                scores = state.fetch("CatPred", (first, second))
                self.assertEqual(scores[first], 0.0)
                self.assertEqual(state.trace[-1]["actual_predictions"], actual)
                self.assertEqual(state.trace[-1]["receipt_cache_hits"], cached)
        self.assertEqual(queries, [{first, second}, {second}])

    def test_per_candidate_participation_and_export(self):
        candidates = {str(i): {"accession": str(i)} for i in range(5)}
        ids = list(candidates)
        decision = {"k": 5, "candidate_ids": ids, "rankings": {"V6": ids}, "participating_models": {"V6": ["EzHit", "CatPred"]},
                    "trajectory_predictions": {"adaptive": {"EzHit": {key: {"score": i / 10} for i, key in enumerate(ids)},
                        "CatPred": {"1": {"score": 4}}, "EnzymeCAGE": {"1": {"score": 0.8}}}}}
        coverage = decision_coverage(candidates, decision, "V6")
        self.assertEqual((coverage["only_ezhit"], coverage["two_or_more"], coverage["common"]), (4, 1, 0))
        rows = list(csv.DictReader(io.StringIO(rows_csv(decision_rows(candidates, decision, "V6")))))
        self.assertEqual([row["participating_count"] for row in rows], ["1", "2", "1", "1", "1"])
        self.assertEqual(rows[1]["EnzymeCAGE_reason"], "score_not_used")

    def test_family_schemes_are_not_added(self):
        rows = {"a": {"pfam": ["PF00135"], "interpro": ["IPR002018"]}, "b": {"pfam": ["PF04616"]},
                "c": {"pfam_full_scan_status": "outside_frozen_library"}}
        counts = family_counts(rows, ["a", "a", "b", "c"])
        self.assertIsNone(counts["family_count"])
        self.assertEqual((counts["confirmed_sequences"], counts["unknown"]), (2, 1))
        groups = reference_family_groups(rows, {"proteins": [{"sequence_id": "a"}]})
        self.assertEqual(reference_family_relation(candidate_family(rows["b"]), groups), "")
        self.assertEqual(reference_family_relation(candidate_family({"pfam": ["PF00657"]}), groups), "已确认的参考家族之外")

    def test_ordinary_hydrolysis_and_multisubstrate_intent(self):
        self.assertEqual(reaction_expression("请找能催化乙酸乙酯水解生成乙酸和乙醇的酶。"), "乙酸乙酯 + H2O -> 乙酸 + 乙醇")
        self.assertEqual(reaction_expression("请找能催化甲与乙反应生成丙和丁的酶，以甲为目标底物。"), "甲 + 乙 -> 丙 + 丁")
        self.assertEqual(reaction_expression("甲 → 乙 → 丙"), "甲 → 乙 → 丙")

    def test_public_chemistry_must_match_both_sides_and_deduplicate_agreeing_records(self):
        from rdkit import Chem

        structures = {"1": "CC(=O)OC", "15377": "O", "2": "CO", "3": "CC(=O)O"}

        def participant(key, name, side):
            return {"count": 1, "name": name, "type": side, "chebi_id": key,
                    "mol_file": f"www.ebi.ac.uk/thornton-srv/m-csa/media/compound_mols/{key}.mol"}

        def pull(url, _):
            return Chem.MolToMolBlock(Chem.MolFromSmiles(structures[Path(url).stem])).encode("utf-8"), {}

        record = [participant("1", "methyl acetate", "reactant"), participant("15377", "water", "reactant"),
                  participant("2", "methanol", "product"), participant("3", "acetic acid", "product")]
        rows = [{"source": f"https://www.ebi.ac.uk/thornton-srv/m-csa/entry/{key}/", "compounds": record} for key in (1, 2)]
        with TemporaryDirectory() as work, patch("enzyme_miner.mcsa_reactions.pull_interactive", side_effect=pull) as endpoint:
            path = Path(work) / "catalogue.json"
            write_json(path, {"source": SOURCE, "reactions": rows})
            result = resolve_verified_hydrolysis("methyl acetate + H2O -> methanol + acetic acid", catalogue=path)
            self.assertEqual(result["structure_source"], "mcsa_verified_hydrolysis")
            self.assertEqual(result["direction"], "LR")
            self.assertEqual(endpoint.call_count, 4)
            self.assertIsNone(resolve_verified_hydrolysis("methyl acetate + H2O -> methanol", catalogue=path))
            self.assertEqual(endpoint.call_count, 4)
