import unittest
from itertools import product
from pathlib import Path
from subprocess import CompletedProcess
from tempfile import TemporaryDirectory
from unittest.mock import patch

from enzyme_miner.agent import execute
from enzyme_miner.benchmarks import fingerprint
from enzyme_miner.cascade_analysis import complete_cascade_structures, run_cascade
from enzyme_miner.checkpoints import Checkpoints
from enzyme_miner.mining_homology import search_sequences
from enzyme_miner.multichannel import execute_multichannel
from enzyme_miner.pipeline import resolve
from enzyme_miner.review import METRICS, ranked_combinations


class CascadeAnalysisTests(unittest.TestCase):
    def test_index_mapping_failure_retries_the_same_homology_search_without_index(self):
        def call(command, *, cwd, stdout, **kwargs):
            self.assertEqual(command[1], "easy-search")
            if command[command.index("--prefilter-mode") + 1] == "0":
                stdout.write(b"Failed to mmap memory dataSize=954990592\n")
                return CompletedProcess(command, 1)
            self.assertEqual(command[command.index("--min-seq-id") + 1], "0.35")
            (cwd / "matches.tsv").write_text("seed\thit\t52\t0.89\t0.88\t1e-10\t100\t90\t1\t90\t1\t90\n",
                                            encoding="ascii")
            return CompletedProcess(command, 0)

        with (TemporaryDirectory() as directory,
              patch("enzyme_miner.mining_homology.subprocess.check_output", return_value="fixture"),
              patch("enzyme_miner.mining_homology.subprocess.run", side_effect=call),
              patch("enzyme_miner.mining_homology.sequence_database", return_value=(Path("target"), {})) as db):
            folder = Path(directory)
            executable = folder / "mmseqs"
            executable.write_bytes(b"fixture")
            matches, receipt = search_sequences({"seed": {"sequence": "AAAA"}},
                                                {"proteins": {"hit": {"sequence": "AAAT"}}}, executable,
                                                folder, identity=0.35, coverage=0.75, evalue=1e-5,
                                                threads=1, indexed=True)
            self.assertEqual([entry.kwargs["indexed"] for entry in db.call_args_list], [True, False])
            self.assertEqual(matches["hit"][0]["identity"], 0.52)
            self.assertEqual(receipt["index_retry"]["reason"], "memory_map_failed")

    def test_rerun_reuses_a_matching_step_and_keeps_the_experimental_reference(self):
        first = {"id": "step_1", "label": "First", "role": "core", "equation": "alpha -> beta",
                 "rhea_direction_id": 101, "rhea_url": "https://www.rhea-db.org/rhea/101"}
        second = {"id": "step_2", "label": "Second", "role": "core", "equation": "beta -> gamma"}
        old_row = {"accession": "existing", "evidence": "A", "performance": {"kcat": 2.0}}
        read_only = {"run_id": 79, "result": {"steps": [
            {**first, "cascade_engine": "multichannel", "cascade_status": "partial", "candidates": [old_row]},
        ]}}
        reference = {"accession": "reference", "sequence": "AAGG", "evidence": "A",
                     "reason": "verified for this reaction", "literature_source": "https://doi.org/10.1/test",
                     "performance": {}}
        second_report = {"steps": [{**second, "cascade_seed_retrieval": {"status": "complete"}}],
                         "candidate_pool": {"step_2": []}}
        calls = []

        def analyze(step):
            calls.append(step["id"])
            return second_report

        with patch("enzyme_miner.cascade_analysis.literature_proteins", return_value=[reference]):
            result = run_cascade(("fixture", [first, second], "explicit_chain"), "fixture", None, 5, [],
                                 analyze, prior=read_only)
        self.assertEqual(calls, ["step_2"])
        self.assertEqual(result["cascade"]["rerun_of"], 79)
        self.assertEqual(result["steps"][0]["cascade_reused_from"], 79)
        self.assertEqual(result["steps"][1]["cascade_reference_count"], 1)
        self.assertEqual(result["steps"][1]["cascade_new_candidate_count"], 0)
        self.assertEqual(result["combination_ranking"]["top_combinations"][0]["accessions"], ("existing", "reference"))

    def test_matching_saved_step_refreshes_new_or_unfinished_literature_search(self):
        step = {"id": "step_1", "label": "First", "role": "core", "equation": "alpha -> beta",
                "rhea_direction_id": 101, "rhea_url": "https://www.rhea-db.org/rhea/101"}
        reference = {"accession": "reference", "sequence": "ACDE", "sequence_id": fingerprint("ACDE"),
                     "evidence": "A", "literature_source": "https://doi.org/10.1/test",
                     "cascade_candidate_source": "literature_reference", "performance": {"kcat": 2.0}}
        for previous_reference, receipt in ((False, {}), (True, {"status": "partial"})):
            with (self.subTest(previous_reference=previous_reference),
                  patch("enzyme_miner.cascade_analysis.literature_proteins", return_value=[reference]),
                  patch("enzyme_miner.cascade_analysis.extract_step") as full_analysis):
                existing = reference if previous_reference else {**reference, "cascade_candidate_source": "homolog"}
                saved = {**step, "cascade_engine": "multichannel", "cascade_status": "partial",
                         "cascade_reference_refresh": receipt, "candidates": [existing]}
                prior = {"run_id": 80, "result": {"steps": [saved]}}

                def refresh(previous, confirmed):
                    self.assertIs(previous, saved)
                    self.assertIs(confirmed, step)
                    return {**confirmed, "cascade_discovery_status": "complete"}, [reference]

                result = run_cascade(("fixture", [step], "explicit_chain"), "fixture", None, 1, [], None,
                                     prior=prior, refresh_reference=refresh)
                full_analysis.assert_not_called()
                self.assertEqual(result["steps"][0]["cascade_refreshed_from"], 80)
                self.assertEqual(result["steps"][0]["cascade_reference_count"], 1)

    def test_confirmed_step_passes_verified_literature_to_fresh_homology_dispatch(self):
        reference = {"accession": "reference", "sequence": "ACDE", "evidence": "A",
                     "literature_source": "https://doi.org/10.1/test"}
        tentative = {**reference, "accession": "tentative", "sequence": "AAAA", "evidence": "C"}

        class DispatchReached(Exception):
            pass

        def dispatch(options, config, cases, output, emit=None):
            target, = cases.values()
            seed, = target["interactive_references"]
            self.assertEqual(seed["accession"], "reference")
            self.assertEqual(seed["sequence_id"], fingerprint("ACDE"))
            raise DispatchReached

        with (patch("enzyme_miner.multichannel.dispatch", side_effect=dispatch),
              patch("enzyme_miner.residues.prepare_sites"), self.assertRaises(DispatchReached)):
            execute_multichannel("RHEA:15274", "", False, resolve, None, strict=True,
                                 step_references=[reference, tentative])

    def test_structure_refresh_checks_new_candidates_and_keeps_saved_alignments(self):
        existing = {"accession": "old", "sequence": "ACDE", "structure_status": "eligible",
                    "structure_alignment": {"tm_score": 0.9, "reference_accession": "old-reference",
                                            "reference_coverage": 0.9, "candidate_coverage": 0.8},
                    "performance": {"kcat": 5}}
        added = {"accession": "new", "sequence": "FGHI", "structure_status": "not_aligned", "performance": {"kcat": 8}}
        detail = {"structure_search": {"status": "ok", "references": [{"accession": "old-reference"}]}}

        def compare(rows, *_args, **_options):
            row, = rows
            self.assertEqual(row["accession"], "new")
            row.update(structure_status="eligible", structure_alignment={"tm_score": 0.85,
                        "reference_accession": "new-reference", "reference_coverage": 0.85, "candidate_coverage": 0.8})
            return {"status": "ok", "references": [{"accession": "new-reference"}]}

        with patch("enzyme_miner.mining_evaluation.compare_candidate_structures", side_effect=compare):
            result, rows = complete_cascade_structures(detail, [existing, added], [])
        self.assertEqual(rows[0], existing)
        self.assertEqual(rows[1]["performance"], added["performance"])
        self.assertEqual(rows[1]["structure_alignment"]["tm_score"], 0.85)
        self.assertEqual(result["structure_search"]["compared_count"], 2)
        self.assertEqual([row["accession"] for row in result["structure_search"]["references"]],
                         ["old-reference", "new-reference"])

        with patch("enzyme_miner.mining_evaluation.compare_candidate_structures", side_effect=OSError("unavailable")):
            result, rows = complete_cascade_structures(detail, [existing, added], [])
        self.assertEqual(result["structure_search"]["latest_attempt"]["status"], "failed")
        self.assertEqual(rows[0], existing)
        self.assertEqual(rows[1]["performance"], added["performance"])

    def test_reused_step_rechecks_missing_coordinates_and_failed_alignments(self):
        rows = [{"accession": accession, "sequence": sequence, "structure_status": status}
                for accession, sequence, status in (("missing", "ACDE", "no_structure"),
                                                     ("failed", "FGHI", "alignment_failed"),
                                                     ("reference", "KLMN", "reference"))]
        rows[2]["coordinate_source"] = {"id": "known-reference"}
        rows.append({"accession": "completed", "sequence": "PQRS", "structure_status": "eligible",
                     "structure_alignment": {"tm_score": 0.9, "reference_accession": "reference",
                                             "reference_coverage": 0.8, "candidate_coverage": 0.85}})
        rows.append({"accession": "incomplete", "sequence": "TVWY", "structure_status": "eligible",
                     "structure_alignment": {"tm_score": 0.7}})
        detail = {"cascade_reused_from": 83, "structure_search": {"status": "ok", "policy_version": 2}}
        with (TemporaryDirectory() as directory,
              patch("enzyme_miner.mining_evaluation.compare_candidate_structures", return_value={"status": "ok"}) as compare):
            work = Checkpoints(Path(directory))
            refreshed, after = complete_cascade_structures(detail, rows, [], online=True, work=work)
            resumed, resumed_rows = complete_cascade_structures(detail, rows, [], online=True, work=work)
            compare.assert_called_once()
        self.assertEqual((refreshed, after), (resumed, resumed_rows))
        self.assertEqual([row["accession"] for row in compare.call_args.args[0]], ["missing", "failed", "incomplete"])
        self.assertEqual(refreshed["structure_search"]["latest_attempt"]["completed"], 3)
        self.assertEqual(refreshed["structure_search"]["latest_attempt"]["outcomes"],
                         {"no_structure": 1, "alignment_failed": 1, "eligible": 1})
        self.assertEqual(after[2:4], rows[2:4])

    def test_confirmed_steps_run_and_are_reused_while_another_step_waits(self):
        equations = ("alpha -> beta", "beta + NADH -> gamma + NAD(+)", "beta + NAD(+) -> alpha + NADH")
        request = "；".join(equations)

        def plan():
            steps = [{"id": f"step_{index}", "label": f"第 {index} 步", "stage": index,
                      "role": "core", "equation": equation,
                      "rhea": [100 + index], "rhea_direction_id": 100 + index}
                     for index, equation in enumerate(equations, 1)]
            return "chain_fixture", steps, "explicit_chain"

        def single(target, *_args, **_options):
            accession = f"fixture-{target}"
            member = {"sequence_id": accession, "accession": accession, "name": accession,
                      "evidence": "A", "performance": {"kcat": 1.0, "tm": 40.0, "solubility": 0.5}}
            return {"candidate_pool": {"reaction": [member]},
                    "multichannel": {"complete": True, "union": [member],
                                     "overall_ranking": {"ranking": [{"sequence_id": accession}]}}}

        incomplete = plan()
        incomplete[1][1].update(resolution_error="请核对目标构型。", seed_recoverable=True, rhea=[])
        with (TemporaryDirectory() as directory, patch("enzyme_miner.agent.resolve_with_refresh") as resolve,
              patch("enzyme_miner.agent.recover_reactions"), patch("enzyme_miner.agent.suggest_reactions", return_value=[]),
              patch("enzyme_miner.agent.reaction_confirmation", return_value=[]),
              patch("enzyme_miner.multichannel.execute_multichannel", side_effect=single) as analyze):
            stages = Path(directory) / "stages"
            resolve.side_effect = [incomplete, plan()]
            first = execute(request, 2, require_reaction_choices=True, checkpoints=Checkpoints(stages / "initial"))
            self.assertEqual(first["workflow"], "cascade")
            self.assertEqual([args.args[0] for args in analyze.call_args_list], ["RHEA:101", "RHEA:103"])
            self.assertEqual([step["cascade_status"] for step in first["steps"]], ["ready", "pending", "ready"])
            self.assertEqual(first["steps"][2]["cascade_role"], "regeneration")
            self.assertEqual(first["combination_ranking"]["top_combinations"], [])
            self.assertEqual(first["cascade"]["pending_reactions"][0]["step"], "step_2")

            resumed = execute(request, 2, require_reaction_choices=True, checkpoints=Checkpoints(stages / "confirmed"))
            self.assertEqual([args.args[0] for args in analyze.call_args_list], ["RHEA:101", "RHEA:103", "RHEA:102"])
            self.assertEqual(resumed["cascade"]["pending_reactions"], [])
            ranking = resumed["combination_ranking"]
            self.assertEqual(ranking["objective"], "bottleneck")
            self.assertEqual(ranking["top_combinations"][0]["accessions"],
                             ("fixture-RHEA:101", "fixture-RHEA:102", "fixture-RHEA:103"))

    def test_bottleneck_heap_matches_exhaustive_order(self):
        def member(name, score, coverage):
            return {"accession": name, "score": score, "coverage": coverage, "scores": dict.fromkeys(METRICS)}

        pools = [[member("A", 1.0, 0.5), member("a", 0.5, 1.0)],
                 [member("B", 0.8, 0.8), member("b", 0.5, 0.7)],
                 [member("C", 0.3, 0.9), member("c", 0.2, 1.0)]]

        def expected_key(indices):
            rows = [pool[index] for pool, index in zip(pools, indices, strict=True)]
            return (-min(row["score"] for row in rows), -sum(row["score"] for row in rows),
                    -sum(row["coverage"] for row in rows), indices)

        positions = sorted(product(range(2), repeat=3), key=expected_key)
        expected = [tuple(pool[index]["accession"] for pool, index in zip(pools, indices, strict=True))
                    for indices in positions]
        ranked = list(ranked_combinations(pools, bottleneck=True))
        self.assertEqual([row["accessions"] for row in ranked], expected)
        self.assertEqual(ranked[0]["bottleneck_members"], [2])
