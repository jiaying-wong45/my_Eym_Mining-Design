import csv
import json
import tempfile
import unittest
from pathlib import Path
from urllib.parse import parse_qs, urlsplit
from unittest.mock import patch

from enzyme_miner.activity import activity_context, pubchem_reactant, resolve_reactants
from enzyme_miner.agent import (
    ReactionChoicesRequired, apply_reaction_choices, attach_seeds, execute, interpret, resolve_nucleotide_seed,
    reaction_detail, resolve_seed, resolve_with_refresh,
    review_reaction_choices, seed_family_lookup,
)
from enzyme_miner.compound_names import normalize_reaction_names, resolve_compound_name, review_compound_aliases, wikidata_snapshot
from enzyme_miner.compatibility.inputs import pull_interactive
from enzyme_miner.discovery import expand_analogy, publication_leads
from enzyme_miner.pipeline import load_fasta, ncbi_fasta_description, read_candidate, resolve, unmatched_step
from enzyme_miner.reactions import (
    ReactionAmbiguous, ReactionDetailsRequired, ReactionNotFound, equation_parts, find_literature, find_reaction,
    lookup_filename, lookup_query, normalize, suggest_reactions,
)
from enzyme_miner.review import explain_combination, group_score_ranges, prepare_ranking, ranked_combinations, reaction_links
from enzyme_miner.residues import annotate_sequence_sites, prepare_sites, residue_gate_priority, review_structure_sites
from enzyme_miner.structures import EXPERIMENTAL_PDB
from enzyme_miner.seeds import (
    annotated_proteins, examples, global_alignment, normalize_ebi_protein, normalize_seed_identifier,
    nucleotide_feature_job,
)
from enzyme_miner.sources import digest, write_json


GLUTAMINE_REACTION_ZH = "L-谷氨酸 + 氨 + ATP → L-谷氨酰胺 + ADP + 磷酸"
GLUTAMINE_REACTION_EN = "L-glutamic acid + ammonia + ATP -> L-glutamine + ADP + inorganic phosphate"
GLUTAMINE_CATALOG_ROW = (
    "RHEA:16169", "L-glutamate + NH4(+) + ATP = L-glutamine + ADP + phosphate + H(+)",
    "EC:6.3.1.2", "CHEBI:29985;CHEBI:28938;CHEBI:30616;CHEBI:58359;CHEBI:456216;CHEBI:43474;CHEBI:15378",
    "L-glutamate(1-);ammonium;ATP(4-);L-glutamine zwitterion;ADP(3-);hydrogenphosphate;hydron",
)


class OpenReactionTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        folder = Path(temporary.name)
        self.fixture_dir = folder
        table = folder / "rhea-reactions.tsv"
        with table.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(("Reaction identifier", "Equation", "EC number", "ChEBI identifier", "ChEBI name"))
            writer.writerow((
                "RHEA:17825", "D-glucose + ATP = D-glucose 6-phosphate + ADP + H(+)",
                "EC:2.7.1.1;EC:2.7.1.2",
                "CHEBI:4167;CHEBI:30616;CHEBI:58225;CHEBI:456216;CHEBI:15378",
                "D-glucose;ATP;D-glucose 6-phosphate;ADP;hydron",
            ))
            writer.writerow((
                "RHEA:11460", "D-glucose + ADP = D-glucose 6-phosphate + AMP + H(+)",
                "EC:2.7.1.147", "", "",
            ))
            writer.writerow((
                "RHEA:16601", "L-aspartate = fumarate + NH4(+)", "EC:4.3.1.1",
                "CHEBI:29991;CHEBI:29806;CHEBI:28938", "L-aspartate;fumarate;ammonium",
            ))
            writer.writerow(GLUTAMINE_CATALOG_ROW)
            writer.writerow((
                "RHEA:57408",
                "(2R)-3-(3,4-dihydroxyphenyl)lactate + NAD(+) = 3-(3,4-dihydroxyphenyl)pyruvate + NADH + H(+)",
                "EC:1.1.1.237", "CHEBI:71492;CHEBI:57540;CHEBI:29055;CHEBI:57945;CHEBI:15378",
                "(2R)-3-(3,4-dihydroxyphenyl)lactate;NAD(1-);3,4-dihydroxyphenylpyruvate;NADH(2-);hydron",
            ))
            writer.writerow((
                "RHEA:42360", "D-allulose = keto-D-fructose", "EC:5.1.3.30;EC:5.1.3.31",
                "CHEBI:27605;CHEBI:48095", "D-psicose;keto-D-fructose",
            ))
            writer.writerow((
                "RHEA:16505", "chorismate = 4-hydroxybenzoate + pyruvate", "EC:4.1.3.40",
                "CHEBI:29748;CHEBI:17879;CHEBI:15361", "chorismate(2-);4-hydroxybenzoate;pyruvate",
            ))
            writer.writerow((
                "RHEA:38315", "chorismate = 3-hydroxybenzoate + pyruvate", "EC:4.1.3.45",
                "CHEBI:29748;CHEBI:16193;CHEBI:15361", "chorismate(2-);3-hydroxybenzoate;pyruvate",
            ))
            writer.writerow((
                "RHEA:23196",
                "L-2-aminoadipate + L-valine + L-cysteine + 3 ATP + H2O = "
                "N-[(5S)-5-amino-5-carboxypentanoyl]-L-cysteinyl-D-valine + 3 AMP + 3 diphosphate + 3 H(+)",
                "EC:6.3.2.26", "CHEBI:58672;CHEBI:57762;CHEBI:35235;CHEBI:30616;CHEBI:15377;"
                "CHEBI:58572;CHEBI:456215;CHEBI:33019;CHEBI:15378",
                "L-2-aminoadipate(1-);L-valine zwitterion;L-cysteine zwitterion;ATP(4-);water;"
                "ACV;adenosine 5'-monophosphate(2-);diphosphate(3-);hydron",
            ))
        write_json(table.with_name(table.name + ".meta.json"), {"sha256": digest(table)})
        (folder / "rhea-directions.tsv").write_text(
            "RHEA_ID_MASTER\tRHEA_ID_LR\tRHEA_ID_RL\tRHEA_ID_BI\n"
            "17825\t17826\t17827\t17828\n16601\t16602\t16603\t16604\n16169\t16170\t16171\t16172\n"
            "42360\t42361\t42362\t42363\n16505\t16506\t16507\t16508\n38315\t38316\t38317\t38318\n"
            "57408\t57409\t57410\t57411\n",
            encoding="utf-8",
        )
        override = patch("enzyme_miner.reactions.RAW", folder)
        override.start()
        self.addCleanup(override.stop)

    def test_interactive_rhea_lookup_reads_scoped_response_without_downloading_snapshot(self):
        table = ("Reaction identifier\tEquation\tEC number\tChEBI identifier\tChEBI name\n"
                 "RHEA:17000\twater + glucose = gluconate\tEC:1.1.1.1\t\t\n").encode()
        with (patch("enzyme_miner.compatibility.inputs.pull", return_value=(table, {})) as query,
              patch("enzyme_miner.agent.fetch") as fetch):
            _, (step,), _ = resolve_with_refresh("RHEA:17000", True, lambda *args, **kw: None, query_only=True)
        self.assertEqual(step["rhea"], [17000])
        self.assertIn("query=id%3A17000", query.call_args.args[0])
        fetch.assert_not_called()

    def test_interactive_lookup_tries_each_route_once_if_endpoint_times_out(self):
        with (patch("enzyme_miner.compatibility.inputs.https_proxy", return_value="https://proxy.invalid"),
              patch("enzyme_miner.compatibility.inputs.build_opener") as opener,
              patch("enzyme_miner.compatibility.inputs.time.sleep") as delay):
            opener.return_value.open.side_effect = TimeoutError
            with self.assertRaises(OSError):
                pull_interactive("https://source.invalid/reaction", "application/json")
        self.assertEqual(opener.return_value.open.call_count, 2)
        self.assertTrue(all(attempt.kwargs["timeout"] == 5 for attempt in opener.return_value.open.call_args_list))
        delay.assert_not_called()

    def test_glutamine_suggestions_require_confirmation_for_both_input_languages(self):
        for submitted in (GLUTAMINE_REACTION_ZH, GLUTAMINE_REACTION_EN):
            with (self.subTest(submitted=submitted), patch("enzyme_miner.compatibility.inputs.pull") as query,
                  self.assertRaises(ReactionAmbiguous) as error):
                resolve_with_refresh(submitted, True, lambda *args, **kwargs: None,
                                     confirm_reaction=True, query_only=True)
            choice, = error.exception.choices
            self.assertEqual(choice["rhea_id"], 16170)
            self.assertEqual(choice["record"]["ec"], ["6.3.1.2"])
            self.assertEqual(choice["record"]["unprovided_participant_labels"], ["H(+)"])
            query.assert_not_called()
        left, right = GLUTAMINE_REACTION_ZH.split(" → ")
        self.assertEqual(suggest_reactions(f"{right} → {left}")[0]["rhea_id"], 16171)
        for original, wrong in (("L-谷氨酸", "D-谷氨酸"), ("ADP", "AMP"), ("ATP", "2 ATP")):
            self.assertEqual(suggest_reactions(GLUTAMINE_REACTION_ZH.replace(original, wrong)), [])

    def test_interactive_rhea_lookup_can_propose_a_standardized_equation(self):
        columns = "Reaction identifier\tEquation\tEC number\tChEBI identifier\tChEBI name\n"
        table = (columns + "\t".join(GLUTAMINE_CATALOG_ROW) + "\n").encode()
        with (patch("enzyme_miner.reactions.verified_catalog", return_value={}),
              patch("enzyme_miner.agent.reaction_confirmation", return_value=[]),
              patch("enzyme_miner.agent.normalize_reaction_names", return_value=GLUTAMINE_REACTION_ZH),
              patch("enzyme_miner.compatibility.inputs.pull", return_value=(table, {})) as query,
              self.assertRaises(ReactionAmbiguous) as error):
            resolve_with_refresh(GLUTAMINE_REACTION_ZH, True, lambda *args, **kwargs: None,
                                 confirm_reaction=True, query_only=True)
        choice, = error.exception.choices
        self.assertEqual(choice["rhea_id"], 16170)
        self.assertEqual(choice["record"]["rhea_snapshot"], "Rhea online lookup")
        self.assertEqual(parse_qs(urlsplit(query.call_args.args[0]).query)["query"],
                         ['"l-glutamate" AND "l-glutamine"'])

    def test_auto_reuses_the_same_failed_interactive_resolution(self):
        submitted = "unknown substrate -> unknown product"
        with (patch("enzyme_miner.agent.resolve_with_refresh", side_effect=ReactionNotFound("no match")) as identify,
              self.assertRaises(ReactionDetailsRequired)):
            execute(submitted, sync=False, reaction_lookup_online=True, require_reaction_choices=True)
        identify.assert_called_once()

    def test_chinese_equation_and_stoichiometry(self):
        reaction, _, limit = interpret("请分析葡萄糖 + ATP → 葡萄糖-6-磷酸 + ADP，前 10 个")
        key, steps, route = resolve(reaction)
        self.assertEqual((key, route, limit), ("rhea_17826", "rhea_match", 10))
        self.assertEqual(steps[0]["ec"], ["2.7.1.1", "2.7.1.2"])
        self.assertEqual(steps[0]["unprovided_participants"], 1)
        with self.assertRaisesRegex(ValueError, "未匹配"):
            resolve("2 D-glucose + ATP -> D-glucose 6-phosphate + ADP")

    def test_greek_anomer_notation_preserves_stereochemistry(self):
        printed = "α,α-trehalose 6-phosphate + H₂O ＝ α,α-trehalose + phosphate"
        canonical = "alpha,alpha-trehalose 6-phosphate + H2O = alpha,alpha-trehalose + phosphate"
        self.assertEqual(equation_parts(printed), equation_parts(canonical))
        self.assertEqual(normalize("UDP-α-D-glucose"), normalize("UDP-alpha-D-glucose"))
        self.assertNotEqual(normalize("α-D-glucose"), normalize("β-D-glucose"))

    def test_explicit_charges_are_equivalent_across_common_notations(self):
        explicit = "L-glutamate + NH₄⁺ + ATP → L-glutamine + ADP + phosphate + H⁺"
        canonical = GLUTAMINE_CATALOG_ROW[1].replace(" = ", " → ")
        self.assertEqual(equation_parts(explicit), equation_parts(canonical))
        self.assertEqual(find_reaction(explicit)[0], "rhea_16170")
        self.assertNotEqual(normalize("NH3"), normalize("NH₄⁺"))

    def test_reaction_suggestions_preserve_direction_and_explicit_stereochemistry(self):
        catalog = {
            22816: ("alpha-D-xylose = alpha-D-xylulofuranose", "EC:5.3.1.5",
                    [(1, {"alpha-d-xylose"})], [(1, {"alpha-d-xylulofuranose"})]),
        }
        directions = {22816: (22817, 22818, 22819)}
        with (patch("enzyme_miner.reactions.verified_catalog", return_value=catalog),
              patch("enzyme_miner.reactions.direction_groups", return_value=(directions, {}))):
            result, = suggest_reactions("D-木糖 → D-木酮糖")
            self.assertEqual(result["rhea_id"], 22817)
            self.assertEqual(result["record"]["ec"], ["5.3.1.5"])
            self.assertEqual(suggest_reactions("D-xylulose -> D-xylose")[0]["rhea_id"], 22818)
            self.assertEqual(suggest_reactions("D-xylose <=> D-xylulose")[0]["rhea_id"], 22819)
            self.assertEqual(suggest_reactions("L-xylose -> D-xylulose"), [])
            self.assertEqual(suggest_reactions("beta-D-xylose -> D-xylulose"), [])

    def test_common_fructose_and_allulose_names_offer_the_open_chain_reaction(self):
        for submitted in ("D-Fructose -> D-Allulose", "D-果糖 → D-阿洛酮糖", "D-fructose -> D-psicose"):
            with self.subTest(submitted=submitted):
                with self.assertRaises(ReactionChoicesRequired) as waiting:
                    execute(submitted, require_reaction_choices=True, reaction_lookup_online=False)
                option, = waiting.exception.steps[0]["choices"]
                self.assertEqual(option["rhea_id"], 42362)
                self.assertEqual(option["record"]["equation"], "keto-D-fructose => D-allulose")
                self.assertTrue(option["requires_confirmation"])

        self.assertEqual(suggest_reactions("D-allulose -> D-fructose")[0]["rhea_id"], 42361)
        self.assertEqual(suggest_reactions("L-fructose -> D-allulose"), [])
        self.assertEqual(suggest_reactions("beta-D-fructopyranose -> D-allulose"), [])

    def test_chorismate_names_match_the_same_direction_and_keep_positional_isomers(self):
        cases = (
            ("Chorismate -> 4-Hydroxybenzoate + Pyruvate", 16506),
            ("Chorismic acid -> 4-hydroxybenzoic acid + pyruvate", 16506),
            ("分支酸 → 4-羟基苯甲酸 + 丙酮酸", 16506),
            ("分支酸 → 對羥基苯甲酸 + 丙酮酸", 16506),
            ("分支酸 → ４–羥基苯甲酸 + 丙酮酸", 16506),
            ("对位羟基苯甲酸 + 丙酮酸 → 分支酸", 16507),
            ("分支酸 → 间羟基苯甲酸 + 丙酮酸", 38316),
        )
        mapping = {17333: 29748, 30763: 17879, 30764: 16193}
        with (patch("enzyme_miner.compound_names.microspecies_index", return_value=mapping),
              patch("enzyme_miner.compound_names.chebi_alias_records", return_value=({}, "not_cached")),
              patch("enzyme_miner.compound_names.rhea_alias_records", return_value=({}, "not_cached")),
              patch("enzyme_miner.compound_names.reaction_chebi_record") as fetch_compound,
              patch("enzyme_miner.compatibility.inputs.pull_interactive") as fetch_reaction):
            for submitted, expected in cases:
                with self.subTest(submitted=submitted):
                    _, (step,), _ = resolve_with_refresh(submitted, False, lambda *_args, **_kwargs: None,
                                                        confirm_reaction=True, query_only=True)
                    self.assertEqual(step["rhea_direction_id"], expected)
        fetch_compound.assert_not_called()
        fetch_reaction.assert_not_called()
        self.assertEqual({normalize(f"{position}-羟基苯甲酸") for position in (2, 3, 4)},
                         {"chebi:16914", "chebi:30764", "chebi:30763"})

    def test_chinese_positional_name_lookup_only_verifies_matching_isomer(self):
        wrong = {"search": [{"id": "Q2", "match": {"text": "间氨基苯甲酸"}}]}
        exact = {"search": [{"id": "Q1", "match": {"text": "对氨基苯甲酸"}}]}
        claims = {"P683": [{"mainsnak": {"datavalue": {"value": "90001"}}}]}
        entries = {"entities": {"Q1": {"claims": claims}}}
        compound = {"chebi_accession": "CHEBI:90001", "name": "4-aminobenzoic acid"}
        with (patch("enzyme_miner.compound_names.wikidata_snapshot", side_effect=[wrong, exact, entries]) as query,
              patch("enzyme_miner.compound_names.reaction_chebi_record", return_value=compound) as verify):
            candidates = set()
            result, status = resolve_compound_name("對位氨基苯甲酸", True, candidates=candidates)
        self.assertEqual((result["chebi"], status, candidates), ("CHEBI:90001", "ok", {90001}))
        self.assertEqual([call.args[1]["search"] for call in query.call_args_list[:2]], ["4-氨基苯甲酸", "对氨基苯甲酸"])
        self.assertEqual(query.call_args.args[1]["ids"], "Q1")
        verify.assert_called_once_with(90001, True)

    def test_unknown_chinese_name_can_be_confirmed_without_guessing_the_isomer(self):
        name = "样品俗名"
        equation = f"chorismate -> {name} + pyruvate"
        events = []

        def record(tool, status, **fields):
            events.append({"tool": tool, "status": status, **fields})

        with patch("enzyme_miner.compound_names.resolve_compound_name", return_value=(None, "no_exact_name")):
            with self.assertRaises(ReactionNotFound) as pending:
                resolve_with_refresh(equation, False, record, confirm_reaction=True, query_only=True)
            detail = reaction_detail("reaction", equation, str(pending.exception), events)
            self.assertEqual(detail["alias_review_names"], [name])
            self.assertEqual([(item["chebi"], item["rhea_id"]) for item in detail["alias_suggestions"][name]],
                             [(17879, 16506), (16193, 38316)])
            self.assertEqual(suggest_reactions(f"chorismate -> 2 {name} + pyruvate", unresolved_name=name), [])
            self.assertEqual(suggest_reactions(f"chorismate -> {name}", unresolved_name=name), [])
            self.assertEqual(suggest_reactions(f"chorismate = {name} + pyruvate", unresolved_name=name), [])
            for text, expected in ((equation, 16506), (f"{name} + pyruvate -> chorismate", 16507)):
                _, (step,), _ = resolve_with_refresh(text, False, record, confirm_reaction=True, query_only=True,
                                                    compound_aliases={name: 17879})
                self.assertEqual(step["rhea_direction_id"], expected)
        self.assertTrue(any(event["status"] == "user_confirmed" and event["chebi"] == "CHEBI:17879" for event in events))

    def test_compound_alias_review_requires_a_verified_chebi_record(self):
        record = {"name": "4-hydroxybenzoate", "chebi_accession": "CHEBI:17879", "default_structure": {"smiles": "O"}}
        with patch("enzyme_miner.compound_names.reaction_chebi_record", side_effect=[record, None]) as lookup:
            name = "样品俗名"
            self.assertEqual(review_compound_aliases({name: "CHEBI:17879"}, True), {
                name: {"name": "4-hydroxybenzoate", "number": 17879, "specific": True},
            })
            with self.assertRaisesRegex(ValueError, "CHEBI:123456789"):
                review_compound_aliases({name: "123456789"}, True)
            with self.assertRaises(ValueError):
                review_compound_aliases({name: "RHEA:16506"}, True)
        self.assertEqual([call.args[0] for call in lookup.call_args_list], [17879, 123456789])

    def test_chebi_hierarchy_uses_whole_reaction_and_reuses_public_snapshots(self):
        parent = {"chebi_accession": "CHEBI:15824", "name": "D-fructose", "default_structure": None,
                  "secondary_ids": ["CHEBI:4118"], "ontology_relations": {"incoming_relations": [
                      {"init_id": 48095, "final_id": 15824, "relation_type": "is a"},
                      {"init_id": 17011, "final_id": 15824, "relation_type": "has functional parent"},
                      {"init_id": 37724, "final_id": 15824, "relation_type": "is enantiomer of"},
                  ]}}
        exact = {"chebi_accession": "CHEBI:27605", "name": "D-allulose", "default_structure": {"smiles": "OCC"}}

        def public_response(url, accept, **kwargs):
            if url.endswith(("/15824/", "/4118/")):
                document = parent
            elif url.endswith("/27605/"):
                document = exact
            elif url.startswith("https://sparql.rhea-db.org/"):
                document = {"results": {"bindings": []}}
            else:
                self.fail(f"Unexpected public query: {url}")
            return json.dumps(document).encode(), {}

        with (patch("enzyme_miner.compound_names.RAW", self.fixture_dir),
              patch("enzyme_miner.compound_names.chebi_snapshot", return_value=None),
              patch("enzyme_miner.compatibility.inputs.pull_interactive", side_effect=public_response) as query):
            cases = ((True, "CHEBI:15824 -> CHEBI:27605", 42362),
                     (False, "CHEBI:27605 -> CHEBI:15824", 42361),
                     (True, "CHEBI:4118 -> CHEBI:27605", 42362))
            for online, equation, expected in cases:
                with self.subTest(equation=equation):
                    with self.assertRaises(ReactionAmbiguous) as pending:
                        resolve_with_refresh(equation, online, lambda *_args, **_kwargs: None,
                                             confirm_reaction=True, query_only=True)
                    choice, = pending.exception.choices
                    self.assertEqual(choice["rhea_id"], expected)
                    evidence, = choice["compound_matches"]
                    self.assertEqual((evidence["parent_chebi"], evidence["chebi"]), (15824, 48095))
                    self.assertTrue(choice["requires_confirmation"])
            queried = [call.args[0] for call in query.call_args_list]
            self.assertEqual(sum(url.endswith("/15824/") for url in queried), 1)
            self.assertEqual(sum(url.startswith("https://sparql.rhea-db.org/") for url in queried), 1)
            self.assertNotIn("CHEBI:17011", str(pending.exception.choices))

    def test_chebi_primary_name_takes_precedence_over_a_local_name_for_a_specific_form(self):
        from enzyme_miner.reactions import verified_catalog

        catalog = {**verified_catalog(), 50000: (
            "D-fructose = D-glucose", "", [(1, {"d-fructose", "d-fructofuranose", "chebi:37721"})],
            [(1, {"d-glucose", "chebi:4167"})],
        )}
        parent = {"chebi_accession": "CHEBI:15824", "name": "D-fructose", "default_structure": None,
                  "ontology_relations": {"incoming_relations": [
                      {"init_id": 48095, "final_id": 15824, "relation_type": "is a"},
                  ]}}
        exact = {"chebi_accession": "CHEBI:27605", "name": "D-allulose", "default_structure": {"smiles": "OCC"}}

        def name_search(kind, endpoint, parameters, sync, license_note, **kwargs):
            number = {"d-fructose": 15824, "d-allulose": 27605}[parameters["term"]]
            return {"results": [{"_source": {"name": parameters["term"], "chebi_accession": f"CHEBI:{number}"}}]}

        with (patch("enzyme_miner.reactions.verified_catalog", return_value=catalog),
              patch("enzyme_miner.compound_names.verified_catalog", return_value=catalog),
              patch("enzyme_miner.compound_names.name_snapshot", side_effect=name_search),
              patch("enzyme_miner.compound_names.reaction_chebi_record", side_effect=lambda number, _: {
                  15824: parent, 27605: exact,
              }.get(number)),
              patch("enzyme_miner.compound_names.rhea_form_descendants", return_value=(set(), "fixture")),
              self.assertRaises(ReactionAmbiguous) as pending):
            resolve_with_refresh("D-fructose -> D-allulose", True, lambda *_args, **_kwargs: None,
                                 confirm_reaction=True, query_only=True)
        choice, = pending.exception.choices
        self.assertEqual(choice["rhea_id"], 42362)
        self.assertEqual(choice["compound_matches"][0]["parent_chebi"], 15824)

    def test_scope_rhea_lookup_preserves_cofactors_and_stoichiometry(self):
        equation = "CHEBI:15824 -> CHEBI:27605"
        columns = "Reaction identifier\tEquation\tEC number\tChEBI identifier\tChEBI name\n"
        rows = ("RHEA:42360\tD-allulose = keto-D-fructose + H(+)\tEC:5.1.3.30\t"
                "CHEBI:27605;CHEBI:48095;CHEBI:15378\tD-allulose;keto-D-fructose;hydron\n")
        forms = {"chebi:15824": {15824: {"relationship": "exact"},
                                48095: {"relationship": "is_a", "parent_chebi": 15824, "source": "fixture"}}}

        def capture_ids(*args, **kwargs):
            kwargs["identifiers"]["chebi:15824"] = {15824}
            return args[0]

        with (patch("enzyme_miner.reactions.verified_catalog", return_value={}),
              patch("enzyme_miner.agent.reaction_confirmation", return_value=[]),
              patch("enzyme_miner.agent.normalize_reaction_names", side_effect=capture_ids),
              patch("enzyme_miner.agent.reaction_form_options", return_value=forms),
              patch("enzyme_miner.compound_names.RAW", self.fixture_dir),
              patch("enzyme_miner.compatibility.inputs.pull_interactive", return_value=((columns + rows).encode(), {})) as query):
            with self.assertRaises(ReactionAmbiguous) as pending:
                resolve_with_refresh(equation, True, lambda *_args, **_kwargs: None,
                                     confirm_reaction=True, query_only=True)
            choice, = pending.exception.choices
            self.assertEqual(choice["rhea_id"], 42362)
            self.assertEqual(choice["record"]["unprovided_participant_labels"], ["H(+)"])
            self.assertEqual(parse_qs(urlsplit(query.call_args.args[0]).query)["query"],
                             ["chebi:15824 AND chebi_exact:27605"])
            query.reset_mock()
            with self.assertRaises(ReactionAmbiguous):
                resolve_with_refresh(equation, False, lambda *_args, **_kwargs: None,
                                     confirm_reaction=True, query_only=True)
            query.assert_not_called()
            with self.assertRaises(ReactionNotFound):
                resolve_with_refresh("2 " + equation, False, lambda *_args, **_kwargs: None,
                                     confirm_reaction=True, query_only=True)

    def test_ontology_suggestions_list_distinct_structures_and_keep_explicit_ids(self):
        catalog = {
            42360: ("D-allulose = keto-D-fructose", "", [(1, {"chebi:27605"})], [(1, {"chebi:48095"})]),
            50000: ("D-allulose = D-fructopyranose", "", [(1, {"chebi:27605"})], [(1, {"chebi:37714"})]),
        }
        options = {"chebi:15824": {number: {"relationship": "is_a", "parent_chebi": 15824}
                                  for number in (48095, 37714)}}
        directions = {42360: (42361, 42362, 42363), 50000: (50001, 50002, 50003)}
        with patch("enzyme_miner.reactions.direction_groups", return_value=(directions, {})):
            choices = suggest_reactions("CHEBI:15824 -> CHEBI:27605", catalog=catalog, compound_options=options)
            self.assertEqual([choice["rhea_id"] for choice in choices], [42362, 50002])
            self.assertEqual(suggest_reactions("CHEBI:37724 -> CHEBI:27605", catalog=catalog, compound_options=options), [])
            self.assertEqual(suggest_reactions("CHEBI:15824 -> 2 CHEBI:27605", catalog=catalog, compound_options=options), [])

    def test_reaction_diagnostics_distinguish_remote_failure_from_no_match(self):
        equation = "CHEBI:15824 -> CHEBI:27605"
        no_match = reaction_detail("reaction", equation, "待核对", [{"tool": "lookup_rhea_reaction", "status": "no_match"}])
        failed = reaction_detail("reaction", equation, "待核对", [{"tool": "lookup_rhea_reaction", "status": "source_unavailable"}])
        self.assertIn("没有找到能核实", no_match["issue"])
        self.assertIn("未能完成联网核对", failed["issue"])

    def test_submitted_seed_cannot_bypass_reaction_confirmation_in_any_workflow(self):
        for workflow in ("auto", "multichannel", "analysis"):
            with (self.subTest(workflow=workflow), patch("enzyme_miner.agent.attach_seeds") as reference,
                  patch("enzyme_miner.multichannel.dispatch") as dispatch):
                with self.assertRaises(ReactionChoicesRequired) as waiting:
                    execute("富马酸 + 氨 → L-天冬氨酸", workflow=workflow, seed_examples="P04807",
                            require_reaction_choices=True, sync=False)
                option, = waiting.exception.steps[0]["choices"]
                self.assertEqual(option["rhea_id"], 16603)
                self.assertEqual(option["record"]["equation"], "fumarate + NH4(+) => L-aspartate")
                reference.assert_not_called()
                dispatch.assert_not_called()

    def test_unresolved_reaction_with_seed_returns_guidance_before_reference_lookup(self):
        for workflow in ("auto", "multichannel", "analysis"):
            with (self.subTest(workflow=workflow), patch("enzyme_miner.agent.recover_reactions"),
                  patch("enzyme_miner.agent.attach_seeds") as reference):
                with self.assertRaisesRegex(ReactionDetailsRequired, "构型.*辅酶") as pending:
                    execute("乙醇 → 乙酸", workflow=workflow, seed_examples="P04807",
                            require_reaction_choices=True, sync=False)
                self.assertEqual(pending.exception.steps[0]["scope"], "reaction")
                reference.assert_not_called()

    def test_documented_generic_confirmation_preserves_direction_and_stoichiometry(self):
        from enzyme_miner.kegg import reaction_confirmation

        cases = {
            "青霉素G + 水 → 6-氨基青霉烷酸 + 苯乙酸": 18694,
            "Phenylacetic acid + 6-aminopenicillanic acid -> Penicillin G + water": 18695,
            "Penicillin G + 2 water -> 6-aminopenicillanic acid + phenylacetic acid": None,
            "Penicillin V + water -> 6-aminopenicillanic acid + phenylacetic acid": None,
        }
        with (patch("enzyme_miner.kegg.direction_groups", return_value=(
                  {18693: (18694, 18695, 18696)}, {18694: (18693, 0)})),
              patch("enzyme_miner.kegg.find_reaction", return_value=("rhea", [{}], "rhea_match"))):
            for equation, expected in cases.items():
                with self.subTest(equation=equation):
                    choices = reaction_confirmation(equation)
                    self.assertEqual([choice["rhea_id"] for choice in choices], [] if expected is None else [expected])
                    for choice in choices:
                        self.assertEqual(choice["confirmation_scope"], "generic_rhea")
                        self.assertEqual(choice["kegg_id"], "R04103")

    def test_identifiers_and_reverse_direction(self):
        self.assertEqual(resolve("CHEBI:4167 + CHEBI:30616 -> D-glucose 6-phosphate + ADP")[0], "rhea_17826")
        _, steps, _ = resolve("RHEA:17827")
        self.assertEqual(steps[0]["equation"], "D-glucose 6-phosphate + ADP + H(+) => D-glucose + ATP")
        self.assertEqual(steps[0]["required_rhea_directions"], [17827, 17828])
        from enzyme_miner.reactions import RAW

        with patch("enzyme_miner.activity.RAW", RAW):
            reactants = resolve_reactants(steps[0])
        self.assertEqual([identifier for _, identifier in reactants], [58225, 456216, 15378])

    def test_acv_aliases_match_without_omitted_cofactors(self):
        substrates = "L-α-Aminoadipic acid + L-Cysteine + L-Valine"
        product = "δ-(L-α-Aminoadipyl)-L-Cysteinyl-D-Valine"
        _, [step], _ = find_reaction(f"{substrates} → {product}")
        self.assertEqual(step["rhea"], [23196])
        self.assertEqual(step["rhea_match"], "partial_equation")
        with self.assertRaises(ReactionNotFound):
            find_reaction(f"{substrates} → {product.replace('D-Valine', 'L-Valine')}")

    def test_complete_long_multidomain_protein_is_accepted(self):
        record = {"primaryAccession": "A6N339", "sequence": {"value": "ACDEFGHIKLMNPQRSTVWY" * 190}}
        with patch("enzyme_miner.agent.verified_snapshot", return_value=record):
            seed = resolve_seed("A6N339", {}, False, lambda *args, **kwargs: None)
        self.assertEqual(seed["length"], 3800)
        record["proteinDescription"] = {"flag": "Fragment"}
        fragment = read_candidate(record, {"rhea": []}, {}, "fixture")
        self.assertEqual(fragment["sequence"], record["sequence"]["value"])
        self.assertTrue(fragment["fragment"])

    def test_nucleotide_seed_uses_only_verified_matching_cds_annotations(self):
        rows = [">Feature gb|MG423617.1|\n", "1\t10\tgene\n", "\t\t\tprotein_id\tgb|ABC12345.1|\n",
                "1\t10\tCDS\n", "\t\t\tprotein_id\tgb|AWK77811.1|\n"]
        self.assertEqual(annotated_proteins(rows, "MG423617.2"), (None, []))
        with tempfile.TemporaryDirectory() as directory, patch("enzyme_miner.seeds.RAW", Path(directory)):
            path, job = nucleotide_feature_job("MG423617")
            path.write_text("".join(rows), encoding="utf-8")
            receipt = path.with_suffix(".ft.meta.json")
            write_json(receipt, {"requested_url": job[1][0], "sha256": digest(path)})
            events = []
            record = lambda tool, status, **fields: events.append((tool, status, fields))
            self.assertEqual(resolve_nucleotide_seed("mg423617", False, record), "AWK77811.1")
            self.assertEqual(events[0][2]["nucleotide"], "MG423617.1")
            path.write_text("".join(rows) + "11\t20\tCDS\n\t\t\tprotein_id\tgb|ABC12345.1|\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "本地没有可校验"):
                resolve_nucleotide_seed("MG423617", False, record)
            write_json(receipt, {"requested_url": job[1][0], "sha256": digest(path)})
            with self.assertRaisesRegex(ValueError, "对应 2 个蛋白.*ABC12345.1.*AWK77811.1"):
                resolve_nucleotide_seed("MG423617", False, record)

    def test_missing_rhea_index_is_refreshed_before_resolving(self):
        from enzyme_miner.reactions import RAW

        query = "RHEA:17826"
        key, steps, route = resolve(query)
        snapshot = RAW / "rhea-reactions.tsv.meta.json"
        original = (RAW / "rhea-reactions.tsv").read_bytes()
        scoped = lookup_filename(query)
        snapshot.unlink()

        def download(name, urls, license_note, *, refresh, timeout):
            self.assertTrue(refresh)
            if name == scoped:
                path = RAW / name
                path.write_bytes(original)
                write_json(path.with_name(path.name + ".meta.json"), {"sha256": digest(path)})
            return {"file": name}

        events = []
        with patch("enzyme_miner.agent.fetch", side_effect=download) as fetch:
            actual_key, actual_steps, actual_route = resolve_with_refresh(
                query, True, lambda *args, **kwargs: events.append(args),
            )
        self.assertEqual((actual_key, actual_route), (key, route))
        self.assertEqual(actual_steps[0]["equation"], steps[0]["equation"])
        self.assertEqual(actual_steps[0]["rhea_snapshot"], scoped)
        self.assertEqual(fetch.call_count, 2)
        self.assertEqual(events, [("refresh_rhea_catalog", "ok"), ("lookup_rhea_reaction", "ok")])

    def test_ambiguity_and_missing_reaction(self):
        with self.assertRaisesRegex(ValueError, "RHEA:17825.*RHEA:11460"):
            resolve("葡萄糖 → 葡萄糖-6-磷酸")
        with self.assertRaisesRegex(ValueError, "未匹配"):
            resolve("D-glucose + ATP -> lactose + AMP")

    def test_reference_annotations_disambiguate_a_partial_reaction(self):
        key, [step], _ = find_reaction("葡萄糖 → 葡萄糖-6-磷酸", reference_ids=[17825])
        self.assertEqual(key, "rhea_17826")
        self.assertTrue(step["reference_resolved_ambiguity"])

    def test_chinese_name_normalization_preserves_coefficients_and_reverse_arrow(self):
        # Use an unregistered synonym so this exercises the mocked refresh, even with local aliases.
        reaction = "乙醇 + 乙酸 ← 2 待解析酯名 + 水"
        events = []
        compound = {"chebi": "CHEBI:27750", "name": "ethyl acetate", "source": "fixture"}
        with patch("enzyme_miner.compound_names.resolve_compound_name", return_value=(compound, "ok")) as lookup, \
                patch("enzyme_miner.compound_names.microspecies_index", return_value={}):
            normalized = normalize_reaction_names(reaction, [reaction], True,
                                                 lambda tool, status, **data: events.append(data))
        self.assertEqual(normalized, "ethanol + acetate ← 2 CHEBI:27750 + h2o")
        lookup.assert_called_once_with("待解析酯名", True, microspecies={})
        self.assertEqual(events[0]["english_name"], "ethyl acetate")

    def test_english_alias_uses_verified_members_and_microspecies(self):
        equation = "L-alpha-aminohexanedioic acid + L-valine + L-cysteine → CHEBI:58572"
        search_result = {"results": [{"_source": {"chebi_accession": "CHEBI:37023", "name": "L-2-aminoadipic acid"}},
                                     {"_source": {"chebi_accession": "CHEBI:58673", "name": "related reagent"}}]}
        exact = {"name": "L-2-aminoadipic acid",
                 "names": {"SYNONYM": [{"name": "L-alpha-aminohexanedioic acid"}]}}
        related = {"name": "related reagent", "definition": "L-alpha-aminohexanedioic acid"}
        events = []
        with patch("enzyme_miner.compound_names.microspecies_index", return_value={37023: 58672}), \
                patch("enzyme_miner.compound_names.name_snapshot", side_effect=[
                    {"results": {"bindings": []}}, search_result,
                ]), patch("enzyme_miner.compound_names.chebi_snapshot",
                          side_effect=lambda identifier, sync: {37023: exact, 58673: related}[identifier]):
            _, [step], _ = resolve_with_refresh(equation, False, lambda *args, **fields: events.append(fields))
        self.assertEqual(step["rhea"], [23196])
        self.assertEqual(step["input_equation"], equation)
        self.assertEqual(events[0]["matched_chebi"], "CHEBI:37023")
        self.assertEqual(events[0]["chebi"], "CHEBI:58672")

    def test_exact_alias_does_not_merge_distinct_stereoisomers(self):
        with patch("enzyme_miner.compound_names.rhea_alias_records",
                   return_value=({422: "(S)-lactic acid", 42111: "(R)-lactic acid"}, "ok")):
            self.assertEqual(resolve_compound_name("lactic acid", False, microspecies={422: 16651, 42111: 16004}),
                             (None, "ambiguous"))

    def test_ambiguous_alias_is_named_in_the_match_error(self):
        equation = "sugar alias + ATP → D-glucose 6-phosphate + ADP"
        with patch("enzyme_miner.compound_names.rhea_alias_records",
                   return_value=({4167: "D-glucose", 17314: "L-glucose"}, "ok")):
            with self.assertRaisesRegex(ReactionNotFound, "别名「sugar alias」对应多个化合物"):
                resolve_with_refresh(equation, False, lambda *args, **fields: None)

    def test_explicit_chain_can_link_a_verified_intermediate_alias(self):
        first = "D-glucose + ATP → D-glucose 6-phosphate + ADP"
        second = "6-O-phosphono-D-glucose + H2O → D-glucose + phosphate"
        compound = {"chebi": "CHEBI:58225", "name": "D-glucose 6-phosphate", "source": "fixture"}
        def lookup(name, sync, *, microspecies):
            return (compound, "ok") if name == "6-o-phosphono-d-glucose" else (None, "no_exact_name")

        with patch("enzyme_miner.compound_names.resolve_compound_name", side_effect=lookup), \
                patch("enzyme_miner.compound_names.microspecies_index", return_value={}):
            _, steps, _ = resolve_with_refresh(first + "\n" + second, False, lambda *args, **fields: None)
        self.assertEqual([step["input_equation"] for step in steps], [first, second])
        self.assertEqual(steps[0]["rhea"], [17825])
        self.assertEqual(steps[1]["input_intermediates"], ["chebi:58225"])

    def test_chinese_name_with_multiple_chemical_identifiers_is_not_replaced(self):
        def entity(identifier):
            return {"claims": {"P683": [{"mainsnak": {"datavalue": {"value": identifier}}}]}}

        names = {"search": [{"id": identifier, "match": {"text": "化合物"}} for identifier in ("Q1", "Q2")]}
        entities = {"entities": {"Q1": entity("27750"), "Q2": entity("77700")}}
        with patch("enzyme_miner.compound_names.wikidata_snapshot", side_effect=[names, entities]), \
                patch("enzyme_miner.compound_names.chemical_record") as verify:
            self.assertEqual(resolve_compound_name("化合物", True), (None, "ambiguous"))
        verify.assert_not_called()

    def test_name_lookup_uses_proxy_download_and_reuses_verified_snapshot(self):
        payload = {"search": [{"id": "Q1"}]}

        def serve(_url, destination, _accept, _timeout, proxy):
            self.assertEqual(proxy, "http://127.0.0.1:3128")
            write_json(destination, payload)
            return ""

        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            config = folder / "network.local.json"
            write_json(config, {"https_proxy": "http://127.0.0.1:3128"})
            with patch("enzyme_miner.compound_names.RAW", folder), patch("enzyme_miner.sources.RAW", folder), \
                    patch("enzyme_miner.sources.NETWORK_CONFIG", config), patch("enzyme_miner.sources.getproxies", return_value={}), \
                    patch("enzyme_miner.sources.download_through_proxy", side_effect=serve) as download:
                parameters = {"action": "wbsearchentities", "search": "测试化合物"}
                self.assertEqual(wikidata_snapshot("names", parameters, True), payload)
                self.assertEqual(wikidata_snapshot("names", parameters, False), payload)
                download.assert_called_once()

    def test_hydroxyphenylglycine_name_keeps_stereochemistry(self):
        with patch("enzyme_miner.compound_names.chemical_record", side_effect=lambda number, _: {"chebi": number}):
            self.assertEqual(resolve_compound_name("l-对羟基苯甘氨酸", True), ({"chebi": 31755}, "ok"))
            self.assertEqual(resolve_compound_name("d-对羟基苯甘氨酸", True), ({"chebi": 57475}, "ok"))

    def test_ketoadipyl_alias_maps_to_same_intermediate_on_both_sides(self):
        equation = "test substrate → α-Ketoadipyl-7-ACA\nalpha-Ketoadipyl-7-ACA → test product"
        acid = {"name": "7-(5-carboxy-5-oxopentanamido)cephalosporanic acid", "chebi": "CHEBI:15838",
                "source": "https://www.ebi.ac.uk/chebi/CHEBI:15838"}
        with patch("enzyme_miner.compound_names.chemical_record", return_value=acid) as read, \
                patch("enzyme_miner.compound_names.rhea_alias_records", return_value=({}, "no_exact_name")), \
                patch("enzyme_miner.compound_names.chebi_alias_records", return_value=({}, "no_exact_name")), \
                patch("enzyme_miner.compound_names.microspecies_index", return_value={15838: 57536}):
            normalized = normalize_reaction_names(equation, equation.splitlines(), False, lambda *args, **kwargs: None)
        self.assertEqual(normalized, "test substrate → CHEBI:57536\nCHEBI:57536 → test product")
        read.assert_called_once_with(15838, False)

    def test_kegg_fallback_requires_matching_direction_and_chemical_evidence(self):
        from enzyme_miner.kegg import match_reaction, recover_reactions

        responses = {
            "find/compound/model%20substrate": "C10000\tModel substrate",
            "find/compound/model%20product": "C10001\tModel product",
            "link/reaction/C10000+C10001": (
                "cpd:C10000\trn:R09001\ncpd:C10001\trn:R09001\n"
            ),
            "get/R09001": "ENTRY       R09001 Reaction\nEQUATION    C10000 + C00001 <=> C10001\n///",
        }
        equation = "model substrate + water → model product"
        step = {"id": "step_1", "label": "第 1 步 · model", "equation": equation,
                "rhea": [], "seed_recoverable": True, "resolution_error": "Rhea 未匹配"}
        with patch("enzyme_miner.kegg.snapshot", side_effect=lambda name, sync: responses.get(name, "")):
            self.assertEqual(match_reaction(equation, False), (None, "no_catalyst_evidence"))
            self.assertEqual(match_reaction("model product → model substrate + water", False), (None, "no_match"))
            with patch("enzyme_miner.kegg.EVIDENCE", {"R09001": {"chemical_source": "https://example.com/paper"}}):
                recover_reactions([step], False, lambda *args, **kwargs: None)
        self.assertEqual(step["role"], "chemical")
        self.assertEqual(step["label"], "第 1 步 · KEGG:R09001")
        self.assertNotIn("resolution_error", step)

    def test_unversioned_protein_resolves_exact_versioned_accession(self):
        events = []
        record = lambda tool, status, **fields: events.append((tool, status, fields))
        with patch("enzyme_miner.agent.verified_fasta", return_value={"BAB21578.1": "ACDEFGHIKLMNPQRSTVWY" * 3}), \
                patch("enzyme_miner.agent.seed_database_records", return_value=[]):
            self.assertEqual(resolve_seed("BAB21578", {}, False, record)["accession"], "BAB21578.1")
            with self.assertRaisesRegex(ValueError, "未核验到示例酶 BAB21578.2"):
                resolve_seed("BAB21578.2", {}, False, record)
        self.assertEqual(events, [("resolve_protein_version", "ok", {"submitted": "BAB21578", "protein": "BAB21578.1"})])

    def test_uniref_family_lookup_uses_complete_members_not_preview(self):
        seed = {"accession": "Q93D82", "name": "Halohydrin dehalogenase"}
        cluster = {"id": "UniRef50_Q93D82", "memberCount": 97, "members": ["Q93D82"]}
        accession_list = [f"Q1A{index:03d}" for index in range(96)]
        members = {"records": [{"accessions": [acc]} for acc in [*accession_list, seed["accession"]]],
                   "complete": True, "error": None}
        with patch("enzyme_miner.agent.seed_database_records", return_value=[cluster]), \
                patch("enzyme_miner.agent.uniref_members", return_value=members):
            self.assertEqual(seed_family_lookup([seed], True, None), ([seed["name"]], accession_list))

    def test_protein_identifier_normalizes_copy_formats(self):
        for submitted, expected in ((" ＷＰ １３２５８５１４５．１ ", "WP_132585145.1"),
                                    (">sp|P04807|HXKB_YEAST", "P04807"), ("BAB 21578.", "BAB21578"),
                                    ("ScAldO", "ScAldO")):
            with self.subTest(submitted=submitted):
                self.assertEqual(normalize_seed_identifier(submitted), expected)

    def test_unique_protein_prefix_is_verified_against_complete_record(self):
        events = []
        payload = {"results": [{"primaryAccession": "P04807"}]}
        record = lambda tool, status, **fields: events.append((tool, status, fields))
        with patch("enzyme_miner.agent.verified_snapshot", return_value=payload), \
                patch("enzyme_miner.agent.read_json", return_value={"total_hits": 1}), \
                patch("enzyme_miner.agent.read_exact_seed", return_value={"accession": "P04807"}) as exact:
            self.assertEqual(resolve_seed("p0480", {}, False, record), {"accession": "P04807"})
        exact.assert_called_once_with("P04807", {}, False, record)
        self.assertEqual(events, [("resolve_protein_completion", "ok", {"submitted": "p0480", "protein": "P04807"})])

    def test_prefix_needs_unique_match_across_all_search_pages(self):
        payload = {"esearchresult": {"count": "8", "idlist": ["BAB21578.1"]}}
        with patch("enzyme_miner.agent.verified_snapshot", return_value=payload), \
                patch("enzyme_miner.agent.read_exact_seed") as exact:
            with self.assertRaisesRegex(ValueError, "匹配多个蛋白编号.*BAB21578.1"):
                resolve_seed("BAB2157*", {}, False, None)
        exact.assert_not_called()

    def test_offline_prefix_without_verified_snapshot_prompts_for_lookup(self):
        with patch("enzyme_miner.agent.verified_snapshot", return_value=None), \
                patch("enzyme_miner.agent.fetch") as fetch:
            with self.assertRaisesRegex(ValueError, "请开启联网查询"):
                resolve_seed("A0A2K0XCZ", {}, False, None)
        fetch.assert_not_called()

    def test_pubchem_fallback_requires_unique_and_stereospecific_structure(self):
        name = "ethyl (s)-4-chloro-3-hydroxybutanoate"
        achiral = {"CID": 1, "SMILES": "CCOC(=O)CC(CCl)O"}
        chiral = {"CID": 2, "SMILES": "CCOC(=O)C[C@@H](CCl)O"}
        for rows, expected in (([achiral], None), ([chiral, achiral], None), ([chiral], 2)):
            with patch("enzyme_miner.activity.verified_snapshot", return_value={"PropertyTable": {"Properties": rows}}):
                result = pubchem_reactant(name, False)
                self.assertEqual(result and result["pubchem_cid"], expected)

    def test_activity_uses_unique_reaction_structure_for_unresolved_alias(self):
        step = {"equation": "CHEBI:900 + ATP → testate-5-phosphate + ADP", "rhea": [], "stage": 1,
                "input_equation": "testate + ATP → testate-5-phosphate + ADP"}
        products = [(1, {"(r)-5-phosphotestate", "chebi:12"}), (1, {"adp", "chebi:13"})]
        reaction = ("", "", [(1, {"(r)-testate", "chebi:11"}), (1, {"atp", "chebi:14"})], products)
        alternate = ("", "", [(1, {"(s)-testate", "chebi:15"}), (1, {"atp", "chebi:14"})], products)
        substrate = {"name": "(R)-testate", "smiles": "C[C@H](O)Cl", "chebi": "CHEBI:11"}
        with patch("enzyme_miner.activity.resolve_reactants", return_value=[("chebi:900", 900), ("atp", None)]), \
                patch("enzyme_miner.activity.verified_catalog", return_value={1: reaction}) as catalog, \
                patch("enzyme_miner.activity.chemical_record", side_effect=lambda cid, _: substrate if cid == 11 else None), \
                patch("enzyme_miner.activity.pubchem_reactant", return_value={"name": "ATP", "smiles": "ATP"}):
            resolved = activity_context(step, {}, False)
            self.assertEqual(resolved["reactants"][0]["reference_reaction"], "https://www.rhea-db.org/rhea/1")
            self.assertEqual(resolved["missing_reactants"], [])
            catalog.return_value[2] = alternate
            ambiguous = activity_context(step, {}, False)
            self.assertEqual(ambiguous["missing_reactants"], ["chebi:900"])
            self.assertFalse(ambiguous["substrate"])

    def test_reference_lookup_failure_preserves_other_steps(self):
        steps = [{"id": name, "label": name, "role": role, "rhea": [number]}
                 for name, role, number in (("a", "chemical", 10), ("b", "core", 20), ("c", "core", 30))]
        events = []
        seed = {"accession": "P04807", "ec": [], "reactions": [{"rhea": [30]}]}
        with patch("enzyme_miner.agent.resolve_seed", side_effect=[ValueError("源接口失败"), seed]) as lookup:
            attach_seeds("test", steps, ["Q5FB93", "P04807", "P04807"], True,
                         lambda tool, status, **data: events.append((tool, status, data)))
        self.assertEqual(lookup.call_count, 2)
        self.assertNotIn("seed_records", steps[0])
        self.assertNotIn("seed_records", steps[1])
        self.assertEqual(steps[2]["seed_records"], [seed])
        matches = [event for event in events if event[0] == "match_seed_reaction"]
        self.assertEqual([(status, data["submitted"]) for _, status, data in matches],
                         [("unavailable", "Q5FB93"), ("ok", "P04807")])

    def test_reference_assignment_uses_reaction_and_direction_instead_of_position(self):
        steps = [{"id": "s1", "label": "First", "role": "core", "rhea": [100],
                  "required_rhea_directions": [101, 103], "opposite_rhea_id": 102},
                 {"id": "s2", "label": "Second", "role": "core", "rhea": [200]}]
        first = {"accession": "P04807", "ec": [],
                 "reactions": [{"rhea": [100], "physiological_rhea": [101]}]}
        opposite = {"accession": "P07662", "ec": [],
                    "reactions": [{"rhea": [100], "physiological_rhea": [102]}]}
        second = {"accession": "Q5FB93", "ec": [], "reactions": [{"rhea": [200]}]}
        with patch("enzyme_miner.agent.resolve_seed", side_effect=[second, opposite, first]):
            attach_seeds("test", steps, ["Q5FB93", "P07662", "P04807"], False, lambda *args, **kwargs: None)
        self.assertEqual([step["seed_records"] for step in steps], [[first], [second]])

    def test_fasta_records_and_checksum_lookup_require_the_exact_submitted_sequence(self):
        from enzyme_miner.agent import resolve_example_sequence
        from enzyme_miner.seeds import submitted_sequence

        sequence = "ACDEFGHIKLMNPQRSTVWY" * 2
        fasta = f">Example\n{sequence[:20]}\n{sequence[20:]}\n>Other\n{sequence}\n"
        entries = examples("", fasta)
        self.assertEqual([submitted_sequence(entry) for entry in entries], [sequence, sequence])
        wrapped = f"{sequence[:20]}\n{sequence[20:]}"
        self.assertEqual(examples("", wrapped), [wrapped])
        self.assertIsNone(submitted_sequence("Glutaryl aminocephalosporanic acid acylase"))
        snapshot = [{"sequence": {"value": sequence}, "uniProtKBAccessions": ["P04807", "Q5FB93"]}]
        records = [
            {"primaryAccession": "P04807", "sequence": {"value": sequence}},
            {"primaryAccession": "Q5FB93", "sequence": {"value": sequence[::-1]}},
        ]
        with patch("enzyme_miner.agent.seed_database_records", side_effect=[snapshot, records]):
            row, = resolve_example_sequence(sequence, entries[0], {}, True, lambda *args, **kwargs: None)
        self.assertEqual(row["accession"], "P04807")

    def test_alternate_provider_preserves_reaction_and_sequence(self):
        official = {
            "accession": "Q5FB93", "info": {"type": "Swiss-Prot"},
            "sequence": {"sequence": "ACDEFGHIKLMNPQRSTVWY" * 2},
            "comments": [{"type": "CATALYTIC_ACTIVITY", "reaction": {
                "name": "test", "ecNumber": "1.5.1.21", "dbReferences": [{"type": "Rhea", "id": "RHEA:12524"}],
            }}],
        }
        row = read_candidate(normalize_ebi_protein(official), {"rhea": []}, {}, "ebi")
        self.assertEqual(row["accession"], "Q5FB93")
        self.assertEqual(row["ec"], ["1.5.1.21"])
        self.assertEqual(row["reactions"][0]["rhea"], [12524])

    def test_direction_specific_evidence(self):
        _, steps, _ = resolve("RHEA:17827")
        reaction = {
            "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:17826"}],
            "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "1"}],
        }
        entry = {
            "primaryAccession": "TEST",
            "entryType": "UniProtKB reviewed (Swiss-Prot)",
            "sequence": {"value": "ACDEFGHIKLMNPQRSTVWY" * 2},
            "comments": [{"commentType": "CATALYTIC ACTIVITY", "reaction": reaction}],
        }
        directions = {17826: 17825, 17827: 17825}
        self.assertEqual(read_candidate(entry, steps[0], directions, "test")["evidence"], "B")
        reaction["reactionCrossReferences"][0]["id"] = "RHEA:17827"
        self.assertEqual(read_candidate(entry, steps[0], directions, "test")["evidence"], "A")

        reaction["reactionCrossReferences"][0]["id"] = "RHEA:17825"
        evidence = {"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "2"}
        annotation = {"reactionCrossReference": {"database": "Rhea", "id": "RHEA:17827"}, "evidences": [evidence]}
        entry["comments"][0]["physiologicalReactions"] = [annotation]
        self.assertEqual(read_candidate(entry, steps[0], directions, "test")["evidence"], "A")
        annotation["reactionCrossReference"]["id"] = "RHEA:17826"
        self.assertEqual(read_candidate(entry, steps[0], directions, "test")["evidence"], "B")

    def test_choices_prefer_supported_direction_over_opposite_only(self):
        def option(identifier, opposite, equation):
            return {"rhea_id": identifier, "record": {
                "id": "reaction", "label": f"RHEA:{identifier}", "equation": equation, "role": "core",
                "required_rhea_directions": [identifier], "opposite_rhea_id": opposite,
            }}

        step = {"id": "step_1", "label": "第 1 步 · A → B", "equation": "A → B", "resolution_error": "多条匹配",
                "reaction_choices": [option(101, 102, "A + X => B + Y"), option(202, 201, "A + Y => B + X")]}
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "rhea2uniprot_sprot.tsv"
            path.write_text("RHEA_ID\tDIRECTION\tMASTER_ID\tID\n101\tLR\t100\tP12345\n201\tLR\t200\tP23456\n",
                            encoding="utf-8")
            write_json(path.with_suffix(".tsv.meta.json"), {"sha256": digest(path)})
            with patch("enzyme_miner.agent.RAW", path.parent):
                record = lambda *args, **kwargs: None
                choices = review_reaction_choices([step], {"step_1": 202}, False, record)
                apply_reaction_choices([step], choices, record)
        self.assertEqual(step["selected_reaction"], 101)
        self.assertEqual(step["direction_evidence"]["accessions"], ["P12345"])
        self.assertEqual(step["excluded_reaction_directions"][0]["opposite_rhea_id"], 201)

    def test_chain_with_user_hints(self):
        request = "甘油->甘油酸->丙酮酸;甘油氧化酶;脱水酶;例如ScAldO,PuDHT"
        reaction, _, _ = interpret(request)
        _, steps, route = resolve(reaction)
        self.assertEqual(route, "explicit_chain")
        self.assertEqual([step["id"] for step in steps], ["step_1", "step_2"])
        self.assertEqual([step["source_case"] for step in steps], [
            "literature_glycerol_oxidation", "literature_glycerate_dehydration",
        ])
        self.assertEqual([step["experiments"][0]["name"] for step in steps], ["ScAldO", "PuDHT"])

    def test_chain_reports_unmatched_step_without_discarding_matches(self):
        _, steps, route = resolve("甘油 → 甘油酸 → 乳糖")
        self.assertEqual(route, "explicit_chain")
        self.assertEqual(steps[0]["experiments"][0]["name"], "ScAldO")
        self.assertIn("未匹配", steps[1]["resolution_error"])

    def test_linkage_arrow_and_reaction_arrow_are_distinct(self):
        equation = "[(1->4)-alpha-D-glucosyl](n) + phosphate -> [(1->4)-alpha-D-glucosyl](n-1) + G1P"
        left, arrow, right = equation_parts(equation)
        self.assertEqual(arrow, "->")
        self.assertEqual(left[0], (1, "[(1->4)-alpha-d-glucosyl](n)"))
        self.assertEqual(right[0], (1, "[(1->4)-alpha-d-glucosyl](n-1)"))
        self.assertEqual(normalize("Ribose 5-phosphate (R5P)"), "ribose 5-phosphate")
        self.assertEqual(normalize("NAD(+)"), "nad(+)")
        self.assertEqual(normalize("(R)-glycerate"), "(r)-glycerate")

    def test_glucosylglycerate_shorthand_keeps_verified_reactants_without_local_rhea(self):
        _, steps, route = resolve("Maltodextrin → Glucose-1-phosphate (G1P) → Glucosylglycerate (GG)")
        self.assertEqual(route, "explicit_chain")
        self.assertEqual([step["lookup"] for step in steps], [["2.4.1.1"], ["2.4.1.352"]])
        self.assertIn("+ phosphate", steps[0]["equation"].split(" -> ")[0])
        self.assertIn("(R)-glycerate", steps[1]["equation"].split(" -> ")[0])
        self.assertIsNone(find_literature("beta-D-glucose 1-phosphate -> glucosylglycerate"))

    def test_generic_polymer_formula_prevents_activity_prediction_using_a_repeat_unit(self):
        record = {
            "name": "variable glucan", "chebi_accession": "CHEBI:15444",
            "default_structure": {"smiles": "OCC"},
            "chemical_data": {"formula": "(C6H10O5)<i>n</i>.H2O"},
        }
        with patch("enzyme_miner.activity.chebi_snapshot", return_value=record):
            context = activity_context({"activity_reactants": [15444], "stage": 1}, {}, False)
        self.assertEqual(context["missing_reactants"], ["variable glucan"])
        self.assertEqual(context["substrate"], "")

    def test_complete_equations_keep_step_specific_reactants_and_products(self):
        first = "D-glucose + ATP → D-glucose 6-phosphate + ADP"
        second = "D-glucose 6-phosphate + H2O → D-glucose + phosphate"
        for separator in ("\n", "；"):
            reaction, _, _ = interpret(first + separator + second)
            _, steps, route = resolve(reaction)
            self.assertEqual(route, "explicit_chain")
            self.assertEqual([step["input_equation"] for step in steps], [first, second])
            self.assertEqual(steps[0]["rhea"], [17825])
            [link] = reaction_links({"steps": steps})
            self.assertEqual(link["intermediates"], ["d-glucose 6-phosphate"])
            self.assertEqual(link["status"], "方程式中间体已匹配")

    def test_full_equations_recognize_known_aliases_and_check_order(self):
        _, steps, _ = resolve("甘油 → D-甘油酸\n(R)-glycerate → 丙酮酸")
        self.assertEqual(steps[1]["input_intermediates"], ["(r)-glycerate"])
        with self.assertRaisesRegex(ValueError, "第 1 条的产物与第 2 条的底物没有匹配"):
            resolve("甘油 → 甘油酸\n乳糖 → 葡萄糖")

    def test_name_refresh_preserves_separate_equation_boundaries(self):
        # Use an unregistered synonym so this exercises the mocked refresh, even with local aliases.
        first = "乙醇 + 乙酸 → 待解析酯名 + 水"
        second = "待解析酯名 + 水 → 乙醇 + 乙酸"
        compound = {"chebi": "CHEBI:27750", "name": "ethyl acetate", "source": "fixture"}
        with patch("enzyme_miner.compound_names.resolve_compound_name", return_value=(compound, "ok")):
            normalized = normalize_reaction_names(first + "\n" + second, [first], False, lambda *_args, **_kwargs: None)
            _, steps, _ = resolve_with_refresh(first + "\n" + second, False, lambda *_args, **_kwargs: None)
        self.assertEqual(normalized, "ethanol + acetate → CHEBI:27750 + h2o\nCHEBI:27750 + h2o → ethanol + acetate")
        self.assertEqual([step["input_equation"] for step in steps], [first, second])
        self.assertIn("chebi:27750", steps[1]["input_intermediates"])

    def test_literature_fallback_accepts_chinese_names_with_matching_abbreviations(self):
        _, steps, route = resolve("L-赖氨酸 → 2-酮-6-氨基己酸（2K6AC） → 5-氨基戊醛 → 5-氨基戊酸（5-AVA）")
        self.assertEqual(route, "explicit_chain")
        self.assertEqual([step["experiments"][0]["accession"] for step in steps],
                         ["AWK77811.1", "AIS03677.1", "NP_415903.4"])
        self.assertEqual(steps[1]["lookup"], ["4.1.1.72"])
        self.assertEqual(steps[1]["rhea"], [])
        self.assertNotIn("resolution_error", steps[1])

    def test_rhea_search_uses_main_compounds_even_with_cofactors_first(self):
        reaction = "2-oxoglutarate + O2 + L-pipecolic acid -> CO2 + succinate + cis-3-hydroxypipecolic acid"
        self.assertEqual(lookup_query(reaction), '"l-pipecolate" AND "cis-3-hydroxy-l-pipecolate"')
        self.assertEqual(lookup_query("ATP -> ADP + phosphate"), '"atp" AND "adp"')

    def test_reaction_publications_searches_both_compounds_outside_analogy_rules(self):
        reaction = "L-pipecolic acid + 2-oxoglutarate + O2 -> cis-3-hydroxypipecolic acid + succinate + CO2"
        with patch("enzyme_miner.residues.literature_snapshot", return_value={"status": "ok"}) as search:
            self.assertEqual(publication_leads(reaction, True), {"status": "ok"})
        _, urls, sync = search.call_args.args
        query = parse_qs(urlsplit(urls[0]).query)["query"][0]
        self.assertIn('TITLE_ABS:"l-pipecolic acid"', query)
        self.assertIn('TITLE_ABS:"cis-3-hydroxypipecolic acid"', query)
        self.assertNotIn("2-oxoglutarate", query)
        self.assertTrue(sync)

    def test_reaction_publications_retains_names_after_identifier_normalization(self):
        original = "test substrate → Test product"
        normalized = "test substrate → CHEBI:123456"
        with patch("enzyme_miner.residues.literature_snapshot", return_value={"status": "ok"}) as search:
            publication_leads(normalized, True, input_equation=original)
        _, urls, _ = search.call_args.args
        query = parse_qs(urlsplit(urls[0]).query)["query"][0]
        self.assertIn('(TITLE_ABS:"test substrate") AND (TITLE_ABS:"chebi:123456" OR TITLE_ABS:"test product")', query)

    def test_verified_cis_3_literature_record_keeps_product_stereochemistry(self):
        reaction = "L-pipecolic acid + O2 + 2-oxoglutarate -> (2S,3R)-3-hydroxypipecolic acid + CO2 + succinate"
        _, [step], route = find_literature(reaction)
        self.assertEqual(route, "literature_match")
        self.assertEqual(step["rhea"], [])
        self.assertEqual(step["experiments"][0]["accession"], "CBL93717.1")
        self.assertEqual(step["alternatives"][0]["accession"], "CAJ61202.1")
        self.assertIsNone(find_literature(reaction.replace("(2S,3R)", "(2S,3S)")))

    def test_danshensu_literature_preserves_nadh_reduction_direction_and_reference(self):
        reaction = "3-(3,4-Dihydroxyphenyl)pyruvate + NADH + H⁺ → (R)-Danshensu + NAD⁺"
        key, (step,), route = resolve(reaction)
        self.assertEqual((key, route), ("literature_r_danshensu_reduction", "literature_match"))
        self.assertEqual(step["rhea"], [57408])
        self.assertEqual(step["rhea_direction_id"], 57410)
        self.assertEqual(step["opposite_rhea_id"], 57409)
        self.assertEqual([[part["chebi"] for part in side] for side in step["rhea_participants"]],
                         [[29055, 57945, 15378], [71492, 57540]])
        self.assertEqual(step["sequence_accessions"], ["KRL27985.1"])
        self.assertEqual(step["doi"], "10.1021/acssynbio.2c00552")
        self.assertEqual(resolve("RHEA:57410"), (key, [step], route))
        for other in (57408, 57409, 57411):
            with self.subTest(rhea_id=other):
                self.assertIsNone(find_literature(f"RHEA:{other}"))
        self.assertIsNone(find_literature(reaction.replace("NADH", "NADPH").replace("NAD⁺", "NADP⁺")))
        self.assertIsNone(find_literature(reaction.replace("(R)-Danshensu", "(S)-Danshensu")))

    def test_ncbi_reference_annotation_can_supply_family_terms_without_uniprot(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "reference.fasta")
            path.write_text(">ABC12345.1 putative hydroxyacid dehydrogenase [Example species]\nACDE\n", encoding="utf-8")
            name, organism = ncbi_fasta_description(path, "ABC12345.1")
            self.assertEqual(organism, "Example species")
        seed = {"accession": "ABC12345.1", "name": name, "source": "https://www.ncbi.nlm.nih.gov/protein/ABC12345.1"}
        self.assertEqual(seed_family_lookup([seed], False, None), (["hydroxyacid dehydrogenase"], []))

    def test_analogy_requires_matching_chemistry_and_retains_hypothesis_grade(self):
        from enzyme_miner.reactions import equation_parts

        catalog = {}
        for identifier, equation in (
            (25294, "acetaldehyde + NAD(+) + H2O = acetate + NADH + 2 H(+)"),
            (25298, "acetaldehyde + NADP(+) + H2O = acetate + NADPH + 2 H(+)"),
        ):
            lhs, _, rhs = equation_parts(equation)
            left, right = ([(n, frozenset({term})) for n, term in side] for side in (lhs, rhs))
            catalog[identifier] = (equation, "", left, right)
        target = "heptanal + NADP(+) + H2O -> heptanoate + NADPH + 2 H(+)"
        step = unmatched_step(target, ReactionNotFound("Rhea 未匹配"))
        with patch("enzyme_miner.discovery.verified_catalog", return_value=catalog):
            expand_analogy(step, False)
        self.assertEqual(step["discovery_method"], "reaction_analogy")
        self.assertEqual(step["related_rhea"], [25298])
        self.assertEqual(step["rhea"], [])
        reaction = {"reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:25298"}],
                    "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "1"}]}
        record = {"primaryAccession": "TEST", "entryType": "UniProtKB reviewed (Swiss-Prot)",
                  "sequence": {"value": "ACDEFGHIKLMNPQRSTVWY" * 2},
                  "comments": [{"commentType": "CATALYTIC ACTIVITY", "reaction": reaction}]}
        candidate = read_candidate(record, step, {}, "fixture")
        self.assertEqual(candidate["evidence"], "C")
        self.assertFalse(candidate["exact_reaction_annotation"])

    def test_ranking_keeps_all_pairs_and_preserves_unknown_evidence(self):
        def candidate(accession, kcat, tm=None):
            return {"accession": accession, "evidence": "B", "performance": {"kcat": kcat, "tm": tm}}

        upstream = {"id": "first", "label": "First", "role": "core",
                    "parsed": {"reactants": {"a": 1}, "products": {"b": 1, "ATP": 1}}}
        downstream = {"id": "second", "label": "Second", "role": "core",
                      "parsed": {"reactants": {"b": 1, "ATP": 1}, "products": {"c": 1}}}
        result = {"steps": [upstream, downstream], "compatibility": None,
                  "candidate_pool": {"first": [candidate("a1", 0), candidate("a2", 2)],
                                     "second": [candidate("b1", 0), candidate("b2", 3, 45)]}}
        ranking = prepare_ranking(result)
        self.assertEqual(ranking["count"], 4)
        self.assertEqual(ranking["links"][0]["intermediates"], ["b"])
        rows = list(ranked_combinations([group["members"] for group in ranking["groups"]]))
        self.assertEqual([row["accessions"] for row in rows],
                         [("a2", "b2"), ("a1", "b2"), ("a2", "b1"), ("a1", "b1")])
        self.assertIsNone(rows[0]["scores"]["tm"])
        self.assertLess(rows[0]["coverage"], 1)
        pools_by_accession = [{row["accession"]: row for row in pool} for pool in result["candidate_pool"].values()]
        reason = explain_combination(ranking, rows[0],
                                     [result["candidate_pool"]["first"][1], result["candidate_pool"]["second"][1]],
                                     ranges=group_score_ranges(ranking, pools_by_accession))
        self.assertIn("经b衔接", reason["summary"])
        self.assertIn("共享b", reason["connections"][0])
        self.assertIn("待验证", reason["limits"][0])
        self.assertEqual(reason["contributions"][2],
                         {"label": "热稳定性", "points": 5.0, "covered": 1, "missing": ["a2"]})
        self.assertAlmostEqual(sum(item["points"] for item in reason["contributions"]), rows[0]["score"] * 100)
        self.assertAlmostEqual(sum(member["points"] for member in reason["members"]), rows[0]["score"] * 100)
        self.assertIn("a2 10.00 分", reason["summary"])
        self.assertIn("b2 10.00 分", reason["summary"])
        first, second = reason["members"]
        self.assertEqual(first["metrics"]["kcat"]["raw"], "2 s⁻¹")
        self.assertIn("本组范围 0–2", first["metrics"]["kcat"]["reason"])
        self.assertIsNone(first["metrics"]["tm"]["points"])
        self.assertIn("均为 45 °C", second["metrics"]["tm"]["reason"])
        result["candidate_pool"]["second"] = []
        self.assertEqual(prepare_ranking(result)["count"], 0)

    def test_ranking_filters_confirmed_required_site_mismatches(self):
        step = {"id": "r", "label": "reaction", "role": "core"}
        pool = [
            {"accession": accession, "evidence": evidence, "residue_screen": {"review": review}}
            for accession, evidence, review in (
                ("confirmed", "B", "different"), ("pending", "B", "pending"),
                ("advisory", "C", "advisory"), ("experiments", "A", "different"),
            )
        ]
        ranking = prepare_ranking({"steps": [step], "candidate_pool": {"r": pool}})
        self.assertEqual(ranking["excluded_by_sites"], {"r": ["confirmed"]})
        self.assertEqual({row["accession"] for row in ranking["groups"][0]["members"]},
                         {"pending", "advisory", "experiments"})

    def test_verified_structural_site_changes_ranking_only_for_supported_cases(self):
        step = {"id": "r", "label": "reaction", "role": "core"}
        reference = {"accession": "test_reference", "sequence": "ACDEA"}
        rule = {"position": 3, "reference": "D", "adverse": "N", "mode": "prioritize", "metric": "kcat"}
        reference_alignment = {
            "reference_structure": {"type": EXPERIMENTAL_PDB}, "eligible": True, "shared_template": False,
        }
        rows = []
        for identifier, sequence, confidence, taxon in (
            ("matched", "ACDEA", True, 224308), ("caution", "ACNEA", True, 224308),
            ("pending", "ACDEA", False, 224308), ("other_residue", "ACEEA", True, 224308),
            ("outside_scope", "ACDEA", True, None),
        ):
            row = {"accession": identifier, "evidence": "B", "sequence": sequence, "taxonomy_id": taxon,
                   "performance": {"kcat": 1.0},
                   "residue_screen": {
                       "seed_accession": reference["accession"], "sites": [dict(rule)],
                       "structure_alignment": {**reference_alignment, "eligible": confidence},
                       "coordinate_mapping": {i: {"candidate_position": i, "close": True} for i in range(1, 6)},
                   }}
            review_structure_sites(row, {})
            rows.append(row)
        ranked = prepare_ranking({"steps": [step], "candidate_pool": {"r": rows}})["groups"][0]["members"]
        adjustment = {member["accession"]: member["site_adjustment"] for member in ranked}
        self.assertEqual(ranked[0]["accession"], "matched")
        self.assertEqual(ranked[-1]["accession"], "caution")
        self.assertGreater(adjustment["matched"], 0)
        self.assertLess(adjustment["caution"], 0)
        for identifier in ("pending", "other_residue", "outside_scope"):
            self.assertEqual(adjustment[identifier], 0)

    def test_two_seeds_in_one_reaction_rank_pairs_between_their_groups(self):
        step = {"id": "r", "label": "reaction", "role": "core",
                "seed_mining": {"seeds": [{"accession": "s1", "name": "one"}, {"accession": "s2", "name": "two"}]}}
        pool = [{"accession": accession, "evidence": "B", "seed_alignment": {"seed_accession": seed}}
                for accession, seed in [("a", "s1"), ("b", "s1"), ("c", "s2")]]
        ranking = prepare_ranking({"steps": [step], "candidate_pool": {"r": pool}, "compatibility": None})
        self.assertTrue(ranking["same_reaction"])
        self.assertEqual(ranking["count"], 2)
        self.assertEqual([row["accessions"] for row in ranked_combinations(
            [group["members"] for group in ranking["groups"]])], [("a", "c"), ("b", "c")])

    def test_seed_examples_and_global_alignment(self):
        self.assertEqual(examples("甘油 → 甘油酸 → 丙酮酸;例如ScAldO,PuDHT"), ["ScAldO", "PuDHT"])
        self.assertEqual(examples("甘油 → 甘油酸;例如ScAldO", "WP_142259226.1"), ["WP_142259226.1"])
        self.assertEqual(global_alignment("ACD", "ACED"), {
            "identity": 0.75, "seed_coverage": 1.0, "candidate_coverage": 0.75, "alignment_columns": 4,
        })

    def test_structure_review_controls_priority_after_sequence_mapping(self):
        reference = {"accession": "example", "sequence": "ACDEFGHIKLMNPQRSTVWY"}
        sequence = "AACDEFGTIKLMNPQRSTVWY"
        alignment = global_alignment(reference["sequence"], sequence, range(4, 11))
        site = {"position": 7, "reference": "H", "mode": "retain"}
        row = {"sequence": sequence, "evidence": "C"}
        annotate_sequence_sites(row, reference, alignment, [site])
        screen = row["residue_screen"]
        self.assertEqual(screen["sites"][0]["candidate_position"], 8)
        self.assertTrue(screen["sequence_disagreement"])
        review_structure_sites(row, {"status": "no_reference_structure"})
        self.assertEqual(residue_gate_priority(row), 1)
        screen["structure_alignment"] = {
            "reference_structure": {"type": EXPERIMENTAL_PDB}, "shared_template": False, "eligible": True,
        }
        mapping = {
            6: {"candidate_position": 7, "close": True},
            7: {"candidate_position": 8, "close": True},
            8: {"candidate_position": 9, "close": True},
        }
        screen["coordinate_mapping"] = mapping
        review_structure_sites(row, {})
        self.assertEqual(residue_gate_priority(row), 2)
        self.assertEqual(screen["sites"][0]["structure"]["candidate_residue"], "T")
        screen["structure_alignment"]["shared_template"] = True
        screen["coordinate_mapping"] = mapping
        review_structure_sites(row, {})
        self.assertEqual(residue_gate_priority(row), 1)
        row["evidence"] = "A"
        review_structure_sites(row, {})
        self.assertTrue(row["residue_screen"]["direct_evidence_exception"])
        self.assertEqual(residue_gate_priority(row), 0)

    def test_unverified_seed_yields_no_residue_rule(self):
        step = {"seed_records": [{"accession": "QKN69540.1", "name": "ScAldO", "sequence": "ACDEFGHIK"}],
                "activity_reactants": [17754, 15379]}
        with tempfile.TemporaryDirectory() as temporary, patch("enzyme_miner.residues.RAW", Path(temporary)):
            reference = prepare_sites(step, {"tm": 1}, False)["references"][0]
        self.assertEqual(reference["metric"], "tm")
        self.assertFalse(reference["sites"])
        self.assertEqual(reference["literature"]["status"], "not_cached")

    def test_structure_reference_requires_experimental_evidence_for_an_annotated_site(self):
        def feature(position, evidence):
            return {"location": {"start": {"value": position}, "end": {"value": position}},
                    "evidences": [{"evidenceCode": evidence, "source": "PubMed", "id": "123456"}]}

        seed = {"accession": "TEST_REF", "name": "test reference", "sequence": "ACDE",
                "taxonomy_id": 83333, "reviewed": True, "exact_reaction_annotation": True,
                "pubmed": ["123456"],
                "active_sites": [feature(2, "ECO:0000269"), feature(3, "ECO:0000250"), feature(5, "ECO:0000269")]}
        with patch("enzyme_miner.residues.literature_snapshot", return_value={"status": "ok", "papers": []}) as search:
            reference = prepare_sites({"seed_records": [seed], "rhea": [1]}, {"kcat": 1}, True,
                                      reference_basis="structure", advisory_only=True)["references"][0]
        self.assertEqual(reference["accession"], "TEST_REF")
        self.assertEqual(reference["reference_basis"], "structure")
        self.assertEqual([(site["position"], site["reference"], site["mode"], site["pmid"])
                          for site in reference["sites"]], [(2, "C", "contextual", "123456")])
        query = parse_qs(urlsplit(search.call_args.args[1][0]).query)["query"][0]
        self.assertIn("EXT_ID:123456 AND SRC:MED", query)

    def test_unprofiled_reference_uses_activity_sites_from_the_matching_reaction_paper(self):
        citation = {"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "123456"}

        def feature(position, description, pmid):
            return {
                "location": {"start": {"value": position}, "end": {"value": position}},
                "description": description, "evidences": [{**citation, "id": pmid}],
            }

        seed = {
            "accession": "UNPROFILED", "name": "test reference", "taxonomy_id": 83333, "reviewed": True,
            "sequence": "ACDE", "reactions": [{"rhea_master": [41732], "rhea": [41732], "evidence": [citation]}],
            "experimental_site_annotations": [
                feature(1, "75-fold decrease in catalytic activity.", "123456"),
                feature(2, "75-fold decrease in catalytic activity.", "56789"),
                feature(3, "Two-fold decrease in catalytic activity.", "123456"),
            ],
        }
        step = {"seed_records": [seed], "rhea": [41732]}
        with patch("enzyme_miner.residues.literature_search", return_value={"status": "ok", "papers": []}):
            active = prepare_sites(step, {"kcat": 2}, False, screening_goals={"kcat"})["references"][0]
            thermal = prepare_sites(step, {"kcat": 1, "tm": 2}, False, screening_goals={"tm"})["references"][0]
        self.assertFalse(active["verified_profile"])
        self.assertEqual({site["position"]: site["mode"] for site in active["sites"]},
                         {1: "prioritize", 2: "contextual", 3: "contextual"})
        self.assertTrue(all(site["mode"] == "contextual" for site in thermal["sites"]))

    def test_verified_activity_site_is_context_only_for_a_thermal_goal(self):
        from hashlib import sha256

        sequence = "ACDE"
        seed = {"accession": "TEST", "name": "profile", "sequence": sequence}
        site = {"position": 3, "reference": "D", "adverse": "N", "mode": "prioritize"}
        profile = {"accessions": ["TEST"], "rhea": [1], "sequence_sha256": sha256(sequence.encode()).hexdigest(),
                   "sites": {"kcat": [site]}}
        with patch("enzyme_miner.residues.PROFILES", [profile]), patch(
            "enzyme_miner.residues.literature_search", return_value={"status": "ok", "papers": []}
        ):
            prepared = prepare_sites({"seed_records": [seed], "rhea": [1]}, {"kcat": 1, "tm": 2}, False,
                                     reference_basis="structure", screening_goals={"tm"})
        self.assertEqual(prepared["references"][0]["sites"], [{**site, "mode": "contextual", "adverse": None}])

    def test_literature_text_is_checked_without_promoting_unconfirmed_positions(self):
        seed = {"accession": "MALP_TEST", "name": "Phosphorylase", "sequence": "AKDT", "pubmed": ["123456"]}
        step = {"seed_records": [seed], "rhea": [], "equation": "maltodextrin → glucose-1-phosphate"}
        lookup = {"status": "ok", "papers": [
            {"title": "The enzyme activities", "pmid": "123456"},
            {"title": "A related paper", "pmid": "345678"},
            {"title": "Unavailable text", "pmid": "456789"},
        ]}
        records = {
            ("pmid", "123456"): {"pmid": "123456", "abstractText": "Maltodextrin and glucose-1-phosphate. Lys2."},
            ("pmid", "345678"): {"pmid": "345678", "abstractText": "MALP_TEST converts maltodextrin to glucose-1-phosphate."},
        }
        with patch("enzyme_miner.residues.literature_search", return_value=lookup), patch(
            "enzyme_miner.literature_review.article_records", return_value=records
        ) as articles:
            screen = prepare_sites(step, {"kcat": 2, "tm": 1}, False, screening_goals={"kcat"})
        articles.assert_called_once()
        self.assertEqual({row["pmid"]: row["status"] for row in screen["paper_review"]}, {
            "123456": "reference_missing", "345678": "site_missing", "456789": "not_cached",
        })
        self.assertFalse(screen["references"][0]["sites"])

    def test_literature_direction_requires_a_supported_enzyme_and_conversion(self):
        from enzyme_miner.literature_review import inspect_text, reaction_terms

        seed = {"accession": "TESTPROT", "sequence": "AKDT", "name": "model phosphatase",
                "organism": "Fungus example"}
        sides = reaction_terms({"equation": "D-glucose → D-glucose 6-phosphate"})
        cases = {
            "We examined the cell wall of Fungus example.": "reference_missing",
            "TESTPROT. A different enzyme converts D-glucose to D-glucose 6-phosphate.": "direction_unconfirmed",
            "We evaluated TESTPROT, but a different enzyme converts D-glucose to D-glucose 6-phosphate.": "direction_unconfirmed",
            "We measured D-glucose and D-glucose 6-phosphate with TESTPROT.": "direction_unconfirmed",
            "TESTPROT was predicted to convert D-glucose to D-glucose 6-phosphate.": "direction_unconfirmed",
            "TESTPROT converts D-glucose 6-phosphate to D-glucose.": "opposite_direction",
            "TESTPROT produces D-glucose 6-phosphate from D-glucose.": "site_missing",
            "TESTPROT converts D-glucose to D-glucose 6-phosphate. Lys2 was discussed.": "context_insufficient",
        }
        for passage, expected in cases.items():
            with self.subTest(passage=passage):
                self.assertEqual(inspect_text(passage, seed, sides, cited=True), expected)
        self.assertFalse(reaction_terms({"equation": "CHEBI:99999 + D-glucose → D-glucose 6-phosphate"}))

    def test_opposite_literature_excludes_even_an_automatic_experimental_annotation(self):
        citation = {"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "123456"}
        seed = {
            "accession": "TESTPROT", "name": "model phosphatase", "sequence": "AKDT",
            "taxonomy_id": 83333, "reviewed": True,
            "reactions": [{"rhea_master": [41732], "rhea": [41733], "evidence": [citation]}],
            "experimental_site_annotations": [{
                "location": {"start": {"value": 2}, "end": {"value": 2}},
                "description": "75-fold decrease in catalytic activity.", "evidences": [citation],
            }],
        }
        step = {"rhea": [41732], "required_rhea_directions": [41733], "seed_records": [seed],
                "equation": "maltodextrin → glucose-1-phosphate"}
        record = {"pmid": "123456", "abstractText": "TESTPROT converts glucose-1-phosphate into maltodextrin."}
        with patch("enzyme_miner.residues.literature_search", return_value={"status": "ok", "papers": []}), \
                patch("enzyme_miner.literature_review.article_records", return_value={("pmid", "123456"): record}):
            screen = prepare_sites(step, {"kcat": 1}, False)
            record["abstractText"] = "TESTPROT converts maltodextrin into glucose-1-phosphate. Lys2 affected activity."
            supporting = prepare_sites(step, {"kcat": 1}, False)
        self.assertEqual(screen["paper_review"][0]["status"], "opposite_direction")
        self.assertEqual(screen["references"][0]["sites"], [])
        self.assertEqual(supporting["paper_review"][0]["direction_check"], "符合本步方向")
        self.assertEqual([site["mode"] for site in supporting["references"][0]["sites"]], ["prioritize"])

        from hashlib import sha256

        profile = {"accessions": ["TESTPROT"], "rhea": [41732],
                   "sequence_sha256": sha256(seed["sequence"].encode()).hexdigest(),
                   "sites": {"kcat": [{"position": 2, "reference": "K", "mode": "retain", "pmid": "123456"}]}}
        record["abstractText"] = "TESTPROT converts glucose-1-phosphate into maltodextrin."
        with patch("enzyme_miner.residues.PROFILES", [profile]), \
                patch("enzyme_miner.residues.literature_search", return_value={"status": "ok", "papers": []}), \
                patch("enzyme_miner.literature_review.article_records", return_value={("pmid", "123456"): record}):
            legacy = prepare_sites(step, {"kcat": 1}, False)
        self.assertEqual(legacy["paper_review"][0]["status"], "opposite_direction")
        self.assertEqual(legacy["references"][0]["sites"], [])

    def test_literature_can_complete_one_omitted_product_for_a_curated_exact_reference(self):
        from enzyme_miner.residues import sites_by_reference

        citation = {"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "123456"}
        seed = {
            "accession": "TESTPROT", "name": "Example lyase", "sequence": "AEK",
            "taxonomy_id": 83333, "reviewed": True, "reference_sequence_check": {"status": "exact_sequence"},
            "reactions": [{"rhea_master": [16505], "rhea": [16505], "evidence": [citation]}],
            "experimental_site_annotations": [{
                "location": {"start": {"value": 2}, "end": {"value": 2}},
                "description": "Loss of activity.", "evidences": [citation],
            }],
        }
        step = {"equation": "chorismate → 4-hydroxybenzoate + pyruvate", "rhea": [16505],
                "rhea_direction_id": 16506, "opposite_rhea_id": 16507, "required_rhea_directions": [16506, 16508]}
        cases = (
            ("TESTPROT converts chorismate to 4-hydroxybenzoate.", {}, True),
            ("TESTPROT converts chorismate to 4-hydroxybenzoate and acetate.", {}, False),
            ("Chorismate lyase converts isochorismate to 4-hydroxybenzoate.",
             {"name": "Chorismate lyase"}, False),
            ("TESTPROT converts 4-hydroxybenzoate and pyruvate to chorismate.", {}, False),
            ("TESTPROT was predicted to convert chorismate to 4-hydroxybenzoate.", {}, False),
            ("TESTPROT converts chorismate to 4-hydroxybenzoate.",
             {"reference_sequence_check": {"status": "sequence_version_mismatch"}}, False),
            ("TESTPROT converts chorismate to 4-hydroxybenzoate.",
             {"reactions": [{"rhea_master": [16505], "rhea": [16505], "evidence": []}]}, False),
        )
        for passage, overrides, qualified in cases:
            with self.subTest(passage=passage, overrides=overrides):
                record = {"pmid": "123456", "abstractText": passage}
                with (patch("enzyme_miner.residues.literature_search", return_value={"status": "ok", "papers": []}),
                      patch("enzyme_miner.literature_review.article_records", return_value={("pmid", "123456"): record})):
                    screen = prepare_sites({**step, "seed_records": [{**seed, **overrides}]}, {"kcat": 1}, False)
                entry, = screen["references"]
                sites = sites_by_reference(screen)
                if qualified:
                    self.assertEqual(sites["TESTPROT"][0]["mode"], "contextual")
                    self.assertEqual(sites["TESTPROT"][0]["direction_evidence_rhea"], 16506)
                    self.assertEqual(screen["paper_review"][0]["status"], "direction_from_reaction_record")
                else:
                    self.assertFalse(sites)
                    self.assertEqual([site["position"] for site in entry["pending_sites"]], [2])

    def test_literature_fallback_checks_pmc_manuscript_and_pubmed_abstract(self):
        from enzyme_miner.literature_review import open_article, pubmed_records

        article = """<pmc-articleset><article><front><article-meta>
            <article-id pub-id-type="pmcid">PMC123</article-id>
            </article-meta></front><body><p>Article text.</p></body></article></pmc-articleset>"""
        with patch("enzyme_miner.literature_review.read_snapshot", side_effect=[None, article]) as read:
            self.assertEqual(open_article({"pmcid": "PMC123", "isOpenAccess": "Y"}, False),
                             ("Article text.", "PubMed Central"))
        self.assertIn("db=pmc&id=123", read.call_args.args[1])
        with patch("enzyme_miner.literature_review.read_snapshot", return_value=article):
            self.assertEqual(open_article({"pmcid": "PMC456", "isOpenAccess": "N"}, False), ("", ""))

        citation = """<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>456</PMID>
            <Article><ArticleTitle>Reference</ArticleTitle><Abstract>
            <AbstractText>Details with <i>formatting</i>.</AbstractText></Abstract></Article>
            </MedlineCitation></PubmedArticle></PubmedArticleSet>"""
        with patch("enzyme_miner.literature_review.read_snapshot", return_value=citation):
            self.assertEqual(pubmed_records({"456", "789"}, False), {"456": {
                "pmid": "456", "abstractText": "Details with formatting.", "abstract_provider": "PubMed",
                "title": "Reference",
            }})

    def test_pubmed_doi_lookup_recovers_abstract_without_a_known_pmid(self):
        from urllib.parse import parse_qs, urlsplit

        from enzyme_miner.literature_review import article_records

        doi = "10.1234/article(00)1"
        unrelated = "10.1234/another"
        citation = f"""<PubmedArticleSet>
            <PubmedArticle><MedlineCitation><PMID>456</PMID><Article>
            <ArticleTitle>Reference</ArticleTitle><Abstract><AbstractText>Article text.</AbstractText></Abstract>
            </Article></MedlineCitation><PubmedData><ArticleIdList>
            <ArticleId IdType="doi">{doi.upper()}</ArticleId>
            </ArticleIdList></PubmedData></PubmedArticle>
            <PubmedArticle><MedlineCitation><PMID>789</PMID></MedlineCitation><PubmedData><ArticleIdList>
            <ArticleId IdType="doi">{unrelated}</ArticleId>
            </ArticleIdList></PubmedData></PubmedArticle>
            </PubmedArticleSet>"""
        with patch("enzyme_miner.literature_review.europe_pmc_records", return_value=[]), patch(
            "enzyme_miner.literature_review.read_snapshot",
            side_effect=['{"esearchresult":{"idlist":["456","789"]}}', citation],
        ) as read:
            records = article_records({("doi", doi)}, True)
        self.assertEqual(set(records), {("doi", doi)})
        self.assertEqual(records["doi", doi]["pmid"], "456")
        self.assertEqual(records["doi", doi]["abstractText"], "Article text.")
        search_query = parse_qs(urlsplit(read.call_args_list[0].args[1]).query)
        self.assertEqual(search_query["term"], [f'"{doi}"[AID]'])

    def test_openaire_index_text_clears_pending_only_for_the_same_paper(self):
        import json

        from enzyme_miner.literature_review import pending_literature, verify_papers

        papers = [{"doi": "10.1234/model", "title": "The model enzyme"},
                  {"doi": "10.1234/other", "title": "The other enzyme"}]
        entry = {"sites": [], "database_papers": [], "literature": {"papers": papers}}
        seed = {"accession": "TESTPROT", "sequence": "AKDT", "name": "Phosphorylase"}
        step = {"label": "Step 1", "equation": "maltodextrin → glucose-1-phosphate"}
        snapshot = {"results": [
            {"pids": [{"scheme": "doi", "value": paper["doi"]}], "mainTitle": "The model enzyme.",
             "descriptions": ["TESTPROT converts maltodextrin to glucose-1-phosphate."]}
            for paper in papers
        ]}

        def fetch_index(filename, url, sync):
            if "openaire" in filename:
                return json.dumps(snapshot)
            return None

        with patch("enzyme_miner.literature_review.read_snapshot", side_effect=fetch_index):
            found, missing = verify_papers(step, seed, [entry], True)
        self.assertEqual((found["status"], found["provider"]), ("site_missing", "OpenAIRE"))
        step["literature_site_screen"] = {"paper_review": [found, missing]}
        outstanding, = pending_literature([step])
        self.assertEqual(outstanding["doi"], papers[1]["doi"])

    def test_literature_lookup_uses_abstract_already_returned_by_europe_pmc(self):
        from enzyme_miner.literature_review import verify_papers

        entry = {"sites": [], "database_papers": [], "literature": {
            "provider": "Europe PMC", "papers": [{
                "doi": "10.1234/model", "title": "The model enzyme",
                "abstract": "TESTPROT converts maltodextrin to glucose-1-phosphate.",
            }],
        }}
        seed = {"accession": "TESTPROT", "sequence": "AKDT", "name": "Phosphorylase"}
        with patch("enzyme_miner.literature_review.article_records", return_value={}), patch(
            "enzyme_miner.literature_review.title_records"
        ) as by_title:
            row, = verify_papers({"equation": "maltodextrin → glucose-1-phosphate"}, seed, [entry], True)
        self.assertEqual((row["status"], row["provider"]), ("site_missing", "Europe PMC"))
        by_title.assert_called_once_with([], True)

    def test_interactive_literature_reads_verified_publisher_abstract_before_asking_for_text(self):
        from enzyme_miner.literature_review import verify_papers
        from enzyme_miner.sources import QUERY_ONLY

        doi = "10.1234/fixture"
        paper = {"doi": doi, "title": "Catalysis by an example phosphorylase"}
        entry = {"sites": [], "database_papers": [], "literature": {"papers": [paper]}}
        seed = {"accession": "TESTPROT", "sequence": "AKDT", "name": "Phosphorylase"}
        step = {"equation": "maltodextrin → glucose-1-phosphate"}
        article_url = "http://www.jstage.jst.go.jp/article/fixture/1/2/3/_article"
        crossref = {"resource": {"primary": {"URL": article_url}}}
        abstract = ("TESTPROT converts maltodextrin to glucose-1-phosphate. "
                    "The measurements were repeated to verify the identity of the product.")
        for publisher_doi in (doi, "10.1234/unrelated"):
            page = (f'<meta name="citation_doi" content="{publisher_doi}">'
                    f'<div id="article-overiew-abstract-wrap"><div>{abstract}</div></div>')
            with (self.subTest(publisher_doi=publisher_doi),
                  patch("enzyme_miner.literature_review.article_records", return_value={}),
                  patch("enzyme_miner.literature_review.pmc_links", return_value={}),
                  patch("enzyme_miner.literature_review.crossref_by_doi", return_value=crossref),
                  patch("enzyme_miner.literature_review.read_snapshot", return_value=page) as fetch_page):
                row, = verify_papers(step, seed, [entry], QUERY_ONLY, explicitly_selected=True)
                self.assertEqual(fetch_page.call_args.args[1], article_url.replace("http:", "https:") + "/-char/en")
                self.assertEqual((row["status"], row["provider"]),
                                 ("site_missing", "J-STAGE") if publisher_doi == doi else ("unavailable", ""))

    def test_publisher_pdf_is_accepted_when_its_pages_can_be_read(self):
        from types import SimpleNamespace
        from enzyme_miner.literature_review import jstage_text
        from enzyme_miner.sources import QUERY_ONLY

        doi = "10.1234/fixture"
        base = "https://www.jstage.jst.go.jp/article/fixture/1/2/3"
        landing = f'<meta name="citation_doi" content="{doi}"><meta name="citation_pdf_url" content="{base}/_pdf">'
        crossref = {"resource": {"primary": {"URL": base + "/_article"}}}
        text = "Publicly readable publisher text. " * 12
        pdf = SimpleNamespace(is_encrypted=True, pages=[SimpleNamespace(extract_text=lambda: text)])
        with (patch("enzyme_miner.literature_review.read_snapshot", return_value=landing),
              patch("enzyme_miner.compatibility.inputs.pull", return_value=(b"%PDF fixture", {})) as download,
              patch("pypdf.PdfReader", return_value=pdf)):
            self.assertEqual(jstage_text(doi, crossref, QUERY_ONLY), (text.strip(), "公开全文"))
            self.assertEqual(download.call_args.args[0], base + "/_pdf/-char/en")

    def test_interactive_literature_filters_irrelevant_search_results_and_reports_variants(self):
        from enzyme_miner.literature_review import verify_papers
        from enzyme_miner.sources import QUERY_ONLY

        unrelated = {"title": "Thermal stability of some pesticides at the melting temperature",
                     "doi": "10.1234/pesticides"}
        relevant = {"title": "Kinetics of model phosphorylase", "doi": "10.1234/enzyme", "pmid": "456"}
        entry = {"sites": [], "database_papers": [unrelated],
                 "literature": {"papers": [unrelated, relevant]}}
        seed = {"accession": "TESTPROT", "sequence": "AKDT", "name": "Model phosphorylase"}
        step = {"equation": "maltodextrin → glucose-1-phosphate"}
        indexed = {("pmid", "456"): {"pmid": "456", "abstractText": "TESTPROT is an enzyme.", "pmcid": "PMC456"}}
        body = ("TESTPROT catalyzes maltodextrin to glucose-1-phosphate.\n"
                "The activity of the TESTPROT K2A and R4A variants was measured.")
        with (patch("enzyme_miner.literature_review.article_records", return_value=indexed) as lookup,
              patch("enzyme_miner.literature_review.open_article", return_value=(body, "PubMed Central"))):
            row, = verify_papers(step, seed, [entry], QUERY_ONLY)
        self.assertNotIn(("doi", unrelated["doi"]), lookup.call_args.args[0])
        self.assertEqual(row["doi"], relevant["doi"])
        self.assertEqual(row["reported_sites"], [{"position": 2, "reference": "K", "reported_residue": "A"}])

    def test_interactive_literature_queries_public_text_without_fetching_snapshot(self):
        from enzyme_miner.literature_review import read_snapshot
        from enzyme_miner.sources import QUERY_ONLY

        url = "https://example.org/articles/456"
        with (patch("enzyme_miner.literature_review.online_literature_text", return_value="public text") as query,
              patch("enzyme_miner.literature_review.fetch") as fetch):
            self.assertIsNone(read_snapshot("missing-test-article.xml", url, False))
            self.assertEqual(read_snapshot("missing-test-article.xml", url, QUERY_ONLY), "public text")
        query.assert_called_once_with(url)
        fetch.assert_not_called()

    def test_review_follows_pmc_identifier_when_index_text_is_missing(self):
        from enzyme_miner.literature_review import verify_papers

        doi = "10.1234/model"
        entry = {"sites": [], "database_papers": [],
                 "literature": {"papers": [{"title": "Reference work", "doi": doi}]}}
        article = """<article><front><article-meta><article-id pub-id-type="pmc">12345</article-id>
            </article-meta></front><body><p>TESTPROT converts maltodextrin to glucose-1-phosphate.</p></body></article>"""

        def snapshot(filename, url, sync):
            if filename.startswith("site_review_pmc_links_"):
                return '{"records":[{"doi":"10.1234/other","pmcid":"PMC1"},' \
                       '{"doi":"10.1234/MODEL","pmcid":"PMC12345"}]}'
            if filename == "site_review_PMC12345.xml":
                return article
            return None

        seed = {"accession": "TESTPROT", "sequence": "AKDT", "name": "Phosphorylase"}
        with patch("enzyme_miner.literature_review.read_snapshot", side_effect=snapshot):
            row, = verify_papers({"equation": "maltodextrin → glucose-1-phosphate"}, seed, [entry], True)
        self.assertEqual((row["source"], row["provider"], row["status"]), ("公开全文", "Europe PMC", "site_missing"))

    def test_title_only_literature_recovers_text_without_accepting_a_conflicting_doi(self):
        from enzyme_miner.literature_review import verify_papers

        title = "Catalysis by model phosphatase."
        paper = {"title": title}
        returned = {"title": title, "pmid": "456", "doi": "10.1000/test",
                    "abstractText": "PROTTEST catalyzes maltodextrin to glucose-1-phosphate."}
        entry = {"sites": [], "database_papers": [], "literature": {"papers": [paper]}}
        seed = {"accession": "PROTTEST", "sequence": "AKDT"}
        step = {"equation": "maltodextrin → glucose-1-phosphate"}
        with patch("enzyme_miner.literature_review.europe_pmc_records", return_value=[returned]) as lookup:
            found, = verify_papers(step, seed, [entry], False)
            lookup.assert_called_once_with('TITLE:"catalysis by model phosphatase"', False)
            self.assertEqual((found["pmid"], found["status"]), ("456", "site_missing"))
            paper["doi"] = "10.1000/different"
            missing, = verify_papers(step, seed, [entry], False)
            self.assertEqual((missing["pmid"], missing["status"]), (None, "not_cached"))

    def test_crossref_abstract_is_used_but_components_do_not_count_as_missing_papers(self):
        from enzyme_miner.residues import literature_snapshot

        url = "https://api.crossref.org/works?query=example"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "metadata.json"
            write_json(path, {"message": {"items": [
                {"type": "component", "title": ["Supplement"], "DOI": "10.1234/model.s001"},
                {"type": "journal-article", "title": ["Experiment"], "DOI": "10.1234/model(00)1",
                 "abstract": "<jats:p>TESTPROT converts maltodextrin to glucose-1-phosphate.</jats:p>"},
            ]}})
            write_json(path.with_suffix(".json.meta.json"), {"requested_url": url, "sha256": digest(path)})
            with patch("enzyme_miner.residues.RAW", path.parent):
                snapshot = literature_snapshot(path.name, [url], False)
        seed = {"accession": "TESTPROT", "sequence": "AKDT", "name": "Phosphorylase"}
        step = {"equation": "maltodextrin → glucose-1-phosphate", "seed_records": [seed], "rhea": []}
        with patch("enzyme_miner.residues.literature_search", return_value=snapshot), \
                patch("enzyme_miner.literature_review.article_records", return_value={}) as articles:
            result = prepare_sites(step, {"kcat": 2}, False)
        articles.assert_called_once_with({("doi", "10.1234/model(00)1")}, False)
        paper, = result["paper_review"]
        self.assertEqual((paper["provider"], paper["status"]), ("Crossref", "site_missing"))
        self.assertNotIn("abstract", result["references"][0]["literature"]["papers"][0])

    def test_openalex_review_uses_only_index_text_with_the_matching_doi(self):
        import json

        from enzyme_miner.literature_review import verify_papers

        doi = "10.1234/model(01)2"
        title = "Model phosphatase catalysis."
        step = {"equation": "maltodextrin → glucose-1-phosphate"}
        seed = {"accession": "TESTPROT", "sequence": "AKDT"}
        entries = [{"sites": [], "database_papers": [{"title": title, "doi": doi}], "literature": {"papers": []}}]
        index = {"Lys2.": [5], "glucose-1-phosphate.": [4], "TESTPROT": [0], "converts": [1],
                 "maltodextrin": [2], "to": [3]}
        record = {"doi": f"https://doi.org/{doi}", "abstract_inverted_index": index}
        with patch("enzyme_miner.literature_review.article_records", return_value={}), \
                patch("enzyme_miner.literature_review.title_records", return_value={}), \
                patch("enzyme_miner.literature_review.read_snapshot", return_value=json.dumps(record)) as read:
            evidence, = verify_papers(step, seed, entries, True)
            self.assertIn("/works/https://doi.org/10.1234/model%2801%292", read.call_args.args[1])
            self.assertEqual((evidence["status"], evidence["source"], evidence["provider"]),
                             ("context_insufficient", "索引文本", "OpenAlex"))
            read.return_value = json.dumps({**record, "doi": "https://doi.org/10.1234/different"})
            evidence, = verify_papers(step, seed, entries, True)
            self.assertEqual(evidence["status"], "unavailable")

    def test_semantic_scholar_retrieves_a_matching_abstract(self):
        import json

        from enzyme_miner.literature_review import semantic_scholar_record, verify_papers

        title = "Experimental characterization of model phosphatase"
        doi = "10.1234/model"
        article = {"externalIds": {"DOI": doi}, "title": title,
                   "abstract": "TESTPROT converts maltodextrin to glucose-1-phosphate."}
        with patch("enzyme_miner.literature_review.read_snapshot", return_value=json.dumps(article)):
            self.assertEqual(semantic_scholar_record(doi, title, True), article)
            self.assertEqual(semantic_scholar_record("10.1234/other", title, True), {})
        seed = {"accession": "TESTPROT", "sequence": "AKDT"}
        entry = {"sites": [], "database_papers": [], "literature": {"papers": [{"title": title, "doi": doi}]}}
        with patch("enzyme_miner.literature_review.read_snapshot", return_value=None), \
                patch("enzyme_miner.literature_review.semantic_scholar_record", return_value=article):
            row, = verify_papers({"equation": "maltodextrin → glucose-1-phosphate"}, seed, [entry], True)
        self.assertEqual((row["status"], row["provider"]), ("site_missing", "Semantic Scholar"))

    def test_paper_matched_only_by_organism_does_not_enter_supplement_list(self):
        from enzyme_miner.literature_review import pending_literature, verify_papers

        morphology = {"title": "Electron microscopy in Fungus example", "doi": "10.1234/morphology"}
        enzyme = {"title": "Mutagenesis of oxidase from Fungus example", "doi": "10.1234/enzyme"}
        entry = {"sites": [], "database_papers": [], "literature": {"papers": [morphology, enzyme]}}
        seed = {"accession": "TESTPROT", "sequence": "AKDT", "name": "model enzyme", "organism": "Fungus example"}
        step = {"label": "Step 1", "equation": "maltodextrin → glucose-1-phosphate"}
        with patch("enzyme_miner.literature_review.read_snapshot", return_value=None):
            rows = verify_papers(step, seed, [entry], True)
        self.assertEqual(rows[0]["status"], "organism_only_lead")
        step["literature_site_screen"] = {"paper_review": rows}
        paper, = pending_literature([step])
        self.assertEqual(paper["doi"], enzyme["doi"])

    def test_openalex_accepts_a_different_doi_only_with_matching_bibliography(self):
        import json

        from enzyme_miner.literature_review import openalex_text

        doi = "10.1234/original"
        alias = "https://doi.org/10.5678/reissued"
        text = {"doi": alias, "abstract_inverted_index": {"Indexed.": [0]}}
        crossref = {"message": {"DOI": doi, "title": ["An enzyme from <i>organism</i>."],
                                "issued": {"date-parts": [[1990]]}, "volume": "10", "page": "11-14"}}
        alternate = {"doi": alias, "title": "An enzyme fromorganism", "publication_year": 1990,
                     "biblio": {"volume": "10", "first_page": "11", "last_page": "14"}}
        with patch("enzyme_miner.literature_review.read_snapshot", side_effect=[
            json.dumps(value) for value in (text, crossref, alternate)
        ]):
            self.assertEqual(openalex_text(doi, False), "Indexed.")
        alternate["biblio"]["last_page"] = "15"
        with patch("enzyme_miner.literature_review.read_snapshot", side_effect=[
            json.dumps(value) for value in (text, crossref, alternate)
        ]):
            self.assertFalse(openalex_text(doi, False))

    def test_patent_notices_resolve_to_one_verified_publication(self):
        from enzyme_miner.literature_review import verify_papers
        from enzyme_miner.residues import paper_url

        title = "Process for transformation using a model phosphatase"
        papers = [{"title": f"1234567 {title}{tail}", "doi": f"10.1234/notice{index}", "type": "journal-article"}
                  for index, tail in enumerate(("", " in a buffered solution"))]
        body = f'''<meta name="citation_patent_number" content="US:1234567">
        <meta name="DC.title" content="{title} in a buffered solution">
        <meta name="DC.description" content="TESTPROT converts maltodextrin to glucose-1-phosphate.">'''
        step = {"equation": "maltodextrin → glucose-1-phosphate"}
        seed = {"accession": "TESTPROT", "sequence": "AKDT"}
        entries = [{"sites": [], "database_papers": [], "literature": {"papers": papers}}]
        with patch("enzyme_miner.literature_review.article_records", return_value={}), \
                patch("enzyme_miner.literature_review.title_records", return_value={}), \
                patch("enzyme_miner.literature_review.read_snapshot", return_value=body) as read:
            result, = verify_papers(step, seed, entries, False)
        read.assert_called_once()
        self.assertEqual((result["status"], result["source"]), ("site_missing", "专利摘要"))
        self.assertEqual(paper_url(result), "https://patents.google.com/patent/US1234567A/en")

    def test_title_only_reference_can_reach_a_new_doi_and_continue_to_its_text(self):
        import json

        from enzyme_miner.literature_review import verify_papers

        title = "Experimental study of model phosphatase activity"
        doi = "10.1234/recovered"
        metadata = {"message": {"items": [{"DOI": doi, "title": [title]}]}}
        articles = [{}, {("doi", doi): {"doi": doi, "abstractText": "A study of model phosphatase."}}]
        entries = [{"sites": [], "database_papers": [], "literature": {"papers": [{"title": title}]}}]
        step = {"equation": "maltodextrin → glucose-1-phosphate"}
        seed = {"accession": "TESTPROT", "sequence": "AKDT"}
        with patch("enzyme_miner.literature_review.article_records", side_effect=articles) as lookup, \
                patch("enzyme_miner.literature_review.europe_pmc_records", return_value=[]), \
                patch("enzyme_miner.literature_review.pubmed_titles", return_value=[]), \
                patch("enzyme_miner.literature_review.read_snapshot", return_value=json.dumps(metadata)):
            result, = verify_papers(step, seed, entries, False)
        self.assertEqual(lookup.call_args.args[0], {("doi", doi)})
        self.assertEqual((result["doi"], result["source"], result["status"]), (doi, "摘要", "reference_missing"))

    def test_missing_literature_pauses_before_candidate_screening_until_explicit_skip(self):
        from enzyme_miner.agent import LiteratureTextsRequired, execute

        equation = "maltodextrin → glucose-1-phosphate"
        seed = {"accession": "TESTPROT", "name": "Model phosphorylase", "sequence": "AKDT"}
        step = {"id": "reaction", "label": "Model reaction", "equation": equation, "rhea": [], "role": "core",
                "seed_records": [seed]}
        paper = {"accession": "TESTPROT", "title": "Model phosphorylase activity study", "doi": "10.1234/model",
                 "status": "unavailable"}
        screen = {"references": [{"accession": "TESTPROT", "metric": "kcat", "sites": [],
                                  "literature": {"status": "ok", "papers": [paper]}}], "paper_review": [paper]}
        with patch("enzyme_miner.agent.resolve_with_refresh", return_value=("test", [step], "open_reaction")), \
                patch("enzyme_miner.residues.prepare_sites", return_value=screen), \
                patch("enzyme_miner.agent.StructureSearch"), \
                patch("enzyme_miner.agent.run", side_effect=RuntimeError("Reached screening")) as run:
            with self.assertRaises(LiteratureTextsRequired) as missing:
                execute(equation, require_literature=True)
            run.assert_not_called()
            self.assertEqual(missing.exception.papers[0]["key"], "doi:10.1234/model")
            self.assertEqual(missing.exception.papers[0]["steps"], ["Model reaction"])
            with self.assertRaisesRegex(RuntimeError, "Reached screening"):
                execute(equation, require_literature=True, skip_literature=True)
            paper["status"] = "site_missing"
            with self.assertRaisesRegex(RuntimeError, "Reached screening"):
                execute(equation, require_literature=True)
            self.assertEqual(run.call_count, 2)

    def test_submitted_literature_is_reviewed_as_text_without_promoting_positions(self):
        from enzyme_miner.literature_review import validate_literature_text, verify_papers

        seed = {"accession": "TESTPROT", "sequence": "AKDT"}
        paper = {"title": "Experimental study of phosphorylase", "doi": "10.1234/model"}
        step = {"equation": "maltodextrin → glucose-1-phosphate"}
        excerpt = ("Experimental study of phosphorylase\nTESTPROT catalyzes maltodextrin to glucose-1-phosphate. "
                   "Lys2 is a possible site and its experimental significance remains uncertain.")
        entries = [{"sites": [], "database_papers": [], "literature": {"papers": [paper]}}]
        with self.assertRaisesRegex(ValueError, "标题或 DOI"):
            validate_literature_text(paper, "Completely unrelated text. " * 20)
        with patch("enzyme_miner.literature_review.article_records", return_value={}), \
                patch("enzyme_miner.literature_review.title_records", return_value={}):
            result, = verify_papers(step, seed, entries, False, submitted={"doi:10.1234/model": excerpt})
        self.assertEqual((result["provider"], result["status"]), ("用户提交", "context_insufficient"))
        self.assertNotIn(excerpt, str(result))

    def test_fasta_headers_with_swiss_prot_accessions(self):
        from enzyme_miner.reactions import RAW

        path = RAW / "examples.fasta"
        path.write_text(">sp|Q9A9Z2.1|XYLD_CAUVC record\nACDE\n>step_1|TEST|A\nCGHI\n", encoding="utf-8")
        self.assertEqual(load_fasta(path), {"Q9A9Z2.1": "ACDE", "step_1|TEST|A": "CGHI"})
